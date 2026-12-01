#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
05_icc_backfill.py  --  Direction 01, in-vivo sample size as a FUNCTION of measured ICC.

Why this exists
---------------
The in-vivo primary endpoint is an ANIMAL-level mean (PLA puncta per Iba1+ cell).
Cells inside one animal are correlated. That correlation does NOT inflate the
animal-level variance the way it inflates a naive cell-level test -- it does
something subtler and more important:

    var(animal mean) = sigma_bio^2 + sigma_cell^2 / k
    ICC              = sigma_bio^2 / (sigma_bio^2 + sigma_cell^2)

    DEFF(k, ICC) = var(mean) / sigma_bio^2 = 1 + (1 - ICC) / (k * ICC)

Two consequences that are easy to get backwards:
  * LOW ICC is NOT good news. It means most variance is cell-level noise and you
    must score many more cells per animal to average it down.
  * HIGH ICC means scoring more cells buys almost nothing; the only lever is
    more animals.

So n is not fixed here. Stage V1 (pilot) measures ICC and sigma_bio; this script
converts those into the Stage V2 n. The tables produced here are what the plan
prints, and what the gate checks against the printed document.

Outputs:
  results/invivo_design.json
  results/invivo_power_interaction.tsv
  results/invivo_n_by_icc.tsv

Run: python pipeline/05_icc_backfill.py config/direction01_config.yaml
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent


def power_interaction(n: float, delta: float, alpha: float = 0.05) -> float:
    """Power for the 2x2 interaction contrast with n animals per cell.

    Contrast SE = 2*sigma/sqrt(n)  =>  ncp = delta*sqrt(n)/2, df = 4(n-1).
    delta is expressed in units of the between-animal SD (sigma_bio).
    """
    df = 4 * (n - 1)
    ncp = delta * math.sqrt(n) / 2
    tc = stats.t.ppf(1 - alpha / 2, df)
    return float(stats.nct.sf(tc, df, ncp) + stats.nct.cdf(-tc, df, ncp))


def n_for_power(delta: float, target: float = 0.80, alpha: float = 0.05, nmax: int = 200) -> int | None:
    for n in range(2, nmax + 1):
        if power_interaction(n, delta, alpha) >= target:
            return n
    return None


def mde(n: int, target: float = 0.80, alpha: float = 0.05) -> float:
    lo, hi = 0.05, 8.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if power_interaction(n, mid, alpha) < target:
            lo = mid
        else:
            hi = mid
    return hi


def deff(icc: float, k: int) -> float:
    return 1.0 + (1.0 - icc) / (k * icc)


def k_for_deff(icc: float, cap: float = 1.15) -> int:
    """Smallest k such that DEFF <= cap (k -> inf limit is 1)."""
    for k in range(1, 2000):
        if deff(icc, k) <= cap:
            return k
    return -1


def main(cfg_path: str) -> None:
    cfg = yaml.safe_load(Path(cfg_path).read_text(encoding="utf-8"))
    plan = cfg["in_vivo_plan"]
    n_main = int(plan["stages"]["V2_main"]["n_per_cell"])

    # ---- power grid ------------------------------------------------------
    rows = []
    for n in [3, 4, 6, 8, 10, 12, 15, 20, 25]:
        for d in [1.0, 1.2, 1.5, 1.8, 2.0, 2.5, 3.0]:
            rows.append(dict(n_per_cell=n, delta_sigma=d, power=round(power_interaction(n, d), 4)))
    pg = pd.DataFrame(rows)
    pg.to_csv(ROOT / "results" / "in_vivo_power_interaction.tsv", sep="\t", index=False)

    n_base_by_delta = {d: n_for_power(d) for d in [1.2, 1.5, 1.8, 2.0, 2.5, 3.0]}

    # ---- ICC back-fill table --------------------------------------------
    iccs = [0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50]
    ks = [10, 20, 30, 50, 60]
    base_delta = 1.8  # the effect size Stage V2 is sized for
    n_base = n_for_power(base_delta)
    rows = []
    for icc in iccs:
        for k in ks:
            d = deff(icc, k)
            n_req = int(math.ceil(n_base * d))
            rows.append(
                dict(
                    icc=icc,
                    cells_per_animal=k,
                    deff=round(d, 3),
                    n_base_at_delta_1p8=n_base,
                    n_required=n_req,
                    animals_2x2=4 * n_req,
                    animals_12cell=12 * n_req,
                    reliability_of_animal_mean=round(k * icc / (1 + (k - 1) * icc), 3),
                    k_for_deff_1p15=k_for_deff(icc, 1.15),
                )
            )
    nb = pd.DataFrame(rows)
    nb.to_csv(ROOT / "results" / "in_vivo_n_by_icc.tsv", sep="\t", index=False)

    # ---- chosen design ---------------------------------------------------
    out = dict(
        script="pipeline/05_icc_backfill.py",
        strain=plan["strain"],
        cage_size=int(plan["cage_size"]),
        seed=int(plan["seed"]),
        primary_endpoint=plan["primary_endpoint"],
        power_model="noncentral t, 2x2 interaction contrast, df=4(n-1)",
        assumed_effect_delta_sigma=base_delta,
        n_base_for_delta_1p8=n_base,
        n_main=n_main,
        mde_at_n_main=round(mde(n_main), 3),
        mde_at_n8=round(mde(8), 3),
        mde_at_n12=round(mde(12), 3),
        n_by_delta=n_base_by_delta,
        deff_formula="1 + (1-ICC)/(k*ICC)",
        k_for_deff_1p15={str(i): k_for_deff(i, 1.15) for i in iccs},
        stages={k: v for k, v in plan["stages"].items()},
        animals=dict(
            V1_pilot=4 * int(plan["stages"]["V1_pilot"]["n_per_cell"]),
            V2_main=4 * int(plan["stages"]["V2_main"]["n_per_cell"]),
            V3_extension=8 * int(plan["stages"]["V3_extension"]["n_per_cell"]),
            V4_behaviour=4 * int(plan["stages"]["V4_behaviour"]["n_per_cell"]),
        ),
        note=(
            "n_base assumes the effect is expressed in between-animal SD units. If the pilot "
            "yields a different sigma_bio, replace delta by effect/sigma_bio and re-run. "
            "All numbers are design assumptions, not observed data."
        ),
    )
    out["animals"]["total_base"] = out["animals"]["V1_pilot"] + out["animals"]["V2_main"]
    out["animals"]["total_max"] = sum(out["animals"][k] for k in ["V1_pilot", "V2_main", "V3_extension", "V4_behaviour"])
    (ROOT / "results" / "invivo_design.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps({k: out[k] for k in ["n_base_for_delta_1p8", "n_main", "mde_at_n_main", "animals", "k_for_deff_1p15"]}, indent=2))
    print("wrote results/invivo_design.json, invivo_power_interaction.tsv, invivo_n_by_icc.tsv")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "config/direction01_config.yaml")
