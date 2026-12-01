#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
01_power_dwell.py  --  Direction 01, power simulation for the PRIMARY endpoint.

Primary endpoint: per-cell fraction of mito-PM contact events with dwell >= 20 min
("D20 fraction"). Statistical unit = independent culture / animal (cluster); cells
within a cluster are correlated with intra-class correlation ICC.

Why four analysis variants are simulated
----------------------------------------
The same data can be analysed four ways and they do NOT agree. Reporting only one
would hide the design decision that actually matters:
  1. naive cell-level chi-square      -> treats cells as independent (pseudoreplication).
                                         This is the number that looks great and is wrong.
  2. cluster proportions, Welch t     -> honest but conservative; zero-inflated at low p.
  3. cluster empirical logit, Welch t -> variance-stabilised; closest cheap proxy to a
                                         beta-binomial GLMM / GEE with cluster-robust SE.
  4. PAIRED logit difference, paired t -> same donor contributes both arms (in vitro
                                         only: one mouse -> many wells). Removes the
                                         donor-level variance component entirely.

Cluster generation: p_i ~ Beta(mean = p, phi = (1-ICC)/ICC), then y_i ~ Binomial(k, p_i).
Paired generation: shared donor effect b_i on the logit scale, calibrated so that the
control-arm marginal ICC matches the input ICC.

Outputs:
  results/power_dwell.json
  results/power_dwell_grid.tsv
  results/power_dwell_mde.tsv

Run from this directory:
  python pipeline/01_power_dwell.py config/direction01_config.yaml
"""
from __future__ import annotations

import json
import sys
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent


def welch_p(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Vectorised two-sided Welch t p-value. a,b shape (S,n). Zero-variance -> p=1."""
    n = a.shape[1]
    m0, m1 = a.mean(axis=1), b.mean(axis=1)
    v0 = a.var(axis=1, ddof=1)
    v1 = b.var(axis=1, ddof=1)
    se2 = v0 / n + v1 / n
    denom = np.sqrt(se2)
    t = np.divide(m1 - m0, denom, out=np.zeros_like(denom), where=denom > 0)
    num = se2**2
    d0 = (v0 / n) ** 2 / (n - 1)
    d1 = (v1 / n) ** 2 / (n - 1)
    df = np.divide(num, d0 + d1, out=np.full_like(num, np.inf), where=(d0 + d1) > 0)
    p = 2 * stats.t.sf(np.abs(t), df)
    p = np.where(denom > 0, p, 1.0)
    return np.clip(p, 0.0, 1.0)


def paired_p(d: np.ndarray) -> np.ndarray:
    """Vectorised two-sided paired t p-value on differences d (S,n). Zero variance -> 1."""
    n = d.shape[1]
    m = d.mean(axis=1)
    sd = d.std(axis=1, ddof=1)
    denom = sd / np.sqrt(n)
    t = np.divide(m, denom, out=np.zeros_like(denom), where=denom > 0)
    p = 2 * stats.t.sf(np.abs(t), n - 1)
    return np.where(denom > 0, np.clip(p, 0, 1), 1.0)


def elogit(y: np.ndarray, k: int) -> np.ndarray:
    """Empirical logit with 0.5 continuity correction."""
    return np.log((y + 0.5) / (k - y + 0.5))


def beta_params(p: float, icc: float) -> tuple[float, float]:
    phi = (1.0 - icc) / icc
    return p * phi, (1 - p) * phi


def permutation_floor(n_arm: int) -> float:
    return 2.0 / comb(2 * n_arm, n_arm)


def simulate(cfg, rng):
    sims = int(cfg["sims"])
    p_ctrl = float(cfg["p_control"])
    rows = []
    for n_arm in cfg["n_arm"]:
        for k in cfg["cells_per_cluster"]:
            for icc in cfg["icc"]:
                a_c, b_c = beta_params(p_ctrl, icc)
                for p_trt in cfg["p_treatment_grid"]:
                    a_t, b_t = beta_params(p_trt, icc)
                    pc = rng.beta(a_c, b_c, size=(sims, n_arm))
                    pt = rng.beta(a_t, b_t, size=(sims, n_arm))
                    yc = rng.binomial(k, pc)
                    yt = rng.binomial(k, pt)

                    # 1 naive cell-level 2x2 chi-square (pooled cells) -- WRONG on purpose
                    tot_c, tot_t = n_arm * k, n_arm * k
                    pos_c, pos_t = yc.sum(axis=1), yt.sum(axis=1)
                    a = pos_t
                    b = tot_t - pos_t
                    c = pos_c
                    d = tot_c - pos_c
                    num = (a * d - b * c) ** 2 * (a + b + c + d)
                    den = (a + b) * (c + d) * (a + c) * (b + d)
                    chi2 = np.divide(num, den, out=np.zeros(len(a), dtype=float), where=den > 0)
                    p_naive = stats.chi2.sf(chi2, 1)

                    # 2 cluster proportions
                    p_prop = welch_p(yc / k, yt / k)
                    # 3 cluster empirical logit
                    p_logit = welch_p(elogit(yc, k), elogit(yt, k))

                    # 4 paired design: same donor both arms, shared logit-level donor effect
                    tau = np.sqrt(icc / (1 - icc)) * np.pi / np.sqrt(3)  # logit-scale SD matching ICC
                    b_i = rng.normal(0, tau, size=(sims, n_arm))
                    m_c = np.log(p_ctrl / (1 - p_ctrl))
                    m_t = np.log(p_trt / (1 - p_trt))
                    pc_p = 1 / (1 + np.exp(-(m_c + b_i)))
                    pt_p = 1 / (1 + np.exp(-(m_t + b_i)))
                    yc_p = rng.binomial(k, pc_p)
                    yt_p = rng.binomial(k, pt_p)
                    p_paired = paired_p(elogit(yt_p, k) - elogit(yc_p, k))

                    rows.append(
                        dict(
                            n_arm=int(n_arm),
                            cells_per_cluster=int(k),
                            icc=float(icc),
                            p_control=p_ctrl,
                            p_treatment=float(p_trt),
                            power_naive_cell=float((p_naive < 0.05).mean()),
                            power_unpaired_prop=float((p_prop < 0.05).mean()),
                            power_unpaired_logit=float((p_logit < 0.05).mean()),
                            power_paired_logit=float((p_paired < 0.05).mean()),
                            design_effect=1 + (k - 1) * icc,
                            permutation_floor=permutation_floor(int(n_arm)),
                        )
                    )
    return pd.DataFrame(rows)


def _clean(records):
    """NaN/Inf -> None so the JSON is strictly valid."""
    out = []
    for r in records:
        out.append({k: (None if isinstance(v, float) and not np.isfinite(v) else v) for k, v in r.items()})
    return out


def main(cfg_path: str) -> None:
    cfg_all = yaml.safe_load(Path(cfg_path).read_text(encoding="utf-8"))
    cfg = cfg_all["power_dwell"]
    rng = np.random.default_rng(int(cfg["seed"]))
    grid = simulate(cfg, rng)
    grid.to_csv(ROOT / "results" / "power_dwell_grid.tsv", sep="\t", index=False)

    target = float(cfg["power_target"])
    mde_rows = []
    for (n_arm, k, icc), g in grid.groupby(["n_arm", "cells_per_cluster", "icc"]):
        row = dict(n_arm=int(n_arm), cells_per_cluster=int(k), icc=float(icc))
        for col in ["power_naive_cell", "power_unpaired_prop", "power_unpaired_logit", "power_paired_logit"]:
            ok = g[g[col] >= target]
            row[f"mde_{col.replace('power_', '')}"] = float(ok.p_treatment.min()) if len(ok) else np.nan
        mde_rows.append(row)
    mde = pd.DataFrame(mde_rows)
    mde.to_csv(ROOT / "results" / "power_dwell_mde.tsv", sep="\t", index=False)

    def pick(n, k, icc, p):
        r = grid[
            (grid.n_arm == n)
            & (grid.cells_per_cluster == k)
            & (np.isclose(grid.icc, icc))
            & (np.isclose(grid.p_treatment, p))
        ]
        return r.iloc[0].to_dict() if len(r) else {}

    def slim(d):
        return {kk: (round(v, 4) if isinstance(v, float) else v) for kk, v in d.items() if kk.startswith("power")}

    headline = {
        "n3_k60_icc0.10_p20": slim(pick(3, 60, 0.10, 0.20)),
        "n4_k60_icc0.10_p20": slim(pick(4, 60, 0.10, 0.20)),
        "n6_k60_icc0.10_p20": slim(pick(6, 60, 0.10, 0.20)),
        "n6_k60_icc0.10_p30": slim(pick(6, 60, 0.10, 0.30)),
        "n6_k100_icc0.10_p20": slim(pick(6, 100, 0.10, 0.20)),
        "n6_k60_icc0.20_p20": slim(pick(6, 60, 0.20, 0.20)),
        "n8_k60_icc0.10_p20": slim(pick(8, 60, 0.10, 0.20)),
        "n8_k60_icc0.20_p20": slim(pick(8, 60, 0.20, 0.20)),
        "n10_k100_icc0.20_p20": slim(pick(10, 100, 0.20, 0.20)),
        "n10_k100_icc0.30_p20": slim(pick(10, 100, 0.30, 0.20)),
    }
    floors = {f"n{n}": permutation_floor(n) for n in [2, 3, 4, 5, 6, 8, 10]}

    # inflation factor of the naive analysis at the most relevant scenario
    naive_row = pick(3, 60, 0.10, 0.20)
    inflation = round(naive_row["power_naive_cell"] / max(naive_row["power_unpaired_prop"], 1e-9), 2)

    out = dict(
        script="pipeline/01_power_dwell.py",
        seed=int(cfg["seed"]),
        sims=int(cfg["sims"]),
        alpha=0.05,
        power_target=target,
        p_control=float(cfg["p_control"]),
        grid_rows=int(len(grid)),
        permutation_floor_by_n=floors,
        headline_power=headline,
        naive_inflation_at_reference_scenario=inflation,
        mde_table=_clean(mde.round(4).to_dict(orient="records")),
        note=(
            "All values are design assumptions under a Beta-Binomial generative model, not "
            "observed data. power_unpaired_logit approximates a beta-binomial GLMM / GEE with "
            "cluster-robust SE from below; power_paired_logit applies only to in-vitro designs "
            "where the same donor contributes both arms."
        ),
    )
    (ROOT / "results" / "power_dwell.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps({kk: out[kk] for kk in ["grid_rows", "headline_power", "naive_inflation_at_reference_scenario"]}, indent=2))
    print("wrote results/power_dwell.json + power_dwell_grid.tsv + power_dwell_mde.tsv")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "config/direction01_config.yaml")
