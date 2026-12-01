#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
02_power_synergy.py  --  Direction 01, power for the DOUBLE-HIT interaction.

Design: 2x2 factorial at the cell level.
  A = immune hit (LPS), B = metabolic hit (CS / low glucose).
  Four conditions: C (neither), A only, B only, AB.

Ground truth on the empirical-logit scale:
  logit p = m0 + a*A + b*B + ab*(A*B) + u_cluster,  u ~ N(0, 0.4)

Primary test: interaction contrast on cluster empirical logits
  est = mean(elogit_AB) - mean(elogit_A) - mean(elogit_B) + mean(elogit_C)
  SE  = sqrt(4 * s_pooled^2 / n), df = 4(n-1)
This is the only test that actually supports "synergy". The pattern
"both single hits n.s. and double hit significant" is NOT a synergy test, and
under ab = 0 it fires at a non-trivial rate -- that rate is computed here as
false_pattern_rate, because this is exactly the inference the earlier stages of
this project were tempted to make from n=3 data.

Outputs:
  results/power_synergy.json
  results/power_synergy_grid.tsv
  results/power_synergy_pattern.tsv

Run from this directory:
  python pipeline/02_power_synergy.py config/direction01_config.yaml
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent


def elogit(y: np.ndarray, k: int) -> np.ndarray:
    return np.log((y + 0.5) / (k - y + 0.5))


def welch_p(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    n = a.shape[1]
    m0, m1 = a.mean(axis=1), b.mean(axis=1)
    v0, v1 = a.var(axis=1, ddof=1), b.var(axis=1, ddof=1)
    se2 = v0 / n + v1 / n
    denom = np.sqrt(se2)
    t = np.divide(m1 - m0, denom, out=np.zeros_like(denom), where=denom > 0)
    d0 = (v0 / n) ** 2 / (n - 1)
    d1 = (v1 / n) ** 2 / (n - 1)
    df = np.divide(se2**2, d0 + d1, out=np.full_like(se2, np.inf), where=(d0 + d1) > 0)
    p = 2 * stats.t.sf(np.abs(t), df)
    return np.where(denom > 0, np.clip(p, 0, 1), 1.0)


def main(cfg_path: str) -> None:
    cfg_all = yaml.safe_load(Path(cfg_path).read_text(encoding="utf-8"))
    c = cfg_all["power_synergy"]
    sims = int(c["sims"])
    rng = np.random.default_rng(int(c["seed"]))
    m0 = float(c["p_baseline_logit"])
    a_eff = b_eff = float(c["main_effect_logit"])
    sd = float(c["cluster_sd_logit"])
    alpha = float(c["alpha"])

    rows, pattern_rows = [], []
    for n in c["n_per_cell"]:
        for k in c["cells_per_cluster"]:
            for OR in c["interaction_or"]:
                ab = float(np.log(OR))
                conds = {
                    "C": m0,
                    "A": m0 + a_eff,
                    "B": m0 + b_eff,
                    "AB": m0 + a_eff + b_eff + ab,
                }
                logs = {}
                for name, lp in conds.items():
                    u = rng.normal(0, sd, size=(sims, n))
                    p = 1 / (1 + np.exp(-(lp + u)))
                    logs[name] = elogit(rng.binomial(k, p), k)

                est = logs["AB"].mean(1) - logs["A"].mean(1) - logs["B"].mean(1) + logs["C"].mean(1)
                s2 = (
                    logs["AB"].var(1, ddof=1)
                    + logs["A"].var(1, ddof=1)
                    + logs["B"].var(1, ddof=1)
                    + logs["C"].var(1, ddof=1)
                ) / 4
                se = np.sqrt(4 * s2 / n)
                t = np.divide(est, se, out=np.zeros_like(se), where=se > 0)
                p_int = 2 * stats.t.sf(np.abs(t), 4 * (n - 1))
                power = float(((p_int < alpha) & (est > 0)).mean())

                # the tempting-but-invalid pattern
                p_ab = welch_p(logs["AB"], logs["C"])
                p_a = welch_p(logs["A"], logs["C"])
                p_b = welch_p(logs["B"], logs["C"])
                pattern = (
                    (p_ab < alpha)
                    & (logs["AB"].mean(1) > logs["C"].mean(1))
                    & (p_a >= alpha)
                    & (p_b >= alpha)
                )
                rows.append(
                    dict(
                        n_per_cell=int(n),
                        cells_per_cluster=int(k),
                        interaction_or=float(OR),
                        power_interaction=power,
                        power_ab_vs_c=float(((p_ab < alpha) & (logs["AB"].mean(1) > logs["C"].mean(1))).mean()),
                        mean_est_logit=float(est.mean()),
                        sd_est_logit=float(est.std(ddof=1)),
                        p_value_floor_at_n=2.0 / __import__("math").comb(2 * n, n),
                    )
                )
                pattern_rows.append(
                    dict(
                        n_per_cell=int(n),
                        cells_per_cluster=int(k),
                        interaction_or=float(OR),
                        false_pattern_rate=float(pattern.mean()),
                        any_pattern_rate=float((p_ab < alpha).mean()),
                    )
                )

    grid = pd.DataFrame(rows)
    pat = pd.DataFrame(pattern_rows)
    grid.to_csv(ROOT / "results" / "power_synergy_grid.tsv", sep="\t", index=False)
    pat.to_csv(ROOT / "results" / "power_synergy_pattern.tsv", sep="\t", index=False)

    def pick(n, k, OR, col="power_interaction"):
        r = grid[
            (grid.n_per_cell == n)
            & (grid.cells_per_cluster == k)
            & (np.isclose(grid.interaction_or, OR))
        ]
        return float(r[col].iloc[0]) if len(r) else float("nan")

    def pickp(n, k, OR):
        r = pat[
            (pat.n_per_cell == n)
            & (pat.cells_per_cluster == k)
            & (np.isclose(pat.interaction_or, OR))
        ]
        return float(r.false_pattern_rate.iloc[0]) if len(r) else float("nan")

    headline = {
        f"n{n}_k{k}_OR{OR}": round(pick(n, k, OR), 4)
        for n, k in [(3, 100), (4, 100), (6, 100), (6, 200), (8, 100), (8, 200)]
        for OR in [2.0, 3.0, 5.0]
    }
    false_pattern = {
        f"n{n}_k{k}": round(pickp(n, k, 1.0), 4) for n, k in [(3, 100), (4, 100), (6, 100), (8, 100)]
    }
    mde = {}
    for n in c["n_per_cell"]:
        for k in c["cells_per_cluster"]:
            g = grid[(grid.n_per_cell == n) & (grid.cells_per_cluster == k)]
            ok = g[g.power_interaction >= 0.80]
            mde[f"n{n}_k{k}"] = float(ok.interaction_or.min()) if len(ok) else float("nan")

    out = dict(
        script="pipeline/02_power_synergy.py",
        seed=int(c["seed"]),
        sims=sims,
        alpha=alpha,
        p_baseline=float(1 / (1 + np.exp(-m0))),
        main_effect_or=float(np.exp(a_eff)),
        cluster_sd_logit=sd,
        headline_power=headline,
        false_pattern_rate_when_no_interaction=false_pattern,
        mde_interaction_or_by_n_k={k: (None if np.isnan(v) else v) for k, v in mde.items()},
        note=(
            "power_interaction tests ab = 0 on the empirical-logit scale, which is the only "
            "valid basis for a synergy claim. false_pattern_rate_when_no_interaction is the "
            "type-I error of the 'single hits n.s. + double hit significant' shortcut."
        ),
    )
    (ROOT / "results" / "power_synergy.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps({k: out[k] for k in ["headline_power", "false_pattern_rate_when_no_interaction", "mde_interaction_or_by_n_k"]}, indent=2))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "config/direction01_config.yaml")
