#!/usr/bin/env python3
"""09 - operating characteristics of the three diagnostics on synthetic data.

Why this script exists
----------------------
Stages 15-20 apply the three diagnostics to three real datasets. That shows they can
be *run*; it does not show what they do when the answer is known. A methods note needs
the second thing: under a ground truth of "depth difference only", how often does the
detectability-matched null call specificity? Under a ground truth of "the panel really
is enriched in the treated group", does it find it? And does thinning remove the
artefact it is supposed to remove without destroying a real effect?

Four ground truths, same generator, same diagnostics:

  A0  no depth difference, no enrichment   -> the null must be calibrated (~5% calls)
  A   depth difference only                -> artefact appears, thinning removes it,
                                              null must NOT call specificity
  B   true enrichment, equal depth          -> null must call specificity (power)
  C   depth difference AND true enrichment  -> ratio inflated by depth, and the null
                                              must still recover the real enrichment

Note on what the null can and cannot see: it compares the between-group *ratio* against
genes matched on marginal detectability, so a module that is equally present in both
groups is invisible to it by construction. That is a property of the diagnostic, not a
bug, and it is why scenario B is "enrichment", not "co-expression".

Generative model (documented, not fitted). Each gene has a basal Poisson rate mu_g,
log-uniform over [0.005, 0.7) for the 600 pool genes, plus 60 high-expression
housekeeping genes that carry most of the UMI and are excluded from the null pool by
the >99.5% detection filter, exactly as in the real pipeline. Arm basal detection is
set to the microglial range implied by the real data, so the four arm unions multiply
to about 1-2% - the observed four-arm fraction - rather than to a toy value. Counts are
Poisson(mu_g * s_c * L_lib * m_c) where s_c is a log-normal cell size factor (10x UMI
is heavy-tailed), L_lib is the library depth multiplier, and m_c is the enrichment fold
applied to arm genes in the treated group. Detection is counts > 0, so depth and
enrichment act through the same channel as in real data.

Usage: python 09_simulation_calibration.py [--reps 40] [--draws 200]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ARM_SIZES = [3, 1, 3, 1]                 # TLR panel, Myd88, BCL panel, Rictor
# Basal per-gene detection at unit size factor, set to the microglial range implied by
# the real data (the four arm unions multiply to ~1-2%).
ARM_P = [[0.12, 0.10, 0.06], [0.35], [0.20, 0.28, 0.15], [0.55]]
N_LIB, CELLS_PER_LIB = 6, 600
N_HOUSEKEEPING, N_POOL = 60, 600
TOP_K = 20
N_ARM_GENES = sum(ARM_SIZES)
BASE = N_HOUSEKEEPING + N_POOL
# local (0-based) row indices of the arm genes inside the core-count matrix
LOCAL_ARM_ROWS = [np.arange(sum(ARM_SIZES[:i]), sum(ARM_SIZES[:i + 1]))
                  for i in range(len(ARM_SIZES))]
# global row indices of the arm genes inside the gene x cell array
ARM_ROWS = [np.arange(BASE + sum(ARM_SIZES[:i]), BASE + sum(ARM_SIZES[:i + 1]))
            for i in range(len(ARM_SIZES))]
IS_SURG = np.array([False] * 3 + [True] * 3)                       # per library
IS_SURG_CELL = np.repeat(IS_SURG, CELLS_PER_LIB)                   # per cell


def build_genes(rng):
    """Basal Poisson rates for housekeeping, pool and arm genes."""
    mu_hk = rng.lognormal(np.log(120.0), 0.6, N_HOUSEKEEPING)
    mu_pool = np.exp(rng.uniform(np.log(0.005), np.log(0.7), N_POOL))
    mu_arm = np.concatenate([-np.log1p(-np.array(p)) for p in ARM_P])
    return mu_hk, mu_pool, mu_arm


def simulate(rng, mu_hk, mu_pool, mu_arm, depth_ratio, module_fold):
    """Return detection matrix, arm-gene counts and per-cell total UMI."""
    mu_all = np.concatenate([mu_hk, mu_pool, mu_arm])
    n_cells = N_LIB * CELLS_PER_LIB
    depth = np.repeat([1.0, depth_ratio], 3 * CELLS_PER_LIB)
    # 10x per-cell UMI is heavy-tailed; a narrow gamma understates how much of the
    # conjunction comes from the deep tail, which is where the artefact lives.
    size = rng.lognormal(0.0, 0.9, n_cells)
    size /= size.mean()
    lam = mu_all[:, None] * (size * depth)[None, :]
    if module_fold != 1.0:
        lam[-N_ARM_GENES:, IS_SURG_CELL] *= module_fold
    counts = rng.poisson(lam)
    return counts > 0, counts[-N_ARM_GENES:, :], counts.sum(axis=0), size * depth


def arm_detect(det, rows):
    """Boolean detection for one arm (any-of for multi-gene arms)."""
    return det[rows].any(axis=0) if len(rows) > 1 else det[rows[0]]


def lib_fractions(det):
    rule = np.logical_and.reduce([arm_detect(det, r) for r in ARM_ROWS])
    return np.array([rule[i * CELLS_PER_LIB:(i + 1) * CELLS_PER_LIB].mean()
                     for i in range(N_LIB)])


def ratio_of(fr):
    c, s = fr[~IS_SURG].mean(), fr[IS_SURG].mean()
    return float(s / c) if c > 0 else np.nan


def thin_ratio(counts_arm, total, target, rng):
    """Bernoulli thinning of the core-gene counts to a common total-UMI target."""
    p = np.clip(target / np.maximum(total, 1), 0, 1)
    th = rng.binomial(counts_arm, p[None, :]) > 0
    rule = np.logical_and.reduce([arm_detect(th, r) for r in LOCAL_ARM_ROWS])
    fr = np.array([rule[i * CELLS_PER_LIB:(i + 1) * CELLS_PER_LIB].mean()
                   for i in range(N_LIB)])
    return ratio_of(fr)


def det_table(det):
    """Per-library detection rate, shape (n_genes, 6)."""
    return np.stack([det[:, i * CELLS_PER_LIB:(i + 1) * CELLS_PER_LIB].mean(axis=1)
                     for i in range(N_LIB)], axis=1)


def null_upper_tail(det, det_tab, obs, rng, n_draws):
    """Detectability-matched null, same construction as stage 16."""
    pool_rows = np.arange(N_HOUSEKEEPING, N_HOUSEKEEPING + N_POOL)
    keep = ((det_tab[pool_rows] > 0.005).all(axis=1)
            & (det_tab[pool_rows] < 0.995).all(axis=1))
    pool_rows = pool_rows[keep]
    logdet = np.log(det_tab[pool_rows] + 1e-4)
    out = []
    for _ in range(n_draws):
        picked = []
        for rows, size in zip(ARM_ROWS, ARM_SIZES):
            tgt = np.log(det_tab[rows].mean(axis=0) + 1e-4)
            dist = np.abs(logdet - tgt).sum(axis=1)
            top = np.argsort(dist)[:min(TOP_K, len(pool_rows))]
            picked.append(pool_rows[rng.choice(top, size=size, replace=size > len(top))])
        out.append(ratio_of(_null_fractions(det, picked)))
    v = np.asarray([x for x in out if np.isfinite(x)])
    return (float((v >= obs).mean()) if len(v) else np.nan), int(len(v))


def _null_fractions(det, picked):
    rule = np.logical_and.reduce([arm_detect(det, r) for r in picked])
    fr = np.array([rule[i * CELLS_PER_LIB:(i + 1) * CELLS_PER_LIB].mean()
                   for i in range(N_LIB)])
    return fr


def indep_expected(det):
    """Expected positives per library under independence, using the exact union."""
    p = np.array([arm_detect(det, r).mean() for r in ARM_ROWS])
    return float(np.prod(p) * CELLS_PER_LIB)


def run_scenario(name, depth_ratio, module_fold, reps, draws, seed0):
    mu_hk, mu_pool, mu_arm = build_genes(np.random.default_rng(seed0))
    rows = []
    for r in range(reps):
        rng = np.random.default_rng(seed0 + 1000 * (r + 1))
        det, cnt_arm, total, scale = simulate(rng, mu_hk, mu_pool, mu_arm,
                                              depth_ratio, module_fold)
        obs = ratio_of(lib_fractions(det))
        target = 0.8 * np.median(total[~IS_SURG_CELL])
        thin = thin_ratio(cnt_arm, total, target, rng)
        ut, ndef = null_upper_tail(det, det_table(det), obs, rng, draws)
        dep = float(np.median(scale[IS_SURG_CELL]) / np.median(scale[~IS_SURG_CELL]))
        rows.append({"rep": r, "ratio_observed": obs, "ratio_thinned": thin,
                     "null_upper_tail": ut, "null_draws_defined": ndef,
                     "expected_positives_per_library": indep_expected(det),
                     "depth_ratio_realised": dep})
    d = pd.DataFrame(rows)
    return {
        "scenario": name, "depth_ratio_set": depth_ratio, "module_fold": module_fold,
        "reps": reps, "null_draws_per_rep": draws,
        "median_ratio_observed": float(np.nanmedian(d.ratio_observed)),
        "iqr_ratio_observed": [float(np.nanpercentile(d.ratio_observed, 25)),
                               float(np.nanpercentile(d.ratio_observed, 75))],
        "median_ratio_thinned": float(np.nanmedian(d.ratio_thinned)),
        "median_depth_ratio_realised": float(d.depth_ratio_realised.median()),
        "null_upper_tail_median": float(np.nanmedian(d.null_upper_tail)),
        "null_upper_tail_q10": float(np.nanpercentile(d.null_upper_tail, 10)),
        "null_upper_tail_q90": float(np.nanpercentile(d.null_upper_tail, 90)),
        "frac_called_specific_at_0.05": float((d.null_upper_tail <= 0.05).mean()),
        "median_expected_positives_per_library": float(
            np.nanmedian(d.expected_positives_per_library)),
        "frac_ratio_above_1.3": float((d.ratio_observed > 1.3).mean()),
        "frac_ratio_above_1.3_after_thinning": float((d.ratio_thinned > 1.3).mean()),
    }, d


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=40)
    ap.add_argument("--draws", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261205)
    args = ap.parse_args()

    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(parents=True, exist_ok=True)

    scenarios = [
        ("A0_no_depth_no_module", 1.00, 1.00),
        ("A_depth_only", 1.17, 1.00),
        ("B_true_enrichment", 1.00, 1.25),
        ("C_depth_and_enrichment", 1.17, 1.25),
    ]
    summary, detail = [], {}
    for k, (name, dr, mf) in enumerate(scenarios):
        s, d = run_scenario(name, dr, mf, args.reps, args.draws, args.seed + 7919 * k)
        summary.append(s)
        detail[name] = d.round(6).to_dict(orient="records")
        print(f"[{name}] obs {s['median_ratio_observed']:.3f} "
              f"thin {s['median_ratio_thinned']:.3f} "
              f"utail(med) {s['null_upper_tail_median']:.3f} "
              f"P(utail<=0.05) {s['frac_called_specific_at_0.05']:.2f} "
              f"E[+] {s['median_expected_positives_per_library']:.2f}", flush=True)

    payload = {
        "stage": "09 / operating characteristics of the three diagnostics on synthetic data",
        "generative_model": {
            "genes": N_HOUSEKEEPING + N_POOL + N_ARM_GENES,
            "housekeeping": N_HOUSEKEEPING, "pool": N_POOL,
            "arm_sizes": ARM_SIZES, "arm_basal_detection": ARM_P,
            "libraries": N_LIB, "cells_per_library": CELLS_PER_LIB,
            "size_factor": "log-normal(sigma 0.9), rescaled to mean 1",
            "detection": "Poisson(mu_g * size_c * depth_lib * fold_c) > 0",
            "enrichment": "fold applied to arm genes in the treated libraries only",
            "thinning_target": "0.8 x median control total UMI",
            "null": "log-detection matching over the 6 libraries, top-20, arm-size draws",
        },
        "summary": summary,
        "per_rep": detail,
        "reading": [
            "A0 tests calibration: with no depth difference and no enrichment the "
            "upper-tail probability should be roughly uniform, so P(<=0.05) should sit "
            "near the nominal 0.05 rather than far below it.",
            "A tests the artefact: a 17% depth difference should raise the observed ratio "
            "above 1, thinning should pull it back to about 1, and the null should almost "
            "never call specificity - the artefact is generic, not panel-specific.",
            "B tests power: a real 25% enrichment at equal depth should be called specific "
            "far more often than the nominal rate.",
            "C tests separability: with both signals present the ratio is inflated by depth "
            "while the null still recovers the real enrichment.",
        ],
    }
    (out / "simulation_calibration.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    pd.DataFrame(summary).to_csv(out / "simulation_calibration.tsv", sep="\t", index=False)
    print(f"\nwrote {out / 'simulation_calibration.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
