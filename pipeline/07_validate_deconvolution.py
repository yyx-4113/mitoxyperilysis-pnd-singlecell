#!/usr/bin/env python3
"""Stage 7 - validate the snRNA reference before touching any bulk data.

Two questions, both answered quantitatively:

  V1  Cross-donor transfer: a signature built from donors A+B, applied to mixtures
      made from donor C's own cell-type profiles, recovers the proportions?
      (non-circular: C never entered the signature)

  V2  Reference-target gene bias: the snRNA reference has suffered a ~148x
      depletion of cytoplasmic transcripts. That depletion is a per-gene
      multiplicative distortion. We emulate it as log-normal gene-level noise on
      the target side and measure how proportions degrade as a function of sigma.
      sigma = 0 is the optimistic case; sigma = 1.0 means gene expression is
      off by ~e^1 = 2.7x in either direction for a large fraction of genes.

No bulk data is used here. This step decides whether deconvolution is worth
running at all, and with what error bars.

Usage: python 07_validate_deconvolution.py [config.yaml]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.optimize import nnls

MIN_CPM = 20.0
RATIO = 2.0
TOP_PER_TYPE = 300
N_SIM = 200
SIGMAS = [0.0, 0.25, 0.5, 1.0]
SEED = 20261130


def build_signature(profiles: dict[str, pd.DataFrame]):
    """profiles: donor -> DataFrame(genes x celltypes) of pseudobulk CPM."""
    cts = sorted({c for df in profiles.values() for c in df.columns})
    cts = [c for c in cts if sum(c in df.columns for df in profiles.values()) >= 2]
    med = {}
    for ct in cts:
        vals = pd.concat([df[ct] for df in profiles.values() if ct in df.columns], axis=1)
        med[ct] = vals.median(axis=1)
    sig_all = pd.DataFrame(med).fillna(0.0)

    genes, per_ct = set(), {}
    for ct in cts:
        own = sig_all[ct]
        others = sig_all.drop(columns=[ct]).max(axis=1) if sig_all.shape[1] > 1 else 0.0
        ok = (own >= MIN_CPM) & (own >= RATIO * others)
        sel = list(own[ok].sort_values(ascending=False).head(TOP_PER_TYPE).index)
        per_ct[ct] = sel
        genes.update(sel)
    return sig_all.loc[sorted(genes)], cts, per_ct


def simulate_and_deconvolve(sig: pd.DataFrame, target_profiles: pd.DataFrame,
                           cts: list[str], sigma: float, rng) -> dict:
    """Mix target donor profiles at known proportions, perturb, then NNLS."""
    avail = [c for c in cts if c in target_profiles.columns]
    sub = target_profiles[avail]
    genes = [g for g in sig.index if g in sub.index]
    if len(genes) < 50 or len(avail) < 2:
        return {}

    S = sig.loc[genes, avail].values          # genes x celltypes (reference)
    T = sub.loc[genes, avail].values          # genes x celltypes (target donor)

    errs, per_ct_r = [], {c: [] for c in avail}
    hit_max = []
    for _ in range(N_SIM):
        p = rng.dirichlet(np.ones(len(avail)) * 1.5)
        bulk = T @ p
        if sigma > 0:
            bulk = bulk * np.exp(rng.normal(0, sigma, size=bulk.shape))
        est, _ = nnls(S, bulk)
        s = est.sum()
        est = est / s if s > 0 else est
        errs.append(float(np.abs(est - p).sum()))       # total variation distance
        hit_max.append(float(est.max()))
        for i, c in enumerate(avail):
            per_ct_r[c].append((est[i], p[i]))

    corr = {}
    for c, pairs in per_ct_r.items():
        a = np.array([x[0] for x in pairs]); b = np.array([x[1] for x in pairs])
        corr[c] = float(np.corrcoef(a, b)[0, 1]) if a.std() > 0 and b.std() > 0 else np.nan

    return {
        "n_celltypes": len(avail), "n_genes": len(genes), "n_sim": N_SIM,
        "tvd_median": float(np.median(errs)),
        "tvd_p95": float(np.percentile(errs, 95)),
        "corr_per_celltype": corr,
        "corr_mean": float(np.nanmean(list(corr.values()))),
        "max_prop_median": float(np.median(hit_max)),
        "collapse_flag": bool(np.median(hit_max) > 0.6),
    }


def main() -> int:
    cfg_p = sys.argv[1] if len(sys.argv) > 1 else "config/central_config.yaml"
    cfg = yaml.safe_load(Path(cfg_p).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"])
    out = ws / cfg["paths"]["results_dir"]

    pdonor = pd.read_csv(out / "reference_pseudobulk_per_donor_cpm.tsv", sep="\t",
                         header=[0, 1], index_col=0)
    profiles = {d: pdonor[d].dropna(axis=1, how="all") for d in pdonor.columns.levels[0]}
    donors = sorted(profiles)
    print(f"donors: {donors}")

    rng = np.random.default_rng(SEED)
    results = {"design": "leave-one-donor-out; synthetic mixtures from held-out donor profiles",
               "seed": SEED, "folds": {}}

    for held in donors:
        train = {d: p for d, p in profiles.items() if d != held}
        sig, cts, per_ct = build_signature(train)
        fold = {"n_signature_genes": int(sig.shape[0]), "celltypes": cts,
                "markers_per_celltype": {k: len(v) for k, v in per_ct.items()},
                "by_sigma": {}}
        for sigma in SIGMAS:
            r = simulate_and_deconvolve(sig, profiles[held], cts, sigma,
                                        np.random.default_rng(SEED + int(sigma * 1000)))
            if r:
                fold["by_sigma"][str(sigma)] = r
        results["folds"][held] = fold
        line = " | ".join(
            f"σ={s}: r={fold['by_sigma'][str(s)]['corr_mean']:.2f} TVD={fold['by_sigma'][str(s)]['tvd_median']:.2f}"
            for s in SIGMAS if str(s) in fold["by_sigma"])
        print(f"held-out {held}: {sig.shape[0]} genes, {len(cts)} types | {line}", flush=True)

    # verdict rule declared before running
    base = [f["by_sigma"]["0.0"]["corr_mean"] for f in results["folds"].values()
            if "0.0" in f["by_sigma"]]
    hard = [f["by_sigma"]["1.0"]["corr_mean"] for f in results["folds"].values()
            if "1.0" in f["by_sigma"]]
    results["verdict"] = {
        "rule": "usable if mean cross-donor r >= 0.80 at sigma=0 AND >= 0.60 at sigma=1.0",
        "mean_r_sigma0": float(np.mean(base)) if base else None,
        "mean_r_sigma1": float(np.mean(hard)) if hard else None,
        "usable": bool(base and hard and np.mean(base) >= 0.80 and np.mean(hard) >= 0.60),
    }
    (out / "deconvolution_validation.json").write_text(
        json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")
    print("\nverdict:", json.dumps(results["verdict"], ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
