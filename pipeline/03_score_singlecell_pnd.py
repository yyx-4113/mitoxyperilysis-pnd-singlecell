#!/usr/bin/env python3
# Stage 3: cell-type localisation of MPS-v0 in PND snRNA-seq (Scanpy).
# Status: NOT RUN. Python deps present; no h5ad input downloaded.
# Usage:
#   python 03_score_singlecell_pnd.py INPUT.h5ad UP.tsv DOWN.tsv DONOR_KEY LABEL OUTDIR
#
# CRITICAL: every statistical test is performed on DONOR-level aggregates.
# Cells are NOT independent replicates (pseudoreplication guard).
# snRNA-seq under-detects cytoplasmic/mitochondrial transcripts: a low mitochondrial
# gene score in snRNA is NOT evidence of mitochondrial dysfunction.

import sys
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats


def read_genes(path: str) -> list[str]:
    df = pd.read_csv(path, sep="\t")
    col = "gene" if "gene" in df.columns else df.columns[0]
    return df[col].astype(str).str.upper().tolist()


def main() -> None:
    if len(sys.argv) < 6:
        raise SystemExit("Need: INPUT.h5ad UP.tsv DOWN.tsv DONOR_KEY LABEL OUTDIR")
    h5ad, up_f, dn_f, donor_key, label, outdir = sys.argv[1:]
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    up, dn = read_genes(up_f), read_genes(dn_f)
    ad = sc.read_h5ad(h5ad)
    if donor_key not in ad.obs.columns:
        raise KeyError(f"Donor key '{donor_key}' not in obs; cannot guard against pseudoreplication")
    if "group" not in ad.obs.columns:
        raise KeyError("obs must contain 'group' (e.g. POD / non-POD)")

    # Basic QC; thresholds are explicit and must be reviewed for the dataset.
    ad.var_names = ad.var_names.astype(str).str.upper()
    sc.pp.filter_genes(ad, min_cells=3)
    sc.pp.filter_cells(ad, min_genes=200)
    if "pct_counts_mt" in ad.obs.columns:
        ad = ad[ad.obs["pct_counts_mt"] < 20].copy()
    elif "mt" in ad.var.columns:
        sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
        ad = ad[ad.obs["pct_counts_mt"] < 20].copy()
    else:
        # snRNA without an MT flag: do not invent a threshold, record the gap.
        print("WARNING: no mitochondrial flag; pct_mt filter skipped")

    # Normalise and score. score_genes is a practical Scanpy proxy for AUCell.
    if "log1p" not in ad.layers and ad.X.max() > 50:
        sc.pp.normalize_total(ad, target_sum=1e4)
        sc.pp.log1p(ad)
    sc.tl.score_genes(ad, gene_list=[g for g in up if g in ad.var_names],
                      score_name="MPS_up", random_state=0)
    sc.tl.score_genes(ad, gene_list=[g for g in dn if g in ad.var_names],
                      score_name="MPS_down", random_state=0)
    ad.obs["MPS_v0"] = ad.obs["MPS_up"] - ad.obs["MPS_down"]

    # Per-donor x per-cell-type aggregation. This is the analysis unit.
    if "celltype" not in ad.obs.columns:
        raise KeyError("obs must contain 'celltype' annotation (from prior Seurat/Scanpy workflow)")
    grp = ad.obs.groupby([donor_key, "celltype", "group"], observed=True)["MPS_v0"]
    agg = grp.agg(mean_score="mean", median_score="median",
                  n_cells="size", frac_high=lambda x: float((x > x.quantile(0.75)).mean())).reset_index()

    rows = []
    for ct, sub in agg.groupby("celltype"):
        levels = sorted(sub["group"].astype(str).unique())
        if len(levels) != 2:
            continue
        x = sub.loc[sub["group"] == levels[0], "mean_score"].to_numpy()
        y = sub.loc[sub["group"] == levels[1], "mean_score"].to_numpy()
        if len(x) < 3 or len(y) < 3:
            continue  # underpowered; report as not tested rather than invent a p value
        u, p = stats.mannwhitneyu(x, y, alternative="two-sided")
        rows.append({
            "celltype": ct, "group_a": levels[0], "n_donors_a": len(x),
            "group_b": levels[1], "n_donors_b": len(y),
            "mean_a": float(x.mean()), "mean_b": float(y.mean()),
            "U": float(u), "p_donor_level": float(p),
        })
    res = pd.DataFrame(rows)
    if not res.empty:
        # BH correction without statsmodels dependency
        p = res["p_donor_level"].to_numpy()
        order = np.argsort(p)
        q = np.empty_like(p)
        q[order] = np.minimum.accumulate((p[order] * len(p) / (np.arange(len(p)) + 1))[::-1])[::-1]
        res["q_BH"] = np.clip(q, 0, 1)

    agg.to_csv(outdir / f"{label}_donor_celltype_scores.tsv", sep="\t", index=False)
    res.to_csv(outdir / f"{label}_donor_level_tests.tsv", sep="\t", index=False)
    meta = {
        "label": label,
        "n_cells": int(ad.n_obs),
        "n_genes": int(ad.n_var),
        "n_donors": int(ad.obs[donor_key].nunique()),
        "signature_up_present": sum(g in ad.var_names for g in up),
        "signature_down_present": sum(g in ad.var_names for g in dn),
        "statistical_unit": "donor",
        "caveats": [
            "snRNA-seq under-detects mitochondrial/cytoplasmic transcripts",
            "score does not measure membrane contact or lysis",
        ],
    }
    (outdir / f"{label}_audit.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
