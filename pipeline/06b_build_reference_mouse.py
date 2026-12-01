#!/usr/bin/env python3
"""Stage 6b - build a MOUSE whole-cell reference matrix (GSE60361, Zeisel 2015).

Why a separate reference instead of reusing the human snRNA one
---------------------------------------------------------------
Deconvolving mouse bulk with a human snRNA signature stacks two uncalibrated
biases: cross-species expression magnitude, and the ~148x cytoplasmic depletion
of nuclei. Both look like per-gene multiplicative noise, and the sigma sweep in
results/deconvolution_validation.json shows that at sigma=1.0 cross-donor r drops
to ~0.70. A same-species, same-compartment reference removes both layers.

GSE60361 is whole-cell (SMART-seq) mouse cortex/CA1, so it retains cytoplasmic
mRNA, which is what bulk RNA-seq measures.

Data handling
-------------
The GEO file is a single expression table (genes x cells) without raw counts.
It is treated as already normalised. Per-cell-type profiles are rescaled to a
common total of 1e6 ("pseudo-CPM") so that they are on the same relative scale
as the pseudo-CPM bulk target. This is a relative-scale harmonisation, not a
count model; it is stated in the metadata rather than hidden.

Usage: python 06b_build_reference_mouse.py [config.yaml] [path_to_expression.txt.gz]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import yaml
from scipy import sparse

MOUSE_MARKERS = {
    "microglia": ["P2RY12", "TMEM119", "CSF1R", "C1QA", "C1QB", "CX3CR1"],
    "oligodendrocyte": ["MBP", "PLP1", "MOBP", "MOG", "CLDN11"],
    "astrocyte": ["AQP4", "GFAP", "SLC1A2", "GJA1", "ALDH1L1"],
    "neuron": ["SNAP25", "RBFOX3", "SYT1", "NEFL", "STMN2"],
    "OPC": ["PDGFRA", "CSPG4", "OLIG1", "SOX10"],
    "endothelial": ["CLDN5", "PECAM1", "FLT1", "VWF"],
    "pericyte": ["PDGFRB", "RGS5", "ACTA2", "KCNJ8"],
}

MIN_GENES = 500
MIN_SCORE = 0.8      # absolute mean log-expression of the marker panel
RATIO_ANN = 1.5      # best panel must beat the runner-up by this factor
MIN_CPM = 20.0
RATIO = 2.0
TOP_PER_TYPE = 300


def as_dense(x):
    return np.asarray(x.todense()) if sparse.issparse(x) else np.asarray(x)


def main() -> int:
    cfg_p = sys.argv[1] if len(sys.argv) > 1 else "config/central_config.yaml"
    cfg = yaml.safe_load(Path(cfg_p).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"])
    out = ws / cfg["paths"]["results_dir"]
    path = Path(sys.argv[2]) if len(sys.argv) > 2 else ws / cfg["paths"]["raw_dir"] / "GSE60361_expression.txt.gz"

    df = pd.read_csv(path, sep="\t", index_col=0)
    print(f"loaded {df.shape}; index[:3]={list(df.index[:3])}", flush=True)
    # orient to genes x cells
    if df.shape[0] < df.shape[1]:
        print("transposing to genes x cells")
        df = df.T
    df.index = df.index.astype(str).str.upper()
    df.columns = df.columns.astype(str)
    print(f"genes x cells = {df.shape}", flush=True)

    X = df.values.astype(np.float32)
    is_counts = np.allclose(X, np.round(X)) and X.max() > 50
    print(f"count-like={is_counts}, max={X.max():.1f}, mean={X.mean():.3f}", flush=True)

    ad = sc.AnnData(X.T, obs=pd.DataFrame(index=df.columns), var=pd.DataFrame(index=df.index))
    ad.var_names_make_unique()
    ad.obs_names_make_unique()
    if is_counts:
        ad.layers["counts"] = ad.X.copy()
        sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)
    ad.obs["n_genes_by_counts"] = (as_dense(ad.X) > 0).sum(1)
    ad = ad[ad.obs["n_genes_by_counts"] >= MIN_GENES].copy()
    print(f"cells after QC (>= {MIN_GENES} genes): {ad.n_obs}", flush=True)

    sc.pp.highly_variable_genes(ad, n_top_genes=2000)
    n_comp = int(min(30, ad.n_obs - 1, ad.n_vars - 1))
    sc.pp.pca(ad, n_comps=n_comp, mask_var="highly_variable")
    sc.pp.neighbors(ad, n_neighbors=15, n_pcs=n_comp)
    sc.tl.leiden(ad, resolution=0.8, key_added="cl", flavor="igraph",
                 n_iterations=2, directed=False)

    rows = {}
    for cl in ad.obs["cl"].cat.categories:
        sub = ad[ad.obs["cl"] == cl]
        detail = {}
        for ct, genes in MOUSE_MARKERS.items():
            present = [g for g in genes if g in ad.var_names]
            if present:
                detail[ct] = float(as_dense(sub[:, present].X).mean())
        rows[cl] = detail
    mdf = pd.DataFrame(rows).T
    # Annotation rule: ABSOLUTE mean log-expression per cell type, not a
    # cross-cluster z-score. z-scoring normalises each cell type by its own
    # across-cluster spread, which rewards a marker panel that is uniformly
    # moderate (neurons here, 0.23-2.37) and buries a panel with a large dynamic
    # range (oligodendrocytes, 0.14-4.12). On this dataset that mislabelled every
    # oligodendrocyte cluster as unassigned. Absolute scores reflect the biology:
    # an oligodendrocyte cluster has MBP/PLP1 at 3-4 log units, others below 1.
    vals = mdf.values
    order = np.argsort(vals, axis=1)
    best_i = order[:, -1]
    second_v = (vals[np.arange(len(vals)), order[:, -2]] if vals.shape[1] > 1
                else np.zeros(len(vals)))
    best_v = vals[np.arange(len(vals)), best_i]
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(second_v > 0, best_v / second_v, np.inf)
    label = pd.Series(mdf.columns[best_i], index=mdf.index)
    ok = (best_v >= MIN_SCORE) & (ratio >= RATIO_ANN)
    label = label.where(pd.Series(ok, index=mdf.index), "unassigned")
    print("annotation (absolute score, ratio rule):", flush=True)
    print(pd.DataFrame({"label": label, "best": best_v.round(2),
                        "ratio": np.round(ratio, 2),
                        "n": ad.obs["cl"].value_counts().sort_index()}).to_string(), flush=True)
    ad.obs["cl"] = ad.obs["cl"].astype(str)
    ad.obs["celltype"] = ad.obs["cl"].map({str(k): v for k, v in label.items()})
    print("cluster composition:", ad.obs["celltype"].value_counts().to_dict(), flush=True)

    # pseudo-CPM profiles per cell type
    prof = {}
    for ct in sorted(ad.obs["celltype"].dropna().unique()):
        if ct == "unassigned":
            continue
        sub = ad[ad.obs["celltype"] == ct]
        # Pseudobulk must be built in LINEAR space. Averaging log1p values and
        # rescaling compresses dynamic range so hard that every detected gene gets
        # a similar weight, which destroys the signature and made NNLS fits collapse
        # (r2 ~ 0.36 with two cell types at exactly zero).
        if "counts" in ad.layers:
            cnt = sub.layers["counts"]
            lib = float(np.asarray(cnt.sum()).ravel()[0]) if cnt.shape[0] else 0.0
            if lib <= 0:
                continue
            vec = np.asarray(cnt.sum(0)).ravel() / lib * 1e6
        else:
            lin = np.expm1(np.asarray(sub.X))
            mean_lin = lin.mean(0)
            tot = mean_lin.sum()
            if tot <= 0:
                continue
            vec = mean_lin / tot * 1e6
        prof[ct] = pd.Series(vec, index=ad.var_names)
    sig_all = pd.DataFrame(prof)
    print(f"cell types: {list(sig_all.columns)}, each with {sig_all.shape[0]} genes", flush=True)

    markers, per_ct = [], {}
    for ct in sig_all.columns:
        own = sig_all[ct]
        others = sig_all.drop(columns=[ct]).max(axis=1)
        ok = (own >= MIN_CPM) & (own >= RATIO * others)
        cand = own[ok].sort_values(ascending=False).head(TOP_PER_TYPE)
        per_ct[ct] = list(cand.index)
        for g, v in cand.items():
            markers.append({"celltype": ct, "gene": g, "pseudo_cpm": float(v),
                            "max_other": float(others[g])})
        print(f"  {ct}: {len(cand)} markers", flush=True)

    mdf2 = pd.DataFrame(markers)
    genes = sorted(set(mdf2["gene"])) if len(mdf2) else []
    sig = sig_all.loc[genes]
    sig.to_csv(out / "reference_mouse_signature_cpm.tsv", sep="\t")
    mdf2.to_csv(out / "reference_mouse_markers.tsv", sep="\t", index=False)

    meta = {
        "source": "GSE60361 (Zeisel 2015), mouse cortex/CA1, whole-cell SMART-seq",
        "n_cells_used": int(ad.n_obs),
        "celltypes": list(sig.columns),
        "n_signature_genes": int(sig.shape[0]),
        "n_markers_per_celltype": {k: len(v) for k, v in per_ct.items()},
        "units": "pseudo-CPM (per-cell-type mean expression rescaled to 1e6)",
        "count_model": "count-like" if is_counts else "values treated as normalised already",
        "selection_rule": f"pseudoCPM_own >= {MIN_CPM} and >= {RATIO}x max(other), top {TOP_PER_TYPE}",
        "why_this_reference": "same species + same compartment as the bulk target; removes cross-species and nuclear-depletion biases",
        "caveat": [
            "Full-length SMART-seq vs bulk RNA-seq still differs in 3' bias and dynamic range; not the same platform.",
            "Cortex/CA1 composition differs from whole hippocampus; only the per-cell-type PROFILES are used, not the proportions.",
        ],
    }
    (out / "reference_mouse_meta.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nsignature: {sig.shape[0]} genes x {sig.shape[1]} cell types -> results/reference_mouse_signature_cpm.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
