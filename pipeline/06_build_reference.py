#!/usr/bin/env python3
"""Stage 6 - build a cell-type reference matrix from GSE291019 snRNA-seq.

Output is a signature matrix (genes x cell types, CPM) plus per-donor pseudobulk,
so that deconvolution accuracy can be validated by leave-one-donor-out before any
bulk data is touched.

Design notes
------------
* Cell types come from per-donor Leiden clustering annotated at CLUSTER level
  (per-cell argmax mislabels shallow nuclei; see docs/capability-verdict_v0.4.md).
* Donors are combined by the MEDIAN of per-donor CPM per cell type, so one
  outlier donor cannot define a cell type.
* Signature genes are selected by specificity, not by expression rank alone:
  a gene enters cell type c if CPM_c >= MIN_CPM and CPM_c >= RATIO * max(CPM_other).
  This keeps the matrix discriminative instead of dominated by housekeeping genes.
* CPM is computed on RAW counts, aggregated over nuclei, so depth per nucleus
  does not bias the profile.

Usage: python 06_build_reference.py [config.yaml] [N1,N2,N3]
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

CL_MARKERS = {
    "microglia": ["P2RY12", "TMEM119", "CSF1R", "C1QA", "C1QB", "CX3CR1"],
    "oligodendrocyte": ["MBP", "PLP1", "MOBP", "MOG", "CLDN11"],
    "astrocyte": ["AQP4", "GFAP", "SLC1A2", "GJA1", "ALDH1L1"],
    "neuron": ["SNAP25", "RBFOX3", "SYT1", "NEFL", "STMN2"],
    "OPC": ["PDGFRA", "CSPG4", "OLIG1", "SOX10"],
    "endothelial": ["CLDN5", "PECAM1", "FLT1", "VWF"],
    "pericyte": ["PDGFRB", "RGS5", "ACTA2", "KCNJ8"],
}

MIN_GENES = 200
MAX_MT = 20.0
MARGIN_MIN = 0.5
MIN_CPM = 20.0
RATIO = 2.0
TOP_PER_TYPE = 300
MIN_DONORS_PER_TYPE = 2


def as_dense(x):
    return np.asarray(x.todense()) if sparse.issparse(x) else np.asarray(x)


def load_donor(raw: Path, prefix: str):
    ad = sc.read_10x_mtx(str(raw), prefix=f"{prefix}_", var_names="gene_symbols",
                         make_unique=True)
    ad.var_names = ad.var_names.astype(str).str.upper()
    ad.var["mt"] = ad.var_names.str.startswith("MT-")
    qc = sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], percent_top=None,
                                    log1p=False, inplace=False)[0]
    ad.obs = ad.obs.join(qc)
    keep = (ad.obs["n_genes_by_counts"] >= MIN_GENES) & (ad.obs["pct_counts_mt"] < MAX_MT)
    return ad[keep].copy()


def cluster_and_annotate(ad):
    ad.layers["counts"] = ad.X.copy()
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)
    sc.pp.highly_variable_genes(ad, n_top_genes=2000)
    n_comp = int(min(30, max(10, ad.n_vars - 1)))
    sc.pp.pca(ad, n_comps=n_comp, mask_var="highly_variable")
    sc.pp.neighbors(ad, n_neighbors=15, n_pcs=n_comp)
    sc.tl.leiden(ad, resolution=0.8, key_added="cl", flavor="igraph",
                 n_iterations=2, directed=False)

    rows = {}
    for cl in ad.obs["cl"].cat.categories:
        sub = ad[ad.obs["cl"] == cl]
        detail = {}
        for ct, genes in CL_MARKERS.items():
            present = [g for g in genes if g in ad.var_names]
            if present:
                detail[ct] = as_dense(sub[:, present].X).mean(0).mean()
        rows[cl] = detail
    mdf = pd.DataFrame(rows).T
    z = (mdf - mdf.mean(axis=0)) / mdf.replace(0, np.nan).std(axis=0).replace(0, np.nan)
    z = z.fillna(0.0)
    top2 = np.sort(z.values, axis=1)[:, -2:]
    margin = top2[:, -1] - top2[:, -2] if z.shape[1] > 1 else np.full(len(z), np.nan)
    label = pd.Series(z.idxmax(axis=1), index=z.index)
    label = label.where(pd.Series(margin, index=z.index) >= MARGIN_MIN, "unassigned")
    ad.obs["cl"] = ad.obs["cl"].astype(str)
    ad.obs["celltype"] = ad.obs["cl"].map({str(k): v for k, v in label.items()})
    return ad


def pseudobulk_cpm(ad, celltype):
    sub = ad[ad.obs["celltype"] == celltype]
    if sub.n_obs == 0:
        return None, 0
    cnt = sub.layers["counts"]
    lib = float(np.asarray(cnt.sum(1)).ravel().sum())
    if lib <= 0:
        return None, 0
    agg = np.asarray(cnt.sum(0)).ravel()
    return pd.Series(agg / lib * 1e6, index=ad.var_names), int(sub.n_obs)


def main() -> int:
    cfg_p = sys.argv[1] if len(sys.argv) > 1 else "config/central_config.yaml"
    cfg = yaml.safe_load(Path(cfg_p).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"])
    raw = ws / cfg["paths"]["raw_dir"] / "GSE291019"
    out = ws / cfg["paths"]["results_dir"]
    manifest = json.loads((raw / "tar_manifest.json").read_text(encoding="utf-8"))

    want = ([x.strip() for x in sys.argv[2].split(",") if x.strip()]
            if len(sys.argv) > 2 else ["N1", "N2", "N3"])

    per_donor_cpm, counts = {}, {}
    for d in want:
        info = manifest["donors"][d]
        ok = all((raw / f).exists() and (raw / f).stat().st_size == manifest["members"][f]["size"]
                 for f in info["files"])
        if not ok:
            print(f"skip {d}: incomplete", flush=True)
            continue
        ad = load_donor(raw, f"{info['gsm']}_{d}")
        ad = cluster_and_annotate(ad)
        prof = {}
        for ct in sorted(ad.obs["celltype"].dropna().unique()):
            if ct == "unassigned":
                continue
            series, n = pseudobulk_cpm(ad, ct)
            if series is not None:
                prof[ct] = series
                counts.setdefault(d, {})[ct] = n
        per_donor_cpm[d] = pd.DataFrame(prof)
        print(f"{d}: {ad.n_obs} nuclei, cell types {list(prof)}", flush=True)

    if not per_donor_cpm:
        raise SystemExit("no donor completed")

    all_ct = sorted({c for df in per_donor_cpm.values() for c in df.columns})
    usable = [c for c in all_ct
              if sum(c in df.columns for df in per_donor_cpm.values()) >= MIN_DONORS_PER_TYPE]
    print(f"cell types usable (>= {MIN_DONORS_PER_TYPE} donors): {usable}", flush=True)

    # median CPM across donors, per cell type
    med = {}
    for ct in usable:
        vals = pd.concat([df[ct].rename(d) for d, df in per_donor_cpm.items()
                          if ct in df.columns], axis=1)
        med[ct] = vals.median(axis=1)
    sig_all = pd.DataFrame(med).fillna(0.0)

    # specificity-based marker selection
    markers, selected = [], {}
    for ct in usable:
        own = sig_all[ct]
        others = sig_all.drop(columns=[ct]).max(axis=1)
        ok = (own >= MIN_CPM) & (own >= RATIO * others)
        cand = own[ok].sort_values(ascending=False).head(TOP_PER_TYPE)
        selected[ct] = list(cand.index)
        for g, v in cand.items():
            markers.append({"celltype": ct, "gene": g, "cpm": float(v),
                            "max_other_cpm": float(others[g]),
                            "specificity": float(v / max(others[g], 1e-9))})
        print(f"  {ct}: {len(cand)} markers", flush=True)

    mdf = pd.DataFrame(markers)
    sig = sig_all.loc[sorted(set(mdf["gene"]))] if len(mdf) else sig_all.iloc[:0]
    pdonor = pd.concat({d: df for d, df in per_donor_cpm.items()}, axis=1)

    sig.to_csv(out / "reference_signature_cpm.tsv", sep="\t")
    mdf.to_csv(out / "reference_markers.tsv", sep="\t", index=False)
    pdonor.to_csv(out / "reference_pseudobulk_per_donor_cpm.tsv", sep="\t")
    meta = {
        "source": "GSE291019 snRNA-seq (Homo sapiens, brain)",
        "donors": want,
        "nuclei_per_donor_celltype": counts,
        "celltypes": usable,
        "n_signature_genes": int(sig.shape[0]),
        "n_markers_per_celltype": {k: len(v) for k, v in selected.items()},
        "selection_rule": f"CPM_own >= {MIN_CPM} and CPM_own >= {RATIO}x max(other cell types), top {TOP_PER_TYPE}",
        "combining_rule": "median of per-donor pseudobulk CPM",
        "caveat": [
            "Reference is snRNA-derived: cytoplasmic transcripts are depleted ~148x (see assay_audit).",
            "Deconvolution accuracy validated on snRNA pseudobulk mixtures; transfer to whole-cell bulk is NOT validated by this step.",
            "Cell types come from cluster-level marker annotation, not from a curated reference atlas.",
        ],
    }
    (out / "reference_meta.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False),
                                            encoding="utf-8")
    print(f"\nsignature: {sig.shape[0]} genes x {sig.shape[1]} cell types -> results/reference_signature_cpm.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
