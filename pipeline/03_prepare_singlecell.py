#!/usr/bin/env python3
"""Stage 3a - read a pre-specified 6-donor subset of GSE291019 (10x snRNA) into h5ad.

Subset rule is FIXED by GEO sample order: N1,N2,N3 (non-POD) and D1,D2,D3 (POD).
NOT a random sample: selection-bias caveat must accompany any result.

Usage: python 03_prepare_singlecell.py <config.yaml>
Outputs: data/processed/GSE291019_subset6.h5ad, results/stage3a_subset_verification.json
"""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import yaml

SAMPLES = {
    "GSM8827637_N1": "non-POD",
    "GSM8827638_N2": "non-POD",
    "GSM8827639_N3": "non-POD",
    "GSM8827646_D1": "POD",
    "GSM8827647_D2": "POD",
    "GSM8827648_D3": "POD",
}
# Simplified marker panels; assignment by highest mean z-scored panel score.
# This is an exploratory annotation, NOT a published cell-type reference.
MARKERS = {
    "microglia": ["P2RY12", "CX3CR1", "TMEM119", "C1QA", "C1QB"],
    "neuron": ["SNAP25", "SYT1", "RBFOX3", "NEFL", "STMN2"],
    "astrocyte": ["AQP4", "GFAP", "SLC1A2", "GJA1"],
    "oligodendrocyte": ["MBP", "PLP1", "MOBP", "MOG"],
    "OPC": ["PDGFRA", "OLIG1", "SOX10"],
    "endothelial": ["FLT1", "CLDN5", "PECAM1"],
}


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    cfg = yaml.safe_load(Path("config/central_config.yaml").read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"])
    raw = ws / cfg["paths"]["raw_dir"] / "GSE291019"
    proc = ws / cfg["paths"]["processed_dir"]
    out = ws / cfg["paths"]["results_dir"]
    proc.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)

    blocks = []
    qc = []
    for prefix, group in SAMPLES.items():
        files = [raw / f"{prefix}_{s}" for s in ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")]
        missing = [str(f) for f in files if not f.exists()]
        if missing:
            raise FileNotFoundError("Missing: " + ", ".join(missing))
        a = sc.read_10x_mtx(str(raw), prefix=f"{prefix}_", var_names="gene_symbols", make_unique=True)
        a.obs["donor"] = prefix
        a.obs["group"] = group
        a.var_names = a.var_names.astype(str).str.upper()
        a.var["mt"] = a.var_names.str.startswith("MT-")
        qc.append({
            "donor": prefix, "group": group, "n_cells": int(a.n_obs), "n_genes": int(a.n_var),
            "median_genes_per_cell": float(np.median(np.asarray((a.X > 0).sum(axis=1)).ravel())),
            "total_counts": int(np.asarray(a.X.sum()).ravel()[0]),
            "sha256_matrix": sha256(files[2]),
        })
        blocks.append(a)

    adata = ad.concat(blocks, label=None, join="outer", index_unique=None)
    adata.var_names = adata.var_names.astype(str).str.upper()
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    adata = adata[(adata.obs["n_genes_by_counts"] >= 200) & (adata.obs["pct_counts_mt"] < 20)].copy()

    # Exploratory marker-based annotation on log-normalised data.
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    scores = {}
    for ct, genes in MARKERS.items():
        present = [g for g in genes if g in adata.var_names]
        if not present:
            continue
        tmp = adata[:, present].X
        z = (tmp - tmp.mean(axis=0)) / np.maximum(tmp.std(axis=0), 1e-9)
        scores[ct] = np.asarray(z.mean(axis=1)).ravel()
    sdf = pd.DataFrame(scores, index=adata.obs_names)
    adata.obs["celltype"] = sdf.idxmax(axis=1).astype(str)
    adata.obs["celltype_score_margin"] = (sdf.max(axis=1) - np.sort(sdf.values, axis=1)[:, -2]).values

    dest = proc / "GSE291019_subset6.h5ad"
    adata.write_h5ad(dest)
    ver = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "accession": "GSE291019", "subset_rule": "first 3 non-POD + first 3 POD by GEO order",
        "selection_bias": "NOT random; feasibility subset only, no disease-effect claim",
        "per_donor": qc,
        "n_cells_after_qc": int(adata.n_obs), "n_var": int(adata.n_var),
        "celltypes": adata.obs["celltype"].value_counts().to_dict(),
        "groups": adata.obs["group"].value_counts().to_dict(),
        "annotation": "marker-panel z-score argmax; exploratory, not reference-based",
        "output": str(dest),
    }
    (out / "stage3a_subset_verification.json").write_text(
        json.dumps(ver, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(ver, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
