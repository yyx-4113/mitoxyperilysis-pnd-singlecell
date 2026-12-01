#!/usr/bin/env python3
"""Stage 4 - capability analysis (pseudobulk design).

Question: does the PND brain contain cells able to run the mitoxyperilysis
machinery? Answered without relying on the construct validity of MPS-v0.

Why pseudobulk and not per-cell detection
-----------------------------------------
These libraries are shallow: median ~650 UMIs and ~490 genes per nucleus (N1).
At that depth, per-cell detection of any low-abundance transcript is governed by
sequencing depth, not biology, so per-cell detection fractions are invalid here.
We therefore aggregate RAW counts per (donor x cell type) and use CPM, which is
depth-normalised within the aggregate.

Annotation
----------
Per-cell argmax over marker z-scores mislabels shallow nuclei (it called 1357
P2RY12+ microglia "pericyte" in N1). We instead cluster each donor (Leiden) and
annotate CLUSTERS from their pseudobulk marker profile, which is far more robust
to dropout. Clusters with a weak margin are left "unassigned".

Units: the DONOR is the experimental unit. No inferential test is performed at
this sample size; results are descriptive, per donor.

Usage: python 04_capability.py [config.yaml] [N1,N2,D1,...]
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

CORE = ["TLR2", "TLR4", "TLR7", "TLR8", "MYD88", "BAX", "BAK1", "BID", "RICTOR", "NINJ1"]

SUPPORT = {
    "momp_regulators": ["BCL2", "BCL2L1", "MCL1", "PMAIP1", "BBC3"],
    "redox_gsh": ["SOD2", "GCLC", "GCLM", "GSS", "TXN2", "PRDX3", "GPX4", "NQO1"],
    "mtorc2": ["MTOR", "MAPKAP1", "MLST8"],
    "actin_lamellipodia": ["RHOA", "RAC1", "CDC42", "WASF2", "NCKAP1", "CYFIP1",
                           "ACTR2", "ACTR3"],
}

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
MIN_CELLS_CLUSTER = 30
MARGIN_MIN = 0.5
CPM_DETECTED = 10.0


def as_dense(x):
    return np.asarray(x.todense()) if sparse.issparse(x) else np.asarray(x)


def load_donor(raw: Path, prefix: str):
    ad = sc.read_10x_mtx(str(raw), prefix=f"{prefix}_", var_names="gene_symbols",
                         make_unique=True)
    ad.var_names = ad.var_names.astype(str).str.upper()
    ad.var["mt"] = ad.var_names.str.startswith("MT-")
    qc = sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], percent_top=None, log1p=False,
                                    inplace=False)[0]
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

    # cluster-level mean log expression of markers
    rows = {}
    for cl in ad.obs["cl"].cat.categories:
        sub = ad[ad.obs["cl"] == cl]
        scores, detail = {}, {}
        for ct, genes in CL_MARKERS.items():
            present = [g for g in genes if g in ad.var_names]
            if not present:
                continue
            detail[ct] = as_dense(sub[:, present].X).mean(0).mean()
        rows[cl] = detail

    mdf = pd.DataFrame(rows).T  # clusters x celltypes
    z = (mdf - mdf.mean(0)) / mdf.replace(0, np.nan).std(0).replace(0, np.nan)
    z = z.fillna(0.0)
    top2 = np.sort(z.values, axis=1)[:, -2:]
    margin = top2[:, -1] - top2[:, -2] if z.shape[1] > 1 else np.full(len(z), np.nan)
    label = pd.Series(z.idxmax(1), index=z.index)
    label = label.where(pd.Series(margin, index=z.index) >= MARGIN_MIN, "unassigned")

    ad.obs["cl"] = ad.obs["cl"].astype(str)
    mapping = {str(k): v for k, v in label.items()}
    ad.obs["celltype"] = ad.obs["cl"].map(mapping).fillna("unassigned")
    ad.obs["ct_margin"] = ad.obs["cl"].map(dict(zip(label.index, margin)))
    return ad, mapping, z


def pseudobulk_cpm(ad, celltype: str):
    sub = ad[ad.obs["celltype"] == celltype]
    cnt = sub.layers["counts"]
    tot = np.asarray(cnt.sum(1)).ravel()
    lib = float(tot.sum())
    agg = np.asarray(cnt.sum(0)).ravel()
    cpm = agg / lib * 1e6 if lib > 0 else np.zeros_like(agg)
    return pd.Series(cpm, index=ad.var_names), int(sub.n_obs), float(np.median(
        sub.obs["n_genes_by_counts"])), lib


def main() -> int:
    cfg_p = sys.argv[1] if len(sys.argv) > 1 else "config/central_config.yaml"
    cfg = yaml.safe_load(Path(cfg_p).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"])
    raw = ws / cfg["paths"]["raw_dir"] / "GSE291019"
    out_dir = ws / cfg["paths"]["results_dir"]
    manifest = json.loads((raw / "tar_manifest.json").read_text(encoding="utf-8"))

    want = ([x.strip() for x in sys.argv[2].split(",") if x.strip()]
            if len(sys.argv) > 2 else sorted(manifest["donors"]))
    group_of = {d: ("non-POD" if d.startswith("N") else "POD") for d in manifest["donors"]}

    up = pd.read_csv(out_dir / "mps_v0_up.tsv", sep="\t")["human_symbol"].astype(str).str.upper().tolist()
    dn = pd.read_csv(out_dir / "mps_v0_down.tsv", sep="\t")["human_symbol"].astype(str).str.upper().tolist()

    wide, per_donor, skipped = [], {}, []
    for d in want:
        info = manifest["donors"][d]
        ok = all((raw / f).exists() and (raw / f).stat().st_size == manifest["members"][f]["size"]
                 for f in info["files"])
        if not ok:
            skipped.append({"donor": d, "reason": "incomplete member(s)"})
            continue

        ad = load_donor(raw, f"{info['gsm']}_{d}")
        n_qc = int(ad.n_obs)
        if n_qc < 200:
            skipped.append({"donor": d, "reason": f"only {n_qc} cells pass QC"})
            continue
        ad, mapping, zmat = cluster_and_annotate(ad)

        present = [g for g in CORE if g in ad.var_names]
        sup_present = {k: [g for g in v if g in ad.var_names] for k, v in SUPPORT.items()}
        up_p = [g for g in up if g in ad.var_names]
        dn_p = [g for g in dn if g in ad.var_names]

        d_summary = {
            "group": group_of[d], "n_cells_after_qc": n_qc,
            "median_umis": float(np.median(ad.obs["total_counts"])),
            "median_genes": float(np.median(ad.obs["n_genes_by_counts"])),
            "clusters": len(mapping), "cluster_labels": mapping,
            "core_present": present, "core_missing": [g for g in CORE if g not in ad.var_names],
            "celltype_counts": ad.obs["celltype"].value_counts().to_dict(),
            "signature_present": {"up": f"{len(up_p)}/{len(up)}", "down": f"{len(dn_p)}/{len(dn)}"},
        }
        per_donor[d] = d_summary

        for ct in sorted(ad.obs["celltype"].unique()):
            cpm, n_cells, med_genes, lib = pseudobulk_cpm(ad, ct)
            row = {"donor": d, "group": group_of[d], "celltype": ct,
                   "n_cells": n_cells, "median_genes": med_genes, "total_umis": int(lib)}
            for g in present:
                row[f"cpm_{g}"] = float(cpm[g])
            row["core_detected_n"] = int(sum(cpm[g] >= CPM_DETECTED for g in present))
            row["core_cpm_sum"] = float(sum(cpm[g] for g in present))
            for k, genes in sup_present.items():
                row[f"sup_{k}_detected_n"] = int(sum(cpm[g] >= CPM_DETECTED for g in genes))
                row[f"sup_{k}_cpm_sum"] = float(sum(cpm[g] for g in genes))
            row["mps_up_pct_ge10cpm"] = float(100 * sum(cpm[g] >= CPM_DETECTED for g in up_p) / max(len(up_p), 1))
            row["mps_dn_pct_ge10cpm"] = float(100 * sum(cpm[g] >= CPM_DETECTED for g in dn_p) / max(len(dn_p), 1))
            wide.append(row)

        print(f"{d} ({group_of[d]}): {n_qc} cells, {len(mapping)} clusters, "
              f"median UMI {np.median(ad.obs['total_counts']):.0f}", flush=True)
        for cl, lab in mapping.items():
            print(f"    cl{cl} -> {lab} (n={int((ad.obs['cl']==cl).sum())})", flush=True)

    tab = pd.DataFrame(wide)
    tab.to_csv(out_dir / "capability_pseudobulk.tsv", sep="\t", index=False)

    summary = {
        "question": "Does the PND brain contain cells able to run the mitoxyperilysis machinery?",
        "design": "pseudobulk CPM per (donor x cell type); Leiden clusters annotated from cluster-level markers",
        "unit_of_analysis": "donor; no inferential test at this sample size",
        "measurable": {
            "core_genes": CORE,
            "prespecified_cpm_threshold": CPM_DETECTED,
            "not_measurable_in_snRNA": [
                "mitochondria-plasma-membrane contact duration (>20 min): requires live imaging",
                "local lipid peroxidation (BODIPY-C11 / 4-HNE): requires imaging or lipidomics",
                "plasma membrane rupture (NINJ1-dependent LDH/HMGB1 release): requires wet lab",
            ],
        },
        "donors_done": sorted(per_donor), "donors_skipped": skipped,
        "per_donor": per_donor,
        "caveat": [
            "snRNA-seq under-detects cytoplasmic and mitochondrial transcripts; 'not detected' != 'not expressed'.",
            "Depth is low (median ~650 UMIs/nucleus in N1); only pseudobulk CPM is interpretable.",
            "MPS-v0 has no gold-standard calibration; used here only as a coverage sanity check.",
            "Cell types are cluster-level marker assignments, not validated reference mapping.",
        ],
    }
    (out_dir / "capability_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nwrote capability_pseudobulk.tsv ({len(tab)} rows)")
    if skipped:
        print("skipped:", skipped, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
