#!/usr/bin/env python3
"""Stage 11 - single-nucleus attribution of the mitoxyperilysis module in PND hippocampus.

Dataset (verified from GEO on 2026-12-01)
------------------------------------------
GSE279516, PMID 42486944, "Excitation-inhibition shift in hippocampal of perioperative
neurocognitive disorders". Mouse, 18 months, hippocampus, nucleus RNA, 10x 3' v3.1,
mm10 + Seurat v5, model = sevoflurane + exploratory laparotomy, harvest day 3.

CRITICAL DESIGN FACT: the series deposits exactly ONE GSM (GSM8574623) with ONE
filtered_feature_matrix.h5, and that sample is the PND arm only. There is no control
library in the public record. Therefore:
  * NO between-group test is possible in this dataset. Every number below is
    DESCRIPTIVE and within one library.
  * The question this dataset CAN answer is attribution, not change: given that the
    GSE339068 bulk showed TLR2/TLR4/NINJ1 up while BAX/BAK1/BID/RICTOR were flat, and
    that microglial and endothelial marker scores were collinear across 10 bulk samples
    (rho 0.94 vs 0.84), single-cell resolution separates those two populations and tells
    us which cells actually carry the transcripts.

Questions
---------
Q1  Which hippocampal cell types carry the 10 core transcripts, and what share of the
    total transcript pool does each type contribute?
Q2  Are core-transcript-positive cells enriched in any one type beyond what that type's
    abundance predicts (binomial test on p, not on cells)?
Q3  Do the module members co-occur in the SAME cell, or are they split across cells
    (which would mean no single cell can run the pathway)?
Q4  Nuclear/cytoplasmic stripping audit: snRNA drops cytoplasmic transcripts, so a low
    detection rate must be read against the stripping factor, not as absence of biology.

Statistics
----------
No group comparison. Fractions get Wilson 95% CI. Enrichment uses an exact binomial
test with p = cell-type share of all nuclei; because cells within one library are not
independent, p-values are reported as descriptive effect measures only, never as
inferential evidence (pseudoreplication guard from config). BH-FDR is applied within
the 10-gene family purely for triage ordering and is labelled as such.

Usage: python 11_gse279516_sc.py [config/central_config.yaml] [--resolution 1.0]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import yaml
from scipy import stats

sc.settings.verbosity = 1

CORE = ["Tlr2", "Tlr4", "Tlr7", "Tlr8", "Myd88", "Bax", "Bak1", "Bid", "Rictor", "Ninj1"]
EXTRA = ["Nlrp3", "Casp1", "Gsdmd", "Aifm1", "Cybb", "Ncf1", "Txnip"]

# Canonical mouse hippocampal markers. One list per compartment; used as ABSOLUTE
# mean-expression evidence (not z-argmax, which collapsed oligodendrocytes to
# "unassigned" in the GSE60361 reference build - see docs/mouse-pnd-capability_v0.6.md).
MARKERS = {
    "microglia": ["Cx3cr1", "P2ry12", "Tmem119", "C1qa", "C1qb", "C1qc", "Csf1r",
                  "Hexb", "Itgam", "Aif1", "Ctss", "Trem2"],
    "border_macrophage": ["Mrc1", "Lyve1", "Cd163", "Pf4", "Ms4a7", "Ly6c2"],
    "astrocyte": ["Aqp4", "Gfap", "Slc1a2", "Gja1", "Aldh1l1", "Slc1a3", "Sox9"],
    "oligodendrocyte": ["Plp1", "Mbp", "Mog", "Cldn11", "Mag", "Mobp", "Cnp"],
    "opc": ["Pdgfra", "Cspg4", "Sox10", "Olig1", "Olig2", "Lhfpl3"],
    "neuron_excitatory": ["Slc17a7", "Camk2a", "Satb2", "Tbr1", "Nrgn", "Neurod6"],
    "neuron_inhibitory": ["Gad1", "Gad2", "Slc32a1", "Dlx1", "Dlx2", "Pvalb", "Sst"],
    "endothelial": ["Cldn5", "Pecam1", "Flt1", "Ly6c1", "Esam", "Slco1a4"],
    "pericyte_vsmc": ["Pdgfrb", "Rgs5", "Kcnj8", "Abcc9", "Des", "Acta2"],
    "ependymal": ["Foxj1", "Hdc", "Tmem212", "Dnah12", "S100b"],
    "choroid_plexus": ["Ttr", "Folr1", "Kl", "Prlr", "Otx2"],
}

# Compartment grouping used for the "can a single cell run it" synthesis
COMPARTMENT = {
    "microglia": "myeloid", "border_macrophage": "myeloid",
    "astrocyte": "glia_other", "oligodendrocyte": "glia_other", "opc": "glia_other",
    "neuron_excitatory": "neuron", "neuron_inhibitory": "neuron",
    "endothelial": "vascular", "pericyte_vsmc": "vascular",
    "ependymal": "barrier_other", "choroid_plexus": "barrier_other",
}


def wilson(k: int, n: int, z: float = 1.959963985) -> tuple[float, float]:
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def annotate(ad: sc.AnnData) -> tuple[pd.Series, pd.DataFrame]:
    """Absolute-mean-expression annotation with a margin requirement."""
    ev = {}
    for ct, genes in MARKERS.items():
        present = [g for g in genes if g in ad.var_names]
        if len(present) < 3:
            continue
        ev[ct] = np.asarray(ad[:, present].X.mean(axis=1)).ravel()
    evdf = pd.DataFrame(ev, index=ad.obs_names)
    # Sort so the winner and runner-up are known for the margin test
    order = np.argsort(-evdf.values, axis=1)
    cols = evdf.columns.to_numpy()
    top = evdf.values[np.arange(len(evdf)), order[:, 0]]
    second = evdf.values[np.arange(len(evdf)), order[:, 1]]
    label = pd.Series(cols[order[:, 0]], index=ad.obs_names)
    margin = pd.Series(top - second, index=ad.obs_names)
    # Absolute floor: a nucleus must express its own markers at a real level, and the
    # winner must beat the runner-up by a margin. Both gates are recorded, not hidden.
    label = label.where((top >= 0.10) & (margin >= 0.05), "unassigned")
    return label, evdf


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("config", nargs="?", default="config/central_config.yaml")
    ap.add_argument("--resolution", type=float, default=1.0)
    ap.add_argument("--min-genes", type=int, default=200)
    ap.add_argument("--max-pct-mt", type=float, default=5.0)
    args = ap.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    raw = ws / cfg["paths"]["raw_dir"] / "GSE279516"
    out = ws / cfg["paths"]["results_dir"]
    h5 = raw / "GSM8574623_filtered_feature_matrix.h5"
    if not h5.exists():
        cands = list(raw.glob("*filtered_feature_matrix.h5"))
        if not cands:
            print(f"FATAL: no filtered_feature_matrix.h5 under {raw}", file=sys.stderr)
            return 2
        h5 = cands[0]

    ad = sc.read_10x_h5(str(h5), gex_only=True)
    ad.var_names_make_unique()
    n_raw_cells, n_raw_genes = ad.shape

    # ---- QC -------------------------------------------------------------
    ad.var["mt"] = ad.var_names.str.lower().str.startswith("mt-")
    ad.var["ribo"] = ad.var_names.str.match(r"^(Rps|Rpl)")
    ad.var["hb"] = ad.var_names.str.match(r"^Hb[ab]-")
    sc.pp.calculate_qc_metrics(ad, qc_vars=["mt", "ribo", "hb"], percent_top=None,
                              log1p=False, inplace=True)

    qc_before = {
        "cells": int(ad.n_obs), "genes": int(ad.n_vars),
        "median_genes_per_nucleus": float(np.median(ad.obs["n_genes_by_counts"])),
        "median_umi_per_nucleus": float(np.median(ad.obs["total_counts"])),
        "median_pct_mt": float(np.median(ad.obs["pct_counts_mt"])),
        "median_pct_ribo": float(np.median(ad.obs["pct_counts_ribo"])),
    }

    mask = ((ad.obs["n_genes_by_counts"] >= args.min_genes)
            & (ad.obs["pct_counts_mt"] <= args.max_pct_mt))
    ad = ad[mask].copy()
    qc_after = {"cells": int(ad.n_obs), "retained_fraction": float(ad.n_obs / n_raw_cells)}

    # ---- nuclear stripping audit (Q4) ------------------------------------
    # Compare a nuclear-retained lncRNA against cytoplasmic/membrane-proximal mRNAs.
    # A high ratio means the assay cannot see the cytoplasm, so low detection of
    # cytoplasmic transcripts is an assay property, not evidence of absence.
    def frac_detected(g: str) -> float:
        if g not in ad.var_names:
            return np.nan
        v = ad[:, g].X
        v = np.asarray(v.todense()).ravel() if hasattr(v, "todense") else np.asarray(v).ravel()
        return float((v > 0).mean())

    malat1 = frac_detected("Malat1")
    cyto_probe = {g: frac_detected(g) for g in ["Actb", "Gapdh", "B2m", "Sst", "Calb1"]}
    cyto_vals = [v for v in cyto_probe.values() if not np.isnan(v)]
    stripping = (malat1 / max(np.mean(cyto_vals), 1e-9)) if not np.isnan(malat1) else np.nan

    # ---- clustering ------------------------------------------------------
    ad.layers["counts"] = ad.X.copy()
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)
    ad.raw = ad
    sc.pp.highly_variable_genes(ad, n_top_genes=2000, batch_key=None)
    work = ad[:, ad.var["highly_variable"]].copy()
    sc.pp.scale(work, max_value=10)
    sc.tl.pca(work, n_comps=min(50, work.n_obs - 1))
    npcs = min(30, work.obsm["X_pca"].shape[1])
    sc.pp.neighbors(work, n_neighbors=15, n_pcs=npcs)
    sc.tl.leiden(work, resolution=args.resolution, key_added="leiden",
                 flavor="igraph", n_iterations=2, directed=False)
    sc.tl.umap(work)
    ad.obs["leiden"] = work.obs["leiden"].values
    ad.obsm["X_umap"] = work.obsm["X_umap"]
    ad.obsm["X_pca"] = work.obsm["X_pca"][:, :npcs]  # only the PCs the graph used

    label, evdf = annotate(ad)
    ad.obs["celltype"] = label.values
    for c in evdf.columns:
        ad.obs[f"ev_{c}"] = evdf[c].values

    # Cluster-level consensus: a cluster gets the majority label of its nuclei, and the
    # per-cluster purity is recorded so a mixed cluster cannot masquerade as clean.
    cl = (pd.DataFrame({"leiden": ad.obs["leiden"].values, "ct": label.values})
          .groupby("leiden")["ct"]
          .agg(lambda s: s.value_counts().index[0]))
    purity = (pd.DataFrame({"leiden": ad.obs["leiden"].values, "ct": label.values})
              .groupby("leiden")["ct"]
              .agg(lambda s: s.value_counts(normalize=True).iloc[0]))
    ad.obs["celltype_cluster"] = ad.obs["leiden"].map(cl).values

    # ---- Q1: core transcript distribution --------------------------------
    counts = ad.layers["counts"]
    counts = counts.tocsc() if hasattr(counts, "tocsc") else counts

    def gene_counts(g: str) -> np.ndarray:
        if g not in ad.var_names:
            return np.zeros(ad.n_obs)
        v = ad[:, g].layers["counts"]
        return np.asarray(v.todense()).ravel() if hasattr(v, "todense") else np.asarray(v).ravel()

    ct = ad.obs["celltype_cluster"].to_numpy()
    cts = [c for c in MARKERS if c in set(ct)] + (["unassigned"] if "unassigned" in set(ct) else [])
    sizes = pd.Series(ct).value_counts().reindex(cts).fillna(0).astype(int)

    rows = []
    for g in CORE + EXTRA:
        v = gene_counts(g)
        tot = v.sum()
        for c in cts:
            m = ct == c
            n = int(m.sum())
            k = int((v[m] > 0).sum())
            lo, hi = wilson(k, n)
            share = float(v[m].sum() / tot) if tot > 0 else np.nan
            rows.append({
                "gene": g, "celltype": c, "n_cells": n,
                "n_positive": k, "frac_positive": k / n,
                "frac_positive_ci_lo": lo, "frac_positive_ci_hi": hi,
                "mean_count_per_cell": float(v[m].mean()),
                "total_counts": float(v[m].sum()),
                "share_of_gene_counts": share,
                "celltype_share_of_nuclei": float(n / ad.n_obs),
                "enrichment_vs_abundance": (share / (n / ad.n_obs)) if (n > 0 and tot > 0) else np.nan,
            })
    det = pd.DataFrame(rows)
    det["detected_anywhere"] = det.groupby("gene")["total_counts"].transform("sum") > 0

    # ---- Q2: binomial enrichment (descriptive only) ----------------------
    q2 = []
    for g, sub in det.groupby("gene"):
        if sub["total_counts"].sum() == 0:
            continue
        n_tot = int(sub["n_cells"].sum())
        k_tot = int(sub["n_positive"].sum())
        for _, r in sub.iterrows():
            if r["n_cells"] == 0:
                continue
            # p = share of nuclei of this type, i.e. the null that positive cells are
            # drawn at random from the library. Cells are not independent -> the
            # p-value inflates; it is retained only as a ranking device.
            # Null: the k_tot positive nuclei are spread over cell types in proportion
            # to each type's share of all nuclei. Under that null the expected positive
            # rate inside type c is simply the library-wide positive rate.
            p = stats.binomtest(int(r["n_positive"]), k_tot,
                                r["celltype_share_of_nuclei"], alternative="greater").pvalue
            q2.append({"gene": g, "celltype": r["celltype"],
                       "obs_frac": r["frac_positive"],
                       "expected_frac": k_tot / n_tot,
                       "obs_over_expected": (r["frac_positive"] / (k_tot / n_tot))
                       if k_tot > 0 else np.nan,
                       "count_share_over_nucleus_share": r["enrichment_vs_abundance"],
                       "binom_p_descriptive": float(p)})
    q2 = pd.DataFrame(q2)
    if len(q2):
        q2["fdr_BH_descriptive"] = np.nan
        m = q2["binom_p_descriptive"].notna()
        q2.loc[m, "fdr_BH_descriptive"] = stats.false_discovery_control(
            q2.loc[m, "binom_p_descriptive"].values, method="bh")

    # ---- Q3: within-cell co-occurrence ----------------------------------
    # For each cell type, how many nuclei carry >=2, >=3, ... of the 10 core transcripts,
    # and how many carry the minimal effector set (a TLR + Myd88 + Bax/Bak1/Bid + Rictor).
    per_cell_core = {}
    for g in CORE:
        per_cell_core[g] = (gene_counts(g) > 0).astype(int)
    pc = pd.DataFrame(per_cell_core, index=ad.obs_names)
    pc["celltype"] = ct
    pc["n_core_positive"] = pc[CORE].sum(axis=1)
    # Minimal set: signal in (TLR2 or TLR4 or TLR7) AND Myd88 AND (Bax or Bak1 or Bid)
    # AND Rictor. All four arms are required by the mechanism, so all four are required here.
    tlr = pc[["Tlr2", "Tlr4", "Tlr7"]].any(axis=1)
    permiss = tlr & (pc["Myd88"] > 0) & (pc[["Bax", "Bak1", "Bid"]].any(axis=1)) & (pc["Rictor"] > 0)
    pc["minimal_effector_set"] = permiss.astype(int)

    co = []
    for c in cts:
        m = pc["celltype"] == c
        n = int(m.sum())
        if n == 0:
            continue
        sub = pc.loc[m, CORE]
        co.append({
            "celltype": c, "n_cells": n,
            "frac_any_core": float((sub.sum(axis=1) > 0).mean()),
            "frac_ge2_core": float((sub.sum(axis=1) >= 2).mean()),
            "frac_ge3_core": float((sub.sum(axis=1) >= 3).mean()),
            "frac_minimal_effector_set": float(pc.loc[m, "minimal_effector_set"].mean()),
            "n_minimal_effector_set": int(pc.loc[m, "minimal_effector_set"].sum()),
            "mean_core_positive": float(sub.sum(axis=1).mean()),
        })
    co = pd.DataFrame(co)
    size_df = pd.DataFrame({"celltype": sizes.index, "n_nuclei": sizes.values})
    co = co.merge(size_df, on="celltype", how="left")

    # ---- pseudobulk per cell type (nuclear CPM), for cross-check ---------
    pb = {}
    for c in cts:
        m = ct == c
        if m.sum() < 20:
            continue
        tot = np.asarray(ad[m].layers["counts"].sum(axis=0)).ravel()
        lib = tot.sum()
        pb[c] = tot / lib * 1e6 if lib > 0 else tot
    pbdf = pd.DataFrame(pb, index=ad.var_names)

    # ---- write ----------------------------------------------------------
    out.mkdir(parents=True, exist_ok=True)
    det.to_csv(out / "GSE279516_core_detection_by_celltype.tsv", sep="\t", index=False)
    co.to_csv(out / "GSE279516_cooccurrence.tsv", sep="\t", index=False)
    q2.to_csv(out / "GSE279516_enrichment.tsv", sep="\t", index=False)
    pbdf.to_csv(out / "GSE279516_pseudobulk_cpm.tsv", sep="\t")
    comp = (ad.obs.groupby("celltype_cluster").size().rename("n").reset_index())
    comp.to_csv(out / "GSE279516_composition.tsv", sep="\t", index=False)
    ad.obs[["leiden", "celltype", "celltype_cluster", "n_genes_by_counts",
            "total_counts", "pct_counts_mt"]].to_csv(
        out / "GSE279516_cell_metadata.tsv", sep="\t")
    # Cache the processed object so the robustness and figure stages do not re-run QC
    # and clustering (and therefore cannot silently diverge from the primary run).
    proc = ws / cfg["paths"]["processed_dir"]
    proc.mkdir(parents=True, exist_ok=True)
    ad.write_h5ad(proc / "GSE279516_processed.h5ad", compression="gzip")

    result = {
        "dataset": "GSE279516 / GSM8574623",
        "pmid": 42486944,
        "organism": "Mus musculus",
        "tissue": "hippocampus",
        "age": "18 months",
        "assay": "10x 3' v3.1 single-NUCLEUS RNA-seq, mm10",
        "model": "sevoflurane + exploratory laparotomy, day 3",
        "n_libraries": 1,
        "n_gsm": 1,
        "groups_deposited": ["PND"],
        "control_available": False,
        "design_consequence": (
            "Only one PND library is public. No between-group comparison is possible in "
            "this dataset; every statistic below is descriptive and within-library. "
            "It answers attribution (which cells carry the transcripts) but NOT "
            "'more cells vs more transcript per cell'."),
        "qc": {"before": qc_before, "after": qc_after,
               "filters": {"min_genes": args.min_genes, "max_pct_mt": args.max_pct_mt}},
        "nuclear_stripping_audit": {
            "frac_detecting_Malat1": malat1,
            "frac_detecting_cytoplasmic_probes": cyto_probe,
            "stripping_factor_malat1_over_cytoplasmic": stripping,
            "interpretation": (
                "A large factor means cytoplasmic transcripts are depleted by the nuclear "
                "isolation. Low detection of a membrane-proximal transcript (e.g. Tlr4) "
                "must therefore be read as assay-limited, not as absence of expression."),
        },
        "clustering": {"resolution": args.resolution,
                       "n_clusters": int(ad.obs["leiden"].nunique()),
                       "n_pcs_used": int(npcs),
                       "n_neighbors": 15,
                       "cluster_label_purity": {str(k): float(v) for k, v in purity.items()}},
        "composition": comp.to_dict(orient="records"),
        "core_genes": CORE,
        "usage": (
            "python 11_gse279516_sc.py config/central_config.yaml --resolution 1.0"),
        "caveat": [
            "n=1 library: cells are NOT independent replicates. All p-values are "
            "descriptive rankings, not evidence.",
            "snRNA under-samples cytoplasmic and membrane-proximal transcripts.",
            "Transcript presence is not pathway activity; no contact or lysis readout.",
            "Cell-type labels are marker-driven and were not validated by protein or "
            "electrophysiology.",
        ],
    }
    (out / "GSE279516_singlecell.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False, default=float), encoding="utf-8")

    pd.set_option("display.width", 220)
    print("=== QC ===")
    print(json.dumps({"raw": qc_before, "after": qc_after}, indent=2))
    print("\n=== nuclear stripping audit ===")
    print(json.dumps(result["nuclear_stripping_audit"], indent=2, default=float))
    print("\n=== composition (cluster-level labels) ===")
    print(comp.to_string(index=False))
    print("\n=== core transcripts: total counts and top contributing cell type ===")
    tot = det.groupby("gene")[["total_counts", "n_positive"]].sum()
    top_ct = (det[det["total_counts"] > 0]
              .sort_values("total_counts", ascending=False)
              .groupby("gene").head(1)
              .set_index("gene")[["celltype", "total_counts", "share_of_gene_counts"]])
    print(tot.join(top_ct, rsuffix="_top").round(3).to_string())
    print("\n=== co-occurrence ===")
    print(co.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
