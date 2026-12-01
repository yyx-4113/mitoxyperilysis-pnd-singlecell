#!/usr/bin/env python3
"""Stage 10 - cell-type abundance scoring + pathway machinery in mouse PND hippocampus.

Why not deconvolution
---------------------
NNLS deconvolution of GSE339068 bulk with the GSE60361 (SMART-seq) mouse reference
fails: estimates swing by an order of magnitude across reference-abundance cutoffs
(microglia 0.001-0.044, oligodendrocyte 0.043-0.099), r2 stays at 0.30-0.40, and the
implied composition is implausible for hippocampus. The cause is per-gene platform
bias, not biology: PLP1 is 47,227 CPM in the reference oligodendrocyte profile but
only 1,195 CPM in the bulk, and the PLP1/MBP ratio differs 9x between platforms.

Marker-based scoring (MCP-counter style) avoids solving a mixing equation, so a
gene-specific multiplicative bias cancels: the score is a mean over many markers in
log space, and is only used for RELATIVE comparison between samples.

What this answers
-----------------
Q1  Is the mitoxyperilysis machinery transcribed in PND hippocampus at all?
Q2  Does its expression track microglial abundance across samples?
Q3  Does surgery change microglial abundance and/or machinery expression?

Statistics: donor/animal is the unit, n=5 vs 5. Exact Mann-Whitney (two-sided),
BH-FDR across the 10 core genes. With n=5 vs 5 the smallest attainable two-sided
p is 0.008, so only large effects can reach significance; this is stated, not hidden.

Usage: python 10_pnd_scoring.py [config.yaml]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats

CORE = ["Tlr2", "Tlr4", "Tlr7", "Tlr8", "Myd88", "Bax", "Bak1", "Bid", "Rictor", "Ninj1"]
EXTRA = ["Nlrp3", "Casp1", "Gsdmd", "Aifm1", "Cybb", "Ncf1", "Txnip"]


def mcp_score(logexpr: pd.DataFrame, markers: list[str]) -> pd.Series:
    present = [g for g in markers if g in logexpr.index]
    if len(present) < 5:
        return pd.Series(np.nan, index=logexpr.columns)
    sub = logexpr.loc[present]
    # geometric mean in log space == arithmetic mean of logs
    return sub.mean(axis=0)


def main() -> int:
    cfg_p = sys.argv[1] if len(sys.argv) > 1 else "config/central_config.yaml"
    cfg = yaml.safe_load(Path(cfg_p).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"])
    proc = ws / "data/processed"
    out = ws / cfg["paths"]["results_dir"]

    expr = pd.read_csv(proc / "GSE339068_expr.tsv", sep="\t", index_col=0)
    meta = pd.read_csv(proc / "GSE339068_meta.tsv", sep="\t").set_index("sample")
    # The reference marker table is upper-case (built from upper-cased var_names);
    # MGI symbols are Title case. Normalise the bulk index to match.
    expr.index = expr.index.astype(str).str.upper()
    logexpr = np.log2(expr + 1)

    mk = pd.read_csv(out / "reference_mouse_markers.tsv", sep="\t")
    scores = {}
    for ct, sub in mk.groupby("celltype"):
        markers = list(sub.sort_values("pseudo_cpm", ascending=False)["gene"].head(80))
        scores[ct] = mcp_score(logexpr, markers)
    sc = pd.DataFrame(scores).loc[expr.columns]
    scz = (sc - sc.mean()) / sc.std(ddof=0)

    rows = []
    for gene in CORE + EXTRA:
        key = gene.upper()
        if key not in logexpr.index:
            rows.append({"gene": gene, "status": "not detected", "con_mean": np.nan,
                         "pnd_mean": np.nan, "log2fc": np.nan,
                         "p_mannwhitney": np.nan, "fdr_BH": np.nan})
            continue
        con = logexpr.loc[key, meta.index[meta.group == "Control"]]
        pnd = logexpr.loc[key, meta.index[meta.group == "PND"]]
        p = stats.mannwhitneyu(pnd, con, alternative="two-sided").pvalue
        rho = stats.spearmanr(logexpr.loc[key, sc.index], scz["microglia"]).statistic
        rows.append({
            "gene": gene, "status": "detected",
            "con_mean": float(con.mean()), "pnd_mean": float(pnd.mean()),
            "log2fc": float(pnd.mean() - con.mean()),
            "p_mannwhitney": float(p),
            "rho_with_microglia_score": float(rho),
        })
    tab = pd.DataFrame(rows)
    mask = tab["status"] == "detected"
    tab.loc[mask, "fdr_BH"] = stats.false_discovery_control(
        tab.loc[mask, "p_mannwhitney"].values, method="bh")

    # composition scores by group
    comp = []
    for ct in sc.columns:
        con = scz.loc[meta.index[meta.group == "Control"], ct]
        pnd = scz.loc[meta.index[meta.group == "PND"], ct]
        p = stats.mannwhitneyu(pnd, con, alternative="two-sided").pvalue
        comp.append({"celltype": ct, "con_mean_z": float(con.mean()),
                     "pnd_mean_z": float(pnd.mean()),
                     "delta_z": float(pnd.mean() - con.mean()),
                     "p_mannwhitney": float(p)})
    comp = pd.DataFrame(comp)

    tab.to_csv(out / "GSE339068_pathway_genes.tsv", sep="\t", index=False)
    comp.to_csv(out / "GSE339068_celltype_scores.tsv", sep="\t", index=False)
    scz.to_csv(out / "GSE339068_celltype_scores_per_sample.tsv", sep="\t")

    result = {
        "dataset": "GSE339068 mouse hippocampus, aged, tibial fracture + isoflurane",
        "design": "Control n=5 vs PND n=5 (PCN treatment arm excluded)",
        "unit_of_analysis": "animal",
        "method": "MCP-counter style marker scoring (mean log2 CPM over top-80 cell-type markers), z-scored across samples",
        "why_not_deconvolution": "see docs/deconvolution-status_v0.5.md; NNLS failed (r2 0.30-0.40, threshold-dependent, implausible composition)",
        "detectability_floor": "with n=5 vs 5 the smallest two-sided Mann-Whitney p is 0.008",
        "pathway_genes": tab.replace({np.nan: None}).to_dict(orient="records"),
        "celltype_scores": comp.to_dict(orient="records"),
        "caveat": [
            "Marker scores are RELATIVE abundance proxies, not cell fractions.",
            "Cross-species/cross-platform reference transfer affects marker choice, not the fold change between samples of the same dataset.",
            "Transcript abundance is not pathway activity; no membrane-contact or lysis measurement exists here.",
        ],
    }
    (out / "GSE339068_capability.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")

    pd.set_option("display.width", 200)
    print("=== pathway machinery (log2 CPM) ===")
    print(tab[["gene", "con_mean", "pnd_mean", "log2fc", "p_mannwhitney", "fdr_BH",
               "rho_with_microglia_score"]].round(3).to_string(index=False))
    print("\n=== cell-type abundance scores (z) ===")
    print(comp.round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
