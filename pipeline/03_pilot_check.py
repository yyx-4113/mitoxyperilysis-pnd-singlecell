#!/usr/bin/env python3
"""Stage 3 pilot: validate the snRNA code path on ONE complete donor (N1).

This is a CODE-PATH CHECK, not a biological result: one donor, no group comparison.
It reports signature coverage in snRNA, which is the main feasibility risk
(snRNA under-detects cytoplasmic/mitochondrial transcripts).

Usage: python 03_pilot_check.py <config.yaml>
Output: results/stage3_pilot_N1_qc.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import yaml

MARKERS = {
    "microglia": ["P2RY12", "CX3CR1", "TMEM119", "C1QA", "C1QB"],
    "neuron": ["SNAP25", "SYT1", "RBFOX3", "NEFL", "STMN2"],
    "astrocyte": ["AQP4", "GFAP", "SLC1A2", "GJA1"],
    "oligodendrocyte": ["MBP", "PLP1", "MOBP", "MOG"],
    "OPC": ["PDGFRA", "OLIG1", "SOX10"],
    "endothelial": ["FLT1", "CLDN5", "PECAM1"],
}


def main() -> None:
    cfg = yaml.safe_load(Path("config/central_config.yaml").read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"])
    raw = ws / cfg["paths"]["raw_dir"] / "GSE291019"
    prefix = "GSM8827637_N1"
    up = pd.read_csv(ws / "results/mps_v0_up.tsv", sep="\t")["human_symbol"].astype(str).str.upper().tolist()
    dn = pd.read_csv(ws / "results/mps_v0_down.tsv", sep="\t")["human_symbol"].astype(str).str.upper().tolist()

    ad = sc.read_10x_mtx(str(raw), prefix=f"{prefix}_", var_names="gene_symbols", make_unique=True)
    ad.var_names = ad.var_names.astype(str).str.upper()
    ad.var["mt"] = ad.var_names.str.startswith("MT-")
    n_raw = int(ad.n_obs)
    sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    kept = ad[(ad.obs["n_genes_by_counts"] >= 200) & (ad.obs["pct_counts_mt"] < 20)].copy()

    sc.pp.normalize_total(kept, target_sum=1e4)
    sc.pp.log1p(kept)
    up_p = [g for g in up if g in kept.var_names]
    dn_p = [g for g in dn if g in kept.var_names]
    sc.tl.score_genes(kept, up_p, score_name="MPS_up", random_state=0)
    sc.tl.score_genes(kept, dn_p, score_name="MPS_down", random_state=0)
    kept.obs["MPS_v0"] = kept.obs["MPS_up"] - kept.obs["MPS_down"]

    scores = {}
    for ct, genes in MARKERS.items():
        present = [g for g in genes if g in kept.var_names]
        if not present:
            continue
        x = kept[:, present].X
        x = np.asarray(x.todense()) if hasattr(x, "todense") else np.asarray(x)
        z = (x - x.mean(0)) / np.maximum(x.std(0), 1e-9)
        scores[ct] = z.mean(1)
    sdf = pd.DataFrame(scores, index=kept.obs_names)
    kept.obs["celltype"] = sdf.idxmax(axis=1).astype(str)

    out = {
        "purpose": "CODE-PATH CHECK ONLY; one donor, no group comparison, no biological claim",
        "donor": prefix, "n_cells_raw": n_raw, "n_cells_after_qc": int(kept.n_obs),
        "median_genes_per_cell": float(np.median(kept.obs["n_genes_by_counts"])),
        "median_pct_mt": float(np.median(kept.obs["pct_counts_mt"])),
        "signature_genes_total": {"up": len(up), "down": len(dn)},
        "signature_genes_detected": {"up": len(up_p), "down": len(dn_p)},
        "signature_detection_pct": {
            "up": round(100 * len(up_p) / len(up), 2),
            "down": round(100 * len(dn_p) / len(dn), 2),
        },
        "MPS_v0_distribution": {
            "mean": float(kept.obs["MPS_v0"].mean()),
            "sd": float(kept.obs["MPS_v0"].std()),
            "p05": float(kept.obs["MPS_v0"].quantile(0.05)),
            "p95": float(kept.obs["MPS_v0"].quantile(0.95)),
        },
        "celltype_counts": kept.obs["celltype"].value_counts().to_dict(),
        "caveat": "snRNA under-detects cytoplasmic/mitochondrial transcripts; low coverage is expected and is not evidence of pathway absence.",
    }
    (ws / cfg["paths"]["results_dir"] / "stage3_pilot_N1_qc.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
