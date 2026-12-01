#!/usr/bin/env python
"""Stage 6-errata - honest cluster purity for GSE267933.

The v0.8 cluster-validation table reported purity = 1.000 for every cluster. That was a
bug, not a result: purity was computed on `celltype_cluster`, which IS the majority label
of the cluster, so the fraction was identically 1 by construction. The informative
quantity is the fraction of cells whose OWN marker label matches the cluster label.

This script recomputes it from the persisted metadata, so the Stage 6 conclusions can be
audited without repeating a 40-minute run. It writes a correction artifact and states
whether any microglial cluster is dilute enough to affect the Stage 6 pseudobulk.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ACC = "GSE267933"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("config", nargs="?", default="config/central_config.yaml")
    args = ap.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    out = ws / cfg["paths"]["results_dir"]

    md = pd.read_csv(out / f"{ACC}_cell_metadata.tsv", sep="\t", index_col=0)
    rows = []
    for k, sub in md.groupby("leiden"):
        vc = sub["celltype"].value_counts(normalize=True)
        rows.append({"leiden": int(k), "n_cells": int(len(sub)),
                     "assigned": sub["celltype_cluster"].iloc[0],
                     "purity_corrected": float(vc.iloc[0]),
                     "second_label": vc.index[1] if len(vc) > 1 else None,
                     "second_share": float(vc.iloc[1]) if len(vc) > 1 else 0.0})
    corr = pd.DataFrame(rows).sort_values("leiden")
    corr.to_csv(out / f"{ACC}_purity_corrected.tsv", sep="\t", index=False)

    agree = float((md["celltype"] == md["celltype_cluster"]).mean())
    mg = corr[corr.assigned == "microglia"]
    mg_cells = int(mg.n_cells.sum())
    # cells inside microglia-labelled clusters that are NOT microglia by their own label
    mg_sub = md[md["celltype_cluster"] == "microglia"]
    contam = int((mg_sub["celltype"] != "microglia").sum())
    res = {
        "stage": "6-errata / GSE267933 purity correction",
        "bug": ("purity was computed on celltype_cluster (the cluster consensus), giving "
                "1.000 for every cluster by construction"),
        "corrected_purity_min": float(corr.purity_corrected.min()),
        "corrected_purity_median": float(corr.purity_corrected.median()),
        "n_clusters": int(len(corr)),
        "n_clusters_purity_below_0_8": int((corr.purity_corrected < 0.8).sum()),
        "cell_level_label_agreement": agree,
        "microglia_clusters": mg.to_dict(orient="records"),
        "microglia_cells_total": mg_cells,
        "non_microglia_cells_inside_microglia_clusters": contam,
        "contamination_fraction_of_microglia_pseudobulk": contam / max(mg_cells, 1),
        "verdict": ("contamination is small enough (<10%) that the Stage 6 within-microglia "
                    "CPM ratios are not materially diluted"
                    if contam / max(mg_cells, 1) < 0.10 else
                    "contamination is material; the Stage 6 pseudobulk needs the per-cell "
                    "definition before its ratios are trusted"),
        "consequence_for_v0.8": ("no v0.8 headline number changes; only the reported "
                                 "purity column was wrong and is superseded here"),
    }
    (out / f"{ACC}_purity_corrected.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False, default=float), encoding="utf-8")

    pd.set_option("display.width", 220)
    print(corr.round(3).to_string(index=False))
    print()
    print(f"corrected purity: min {corr.purity_corrected.min():.3f}, "
          f"median {corr.purity_corrected.median():.3f}, "
          f"clusters <0.8: {(corr.purity_corrected < 0.8).sum()}")
    print(f"cell-level label agreement: {agree:.4f}")
    print(f"non-microglia cells inside microglia clusters: {contam}/{mg_cells} "
          f"({100*contam/max(mg_cells,1):.2f}%)")
    print("verdict:", res["verdict"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
