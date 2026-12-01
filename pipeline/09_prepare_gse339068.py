#!/usr/bin/env python3
"""Stage 9 - prepare GSE339068 (mouse hippocampus, aged, tibial fracture PND model)
as a deconvolution target.

Why this dataset
----------------
It is the only mouse PND hippocampus dataset found that provides a gene-level
count matrix with >=5 replicates per group:
  Control n=5, PND (tibial fracture + isoflurane) n=5, PND+PCN n=5.
The PCN arm is a treatment group and is excluded here.

Gene identifiers are Ensembl; MGI's MRK_ENSEMBL.rpt supplies the symbol map.
Duplicate symbols are summed. Counts are converted to CPM, which matches the
reference's pseudo-CPM scale (both are relative, so global scale cancels in the
NNLS fit).

Usage: python 09_prepare_gse339068.py [config.yaml]
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml


def main() -> int:
    cfg_p = sys.argv[1] if len(sys.argv) > 1 else "config/central_config.yaml"
    cfg = yaml.safe_load(Path(cfg_p).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"])
    raw = ws / cfg["paths"]["raw_dir"]
    proc = ws / cfg["paths"]["processed_dir"] if "processed_dir" in cfg["paths"] else ws / "data/processed"
    proc.mkdir(parents=True, exist_ok=True)

    counts = pd.read_csv(raw / "GSE339068_count.txt.gz", sep="\t", index_col=0)
    print(f"count matrix: {counts.shape} (genes x samples)")

    mgi = pd.read_csv(raw / "MRK_ENSEMBL.rpt", sep="\t", header=None, usecols=[1, 5],
                      names=["symbol", "ensembl"], dtype=str)
    mgi = mgi[mgi["ensembl"].str.startswith("ENSMUSG")].drop_duplicates("ensembl")
    emap = dict(zip(mgi["ensembl"], mgi["symbol"]))
    print(f"MGI map entries: {len(emap)}")

    idx = counts.index.astype(str)
    symbols = pd.Series([emap.get(g.split(".")[0]) for g in idx], index=idx)
    mapped = symbols.notna()
    print(f"genes mapped to symbol: {int(mapped.sum())}/{len(idx)} "
          f"({100*mapped.mean():.1f}%)")

    df = counts.loc[mapped].copy()
    df.index = symbols[mapped].values
    df = df.groupby(level=0).sum()
    print(f"after symbol collapse: {df.shape[0]} genes")

    keep = [c for c in df.columns if c.startswith(("Con", "PND"))]
    df = df[keep]
    group = ["Control" if c.startswith("Con") else "PND" for c in keep]

    lib = df.sum(axis=0)
    cpm = df.divide(lib, axis=1) * 1e6
    cpm = cpm.loc[cpm.max(axis=1) >= 1]            # keep low-abundance pathway genes
    print(f"genes retained (max CPM >= 1): {cpm.shape[0]}")
    print("library sizes (M reads):", ", ".join(f"{c}:{lib[c]/1e6:.1f}" for c in keep))

    cpm.to_csv(proc / "GSE339068_expr.tsv", sep="\t")
    pd.DataFrame({"sample": keep, "group": group}).to_csv(
        proc / "GSE339068_meta.tsv", sep="\t", index=False)

    det = (df > 0).sum(axis=0)
    print("genes detected per sample:", ", ".join(f"{c}:{det[c]}" for c in keep))
    print(f"\nwrote {proc/'GSE339068_expr.tsv'} and GSE339068_meta.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
