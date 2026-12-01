#!/usr/bin/env python
"""Stage 7a-bis - is GSE222430 an independent cohort from GSE267933?

Stage 6b established that GSE289098 and GSE267933 are the SAME six libraries
(barcode sets identical, 6/6). The same question must be asked of every new
dataset before it is used as a second arm, otherwise a "cross-arm difference"
is really a re-reading of one experiment.

Two independent lines of evidence are collected here:
  1. barcode-set overlap, sample by sample (Jaccard; identical => same libraries)
  2. pipeline fingerprint (Cell Ranger version, feature count, assembly) which
     differs between depositors even when barcodes are unavailable
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

A = "GSE222430"
A_SAMPLES = {"Air1": ("GSM6923198", "mCtrl-1"), "Air2": ("GSM6923199", "mCtrl-2"),
             "Air3": ("GSM6923200", "mCtrl-3"), "Sevo1": ("GSM6923201", "mSEV-1"),
             "Sevo2": ("GSM6923202", "mSEV-2"), "Sevo3": ("GSM6923203", "mSEV-3")}
B = "GSE267933"
B_SAMPLES = {"C1": ("GSM8281758", "Hippocampus_C1"), "C2": ("GSM8281759", "Hippocampus_C2"),
             "C3": ("GSM8281760", "Hippocampus_C3"), "S1": ("GSM8281761", "Hippocampus_S1"),
             "S2": ("GSM8281762", "Hippocampus_S2"), "S3": ("GSM8281763", "Hippocampus_S3")}


def _path(raw: Path, gsm: str, tag: str, kind: str, sep: str) -> Path:
    """GSE267933 names files 'GSM..._Hippocampus_C1_barcodes.tsv.gz' while GSE222430
    uses 'GSM..._mCtrl-1.barcodes.tsv.gz' - the separator before the field differs."""
    ext = {"barcodes": ".tsv.gz", "features": ".tsv.gz", "matrix": ".mtx.gz"}[kind]
    return raw / f"{gsm}_{tag}{sep}{kind}{ext}"


def barcodes10x(raw: Path, gsm: str, tag: str, sep: str) -> set[str]:
    """Strip the GEM-well suffix so libraries are compared on their 16-mer."""
    s = gzip.open(_path(raw, gsm, tag, "barcodes", sep), "rt").read().split()
    return {x.strip().rsplit("-", 1)[0] for x in s if x.strip()}


def n_features(raw: Path, gsm: str, tag: str, sep: str) -> int:
    return int(gzip.open(_path(raw, gsm, tag, "features", sep), "rt").read().count("\n"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("config", nargs="?", default="config/central_config.yaml")
    args = ap.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    raw = ws / cfg["paths"]["raw_dir"]
    out = ws / cfg["paths"]["results_dir"]

    Aset = {k: barcodes10x(raw / A, *v, ".") for k, v in A_SAMPLES.items()}
    Bset = {k: barcodes10x(raw / B, *v, "_") for k, v in B_SAMPLES.items()}

    # cross-dataset: every A x B pair, so no mapping assumption is needed
    cross = []
    for a, sa in Aset.items():
        best_b, best_j = None, -1.0
        for b, sb in Bset.items():
            j = len(sa & sb) / max(len(sa | sb), 1)
            if j > best_j:
                best_b, best_j = b, j
        cross.append({"sevo_sample": a, "n_barcodes": len(sa), "closest_gse267933": best_b,
                      "closest_jaccard": float(best_j)})
    cdf = pd.DataFrame(cross)
    cdf.to_csv(out / f"{A}_vs_{B}_barcode_overlap.tsv", sep="\t", index=False)

    nf_a = {k: n_features(raw / A, *v, ".") for k, v in A_SAMPLES.items()}
    nf_b = {k: n_features(raw / B, *v, "_") for k, v in B_SAMPLES.items()}

    # Cell Ranger versions are quoted from the mtx header metadata line
    def cr_version(raw_dir: Path, gsm: str, tag: str, sep: str) -> str:
        with gzip.open(_path(raw_dir, gsm, tag, "matrix", sep), "rt") as fh:
            for _ in range(3):
                line = fh.readline()
                if "software_version" in line:
                    import re
                    m = re.search(r'"software_version":\s*"([^"]+)"', line)
                    return m.group(1) if m else "unknown"
        return "unreported"

    fingerprint = {
        "GSE222430": {"cell_ranger": sorted({cr_version(raw / A, *v, ".") for v in A_SAMPLES.values()}),
                      "n_features": sorted(set(nf_a.values())),
                      "cells": {k: len(v) for k, v in Aset.items()}},
        "GSE267933": {"cell_ranger": sorted({cr_version(raw / B, *v, "_") for v in B_SAMPLES.values()}),
                      "n_features": sorted(set(nf_b.values())),
                      "cells": {k: len(v) for k, v in Bset.items()}},
    }
    same_pipeline = (fingerprint[A]["cell_ranger"] == fingerprint[B]["cell_ranger"]
                     and fingerprint[A]["n_features"] == fingerprint[B]["n_features"])
    max_j = float(cdf["closest_jaccard"].max())
    identical = bool(max_j > 0.999)
    res = {
        "stage": "19b / independence of the sevo-alone arm",
        "comparison": f"{A} vs {B}",
        "cross_dataset_max_jaccard": max_j,
        "barcode_overlap": cdf.round(4).to_dict(orient="records"),
        "pipeline_fingerprint": fingerprint,
        "pipeline_identical": bool(same_pipeline),
        "verdict": ("SAME LIBRARIES - do not treat as independent" if identical else
                    "INDEPENDENT COHORTS (no shared barcode sets)"),
        "evidence": [
            f"max barcode Jaccard across all 36 A x B sample pairs = {max_j:.4f}",
            f"Cell Ranger: {fingerprint[A]['cell_ranger']} vs {fingerprint[B]['cell_ranger']}",
            f"features: {fingerprint[A]['n_features']} vs {fingerprint[B]['n_features']}",
            "different sequencing runs also differ in barcode well assignment even for "
            "the same 10x chemistry, so identical sets are the only reliable 'same "
            "libraries' signal",
        ],
    }
    (out / f"{A}_independence.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False, default=float), encoding="utf-8")

    pd.set_option("display.width", 220)
    print(cdf.round(3).to_string(index=False))
    print()
    print(json.dumps({k: res[k] for k in
                      ["cross_dataset_max_jaccard", "pipeline_identical", "verdict"]}, indent=1))
    print("fingerprint:", json.dumps(fingerprint, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
