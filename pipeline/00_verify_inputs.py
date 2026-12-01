#!/usr/bin/env python3
"""Stage 0 - verify GSE235046 raw files and emit an unambiguous count matrix.

Why this exists: the GEO count table ships columns named like `2544278_YW001`
(NUM accession), NOT treatment labels. Mapping treatment from column-name regex
silently fails. The authoritative treatment labels live in the series matrix
(`!Sample_title` / `!Sample_characteristics_ch1`). This script joins them by
column order after asserting the column count, and fails loudly on mismatch.

Usage: python 00_verify_inputs.py <config.yaml>
Outputs:
  data/processed/GSE235046_counts_symbol.tsv  (geneSymbol x 15 samples)
  data/processed/GSE235046_sample_map.tsv     (column, GSM, title, group)
  results/stage0_verification.json
"""

from __future__ import annotations

import gzip
import hashlib
import json
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import yaml


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_series_matrix(path: Path) -> dict[str, list[str]]:
    rows: dict[str, list[str]] = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("!Sample_"):
                continue
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            key = parts[0].lstrip("!")
            rows.setdefault(key, [])
            rows[key].extend(parts[1:])
    return rows


def main() -> None:
    if len(sys.argv) < 2:
        raise SystemExit("Need: config.yaml")
    cfg = yaml.safe_load(Path(sys.argv[1]).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"])
    raw = ws / cfg["paths"]["raw_dir"]
    proc = ws / cfg["paths"]["processed_dir"]
    out = ws / cfg["paths"]["results_dir"]
    proc.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)

    disc = cfg["datasets"]["discovery"]
    count_path = raw / disc["count_file"]
    matrix_path = raw / "GSE235046_series_matrix.txt.gz"
    for p in (count_path, matrix_path):
        if not p.exists():
            raise FileNotFoundError(p)

    count = pd.read_csv(count_path, sep="\t", compression="gzip", dtype=str)
    meta = read_series_matrix(matrix_path)
    titles = meta["Sample_title"]
    gsms = meta["Sample_geo_accession"]
    # Characteristics rows share one key; split back into blocks of n samples.
    chars = meta.get("Sample_characteristics_ch1", [])
    n = len(titles)
    blocks = [chars[i:i + n] for i in range(0, len(chars), n)]
    treatments = [b for b in blocks if len(b) == n
                  and all(str(x).startswith("treatment:") for x in b)]
    if not treatments:
        raise ValueError("No treatment row found in series matrix")
    tr = [str(x).replace("treatment:", "").strip() for x in treatments[0]]
    if len(titles) != len(gsms) or len(titles) != len(tr):
        raise ValueError(f"Metadata length mismatch: titles={len(titles)} gsm={len(gsms)} treatment={len(tr)}")

    ann_cols = [c for c in count.columns if c in ("geneID", "geneSymbol", "bioType", "annotationLevel")]
    sample_cols = [c for c in count.columns if c not in ann_cols]
    if len(sample_cols) != len(titles):
        raise ValueError(f"Column/sample mismatch: count has {len(sample_cols)} sample cols, matrix has {len(titles)}")
    if "geneSymbol" not in count.columns:
        raise ValueError("geneSymbol column absent; cannot build symbol matrix")

    symbol = count["geneSymbol"].astype(str).str.strip()
    if (symbol == "").any() or (symbol == "NA").any():
        raise ValueError("Blank/NA gene symbols present")
    mat = count[sample_cols].apply(pd.to_numeric, errors="raise")
    mat.index = symbol
    dups = int(mat.index.duplicated().sum())
    if dups:
        mat = mat[~mat.index.duplicated(keep="first")]

    expected = {"Media": 3, "CS": 3, "LPS": 3, "LPS+CS": 3, "LPS+CS+Torin": 3}
    observed = dict(Counter(tr))
    if observed != expected:
        raise ValueError(f"Design mismatch: expected {expected}, observed {observed}")

    mapping = pd.DataFrame({
        "count_column": sample_cols,
        "GSM": gsms,
        "Sample_title": titles,
        "group": tr,
    })
    mapping["R_level"] = mapping["group"].map({
        "Media": "Media", "CS": "CS", "LPS": "LPS",
        "LPS+CS": "LPSCS", "LPS+CS+Torin": "LPSCSTorin",
    })
    if mapping["R_level"].isna().any():
        raise ValueError("Unmapped treatment group")

    mat_path = proc / "GSE235046_counts_symbol.tsv"
    map_path = proc / "GSE235046_sample_map.tsv"
    mat.to_csv(mat_path, sep="\t")
    mapping.to_csv(map_path, sep="\t", index=False)

    verification = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "accession": disc["accession"],
        "inputs": [
            {"path": str(count_path), "bytes": count_path.stat().st_size, "sha256": sha256(count_path)},
            {"path": str(matrix_path), "bytes": matrix_path.stat().st_size, "sha256": sha256(matrix_path)},
        ],
        "design_observed": observed,
        "design_expected": expected,
        "design_pass": observed == expected,
        "n_genes_raw": int(len(count)),
        "n_genes_after_symbol_dedup": int(mat.shape[0]),
        "n_duplicate_symbols_removed": dups,
        "biotype_top": count["bioType"].value_counts().head(8).to_dict() if "bioType" in count else {},
        "libsize_min": int(mat.sum(axis=0).min()),
        "libsize_max": int(mat.sum(axis=0).max()),
        "mapping_source": "series_matrix !Sample_characteristics_ch1 (treatment:)",
        "outputs": {"counts": str(mat_path), "sample_map": str(map_path)},
        "note": ("Column names in the GEO count table are numeric accessions, not treatment labels; "
                 "group assignment is derived solely from the series matrix in sample-column order."),
    }
    (out / "stage0_verification.json").write_text(
        json.dumps(verification, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(verification, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
