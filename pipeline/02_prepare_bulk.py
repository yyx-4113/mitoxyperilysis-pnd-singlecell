#!/usr/bin/env python3
"""Stage 2a - convert GEO bulk files into expr.tsv (genes x samples) + meta.tsv.

Handles two verified PND cohorts:
  GSE215410 : mouse hippocampus raw-count xlsx with Symbol column; 2 naive / 2 surgery day3
  GSE163943 : human blood array series matrix (probe IDs) + GPL26963 SOFT probe->symbol map;
              4 POD / 4 control

Usage: python 02_prepare_bulk.py <config.yaml> <GSE215410|GSE163943>
Outputs: data/processed/<GSE>_expr.tsv, data/processed/<GSE>_meta.tsv,
         results/stage2a_<GSE>_verification.json
"""

from __future__ import annotations

import gzip
import hashlib
import json
import sys
from pathlib import Path

import pandas as pd
import yaml


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_series_matrix_meta(path: Path) -> tuple[list[str], list[str]]:
    titles: list[str] = []
    gsms: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                gsms = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
    return titles, gsms


def prepare_gse215410(raw: Path, proc: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    xlsx = raw / "GSE215410_genes.rawcount.anno.xlsx"
    d = pd.read_excel(xlsx, sheet_name="Sheet1", dtype={"#id": str})
    titles, gsms = parse_series_matrix_meta(raw / "GSE215410_series_matrix.txt.gz")
    if not titles:
        raise ValueError("No sample titles in GSE215410 series matrix")

    # Column order in the xlsx is C1,C2,P1,P2; series matrix order is naive1,naive2,surgery1,surgery2.
    count_cols = [c for c in ["C1", "C2", "P1", "P2"] if c in d.columns]
    if len(count_cols) != 4:
        raise ValueError(f"Expected C1,C2,P1,P2 in xlsx, got {count_cols}")
    inferred = ["naive", "naive", "surgery_day3", "surgery_day3"]
    meta = pd.DataFrame({
        "sample": [f"{c}_{t}" for c, t in zip(count_cols, titles)],
        "geo_accession": gsms[:4],
        "series_title": titles[:4],
        "group": inferred,
        "xlsx_column": count_cols,
    })
    if len(meta) != 4:
        raise ValueError(f"Expected 4 samples, got {len(meta)}")

    expr = d[count_cols].apply(pd.to_numeric, errors="coerce")
    expr.index = d["Symbol"].astype(str).str.strip()
    expr = expr[~expr.index.isin(["", "nan", "NA", "-"])]
    expr = expr[~expr.index.duplicated(keep="first")]
    expr.columns = meta["sample"].tolist()
    info = {
        "group_assignment": ("inferred: xlsx columns C1,C2 -> naive; P1,P2 -> surgery day3, "
                             "matched by order to series-matrix !Sample_title"),
        "n_genes_raw": int(len(d)),
        "n_genes_symbol": int(expr.shape[0]),
    }
    return expr, meta, info


def extract_probe_annotations(path: Path, wanted: set[str]) -> pd.DataFrame:
    """Return probe -> (RefSeq ACC, ORF) for GPL26963.

    This platform has NO SYMBOL column (columns: ID, TRANSCRIPT_TYPE, ACC, ORF,
    SOURCE, BUILD, CHROM, STRAND, txStart, txEnd, GENE DESCRIPTION, SPOT_ID), so
    symbol assignment must go through RefSeq accessions.
    """
    rows: list[dict[str, str]] = []
    in_table = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                in_table = True
                header = [h.strip().strip('"') for h in next(fh).rstrip("\n").split("\t")]
                idx = {h: i for i, h in enumerate(header)}
                if "ID" not in idx:
                    raise ValueError(f"ID column absent: {header[:20]}")
                id_i = idx["ID"]
                acc_i = idx.get("ACC")
                orf_i = idx.get("ORF")
                continue
            if not in_table:
                continue
            if line.startswith("!platform_table_end"):
                break
            parts = line.rstrip("\n").split("\t")
            if id_i >= len(parts):
                continue
            pid = parts[id_i].strip().strip('"')
            if pid not in wanted:
                continue
            rows.append({
                "probe": pid,
                "acc": parts[acc_i].strip().strip('"') if acc_i is not None and acc_i < len(parts) else "",
                "orf": parts[orf_i].strip().strip('"') if orf_i is not None and orf_i < len(parts) else "",
            })
    return pd.DataFrame(rows, columns=["probe", "acc", "orf"]).drop_duplicates("probe")


def prepare_gse163943(raw: Path, proc: Path, r_binary: str) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    mx = raw / "GSE163943_series_matrix.txt.gz"
    titles, gsms = parse_series_matrix_meta(mx)
    if len(titles) != 8:
        raise ValueError(f"Expected 8 samples, got {len(titles)}")
    groups = ["POD" if "POD" in t.upper() else "control" for t in titles]
    meta = pd.DataFrame({"sample": gsms, "series_title": titles, "group": groups})

    rows: list[list[str]] = []
    with gzip.open(mx, "rt", encoding="utf-8", errors="replace") as fh:
        started = False
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                started = True
                hdr = next(fh).rstrip("\n").split("\t")
                hdr = [h.strip().strip('"') for h in hdr]
                continue
            if started:
                if line.startswith("!series_matrix_table_end"):
                    break
                rows.append(line.rstrip("\n").split("\t"))
    if not rows:
        raise ValueError("No expression table in GSE163943 series matrix")
    expr_probe = pd.DataFrame([r[1:] for r in rows], index=[r[0].strip().strip('"') for r in rows])
    expr_probe.columns = hdr[1:]
    expr_probe = expr_probe.apply(pd.to_numeric, errors="coerce")

    soft = raw / "GPL26963_family.soft.gz"
    if not soft.exists():
        raise FileNotFoundError(f"{soft} not downloaded yet")
    annot = extract_probe_annotations(soft, set(expr_probe.index))
    annot_path = proc / "GSE163943_probe_annot.tsv"
    annot.to_csv(annot_path, sep="\t", index=False)
    map_path = proc / "GSE163943_probe_symbol.tsv"
    if not map_path.exists() or map_path.stat().st_mtime < annot_path.stat().st_mtime:
        import subprocess
        subprocess.run([r_binary, "pipeline/02_map_probe_symbol.R",
                        str(annot_path), str(map_path)], check=True)
    mdf = pd.read_csv(map_path, sep="\t")
    pmap = dict(zip(mdf["probe"].astype(str), mdf["symbol"].astype(str)))
    expr = expr_probe.loc[expr_probe.index.intersection(pmap)].copy()
    expr.index = [pmap[p] for p in expr.index]
    expr = expr[~expr.index.duplicated(keep="first")]
    expr = expr[~expr.index.isin(["", "nan", "NA", "-"])]
    expr.columns = meta["sample"].tolist()
    info = {
        "n_probes_raw": int(expr_probe.shape[0]),
        "n_probes_mapped": int(len(pmap)),
        "mapping_rate_pct": round(100 * len(pmap) / expr_probe.shape[0], 2),
        "mapping_route": "GPL26963 ACC/ORF -> org.Hs.eg.db REFSEQ -> SYMBOL (R)",
        "n_genes_symbol": int(expr.shape[0]),
        "platform": "GPL26963",
        "group_assignment": "from series matrix !Sample_title (Blood-POD-rep* vs Blood-Ctrl-rep*)",
        "expression_scale": "GEO series matrix values; already log2-like (range checked in scoring)",
    }
    return expr, meta, info


def main() -> None:
    if len(sys.argv) < 3:
        raise SystemExit("Need: config.yaml GSE215410|GSE163943")
    cfg = yaml.safe_load(Path(sys.argv[1]).read_text(encoding="utf-8"))
    which = sys.argv[2]
    ws = Path(cfg["paths"]["workspace"])
    raw, proc, out = ws / cfg["paths"]["raw_dir"], ws / cfg["paths"]["processed_dir"], ws / cfg["paths"]["results_dir"]
    proc.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)

    r_binary = cfg.get("software", {}).get("R_binary") or "Rscript"
    if which == "GSE215410":
        expr, meta, info = prepare_gse215410(raw, proc)
        inputs = [raw / "GSE215410_genes.rawcount.anno.xlsx", raw / "GSE215410_series_matrix.txt.gz"]
    elif which == "GSE163943":
        expr, meta, info = prepare_gse163943(raw, proc, r_binary)
        inputs = [raw / "GSE163943_series_matrix.txt.gz", raw / "GPL26963_family.soft.gz"]
    else:
        raise SystemExit(f"Unknown cohort {which}")

    expr.index = expr.index.astype(str).str.upper()
    expr_path = proc / f"{which}_expr.tsv"
    meta_path = proc / f"{which}_meta.tsv"
    expr.to_csv(expr_path, sep="\t")
    meta.to_csv(meta_path, sep="\t", index=False)
    ver = {
        "accession": which,
        "inputs": [{"path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p)} for p in inputs],
        "groups": meta["group"].value_counts().to_dict(),
        "samples": meta.to_dict("records"),
        "n_genes": int(expr.shape[0]),
        "expr_min": float(expr.min().min()), "expr_max": float(expr.max().max()),
        "outputs": {"expr": str(expr_path), "meta": str(meta_path)},
        **info,
    }
    (out / f"stage2a_{which}_verification.json").write_text(
        json.dumps(ver, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(ver, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
