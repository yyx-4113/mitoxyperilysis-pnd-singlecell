#!/usr/bin/env python3
"""Stage 15b - is GSE289098 an independent cohort, or the same six libraries?

GSE289098 (PMID 41176600) deposits one integrated matrix with no GSM records. Its
barcodes carry a GEM-well suffix (-1..-6) and its data-processing protocol claims
  Hippocampus_Control_rep1 -> barcode-6, rep2 -> 5, rep3 -> 2,
  Hippocampus_Surgery_rep1 -> 1, rep2 -> 3, rep3 -> 4
If those suffixes map onto GSE267933's six GSMs with identical barcode SETS, the two
accessions are one experiment, and treating them as two cohorts would be
pseudoreplication. This script writes that comparison as an artifact so the claim is
checkable rather than asserted in prose.

Usage: python 15b_verify_duplicate_deposit.py [config/central_config.yaml]
"""

from __future__ import annotations

import gzip
import json
import sys
import urllib.request
from pathlib import Path

import yaml

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/"
GSM = {"C1": "GSM8281758", "C2": "GSM8281759", "C3": "GSM8281760",
       "S1": "GSM8281761", "S2": "GSM8281762", "S3": "GSM8281763"}
# mapping declared by GSE289098 itself
SUFFIX_TO_SAMPLE = {"1": "S1", "2": "C3", "3": "S2", "4": "S3", "5": "C2", "6": "C1"}


def fetch(url: str) -> bytes:
    with urllib.request.urlopen(url, timeout=180) as r:
        return r.read()


def main() -> int:
    cfg = yaml.safe_load(Path(sys.argv[1] if len(sys.argv) > 1
                             else "config/central_config.yaml").read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    out = ws / cfg["paths"]["results_dir"]
    out.mkdir(parents=True, exist_ok=True)

    # ---- GSE267933 per-sample barcodes (strip the 10x "-1") --------------
    sets = {}
    for name, g in GSM.items():
        url = f"{BASE}samples/{g[:-3]}nnn/{g}/suppl/{g}_Hippocampus_{name}_barcodes.tsv.gz"
        txt = gzip.decompress(fetch(url)).decode("utf-8", "replace")
        sets[name] = {x.strip().rsplit("-", 1)[0] for x in txt.split("\n") if x.strip()}

    # ---- GSE289098 integrated barcodes, split by suffix ------------------
    url = (f"{BASE}series/GSE289nnn/GSE289098/suppl/"
           f"GSE289098_filtered_integrated_hippocampal_cell_barcodes.tsv.gz")
    txt = gzip.decompress(fetch(url)).decode("utf-8", "replace")
    by_suffix = {}
    for line in txt.split("\n"):
        line = line.strip()
        if not line:
            continue
        bc, suf = line.rsplit("-", 1)
        by_suffix.setdefault(suf, set()).add(bc)

    rows, all_same = [], True
    for suf, name in SUFFIX_TO_SAMPLE.items():
        a, b = by_suffix.get(suf, set()), sets[name]
        same = a == b
        all_same &= same
        rows.append({"gse289098_suffix": suf, "gse267933_sample": name,
                     "n_gse289098": len(a), "n_gse267933": len(b),
                     "identical_set": bool(same),
                     "jaccard": (len(a & b) / len(a | b)) if (a | b) else None,
                     "n_only_in_gse267933": len(b - a)})

    res = {
        "stage": "15b / duplicate-deposit verification",
        "gse267933": "PMID 39540334, 6 GSMs, per-sample 10x triples",
        "gse289098": "PMID 41176600, 1 integrated matrix, no GSM",
        "declared_mapping_source": "GSE289098 data_processing_protocols.txt.gz",
        "per_sample": rows,
        "all_six_identical": bool(all_same),
        "verdict": ("SAME SIX LIBRARIES - GSE289098 is a re-deposit and must not be "
                    "counted as independent replication" if all_same else
                    "distinct libraries - the two accessions may be treated as "
                    "separate cohorts"),
        "consequence": ("effective n remains 3 vs 3 from one experiment; pooling the two "
                        "accessions would be pseudoreplication"),
    }
    (out / "GSE289098_same_libraries.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False), encoding="utf-8")
    for r in rows:
        print(r)
    print("VERDICT:", res["verdict"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
