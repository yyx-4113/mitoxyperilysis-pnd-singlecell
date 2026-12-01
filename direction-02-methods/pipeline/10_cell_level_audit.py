#!/usr/bin/env python3
"""10 - what kind of cell is a four-arm-positive cell?

Why this script exists
----------------------
A conjunction of four detected transcripts selects cells with unusually deep
libraries. Deep libraries also characterise two unwanted populations: cells with a
leaked/ambient transcriptome, and cells that are disintegrating. If the positives are
simply the deepest cells, or disproportionately high in mitochondrial content, then
the readout is selecting library depth or cell stress rather than a state, and the
depth diagnostic is not a nuisance correction but the whole story.

This script answers three questions per library:
  1. are positives deeper than negatives (total UMI, genes detected)?
  2. do positives carry a higher mitochondrial fraction?
  3. how many of the 10 core transcripts does a positive actually carry - is it
     "one per arm and no more" (a threshold artefact) or a genuinely loaded cell?

It also reports, for each positive, how far above the minimum it sits, and the share
of positives that would disappear if a single arm were dropped (a fragility check
that no aggregate ratio shows).

Usage: python 10_cell_level_audit.py [config/central_config.yaml]
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import yaml

CORE = ["Tlr2", "Tlr4", "Tlr7", "Myd88", "Bax", "Bak1", "Bid", "Rictor"]
ARM_A, ARM_B, ARM_C, ARM_D = ["Tlr2", "Tlr4", "Tlr7"], ["Myd88"], ["Bax", "Bak1", "Bid"], ["Rictor"]

DATASETS = {
    "GSE267933": {
        "samples": {"C1": "GSM8281758", "C2": "GSM8281759", "C3": "GSM8281760",
                    "S1": "GSM8281761", "S2": "GSM8281762", "S3": "GSM8281763"},
        "tag": "Hippocampus", "sep": "_",
        "group_of": lambda s: "Surgery" if s.startswith("S") else "Control",
    },
    "GSE222430": {
        "samples": {"Air1": ("GSM6923198", "mCtrl-1"), "Air2": ("GSM6923199", "mCtrl-2"),
                    "Air3": ("GSM6923200", "mCtrl-3"), "Sevo1": ("GSM6923201", "mSEV-1"),
                    "Sevo2": ("GSM6923202", "mSEV-2"), "Sevo3": ("GSM6923203", "mSEV-3")},
        "tag": None, "sep": ".",
        "group_of": lambda s: "Sevo" if s.startswith("Sevo") else "Air",
    },
}


def load_sample(raw: Path, stem: str, sep: str):
    feat = pd.read_csv(raw / f"{stem}{sep}features.tsv.gz", sep="\t", header=None,
                       names=["ensembl", "symbol", "ftype"])
    bar = [x.strip() for x in gzip.open(raw / f"{stem}{sep}barcodes.tsv.gz", "rt").read().split()]
    mat = scipy.io.mmread(str(raw / f"{stem}{sep}matrix.mtx.gz")).tocsr()
    return feat["symbol"].to_numpy(), mat, bar


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("config", nargs="?", default="config/central_config.yaml")
    args = ap.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    raw = ws / cfg["paths"]["raw_dir"]
    res = ws / cfg["paths"]["results_dir"]
    out = Path(__file__).resolve().parents[1] / "results"
    out.mkdir(parents=True, exist_ok=True)

    report = {"stage": "10 / cell-level properties of four-arm-positive microglia",
              "question": ("are positives simply the deepest cells, or cells with a "
                           "leaked/dying transcriptome, rather than a distinct state?"),
              "datasets": {}}

    for acc, spec in DATASETS.items():
        md = pd.read_csv(res / f"{acc}_cell_metadata.tsv", sep="\t", index_col=0)
        mg = md[md["celltype_cluster"] == "microglia"]
        per_lib, pools = [], {k: [] for k in
                              ("is_pos", "total_counts", "n_genes", "pct_mt",
                               "n_core", "a_only1", "c_only1")}
        for s, v in spec["samples"].items():
            gsm, tag = v if isinstance(v, tuple) else (v, spec["tag"])
            stem = f"{gsm}_{tag}" if isinstance(v, tuple) else f"{v}_{spec['tag']}_{s}"
            sym, mat, bar = load_sample(raw / acc, stem, spec["sep"])
            idx = np.array([i for i, b in enumerate(bar) if f"{s}_{b}" in mg.index])
            if len(idx) == 0:
                continue
            sub = mat[:, idx]
            first = {}
            for i, g in enumerate(sym):
                first.setdefault(g, i)
            det = {g: np.asarray(sub[first[g]].todense()).ravel() > 0
                   for g in CORE if g in first}
            n = len(idx)
            zero = np.zeros(n, bool)
            a = np.logical_or.reduce([det.get(g, zero) for g in ARM_A])
            b = det.get("Myd88", zero)
            c = np.logical_or.reduce([det.get(g, zero) for g in ARM_C])
            d = det.get("Rictor", zero)
            pos = a & b & c & d
            meta = mg.loc[[f"{s}_{bar[i]}" for i in idx]]
            tot, ng, mt = (meta["total_counts"].to_numpy(),
                           meta["n_genes_by_counts"].to_numpy(),
                           meta["pct_counts_mt"].to_numpy())
            ncore = sum(det[g].astype(int) for g in CORE if g in det)
            row = {"sample": s, "group": spec["group_of"](s), "n_microglia": n,
                   "n_positive": int(pos.sum())}
            if pos.sum() >= 3:
                row.update({
                    "median_total_umi_positive": float(np.median(tot[pos])),
                    "median_total_umi_negative": float(np.median(tot[~pos])),
                    "umi_ratio_pos_over_neg": float(np.median(tot[pos])
                                                    / np.median(tot[~pos])),
                    "median_pct_mt_positive": float(np.median(mt[pos])),
                    "median_pct_mt_negative": float(np.median(mt[~pos])),
                    "median_core_transcripts_in_positive": float(np.median(ncore[pos])),
                    "frac_positives_with_exactly_4_core": float((ncore[pos] == 4).mean()),
                })
            else:
                row.update({k: None for k in
                            ("median_total_umi_positive", "median_total_umi_negative",
                             "umi_ratio_pos_over_neg", "median_pct_mt_positive",
                             "median_pct_mt_negative",
                             "median_core_transcripts_in_positive",
                             "frac_positives_with_exactly_4_core")})
            per_lib.append(row)

            pools["is_pos"].append(pos)
            pools["total_counts"].append(tot)
            pools["n_genes"].append(ng)
            pools["pct_mt"].append(mt)
            pools["n_core"].append(np.asarray(ncore))
            # fragility: a positive whose TLR arm rests on a single transcript, or
            # whose BCL arm does, is one dropout away from being called negative
            n_a = sum(det.get(g, zero).astype(int) for g in ARM_A if g in det)
            n_c = sum(det.get(g, zero).astype(int) for g in ARM_C if g in det)
            pools["a_only1"].append(pos & (np.asarray(n_a) == 1))
            pools["c_only1"].append(pos & (np.asarray(n_c) == 1))

        P = {k: np.concatenate(v) for k, v in pools.items()}
        pos = P["is_pos"]
        summ = {"per_library": per_lib,
                "n_positive_pooled": int(pos.sum()),
                "n_microglia_pooled": int(len(pos))}
        if pos.sum() >= 3:
            summ.update({
                "pooled_umi_ratio_pos_over_neg":
                    float(np.median(P["total_counts"][pos]) / np.median(P["total_counts"][~pos])),
                "pooled_pct_mt_positive": float(np.median(P["pct_mt"][pos])),
                "pooled_pct_mt_negative": float(np.median(P["pct_mt"][~pos])),
                "pooled_median_core_transcripts_in_positive":
                    float(np.median(P["n_core"][pos])),
                "pooled_frac_positives_with_exactly_4_core":
                    float((P["n_core"][pos] == 4).mean()),
                "pooled_frac_positives_single_transcript_tlr_arm":
                    float(P["a_only1"].sum() / pos.sum()),
                "pooled_frac_positives_single_transcript_bcl_arm":
                    float(P["c_only1"].sum() / pos.sum()),
            })
        report["datasets"][acc] = summ
        pd.DataFrame(per_lib).to_csv(out / f"{acc}_positive_cell_audit.tsv", sep="\t",
                                     index=False)
        print(f"\n=== {acc} ===")
        print(pd.DataFrame(per_lib).to_string(index=False))
        if pos.sum() >= 3:
            print(f"  pooled UMI ratio pos/neg  {summ['pooled_umi_ratio_pos_over_neg']:.2f}")
            print(f"  median mito% pos/neg      {summ['pooled_pct_mt_positive']:.2f} / "
                  f"{summ['pooled_pct_mt_negative']:.2f}")
            print(f"  median core transcripts   "
                  f"{summ['pooled_median_core_transcripts_in_positive']:.1f} of 8")
            print(f"  exactly-minimum positives "
                  f"{summ['pooled_frac_positives_with_exactly_4_core']*100:.0f}%")
            print(f"  TLR arm on 1 transcript   "
                  f"{summ['pooled_frac_positives_single_transcript_tlr_arm']*100:.0f}%"
                  f" | BCL arm on 1 transcript "
                  f"{summ['pooled_frac_positives_single_transcript_bcl_arm']*100:.0f}%")

    (out / "positive_cell_audit.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    print(f"\nwrote {out / 'positive_cell_audit.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
