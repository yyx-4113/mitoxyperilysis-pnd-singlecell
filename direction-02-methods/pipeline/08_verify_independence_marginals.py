#!/usr/bin/env python3
"""08 - independent recomputation of the independence-based expectation.

Why this script exists
----------------------
Audio review of stage 15 and stage 19 found that both compute the "independence"
expectation for the multi-gene arms as the SUM of their member genes' marginal
detection rates:

    indep = marg[Tlr2] + marg[Tlr4] + marg[Tlr7]   # <-- inclusion-exclusion bound
            * marg[Myd88] * (marg[Bax] + marg[Bak1] + marg[Bid]) * marg[Rictor]

P(any of A1..A3) <= sum_i P(Ai), with equality only when the events are mutually
exclusive.  TLR2/TLR4/TLR7 are co-expressed in microglia, so the sum overstates the
union and the expectation is an upper bound, not the quantity section 2.6 defines
("the detection probability of arm a").  Stage 12 (GSE279516) already does it
correctly with an exact empirical union, so the three datasets were mutually
inconsistent.

This script recomputes both quantities from the raw count matrices and writes the
comparison.  Nothing downstream is touched: it reports the size of the defect so
the manuscript can be corrected from evidence rather than from assumption.

Usage: python 08_verify_independence_marginals.py [config/central_config.yaml]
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

ARM_A = ["Tlr2", "Tlr4", "Tlr7"]
ARM_B = ["Myd88"]
ARM_C = ["Bax", "Bak1", "Bid"]
ARM_D = ["Rictor"]

# sample -> (gsm prefix, tissue-tag inside the file name)
DATASETS = {
    "GSE267933": {
        "samples": {"C1": "GSM8281758", "C2": "GSM8281759", "C3": "GSM8281760",
                    "S1": "GSM8281761", "S2": "GSM8281762", "S3": "GSM8281763"},
        "tag": "Hippocampus",
        "sep": "_",
        "group_of": lambda s: "Surgery" if s.startswith("S") else "Control",
    },
    "GSE222430": {
        # GEO names the files mCtrl-1..3 / mSEV-1..3; the analysis names them Air / Sevo.
        "samples": {"Air1": ("GSM6923198", "mCtrl-1"), "Air2": ("GSM6923199", "mCtrl-2"),
                    "Air3": ("GSM6923200", "mCtrl-3"), "Sevo1": ("GSM6923201", "mSEV-1"),
                    "Sevo2": ("GSM6923202", "mSEV-2"), "Sevo3": ("GSM6923203", "mSEV-3")},
        "tag": None,
        "sep": ".",
        "group_of": lambda s: "Sevo" if s.startswith("Sevo") else "Air",
    },
}


def load_sample(raw: Path, stem: str, sep: str = "_"):
    """Return (symbols, csr matrix, barcodes) for one 10x triple.

    `sep` differs by deposit: GSE267933 uses GSMxxxx_Hippocampus_C1_features.tsv.gz,
    GSE222430 uses GSMxxxx_mCtrl-1.features.tsv.gz.
    """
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

    report = {"stage": "08 / exact union vs sum-of-marginals for the independence expectation",
              "question": ("section 2.6 defines p_a as the detection probability of ARM a; "
                           "P(any of several genes) is a union, and the sum of marginals is "
                           "only an upper bound for it"),
              "datasets": {}}

    for acc, spec in DATASETS.items():
        md = pd.read_csv(res / f"{acc}_cell_metadata.tsv", sep="\t", index_col=0)
        mg = set(md.index[md["celltype_cluster"] == "microglia"])
        rows, per_gene = [], {}
        pooled: dict[str, list] = {"any_tlr": [], "any_bcl": [], "myd88": [],
                                   "rictor": [], "rule": []}
        pooled.update({f"gene:{g}": [] for g in ARM_A + ARM_C})
        for s, v in spec["samples"].items():
            if isinstance(v, tuple):
                gsm, tag = v
                stem = f"{gsm}_{tag}"
            else:
                stem = f"{v}_{spec['tag']}_{s}"
            sym, mat, bar = load_sample(raw / acc, stem, spec["sep"])
            keep = np.array([i for i, b in enumerate(bar) if f"{s}_{b}" in mg])
            if len(keep) == 0:
                continue
            sub = mat[:, keep]
            # symbol -> row (duplicates: keep the first, matching the stage 15/19 behaviour
            # of de-duplicating columns by symbol)
            first = {}
            for i, g in enumerate(sym):
                first.setdefault(g, i)
            det = {}
            for g in ARM_A + ARM_B + ARM_C + ARM_D:
                if g in first:
                    det[g] = np.asarray(sub[first[g]].todense()).ravel() > 0
            n = len(keep)
            any_tlr = np.zeros(n, bool)
            for g in ARM_A:
                any_tlr |= det.get(g, np.zeros(n, bool))
            any_bcl = np.zeros(n, bool)
            for g in ARM_C:
                any_bcl |= det.get(g, np.zeros(n, bool))
            rule = (any_tlr & det.get("Myd88", np.zeros(n, bool))
                    & any_bcl & det.get("Rictor", np.zeros(n, bool)))
            p_tlr, p_bcl = float(any_tlr.mean()), float(any_bcl.mean())
            p_my = float(det["Myd88"].mean())
            p_ri = float(det["Rictor"].mean())
            sum_tlr = float(sum(det[g].mean() for g in ARM_A if g in det))
            sum_bcl = float(sum(det[g].mean() for g in ARM_C if g in det))
            rows.append({
                "sample": s, "group": spec["group_of"](s), "n_microglia": n,
                "p_any_tlr_union": p_tlr, "p_any_bcl_union": p_bcl,
                "p_myd88": p_my, "p_rictor": p_ri,
                "sum_tlr_marginals": sum_tlr, "sum_bcl_marginals": sum_bcl,
                "indep_union": p_tlr * p_my * p_bcl * p_ri,
                "indep_sum": sum_tlr * p_my * sum_bcl * p_ri,
                "observed_n": int(rule.sum()), "observed_frac": float(rule.mean()),
            })
            pooled["any_tlr"].append(any_tlr)
            pooled["any_bcl"].append(any_bcl)
            pooled["myd88"].append(det.get("Myd88", np.zeros(n, bool)))
            pooled["rictor"].append(det.get("Rictor", np.zeros(n, bool)))
            pooled["rule"].append(rule)
            for g in ARM_A + ARM_C:
                if g in det:
                    pooled[f"gene:{g}"].append(det[g])
            for g in ARM_A + ARM_C:
                if g in det:
                    per_gene.setdefault(g, {})[s] = float(det[g].mean())

        d = pd.DataFrame(rows)
        # Pooled across all libraries of a dataset - the quantity stages 15/19 quoted.
        P = {k: np.concatenate(v) for k, v in pooled.items() if v}
        pool_p = {k: float(v.mean()) for k, v in P.items()}
        pooled_union = (pool_p["any_tlr"] * pool_p["myd88"]
                        * pool_p["any_bcl"] * pool_p["rictor"])
        pooled_sum = (sum(pool_p[f"gene:{g}"] for g in ARM_A if f"gene:{g}" in pool_p)
                      * pool_p["myd88"]
                      * sum(pool_p[f"gene:{g}"] for g in ARM_C if f"gene:{g}" in pool_p)
                      * pool_p["rictor"])
        obs = float(d.observed_frac.mean())
        mg_per_lib = float(d.n_microglia.mean())
        need5 = 5.0 / pooled_union if pooled_union else None
        report["datasets"][acc] = {
            "per_sample": d.round(8).to_dict(orient="records"),
            "per_gene_detection": {k: {kk: round(vv, 6) for kk, vv in v.items()}
                                   for k, v in per_gene.items()},
            "pooled_arm_detection": {k: round(v, 8) for k, v in pool_p.items()
                                     if not k.startswith("gene:")},
            "pooled_indep_union": pooled_union,
            "pooled_indep_sum": pooled_sum,
            "pooled_sum_over_union": (pooled_sum / pooled_union) if pooled_union else None,
            "mean_indep_union": float(d.indep_union.mean()),
            "mean_indep_sum": float(d.indep_sum.mean()),
            "observed_mean_frac": obs,
            "observed_over_indep_union": obs / pooled_union if pooled_union else None,
            "observed_over_indep_sum": obs / pooled_sum if pooled_sum else None,
            "mean_microglia_per_library": mg_per_lib,
            "expected_positives_per_library_union": pooled_union * mg_per_lib,
            "microglia_needed_for_5_expected_union": need5,
            "fold_short_union": (need5 / mg_per_lib) if need5 else None,
        }
        d.to_csv(out / f"{acc}_independence_marginals.tsv", sep="\t", index=False)
        print(f"\n=== {acc} ===")
        print(d[["sample", "group", "n_microglia", "indep_union", "indep_sum",
                 "observed_n", "observed_frac"]].round(6).to_string(index=False))
        print(f"  pooled union expectation {pooled_union:.8f}")
        print(f"  pooled sum   expectation {pooled_sum:.8f}  "
              f"(x{pooled_sum / pooled_union:.3f} the union value)")
        if pooled_union:
            print(f"  mean microglia/library   {mg_per_lib:.1f}")
            print(f"  expected positives/lib   {pooled_union * mg_per_lib:.4f}")
            print(f"  microglia for 5 expected {need5:.0f}  "
                  f"(fold short {need5 / mg_per_lib:.1f})")
        print(f"  observed mean frac       {obs:.6f}  "
              f"-> observed/union {obs / pooled_union:.2f}, "
              f"observed/sum {obs / pooled_sum:.2f}")

    (out / "independence_marginal_audit.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False, default=float), encoding="utf-8")
    print(f"\nwrote {out / 'independence_marginal_audit.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
