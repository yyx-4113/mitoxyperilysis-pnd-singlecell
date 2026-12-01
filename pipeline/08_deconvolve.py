#!/usr/bin/env python3
"""Stage 8 - deconvolution engine (NNLS) with explicit fit diagnostics.

Takes a signature matrix (genes x cell types, CPM) and a bulk expression matrix
(genes x samples, CPM or TPM or counts) and estimates cell-type proportions.

What it does NOT hide
---------------------
NNLS will always return proportions, even for a target the reference cannot
describe. So every sample also gets:
  r2        coefficient of determination of the reconstruction
  residual  median |observed - reconstructed| / observed
  cond      condition number of the signature (collinearity between cell types)
A high-proportion estimate with low r2 is meaningless, and is flagged.

Gene bridging: `--case-fold` matches human UPPER symbols to mouse Title-case
symbols 1:1 without an ortholog table. This is an approximation; the match rate
is reported so the reader can judge it. It does not fix cross-species magnitude
differences - use 07_validate_deconvolution.py sigma sweep to bound that error.

Usage:
  python 08_deconvolve.py --sig results/reference_signature_cpm.tsv \
      --bulk data/processed/XXX_expr.tsv --out results/deconv_XXX.tsv [--case-fold]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import nnls


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sig", required=True)
    ap.add_argument("--bulk", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--case-fold", action="store_true",
                    help="bridge human UPPER to mouse Title-case symbols")
    ap.add_argument("--min-cpm", type=float, default=0.0,
                    help="drop genes below this CPM in the bulk before fitting")
    ap.add_argument("--log-fit", action="store_true",
                    help="least squares on log1p scale (degenerates on this data; kept for audit)")
    ap.add_argument("--max-sig-cpm", type=float, default=0.0,
                    help="drop signature genes whose max reference CPM exceeds this; "
                         "hyper-abundant transcripts carry the largest platform bias")
    args = ap.parse_args()

    sig = pd.read_csv(args.sig, sep="\t", index_col=0)
    bulk = pd.read_csv(args.bulk, sep="\t", index_col=0)
    if bulk.shape[0] < bulk.shape[1]:
        print(f"note: bulk looks transposed ({bulk.shape}); transposing")
        bulk = bulk.T

    sig.index = sig.index.astype(str)
    bulk.index = bulk.index.astype(str)
    if args.case_fold:
        sig.index = sig.index.str.upper()
        bulk.index = bulk.index.str.upper()

    common = sig.index.intersection(bulk.index)
    match_rate = len(common) / sig.shape[0]
    print(f"signature genes {sig.shape[0]}, bulk genes {bulk.shape[0]}, "
          f"matched {len(common)} ({100*match_rate:.1f}% of signature)")
    if len(common) < 100:
        raise SystemExit(f"too few common genes ({len(common)}); check identifier casing")
    if len(common) < 0.5 * sig.shape[0]:
        print("WARNING: <50% of signature genes matched; results are fragile")

    S = sig.loc[common].values.astype(float)
    if args.max_sig_cpm > 0:
        keep_g = sig.loc[common].max(axis=1) <= args.max_sig_cpm
        S = sig.loc[common][keep_g].values.astype(float)
        common = common[keep_g.values]
        print(f"after max-sig-cpm {args.max_sig_cpm}: {len(common)} genes retained")
    cond = float(np.linalg.cond(S))
    S_norm = S / np.maximum(S.sum(axis=0, keepdims=True), 1e-9)  # per-celltype scaling

    rows, diag = [], {}
    for sample in bulk.columns:
        y = bulk.loc[common, sample].values.astype(float)
        if args.min_cpm > 0:
            keep = y >= args.min_cpm
            if keep.sum() < 100:
                diag[sample] = {"status": "skipped", "reason": "too few expressed genes"}
                continue
            Sn, yy = S_norm[keep], y[keep]
        else:
            Sn, yy = S_norm, y
        if args.log_fit:
            from scipy.optimize import least_squares

            def resid(p):
                return np.log1p(Sn @ p) - np.log1p(yy)

            x0 = np.full(Sn.shape[1], 1.0 / Sn.shape[1])
            fit = least_squares(resid, x0, bounds=(0, 1), max_nfev=400)
            est = fit.x
        else:
            est, _ = nnls(Sn, yy)
        tot = est.sum()
        prop = est / tot if tot > 0 else est
        recon = Sn @ est
        if args.log_fit:
            a, b = np.log1p(yy), np.log1p(recon)
        else:
            a, b = yy, recon
        ss_res = float(((a - b) ** 2).sum())
        ss_tot = float(((a - a.mean()) ** 2).sum())
        r2 = 1 - ss_res / ss_tot if ss_tot > 0 else np.nan
        resid = float(np.median(np.abs(a - b) / np.maximum(np.abs(a), 1e-9)))
        rows.append({"sample": sample, **{c: float(p) for c, p in zip(sig.columns, prop)}})
        diag[sample] = {"r2": r2, "median_rel_residual": resid,
                        "n_genes_used": int(len(yy)),
                        "low_fit_flag": bool(r2 is not None and r2 < 0.5)}

    out = pd.DataFrame(rows)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)

    meta = {
        "signature": args.sig, "bulk": args.bulk,
        "case_fold_bridging": bool(args.case_fold),
        "match_rate_of_signature": round(match_rate, 4),
        "n_genes_fitted": int(len(common)),
        "signature_condition_number": cond,
        "per_sample_diagnostics": diag,
        "caveat": [
            "NNLS returns proportions even when the reference cannot describe the target; read r2 before any proportion.",
            "Proportions are relative composition, not absolute cell numbers.",
            "The snRNA reference has a ~148x cytoplasmic depletion; transfer to whole-cell bulk carries a per-gene bias bounded by the sigma sweep in deconvolution_validation.json.",
        ],
    }
    json.dump(meta, open(Path(args.out).with_suffix(".diag.json"), "w", encoding="utf-8"),
              indent=2, ensure_ascii=False)
    print(out.round(3).to_string(index=False))
    print(f"\nwrote {args.out}")
    for s, d in diag.items():
        if d.get("r2") is not None:
            print(f"  {s}: r2={d['r2']:.3f}, cond={cond:.1f}"
                  + ("  [LOW FIT]" if d["low_fit_flag"] else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
