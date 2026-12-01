#!/usr/bin/env python
"""Stage 7b - GSE222430 depth + specificity controls for the four-arm rule.

Identical logic to Stage 6c (16_gse267933_sensitivity.py), applied to the
sevoflurane-alone arm:
  A. Depth-matched thinning: if Sevo libraries sampled more transcripts per cell,
     any multi-gene AND rule loosens automatically. Binomial thinning to a common
     UMI target removes that.
  B. Detection-matched null: draw replacement gene sets whose per-sample detection
     rates match the four real arms, then re-run the same rule. If the observed
     Sevo/Air ratio sits inside that null, the "signal" is not module-specific.
"""
from __future__ import annotations

import argparse
import gzip
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import yaml

ACC = "GSE222430"
CORE = ["Tlr2", "Tlr4", "Tlr7", "Tlr8", "Myd88", "Bax", "Bak1", "Bid", "Rictor", "Ninj1"]
ARM_A = ["Tlr2", "Tlr4", "Tlr7"]   # any of
ARM_B = ["Myd88"]
ARM_C = ["Bax", "Bak1", "Bid"]     # any of
ARM_D = ["Rictor"]

SAMPLES = {
    "Air1": ("GSM6923198", "mCtrl-1", "Air"),
    "Air2": ("GSM6923199", "mCtrl-2", "Air"),
    "Air3": ("GSM6923200", "mCtrl-3", "Air"),
    "Sevo1": ("GSM6923201", "mSEV-1", "Sevo"),
    "Sevo2": ("GSM6923202", "mSEV-2", "Sevo"),
    "Sevo3": ("GSM6923203", "mSEV-3", "Sevo"),
}


def perm_p(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    obs = np.mean(a) - np.mean(b)
    pool = np.concatenate([a, b])
    n = len(a)
    d = np.array([np.mean(pool[list(s)]) - np.mean(pool[[i for i in range(len(pool))
                                                         if i not in s]])
                  for s in itertools.combinations(range(len(pool)), n)])
    return obs, float((np.abs(d) >= abs(obs) - 1e-12).mean())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("config", nargs="?", default="config/central_config.yaml")
    ap.add_argument("--n-null", type=int, default=200)
    ap.add_argument("--seed", type=int, default=20261204)
    ap.add_argument("--top-k", type=int, default=20)
    args = ap.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    raw = ws / cfg["paths"]["raw_dir"] / ACC
    out = ws / cfg["paths"]["results_dir"]
    grp_of = {k: v[2] for k, v in SAMPLES.items()}

    md = pd.read_csv(out / f"{ACC}_cell_metadata.tsv", sep="\t", index_col=0)
    mg_names = set(md.index[md["celltype_cluster"] == "microglia"])
    print(f"microglia in metadata: {len(mg_names)}")

    dg = (md[md["celltype_cluster"] == "microglia"]
          .groupby(["sample", "group"])
          .agg(n=("n_genes_by_counts", "size"),
               median_genes=("n_genes_by_counts", "median"),
               median_umi=("total_counts", "median")).reset_index())
    g_diff, g_p = perm_p(dg.loc[dg.group == "Sevo", "median_genes"],
                         dg.loc[dg.group == "Air", "median_genes"])
    u_diff, u_p = perm_p(dg.loc[dg.group == "Sevo", "median_umi"],
                         dg.loc[dg.group == "Air", "median_umi"])

    det, core_cnt, umis, kept = {}, {}, {}, {}
    for name, (g, tag, _grp) in SAMPLES.items():
        stem = raw / f"{g}_{tag}"
        f = pd.read_csv(f"{stem}.features.tsv.gz", sep="\t", header=None, dtype=str)
        f = f.iloc[:, :3] if f.shape[1] >= 3 else f
        f.columns = ["ensembl", "symbol", "ftype"][:f.shape[1]]
        bc = [x.strip() for x in gzip.open(f"{stem}.barcodes.tsv.gz", "rt").read().split()]
        m = scipy.io.mmread(f"{stem}.matrix.mtx.gz").tocsr()
        idx = np.array([i for i, b in enumerate(bc) if f"{name}_{b}" in mg_names])
        sym = f["symbol"].to_numpy()
        sub = m[:, idx]
        d = pd.DataFrame(np.asarray(sub.T.todense()) > 0, columns=sym)
        d = d.loc[:, ~d.columns.duplicated()]
        det[name] = d
        umis[name] = np.asarray(sub.sum(axis=0)).ravel()
        crow = [i for i, s in enumerate(sym) if s in CORE]
        cdf = pd.DataFrame(np.asarray(m[crow][:, idx].T.todense()), columns=sym[crow])
        core_cnt[name] = cdf.loc[:, ~cdf.columns.duplicated()]
        kept[name] = int(len(idx))
        print(f"  {name}: {len(idx)} microglia, {det[name].shape[1]} genes, "
              f"{umis[name].sum()/1e6:.1f}M UMI", flush=True)

    detrates = pd.DataFrame({k: v.mean(axis=0) for k, v in det.items()}).groupby(level=0).max()

    def permissive_bool(cols_a, cols_b, cols_c, cols_d, name):
        d = det[name]

        def any_of(cols):
            present = [c for c in cols if c in d.columns]
            if not present:
                return np.zeros(len(d), bool)
            return d[present].any(axis=1).to_numpy()

        def one(cols):
            c = cols[0]
            return d[c].to_numpy() if c in d.columns else np.zeros(len(d), bool)

        return any_of(cols_a) & one(cols_b) & any_of(cols_c) & one(cols_d)

    def per_sample(fn):
        rows = []
        for name in SAMPLES:
            pr = fn(name)
            rows.append({"sample": name, "group": grp_of[name],
                         "n_microglia": int(len(pr)), "n": int(pr.sum()),
                         "frac": float(pr.mean())})
        return pd.DataFrame(rows)

    obs_df = per_sample(lambda n: permissive_bool(ARM_A, ARM_B, ARM_C, ARM_D, n))
    obs_df.to_csv(out / f"{ACC}_executable_observed.tsv", sep="\t", index=False)
    o_c = float(obs_df.loc[obs_df.group == "Air", "frac"].mean())
    o_s = float(obs_df.loc[obs_df.group == "Sevo", "frac"].mean())
    o_ratio = o_s / o_c if o_c > 0 else np.nan
    o_diff, o_p = perm_p(obs_df.loc[obs_df.group == "Sevo", "frac"],
                         obs_df.loc[obs_df.group == "Air", "frac"])

    def thin(sample, target, rng):
        df = core_cnt[sample]
        p = np.clip(target / np.maximum(umis[sample], 1), 0, 1)
        return pd.DataFrame(rng.binomial(df.to_numpy(), p[:, None]),
                            columns=df.columns, index=df.index)

    def rule_from(df):
        a = df[[c for c in ARM_A if c in df.columns]].gt(0).any(axis=1).to_numpy()
        b = df[ARM_B[0]].gt(0).to_numpy()
        c = df[[c for c in ARM_C if c in df.columns]].gt(0).any(axis=1).to_numpy()
        d = df[ARM_D[0]].gt(0).to_numpy()
        return a & b & c & d

    dm_rows = []
    for t in [3000, 5000, 7000]:
        rng = np.random.default_rng(args.seed + t)
        rows = []
        for name in SAMPLES:
            pr = rule_from(thin(name, t, rng))
            rows.append({"sample": name, "group": grp_of[name], "target_umi": t,
                         "n_microglia": int(len(pr)), "frac": float(pr.mean()),
                         "n": int(pr.sum())})
        d_ = pd.DataFrame(rows)
        df_, p_ = perm_p(d_.loc[d_.group == "Sevo", "frac"],
                         d_.loc[d_.group == "Air", "frac"])
        dm_rows.append({
            "target_umi": t,
            "control_mean": float(d_.loc[d_.group == "Air", "frac"].mean()),
            "sevo_mean": float(d_.loc[d_.group == "Sevo", "frac"].mean()),
            "ratio": float(d_.loc[d_.group == "Sevo", "frac"].mean()
                           / max(d_.loc[d_.group == "Air", "frac"].mean(), 1e-12)),
            "diff": float(df_), "perm_p": float(p_),
            "per_sample": d_.round(6).to_dict(orient="records")})

    pool = [g for g in detrates.index
            if g not in CORE and (detrates.loc[g] > 0.005).all()
            and (detrates.loc[g] < 0.995).all()]
    print(f"null candidate pool: {len(pool)} genes")
    logdet = np.log(detrates.loc[pool] + 1e-4)

    def pick_arm(arm, rng):
        tgt = np.log(detrates.loc[[a for a in arm if a in detrates.index]].mean()
                     + 1e-4).to_numpy()
        dist = np.abs(logdet.to_numpy() - tgt).sum(axis=1)
        k = min(args.top_k, len(pool))
        top = np.argsort(dist)[:k]
        n = len(arm)
        chosen = rng.choice(top, size=n, replace=(n > k))
        return [pool[i] for i in chosen]

    null_rows = []
    for it in range(args.n_null):
        rng = np.random.default_rng(args.seed * 1000 + it)
        a = pick_arm(ARM_A, rng)
        b = pick_arm(ARM_B, rng)
        c = pick_arm(ARM_C, rng)
        d_arm = pick_arm(ARM_D, rng)
        df_ = per_sample(lambda n: permissive_bool(a, b, c, d_arm, n))
        cm = float(df_.loc[df_.group == "Air", "frac"].mean())
        sm = float(df_.loc[df_.group == "Sevo", "frac"].mean())
        null_rows.append({"draw": it, "arm_a": "|".join(a), "arm_b": "|".join(b),
                          "arm_c": "|".join(c), "arm_d": "|".join(d_arm),
                          "control_mean": cm, "sevo_mean": sm,
                          "ratio": sm / cm if cm > 0 else np.nan})
    null = pd.DataFrame(null_rows)
    null.to_csv(out / f"{ACC}_null_four_arm.tsv", sep="\t", index=False)
    rn = null["ratio"].dropna().to_numpy()
    pctile = float((rn >= o_ratio).mean()) if len(rn) and not np.isnan(o_ratio) else float("nan")

    res = {
        "stage": "20 / GSE222430 depth and specificity controls",
        "microglia_analysed": kept,
        "depth": {"per_sample": dg.round(2).to_dict(orient="records"),
                  "median_genes_diff_sevo_minus_air": float(g_diff),
                  "median_genes_perm_p": float(g_p),
                  "median_umi_diff": float(u_diff),
                  "median_umi_perm_p": float(u_p),
                  "note": ("positive = more transcripts sampled per cell in Sevo, which "
                           "loosens any multi-gene AND rule")},
        "observed": {"per_sample": obs_df.round(6).to_dict(orient="records"),
                     "control_mean": o_c, "sevo_mean": o_s,
                     "ratio": float(o_ratio), "diff": float(o_diff),
                     "perm_p": float(o_p), "min_attainable_p": 0.1},
        "depth_matched": dm_rows,
        "detection_matched_null": {
            "n_draws": int(len(null)), "pool_size": len(pool), "top_k": args.top_k,
            "null_ratio_median": float(np.nanmedian(rn)) if len(rn) else None,
            "null_ratio_q95": float(np.nanpercentile(rn, 95)) if len(rn) else None,
            "observed_ratio": float(o_ratio) if not np.isnan(o_ratio) else None,
            "percentile_of_observed": pctile,
            # A zero in both groups is NOT "inside the null": the percentile is then
            # computed against a mass of zeros and returns 1.0 trivially. Detect that
            # degeneracy explicitly instead of letting the generic branch mislabel it.
            "degenerate": bool(o_s <= 0 or o_c <= 0 or np.nanmedian(rn) == 0),
            "interpretation": (
                "DEGENERATE: the four-arm rule fires in essentially no cell in either "
                "group and in most detectability-matched null draws (null median 0). At "
                "~278 microglia per library and ~0.08 expected positives, this metric "
                "carries no information in either direction; the required cell count is "
                "quantified in 19_gse222430_sc.py (four_arm_power)."
                if (o_s <= 0 or o_c <= 0 or np.nanmedian(rn) == 0) else
                "observed ratio sits inside the null of equally detectable gene sets - "
                "no module specificity"
                if len(rn) and pctile > 0.05 else
                "observed ratio exceeds the 95th percentile of matched null draws - "
                "module is not interchangeable with equally detectable genes")},
        "caveats": ["n=3 vs 3; minimum attainable two-sided p is 0.10.",
                    "Downsampling discards real signal along with the bias.",
                    "The null matches detectability, not co-expression structure."],
    }
    (out / f"{ACC}_sensitivity.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False, default=float), encoding="utf-8")

    pd.set_option("display.width", 240)
    print("\n=== depth (microglia) ===")
    print(dg.round(1).to_string(index=False))
    print(f"median genes diff {g_diff:+.0f} (p={g_p:.2f}); UMI diff {u_diff:+.0f} (p={u_p:.2f})")
    print("\n=== observed four-arm ===")
    print(obs_df.round(5).to_string(index=False))
    print(f"ratio {o_ratio:.3f}  perm p={o_p:.2f}")
    print("\n=== depth-matched ===")
    print(pd.DataFrame(dm_rows)[["target_umi", "control_mean", "sevo_mean", "ratio",
                                 "diff", "perm_p"]].round(5).to_string(index=False))
    print(f"\n=== null (n={len(null)}) === median {np.nanmedian(rn):.3f} "
          f"q95 {np.nanpercentile(rn, 95):.3f} observed {o_ratio:.3f} pctile {pctile:.3f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
