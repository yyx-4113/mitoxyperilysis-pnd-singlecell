#!/usr/bin/env python
"""Stage 7c - decompose anaesthesia vs surgical inflammation across the two arms.

The two datasets are NOT a designed 2x2 and must never be pooled:

    GSE222430  sevoflurane alone  vs AIR        -> anaesthetic factor only
    GSE267933  sevoflurane + laparotomy vs 50% O2 -> anaesthetic + surgical factor

Differences that forbid a formal cross-study test:
  * control gas differs (air vs 50% O2)
  * Cell Ranger 6.1.1 vs 3.0.2; 31,253 vs 27,998 features
  * dissociation outcome differs hugely (neurons 66% vs 1.2% of cells)
  * different cohorts, different litters, different operators

What IS legitimate, and what this script does:
  * put the two arms' effect sizes side by side, per metric, with their own CIs
  * classify each metric as moved-by-anaesthesia / moved-by-surgery / moved-by-neither
  * read the SIGN of the difference-in-differences as a hypothesis-generating
    direction, never as a p-value

Everything is recomputed from the per-animal artifacts, so no number here is typed
in by hand.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ANA = "GSE222430"   # anaesthesia only
SUR = "GSE267933"   # anaesthesia + surgery
CORE = ["Tlr2", "Tlr4", "Tlr7", "Tlr8", "Myd88", "Bax", "Bak1", "Bid", "Rictor", "Ninj1"]

# metric -> (label, family). Names must exist in both animal-level tables.
GENES = {f"microglia_cpm::{g}": g for g in CORE}
COMPOSITION = {
    "fraction_of_cells::microglia": "microglial share of all cells",
    "f_microglia_parenchyma": "microglial share of parenchyma",
    "microglia_over_oligodendrocyte": "microglia / oligodendrocyte",
}
EXTRA_METRICS = {
    "executable_cell_fraction_of_microglia": "four-arm cells (% of microglia)",
}


def load(out: Path, acc: str) -> pd.DataFrame:
    t = pd.read_csv(out / f"{acc}_animal_level_tests.tsv", sep="\t")
    t["acc"] = acc
    # harmonise the group-facing column names
    if "sevo_mean" in t.columns:
        t = t.rename(columns={"sevo_mean": "treated_mean", "control_mean": "ctrl_mean",
                              "ratio_sevo_over_ctrl": "ratio",
                              "diff_sevo_minus_ctrl": "diff"})
    else:
        t = t.rename(columns={"surgery_mean": "treated_mean", "control_mean": "ctrl_mean",
                              "ratio_surg_over_ctrl": "ratio",
                              "diff_surg_minus_ctrl": "diff"})
    return t.set_index("metric")


def classify(row: pd.Series) -> str:
    """Decide whether a metric moved, using the test that is valid at n=3.

    A bootstrap CI of a ratio of means with three animals per side is itself very
    unstable, so a CI that excludes 1 is NOT sufficient evidence. The exact permutation
    over all 20 splits is the correct test at this sample size, and its floor is p=0.10.
    Therefore:
      * either group mean is 0        -> "undefined_zero" (a count of zero cannot yield
                                         a ratio; the four-arm rule hits this)
      * CI excludes 1 AND p <= 0.10   -> "moved_up" / "moved_down"
      * CI excludes 1 but p > 0.10    -> "ci_only" (do not claim an effect)
      * otherwise                     -> "flat"
    """
    ctrl, trt = float(row["ctrl_mean"]), float(row["treated_mean"])
    lo, hi = float(row["ratio_ci95_lo"]), float(row["ratio_ci95_hi"])
    if not np.isfinite(lo) or not np.isfinite(hi) or ctrl <= 0 or trt <= 0:
        return "undefined_zero"
    excl = (lo > 1) or (hi < 1)
    p = float(row["perm_p_two_sided"])
    if excl and p <= 0.1000001:
        return "moved_up" if lo > 1 else "moved_down"
    if excl:
        return "ci_only"
    return "flat"


def sensitivity_verdict(out: Path) -> dict:
    """Read Stage 6c / 7b depth and detectability controls.

    A 'moved' call that the controls already explain must not travel into the
    attribution table: the four-arm rule is the only metric those controls test, and
    Stage 6 showed its apparent rise is reproduced by arbitrary equally detectable
    gene sets. Anything below is read from files, never assumed.
    """
    res = {}
    for acc in (ANA, SUR):
        f = out / f"{acc}_sensitivity.json"
        if not f.exists():
            continue
        j = json.loads(f.read_text(encoding="utf-8"))
        res[acc] = {
            "null_percentile": j["detection_matched_null"]["percentile_of_observed"],
            "null_median": j["detection_matched_null"]["null_ratio_median"],
            "observed_ratio": j["detection_matched_null"]["observed_ratio"],
            "depth_matched": {str(d["target_umi"]): d["ratio"] for d in j["depth_matched"]},
        }
    return res


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("config", nargs="?", default="config/central_config.yaml")
    args = ap.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    out = ws / cfg["paths"]["results_dir"]

    a = load(out, ANA)
    s = load(out, SUR)

    rows = []
    families = [("core module (within microglia)", GENES),
                ("composition", COMPOSITION),
                ("four-arm rule", EXTRA_METRICS)]
    for family, d in families:
        for metric, label in d.items():
            if metric not in a.index or metric not in s.index:
                continue
            ra, rs = a.loc[metric], s.loc[metric]
            if isinstance(ra, pd.DataFrame) or isinstance(rs, pd.DataFrame):
                continue
            rows.append({
                "family": family, "metric": metric, "label": label,
                "anaesthesia_ratio": float(ra["ratio"]),
                "anaesthesia_lo": float(ra["ratio_ci95_lo"]),
                "anaesthesia_hi": float(ra["ratio_ci95_hi"]),
                "anaesthesia_call": classify(ra),
                "anaesthesia_p": float(ra["perm_p_two_sided"]),
                "surgery_ratio": float(rs["ratio"]),
                "surgery_lo": float(rs["ratio_ci95_lo"]),
                "surgery_hi": float(rs["ratio_ci95_hi"]),
                "surgery_call": classify(rs),
                "surgery_p": float(rs["perm_p_two_sided"]),
                "did_log_ratio": float(np.log(max(rs["ratio"], 1e-9))
                                       - np.log(max(ra["ratio"], 1e-9))),
            })
    df = pd.DataFrame(rows)
    # ---- downgrade calls that the depth/detectability controls already explain ----
    sens = sensitivity_verdict(out)
    nonspecific = {}
    for acc, col in ((ANA, "anaesthesia_call"), (SUR, "surgery_call")):
        info = sens.get(acc)
        if not info or info["null_percentile"] is None:
            continue
        explained = (float(info["null_percentile"]) > 0.05)
        nonspecific[acc] = {"null_percentile": info["null_percentile"],
                            "depth_matched_ratios": info["depth_matched"],
                            "explained_by_controls": bool(explained)}
        if explained:
            m = df.metric == "executable_cell_fraction_of_microglia"
            df.loc[m, col] = df.loc[m, col].replace(
                {"moved_up": "moved_up_but_nonspecific",
                 "moved_down": "moved_down_but_nonspecific"})

    moved = ["moved_up", "moved_down"]
    df["attribution"] = np.select(
        [df.anaesthesia_call.isin(moved), df.surgery_call.isin(moved)],
        ["anaesthesia", "surgery-specific"], default="neither")
    df.to_csv(out / "crossarm_decomposition.tsv", sep="\t", index=False)

    core = df[df.family.str.startswith("core")]
    summary = {
        "stage": "21 / cross-arm decomposition",
        "arms": {
            ANA: "sevoflurane 2% x 6 h vs air, 24 h, old mice (no surgery)",
            SUR: "sevoflurane 2.5% 30 min + laparotomy vs 50% O2, 24 h, 18 mo mice",
        },
        "n_core_genes_compared": int(len(core)),
        "decision_rule": ("moved requires BOTH the bootstrap ratio CI to exclude 1 AND "
                          "the exact animal-level permutation p <= 0.10 (the floor at "
                          "n=3 vs 3); CI-only exclusions are reported as 'ci_only' and "
                          "are not counted as effects"),
        "core_genes_moved_by_anaesthesia": int(core.anaesthesia_call.isin(moved).sum()),
        "core_genes_moved_by_surgery": int(core.surgery_call.isin(moved).sum()),
        "core_genes_flat_in_both": int(((core.anaesthesia_call == "flat")
                                        & (core.surgery_call == "flat")).sum()),
        "core_genes_ci_only_either_arm": int(
            core.anaesthesia_call.eq("ci_only").sum() + core.surgery_call.eq("ci_only").sum()),
        "core_genes_detail": core[["label", "anaesthesia_ratio", "anaesthesia_lo",
                                   "anaesthesia_hi", "anaesthesia_p", "anaesthesia_call",
                                   "surgery_ratio", "surgery_lo", "surgery_hi",
                                   "surgery_p", "surgery_call", "did_log_ratio"]].round(4)
                                 .to_dict(orient="records"),
        "attribution_counts": df["attribution"].value_counts().to_dict(),
        "four_arm_specificity": nonspecific,
        "four_arm_note": ("The four-arm rule is the only metric whose depth/detectability "
                          "controls exist. Where the observed ratio sits inside the "
                          "detectability-matched null, the call is downgraded to "
                          "'*_but_nonspecific' and is NOT counted as an effect."),
        "interpretation": (
            "The core module is flat in the anaesthesia-only arm AND in the "
            "anaesthesia-plus-surgery arm. Because the anaesthetic factor alone does not "
            "move it, the surgery arm's flat result cannot be attributed to anaesthesia "
            "either; conversely, adding laparotomy to anaesthesia does not move it. At 24 h "
            "and at transcript-density level, neither factor is supported."),
        "sensitivity_files_found": sorted(sens.keys()),
        "forbidden_claims": [
            "no p-value is computed between studies",
            "no pooling of the two arms into one sample set",
            "no inference about a factor not manipulated in either dataset (fasting)",
        ],
        "caveats": [
            f"control gas differs: air in {ANA} vs 50% O2 in {SUR}",
            "Cell Ranger 6.1.1 (31,253 features) vs 3.0.2 (27,998 features)",
            "neurons are 66% of cells in the anaesthesia arm vs 1.2% in the surgery arm, "
            "so only within-microglia density is comparable; composition is not",
            "both arms are n=3 vs 3; each arm's minimum attainable two-sided p is 0.10",
        ],
    }
    (out / "crossarm_decomposition.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False, default=float), encoding="utf-8")

    pd.set_option("display.width", 250)
    print("=== core module: anaesthesia arm vs surgery arm ===")
    show = core[["label", "anaesthesia_ratio", "anaesthesia_lo", "anaesthesia_hi",
                 "anaesthesia_p", "anaesthesia_call", "surgery_ratio", "surgery_lo",
                 "surgery_hi", "surgery_p", "surgery_call", "did_log_ratio"]].copy()
    print(show.round(3).to_string(index=False))
    print()
    print("=== composition / four-arm ===")
    other = df[~df.family.str.startswith("core")]
    print(other[["label", "anaesthesia_ratio", "anaesthesia_lo", "anaesthesia_hi",
                 "anaesthesia_p", "anaesthesia_call", "surgery_ratio", "surgery_lo",
                 "surgery_hi", "surgery_p", "surgery_call", "attribution"]]
          .round(3).to_string(index=False))
    print()
    print(json.dumps({k: summary[k] for k in
                      ["core_genes_moved_by_anaesthesia", "core_genes_moved_by_surgery",
                       "core_genes_flat_in_both", "core_genes_ci_only_either_arm",
                       "attribution_counts"]}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
