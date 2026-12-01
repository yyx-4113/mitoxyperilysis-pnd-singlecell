#!/usr/bin/env python3
"""Figure 1 (decision path) and Figure 2 (null distributions) for the methods note.

Every displayed number is read from the parent project's result artifacts.
Outputs: figures/fig_detection-rate-matched-null-sets_{flow,null}.{png,pdf}
Run: python pipeline/03_figures.py
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT.parent / "results"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 150,
    "savefig.dpi": 300,
})
INK = "#1a1a1a"
BLUE = "#2c6fbb"
ORANGE = "#d1691f"
TEAL = "#1f7a6b"
PURPLE = "#7a5196"
RED = "#b02a2a"
GREY = "#8a8a8a"


def load(name: str) -> dict:
    with (RES / name).open(encoding="utf-8") as fh:
        return json.load(fh)


s6 = load("GSE267933_sensitivity.json")
s2 = load("GSE222430_sensitivity.json")
sc2 = load("GSE222430_sc.json")
n6 = s6["detection_matched_null"]
n2 = s2["detection_matched_null"]
dm5 = next(x for x in s6["depth_matched"] if x["target_umi"] == 5000)
pwr = sc2["four_arm_power"]

ctrl_pct = s6["observed"]["control_mean"] * 100
surg_pct = s6["observed"]["surgery_mean"] * 100
obs6 = s6["observed"]["ratio"]
floor = s6["observed"]["min_attainable_p"]

nul6 = pd.read_csv(RES / "GSE267933_null_four_arm.tsv", sep="\t")["ratio"].dropna().to_numpy()
nul2_raw = pd.read_csv(RES / "GSE222430_null_four_arm.tsv", sep="\t")["ratio"]
n2_nan = int(nul2_raw.isna().sum())
n2_zero = int((nul2_raw == 0).sum())
nul2 = nul2_raw.dropna().to_numpy()

audit = {
    "figure1": {
        "observed_control_pct": ctrl_pct,
        "observed_surgery_pct": surg_pct,
        "observed_ratio": obs6,
        "permutation_floor": floor,
        "thin5000_ratio": dm5["ratio"],
        "thin5000_p": dm5["perm_p"],
        "null_median": n6["null_ratio_median"],
        "null_q95": n6["null_ratio_q95"],
        "null_percentile": n6["percentile_of_observed"],
        "null_draws": n6["n_draws"],
        "gse222430_expected": pwr["expected_positive_cells_per_library"],
        "gse222430_needed": pwr["microglia_needed_for_5_expected"],
        "gse222430_fold": pwr["fold_short_of_power"],
    },
    "figure2": {
        "gse267933_draws": len(nul6),
        "gse267933_median": float(np.median(nul6)),
        "gse267933_q95": float(np.quantile(nul6, 0.95)),
        "gse267933_observed": obs6,
        "gse267933_percentile": n6["percentile_of_observed"],
        "gse222430_total_draws": int(len(nul2_raw)),
        "gse222430_undefined": n2_nan,
        "gse222430_zero": n2_zero,
        "gse222430_valid": len(nul2),
        "gse222430_null_median": n2["null_ratio_median"],
        "gse222430_observed": n2["observed_ratio"],
        "gse222430_percentile": n2["percentile_of_observed"],
    },
}


def add_box(ax, x, y, w, h, step, title, lines, edge, face):
    patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=0.012",
                           linewidth=1.4, edgecolor=edge, facecolor=face, zorder=2)
    ax.add_patch(patch)
    ax.text(x + 0.018, y + h - 0.032, step, fontsize=9.5, color=edge,
            weight="bold", va="top", zorder=3)
    ax.text(x + 0.018, y + h - 0.062, title, fontsize=11.5, color=INK,
            weight="bold", va="top", zorder=3)
    for i, line in enumerate(lines):
        ax.text(x + 0.018, y + h - 0.100 - i * 0.030, line, fontsize=8.8,
                color="#333333", va="top", zorder=3)
    return patch


def arrow(ax, start, end, color=GREY):
    ax.annotate("", xy=end, xytext=start,
                arrowprops=dict(arrowstyle="-|>", color=color, lw=1.6,
                                shrinkA=2, shrinkB=2), zorder=4)


# ---------------- Figure 1: decision path -------------------------------
fig = plt.figure(figsize=(11.2, 6.4), facecolor="white")
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")
ax.text(0.5, 0.965, "A four-arm co-occurrence rule: three controls before a claim",
        ha="center", va="top", fontsize=15, weight="bold", color=INK)
ax.text(0.5, 0.925, "Public single-cell / single-nucleus data, inference at the animal level",
        ha="center", va="top", fontsize=9.5, color=GREY)

add_box(ax, 0.035, 0.615, 0.43, 0.255, "STEP 1  OBSERVE",
        "Four-arm AND rule in microglia",
        [f"GSE267933: {ctrl_pct:.2f}% \u2192 {surg_pct:.2f}%  (ratio {obs6:.2f})",
         f"3 vs 3 libraries fully separated; exact p = {floor:.2f} (floor)",
         "Looks like the strongest signal in the cohort"],
        BLUE, "#EEF3FA")
add_box(ax, 0.535, 0.615, 0.43, 0.255, "STEP 2  DEPTH-MATCH",
        "Binomial thinning to a common UMI target",
        [f"At 5,000 UMI: ratio {dm5['ratio']:.2f}, p = {dm5['perm_p']:.2f}",
         "Surgery libraries were deeper by "
         f"{s6['depth']['median_genes_diff_surgery_minus_control']:.0f} genes",
         "The apparent increase disappears"],
        ORANGE, "#FDF1E8")
arrow(ax, (0.472, 0.742), (0.528, 0.742))

add_box(ax, 0.035, 0.300, 0.43, 0.255, "STEP 3  NULL SET",
        "Detectability-matched replacement genes",
        [f"{n6['n_draws']} draws; pool {n6['pool_size']:,} genes; top {n6['top_k']}",
         f"Null median {n6['null_ratio_median']:.3f}, q95 {n6['null_ratio_q95']:.3f}",
         f"Observed {obs6:.2f}: upper-tail p={n6['percentile_of_observed']:.2f} (null >= obs)"],
        TEAL, "#EAF5F2")
add_box(ax, 0.535, 0.300, 0.43, 0.255, "STEP 4  POWER FLOOR",
        "Expected positive cells per library",
        [f"GSE222430: {pwr['expected_positive_cells_per_library']:.3f} expected / library",
         f"Need {pwr['microglia_needed_for_5_expected']:,.0f} microglia "
         f"({pwr['fold_short_of_power']:.0f}\u00d7 short)",
         "A zero count is not a negative result"],
        PURPLE, "#F4EEF7")
arrow(ax, (0.70, 0.610), (0.30, 0.557))
arrow(ax, (0.472, 0.427), (0.528, 0.427))

patch = FancyBboxPatch((0.035, 0.075), 0.93, 0.155,
                       boxstyle="round,pad=0.008,rounding_size=0.012",
                       linewidth=1.5, edgecolor=RED, facecolor="#FFF4F4", zorder=2)
ax.add_patch(patch)
ax.text(0.055, 0.205, "VERDICT", fontsize=10, weight="bold", color=RED, va="top", zorder=3)
ax.text(0.055, 0.172,
        "A multi-gene AND rule is not a pathway readout unless depth matching, a "
        "detectability-matched null\nand an expected-count power floor agree. "
        "Transcript conjunctions do not demonstrate protein-level activity: wet-lab validation is required.",
        fontsize=9.3, color=INK, va="top", zorder=3)
ax.text(0.5, 0.032,
        "All values are computational re-analyses of public data; uncertainty = interval estimates, exact permutation p floor, null quantiles.",
        ha="center", fontsize=7.6, color=GREY)

for ext in ("png", "pdf"):
    # PDF embeds a CreationDate by default, which makes every rebuild differ
    # byte-for-byte and would break MANIFEST.sha256. Pin it to nothing.
    fig.savefig(FIG / f"fig_detection-rate-matched-null-sets_flow.{ext}",
                bbox_inches="tight", facecolor="white",
                metadata={"CreationDate": None, "ModDate": None})
plt.close(fig)

# ---------------- Figure 2: null distributions --------------------------
fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.2))

ax = axes[0]
ax.hist(nul6, bins=24, color="#B9C6DA", edgecolor="white", lw=0.5)
ax.axvline(obs6, color=RED, lw=2.0, label=f"observed {obs6:.2f}")
ax.axvline(n6["null_ratio_median"], color=INK, lw=1.0, ls="--",
           label=f"null median {n6['null_ratio_median']:.3f}")
ax.axvline(n6["null_ratio_q95"], color=GREY, lw=1.0, ls=":",
           label=f"q95 {n6['null_ratio_q95']:.3f}")
ax.axvline(1.0, color="#BBBBBB", lw=0.8, ls=":")
ax.set_xlabel("four-arm ratio, surgery / control", fontsize=8.5)
ax.set_ylabel("null draws", fontsize=8.5)
ax.set_title(f"A  GSE267933: {len(nul6)} detectability-matched draws\n"
             f"observed {obs6:.2f}: P(null>=obs)={n6['percentile_of_observed']:.2f} \u2192 no panel specificity",
             fontsize=9, loc="left", color=INK)
ax.legend(fontsize=7.2, frameon=False, loc="upper right")

ax = axes[1]
ax.hist(nul2, bins=np.linspace(-0.05, max(2.8, float(np.max(nul2)) * 1.05), 26),
        color="#B9C6DA", edgecolor="white", lw=0.5)
ax.axvline(n2["observed_ratio"], color=RED, lw=2.0,
           label=f"observed {n2['observed_ratio']:.0f}")
ax.set_xlabel("four-arm ratio, sevoflurane / air", fontsize=8.5)
ax.set_ylabel("defined null draws", fontsize=8.5)
ax.set_title(f"B  GSE222430: degenerate null\n"
             f"{n2_nan}/{len(nul2_raw)} draws undefined, {n2_zero} are zero; "
             f"P(null>=obs)={n2['percentile_of_observed']:.1f} is trivial",
             fontsize=9, loc="left", color=INK)
ax.text(0.98, 0.62,
        f"expected positives = {pwr['expected_positive_cells_per_library']:.3f} / library\n"
        f"need {pwr['microglia_needed_for_5_expected']:,.0f} microglia "
        f"({pwr['fold_short_of_power']:.0f}\u00d7 short)",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.8, color="#333333",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#DDDDDD"))
ax.legend(fontsize=7.2, frameon=False, loc="upper left")

for a in axes:
    a.tick_params(labelsize=7.5, length=2.5)
fig.tight_layout(pad=0.8)
for ext in ("png", "pdf"):
    fig.savefig(FIG / f"fig_detection-rate-matched-null-sets_null.{ext}",
                bbox_inches="tight", facecolor="white",
                metadata={"CreationDate": None, "ModDate": None})
plt.close(fig)

AUDIT = ROOT / "results" / "methods_figure_audit.json"
AUDIT.parent.mkdir(parents=True, exist_ok=True)
AUDIT.write_text(json.dumps(audit, indent=2), encoding="utf-8", newline="\n")
print("wrote figures/fig_detection-rate-matched-null-sets_{flow,null}.{png,pdf}")
print("wrote", AUDIT)
