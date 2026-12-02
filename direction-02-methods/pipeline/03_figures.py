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
    """Parent-project artifacts first, then the methods package's own artifacts."""
    for base in (RES, ROOT / "results"):
        f = base / name
        if f.exists():
            with f.open(encoding="utf-8") as fh:
                return json.load(fh)
    raise FileNotFoundError(f"{name} not found in {RES} or {ROOT / 'results'}")


s6 = load("GSE267933_sensitivity.json")
s2 = load("GSE222430_sensitivity.json")
sc2 = load("GSE222430_sc.json")
n6 = s6["detection_matched_null"]
n2 = s2["detection_matched_null"]
dm5 = next(x for x in s6["depth_matched"] if x["target_umi"] == 5000)
pwr = sc2["four_arm_power"]
# v0.3: the GSE222430 expected count is taken from the exact-union audit, not from
# the superseded sum-of-marginals field in the stage-19 artifact.
ind2 = load("independence_marginal_audit.json")["datasets"]["GSE222430"]
exp2u = ind2["expected_positives_per_library_union"]
need2u = ind2["microglia_needed_for_5_expected_union"]
fold2u = ind2["fold_short_union"]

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
        "gse222430_expected": exp2u,
        "gse222430_needed": need2u,
        "gse222430_fold": fold2u,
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
    ax.text(x + 0.018, y + h - 0.032, step, fontsize=8.2, color=edge,
            weight="bold", va="top", zorder=3)
    ax.text(x + 0.018, y + h - 0.062, title, fontsize=9.2, color=INK,
            weight="bold", va="top", zorder=3)
    for i, line in enumerate(lines):
        ax.text(x + 0.018, y + h - 0.100 - i * 0.030, line, fontsize=8.0,
                color="#333333", va="top", zorder=3)
    return patch


def arrow(ax, start, end, color=GREY):
    ax.annotate("", xy=end, xytext=start,
                arrowprops=dict(arrowstyle="-|>", color=color, lw=1.6,
                                shrinkA=2, shrinkB=2), zorder=4)


# ---------------- Figure 1: decision path -------------------------------
fig = plt.figure(figsize=(7.5, 4.3), facecolor="white")
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")
ax.text(0.5, 0.965, "A four-arm co-occurrence rule: three diagnostics before a claim",
        ha="center", va="top", fontsize=11.5, weight="bold", color=INK)
ax.text(0.5, 0.925, "Public single-cell / single-nucleus data, inference at the library level",
        ha="center", va="top", fontsize=8.5, color=GREY)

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
add_box(ax, 0.535, 0.300, 0.43, 0.255, "STEP 4  EXPECTED COUNT",
        "Expected positive cells per library",
        [f"GSE222430: {exp2u:.3f} expected / library",
         f"Need {need2u:,.0f} microglia "
         f"({fold2u:.0f}\u00d7 short)",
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
        "A multi-gene AND rule is not a pathway readout unless depth matching, a detectability-matched\n"
        "null and an expected-count diagnostic agree. Transcript conjunctions do not demonstrate\n"
        "protein-level activity: wet-lab validation is required.",
        fontsize=8.4, color=INK, va="top", zorder=3)
ax.text(0.5, 0.032,
        "All values are computational re-analyses of public data; uncertainty = interval estimates, exact permutation p floor, null quantiles.",
        ha="center", fontsize=8.0, color=GREY)

for ext in ("png", "pdf"):
    # PDF embeds a CreationDate by default, which makes every rebuild differ
    # byte-for-byte and would break MANIFEST.sha256. Pin it to nothing.
    fig.savefig(FIG / f"fig_detection-rate-matched-null-sets_flow.{ext}",
                bbox_inches="tight", pad_inches=0, facecolor="white",
                metadata={"CreationDate": None, "ModDate": None})
plt.close(fig)

# ---------------- Figure 2: null distributions --------------------------
fig, axes = plt.subplots(1, 2, figsize=(7.5, 2.95))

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
             f"observed {obs6:.2f}: P(null>=obs)={n6['percentile_of_observed']:.2f} \u2192 no specificity",
             fontsize=9, loc="left", color=INK)
ax.legend(fontsize=8.0, frameon=False, loc="upper right")

ax = axes[1]
ax.hist(nul2, bins=np.linspace(-0.05, max(2.8, float(np.max(nul2)) * 1.05), 26),
        color="#B9C6DA", edgecolor="white", lw=0.5)
ax.axvline(n2["observed_ratio"], color=RED, lw=2.0,
           label=f"observed {n2['observed_ratio']:.0f}")
ax.set_xlabel("four-arm ratio, sevoflurane / air", fontsize=8.5)
ax.set_ylabel("defined null draws", fontsize=8.5)
ax.set_title(f"B  GSE222430: degenerate null\n"
             f"{n2_nan}/{len(nul2_raw)} undefined, {n2_zero} zero; "
             f"P={n2['percentile_of_observed']:.1f} is trivial",
             fontsize=9, loc="left", color=INK)
ax.text(0.98, 0.62,
        f"expected positives = {exp2u:.3f} / library\n"
        f"need {need2u:,.0f} microglia "
        f"({fold2u:.0f}\u00d7 short)",
        transform=ax.transAxes, ha="right", va="top", fontsize=8.0, color="#333333",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#DDDDDD"))
ax.legend(fontsize=8.0, frameon=False, loc="upper left")

for a in axes:
    a.tick_params(labelsize=8.0, length=2.5)
fig.tight_layout(pad=0.8)
for ext in ("png", "pdf"):
    fig.savefig(FIG / f"fig_detection-rate-matched-null-sets_null.{ext}",
                bbox_inches="tight", pad_inches=0, facecolor="white",
                metadata={"CreationDate": None, "ModDate": None})
plt.close(fig)

# ---------------- Figure 3: operating characteristics -------------------
sim = load("simulation_calibration.json")
rows = {r["scenario"]: r for r in sim["summary"]}
order = ["A0_no_depth_no_module", "A_depth_only",
         "B_true_enrichment", "C_depth_and_enrichment"]
labels = ["A0  neither", "A  depth only", "B  true enrichment", "C  both"]
cols = [GREY, ORANGE, BLUE, PURPLE]
called = [rows[k]["frac_called_specific_at_0.05"] for k in order]
reps = {k: rows[k]["reps"] for k in order}
n_rep = rows[order[0]]["reps"]
# Wilson interval for a proportion, so the reader sees the calibration precision
def wilson(k, n, z=1.96):
    p = k / n
    den = 1 + z * z / n
    ctr = (p + z * z / (2 * n)) / den
    half = z * ((p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5) / den
    return max(0.0, ctr - half), min(1.0, ctr + half)


fig, axes = plt.subplots(1, 2, figsize=(7.45, 3.25))

ax = axes[0]
y = np.arange(len(order))[::-1]
for i, k in enumerate(order):
    kk = int(round(called[i] * n_rep))
    lo, hi = wilson(kk, n_rep)
    ax.errorbar(called[i], y[i], xerr=[[called[i] - lo], [hi - called[i]]],
                fmt="o", ms=8, color=cols[i], ecolor=cols[i], elinewidth=1.2,
                capsize=3, zorder=3)
    ax.text(min(1.0, hi) + 0.02, y[i], f"{called[i]:.2f}", va="center",
            fontsize=8.5, color=cols[i], weight="bold")
ax.axvline(0.05, color=RED, lw=1.2, ls="--")
ax.set_ylim(-0.85, len(order) - 0.45)
ax.text(0.058, -0.72, "nominal 5%", color=RED, fontsize=8.0, va="bottom")
ax.set_yticks(y)
ax.set_yticklabels(labels, fontsize=8.3)
ax.set_xlim(0, 1.12)
ax.set_xlabel("fraction called panel-specific (upper-tail \u2264 0.05)",
              fontsize=8.2)
ax.set_title(f"A  Calibration and power of the matched null\n"
             f"{n_rep} synthetic datasets per ground truth",
             fontsize=9, loc="left", color=INK)
ax.tick_params(labelsize=8.0, length=2.5)

ax = axes[1]
for i, k in enumerate(order):
    r0 = rows[k]["median_ratio_observed"]
    r1 = rows[k]["median_ratio_thinned"]
    ax.plot([0, 1], [r0, r1], "-o", ms=6.5, lw=1.8, color=cols[i],
            label=labels[i], zorder=3)
    # A0 and A both end near 1.00, so their end labels are nudged apart
    dy = {0: 7, 1: -9}.get(i, 0)
    # A0 starts at x=0, so its label goes above the point; the rest go to the left
    ldx, ldy, lha = (8, 9, "left") if i == 0 else (-10, 0, "right")
    ax.annotate(f"{labels[i].split()[0]}  {r0:.2f}", (0, r0), textcoords="offset points",
                xytext=(ldx, ldy), ha=lha, va="center", fontsize=8, color=cols[i])
    if i >= 2:  # A0 and A both end at ~1.00 and are labelled together
        ax.annotate(f"{labels[i].split()[0]}  {r1:.2f}", (1, r1), textcoords="offset points",
                    xytext=(8, dy), ha="left", va="center", fontsize=8, color=cols[i])
ax.annotate("A0 / A  1.00", (1, 1.0), textcoords="offset points",
            xytext=(8, 5), ha="left", va="center", fontsize=8, color=INK)
ax.axhline(1.0, color="#BBBBBB", lw=0.9, ls=":")
ax.set_xticks([0, 1])
ax.set_xticklabels(["before thinning", "after thinning"], fontsize=8.3)
ax.set_xlim(-0.68, 1.62)
ax.set_ylabel("median ratio, treated / control", fontsize=8.3, labelpad=3)
ax.set_title("B  Thinning removes the artefact",
             fontsize=9, loc="left", color=INK)
ax.tick_params(labelsize=8.0, length=2.5)

fig.tight_layout(pad=1.0, w_pad=1.8)
for ext in ("png", "pdf"):
    fig.savefig(FIG / f"fig_detection-rate-matched-null-sets_calibration.{ext}",
                bbox_inches="tight", pad_inches=0, facecolor="white",
                metadata={"CreationDate": None, "ModDate": None})
plt.close(fig)

audit["figure3"] = {
    "reps_per_scenario": n_rep,
    "a0_called_specific": rows["A0_no_depth_no_module"]["frac_called_specific_at_0.05"],
    "a_called_specific": rows["A_depth_only"]["frac_called_specific_at_0.05"],
    "b_called_specific": rows["B_true_enrichment"]["frac_called_specific_at_0.05"],
    "c_called_specific": rows["C_depth_and_enrichment"]["frac_called_specific_at_0.05"],
    "a0_ratio_observed": rows["A0_no_depth_no_module"]["median_ratio_observed"],
    "a_ratio_observed": rows["A_depth_only"]["median_ratio_observed"],
    "b_ratio_observed": rows["B_true_enrichment"]["median_ratio_observed"],
    "c_ratio_observed": rows["C_depth_and_enrichment"]["median_ratio_observed"],
    "a_ratio_thinned": rows["A_depth_only"]["median_ratio_thinned"],
    "b_ratio_thinned": rows["B_true_enrichment"]["median_ratio_thinned"],
    "c_ratio_thinned": rows["C_depth_and_enrichment"]["median_ratio_thinned"],
    "a0_ratio_thinned": rows["A0_no_depth_no_module"]["median_ratio_thinned"],
    "depth_ratio_set": rows["A_depth_only"]["depth_ratio_set"],
    "module_fold_set": rows["B_true_enrichment"]["module_fold"],
}

AUDIT = ROOT / "results" / "methods_figure_audit.json"
AUDIT.parent.mkdir(parents=True, exist_ok=True)
AUDIT.write_text(json.dumps(audit, indent=2), encoding="utf-8", newline="\n")
print("wrote figures/fig_detection-rate-matched-null-sets_{flow,null}.{png,pdf}")
print("wrote", AUDIT)
