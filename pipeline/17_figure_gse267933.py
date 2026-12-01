#!/usr/bin/env python3
"""Stage 17 - figure for GSE267933: composition, per-cell density, and the null.

Panel A  UMAP of 17,036 cells, cell-type labels (glial-enriched library annotated).
Panel B  Microglial share per animal, three denominators, to show the "expansion" is
         denominator-sensitive and inseparable with n=3 vs 3.
Panel C  Within-microglia CPM ratio (surgery/control) for the 10 core transcripts with
         bootstrap CI - the "more transcript per cell" limb.
Panel D  Observed four-arm co-occurrence ratio against 200 detectability-matched null
         draws - the specificity control that dissolves the one separated contrast.

Every number is read from the stage 15/16 output files; nothing is typed by hand.

Usage: python 17_figure_gse267933.py [config/central_config.yaml]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from matplotlib.lines import Line2D

C_Ctrl = "#4C6FA5"
C_Surg = "#C0504D"


def main() -> int:
    cfg = yaml.safe_load(Path(sys.argv[1] if len(sys.argv) > 1
                             else "config/central_config.yaml").read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    res = ws / cfg["paths"]["results_dir"]
    proc = ws / cfg["paths"]["processed_dir"]
    figs = ws / cfg["paths"]["figures_dir"]
    figs.mkdir(parents=True, exist_ok=True)

    meta = pd.read_csv(proc / "GSE267933_meta.tsv", sep="\t", index_col=0)
    um = np.load(proc / "GSE267933_umap.npz")["umap"]
    comp = pd.read_csv(res / "GSE267933_composition_by_animal.tsv", sep="\t")
    tests = pd.read_csv(res / "GSE267933_animal_level_tests.tsv", sep="\t")
    null = pd.read_csv(res / "GSE267933_null_four_arm.tsv", sep="\t")
    scj = json.loads((res / "GSE267933_sc.json").read_text(encoding="utf-8"))
    sen = json.loads((res / "GSE267933_sensitivity.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(15.2, 9.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.06, 1.0], height_ratios=[1.0, 0.92],
                          wspace=0.26, hspace=0.42)

    # ---------------- A. UMAP --------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    types = sorted(meta["celltype_cluster"].unique(),
                   key=lambda t: -(meta["celltype_cluster"] == t).sum())
    cmap = plt.get_cmap("tab20")
    for i, t in enumerate(types):
        m = (meta["celltype_cluster"] == t).to_numpy()
        ax.scatter(um[m, 0], um[m, 1], s=1.5, lw=0, color=cmap(i % 20),
                   label=f"{t.replace('_', ' ')} ({(m.sum())})", rasterized=True)
    ax.set_xlabel("UMAP1", fontsize=8)
    ax.set_ylabel("UMAP2", fontsize=8)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    n_cells = len(meta)
    neuron = scj["neuronal_depletion_audit"]["neuron_fraction_of_cells"]
    ax.set_title(f"A  GSE267933, {n_cells:,} cells, 6 libraries (3 control / 3 surgery)\n"
                 f"glial-enriched library: neurons are {100*neuron:.2f}% of cells",
                 fontsize=9.5, loc="left")
    ax.legend(loc="lower right", fontsize=6.0, frameon=True, framealpha=0.88,
              facecolor="white", edgecolor="none", markerscale=6, handletextpad=0.35,
              labelspacing=0.28, borderpad=0.35)

    # ---------------- B. composition by animal ---------------------------
    ax = fig.add_subplot(gs[0, 1])
    p = comp.pivot_table(index=["sample", "group"], columns="celltype_cluster",
                         values="frac", fill_value=0)
    nonparen = [c for c in ["choroid_plexus", "ependymal"] if c in p.columns]
    paren = [c for c in p.columns if c not in nonparen]
    metrics = [
        ("microglia / all cells", p["microglia"]),
        ("microglia / parenchymal cells", p["microglia"] / p[paren].sum(axis=1)),
        ("microglia / oligodendrocyte", p["microglia"] / p["oligodendrocyte"]),
    ]
    rng = np.random.default_rng(0)
    for i, (lab, ser) in enumerate(metrics):
        c = ser.loc[ser.index.get_level_values(1) == "Control"].to_numpy()
        s = ser.loc[ser.index.get_level_values(1) == "Surgery"].to_numpy()
        for j, (vals, col) in enumerate([(c, C_Ctrl), (s, C_Surg)]):
            x = i + (-0.16 if j == 0 else 0.16) + rng.normal(0, 0.022, len(vals))
            ax.scatter(x, vals, s=34, color=col, edgecolor="white", lw=0.6, zorder=3)
            ax.hlines(np.mean(vals), i + (-0.16 if j == 0 else 0.16) - 0.07,
                      i + (-0.16 if j == 0 else 0.16) + 0.07, color=col, lw=2, zorder=4)
    ax.set_xticks(range(len(metrics)))
    ax.set_xticklabels([m[0] for m in metrics], fontsize=7.6, rotation=14, ha="right")
    ax.set_ylabel("microglial share", fontsize=8, labelpad=8)
    ax.set_ylim(0.35, 2.25)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    ratios = []
    for key in ["fraction_of_cells::microglia", "f_microglia_parenchyma",
                "microglia_over_oligodendrocyte"]:
        r = tests.set_index("metric").loc[key]
        ratios.append(f"{r['ratio_surg_over_ctrl']:.2f} (p={r['perm_p_two_sided']:.2f})")
    nprow = tests.set_index("metric").loc["nonparenchymal_frac"]
    rr = [tests.set_index("metric").loc[k, "ratio_surg_over_ctrl"]
          for k in ["fraction_of_cells::microglia", "f_microglia_parenchyma",
                    "microglia_over_oligodendrocyte"]]
    pp = [tests.set_index("metric").loc[k, "perm_p_two_sided"]
          for k in ["fraction_of_cells::microglia", "f_microglia_parenchyma",
                    "microglia_over_oligodendrocyte"]]
    ax.set_title("B  microglial share per animal, three denominators\n"
                 + f"ratio surgery/control: {rr[0]:.2f}, {rr[1]:.2f}, {rr[2]:.2f} "
                 + f"(p={pp[0]:.2f}, {pp[1]:.2f}, {pp[2]:.2f})\n"
                 + f"confound: choroid plexus + ependyma {100*nprow['control_mean']:.1f}% vs "
                 + f"{100*nprow['surgery_mean']:.1f}% (p={nprow['perm_p_two_sided']:.2f})",
                 fontsize=8.8, loc="left")
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=C_Ctrl, label="control"),
                       Line2D([], [], marker="o", ls="", color=C_Surg, label="surgery")],
              loc="upper left", fontsize=7, frameon=False)

    # ---------------- C. within-microglia CPM forest ---------------------
    ax = fig.add_subplot(gs[1, 0])
    core = ["Tlr2", "Tlr4", "Tlr7", "Tlr8", "Myd88", "Bax", "Bak1", "Bid", "Rictor", "Ninj1"]
    rows = tests[tests.metric.isin([f"microglia_cpm::{g}" for g in core])].copy()
    rows["gene"] = rows["metric"].str.replace("microglia_cpm::", "", regex=False)
    rows = rows.set_index("gene").reindex(core).dropna(subset=["ratio_surg_over_ctrl"])
    y = np.arange(len(rows))[::-1]
    for yi, (g, r) in zip(y, rows.iterrows()):
        spans_one = r["ratio_ci95_lo"] <= 1 <= r["ratio_ci95_hi"]
        ax.plot([r["ratio_ci95_lo"], r["ratio_ci95_hi"]], [yi, yi],
                color="#888888" if spans_one else C_Surg, lw=1.6, zorder=2)
        ax.scatter(r["ratio_surg_over_ctrl"], yi, s=42, zorder=3,
                   color="white" if spans_one else C_Surg,
                   edgecolor="#555555" if spans_one else C_Surg, lw=1.2)
        ax.text(1.80, yi, f"p={r['perm_p_two_sided']:.2f}", fontsize=6.4,
                va="center", color="#444444")
    ax.axvline(1, color="#333333", lw=0.9, ls="--")
    ax.set_yticks(y)
    ax.set_yticklabels(rows.index, fontsize=7.6, style="italic")
    ax.set_xlim(0.35, 2.08)
    ax.set_xlabel("microglial CPM ratio, surgery / control (95% bootstrap CI)", fontsize=7.8)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    n_span = int(((rows["ratio_ci95_lo"] <= 1) & (rows["ratio_ci95_hi"] >= 1)).sum())
    ax.set_title(f"C  \"more transcript per cell\": {n_span}/{len(rows)} CIs include 1\n"
                 f"n=3 vs 3; minimum attainable p = 0.10", fontsize=9.5, loc="left")

    # ---------------- D. null ---------------------------------------------
    ax = fig.add_subplot(gs[1, 1])
    rn = null["ratio"].dropna().to_numpy()
    ax.hist(rn, bins=26, color="#B9C6DA", edgecolor="white", lw=0.5)
    obs = sen["observed"]["ratio"]
    pct = sen["detection_matched_null"]["percentile_of_observed"]
    ax.axvline(obs, color=C_Surg, lw=2.0)
    ax.axvline(1, color="#333333", lw=0.9, ls="--")
    ymax = ax.get_ylim()[1]
    ax.annotate(f"observed {obs:.2f}\npercentile {100*pct:.0f} of null",
                xy=(obs, ymax * 0.78), xytext=(obs + 0.13, ymax * 0.86),
                fontsize=7.2, color=C_Surg,
                arrowprops=dict(arrowstyle="-", color=C_Surg, lw=0.8))
    ax.set_xlabel("four-arm co-occurrence ratio, surgery / control", fontsize=7.8)
    ax.set_ylabel("null draws", fontsize=8)
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)
    dmed = sen["depth"]["median_genes_diff_surgery_minus_control"]
    dp = sen["depth"]["median_genes_perm_p"]
    ax.set_title(f"D  detectability-matched null (n={len(rn)}): any equally detectable\n"
                 f"four-gene rule reproduces the rise \u2192 no module specificity",
                 fontsize=9.5, loc="left")
    ax.text(0.985, 0.30, f"depth: +{dmed:.0f} genes (p={dp:.2f})",
            transform=ax.transAxes, fontsize=6.8, va="top", ha="right", color="#555555")

    fig.savefig(figs / "fig_gse267933_decomposition.png", dpi=300,
                bbox_inches="tight", facecolor="white")
    print("wrote", figs / "fig_gse267933_decomposition.png")
    return 0


if __name__ == "__main__":
    sys.exit(main())
