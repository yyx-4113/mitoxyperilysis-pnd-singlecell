#!/usr/bin/env python
"""Stage 7d - cross-arm figure: anaesthesia alone vs anaesthesia + surgery.

Panels
  A  core module, 10 genes, both arms side by side (ratio + 95% bootstrap CI)
  B  microglial share under three denominators, both arms
  C  library-wide IEG audit in the anaesthesia arm: Fos/Hspa1a rise in EVERY cell type,
     which makes them a handling/stress factor rather than microglial biology
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np
import pandas as pd
import yaml

C_ANA = "#1F6FB2"   # anaesthesia only
C_SUR = "#B5651D"   # anaesthesia + surgery
C_GRID = "#DDDDDD"
C_TXT = "#222222"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("config", nargs="?", default="config/central_config.yaml")
    args = ap.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    out = ws / cfg["paths"]["results_dir"]
    figdir = ws / cfg["paths"]["figures_dir"]
    figdir.mkdir(parents=True, exist_ok=True)

    d = pd.read_csv(out / "crossarm_decomposition.tsv", sep="\t")
    j = json.loads((out / "crossarm_decomposition.json").read_text(encoding="utf-8"))
    ieg = pd.read_csv(out / "GSE222430_ieg_by_celltype.tsv", sep="\t")

    core = d[d.family.str.startswith("core")].reset_index(drop=True)
    comp = d[d.family == "composition"].reset_index(drop=True)

    fig = plt.figure(figsize=(15.2, 5.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.0, 1.05], wspace=0.42)

    # ---------------- A: core module forest ----------------
    ax = fig.add_subplot(gs[0, 0])
    n = len(core)
    ys = np.arange(n)[::-1]
    off = 0.19
    for i, r in core.iterrows():
        y = ys[i]
        for dx, ratio, lo, hi, call, col in (
                (-off, r.anaesthesia_ratio, r.anaesthesia_lo, r.anaesthesia_hi,
                 r.anaesthesia_call, C_ANA),
                (off, r.surgery_ratio, r.surgery_lo, r.surgery_hi,
                 r.surgery_call, C_SUR)):
            ax.plot([max(lo, 0.02), hi], [y + dx, y + dx], color=col, lw=1.6,
                    solid_capstyle="butt", zorder=2)
            filled = call.startswith("moved")
            ax.plot([ratio], [y + dx], "o", ms=5.0, color=col, zorder=3,
                    mfc=col if filled else "white", mew=1.3)
    ax.axvline(1.0, color="#888888", ls="--", lw=1.0, zorder=1)
    ax.set_yticks(ys)
    ax.set_yticklabels(core.label, fontsize=8.4)
    ax.set_xscale("log")
    ax.set_xlim(0.18, 6.0)
    ax.set_xticks([0.25, 0.5, 1, 2, 4])
    ax.set_xticklabels(["0.25", "0.5", "1", "2", "4"], fontsize=7.6)
    ax.xaxis.set_minor_formatter(NullFormatter())   # log minor labels collided
    ax.set_xlabel("ratio to own control (95% bootstrap CI)", fontsize=8)
    ax.set_title("A  Core module, within microglia\n"
                 "filled = CI excludes 1 AND permutation p\u22640.10; none do",
                 fontsize=9.4, loc="left")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.plot([], [], "o", color=C_ANA, ms=4.5, label="sevo alone (air)")
    ax.plot([], [], "o", color=C_SUR, ms=4.5, label="sevo + laparotomy (O$_2$)")
    ax.legend(loc="lower right", fontsize=6.2, frameon=True, framealpha=0.9,
              edgecolor="none", handletextpad=0.35, borderpad=0.35, labelspacing=0.3)

    # ---------------- B: composition, three denominators ----------------
    ax = fig.add_subplot(gs[0, 1])
    xs = np.arange(len(comp))
    w = 0.34
    for i, r in comp.iterrows():
        for dx, ratio, lo, hi, col in (
                (-w / 2, r.anaesthesia_ratio, r.anaesthesia_lo, r.anaesthesia_hi, C_ANA),
                (w / 2, r.surgery_ratio, r.surgery_lo, r.surgery_hi, C_SUR)):
            ax.plot([i + dx, i + dx], [lo, hi], color=col, lw=2.0, solid_capstyle="butt")
            ax.plot([i + dx], [ratio], "o", ms=6, color=col, zorder=3)
    ax.axhline(1.0, color="#888888", ls="--", lw=1.0)
    ax.set_xticks(xs)
    ax.set_xticklabels(["all cells", "parenchyma", "vs oligodendrocyte"], fontsize=7.6)
    ax.set_ylabel("microglial share, ratio to control", fontsize=8)
    ax.set_ylim(0.78, 1.75)
    ax.set_title("B  Microglial share: the expansion is not robust\n"
                 "adding laparotomy does not add cells", fontsize=9.4, loc="left")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)

    # ---------------- C: library-wide IEG audit ----------------
    ax = fig.add_subplot(gs[0, 2])
    genes = ["Fos", "Hspa1a", "Jun"]
    labels = {"neuron_excitatory": "exc neuron", "neuron_inhibitory": "inh neuron",
              "astrocyte": "astrocyte", "oligodendrocyte": "oligo",
              "microglia": "microglia", "opc": "opc", "endothelial": "endothelial",
              "pericyte_vsmc": "pericyte", "ependymal": "ependymal",
              "choroid_plexus": "choroid", "border_macrophage": "border mac"}
    # order by the Fos ratio so the "rises everywhere" claim is visible, not asserted
    fos = ieg[ieg.gene == "Fos"].set_index("celltype")["ratio"]
    order = list(fos.sort_values(ascending=False).index)
    for k, g in enumerate(genes):
        sub = ieg[ieg.gene == g].set_index("celltype")
        vals = [sub.loc[c, "ratio"] if c in sub.index else np.nan for c in order]
        ax.plot(range(len(order)), vals, "-o", ms=4.2, lw=1.4,
                color=["#C0392B", "#8E44AD", "#7F8C8D"][k], label=g)
    ax.axhline(1.0, color="#888888", ls="--", lw=1.0)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([labels.get(c, c) for c in order], fontsize=6.4, rotation=42,
                       ha="right")
    ax.set_ylabel("ratio to air, same cell type", fontsize=8)
    # linear, not log: the ratios span only ~0.7-3, and a log axis silently relocated
    # the major ticks so only two of them survived.
    allv = ieg[ieg.gene.isin(genes)]["ratio"].replace(0, np.nan).dropna()
    lo_v, hi_v = float(allv.min()), float(allv.max())
    ax.set_ylim(max(0.0, lo_v - 0.35), hi_v + 0.45)
    ticks = [t for t in [0.5, 1, 2, 3] if max(0.0, lo_v - 0.35) <= t <= hi_v + 0.45]
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{t:g}" for t in ticks], fontsize=7.6)
    ax.legend(fontsize=6.6, frameon=True, framealpha=0.9, edgecolor="none",
              loc="upper right", handletextpad=0.3, labelspacing=0.25,
              borderpad=0.3, ncol=3, columnspacing=0.8)
    n_fos = int((fos > 1.2).sum())
    n_hsp = int((ieg[ieg.gene == "Hspa1a"].set_index("celltype")["ratio"] > 1.2).sum())
    ax.set_title(f"C  Fos up in {n_fos}/{len(fos)} cell types, Hspa1a in "
                 f"{n_hsp}/{len(fos)}\n\u2192 library-level factor, not microglial biology",
                 fontsize=9.4, loc="left")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)

    fig.text(0.008, 0.012,
             "Both arms n=3 vs 3; minimum attainable two-sided permutation p=0.10. "
             "No statistic is computed BETWEEN the two studies: control gas, Cell Ranger "
             "version and dissociation outcome all differ.",
             fontsize=6.4, color="#666666")
    fig.subplots_adjust(left=0.075, right=0.985, top=0.79, bottom=0.20)

    path = figdir / "fig_crossarm_anaesthesia_vs_surgery.png"
    fig.savefig(path, dpi=300, facecolor="white")
    plt.close(fig)
    print("wrote", path)
    print("core flat in both:", j["core_genes_flat_in_both"], "/", j["n_core_genes_compared"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
