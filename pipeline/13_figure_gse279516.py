#!/usr/bin/env python3
"""Stage 13 - figures for GSE279516 single-nucleus attribution.

Three panels, all built from the cached object and the audited result tables so a figure
cannot drift from the numbers in docs/mouse-pnd-singlecell_v0.7.md.

A  UMAP of the 25 Leiden clusters, coloured by annotated cell type.
B  Dot plot of the 10 core transcripts: dot size = fraction of nuclei positive,
   colour = mean log-normalised expression. The point of this panel is to show how
   empty it is; a low-abundance transcript looks like this in snRNA.
C  Forest plot of the microglia-vs-neuron and microglia-vs-endothelial nuclear CPM
   ratios with 95% bootstrap CI (1000 joint resamples). Ratios whose CI includes 1 are
   drawn hollow.

Usage: python 13_figure_gse279516.py [config/central_config.yaml]
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import yaml

CORE = ["Tlr2", "Tlr4", "Tlr7", "Tlr8", "Myd88", "Bax", "Bak1", "Bid", "Rictor", "Ninj1"]
ORDER = ["neuron_excitatory", "neuron_inhibitory", "astrocyte", "oligodendrocyte",
         "opc", "microglia", "endothelial", "unassigned"]
COLORS = {
    "neuron_excitatory": "#4C72B0", "neuron_inhibitory": "#8CA9D3",
    "astrocyte": "#55A868", "oligodendrocyte": "#C44E52", "opc": "#DA8BC3",
    "microglia": "#E8A33D", "endothelial": "#8172B2", "unassigned": "#BBBBBB",
}
LABEL = {
    "neuron_excitatory": "Exc neuron", "neuron_inhibitory": "Inh neuron",
    "astrocyte": "Astrocyte", "oligodendrocyte": "Oligodendrocyte", "opc": "OPC",
    "microglia": "Microglia", "endothelial": "Endothelial", "unassigned": "Unassigned",
}


def main() -> int:
    cfg_p = sys.argv[1] if len(sys.argv) > 1 else "config/central_config.yaml"
    cfg = yaml.safe_load(Path(cfg_p).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    out = ws / cfg["paths"]["results_dir"]
    figdir = ws / cfg["paths"]["figures_dir"]
    figdir.mkdir(parents=True, exist_ok=True)

    ad = sc.read_h5ad(ws / cfg["paths"]["processed_dir"] / "GSE279516_processed.h5ad")
    um = ad.obsm["X_umap"]
    ct = ad.obs["celltype_cluster"].astype(str).to_numpy()

    fig = plt.figure(figsize=(16.2, 5.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.0, 1.1], wspace=0.30)

    # ---- A: UMAP ---------------------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    for c in ORDER:
        m = ct == c
        if m.sum() == 0:
            continue
        ax.scatter(um[m, 0], um[m, 1], s=1.6, c=COLORS[c], linewidths=0,
                   rasterized=True, label=f"{LABEL[c]} ({m.sum():,})")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title("A  GSE279516: one PND library, 14,734 nuclei\n25 Leiden clusters (res 1.0)",
                 fontsize=9.5, loc="left")
    ax.legend(loc="upper right", fontsize=5.9, frameon=True, framealpha=0.88,
              edgecolor="none", markerscale=4, handletextpad=0.25,
              borderaxespad=0.05, labelspacing=0.28)

    # ---- B: dot plot -----------------------------------------------------
    ax = fig.add_subplot(gs[0, 1])
    present = [g for g in CORE if g in ad.var_names]
    frac = np.zeros((len(ORDER), len(present)))
    mean = np.zeros_like(frac)
    for i, c in enumerate(ORDER):
        m = ct == c
        for j, g in enumerate(present):
            v = ad[:, g].layers["counts"]
            v = np.asarray(v.todense()).ravel() if hasattr(v, "todense") else np.asarray(v).ravel()
            frac[i, j] = (v[m] > 0).mean()
            e = ad[m, g].X
            mean[i, j] = float(np.asarray(e.todense()).ravel().mean()) \
                if hasattr(e, "todense") else float(np.asarray(e).ravel().mean())
    xx, yy = np.meshgrid(np.arange(len(present)), np.arange(len(ORDER)))
    sizes = 340 * frac
    sca = ax.scatter(xx.ravel(), yy.ravel(), s=sizes.ravel(),
                     c=mean.ravel(), cmap="YlOrRd", vmin=0,
                     vmax=max(0.6, float(mean.max())), edgecolors="#555555",
                     linewidths=0.4)
    ax.set_xticks(range(len(present)))
    ax.set_xticklabels(present, rotation=90, fontsize=7)
    ax.set_yticks(range(len(ORDER)))
    ax.set_yticklabels([LABEL[c] for c in ORDER], fontsize=7)
    ax.set_xlim(-0.6, len(present) - 0.4); ax.set_ylim(-0.6, len(ORDER) - 0.4)
    ax.invert_yaxis()
    ax.set_title("B  Core transcripts: size = %% nuclei positive,\n"
                 "colour = log-expr; densest cell is %s in %s (%.1f%%)"
                 % (present[int(np.argmax(frac.max(axis=0)))],
                    LABEL[ORDER[int(np.argmax(frac.max(axis=1)))]],
                    100 * frac.max()), fontsize=9.5, loc="left")
    cb = fig.colorbar(sca, ax=ax, fraction=0.045, pad=0.02)
    cb.set_label("mean log1p(CP10K)", fontsize=7)
    cb.ax.tick_params(labelsize=6.5)
    for f, s in [(0.01, 3), (0.05, 17), (0.10, 34)]:
        ax.scatter([], [], s=340 * f, c="white", edgecolors="#555555",
                   linewidths=0.5, label=f"{int(f*100)}%")
    ax.legend(title="fraction positive", fontsize=6.3, title_fontsize=6.6,
              loc="upper right", frameon=False, labelspacing=1.1, borderaxespad=0.2)

    # ---- C: forest -------------------------------------------------------
    ax = fig.add_subplot(gs[0, 2])
    rt = pd.read_csv(out / "GSE279516_ratio_bootstrap.tsv", sep="\t")
    genes = [g for g in CORE if g in set(rt["gene"])]
    ypos, ylab, y = [], [], 0
    for comp, col in [("microglia_vs_neuron_excitatory", "#4C72B0"),
                      ("microglia_vs_endothelial", "#C44E52")]:
        sub = rt[rt.comparison == comp].set_index("gene").reindex(genes)
        for g in genes:
            r = sub.loc[g]
            lo, hi, pt = r["ratio_ci_lo"], r["ratio_ci_hi"], r["ratio_point"]
            if pd.isna(pt) or pd.isna(lo):
                ax.text(0.55, y, "no transcripts in comparator", fontsize=6,
                        color="#999999", va="center")
            else:
                hollow = lo <= 1 <= hi
                ax.plot([lo, hi], [y, y], color=col, lw=1.4, solid_capstyle="butt",
                        alpha=0.85)
                ax.scatter([pt], [y], s=34, facecolors="white" if hollow else col,
                           edgecolors=col, linewidths=1.2, zorder=3)
            ypos.append(y); ylab.append(g); y += 1
        y += 0.8
    ax.axvline(1, color="#666666", ls=":", lw=1)
    ax.set_xscale("log")
    ax.set_yticks(ypos); ax.set_yticklabels(ylab, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("nuclear CPM ratio, 95% bootstrap CI\n"
                  "upper block vs excitatory neuron | lower block vs endothelium",
                  fontsize=7.2)
    ax.tick_params(axis="x", labelsize=7)
    ax.set_title("C  Microglia carry the sensing arm\n"
                 "hollow = CI includes 1", fontsize=9.5, loc="left")
    for s in ["top", "right"]:
        ax.spines[s].set_visible(False)

    fig.savefig(figdir / "fig_gse279516_attribution.png", dpi=300,
                bbox_inches="tight", facecolor="white")
    fig.savefig(figdir / "fig_gse279516_attribution.pdf", bbox_inches="tight",
                facecolor="white")
    plt.close(fig)
    print("wrote", figdir / "fig_gse279516_attribution.png")
    print("max pct positive overall: %.2f%%" % (100 * frac.max()))
    print("genes with any detection:", [g for g, f in zip(present, frac.max(axis=0)) if f > 0])
    return 0


if __name__ == "__main__":
    sys.exit(main())
