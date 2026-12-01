#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
04_figure_power.py  --  Direction 01, three design figures from the simulated artifacts.

No wet-lab data is plotted. Panel A: how the same experiment is scored by four
analysis choices (the pseudoreplication gap). Panel B: what interaction OR is
detectable at each (n, k). Panel C: type-I error of the "both single hits n.s.,
double hit significant" shortcut when there is truly no interaction.

Outputs: figures/fig_direction01_power.{png,pdf}
Run from this directory: python pipeline/04_figure_power.py
"""
from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 150,
        "savefig.dpi": 300,
    }
)

INK = "#1a1a1a"
BLUE = "#2c6fbb"
ORANGE = "#d1691f"
GREY = "#8a8a8a"
RED = "#b02a2a"
TEAL = "#1f7a6b"


def main() -> None:
    dwell = pd.read_csv(ROOT / "results" / "power_dwell_grid.tsv", sep="\t")
    syn = pd.read_csv(ROOT / "results" / "power_synergy_grid.tsv", sep="\t")
    pat = pd.read_csv(ROOT / "results" / "power_synergy_pattern.tsv", sep="\t")

    fig, axes = plt.subplots(1, 3, figsize=(10.4, 3.3))

    # ---- A: four analysis choices, same data ----------------------------
    ax = axes[0]
    sel = dwell[(dwell.cells_per_cluster == 60) & np.isclose(dwell.icc, 0.10) & np.isclose(dwell.p_treatment, 0.20)]
    sel = sel.sort_values("n_arm")
    series = [
        ("power_naive_cell", "cell-level chi-square\n(pseudoreplication)", GREY, "--", "o"),
        ("power_unpaired_prop", "cluster proportion t", ORANGE, "-", "s"),
        ("power_unpaired_logit", "cluster logit t", BLUE, "-", "^"),
        ("power_paired_logit", "paired logit t (same donor)", TEAL, "-", "D"),
    ]
    for col, lab, c, ls, mk in series:
        ax.plot(sel.n_arm, sel[col], ls=ls, color=c, marker=mk, ms=4, lw=1.6, label=lab)
    ax.axhline(0.8, color=RED, lw=1, ls=":", label="80% power target")
    ax.set_xlabel("independent donors / animals per arm (n)")
    ax.set_ylabel("power")
    ax.set_ylim(0, 1.04)
    ax.set_xticks([3, 4, 5, 6, 8, 10])
    ax.set_title("A  same data, four analyses\nD20 0.05→0.20, k=60, ICC=0.10", fontsize=8.5, loc="left", color=INK)
    ax.legend(fontsize=6.4, frameon=False, loc="lower right")

    # ---- B: detectable interaction --------------------------------------
    ax = axes[1]
    combos = [(3, 100, "n=3, k=100", GREY, "--"), (6, 100, "n=6, k=100", BLUE, "-"), (8, 100, "n=8, k=100", ORANGE, "-"), (8, 200, "n=8, k=200", TEAL, "-")]
    for n, k, lab, c, ls in combos:
        d = syn[(syn.n_per_cell == n) & (syn.cells_per_cluster == k)].sort_values("interaction_or")
        ax.plot(d.interaction_or, d.power_interaction, ls=ls, color=c, marker="o", ms=3.5, lw=1.5, label=lab)
    ax.axhline(0.8, color=RED, lw=1, ls=":")
    ax.set_xscale("log")
    ax.minorticks_off()
    ax.set_xlim(0.88, 8.8)
    ax.set_xticks([1, 2, 3, 5, 8])
    ax.set_xticklabels(["1", "2", "3", "5", "8"])
    ax.set_xlabel("true interaction OR (logit scale)")
    ax.set_ylabel("power of interaction test")
    ax.set_ylim(0, 1.04)
    ax.set_title("B  detecting synergy\n2x2 factorial, cluster SD 0.4", fontsize=8.5, loc="left", color=INK)
    ax.legend(fontsize=6.4, frameon=False, loc="lower right")

    # ---- C: the shortcut that must not be used --------------------------
    ax = axes[2]
    d = pat[(pat.cells_per_cluster == 100) & np.isclose(pat.interaction_or, 1.0)].sort_values("n_per_cell")
    bars = ax.bar(d.n_per_cell.astype(str), d.false_pattern_rate, color=RED, alpha=0.82, width=0.6)
    ax.axhline(0.05, color=INK, lw=1, ls=":", label="nominal α = 0.05")
    for b, v in zip(bars, d.false_pattern_rate):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.012, f"{v:.2f}", ha="center", fontsize=7, color=INK)
    ax.set_ylim(0, 0.55)
    ax.set_xlabel("n per arm")
    ax.set_ylabel("P(false synergy claim)")
    ax.set_title("C  'single hits n.s. + double hit sig'\nwhen true interaction = 0", fontsize=8.5, loc="left", color=INK)
    ax.legend(fontsize=6.8, frameon=False, loc="upper right")

    for ax in axes:
        ax.tick_params(labelsize=7.5, length=2.5)

    fig.tight_layout(pad=0.6)
    (ROOT / "figures").mkdir(exist_ok=True)
    for ext in ["png", "pdf"]:
        fig.savefig(ROOT / "figures" / f"fig_direction01_power.{ext}", bbox_inches="tight")
    print("wrote figures/fig_direction01_power.png/.pdf")


if __name__ == "__main__":
    main()
