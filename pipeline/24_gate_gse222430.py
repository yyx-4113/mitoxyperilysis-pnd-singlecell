#!/usr/bin/env python
"""Stage 7f - assert the v0.9 document against its artifacts.

Every expected string is built from a results file, never typed from memory. If the
document and the artifacts disagree, this fails; if a number is missing from the
document, this also fails (that is how the v0.8 gate caught an omitted QC figure).
"""
from __future__ import annotations

import argparse
import itertools
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ACC = "GSE222430"
SUR = "GSE267933"
CORE = ["Tlr2", "Tlr4", "Tlr7", "Tlr8", "Myd88", "Bax", "Bak1", "Bid", "Rictor", "Ninj1"]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("config", nargs="?", default="config/central_config.yaml")
    args = ap.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    out = ws / cfg["paths"]["results_dir"]
    doc = (ws / "docs" / "mouse-pnd-anaesthesia-arm_v0.9.md").read_text(encoding="utf-8")

    j = json.loads((out / f"{ACC}_sc.json").read_text(encoding="utf-8"))
    t = pd.read_csv(out / f"{ACC}_animal_level_tests.tsv", sep="\t").set_index("metric")
    cv = pd.read_csv(out / f"{ACC}_cluster_validation.tsv", sep="\t")
    ieg = pd.read_csv(out / f"{ACC}_ieg_by_celltype.tsv", sep="\t")
    eff = pd.read_csv(out / f"{ACC}_executable_cells.tsv", sep="\t")
    indep = json.loads((out / f"{ACC}_independence.json").read_text(encoding="utf-8"))
    comp = json.loads((out / "crossarm_decomposition.json").read_text(encoding="utf-8"))
    cd = pd.read_csv(out / "crossarm_decomposition.tsv", sep="\t")
    corr = json.loads((out / f"{SUR}_purity_corrected.json").read_text(encoding="utf-8"))

    fails, checks = [], []

    def chk(label, needle, hay=None):
        hay = doc if hay is None else hay
        ok = needle in hay
        checks.append((label, needle, ok))
        if not ok:
            fails.append((label, needle))

    def chk_re(label, pattern):
        ok = re.search(pattern, doc) is not None
        checks.append((label, pattern, ok))
        if not ok:
            fails.append((label, pattern))

    # ---------- A. design and independence ----------
    chk("n_cells_raw", f"{j['n_cells_raw']:,}")
    chk("n_cells_retained", f"{j['n_cells_retained']:,}")
    chk("clusters", f"{j['clustering']['n_clusters']} 个簇")
    chk("panel rate", f"{100*j['clustering']['panel_agreement_rate']:.1f}%")
    chk("harmony state", f"harmony 整合 = {j['integration']['harmony']}")
    chk("jaccard", f"{indep['cross_dataset_max_jaccard']:.4f}")
    chk("independence verdict", indep["verdict"])
    cr_a = "/".join(v.replace("cellranger-", "") for v in
                    indep["pipeline_fingerprint"][ACC]["cell_ranger"])
    cr_b = "/".join(v.replace("cellranger-", "") for v in
                    indep["pipeline_fingerprint"][SUR]["cell_ranger"])
    chk("CR versions", f"| Cell Ranger | {cr_a} | {cr_b} |")

    # ---------- B. composition ----------
    for m, lab in [("fraction_of_cells::microglia", "微胶质 / 全部细胞"),
                   ("f_microglia_parenchyma", "微胶质 / 实质细胞"),
                   ("microglia_over_oligodendrocyte", "微胶质 / 少突胶质")]:
        r = t.loc[m]
        scale = 100 if lab != "微胶质 / 少突胶质" else 1
        unit = "%" if scale == 100 else ""
        chk_re(f"composition row {m}",
               rf"\| {lab} \| {scale*r.control_mean:.2f}{unit} \| {scale*r.sevo_mean:.2f}{unit} \| "
               rf"{r.ratio_sevo_over_ctrl:.2f} \({r.ratio_ci95_lo:.2f}[–-]{r.ratio_ci95_hi:.2f}\) \| "
               rf"{r.perm_p_two_sided:.2f} \|")

    # ---------- C. core gene rows ----------
    for g in CORE:
        r = t.loc[f"microglia_cpm::{g}"]
        chk_re(f"gene row {g}",
               rf"\| {g} \| {r.control_mean:.1f} \| {r.sevo_mean:.1f} \| "
               rf"{r.ratio_sevo_over_ctrl:.2f} \({r.ratio_ci95_lo:.2f}[–-]{r.ratio_ci95_hi:.2f}\) \| "
               rf"{r.perm_p_two_sided:.2f} \|")
    n_span = int(sum(t.loc[f"microglia_cpm::{g}", "ratio_ci95_lo"] <= 1
                     <= t.loc[f"microglia_cpm::{g}", "ratio_ci95_hi"] for g in CORE))
    chk("CI span count", f"{n_span}/10 的 95% CI 覆盖 1")

    # ---------- D. purity correction ----------
    chk("label agreement", f"{100*j['label_agreement']['fraction_cells_matching_cluster_label']:.2f}%")
    chk("purity median", f"{cv.purity.median():.3f}")
    chk("purity below 0.8", f"{int((cv.purity < 0.8).sum())}/{len(cv)}")
    chk("gse267933 corrected median", f"{corr['corrected_purity_median']:.3f}")
    chk("gse267933 contamination",
        f"{100*corr['contamination_fraction_of_microglia_pseudobulk']:.2f}%")

    # ---------- E. four-arm power ----------
    pw = j["four_arm_power"]
    chk("per-cell prob", f"{pw['per_cell_probability_from_marginals']:.2e}")
    chk("expected positives", f"{pw['expected_positive_cells_per_library']:.3f}")
    chk("microglia needed", f"{pw['microglia_needed_for_5_expected']:,.0f}")
    chk("fold short", f"{pw['fold_short_of_power']:.0f}")
    chk("power verdict", pw["verdict"])
    for r in eff.itertuples():
        chk_re(f"exec row {r.sample}",
               rf"\| {r.sample} \| .* \| {r.n_microglia:,} \| {r.n_permissive} \| "
               rf"{100*r.frac_of_microglia:.2f}% \| {r.n_permissive_per_1000_cells:.3f} \|")

    # ---------- F. cross-arm ----------
    chk("moved by anaesthesia", f"**{comp['core_genes_moved_by_anaesthesia']}/10**")
    chk("moved by surgery", f"**{comp['core_genes_moved_by_surgery']}/10**")
    chk("flat in both", f"**{comp['core_genes_flat_in_both']}/10**")
    for g in CORE:
        r = cd[cd.label == g].iloc[0]
        chk_re(f"crossarm row {g}",
               rf"\| {g} \| {r.anaesthesia_ratio:.2f} \({r.anaesthesia_lo:.2f}[–-]{r.anaesthesia_hi:.2f}\) \| "
               rf"{r.anaesthesia_p:.2f} \| {r.anaesthesia_call} \| "
               rf"{r.surgery_ratio:.2f} \({r.surgery_lo:.2f}[–-]{r.surgery_hi:.2f}\) \| "
               rf"{r.surgery_p:.2f} \| {r.surgery_call} \|")

    # ---------- G. IEG audit ----------
    lw = j["library_wide_ieg"]
    for g in lw["genes_rising_in_most_celltypes"]:
        chk(f"IEG global {g}", g)
    excluded = lw.get("celltypes_excluded_low_n", [])
    retained = len(ieg.celltype.unique()) - len(excluded)
    chk("IEG retained celltype count", f"保留 {retained} 种类型")
    for g in excluded:
        chk(f"IEG excluded noted {g}", g)
    for g, v in lw["per_gene"].items():
        chk(f"IEG per-gene count {g}",
            f"{g} 在 {v['n_celltypes_up']}/{v['n_celltypes']} 种细胞类型升高")

    # ---------- G2. microglial states ----------
    stt = pd.read_csv(out / f"{ACC}_microglia_states.tsv", sep="\t")
    piv = stt.pivot_table(index=["sample", "group"], columns="mg_state",
                          values="frac_of_microglia", fill_value=0)
    for nm in piv.columns:
        c = piv.loc[piv.index.get_level_values(1) == "Air", nm].mean()
        v = piv.loc[piv.index.get_level_values(1) == "Sevo", nm].mean()
        chk_re(f"state row {nm}",
               rf"\| {nm} \| {100*c:.2f}% \| {100*v:.2f}% \| "
               rf"{v/max(c,1e-9):.2f} \|")

    # ---------- H. claims present, and forbidden claims flagged ----------
    chk("cannot-claim section", "**不可写**")
    chk("can-claim section", "**可写**")
    chk("no cross-study p", "没有任何 p 值跨越两臂")
    chk("six stages table", "麻醉单独臂")

    # ---------- I. numbers that must NOT appear (stale values) ----------
    stale = []
    # the anaesthesia arm's microglial ratio must never be quoted as an expansion
    if "麻醉后微胶质扩增" in doc:
        stale.append("麻醉后微胶质扩增")
    checks.append(("no stale expansion claim", "麻醉后微胶质扩增", not stale))
    if stale:
        fails.append(("no stale expansion claim", str(stale)))

    # ---------- report ----------
    pd.set_option("display.width", 200)
    n_ok = sum(1 for _, _, ok in checks if ok)
    print(f"document: docs/mouse-pnd-anaesthesia-arm_v0.9.md ({len(doc):,} chars)")
    print(f"checks passed: {n_ok}/{len(checks)}")
    if fails:
        print("\nFAILED:")
        for label, needle in fails:
            print(f"  - {label}: expected to find {needle!r}")
        return 1
    print("ALL PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
