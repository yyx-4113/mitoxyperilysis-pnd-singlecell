#!/usr/bin/env python3
"""Stage 18 - gate the v0.8 document against the stage 15/15b/16 artifacts.

Every expected string is derived from a results file, never typed from memory. A failure
means the document and the artifacts disagree, and the document is wrong until proven
otherwise. This is the check that caught two errors in the v0.7 round (a missing QC
number and a phrase that did not match its own assertion).

Usage: python 18_gate_gse267933.py [config/central_config.yaml]
"""

from __future__ import annotations

import itertools
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

FAILS: list[str] = []
N = 0


def chk(label: str, needle: str, doc: str) -> None:
    global N
    N += 1
    if needle not in doc:
        FAILS.append(f"{label}: expected {needle!r}")


def chk_re(label: str, pattern: str, doc: str) -> None:
    global N
    N += 1
    if not re.search(pattern, doc):
        FAILS.append(f"{label}: no line matching {pattern!r}")


def main() -> int:
    cfg = yaml.safe_load(Path(sys.argv[1] if len(sys.argv) > 1
                             else "config/central_config.yaml").read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    res = ws / cfg["paths"]["results_dir"]
    doc = (ws / "docs" / "mouse-pnd-singlecell-controls_v0.8.md").read_text(encoding="utf-8")

    scj = json.loads((res / "GSE267933_sc.json").read_text(encoding="utf-8"))
    sen = json.loads((res / "GSE267933_sensitivity.json").read_text(encoding="utf-8"))
    dup = json.loads((res / "GSE289098_same_libraries.json").read_text(encoding="utf-8"))
    det = json.loads((res / "GSE267933_determinism.json").read_text(encoding="utf-8"))
    t = pd.read_csv(res / "GSE267933_animal_level_tests.tsv", sep="\t").set_index("metric")
    comp = pd.read_csv(res / "GSE267933_composition_by_animal.tsv", sep="\t")
    st = pd.read_csv(res / "GSE267933_microglia_states.tsv", sep="\t")
    eff = pd.read_csv(res / "GSE267933_executable_observed.tsv", sep="\t")
    md = pd.read_csv(res / "GSE267933_cell_metadata.tsv", sep="\t", index_col=0)

    # ---------- A. design -------------------------------------------------
    n_raw = sum(v["cells"] for v in scj["raw_qc"].values())
    chk("cells loaded", f"{n_raw:,}", doc)
    chk("cells retained", f"{scj['n_cells_retained']:,}", doc)
    nf = scj["neuronal_depletion_audit"]["neuron_fraction_of_cells"]
    chk("neuron fraction", f"{100*nf:.2f}%", doc)
    chk("library count", "六份文库", doc)
    chk("clusters", f"{scj['clustering']['n_clusters']} 个簇", doc)
    pa = scj["clustering"]["panel_agreement_rate"]
    chk("panel agreement", f"{100*pa:.1f}%", doc)
    chk("batch dominated", f"{100*scj['clustering']['batch_dominated_cluster_rate']:.1f}%",
        doc)

    # ---------- B. duplicate deposit --------------------------------------
    chk("duplicate verdict", "同一批测序", doc)
    minj = min(r["jaccard"] for r in dup["per_sample"])
    chk("jaccard", f"Jaccard = {minj:.3f}", doc)
    chk("not independent", "不是独立验证集", doc)
    for r in dup["per_sample"]:
        chk(f"count {r['gse267933_sample']}", f"{r['n_gse267933']:,}",
            doc.split("### 1.2")[1].split("## 2")[0])

    # ---------- C. composition -------------------------------------------
    def row(metric, label):
        r = t.loc[metric]
        chk_re(f"composition {label}",
               rf"\| {re.escape(label)} \| {100*r['control_mean']:.1f}% \| "
               rf"{100*r['surgery_mean']:.1f}% \| {r['ratio_surg_over_ctrl']:.2f} "
               rf"\({r['ratio_ci95_lo']:.2f}[–-]{r['ratio_ci95_hi']:.2f}\) \| "
               rf"{r['perm_p_two_sided']:.2f} \|", doc)

    row("fraction_of_cells::microglia", "微胶质 / 全部细胞")
    row("f_microglia_parenchyma", "微胶质 / 实质细胞")

    r_ol = t.loc["microglia_over_oligodendrocyte"]
    chk_re("composition ratio-to-oligo",
           rf"\| 微胶质 / 少突胶质 \| {r_ol['control_mean']:.2f} \| "
           rf"{r_ol['surgery_mean']:.2f} \| {r_ol['ratio_surg_over_ctrl']:.2f} "
           rf"\({r_ol['ratio_ci95_lo']:.2f}[–-]{r_ol['ratio_ci95_hi']:.2f}\) \| "
           rf"{r_ol['perm_p_two_sided']:.2f} \|", doc)

    # ---------- D. gene table --------------------------------------------
    CORE = ["Tlr2", "Tlr4", "Tlr7", "Tlr8", "Myd88", "Bax", "Bak1", "Bid", "Rictor", "Ninj1"]
    for g in CORE:
        r = t.loc[f"microglia_cpm::{g}"]
        chk_re(f"gene {g}",
               rf"\| \*?\*?{g}\*?\*? \| {r['control_mean']:.1f} \| {r['surgery_mean']:.1f} \| "
               rf"{r['ratio_surg_over_ctrl']:.2f} \({r['ratio_ci95_lo']:.2f}"
               rf"[–-]{r['ratio_ci95_hi']:.2f}\) \| {r['perm_p_two_sided']:.2f} \|", doc)
    span = sum(1 for g in CORE
               if t.loc[f"microglia_cpm::{g}"].ratio_ci95_lo <= 1
               <= t.loc[f"microglia_cpm::{g}"].ratio_ci95_hi)
    chk("CI span count", f"{span}/10", doc)

    # ---------- E. states -------------------------------------------------
    p = st.pivot_table(index=["sample", "group"], columns="mg_state",
                       values="frac_of_microglia", fill_value=0)
    def perm(a, b):
        a, b = np.asarray(a, float), np.asarray(b, float)
        obs = np.mean(a) - np.mean(b)
        pool = np.concatenate([a, b])
        n = len(a)
        d = np.array([np.mean(pool[list(s)]) - np.mean(pool[[i for i in range(len(pool))
                                                             if i not in s]])
                      for s in itertools.combinations(range(len(pool)), n)])
        return float((np.abs(d) >= abs(obs) - 1e-12).mean())

    for name in ["homeostatic", "activated_DAM", "proliferating"]:
        c = p.loc[p.index.get_level_values(1) == "Control", name]
        s = p.loc[p.index.get_level_values(1) == "Surgery", name]
        chk_re(f"state {name}",
               rf"\| {name} \| {100*c.mean():.2f}% \| {100*s.mean():.2f}% \| "
               rf"{s.mean()/c.mean():.2f} \| {perm(s, c):.2f} \|", doc)

    # ---------- F. executable cells --------------------------------------
    tot = md.groupby("sample").size()
    for r in eff.itertuples():
        chk_re(f"exec {r.sample}",
               rf"\| {r.sample} \| (对照|手术) \| {r.n_microglia:,} \| {r.n} \| "
               rf"{100*r.frac:.2f}% \| {r.n/tot[r.sample]*1000:.2f} \|", doc)
    r = t.loc["executable_cell_fraction_of_microglia"]
    chk("exec control mean", f"{100*r.control_mean:.2f}%", doc)
    chk("exec surgery mean", f"{100*r.surgery_mean:.2f}%", doc)
    chk_re("exec ratio", rf"ratio {r.ratio_surg_over_ctrl:.2f}"
                          rf"（{r.ratio_ci95_lo:.2f}[–-]{r.ratio_ci95_hi:.2f}）", doc)
    indep = scj["executable_cells"]["independent_expected_frac"]
    chk("independent expectation", f"{100*indep:.2f}%", doc)

    # ---------- G. depth --------------------------------------------------
    d = sen["depth"]
    chk("depth gene diff", f"+{d['median_genes_diff_surgery_minus_control']:.0f}", doc)
    chk("depth gene p", f"p={d['median_genes_perm_p']:.2f}", doc)
    chk("depth umi diff", f"+{d['median_umi_diff']:,.0f}", doc)
    for row_ in sen["depth_matched"]:
        chk_re(f"depth-matched {row_['target_umi']}",
               rf"\| {row_['target_umi']:,} \| {100*row_['control_mean']:.2f}% \| "
               rf"{100*row_['surgery_mean']:.2f}% \| {row_['ratio']:.2f} \| "
               rf"{row_['perm_p']:.2f} \|", doc)

    # ---------- H. null ---------------------------------------------------
    n = sen["detection_matched_null"]
    chk("null median", f"{n['null_ratio_median']:.3f}", doc)
    chk("null q95", f"{n['null_ratio_q95']:.3f}", doc)
    chk("null observed", f"{n['observed_ratio']:.3f}", doc)
    chk("null percentile", f"第 {100*n['percentile_of_observed']:.0f} 百分位", doc)
    chk("null draws", f"{n['n_draws']} 次抽样", doc)
    chk("null pool", f"{n['pool_size']:,} 个候选基因", doc)

    # ---------- I. confounds ---------------------------------------------
    np_ = t.loc["nonparenchymal_frac"]
    chk("nonparen control", f"{100*np_['control_mean']:.1f}%", doc)
    chk("nonparen surgery", f"{100*np_['surgery_mean']:.1f}%", doc)
    cw = comp.pivot_table(index=["sample", "group"], columns="celltype_cluster",
                          values="frac", fill_value=0)["choroid_plexus"] * 100
    ctrl = cw.loc[cw.index.get_level_values(1) == "Control"]
    surg = cw.loc[cw.index.get_level_values(1) == "Surgery"]
    chk("choroid control seq", "/".join(f"{v:.1f}" for v in ctrl), doc)
    chk("choroid surgery seq", "/".join(f"{v:.1f}" for v in surg), doc)
    for g in ["Fos", "Jun"]:
        r = t.loc[f"microglia_IEG_cpm::{g}"]
        chk_re(f"IEG {g}",
               rf"{g} {r['ratio_surg_over_ctrl']:.2f}"
               rf"（{r['ratio_ci95_lo']:.2f}[–-]{r['ratio_ci95_hi']:.2f}）", doc)

    # ---------- J. reproducibility ---------------------------------------
    chk("determinism claim", f"{det['rows_identical']} 个", doc)
    chk("determinism verdict", "完全一致", doc)

    # ---------- K. cannot-claim table ------------------------------------
    for phrase in ["微胶质在 PND 中发生扩增", "四臂可执行细胞在术后增多",
                   "mitoxyperilysis 参与 PND"]:
        chk(f"cannot-claim {phrase}", phrase, doc)
    chk("cannot marker", "不可写", doc)

    print(f"gate: {N - len(FAILS)}/{N} checks passed")
    if FAILS:
        print("\nFAILURES")
        for f in FAILS:
            print("  -", f)
        return 1
    print("document and artifacts agree")
    return 0


if __name__ == "__main__":
    sys.exit(main())
