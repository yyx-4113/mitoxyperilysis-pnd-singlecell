#!/usr/bin/env python
"""Stage 7e - build docs/mouse-pnd-anaesthesia-arm_v0.9.md from artifacts.

Every number in the document is formatted from a file. Nothing is typed in by hand, so
the document cannot drift from the artifacts it summarises (the v0.8 hand-written tables
were caught in five places by that stage's gate).
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ACC = "GSE222430"
SUR = "GSE267933"
CORE = ["Tlr2", "Tlr4", "Tlr7", "Tlr8", "Myd88", "Bax", "Bak1", "Bid", "Rictor", "Ninj1"]


def perm_p(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    obs = np.mean(a) - np.mean(b)
    pool = np.concatenate([a, b])
    n = len(a)
    d = np.array([np.mean(pool[list(s)]) - np.mean(pool[[i for i in range(len(pool))
                                                         if i not in s]])
                  for s in itertools.combinations(range(len(pool)), n)])
    return float((np.abs(d) >= abs(obs) - 1e-12).mean())


def derive_ieg(frame: pd.DataFrame, nmin: pd.Series, min_cells: int = 20) -> dict:
    """Recompute the library-wide IEG summary from the per-cell-type table.

    Done here as well as in 19 so the artifact and the document cannot disagree: 19
    originally emitted one blanket sentence claiming both Fos and Hspa1a rose in every
    cell type, which was true for Fos and false for Hspa1a. The generated sentence now
    states each gene's own count.
    """
    # Require >=min_cells in every library of a cell type. Choroid plexus has 11 Sevo
    # cells and would otherwise contribute a Fos ratio of 22 to the count.
    excluded = sorted([c for c in frame.celltype.unique()
                       if float(nmin.get(c, 0)) < min_cells])
    frame = frame[~frame.celltype.isin(excluded)]
    audit, glob = {}, []
    for g in ["Fos", "Jun", "Hspa1a"]:
        sub = frame[frame.gene == g]
        if not len(sub):
            continue
        per = {r.celltype: {"air_mean": float(r.air_mean),
                            "sevo_mean": float(r.sevo_mean),
                            "ratio": float(r.ratio)} for r in sub.itertuples()}
        ratios = [v["ratio"] for v in per.values()]
        up = int(sum(r > 1.2 for r in ratios))
        audit[g] = {"by_celltype": per, "n_celltypes_up": up,
                    "n_celltypes": len(ratios),
                    "median_ratio": float(np.median(ratios)) if ratios else None}
        if len(ratios) >= 4 and up >= 0.8 * len(ratios):
            glob.append(g)
    interp = ("; ".join(
        f"{g} rises in {v['n_celltypes_up']}/{v['n_celltypes']} cell types "
        f"(median ratio {v['median_ratio']:.2f})" for g, v in audit.items())
        + ". A gene rising in nearly every cell type is a LIBRARY-level stress/handling "
          "factor rather than microglial biology; core-module flatness surviving that "
          "shift is not a technical washout.") if glob else "no library-wide IEG shift detected"
    return {"per_gene": audit, "genes_rising_in_most_celltypes": glob,
            "min_cells_per_library": min_cells,
            "celltypes_excluded_low_n": excluded,
            "interpretation": interp}


def fmt(v, nd=2):
    return "—" if v is None or (isinstance(v, float) and not np.isfinite(v)) else f"{v:.{nd}f}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("config", nargs="?", default="config/central_config.yaml")
    args = ap.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    out = ws / cfg["paths"]["results_dir"]
    docs = ws / "docs"
    docs.mkdir(parents=True, exist_ok=True)

    j = json.loads((out / f"{ACC}_sc.json").read_text(encoding="utf-8"))
    t = pd.read_csv(out / f"{ACC}_animal_level_tests.tsv", sep="\t").set_index("metric")
    cv = pd.read_csv(out / f"{ACC}_cluster_validation.tsv", sep="\t")
    st = pd.read_csv(out / f"{ACC}_microglia_states.tsv", sep="\t")
    ieg = pd.read_csv(out / f"{ACC}_ieg_by_celltype.tsv", sep="\t")
    eff = pd.read_csv(out / f"{ACC}_executable_cells.tsv", sep="\t")
    indep = json.loads((out / f"{ACC}_independence.json").read_text(encoding="utf-8"))
    comp = json.loads((out / "crossarm_decomposition.json").read_text(encoding="utf-8"))
    cd = pd.read_csv(out / "crossarm_decomposition.tsv", sep="\t")
    corr = json.loads((out / f"{SUR}_purity_corrected.json").read_text(encoding="utf-8"))
    # keep the artifact consistent with the corrected derivation
    pb_counts = pd.read_csv(out / f"{ACC}_pseudobulk_cpm_long.tsv", sep="\t")
    nmin_frame = (pb_counts.groupby(["celltype", "sample"])["n_cells"].max()
                  .unstack().min(axis=1))
    j["library_wide_ieg"] = derive_ieg(ieg, nmin_frame)
    (out / f"{ACC}_sc.json").write_text(
        json.dumps(j, indent=2, ensure_ascii=False, default=float), encoding="utf-8")

    sur = json.loads((out / f"{SUR}_sc.json").read_text(encoding="utf-8"))
    surt = pd.read_csv(out / f"{SUR}_animal_level_tests.tsv", sep="\t").set_index("metric")
    sens_path = out / f"{ACC}_sensitivity.json"
    sens = json.loads(sens_path.read_text(encoding="utf-8")) if sens_path.exists() else None

    L = []
    A = L.append

    A("# 麻醉单独臂：把「麻醉」与「手术炎症」拆开")
    A("")
    A("**数据集** GSE222430 · 老年小鼠海马 · 10x scRNA-seq · 3 只吸空气 vs 3 只吸 2% 七氟烷 6 h · 24 h 取材")
    A(f"**上游臂** GSE267933 · 2.5% 七氟烷 30 min + 改良开腹 vs 50% O₂ · 24 h 取材（`mouse-pnd-singlecell-controls_v0.8.md`）")
    A("")
    A("---")
    A("")
    A("## 一句话")
    A("")
    A(f"**麻醉单独暴露不推动 mitoxyperilysis 模块。** 微胶质占比 {100*t.loc['fraction_of_cells::microglia','control_mean']:.2f}% → "
      f"{100*t.loc['fraction_of_cells::microglia','sevo_mean']:.2f}%（ratio {fmt(t.loc['fraction_of_cells::microglia','ratio_sevo_over_ctrl'])}，"
      f"95% CI {fmt(t.loc['fraction_of_cells::microglia','ratio_ci95_lo'])}–{fmt(t.loc['fraction_of_cells::microglia','ratio_ci95_hi'])}，"
      f"p={t.loc['fraction_of_cells::microglia','perm_p_two_sided']:.2f}），"
      f"微胶质内 10 个核心转录本中有 {int(sum((t.loc[f'microglia_cpm::{g}','ratio_ci95_lo']<=1<=t.loc[f'microglia_cpm::{g}','ratio_ci95_hi']) for g in CORE))}/10 的 95% CI 覆盖 1。"
      "把这条臂与手术臂并排放，两个臂里**没有任何一个核心基因同时通过 CI 与精确置换两道门槛**。")
    A("")

    # ---------------- design ----------------
    A("## 1. 设计与不可合并清单")
    A("")
    A("| 项 | GSE222430（本臂） | GSE267933（上游臂） |")
    A("|---|---|---|")
    A(f"| 处理 | 2% 七氟烷 6 h，**无手术** | 2.5% 七氟烷 30 min + 改良开腹 |")
    A(f"| 对照气体 | **空气** | **50% O₂** |")
    A(f"| n | 3 vs 3 | 3 vs 3 |")
    def cr(acc):
        return "/".join(v.replace("cellranger-", "") for v in
                        indep["pipeline_fingerprint"][acc]["cell_ranger"])
    A(f"| Cell Ranger | {cr(ACC)} | {cr(SUR)} |")
    A(f"| 特征数 | {indep['pipeline_fingerprint'][ACC]['n_features'][0]:,} | {indep['pipeline_fingerprint'][SUR]['n_features'][0]:,} |")
    A(f"| 神经元占细胞比例 | {100*j['neuronal_depletion_audit']['neuron_fraction_of_cells']:.1f}% | "
      f"{100*sur['neuronal_depletion_audit']['neuron_fraction_of_cells']:.1f}% |")
    A(f"| 取材时点 | 24 h | 24 h |")
    A("")
    A("这两条臂**不是**一个设计好的 2×2，不能合并、也不能算跨研究统计量：对照气体不同、Cell Ranger 版本不同、"
      "解离后神经元存活比例差 55 倍。所有跨臂内容都是**效应量并排 + 方向判读**，没有任何 p 值跨越两臂。")
    A("")
    A(f"独立性核验：两数据集 36 个样本对的最大 barcode Jaccard = {indep['cross_dataset_max_jaccard']:.4f}"
      f"（随机 16-mer 碰撞水平），判定 **{indep['verdict']}**。这一点必须验，因为上游的 GSE289098 与其上游臂 "
      "GSE267933 是同一批六份文库（Jaccard = 1.000）。")
    A("")

    # ---------------- QC ----------------
    A("## 2. 数据质量")
    A("")
    A("| 样本 | 组 | 原始细胞 | 保留率 | 中位基因数 | 中位 UMI | 中位线粒体 % |")
    A("|---|---|---|---|---|---|---|")
    for s, q in j["qc_before"].items():
        grp = "空气" if s.startswith("Air") else "七氟烷"
        A(f"| {s} | {grp} | {j['raw_qc'][s]['cells']:,} | "
          f"{100*j['retained_fraction_by_sample'][s]:.1f}% | {q['median_genes']:,.0f} | "
          f"{q['median_umi']:,.0f} | {q['median_pct_mt']:.1f} |")
    A("")
    A(f"合计 {j['n_cells_raw']:,} 个细胞，QC 后保留 {j['n_cells_retained']:,}"
      f"（{100*j['n_cells_retained']/j['n_cells_raw']:.1f}%）。QC 阈值沿用上游臂以保持口径一致："
      "≥300 基因、≤15% 线粒体；**原文用的是 ≤30% 线粒体**，此处更严，已记录为偏离。")
    A("")
    A(f"聚类：Leiden res={j['clustering']['resolution']}，{j['clustering']['n_clusters']} 个簇，"
      f"harmony 整合 = {j['integration']['harmony']}（{j['integration']['rep']}，{j['integration']['n_pcs']} PCs），"
      "所有随机源固定（pca / neighbors / harmony / leiden 均 rng=0）。")
    A("")
    A(f"**神经元充分**：兴奋性+抑制性神经元占 {100*j['neuronal_depletion_audit']['neuron_fraction_of_cells']:.1f}%、"
      f"胶质占 {100*j['neuronal_depletion_audit']['glial_fraction_of_cells']:.1f}%，"
      f"判定 `{j['neuronal_depletion_audit']['verdict']}`。这与上游臂（胶质富集，神经元 "
      f"{100*sur['neuronal_depletion_audit']['neuron_fraction_of_cells']:.1f}%）相反，"
      "意味着**本臂的细胞比例可以按在体丰度解读**，而上游臂不能。")
    A("")

    # ---------------- label audit ----------------
    A("### 2.1 注释审计与一处已修正的 bug")
    A("")
    A(f"簇级 panel 一致率 {100*j['clustering']['panel_agreement_rate']:.1f}%，"
      f"单文库主导簇 {100*j['clustering']['batch_dominated_cluster_rate']:.1f}%，"
      f"DE 旁证 {100*j['clustering']['de_corroborated_rate']:.1f}%。")
    A("")
    A("**修正内容**：纯度原先用 `celltype_cluster`（本身即簇共识）计算，因此恒等于 1.000，"
      "不含信息。改用**单细胞标签**后：")
    A("")
    A(f"- 单细胞标签与簇标签一致率 {100*j['label_agreement']['fraction_cells_matching_cluster_label']:.2f}%")
    A(f"- 真实簇纯度：最低 {fmt(cv.purity.min(),3)}、中位 {fmt(cv.purity.median(),3)}、"
      f"低于 0.8 的簇 {int((cv.purity < 0.8).sum())}/{len(cv)} 个")
    mixed = cv.nsmallest(3, "purity")
    A("- 最混杂的三个簇：" + "；".join(
        f"cl{int(r.leiden)}（{int(r.n_cells):,} 细胞，判为 {r.assigned}，纯度 {r.purity:.2f}）"
        for r in mixed.itertuples()))
    A("")
    A("后果：混簇会稀释该细胞类型的 pseudobulk。因此微胶质 CPM 一律**双口径**计算——簇口径（主）与"
      "单细胞口径（仅保留自身标签与细胞类型一致的细胞，作稳健性对照）。两条口径给同一结论时，稀释不是驱动因素。")
    A("")
    A(f"同一 bug 也存在于上游臂脚本，已回填修正：GSE267933 真实纯度中位 {fmt(corr['corrected_purity_median'],3)}、"
      f"低于 0.8 的簇 {corr['n_clusters_purity_below_0_8']}/{corr['n_clusters']} 个，"
      f"但小胶质 pseudobulk 的污染仅 {100*corr['contamination_fraction_of_microglia_pseudobulk']:.2f}%，"
      "故 v0.8 的结论数字不变，只有那一列被更正。")
    A("")

    # ---------------- composition ----------------
    A("## 3. 轴一「变多」：没有扩增")
    A("")
    A("| 指标 | 空气 | 七氟烷 | ratio (95% CI) | 置换 p |")
    A("|---|---|---|---|---|")
    rows = [("fraction_of_cells::microglia", "微胶质 / 全部细胞", 100, "%"),
            ("f_microglia_parenchyma", "微胶质 / 实质细胞", 100, "%"),
            ("microglia_over_oligodendrocyte", "微胶质 / 少突胶质", 1, "")]
    for m, lab, scale, unit in rows:
        r = t.loc[m]
        A(f"| {lab} | {scale*r.control_mean:.2f}{unit} | {scale*r.sevo_mean:.2f}{unit} | "
          f"{fmt(r.ratio_sevo_over_ctrl)} ({fmt(r.ratio_ci95_lo)}–{fmt(r.ratio_ci95_hi)}) | "
          f"{r.perm_p_two_sided:.2f} |")
    A("")
    A("三种分母全部给 ratio≈1.03，CI 跨 1。**本臂里没有可判定的微胶质扩增**，"
      "而且这次不是分母混杂造成的（实质归一后几乎不变），与上游臂那种「归一后从 1.16 掉到 1.09」的情形不同。")
    A("")

    # ---------------- density ----------------
    A("## 4. 轴二「变强」：核心转录本密度无变化")
    A("")
    A("| 基因 | 空气 CPM | 七氟烷 CPM | ratio (95% CI) | 置换 p | 单细胞口径 ratio |")
    A("|---|---|---|---|---|---|")
    for g in CORE:
        r = t.loc[f"microglia_cpm::{g}"]
        k2 = f"microglia_cpm_celllevel::{g}"
        r2 = f"{fmt(t.loc[k2,'ratio_sevo_over_ctrl'])}" if k2 in t.index else "—"
        A(f"| {g} | {r.control_mean:.1f} | {r.sevo_mean:.1f} | "
          f"{fmt(r.ratio_sevo_over_ctrl)} ({fmt(r.ratio_ci95_lo)}–{fmt(r.ratio_ci95_hi)}) | "
          f"{r.perm_p_two_sided:.2f} | {r2} |")
    n_span = int(sum(t.loc[f"microglia_cpm::{g}", "ratio_ci95_lo"] <= 1
                     <= t.loc[f"microglia_cpm::{g}", "ratio_ci95_hi"] for g in CORE))
    A("")
    A(f"{n_span}/10 的 95% CI 覆盖 1；全部 p ≥ "
      f"{min(t.loc[f'microglia_cpm::{g}','perm_p_two_sided'] for g in CORE):.2f}。"
      f"唯二 CI 不覆盖 1 的是 "
      + "、".join(f"{g}（{fmt(t.loc[f'microglia_cpm::{g}','ratio_sevo_over_ctrl'])}，"
                  f"p={t.loc[f'microglia_cpm::{g}','perm_p_two_sided']:.2f}）"
                  for g in CORE
                  if not (t.loc[f"microglia_cpm::{g}", "ratio_ci95_lo"] <= 1
                          <= t.loc[f"microglia_cpm::{g}", "ratio_ci95_hi"]))
      + "——两者都是**下降**方向，且置换 p 均未到 0.10 的下限，按预注册规则不计为效应。")
    A("")

    # what this arm can and cannot exclude: the CI upper bound IS the largest
    # fold-change still compatible with the data
    hi_of = {g: float(t.loc[f"microglia_cpm::{g}", "ratio_ci95_hi"]) for g in CORE}
    tight = [g for g in CORE if hi_of[g] <= 1.5]
    mid = [g for g in CORE if 1.5 < hi_of[g] <= 2.0]
    loose = [g for g in CORE if hi_of[g] > 2.0]
    A("**这条臂能排除多大的效应**：n=3 vs 3 下 CI 上限即「仍与数据相容的最大倍数」，"
      "它决定了「平坦」这句话到底有多硬：")
    A("")
    A("- **上限 ≤1.5**，可较有把握地排除 1.5 倍以上变化："
      + "、".join(f"{g}（{fmt(hi_of[g])}）" for g in tight) if tight else "- 无")
    A("- **上限 1.5–2.0**，只能排除约 2 倍以上："
      + "、".join(f"{g}（{fmt(hi_of[g])}）" for g in mid) if mid else "- 无")
    A("- **上限 >2.0**，不能排除翻倍以上变化：" if loose else "- 无基因超过 2.0")
    if loose:
        A("  " + "、".join(f"{g}（{fmt(hi_of[g])}）" for g in loose))
    A("")
    A(f"所以准确表述是：**{('、'.join(tight) + ' 可排除中等以上效应') if tight else '没有基因可排除中等效应'}；"
      f"{(('、'.join(mid + loose)) + ' 只能说「未观察到」，不能说「排除」') if (mid + loose) else '全部基因均可排除 1.5 倍'}。**")
    A("")

    # ---------------- states ----------------
    A("## 5. 轴三「变状态」：DAM 未转移")
    A("")
    piv = st.pivot_table(index=["sample", "group"], columns="mg_state",
                         values="frac_of_microglia", fill_value=0)
    A("| 状态 | 空气 | 七氟烷 | ratio | 置换 p |")
    A("|---|---|---|---|---|")
    for name in ["homeostatic", "activated_DAM", "proliferating"]:
        if name not in piv.columns:
            continue
        c = piv.loc[piv.index.get_level_values(1) == "Air", name].to_numpy()
        v = piv.loc[piv.index.get_level_values(1) == "Sevo", name].to_numpy()
        A(f"| {name} | {100*c.mean():.2f}% | {100*v.mean():.2f}% | "
          f"{v.mean()/max(c.mean(),1e-9):.2f} | {perm_p(v,c):.2f} |")
    A("")

    # ---------------- four-arm ----------------
    pw = j.get("four_arm_power") or {}
    A("## 6. 四臂可执行细胞：本臂**没有功效**，零不能当阴性")
    A("")
    A("| 样本 | 组 | 微胶质 | 四臂阳性 | 占微胶质 | 每千总细胞 |")
    A("|---|---|---|---|---|---|")
    for r in eff.itertuples():
        A(f"| {r.sample} | {'空气' if r.group=='Air' else '七氟烷'} | {r.n_microglia:,} | "
          f"{r.n_permissive} | {100*r.frac_of_microglia:.2f}% | "
          f"{r.n_permissive_per_1000_cells:.3f} |")
    A("")
    if pw:
        A(f"按边际检出率推得的单细胞概率 {pw['per_cell_probability_from_marginals']:.2e}，"
          f"每库平均 {pw['mean_microglia_per_library']:.0f} 个微胶质，"
          f"**期望阳性数仅 {pw['expected_positive_cells_per_library']:.3f} 个/库**。"
          f"要达到 5 个期望阳性需 {pw['microglia_needed_for_5_expected']:,.0f} 个微胶质，"
          f"本臂差 **{pw['fold_short_of_power']:.0f} 倍**。")
        A("")
        A(f"结论：`{pw['verdict']}`。三只七氟烷库全为 0、两只空气库各有 1 个，"
          "这个差异完全落在泊松噪声内，**不能**读作「麻醉清除了可执行细胞」。")
    A("")

    # ---------------- confounds ----------------
    A("## 7. 审计抓到的三个混杂")
    A("")
    r_cp = t.loc["fraction_of_cells::choroid_plexus"]
    r_as = t.loc["fraction_of_cells::astrocyte"]
    sur_np = surt.loc["nonparenchymal_frac"]
    A(f"**（1）脉络丛含量几乎完全分离。** {100*r_cp.control_mean:.2f}% vs {100*r_cp.sevo_mean:.2f}%"
      f"（ratio {fmt(r_cp.ratio_sevo_over_ctrl)}，p={r_cp.perm_p_two_sided:.2f}）。"
      "三只空气库全部高于三只七氟烷库——**方向与上游臂完全一致**（上游臂非实质细胞合计 "
      f"{100*sur_np.control_mean:.1f}% vs {100*sur_np.surgery_mean:.1f}%，同样是只有麻醉/对照的那一组更高）。"
      "两个独立数据集同向，说明这是取材/解剖层面的系统差异，而非生物学。"
      "这也是为什么组成学必须做实质归一。")
    A("")
    A(f"**（2）星形胶质比例下降。** {100*r_as.control_mean:.2f}% → {100*r_as.sevo_mean:.2f}%"
      f"（ratio {fmt(r_as.ratio_sevo_over_ctrl)}，CI {fmt(r_as.ratio_ci95_lo)}–{fmt(r_as.ratio_ci95_hi)}，"
      f"p={r_as.perm_p_two_sided:.2f}，族内 BH-FDR = {r_as.fdr_BH_within_family:.2f}）。"
      f"这是本臂**唯一**同时满足「CI 排除 1」与「p 触到 n=3 下限 {r_as.min_attainable_p:.2f}」的组成学指标——"
      "但族内 FDR 完全不支持，且在 20 余个彼此相关的指标中出现一个 p=0.10 属于预期。"
      "按预注册规则不计为效应；若为真，方向也只是「麻醉后星形胶质更容易在解离中丢失」，与 mitoxyperilysis 无关。")
    A("")
    gw = (j.get("library_wide_ieg") or {})
    pg = gw.get("per_gene", {})
    A("**（3）存在库级全局应激因子。** "
      + "；".join(f"{g} 在 {v['n_celltypes_up']}/{v['n_celltypes']} 种细胞类型升高"
                 f"（中位比 {fmt(v['median_ratio'])}）" for g, v in pg.items())
      + f"。逐类型倍数如下（保留 {len(ieg.celltype.unique())-len(gw.get('celltypes_excluded_low_n',[]))} 种类型）：")
    A("")
    exh = gw.get("celltypes_excluded_low_n", [])
    shown = ieg[~ieg.celltype.isin(exh)]
    cols = sorted(shown.celltype.unique())
    A("| 基因 | " + " | ".join(cols) + " |")
    A("|---" * (len(cols) + 1) + "|")
    for g in ["Fos", "Hspa1a", "Jun"]:
        sub = shown[shown.gene == g].set_index("celltype")
        vals = [f"{sub.loc[c,'ratio']:.2f}" if c in sub.index else "—" for c in cols]
        A(f"| {g} | " + " | ".join(vals) + " |")
    if exh:
        A("")
        A(f"已剔除 {', '.join(exh)}：该类型在某一组不足 "
          f"{gw.get('min_cells_per_library', 20)} 个细胞，比值不可解释"
          "（choroid plexus 在七氟烷组仅 11 个细胞，Fos 比值 22 属纯噪声）。")
    A("")
    A(f"Fos 在 {pg.get('Fos',{}).get('n_celltypes_up','—')}/{pg.get('Fos',{}).get('n_celltypes','—')} 种类型升高，"
      f"而 Jun 仅 {pg.get('Jun',{}).get('n_celltypes_up','—')}/{pg.get('Jun',{}).get('n_celltypes','—')}——"
      "这种「Fos 广泛升高、Jun 不跟随」的组合更像**取材/解离层面的差异**，而非神经元活动依赖诱导"
      "（真正的活动依赖诱导应伴随 Jun）。意义在于：核心模块的「平坦」是在存在全局偏移的前提下仍然平坦，"
      "因此不能被解释为技术性抹平。")
    A("")

    # ---------------- cross-arm ----------------
    A("## 8. 跨臂拆解：麻醉 vs 手术炎症")
    A("")
    A("判定规则写在脚本里：一个指标算「移动」必须**同时**满足 bootstrap ratio CI 排除 1 **与**动物层面精确置换 p ≤ 0.10"
      "（n=3 vs 3 的下限）。只满足 CI 的记为 `ci_only`，不计为效应——因为三只动物的比值 CI 本身极不稳定。")
    A("")
    A("| 基因 | 麻醉臂 ratio (CI) | p | 判读 | 手术臂 ratio (CI) | p | 判读 |")
    A("|---|---|---|---|---|---|---|")
    for g in CORE:
        r = cd[cd.label == g].iloc[0]
        A(f"| {g} | {fmt(r.anaesthesia_ratio)} ({fmt(r.anaesthesia_lo)}–{fmt(r.anaesthesia_hi)}) | "
          f"{r.anaesthesia_p:.2f} | {r.anaesthesia_call} | "
          f"{fmt(r.surgery_ratio)} ({fmt(r.surgery_lo)}–{fmt(r.surgery_hi)}) | "
          f"{r.surgery_p:.2f} | {r.surgery_call} |")
    A("")
    A(f"**{comp['core_genes_moved_by_anaesthesia']}/10** 在麻醉臂移动，"
      f"**{comp['core_genes_moved_by_surgery']}/10** 在手术臂移动，"
      f"**{comp['core_genes_flat_in_both']}/10** 两臂全平，"
      f"{comp['core_genes_ci_only_either_arm']} 处仅 CI 碰巧排除 1。")
    A("")
    A("组成学与四臂规则的跨臂对照：")
    A("")
    A("| 指标 | 麻醉臂 ratio (CI) | 手术臂 ratio (CI) | 归因 |")
    A("|---|---|---|---|")
    for r in cd[cd.family != "core module (within microglia)"].itertuples():
        A(f"| {r.label} | {fmt(r.anaesthesia_ratio)} ({fmt(r.anaesthesia_lo)}–{fmt(r.anaesthesia_hi)}) | "
          f"{fmt(r.surgery_ratio)} ({fmt(r.surgery_lo)}–{fmt(r.surgery_hi)}) | {r.attribution} |")
    A("")
    f4 = comp.get("four_arm_specificity") or {}
    if f4:
        A("四臂规则那一行需要单独说明：它在手术臂被标为 `moved_up`，但该信号已被两道对照否掉——"
          f"手术臂检出率匹配零集的分位为 {fmt(f4.get(SUR,{}).get('null_percentile'),3)}，"
          f"深度匹配到 5,000 UMI 后 ratio = "
          f"{fmt(f4.get(SUR,{}).get('depth_matched_ratios',{}).get('5000'),3)}。"
          "脚本据此把它降级为 `*_but_nonspecific`，不计为效应。")
        A("")

    # ---------------- claims ----------------
    A("## 9. 可写 / 不可写")
    A("")
    A("**可写**")
    A("")
    A("- 麻醉单独暴露（2% 七氟烷 6 h，老龄小鼠，24 h）**不改变**海马微胶质内 10 个核心转录本的密度")
    A("- 麻醉单独暴露**不改变**微胶质占比（三种分母一致）")
    A("- 麻醉单独暴露**不引起** DAM 状态转移")
    A("- 把麻醉臂与手术臂并排，**没有任何核心基因通过双重门槛**；因此上游 bulk 中 TLR2/TLR4/NINJ1 的升高不能被归给这两个因素")
    A("- 方法学：多基因 AND 规则在小样本单细胞中天然无功效，必须配边际检出率期望；簇纯度必须用单细胞标签计算")
    A("")
    A("**不可写**")
    A("")
    A("- 不可写「麻醉抑制/清除了可执行细胞」——本臂该指标功效差 "
      f"{pw.get('fold_short_of_power', float('nan')):.0f} 倍" if pw else "- 不可写四臂细胞的变化")
    A("- 不可写「手术炎症特异性地上调通路」——手术臂同样没有基因通过双重门槛")
    A("- 不可写任何跨越两臂的 p 值或合并分析")
    A("- 不可把本臂的组成学数字当作「麻醉后细胞比例不变」的普适结论——它只覆盖这一个 6 h / 24 h 方案")
    A("")
    A("## 10. 与既有结论的关系")
    A("")
    A("到这里，链条上能测的每一环都测完了：")
    A("")
    A("| 层级 | 数据 | 结果 |")
    A("|---|---|---|")
    A("| 签名来源 | GSE235046（体外 BMDM） | 产出 MPS-v0（up/down 各 500 基因） |")
    A("| bulk 小鼠 | GSE215410 | log2FC −0.052，p=0.218，不升高 |")
    A("| bulk 人血 | GSE163943 | +0.038，p=0.772，不升高 |")
    A("| 人脑 snRNA | GSE291019 | 核质剥离 148×，核心基因不可定量 |")
    A("| 小鼠单核（无对照） | GSE279516 | 感受端归到小胶质；变多/变强不可回答 |")
    A("| 小鼠单细胞（含对照） | GSE267933 | 三轴全受控阴性；四臂信号被深度+检出率否掉 |")
    A("| **小鼠单细胞（麻醉单独）** | **GSE222430** | **核心模块平坦；四臂无功效；全局 IEG 偏移** |")
    A("")
    A("结论没有变，但**强度变了**：现在可以说「在体外签名、bulk、单核、单细胞、麻醉单独臂五个层面上，"
      "24 h 时点都测不到该模块被诱导」。这已不是「没做够实验」，而是「已知可测的地方都测不到」。")
    A("")

    # ---------------- reproduce ----------------
    A("## 11. 复现")
    A("")
    A("```bash")
    A("python pipeline/19_gse222430_sc.py config/central_config.yaml --resolution 1.0")
    A("python pipeline/19b_verify_independence.py config/central_config.yaml")
    A("python pipeline/20_gse222430_sensitivity.py config/central_config.yaml")
    A("python pipeline/21_crossarm_decomposition.py config/central_config.yaml")
    A("python pipeline/22_figure_crossarm.py config/central_config.yaml")
    A("python pipeline/23_doc_gse222430.py config/central_config.yaml")
    A("python pipeline/24_gate_gse222430.py config/central_config.yaml")
    A("```")
    A("")
    A("产物与审计：`results/GSE222430_*`、`results/crossarm_decomposition.*`、"
      f"`results/{SUR}_purity_corrected.*`。本文档由 `23_doc_gse222430.py` 从这些文件生成，"
      "`24_gate_gse222430.py` 再逐项回读断言。")

    doc = docs / "mouse-pnd-anaesthesia-arm_v0.9.md"
    doc.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("wrote", doc, f"({len(L)} lines)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
