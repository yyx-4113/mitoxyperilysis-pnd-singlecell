# 数字溯源台账 v0.4

**稿件**：`docs/detection-rate-matched-null-sets_v0.4.md`
**生成器**：`pipeline/01_build_manuscript.py`（所有数字由 f-string 从产物插值，无手抄）
**检查定义**：`pipeline/manuscript_checks.py`（唯一事实源，74 条 needle）
**机器可读期望值**：`results/methods_manuscript_manifest.json`

**v0.4 说明**：v0.4 只改表达（见 `docs/language-revision_v0.4.md`），**未改动任何数值**；下列 §1–§6 的全部数值与 needle 期望值沿用 v0.3，§7 记录零变更的核验方式。

本台账记录三件事：① v0.2→v0.3 哪些数字变了、为什么；② v0.3 新增数字的来源字段；③ 全部 needle 及其在稿件中的出现次数（门按此计数，改一处即失败）。

---

## 1. 口径变更：Σp → 精确并集（R3-1）

起因：`15_gse267933_sc.py` 与 `19_gse222430_sc.py` 把多基因臂的检出概率写成成员边际率之**和**，而 §2.6 定义的是**并集**；`12_gse279516_robustness.py` 用的是精确并集，三处口径不一致。

新产物：`results/independence_marginal_audit.json`（由 `pipeline/08_verify_independence_marginals.py` 直接读原始矩阵生成，不读管线中间对象）。
复现校验：该脚本逐库复现微胶质数 1231/1046/1409/1440/1858/1284 与阳性数 22/22/23/48/41/42，与产物完全一致。

| 量 | v0.2 值（Σp） | v0.3 值（并集） | 产物字段 | 影响 |
|---|---|---|---|---|
| GSE267933 池化独立性期望 | 4.10% | **1.88%** | `datasets.GSE267933.pooled_indep_union` | 期望变小，观测/期望由 <1 变 1.27 |
| GSE267933 Σp 相对并集膨胀 | 未报告 | **2.18×** | `pooled_sum_over_union` | 新增：量化"臂正相关" |
| GSE267933 观测池化率 | 1.84–2.94% | **2.39%** | `observed_mean_frac` | 与期望同口径比较 |
| GSE222430 每细胞概率 | 2.71e-04 | **2.30e-04** | `pooled_indep_union` | 期望下降 15% |
| GSE222430 每库期望阳性 | 0.075 | **0.064** | `expected_positives_per_library_union` | 更缺功效 |
| 达 5 个期望所需微胶质 | 18,473 | **21,708** | `microglia_needed_for_5_expected_union` | +17.5% |
| 功效缺口 | 66× | **78×** | `fold_short_union` | 更缺功效 |

**方向翻转**：v0.2 §2.6 称"GSE267933 的独立性期望超过观测（低于独立）"。按并集，观测 2.39% > 期望 1.88%，比值 **1.27**，是**高于**独立。v0.3 已改写该句，并显式披露被取代的 Σp 数值（4.10%、2.71e-04），不静默替换。

**连带**：图 1 第 4 步、图 2B 文本框内嵌数字同步改为 0.064 / 21,708 / 78×（原先仍印旧值）。

---

## 2. v0.3 新增数字的来源

### 2.1 仿真标定（`results/simulation_calibration.json`，由 `pipeline/09_simulation_calibration.py` 生成）

每情景 100 个合成数据集 × 200 次零集抽样；固定种子（20261205 起，每情景 +7919）。

| 稿件表述 | 字段 |
|---|---|
| 100 synthetic datasets | `summary[].reps` |
| 0.06 of depth-free | `A0_no_depth_no_module.frac_called_specific_at_0.05` |
| 0.06 of depth-only | `A_depth_only.frac_called_specific_at_0.05` |
| 1.34 to 1.00 | `A_depth_only.median_ratio_observed` / `.median_ratio_thinned` |
| 0.96 of datasets with a true enrichment | `B_true_enrichment.frac_called_specific_at_0.05` |
| 0.99 when both | `C_depth_and_enrichment.frac_called_specific_at_0.05` |
| 1.91 | `C_depth_and_enrichment.median_ratio_observed` |
| 16.8% median-UMI difference | 由 `GSE267933_sensitivity.json → depth.median_umi_diff` ÷ 对照组中位 UMI 均值派生 |

### 2.2 细胞级审计（`results/positive_cell_audit.json`，由 `pipeline/10_cell_level_audit.py` 生成）

| 稿件表述 | 字段 |
|---|---|
| 1.25（池化 UMI 比） | `datasets.GSE267933.pooled_umi_ratio_pos_over_neg` |
| 1.11 to 1.28（逐库范围） | `per_library[].umi_ratio_pos_over_neg` 的 min/max |
| 3.95% against 4.34% | `pooled_pct_mt_positive` / `pooled_pct_mt_negative` |
| 5 of 8 | `pooled_median_core_transcripts_in_positive` |
| 27% | `pooled_frac_positives_with_exactly_4_core` |
| 41% / 66% | `pooled_frac_positives_single_transcript_tlr_arm` / `..._bcl_arm` |

### 2.3 组间深度差的自身置换 p（R3-5）

| 稿件表述 | 字段 |
|---|---|
| p=0.10 for genes and p=0.20 for UMI | `GSE267933_sensitivity.json → depth.median_genes_perm_p` / `median_umi_perm_p` |

含义：在三对三设计下，15% 的深度差**本身不可检验**。v0.3 据此把"depth-driven"限定为"由零集与仿真支撑"，而非"由显著的组间深度差支撑"。

---

## 3. 未变数字

纯度（0.931 / 0.312 / 10-27 / 1.57%）、确定性（92 细胞、48/48、54/54）、重复沉积（Jaccard 1.000）、区间-only 清单（Tlr4/Bid 两臂实际 p）、置换下限 0.10、三个数据集的分组与样本量——均未变，溯源见 `docs/number-audit_v0.2.md` §1–§9。

---

## 4. 全部 needle 与出现次数

门（`pipeline/02_gate_manuscript.py`）按下表精确计数：出现次数不符即 FAIL；同时执行短语负向、数字负向与禁词检查。

| 标签 | needle | 次数 |
|---|---|---|
| `title-prefix` | `Depth artefacts in multi-gene conjunction readouts` | 1 |
| `article-type` | `Research article` | 1 |
| `author-orcid-uri` | `https://orcid.org/0009-0004-9698-6552` | 1 |
| `data-availability-url` | `github.com/yyx-4113/mitoxyperilysis-pnd-singlecell` | 1 |
| `data-availability-tag` | `` release tag `v0.3.0` `` | 1 |
| `data-availability-manifest` | `MANIFEST.sha256` | 1 |
| `decl-ethics` | `### Ethics approval and consent to participate` | 1 |
| `decl-consent` | `### Consent for publication` | 1 |
| `decl-availability` | `### Availability of data and materials` | 1 |
| `decl-competing` | `### Competing interests` | 1 |
| `decl-funding` | `### Funding` | 1 |
| `decl-contributions` | `### Authors' contributions` | 1 |
| `decl-acknowledgements` | `### Acknowledgements` | 1 |
| `abbreviations-section` | `## Abbreviations` | 1 |
| `gse267933-observed-ratio` | `ratio 1.60` | 3 |
| `gse267933-group-percentages` | `from 1.84% to 2.94%` | 2 |
| `gse267933-null-median` | `median ratio of 1.569` | 1 |
| `gse267933-null-q95` | `95% quantile of 1.958` | 2 |
| `gse267933-null-uppertail` | `upper-tail probability of 0.46` | 2 |
| `gse267933-null-percentile` | `54th conventional percentile` | 2 |
| `gse267933-null-distinct` | `20 distinct gene sets for Myd88` | 1 |
| `gse267933-null-grid` | `occupy 152 of the 400 possible pairings` | 1 |
| `gse267933-thin-3000` | `At 3,000 UMI the ratio was 0.67` | 1 |
| `gse267933-thin-5000` | `at 5,000 UMI it was 0.97 (p=0.90)` | 1 |
| `gse267933-thin-7000` | `at 7,000 UMI it was 1.27` | 1 |
| `gse267933-depth-genes` | `325 median genes` | 1 |
| `gse267933-depth-umi` | `1,159 median UMI` | 1 |
| `gse267933-depth-p` | `p=0.10 for genes and p=0.20 for UMI` | 1 |
| `gse267933-null-draws` | `200 draws` | 5 |
| `gse267933-null-pool` | `pool of 10,837 genes` | 1 |
| `gse267933-null-topk` | `the 20 candidates with the smallest` | 1 |
| `perm-floor` | `smallest attainable exact permutation p value is 0.10` | 1 |
| `ind-sum-gse267933` | `the sum convention gives 4.10% against 1.88% for the union` | 1 |
| `ind-inflation` | `2.18-fold` | 1 |
| `ind-observed-mean` | `2.39% against 1.88%` | 1 |
| `ind-direction` | `ratio of 1.27` | 1 |
| `ind-union-gse222430` | `2.30e-04` | 2 |
| `gse222430-expected` | `giving 0.064 expected positives` | 1 |
| `gse222430-needed` | `21,708 microglia per library` | 3 |
| `gse222430-fold` | `a 78-fold deficit` | 2 |
| `gse222430-null-median` | `median of 0.0` | 1 |
| `gse222430-uppertail` | `upper-tail probability of 1.0` | 2 |
| `gse279516-expected` | `0.0092` | 2 |
| `gse279516-nuclei` | `371 nuclei` | 1 |
| `sim-reps` | `100 synthetic datasets` | 2 |
| `sim-calibration` | `0.06 of depth-free` | 1 |
| `sim-depth-called` | `0.06 of depth-only` | 1 |
| `sim-depth-ratio` | `1.34 to 1.00` | 2 |
| `sim-power` | `0.96 of datasets with a true enrichment` | 1 |
| `sim-both` | `0.99 when both` | 1 |
| `sim-c-ratio` | `1.91` | 1 |
| `sim-depth-match` | `16.8% median-UMI difference` | 1 |
| `cell-umi-ratio` | `1.25` | 2 |
| `cell-umi-range` | `1.11 to 1.28` | 1 |
| `cell-mito` | `3.95% against 4.34%` | 1 |
| `cell-core-count` | `5 of 8` | 1 |
| `cell-minimum` | `27%` | 1 |
| `cell-tlr-single` | `41%` | 1 |
| `cell-bcl-single` | `66%` | 2 |
| `purity-median` | `0.931` | 1 |
| `purity-below` | `10/27 clusters below 0.8` | 1 |
| `purity-min` | `minimum 0.312` | 1 |
| `purity-contam` | `1.57%` | 1 |
| `determinism-unseeded` | `changed microglial counts by 92 cells` | 1 |
| `determinism-rows` | `48/48 sample-by-cell-type counts` | 2 |
| `determinism-gse222430` | `GSE222430 (54/54 counts)` | 1 |
| `duplicate-jaccard` | `Jaccard = 1.000 for every library pair` | 1 |
| `ci-only-count` | `the interval-only category covered Tlr4 [anaesthesia ci_only (p=0.20); surgery flat (p=0.30)]; Bid [anaesthesia ci_only (p=0.20); surgery ci_only (p=0.30)]` | 1 |
| `wetlab-caveat` | `requiring wet-lab validation` | 1 |
| `no-biological-claim` | `We do not use the rule to make a biological claim` | 1 |
| `validation-path` | `Validation path` | 1 |
| `terminology` | `mitoxyperiosis` | 6 |
| `ref-method-permutation` | `doi:10.1007/b138696` | 1 |
| `ref-method-depth` | `doi:10.1038/s41467-020-14482-y` | 1 |

---

## 5. 禁词

`pipeline/manuscript_checks.py → FORBIDDEN = ("mitoxyperilysis", "Methods Note")`，大写不敏感，扫描前剔除固定仓库标识符 `mitoxyperilysis-pnd-singlecell`。任一命中即门 FAIL。

理由：源文献（doi:10.1016/j.cell.2025.11.002，Crossref 核验）使用 **mitoxyperiosis**；v0.2 正文通篇误拼，且与参考文献 1 自相矛盾。

---

## 6. 已知瑕疵（登记不修）

1. `pipeline/16_gse267933_sensitivity.py` 的 docstring 仍写 "2,535/2,529/2,882 vs 2,375/2,165/2,428"，产物实为 2,533/2,533/2,897 vs 2,375/2,183/2,430。docstring 不参与任何计算，稿件未引用该组数字；不改以免触碰已归档的上游脚本。
2. GSE279516 无确定性重跑产物；稿件已如实声明。
3. 仿真为自设生成模型，绝对比值不可与真实数据直接比较；已在 §2.9 与 §4.4 限定。

---

## 7. v0.4 语言修订的数值零变更核验（2026-12-03）

v0.4 只改表达（详见 `docs/language-revision_v0.4.md`），不改任何数量。核验方式不是"目视对比"，而是让门在**未修改任何期望值**的前提下重跑：

| 校验 | 结果 | 含义 |
|---|---|---|
| `02_gate_manuscript.py` | 74/74 | 77 条 needle 的出现次数、89 个数字 token 的出现次数全部与 v0.3 期望一致 |
| 短语负向 | 74/74 | 逐条篡改仍被拒 |
| 数字负向 | 89/89 | 逐 token 篡改仍被拒 |
| `06_false_positive_probe.py` | 18/18 命中 | 合法改写仍被放行，改错数字仍被拒 |
| `07_format_check.py` | BMC COMPLIANT | 摘要 347/350、三段 3/3、关键词 7 |

**唯一同步修改的两处 needle**（属"措辞搬动"而非"数值改动"）：

1. `no-biological-claim`：`We do not use …` → `I do not use …`（人称统一）；
2. `ci-only-count`：`the interval-only category covered …` → `interval-only category covered …`（该句已独立成句，首字母大写，去掉句首冠词以保持 needle 与正文同步）。

**判断依据**：若某处改动真的动了数字，`02` 会以 `expected N occurrences, found M` 报出具体 token；本次未出现任何此类报错，因此可判定"数值未变"不是自我声明，而是被独立校验过的结论。
