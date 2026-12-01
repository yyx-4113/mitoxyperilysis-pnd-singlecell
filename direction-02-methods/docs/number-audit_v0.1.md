# 方法学稿件 v0.1 — 数字溯源表

**稿件**：`docs/detection-rate-matched-null-sets_v0.1.md`（标题前五词：`detection-rate-matched-null-sets`）
**生成脚本**：`pipeline/01_build_manuscript.py`（全部数字由产物 f-string 插值，无手抄）
**核验脚本**：`pipeline/02_gate_manuscript.py`（期望值动态派生，不硬编码）
**日期**：2026-12-01

## 1. GSE267933 — 四臂信号的否定

| 稿件位置 | 数字 | 产物文件 | 字段 / 计算 | gate 标签 |
|---|---|---|---|---|
| Abstract / §3.1 | ratio 1.60 | `results/GSE267933_sensitivity.json` | `observed.ratio = 1.595398909` → `.2f` | `gse267933-observed-ratio` |
| Abstract / §3.1 | 1.84% → 2.94% | 同上 | `observed.control_mean` / `surgery_mean` ×100 → `.2f` | `gse267933-group-percentages` |
| §3.1 | 22/1231, 22/1046, 23/1409, 48/1440, 41/1858, 42/1284 | 同上 | `observed.per_sample[].n` / `n_microglia` | — |
| Abstract / §3.1 | null median 1.569 | 同上 | `detection_matched_null.null_ratio_median` → `.3f` | `gse267933-null-median` |
| Abstract / §3.1 | q95 1.958 | 同上 | `detection_matched_null.null_ratio_q95` → `.3f` | `gse267933-null-q95` |
| Abstract / §3.1 | 第 46 百分位 | 同上 | `percentile_of_observed=0.46` ×100 → `.0f` | `gse267933-null-percentile` |
| Abstract / §2.5 / §3.1 | 200 draws / 10,837 genes / top-20 | 同上 | `n_draws` / `pool_size` / `top_k` | `gse267933-null-draws` / `-pool` / `-topk` |
| §3.1 | 3,000 UMI: 0.67 | 同上 | `depth_matched[target_umi=3000].ratio` → `.2f` | `gse267933-thin-3000` |
| Abstract / §3.1 | 5,000 UMI: 0.97, p=0.90 | 同上 | `depth_matched[5000].ratio` / `.perm_p` | `gse267933-thin-5000` |
| §3.1 | 7,000 UMI: 1.27 | 同上 | `depth_matched[7000].ratio` | `gse267933-thin-7000` |
| §2.4 | +325 genes / +1,159 UMI | 同上 | `depth.median_genes_diff_surgery_minus_control` / `median_umi_diff` | `gse267933-depth-genes` / `-umi` |
| §2.3 / §3.4 | p 下限 0.10 | 同上 | `observed.min_attainable_p=0.1` | `perm-floor` |
| §2.7 | 纯度中位 0.931；10/27 <0.8；污染 1.57% | `results/GSE267933_purity_corrected.json` | `corrected_purity_median` / `n_clusters_purity_below_0_8` / `n_clusters` / `contamination_fraction_of_microglia_pseudobulk` | `purity-median` / `-below` / `-contam` |
| §2.8 | 92 个细胞；48/48 一致 | `results/GSE267933_determinism.json` | `note` 正则抽 92；`rows_identical` / `rows_total` | `determinism-unseeded` / `-rows` |
| §2.1 / §4.4 | Jaccard 1.000 | `results/GSE289098_same_libraries.json` | `per_sample[].jaccard` 全为 1.0 | `duplicate-jaccard` |

## 2. GSE222430 — 零计数的功效地板

| 稿件位置 | 数字 | 产物文件 | 字段 / 计算 | gate 标签 |
|---|---|---|---|---|
| §3.2 | 1/243, 1/302, 0/213, 0/353, 0/284, 0/273 | `results/GSE222430_sensitivity.json` | `observed.per_sample[].n` / `n_microglia` | — |
| §3.2 | 2.71e-04 | `results/GSE222430_sc.json` | `four_arm_power.per_cell_probability_from_marginals` → `.2e` | — |
| §3.2 | 278 微胶质 / 库 | 同上 | `four_arm_power.mean_microglia_per_library` → `.0f` | — |
| Abstract / §3.2 | 0.075 期望阳性 / 库 | 同上 | `four_arm_power.expected_positive_cells_per_library` → `.3f` | `gse222430-expected` |
| Abstract / §3.2 | 18,473 微胶质 / 库 | 同上 | `four_arm_power.microglia_needed_for_5_expected` → `,.0f` | `gse222430-needed` |
| Abstract / §3.2 | 66 倍缺口 | 同上 | `four_arm_power.fold_short_of_power` → `.0f` | `gse222430-fold` |
| Abstract / §3.2 | null median 0.0；第 100 百分位（退化） | `results/GSE222430_sensitivity.json` | `detection_matched_null.null_ratio_median` / `percentile_of_observed=1.0` → `.0f` | `gse222430-null-median` / `-percentile` |

## 3. GSE279516 — 大样本仍无功效

| 稿件位置 | 数字 | 产物文件 | 字段 / 计算 | gate 标签 |
|---|---|---|---|---|
| Abstract / §3.3 | 期望 0.0092；371 个微胶质核 | `results/GSE279516_cooccurrence_power.tsv` | `celltype=microglia` 行的 `expected_full_module` / `n_nuclei` | `gse279516-expected` / `-nuclei` |

## 4. 跨臂判定与引用

| 稿件位置 | 数字 / 文本 | 产物文件 | 字段 / 计算 | gate 标签 |
|---|---|---|---|---|
| §3.4 | 区间排除 1 但不达 p 下限者：Tlr4 (0.20)、Bid (0.20) | `results/crossarm_decomposition.json` | `core_genes_detail[].anaesthesia_call/surgery_call == ci_only` → 取 `anaesthesia_p` | `ci-only-count` |
| §5 | 3 条 DOI + 4 条 GEO 链接 | `docs/verified-references_v0.1.md` | gate 检查每条 DOI 字符串是否出现在核验台账中 | `unverified-doi` 负向检查 |

## 5. 已知缺口（v0.1 待补）

1. GSE222430 的簇纯度中位 0.824 仅见于 `docs/mouse-pnd-anaesthesia-arm_v0.9.md`，无独立产物字段，故本稿**未引用**该数字。
2. `GSE279516` 只有一个 GSM、无对照，稿件已明确写出，不把零计数当阴性。
3. 本稿为计算再分析，所有结论均为预测性推断；任何机制解释必须湿实验验证。不确定性以区间估计、精确置换 p 下限和零集分位数表达。

## 6. 方法描述 ↔ 分析代码一致性核对（2026-12-01）

按用户审核纪律，不只核对数字，还逐行核对方法描述与实际实现：

| 稿件主张 | 代码位置 | 核对结果 |
|---|---|---|
| 二项稀释 `x' ~ Binomial(x, target/x_total)` | `pipeline/16_gse267933_sensitivity.py:157-161` | 实现为 `p = clip(target/max(umis,1),0,1)` 后 `rng.binomial(df, p[:,None])`。**初稿写"低于目标的细胞被排除"与代码不符**——代码是把 p 截到 1、细胞继续保留。已改为"left undiluted"，并在 §4.4 声明深度匹配是部分的。 |
| 零集按检出率匹配、log 空间、六库距离和、top-k 随机抽 | 同脚本 `:194-217` | 候选池过滤检出率 0.005–0.995；`tgt=log(臂内基因检出率均值+1e-4)`；`dist=sum(|logdet-tgt|)`；`argsort[:20]`；`rng.choice(top, size=len(arm), replace=(len(arm)>k))`。与修订后描述一致。 |
| 期望阳性数 = 边际检出率乘积 × 微胶质数 | `pipeline/19_gse222430_sc.py:388-392, 606-614` | 实现为 `(Σ TLR 边际) × Myd88 × (Σ BCL 边际) × Rictor`，再乘每库微胶质均值；18,473 = 5/p_cell。与 §2.6 修订后描述一致。 |
| 动物层面精确置换、n=3 下限 0.10 | `pipeline/16...py:153`、`crossarm_decomposition.json.decision_rule` | 组比较用库级 fraction，置换在 6 个库标签上；双重门槛写在 stage 21 脚本规则中。一致。 |
| 簇纯度必须用单细胞标签 | `results/GSE267933_purity_corrected.json.bug` | 明确记录原实现用簇共识标签导致恒为 1.000。一致。 |

**结论**：代码审查发现了 1 处真实描述错误（稀释低深度细胞的处理），已修正；其余 4 项描述与实现一致。gate 31/31 通过。

## 7. 两张图的数字审计（2026-12-01 补）

**生成**：`pipeline/03_figures.py` → `figures/fig_detection-rate-matched-null-sets_{flow,null}.{png,pdf}` + `results/methods_figure_audit.json`
**核验**：`pipeline/04_gate_figures.py`，35/35 通过（4 个图文件存在性 + 25 项审计数字与产物比对 + 5 项稿件图注引用 + 1 项负向测试）

| 图 | 显示数字 | 来源产物 | 审计字段 |
|---|---|---|---|
| Figure 1 Step 1 | 1.84% → 2.94%，ratio 1.60，p 下限 0.10 | `GSE267933_sensitivity.json` | `observed_*` / `permutation_floor` |
| Figure 1 Step 2 | 5,000 UMI → 0.97，p=0.90 | 同上 | `thin5000_ratio` / `thin5000_p` |
| Figure 1 Step 3 | 200 draws、10,837 基因、top 20；median 1.569、q95 1.958、第 46 百分位 | 同上 | `null_*` |
| Figure 1 Step 4 | 0.075 / 库；18,473 微胶质；66× | `GSE222430_sc.json.four_arm_power` | `gse222430_*` |
| Figure 2A | 200 个定义零集；观测 1.60 第 46 百分位；median 1.569、q95 1.958 | `GSE267933_null_four_arm.tsv` + `GSE267933_sensitivity.json` | `gse267933_*` |
| Figure 2B | 146/200 未定义、32 个零、54 个有效；观测 0 第 100 百分位（平凡） | `GSE222430_null_four_arm.tsv` + `GSE222430_sensitivity.json` | `gse222430_*` |

图注已写入稿件（`## Figure legends`），其中数字同样由产物 f-string 生成。负向测试：篡改审计台账中的 `observed_ratio` 必须被 gate 拒绝。

## 8. 负向测试覆盖审计（2026-12-01，用户指令"再检查一遍还有没有漏掉的负向测试"）

### 发现的两个真实漏洞
1. **图 gate 的负向测试是假的**：旧 `04_gate_figures.py` 把 `corrupt["figure1"]["observed_ratio"] = 9.99` 后只检查 `9.99 != 原值`，**根本没有把篡改后的台账喂回检查逻辑**，因此永远 PASS，不能证明 gate 能发现篡改。
2. **图注的 `Figure 1` / `Figure 2` / `wet-lab validation` 只做存在性检查**：三者在稿件中均出现多次，删掉一处仍 PASS——正是 2026-09-27 教训里"只查数值存在抓不到重复旧数"的同类漏洞。

### 修复
- 抽出 `pipeline/manuscript_checks.py` 作为唯一的检查定义源；`01_build_manuscript.py` 在生成稿件时写出 `results/methods_manuscript_manifest.json`（31 个 needle + 3 个图注引用的**期望出现次数**）。
- `02_gate_manuscript.py`：每个 needle 做**单处篡改**（含重复出现者），并要求 gate 拒绝；31/31 通过。
- `04_gate_figures.py`：每个数字审计字段（25 个）+ 3 个文本引用做 mutation，要求至少一个 check 变 False；28/28 通过。
- 新增 `pipeline/05_negative_controls_e2e.py`：**真实落盘篡改 → 运行真实 gate → try/finally 恢复**。4 个端到端用例全部被拒绝：

| 篡改 | 被拒结果 |
|---|---|
| 稿件中多处 `ratio 1.60` 只改一处 | GATE FAIL 30/31 |
| 稿件中 `median ratio of 1.569` 改错 | GATE FAIL 30/31 |
| 稿件中多处 `Figure 1` 删一处 | GATE FAIL 33/34 |
| 审计台账 `gse222430_undefined` 改错 | GATE FAIL 32/34 |

恢复后 gate2 = 31/31、gate4 = 34/34 均 PASS。**结论：稿件与图中所有关键数字均已被负向测试覆盖，无遗漏。**

## 9. 假阳性审计：拿真稿件跑 gate（2026-12-01，用户指令）

### 发现的真实缺陷
用一份**数字与结论完全不变、只做人工措辞改写**的版本跑原 gate：21 处替换 → **13 项 FAIL**。根因是 gate 检查精确短语（`median ratio of 1.569`）而非数字本身（1.569）。这类 gate 只能验证"生成脚本原样输出"，一旦人工润色就误判——与 2026-09-27"gate 只验证自洽不验证正确性"属同类病，只是方向相反（假阳性 vs 假阴性）。

### 修复：三路径校验（`manuscript_checks.py`）
1. **短语路径**（原）：needle 出现次数 == manifest 计数。
2. **数字 token 回退**：短语缺失时，从产物派生的每个数字 token 的全文计数必须与 manifest 一致（37 个数字）。
3. **语义锚点回退**：纯文本 caveat（`wet-lab validation` / `no biological claim`）用关键词锚点计数，容忍同义改写。

负向测试相应升级：
- 短语单处篡改 → **strict 模式**（关闭回退）必须拒，31/31。
- 数字 token 在 needle **内部**篡改（不是全文第一次出现）→ 两条路径都必须拒，37/37。
- 端到端 4 个落盘篡改仍全部被拒；`06_false_positive_probe.py` 验证 21 处改写 PASS、改错一个数字 FAIL。

**结论**：修复前的 gate 有严重假阳性；修复后 21 处人工改写零误判，同时 68 个负向用例（31+37）全部有效。
