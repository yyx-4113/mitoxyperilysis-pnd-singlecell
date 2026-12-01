# 方法学稿件 v0.2 — 数字溯源表

**稿件**：`docs/detection-rate-matched-null-sets_v0.2.md`（标题前五词：`detection-rate-matched-null-sets`）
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

## 10. v0.2 评审修订的数字层面的变更（详见 peer-review-round1_v0.2.md）

| 项 | v0.1 | v0.2 | 权威来源 |
|---|---|---|---|
| 零集百分位 | "第 46 百分位"（实为上尾 P(null≥obs)=0.46） | 上尾概率 0.46 + 第 54 标准百分位 P(null<obs)，按未舍入 obs=1.595399 计算 | `GSE267933_sensitivity.json.percentile_of_observed` + `GSE267933_null_four_arm.tsv`（独立复算 92/200=0.46） |
| GSE222430 零集 | "第 100 百分位" | upper-tail P(null≥obs)=1.0，明确代数平凡、无信息 | `GSE222430_sensitivity.json.percentile_of_observed` |
| ci_only | 2 处，p 均 0.20 | 3 处，按两臂实际 call：Tlr4 [anaesthesia ci_only 0.20; surgery flat 0.30]、Bid [anaesthesia ci_only 0.20; surgery ci_only 0.30] | `crossarm_decomposition.json.core_genes_detail` |
| 零集有效独立度 | 未报 | 单基因臂各 20 个不同基因集 | `GSE267933_null_four_arm.tsv`（arm_b/arm_d distinct） |
| 纯度 | 中位 0.931 + "污染 1.57% 故不受影响" | 中位 0.931 + 最小 0.312 + 10/27；删除"不受影响"断言 | `GSE267933_purity_corrected.json` |
| 确定性 | 未报 | GSE267933 48/48 + GSE222430 54/54；GSE279516 未复核 | `GSE267933_determinism.json` + `GSE222430_determinism.json` |
| 期望阳性数 | "power floor" | independence-based diagnostic，方向不定（GSE222430 观测/独立 15.2/12.2；GSE267933 独立期望 4.10% > 观测） | `GSE222430_sc.json.executable_cells.observed_over_independent` |
| 新增文献 | 7 条 | 9 条：R25 10.1038/s41467-020-14482-y、R26 10.1007/b138696 | Crossref 核验 + `docs/verified-references_v0.1.md` |

v0.2 最终门：稿件 40/40（短语负向 40/40 + 数字负向 55/55）、图 34/34（负向 28/28）、端到端 4/4、假阳性探针 PASS。所有变更数字均可追溯到产物字段或 TSV 复算，无手抄。

## 11. 摘要按 BMC 口径改造（2026-12-01，数字零变动）

**任务**：把摘要压到 BMC 的 ≤350 词并确认四段式。

**先纠正一个口径错误**：先前报"摘要 371 词"是把 `**Keywords:**` 行计入了摘要（关键词在 BMC 是独立字段）。按排除关键词口径，改造前正文摘要为 **355 词**，超限 5 词而非 21 词。因此"需从单段改四段"的说法也是错的——摘要**本来就是** Background / Methods / Results / Conclusions 四段，从未是单段。

**改动**：335 词（Background 48 / Methods 93 / Results 115 / Conclusions 79），四段式保留，关键词 7 个。删的是纯连接词与冗余限定语（如 "it sat at the" → 括号内直述、"jointly reported" → "reported together"），**未删任何数字、未改任何结论方向**。

| 检查 | 改造前 | 改造后 |
|---|---|---|
| 摘要正文词数（排除关键词） | 355 | 335（余量 15） |
| 含关键词计数 | 371 | 351（351 仅为显示对照，非期刊口径） |
| 四段式标题 | 4/4 | 4/4 |
| 关键词 | 7 | 7 |
| 稿件门 | 40/40 | 40/40 |
| 数字负向 | 55/55 | 55/55 |
| 假阳性探针 | PASS | PASS（14/14 改写模式全部命中） |

**保留的产物派生数字（逐项核对仍在摘要内）**：`1.84%`/`2.94%`（from…to 结构完整）、`ratio 1.60`、`median ratio of 1.569`、`95% quantile 1.958`、`upper-tail probability 0.46`、`54th conventional percentile`、`200 draws`、`pool of 10,837 genes`、`0.97 (p=0.90)`、`median 0.0`/`upper-tail probability 1.0`、`0.075`、`18,473`、`66-fold`、`0.0092`、`371 nuclei`、`requiring wet-lab validation`。摘要内数字与 §3 结果节同源同值，未出现两处不一致。

**顺带加固**：`06_false_positive_probe.py` 原先只统计总替换次数，若某条改写模式因措辞变动而失效，探针会静默降级却仍报 PASS。现改为逐模式命中校验，任一模式 0 命中即判失败（本次 14/14 全命中）。

## 12. 存档与逐字节核验（2026-12-01）

**仓库**：https://github.com/yyx-4113/mitoxyperilysis-pnd-singlecell（public，MIT，单作者）
**标签**：`v0.2.0` ｜ **CI**：`.github/workflows/release.yml`，tag 推送触发，13 秒通过

### 12.1 核验链（每一步都有命令与输出，不是口头声明）

| 环节 | 命令 | 结果 |
|---|---|---|
| 远端标签 = 本地标签 | `git ls-remote --tags origin v0.2.0` vs `git rev-parse v0.2.0` | 同一 tag 对象 `fad86ec8…`，指向提交 `c039413` |
| 清单自洽 | `python tools/make_manifest.py --check` | 228 文件 OK |
| 索引对象 = 清单 | 逐文件 `git show :<path>` 哈希比对 | 0 处不符 |
| CI 复现 | Actions `release` job | 通过；发布包 598,339 字节 |
| 发布包 = 本地 | 下载 zip，比对 4 个关键文件 | 稿件 `ce8e894d…`、manifest JSON `babe018c…`、图 PNG `4a1e3607…`、`MANIFEST.sha256` 全部相符 |

### 12.2 存档过程中发现并修复的两个真实缺陷

存档不是打包上传，它把两个此前从未暴露的复现缺陷逼了出来：

1. **`Path.write_text` 在 Windows 上把 `\n` 写成 `\r\n`。** 所有 Python 生成物（稿件、manifest JSON、图审计台账）在 Windows 与 Linux 上字节不同，清单永远无法同时匹配本机与 CI。修复：全部写入点显式 `newline="\n"`。这是"跨平台可复现"的必要条件，此前无人检查过。
2. **matplotlib 默认把 `CreationDate` 写入 PDF。** 同一份数据连续导出两次，PDF 哈希不同，校验和形同虚设。修复：`savefig(..., metadata={"CreationDate": None, "ModDate": None})`。

修复后连跑两次构建，稿件、两份 JSON、两张 PNG、两张 PDF 共 7 个产物 SHA-256 全部稳定。

### 12.3 标签重切的记录（不隐瞒）

`v0.2.0` 标签被重切两次，均在**发布包无人下载**（downloadCount = 0）时完成，原因分别是：首次提交漏了 CRLF 归一（156 文件哈希不符，CI 失败）；第二次是 PDF 时间戳导致图不可复现。旧提交 `d07b98d`、`b872b59` 仍留在历史中可追溯，最终标签指向 `c039413`。未对已发布且已被引用的标签做过任何强推。

**结论**：§5 的数据可用性声明现在是真的——仓库公开、标签存在、清单经 CI 校验、发布包与本地逐字节一致。此前"意向存档"的临时措辞已删除。
