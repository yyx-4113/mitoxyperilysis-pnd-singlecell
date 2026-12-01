# Round 1 多专家评审与逐条修订记录（v0.1 → v0.2）

**编辑**：期刊编辑（本会话代理）
**日期**：2026-12-01
**评审对象**：`detection-rate-matched-null-sets_v0.1.md`
**评审方式**：4 位独立专家（生物统计 / 单细胞方法学 / 神经免疫机制 / 方法论编辑）并行、只读评审；编辑汇总后逐条修订，产物稿件为 `detection-rate-matched-null-sets_v0.2.md`。
**总体判定**：4 位专家一致 **Major Revision**。v0.2 已对全部 MAJOR 逐条修订；MINOR 中可在本轮落地的已落地，需新增湿实验或重跑上游的列为明确限制。

## 一、专家一致确认的正面结论

- 所有关键数字与产物逐字段一致；三位专家独立复算 22/1231 等计数、ratio 1.60、0.075 期望值、18,473 需求、0.0092 均吻合。
- 核心方向成立：深度驱动的四臂假共现、零计数不可读作阴性、GSE289098 非独立验证。
- 此前的 gate 体系（manifest 计数 + 三路径校验 + 负向测试）有效，不是"自洽门"空转。

## 二、MAJOR 逐条处理（编辑决定：全部接受）

| ID | 专家 | 问题（核对结论） | v0.2 修订 | 状态 |
|---|---|---|---|---|
| M1 | 统计 | `percentile_of_observed=0.46` 实为 P(null≥obs) 上尾概率，被误标"第 46 百分位"；标准百分位应 54；GSE222430 的 1.0 被写成"第 100 百分位"易误读 | 核对脚本 `pctile=(rn>=o_ratio).mean()` 确认属实；正文改为"upper-tail probability 0.46 + 第 54 conventional percentile"，GSE222430 改为 upper-tail 1.0 并声明无信息；图 1/2 与图注同步 | 已修 |
| M2 | 统计 | dual-gate 用 p≤0.10（设计下限）当"效应"，与"p<0.05 不可达"自相矛盾 | "moved"改名为 "separation-and-CI concordant"，明确为描述性一致性标签、非显著性；声明本稿无阳性发现、无需多重校正，未来若用该规则需 FDR | 已修 |
| M3 | 统计 | 独立性假设未验证；18,473/66-fold 过度精确 | §2.6 明确独立性方向不定；补 GSE222430 观测/独立 = 15.2/12.2 与 GSE267933 独立期望 4.10% > 观测 的反向证据；改称 "independence-based diagnostic" 而非 floor | 已修 |
| M4 | 统计 | ci_only 漏报：产物 3 处（Tlr4 麻醉、Bid 麻醉、Bid 手术 p=0.30），稿件仅 2 处且 p 均 0.20 | 核对 `core_genes_detail` 确认；v0.2 按两臂实际 call 全列：Tlr4 [anaesthesia ci_only p=0.20; surgery flat p=0.30]; Bid [anaesthesia ci_only p=0.20; surgery ci_only p=0.30] | 已修 |
| S1 | 单细胞 | "exact for multinomial subsampling" 错误；thinning 只削深组、低深度细胞保留 | 核对 `16_...py` 的 `np.clip(target/UMI,0,1)` 确认；改为 Bernoulli thinning、只稀释核心基因、部分压缩；增加残余深度未量化的限制 | 已修 |
| S2 | 单细胞 | 名义 200 次零集在单基因臂仅 20 个不同基因集，q95 稳定性被高估 | 从 TSV 实算：Myd88/Rictor 臂各 20 个不同基因集；§2.5 与检查点显式披露，结论限定为"panel specificity 而非模块生物学" | 已修 |
| S3 | 单细胞 | 污染 1.57% ⇒ "微胶质比值不受影响" 是不成立的推论 | 删除该断言，改为"纯度是标签一致性指标，少量高检出污染细胞可贡献不成比例的阳性"；补最小纯度 0.312 与 10/27 分布，声明未做低纯度簇剔除敏感性 | 已修 |
| S4 | 单细胞 | "animal-level" 无产物支撑（无 donor ID）；n=3 下 "signal" 措辞过强 | 全文改为 library-level inference；§2.1 说明无法验证一库一动物；§3.1 标题改 "A separated ranking that the diagnostics do not support"，明确描述性 | 已修 |
| B1 | 机制 | 四臂被写成机制"必须共存"，但源文献未如此主张，非通路定义性读出 | §1/§2.2 明确 investigator-derived operational proxy；列出缺失的 Ninj1、影像与代谢读数；保留"We do not use the rule to make a biological claim" | 已修 |
| B2 | 机制 | 标题/结论把统计诊断写成对 pathway readout 的普遍否定；关键词挂 PND 易误读 | 标题改 "expose depth-driven artefacts in multi-gene AND readouts"；摘要结论加边界句"不涉及 mitoxyperilysis 或任何通路在 PND 中是否活跃"；关键词删 PND | 已修 |
| B3 | 机制 | power floor 在独立性下实为方向不定的上/下界 | 与 M3 同修 | 已修 |
| B4 | 机制 | 反复"需湿实验验证"但无可执行路径 | 新增 §3.5 Validation path：成像判定终点、脂质过氧化、p-AKT(S473)、遗传/药理扰动与阴性对照、预设效应量与动物级重复 | 已修 |
| B5 | 机制 | 三数据集非三份独立证据；泛化标题外推 | §2.1/§4.4 明确两个有效独立设计、全为小鼠单时间点麻醉/手术语境，未验证普适性 | 已修 |
| B6 | 机制 | 方法学引用不足，三个控制无先例文献 | 联网经 Crossref 核验并补登台账 R25（Zhang 2020 深度，10.1038/s41467-020-14482-y）与 R26（Good 2005 置换检验，10.1007/b138696），写入稿件参考文献 4/5 | 已修 |
| E1 | 编辑 | 数据可用性指向不存在的仓库、无实名 URL/tag/校验和 | §5 写实名 URL + tag v0.2.0 + 校验和说明，并**如实加作者注**：公开发布与 tag 须在投稿前完成并核对，当前为意向存档 | 部分修（需投稿前完成仓库） |
| E2 | 编辑 | two vs three controls 内部矛盾 | 统一为 "three diagnostics"：Bernoulli thinning / detectability-matched null / expected-count diagnostic；明确第三个是诊断而非"对照" | 已修 |
| E3 | 编辑 | "refute" 过强、"in single-cell cohorts" 泛化 | 与 B2 同修，标题改 describe artefacts、限定 readouts | 已修 |

## 三、MINOR 处理

- M5/M6：零集解释边界、退化 q95 — §2.5/§4.2 限定为 panel specificity；GSE222430 明确零集无信息（§3.2/图 2B）。已修。
- M7：多重检验 — §2.3 声明无阳性发现不需校正、未来需 FDR。已修。
- M8：深度差标签为"均值 of medians" — §2.4 明示。已修。
- S5：非独立验证的证据仅是 barcode 集合 — §2.1 表述为"share all six barcode sets (Jaccard=1.000)"。已修。
- S6：胶质富集局限前置 — §2.1 与 §4.4 均写明。已修。
- S7：0.075/0.0092 方向 — 与 M3 同修。
- S8：种子覆盖 — §2.8 明确 PCA/neighbours/harmony/Leiden rng=0、其余独立固定种子、determinism 仅 GSE267933。已修。
- E4：GEO 未登记台账 — 台账新增四个 GEO 条目；稿件 GSE222430 标 "no associated publication identified"，gate 检查 DOI 台账。已修。
- E5：文件名前缀 5 词 — 保留 `detection-rate-matched-null-sets`（40 字符 ≤60、grep 唯一命中），理由：跨项目命名纪律以唯一命中优先；不改名以避免破坏构建器常量、MANIFEST、图文件名与历史评审记录。列为投稿前可选项。
- E6：伦理表述 — §5 补原始动物研究伦理来源声明。已修。
- E7：体裁/字数 — 保持 Methods Note；v0.2 扩至 3,372 词，投稿前按目标刊字数上限复核。列为待办。
- E8：通讯作者/ORCID — 加 "Corresponding author"、ORCID 改 https URI（已核验校验位）。已修；QQ 邮箱保留，投稿前视期刊要求替换。

## 四、v0.2 质量门

| 门 | 结果 |
|---|---|
| 稿件 gate（39 needle + 53 数字负向） | PASS 39/39；短语负向 39/39；数字负向 53/53 |
| 图 gate（34 检查 + 28 mutation） | PASS 34/34；负向 28/28 |
| 端到端落盘篡改 | 4/4 被拒，恢复后全 PASS |
| 假阳性探针 | 21 处改写 PASS；改错一个数字 FAIL（正确） |
| 引用 | 新增 2 篇 DOI 经 Crossref 核验并写入台账；全部稿件 DOI 在台账 |

## 五、编辑结论（可发表性判定）

**技术层面**：v0.2 已消化 Round 1 全部 MAJOR，数字可追溯到产物、方法表述与实现一致、局限披露充分、负向/假阳性双门有效，**达到可送外审（minor-to-major revision cleared）的技术状态**。

**尚不能被判定为"保证发表"的三件事（如实说明）**：
1. 实名仓库 URL 与 tag v0.2.0 尚需在投稿前真实建立并核对；当前稿件已诚实标注。
2. 目标期刊未定；推荐前须联网核实 SCIE 收录状态、最新 JIF/分区与字数/格式，严禁凭记忆给数字。
3. 全部结论为公开数据的计算再分析，属预测性推断；任何生物学解释需 §3.5 所列湿实验验证。

下一步：Round 2 复核评审（确认 MAJOR 全部关闭）→ 定刊 → 仓库上线 → 按刊调整格式与字数。

## 六、Round 2 复核结果（v0.2 回到原 4 位专家）

| 专家 | 判定 | 遗留 MAJOR | 复核中新发现 |
|---|---|---|---|
| 生物统计 | Minor Revision | 无 | M1–M4 全部关闭；独立复算上尾 92/200=0.46、第 54 百分位吻合。2 项 MINOR：按未舍入比值计算（已修）、FDR 在 n=3 不可达（列为限制） |
| 单细胞方法学 | Minor Revision | 无 | S1–S4 全部关闭；新发现 §2.8 误称"仅 GSE267933 有确定性产物"，实际 GSE222430 也有 54/54（已修） |
| 神经免疫机制 | **Accept** | 无 | B1–B6 全部关闭；§3.5 验证路径可操作；DOI 与台账逐字一致 |
| 方法论编辑 | 送外审（minor-to-major cleared） | 无 | E1–E3 全部关闭；仓库未上线已诚实披露，不构成稿件缺陷 |

**Round 2 新修 3 项**：① §2.8 补 GSE222430 确定性 54/54（产物 `GSE222430_determinism.json`，新增 gate needle）；② §3.1 明示百分位按未舍入比值 1.595399 计算；③ 修订记录纯度最小 0.313→0.312 舍入统一。修复后全部门：稿件 40/40（短语负向 40/40、数字负向 55/55）、图 34/34（负向 28/28）、端到端 4/4、假阳性探针 PASS。

**最终编辑判定**：v0.2 达到"可送外审"状态，全部 MAJOR 关闭。不构成"保证发表"的声明——发表决定取决于目标期刊、仓库上线与湿实验验证，均如实标注。
