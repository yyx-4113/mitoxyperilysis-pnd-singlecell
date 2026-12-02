# 目标期刊遴选与格式合规核查 v0.3

**核查日期**：2026-12-01
**稿件**：`docs/detection-rate-matched-null-sets_v0.2.md`（单作者 Methods Note，2 图，9 条文献）
**核查原则**：只采信期刊官网 / 出版社官网页面；第三方数据库（维普、恩特学术、ifabiao、biocloudy 等）**一律不作为依据**。每条数值标注来源页面与页面自述年份。未核实的一律写"未核实"，不填数字。

> **为什么必须这样做**：同一本 GigaScience 在四个第三方站点分别被标为 JIF 11.2 / 5 / 3.744 / 3.9，彼此无法互证。任何取自这类来源的数字都不可用于投稿决策。

---

## 1. 稿件现状（本稿的硬约束，由脚本统计，非人工估计）

| 项 | 数值 |
|---|---|
| 全文总词数（含文献） | 3,377 |
| 摘要 | 335 词（不含关键词；Keywords 7 个） |
| 正文 §1–§4 | 2,453 词（引言 205 / 方法 1,167 / 结果 590 / 讨论 491） |
| §5 数据与伦理 | 136 词 |
| 图注 | 187 词 |
| 参考文献 | 9 条 / 142 词 |
| 标题 | 14 词（120 字符） |
| 图 | 2（flow + null distribution） |
| 作者 | 1 人 |

由 `pipeline/07_format_check.py` 生成；改动稿件后重跑即刷新。

---

## 2. 已核实的候选期刊

| 期刊 | 出版社 | JIF（2025） | 5 年 JIF | SCIE | 体裁与硬指标 | APC | 投稿入口 |
|---|---|---|---|---|---|---|---|
| **BMC Bioinformatics** | Springer Nature (BMC) | **4.4** | 4.0 | ✓（官网索引列表含 Science Citation Index Expanded） | Research / Software / Review / Matters Arising / Comment；摘要 ≤350 词；未见正文字数上限 | £2,290 / $3,090 / €2,590（含国家分层定价试点） | `submission.springernature.com/new-submission/12859/3`（实测：登录页写明 "continue with your submission to BMC Bioinformatics"） |
| **Briefings in Bioinformatics** | Oxford UP | **7.3** | 8.1 | ✓（JCR/SCIE） | 收 reviews / newly developed methods / case studies / opinion；全 OA（2024-01 起） | 未查 | 未实测 |
| **Scientific Reports** | Nature Portfolio | **4.9** | 4.8 | ✓（Q1 多学科） | Article：正文 ≤4,500 词（不含摘要/方法/文献/图注）、摘要 ≤200 词、图表 ≤8、标题 ≤20 词、文献约 60 条、图注 ≤350 词/图 | 未查 | 未实测 |
| **PLOS ONE** | PLOS | **官网不公布**（明确声明不认可 IF 作为评价指标） | 未公布 | ✓（PubMed/Scopus/WoS 收录） | 无字数与图表限制；摘要 ≤300 词；方法/工具类须满足 utility / validation / availability 三项标准 | 未查 | 未实测 |
| **Bioinformatics** | Oxford UP | **5.5**（CiteScore 11.1） | 未在页面给出 | ✓ | Original Paper ≤7 页 ≈5,000 词；Application Note ≤4 页 ≈2,600 词（或 2,000 词 + 1 图）；超限 20% 直接退回 | 未查 | 未实测 |
| **GigaScience** | GigaScience Press / Oxford UP | **未能核实** | 未能核实 | 未核实 | Technical Note 要求：开源软件工具或方法 + 可复现代码仓库 + 与现有工具对比 | 未查 | 未实测 |

**来源页面（2026-12-01 访问）**
- BMC Bioinformatics 指标与索引：`https://link.springer.com/journal/12859`
- BMC Bioinformatics APC：`https://link.springer.com/journal/12859/how-to-publish-with-us`
- BIB 指标与排名：`https://academic.oup.com/bib/pages/About`（Clarivate 2025 IF 7.3；Biochemical Research Methods 排名 4/85，Mathematical & Computational Biology 6/67）
- Bioinformatics 指标：`https://academic.oup.com/bioinformatics`（2025 Impact Factor 5.5，CiteScore 11.1）
- Bioinformatics 体裁字数：`https://academic.oup.com/bioinformatics/pages/author-guidelines`
- Scientific Reports 指标：`https://www.nature.com/srep/about`（JIF 4.9 (2025)，5 年 4.8，数据源 2025 JCR / Clarivate 2026）
- Scientific Reports 格式：`https://www.nature.com/srep/author-instructions/submission-guidelines`
- PLOS ONE 立场与索引：`https://journals.plos.org/plosone/s/journal-information`
- PLOS ONE 格式与方法类标准：`https://journals.plos.org/plosone/s/submission-guidelines`
- GigaScience Technical Note 要求：`https://academic.oup.com/gigascience/pages/technical_note`

---

## 3. 已排除，及排除理由

| 期刊 | 排除理由（均为官网原文或官网字段缺失） |
|---|---|
| **BMC Methods** | 官网 Journal metrics 栏**只有**审稿周期与下载量，**无 JIF**；索引列表为 Dimensions / Google Scholar / Portico 等，**不含 SCIE、PubMed、Scopus**。不满足检索与考核要求。 |
| **BMC Medical Research Methodology** | JIF 3.7（5 年 5.5）、SCIE 收录，但官网概况明写 "Does not publish articles describing scientific methods or techniques: these should be directed to the BMC journal covering the relevant biomedical subject area" —— 本稿正是技术方法描述，属其明确排除范围。 |
| **Bioinformatics 的 Application Note** | 该体裁以软件可获得性为前提；本稿不含新软件。Original Paper 需新算法或新工具，本稿是"控制框架 + 否证性证据"，风险高。 |
| **GigaScience** | ① JIF 无法从官网核实（About 页被 Cloudflare 拦截，第三方数据互相矛盾到 11.2 / 5 / 3.744 / 3.9）；② Technical Note 硬性要求开源工具 + 代码仓库 + 与现有工具对比，本稿无软件。 |
| **Scientific Reports 的 Matters Arising** | 只用于对**已发表论文**的正式评论，本稿不是。 |

---

## 4. 推荐路径

**主投：BMC Bioinformatics（Research article）**

四条理由，逐条可查：
1. **scope 逐字对口**：官网原话 "considers articles describing novel computational algorithms and software, models and tools, **including statistical methods** ... for the modelling and analysis of all kinds of biological data"。本稿是三控制（深度稀释、检出率匹配零集、期望阳性数诊断）的方法学论证，正落在 "statistical methods" 一项。
2. **不需要软件**：与 GigaScience Technical Note、Bioinformatics Application Note 不同，BMC Bioinformatics 的 Research 体裁不要求交付可运行工具。
3. **规模匹配**：单作者、3 个公开数据集、2 张图、9 条文献，属于该刊常见体量；一审中位 5 天，决策快。
4. **JIF 4.4 与 SCIE 收录均已从官网字段确认**，不依赖第三方。

**排序建议（一稿一投，按序转投）**：
BMC Bioinformatics →（若拒）Scientific Reports →（若拒）PLOS ONE。
BIB（7.3）作为冲刺选项：本稿证据级别是"3 个数据集的计算再分析 + 否证性结论"，BIB 以综述与新方法为主，命中率低于 BMC Bioinformatics，建议仅在补足跨领域案例后再投。

**明确不建议**：把本稿包装成"新软件"去投 Application Note / Technical Note —— 无软件可获得性会在一审被直接指出。

---

## 5. 投 BMC Bioinformatics 前必须完成的格式缺口

| # | 项目 | 现状 | 要求 | 处理 |
|---|---|---|---|---|
| 1 | 摘要长度 | **335 词**（旧口径 355 词正文 + 16 词关键词误计为 371） | ≤350 词（BMC 全刊统一） | **已完成**（2026-12-01） |
| 2 | 摘要结构 | **四段式：Background / Methods / Results / Conclusions** | 同左 | **原本已满足**——先前"单段连续叙述"的判断是错的，已更正 |
| 3 | Declarations | 现为 `§5 Data, code and ethics` 一节 | 须拆为：Ethics approval and consent to participate；Consent for publication；Availability of data and materials；Competing interests；Funding；Authors' contributions；Acknowledgements（不适用者写 "Not applicable"） | 需重构 |
| 4 | Keywords | **7 个** | 3–10 个 | **已完成** |
| 5 | List of abbreviations | 无 | 使用缩写须列表 | 需补（UMI、AND、CI 等） |
| 6 | 参考文献格式 | 编号列表，非 BMC 风格 | BMC 使用 Springer/Vancouver 风格 | 需转换 |
| 7 | 图件 | PNG + PDF | 需满足期刊图件分辨率与栏宽规范 | 投稿前按系统要求导出 |
| 8 | 数据可用性 | **已实名存档**：仓库公开，标签 `v0.2.0`，`MANIFEST.sha256` 由脚本生成并经 CI 校验 | 须实名仓库 URL + 版本 tag + 校验和 | **已完成（2026-12-01）** |

**注**：#1、#2、#4 已可由 `pipeline/07_format_check.py` 持续校验（摘要词数按"排除 Keywords 行"口径计算，并新增四段式标题与关键词 3–10 两项断言）；#3、#5、#6 属排版改造，可在不改变任何数字与结论的前提下完成；#8 是外部动作，无法由代码补齐。

---

## 6. 未核实项（如实登记，不填数字）

1. **BMC Bioinformatics 的 Research article 是否有正文字数上限**：该栏目的正文页未渲染出内容，官网仅见摘要 350 词一条硬指标。未见上限 ≠ 无上限，投稿前以系统内校验为准。
2. **中国作者适用的 APC 分层价格**：该刊参与 Springer Nature 国家分层定价试点（country-tiered APC pilot），标价 £2,290 / $3,090 / €2,590 是基准价，中国是否属低价层需按其 pilot 页面按国家查询。
3. **BIB 的分栏目字数表**：`General_Instructions` 页仅返回 aims & scope，未取到栏目级字数。
4. **中科院分区 / JCR 四分位**：官网只给 JIF 与学科排名（BIB 给出 4/85、6/67），未给 Q 分区；中科院分区无官方免费来源，本表不填。
5. **各刊 APC 与投稿入口**：除 BMC Bioinformatics 外均未实测，转投前须逐刊复核。

---

## 7. 结论

本稿的证据形态（单作者、3 个公开数据集、无新软件、否证性方法学结论）与 **BMC Bioinformatics Research article** 的体裁要求最贴合，且该刊 2025 JIF 4.4 与 SCIE 收录已由官网字段确认。转投 Scientific Reports 需把摘要从 335 压到 200 词（差 135 词）；PLOS ONE 需压到 300 词（差 35 词）；BIB 属冲刺。

**BMC 的摘要类硬指标（350 词 / 四段式 / 3–10 关键词）已全部满足**，由 `pipeline/07_format_check.py` 实测为 COMPLIANT。**数据可用性已不再是阻塞项**：仓库 `https://github.com/yyx-4113/mitoxyperilysis-pnd-singlecell` 公开，标签 `v0.2.0`，CI 校验通过，发布包内稿件与本地逐字节一致（详见 `number-audit_v0.2.md` §12）。剩余工作为 Declarations 拆分、缩写表、参考文献格式转换等排版改造。

---

## 8. v0.3 合规复核（2026-12-02，更正 §5 的两处判断）

v0.3 按 BMC Bioinformatics 的 **Research article** 页逐条复核（`link.springer.com/journal/12859/submission-guidelines` 与 `.../research-article`，2026-12-02 访问），更正 §5 的两处：

| # | §5 原判断 | v0.3 复核结论 | 处理 |
|---|---|---|---|
| 2 | "摘要须四段式 Background/Methods/Results/Conclusions，原本已满足" | **须含 Background / Results / Conclusions 三节**；Methods 非必需（允许但不要求）。此前的"四段式"是照 BMC 通用摘要政策推断，未经 Research article 页核实 | 摘要改为三段式，346 词，`07_format_check.py` 断言 3/3 |
| 3 | "Declarations 须拆为 7 项" | 确认，且**不适用者也须保留子标题并写 Not applicable**；第 8 项 Authors' information 为可选 | 已拆 7 项 |

**新增核实（此前未登记）**：

- **体裁清单**：该刊只有 Research article / Database article / Software article / Review / Matters Arising / Comment。**不存在 "Methods Note" 或 "Methodology"**——v0.2 的体裁标签本身不合规，v0.3 已改为 Research article。
- **文献格式**：Vancouver；**所有 URL 须编号入参考文献表并附访问日期**，不得只写在正文里。v0.3 的 4 条 GEO 条目已按此改写。
- **缩略语**：列表为"可提供"（非强制），但**首次出现必须定义**。v0.3 两者都做了。
- **编辑取向（对本稿有利，应写入 cover letter）**：官网明示 "As a BMC Series journal, BMC Bioinformatics does not make editorial decisions based on the perceived interest or potential impact of a study. Manuscripts are considered for publication if they are scientifically valid." 对一篇否证性方法学文章，这是选刊的决定性理由。
- **体裁门槛**：Research article 须报告原创研究，或提出**新的实验/计算方法、检验或流程**。本稿提出的是"三诊断联合报告规则 + 已知真值下的操作特性"，落在"new computational methods, tests or procedures"一项，不依赖新软件。

**v0.3 实测（`pipeline/07_format_check.py`）**

| 项 | 实测 | 要求 | 判定 |
|---|---|---|---|
| 摘要词数 | 346 | ≤350 | 合规 |
| 摘要结构 | Background / Results / Conclusions | 3/3 | 合规 |
| 关键词 | 7 | 3–10 | 合规 |
| Declarations | 7/7 子标题 | 7 | 合规 |
| 文献 | 9 条 Vancouver，GEO 附访问日期 | Vancouver | 合规 |
| 正文字数 | 5,267（含文献）；Methods 1,897 | 未见上限 | 未见冲突 |
| 图/表 | 3 图 + 1 表 | 未见上限 | 未见冲突 |

**仍未核实（不填数字）**：① Research article 是否有正文字数上限（页面未渲染出该栏）；② 中国作者适用的 APC 分层价格；③ 图件分辨率与栏宽的逐项要求（须在投稿系统内校验）。

---

> **v0.4 提示**：本文件的 §5–§8 是 2026-12-01/02 的核实记录，**已被 `docs/journal-recommendation_v0.4.md` 取代**。后者于 2026-12-03 重新核实了 JIF（4.4 / 2025）、APC（£2,290 / $3,090 / €2,590）、体裁清单与投稿入口实测结果。本文件保留作为决策历史，不再作为投稿依据。
