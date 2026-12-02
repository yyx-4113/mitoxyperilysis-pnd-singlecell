# PLOS ONE 投稿规格 v0.5（2026-12-03 实测）

**稿件**：`docs/detection-rate-matched-null-sets_v0.5.md`
**投稿包**：`submission_plos/`（由 `pipeline/16_build_submission_package_plos.py` 生成）
**口径**：以下每条都取自 PLOS 官网并实测，不采用第三方站点的数字；未取到的一律标"未核实"。

---

## 1. 决定

用户于 2026-12-03 选定 **PLOS ONE** 为投递目标，取代 `journal-recommendation_v0.4.md` 中的首选 BMC Bioinformatics。BMC 版（v0.4）保留为存档，不撤回、不删除；两条链路各自可复现：

| 版本 | 目标 | 生成器 | 门 | 投稿包 |
|---|---|---|---|---|
| v0.4 | BMC Bioinformatics | `01_build_manuscript.py` | `02_gate_manuscript.py`（74/74） | `submission/` |
| v0.5 | PLOS ONE | `12_build_manuscript_plos.py` | `14_gate_plos.py`（39/39） | `submission_plos/` |

---

## 2. 已核实事实

### 2.1 范围与索引（来源：`journals.plos.org/plosone/s/journal-information`，访问 2026-12-03）

- 原文：*"We evaluate research on the basis of scientific validity, strong methodology, and high ethical standards—not perceived significance. Multidisciplinary and interdisciplinary research, replication studies, **negative and null results are all in scope**."*
- 方法/工具类：*"Submissions describing methods, software, databases, or other tools that meet the journal's criteria for utility, validation and availability"*。
- 索引：PubMed、PubMed Central、Scopus、Web of Science、DOAJ、MEDLINE、Embase 等。
- **该刊不提供影响因子作为选刊依据**，官网明示不认为 JIF 是可靠指标。因此本文件**不列 JIF**，也不以分区作为理由。

### 2.2 稿件体例（来源：`journals.plos.org/plosone/s/submission-guidelines`，访问 2026-12-03）

| 项 | 要求（原文要点） | v0.5 现状 |
|---|---|---|
| 摘要 | ≤300 词；**不得含引用**；尽量不用缩写 | 297 词，单段，无引用 |
| 标题 | ≤250 字符，sentence case | 110 字符 |
| Short title | ≤100 字符 | 39 字符 |
| 章节 | Title page → Abstract → Introduction → Materials and Methods → Results → Discussion → Conclusions（可选）→ Acknowledgments → References → Supporting information captions | 顺序一致，另设 Data availability |
| 正文引用 | 方括号编号，Vancouver（citation-sequence），前六位作者后 `et al.` | [1]–[8]，升序 |
| 图注 | 放在正文，紧跟首次引用段落；**不得**放进图件文件；标签缩写为 `Fig` | 3/3 紧邻 |
| 图件 | 单独文件，`Fig1.tif`；TIFF 或 EPS；300–600 dpi；宽 789–2250 px；高 ≤2625 px；≤10 MB；图内文字 Arial/Times/Symbol 8–12 pt | 3 个 TIFF，300 dpi，2142–2250 px |
| 版式 | 双倍行距；连续行号；页码；禁止脚注；DOC/DOCX/RTF | 全部满足 |
| Funding / Competing interests / Author contributions | **由投稿系统收集，不写进稿件文件** | 已从稿件移除，见清单 |

### 2.3 费用（来源：`plos.org/fees`，访问 2026-12-03）

- 页面列出 **"All other articles" USD 2,477**。PLOS ONE 属该档，但该页按刊分行、抓取后刊名与金额未同行渲染，**必须**在投稿系统内复核一次，不得据此直接付款预算。
- Research4Life 免费/减免按机构所在国判定；中国不在 Group A/B 减免范围，不能假设适用。
- **PLOS Publication Fee Assistance 必须在投稿时申请**，评审中或录用后申请不受理（原文：*"Requests made during the review process or after acceptance will not be considered"*）。

### 2.4 投稿入口（实测，非抄文档）

| 项 | 值 |
|---|---|
| 入口 | `https://www.editorialmanager.com/pone/default.aspx` |
| 实测方式 | 抓取 `journals.plos.org/plosone/s/submit-now`，页面 "Submit Now" 按钮的 `href` 指向该地址；同页 "Editorial Manager" 链接指向 `https://www.editorialmanager.com/pone` |
| 页面自述 | `<title>Editorial Manager®</title>`，系统代码 **PONE** |
| 注意 | 登录页标题只写 "Editorial Manager"，不含刊名；刊名在登录后的稿件类型页出现。若进入的系统不是 PONE，停止并核对 URL |

---

## 3. 与稿件的逐项对照

`pipeline/14_gate_plos.py` 输出 39/39，覆盖：摘要长度与单段、摘要无引用、标题字符数、short title、章节顺序、七类 BMC 残留、引用升序、文献连续、每条被引用、每个引用可解析、Vancouver 年卷格式、URL 带访问日期、三个图注紧邻首次引用、图标签用 `Fig`、图注标题 ≤15 词、数据可用性含四 accession + 仓库 URL + tag + 无 "on request"、伦理声明在 Methods 内、五个缩写在正文首次使用前定义。

---

## 4. 必须由作者确认的三件事

1. **APC 实付价**：系统内复核 PLOS ONE 档位；若需减免，投稿时同步提交 PFA 申请。
2. **资助声明**：稿件与 cover letter 均写 "received no specific funding"。若实际有 OA 经费或单位报销，需在系统 Financial Disclosure 与 cover letter 同步修改（稿件文件内不写此节，改系统字段即可，不必重跑构建器）。
3. **伦理措辞**：本稿为公共去标识化数据再分析，无新动物/人类受试者，故写"无需 IRB 批准并说明理由"。若期刊编辑要求提供原始研究的伦理批号，需回到 GSE 条目与原文补录；本仓库不持有该批号，不得编造。

---

## 5. 风险

| 风险 | 判断 | 处置 |
|---|---|---|
| 编辑认为"无软件、无新算法"不属方法类 | 中 | cover letter 已按 utility / validation / availability 三要件逐条论证；本稿的 validation 是仿真标定而非湿实验，已在信中明说 |
| 摘要被判超 300 词 | 低 | 297 词，余量 3；不同计数器差异通常 <2 |
| 图内文字字体非 Arial/Times | 中 | 图为 DejaVu Sans（matplotlib 默认）。NAAS 工具可能提示；若被要求，可改 `font.family` 重绘，数值不变，需重跑 `04_gate_figures.py` |
| 数据可用性 tag 与仓库不符 | 低但严重 | 发版后必须确认 `v0.5.0` 指向的提交包含本稿正文；tag 错了属事实错误 |
| 单作者稿的贡献声明 | 低 | CRediT 十项全部归作者，系统内勾选 |

---

## 6. 投稿步骤

1. 确认仓库 tag `v0.5.0` 已推送且 CI 通过，`MANIFEST.sha256` 校验通过。
2. 登录 `https://www.editorialmanager.com/pone/default.aspx`，确认系统为 PONE。
3. 选 Article type: Research Article；填 short title、abstract（从稿件复制，297 词）。
4. 按 `submission_plos/00_submission_checklist.md` 的顺序上传 5 个文件。
5. 填 Data Availability、Financial Disclosure、Competing interests、Ethics、CRediT。
6. 生成 PDF 后逐项核对：连续行号、Table 1 边框、三个图注位置、图件未被并入正文。
7. 若需费用减免，此时提交 PFA，不要等。
