# 期刊推荐备忘 v0.4（2026-12-03 核实）

**稿件**：`docs/detection-rate-matched-null-sets_v0.4.md`（Research article，正文 3,817 词，摘要 347 词，3 图 1 表，9 条文献，单作者）
**核实原则**：影响因子、分区、APC、投稿入口一律取自期刊官网并记录访问日期；未取到就不填。第三方站点（科研通、AJE、scholay 等）的数字**不采用**，本文件不出现其数值。

---

## 1. 结论

| 顺位 | 期刊 | 判定 | 一句话理由 |
|---|---|---|---|
| **主投** | **BMC Bioinformatics** | 投 | 官网明示"不以影响力做编辑决定，只看科学有效性"；体裁与格式零改动即合规；APC $3,090 需自付 |
| 备选 1 | PLOS ONE | 可用，需改摘要 | 明确把 negative and null results 纳入范围；APC 较低；但摘要上限 300 词，需砍 47 词 |
| 备选 2 | PeerJ / BMC Research Notes | **未核实** | 未取到官网 JIF/APC，本文件不给数字；需要时另行核实 |

---

## 2. 主投：BMC Bioinformatics

### 2.1 已核实事实（来源：期刊官网，访问 2026-12-03）

| 项 | 值 | 来源 |
|---|---|---|
| ISSN（电子） | 1471-2105 | `link.springer.com/journal/12859` |
| Journal Impact Factor | **4.4（2025）** | 同上，"Journal metrics" |
| 5 年 JIF | 4.0（2025） | 同上 |
| 投稿到首次决定（中位） | **5 天** | 同上 |
| 收录 | SCIE、Scopus、MEDLINE/PubMed、DOAJ、EI Compendex 等 | 同上，"Abstracted and indexed in" |
| APC | **£2,290.00 / $3,090.00 / €2,590.00**，另计增值税/地方税 | 期刊 Submission guidelines → Fees and funding |
| APC 特殊政策 | 参加 Springer Nature **country-tiered APC pricing pilot**，中国大陆作者的实际档位**须在官网按国家查**（未核实具体档位） | 同上 |
| 稿件体裁 | Research article / Database article / Software article / Review / Matters Arising / Comment | `.../submission-guidelines`（前轮已核，2026-12-02） |
| 摘要 | ≤350 词，须含 Background / Results / Conclusions 三节，Methods 非必需 | `.../submission-guidelines/research-article` |
| 参考文献 | Vancouver；URL 须编号进文献表并附访问日期 | 同上 |
| 声明 | Declarations 七项，不适用者也须写 Not applicable | 同上 |

### 2.2 为什么是它

1. **编辑政策对本稿是决定性的**。官网原文：*"As a BMC Series journal, BMC Bioinformatics does not make editorial decisions based on the perceived interest or potential impact of a study. Manuscripts are considered for publication if they are scientifically valid."* 一篇结论为"这个读出不可解释"的否证性方法学文章，最大的死因是"不够重要"；这家刊明确不以此为标准。
2. **体裁与格式零返工**。v0.4 已按 Research article 写完（三段式摘要 347/350、七项声明、缩写表、Vancouver 附访问日期），`07_format_check.py` 实测 COMPLIANT。
3. **初审 5 天**。即使被拒，沉没成本低，这一点对单作者投稿尤其重要。

### 2.3 必须正面处理的风险：范围

官网首页的自我描述偏工程：*"novel computational algorithms and software, models and tools…"*。本稿**不提供新算法，也不提供软件**，这是最可能被 desk-reject 的理由。可辩护的落点是 Research article 的门槛表述——要求的是"new experimental or computational **methods, tests or procedures**"：本稿交付的是

- 一个可执行的三段诊断**程序**（thinning → detectability-matched null → exact-union expected count）；
- 该程序在**已知真值**下的操作特性（100 数据集 × 200 抽样：0.06 误报 / 0.96 检出）；
- 一份**八条报告清单**（§4.3）；
- 无软件但有公开仓库 + MANIFEST 校验和 + 逐文件哈希，满足"可复现"而不满足"Software article"。

**cover letter 必须第一段就把这一点说清**，不要等编辑自己推断。已按此写好（见 `submission/02_cover_letter.docx`）。

### 2.4 投稿入口（实测，非抄文档）

| 项 | 值 |
|---|---|
| 入口 | `https://submission.springernature.com/new-submission/12859/3` |
| 实测结果（2026-12-03） | 302 → Springer Nature 登录页，页面标题"Springer Nature account - log in or register"，正文写明 **"continue with your submission to BMC Bioinformatics"**，URL 携带 `context_code=12859`、`context_type=submission` |
| 结论 | 该 URL 确为 BMC Bioinformatics 的 SNAPP 投稿入口（BMC 系列已整体迁移至 SNAPP，不再使用 Editorial Manager） |
| 账号 | 可用邮箱注册，或直接用 ORCID 登录（页面提供 "Continue with ORCID"） |

---

## 3. 备选 1：PLOS ONE

| 项 | 值 | 来源 |
|---|---|---|
| 范围 | 明确写入 *"replication studies, negative and null results are all in scope"* | `journals.plos.org/plosone/s/journal-information` |
| 方法/工具类 | *"Submissions describing methods, software, databases, or other tools that meet the journal's criteria for utility, validation and availability"* | 同上 |
| APC | **$2,477**（费率页 "All other articles" 一档） | `plos.org/fees`，访问 2026-12-03。该页按刊分行但抓取后刊名未随行渲染，**投稿前须在系统内复核一次** |
| 投稿系统 | Editorial Manager `https://www.editorialmanager.com/pone/default.aspx` | 期刊 Journal information 页 |
| 摘要上限 | 300 词 | 本站 `07_format_check.py` 既有校验（前轮核实） |
| 现状差距 | 摘要 347 词，**需砍 47 词**；标题 110 字符/250，合规 | 同上 |

**代价**：要重写摘要并把"三段式"改成 PLOS 的单段结构，属于实质改写而非排版；且 PLOS 的方法类投稿要求"utility, validation and availability"三项同时成立，本稿的 validation 是仿真标定而非实验验证，需要在 cover letter 里论证其充分性。

---

## 4. 不投的刊及理由（避免重复试错）

| 期刊 | 不投理由 |
|---|---|
| BMC Methods | 官网无 JIF（前轮核实），对职称评定无用 |
| BMC Medical Research Methodology | 明示不发表单纯的方法描述类稿件（前轮核实） |
| GigaScience | 要求配套软件/数据产品，本稿无软件；JIF 数值前轮未能核实 |
| Briefings in Bioinformatics | 以综述与述评为主，本稿是原创分析，体裁不符 |
| Scientific Reports | 摘要上限 200 词（本稿需砍 147 词）；且本站另一稿在此被 desk-reject，同一编辑部的印象风险不值得冒 |
| Bioinformatics（OUP） | 要求算法新颖性 + 软件可得性，与本稿定位相反 |

---

## 5. 决策建议

**先投 BMC Bioinformatics，不要为了"更稳"先投 PLOS ONE。** 理由不是影响因子，而是：本稿的核心价值是"把一个被普遍使用的读出判定为不可解释"，这类结论最需要的是**不被影响力标准过滤**的审稿通道，而 BMC Bioinformatics 的编辑政策恰好写明了这一点；PLOS ONE 同样不看影响力，但它要求把方法类稿件论证成"工具"，反而要多写一层辩护。

若 30 天内未进入外审（BMC 初审中位 5 天，超时即异常），再转 PLOS ONE，届时按 §3 砍摘要。

**投稿前需你亲自确认的两件事**：
1. APC 的中国档位（Springer Nature country-tiered APC pilot 页面按国家查询），$3,090 是标准价，不是你实付价；
2. 是否有单位/基金可报销——本稿 Funding 声明写的是"No funding was received"，若实际有 OA 资助，该声明需改。
