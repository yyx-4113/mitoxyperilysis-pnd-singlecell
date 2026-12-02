# v0.3 → v0.4 语言修订记录

**日期**：2026-12-03
**范围**：表达层。**未改动任何数值、单位、引用编号、统计口径与结论强度**。
**校验**：修订后 `02_gate_manuscript.py` 74/74 全绿（短语负向 74/74、数字负向 89/89），`06_false_positive_probe.py` 18/18 改写放行、改错数字仍被拒，`07_format_check.py` BMC COMPLIANT（摘要 347/350，三段 3/3，关键词 7）。

---

## 1. 不可变信息清单（本次一律原件保留）

| 类别 | 处理 |
|---|---|
| 数值与有效位数 | 全部由产物 f-string 生成，未手改；摘要 1.84%→2.94%、ratio 1.60、p=0.10、0.97、1.569、1.958、0.46、54th、1.25、66%、0.064、21,708、78-fold、0.0092、0.06/0.06/0.96/0.99 等逐一比对无变化 |
| 反向证据 | v0.3 已披露的 Σp 旧值（4.10% / 2.71e-04）保留，未随润色删减 |
| 限定条件 | "upper bound on the deficit"、"not a significance claim"、"conservative comparator"、"does not establish" 全部保留 |
| 引用 | 9 条文献、PMID/DOI、访问日期、4 条 GEO 条目未动 |
| 结构 | 章节、图表编号、Checklist 8 条、Declarations 7 项未动 |

## 2. 文体指标前后对比

只统计 Background–Conclusions 正文（剔除标题与表格行）。

| 指标 | v0.3 | v0.4 | 变化 | 说明 |
|---|---|---|---|---|
| 正文词数 | 4,205 | 4,154 | −51 | 删冗余，非删内容 |
| 句数 | 178 | 185 | +7 | 拆长句 |
| 平均句长 | 23.6 | 22.5 | −1.1 | |
| 最长句 | 71 词 | 52 词 | −19 | 结语段拆分 |
| >40 词句 | 17 | 14 | −3 | |
| 破折号（正文） | 18 | 3 | −15 | 余下 3 处为章节标题 "Diagnostic I/II/III — …"，属标题惯例 |
| 分号 | 61 | 58 | −3 | 余下多数位于 (i)–(v) 列表与 four-arm 枚举，属正当用法 |
| we / our | 9 | 0 | −9 | 单人作者改为 I |
| therefore | 11 | 9 | −2 | 其中 2 处为连词误用，已改为因果从句或 so |

## 3. 逐条对照（代表性条目）

### 3.1 删除随笔式脚手架（最典型的 AI 腔）

| 位置 | 原文 | 改文 | 理由 |
|---|---|---|---|
| Background ¶1 | The appeal is that a conjunction looks like a mechanism rather than a score. **The problem is equally obvious once stated:** … | Such a rule looks like a mechanism rather than a score, **which is most of its appeal and also why it fails.** The probability … | 原句是"先立论再自我点评"的演讲腔；改为一句承担转折，信息不减 |
| Background ¶3 | **Two questions are left open by existing practice. The first is whether … The second is whether …** This paper addresses both, and adds a third strand that neither addresses | Existing practice leaves two questions open. **Is a given conjunction specific to its gene panel …? And do the three controls …?** The analyses below address both, and add a third that neither covers | 三项枚举式发问读起来像模板；改设问句后读者直接进入问题本身 |
| Background ¶2 | **We deliberately keep the biological narrative at arm's length throughout.** | （删除） | 元叙述：把"我怎么写"告诉读者，而不是告诉他事实。前一句已说明规则不是机制读出 |

### 3.2 破解长句与破折号嵌套

| 位置 | 原文 | 改文 | 理由 |
|---|---|---|---|
| §2.1 ¶1 | Three public datasets were re-analysed: GSE267933 (…long parenthetical…); GSE222430 (…); and GSE279516 (…). （59 词单句，三层括号） | 拆为 4 句，每库一句独立陈述，设计参数用分句而非括号 | 括号套括号是数据描述最常见可读性故障 |
| §2.5 ¶2 | …can each draw from only 20 candidates, **so** the 200 draws contain… | …can each draw from only 20 candidates. **The** 200 draws therefore contain… | 一句 54 词且含两个并列事实；断开后"饱和网格"这一结论独立成句 |
| §2.6 ¶1 | this is a union **— the probability that at least one member is detected —** not the sum | this is a union, **the probability that at least one member is detected,** rather than the sum | 插入语用逗号即可；同句尾 "which … are not in microglia" 改并列句，避免双重从句 |
| §3.1 | but **— because compression is partial —** it does not by itself prove depth as the sole cause | but it does not by itself prove depth as the sole cause, **since compression is partial** | 因果关系后置，主句先立 |
| 结语 | 71 词两句，"Three diagnostics — A, B, and C — make … , and each has now been characterised …: the null is …, while thinning …" | 拆为 4 句，把三个诊断先说清，再分别给标定结果 | 结语是审稿人必读段，长句会掩盖真实结论 |

### 3.3 人称与责任归属

| 位置 | 原文 | 改文 | 理由 |
|---|---|---|---|
| 摘要、Background、§2.5、§2.9、§3.5、结语 | We re-analysed / Here we formalise / we sampled / We therefore generated / We propose | I re-analysed / Here I formalise / I sampled / I generated / I propose | 单作者稿件用 we 属不实归属，且与 Declarations 的 "The author declares"/"YY conceived" 自相矛盾 |
| Background ¶2 | **We do not use the rule to make a biological claim**; we use it as a stress test | **I do not use the rule to make a biological claim**; it serves as a stress test | 同上；后半句改无主语句，避免连续两个 we |

### 3.4 去伪 cleft（"What X does not have is Y" 一类）

| 位置 | 原文 | 改文 | 理由 |
|---|---|---|---|
| §3.5 ¶3 | **What the positives do not have is redundant support.** | **The positives also lack redundant support.** | 伪分裂句是英语随笔的标志性句式，学术写作宜直陈 |
| §2.4 ¶2 | **This is precisely why** the argument in §3.1 does not rest on … : it rests on … | The argument in §3.1 consequently does not rest on …. **It rests on** … | "precisely why" 属强调性填充；拆成两句后逻辑更硬 |

### 3.5 术语与格式一致性（非风格问题）

| 项 | 处理 |
|---|---|
| 引号 | 正文 pathway-positive 的引号删除；保留 `"separation-and-CI concordant"` 等定义性引号 |
| 破折号 | 统一为 em dash（U+2014），未混用 en dash；范围（20261201–20261204）保留 en dash |
| 数字格式 | 百分比 xx.xx%、比例 0.xx、科学计数 2.30e-04 三种格式各自成体系，未跨类混用 |

## 4. 未处理项及理由（避免"为改而改"）

1. **分号 58 处**。逐条看过：约一半在 (i)–(v) 验证路径、four-arm 枚举、Table 1 定义中，属并列项正当用法；强行改逗号会造成歧义。
2. **破折号 3 处**。均为 "Diagnostic I — Bernoulli thinning toward a common depth" 形式的标题分隔，是期刊通行写法。
3. **`§` 符号与章节交叉引用**。BMC 接受；若投稿系统要求，可在排版阶段替换为 "Section"。
4. **未做"同义词轮换"**。术语稳定性优先：detectability-matched null、expected-positive count、four-arm conjunction 全文固定为一种说法。

## 5. 需作者确认的一项

**人称**：已由 we 统一改为 I。若你倾向保留 we（部分方法学作者视其为学科惯例），只需在 `pipeline/01_build_manuscript.py` 中把 6 处 I 改回 we，并同步 `manuscript_checks.py` 的 `no-biological-claim` needle 与 `06_false_positive_probe.py` 的对应改写对，然后重跑全门。**不建议只改正文不改门**——那会让门再次变成装饰。

## 6. 交付

- 稿件：`docs/detection-rate-matched-null-sets_v0.4.md`（由 `pipeline/01_build_manuscript.py` 生成，非手改）
- 本记录：`docs/language-revision_v0.4.md`
- 门：`pipeline/02_gate_manuscript.py`（74/74）、`04_gate_figures.py`（52/52）、`05_negative_controls_e2e.py`（6/6）、`06_false_positive_probe.py`（18/18）、`07_format_check.py`（BMC COMPLIANT）
