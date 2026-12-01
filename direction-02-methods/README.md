# 方法学独立稿（direction-02）

**状态：v0.2（经两轮多专家评审修订，全部 MAJOR 关闭，可送外审）+ 两张图，2026-12-01。已存档：https://github.com/yyx-4113/mitoxyperilysis-pnd-singlecell 标签 `v0.2.0`（CI 通过，发布包内稿件与本地逐字节一致）。目标期刊已锁定候选：主投 BMC Bioinformatics（Research article，2025 JIF 4.4，SCIE），备选 Scientific Reports，冲刺 Briefings in Bioinformatics；未投稿。** 见 `docs/journal-selection_v0.3.md`。v0.1 初稿与 `number-audit_v0.1.md` 保留作历史记录。评审记录见 `docs/peer-review-round1_v0.2.md`。

## 为什么独立

父项目 Stage 7 的结论是：mitoxyperilysis → PND 假设在所有可测层面（体外签名、两个 bulk、人脑 snRNA、小鼠单核、含对照单细胞、麻醉单独臂）全部阴性或不可测。继续加同质数据没有意义。阶段记录给出的两条出路中，①（换测量对象 + 双打击强度梯度）已作为 `direction-01-mito-pm-contact/` 独立执行；本目录执行②——把过程中得到的**方法学结论**独立成文。

不是把父稿的 "Methods" 章节搬过来，而是把三个可推广的统计教训写成一篇 Methods Note：

1. **多基因 AND 规则在深度不等的小样本单细胞里天然无功效且会制造假组间差**；
2. **检出率匹配零集**能把"看起来完全分离的信号"还原为检出率的平凡结果；
3. **零计数的分位陷阱**：当零集本身几乎全零时，上尾概率 P(null≥obs)=1.0 是代数平凡结果，不能读作"在零集内"；必须先算期望阳性数。（v0.1 误写为"第 100 百分位"，v0.2 已按评审修正为标准术语。）

## 一句话结论

四臂规则在 GSE267933 给出 ratio 1.60、三对三完全分离；深度匹配到 5,000 UMI 后降到 0.97（p=0.90），检出率匹配零集中位数 1.569、观测落在第 46 百分位——**该信号是深度差 + 共现统计的必然产物，不具模块特异性**。在 GSE222430 和 GSE279516，期望阳性数分别为 0.075/库和 0.0092 个核，**零计数不能当阴性**。

## 交付物

| 路径 | 内容 | 状态 |
|---|---|---|
| `docs/detection-rate-matched-null-sets_v0.2.md` | 英文 Methods Note 修订稿（3,377 词，摘要 335 词 + 7 关键词，BMC 口径 COMPLIANT）：摘要 / 引言 / 方法 8 节 / 结果 5 节（含 Validation path）/ 讨论 4 节 / 图注 2 段 / 数据伦理 / 9 条文献 | 完成（v0.2，评审后 + 摘要达标） |
| `docs/number-audit_v0.2.md` | 中文数字溯源表（v0.1 保留作历史）：每个数字 → 产物字段 → gate 标签 | 完成 |
| `docs/peer-review-round1_v0.2.md` | 两轮多专家评审与逐条修订记录：4 位专家 MAJOR 逐条处理 + Round 2 复核判定 | 完成 |
| `figures/fig_detection-rate-matched-null-sets_flow.{png,pdf}` | Figure 1：四步决策路径（观察 → Bernoulli 压缩 → 零集上尾概率 → 期望阳性数 → 判定） | 完成（v0.2 图注修正） |
| `figures/fig_detection-rate-matched-null-sets_null.{png,pdf}` | Figure 2：GSE267933 零集分布（上尾 0.46 / 第 54 百分位）与 GSE222430 退化零集（146/200 未定义） | 完成（v0.2 修正） |
| `results/methods_figure_audit.json` | 两张图的全部显示数字审计台账 | 完成 |
| `results/methods_manuscript_manifest.json` | 43 个 needle + 55 个数字 token + 3 个图注引用的期望出现次数（由生成脚本写出） | 完成 |
| `pipeline/manuscript_checks.py` | 唯一的检查定义源；所有期望值从产物派生；短语/数字/语义三路径校验；v0.2 含百分位方向修正 | 完成 |
| `pipeline/01_build_manuscript.py` | 从父项目 `results/*.json|tsv` 生成稿件与 manifest；无手抄数字 | 完成 |
| `pipeline/02_gate_manuscript.py` | 短语 + 数字双路径断言；逐 needle 单处篡改（40/40）+ 逐数字篡改（55/55）负向测试 | 完成 |
| `pipeline/03_figures.py` | 从产物生成 Figure 1 / 2 的 PNG + PDF，并写图数字审计台账 | 完成 |
| `pipeline/04_gate_figures.py` | 图文件 + 审计字段 + 图注核验，逐字段 mutation 负向测试（34/34；28/28） | 完成 |
| `pipeline/05_negative_controls_e2e.py` | 真实落盘篡改 → 运行真实 gate → 自动恢复（4/4 被拒） | 完成 |
| `pipeline/06_false_positive_probe.py` | 假阳性压力测试：21 处语义保持改写必须 PASS；改错一个数字必须 FAIL | 完成 |
| `docs/journal-selection_v0.3.md` | 定刊备忘录：5 个候选期刊的 2025 JIF / SCIE / 体裁字数 / APC / 投稿入口实测，3 个排除理由，格式缺口清单 | 完成（2026-12-01 联网核实） |
| `pipeline/07_format_check.py` | 稿件分节词数统计 + 逐刊硬指标合规报告；摘要按"排除 Keywords 行"口径计数，另断言四段式标题与关键词 3–10（只测量，不重跑分析） | 完成（BMC COMPLIANT） |
| `README.md` | 本文件 | 完成 |

## 复现

```bash
cd "D:/2026.11/线粒体裂解死亡/direction-02-methods"
python pipeline/01_build_manuscript.py
python pipeline/03_figures.py
python pipeline/02_gate_manuscript.py   # 40/40；负向 短语 40/40 + 数字 55/55
python pipeline/04_gate_figures.py      # 34/34，负向测试 28/28
python pipeline/05_negative_controls_e2e.py  # 4/4 落盘篡改被拒，自动恢复
python pipeline/06_false_positive_probe.py   # 21 处改写不误判；改错数字仍被拒
python pipeline/07_format_check.py           # 分节词数 + 逐刊格式合规（只报告，不改稿）
```

依赖：Python 3.x + matplotlib / numpy / pandas（仅绘图）；读父项目 `results/` 下既有产物，**不重新运行任何上游分析**。

## 稿件定位与写作纪律

- 体裁：Methods Note / Technical Note，单作者 Yongxin Yang（不写 MD/PhD 头衔）。
- 数据：全部为公开去标识化 GEO 再分析；无本单位 IRB，稿件中如实说明。
- 数字：全部由产物 f-string 插值；gate 期望值由产物动态派生（禁止硬编码，遵循 2026-09-27 教训）。**v0.2 起区分上尾概率 P(null≥obs) 与标准百分位 P(null<obs)，两者分别派生。**
- 文件名：包含英文标题前五词 `detection-rate-matched-null-sets`（40 字符 ≤60、grep 唯一命中）；评审建议改 2–3 词前缀，列为投稿前可选项，理由见 `docs/peer-review-round1_v0.2.md` MINOR E5。
- 引用：仅用 `docs/verified-references_v0.1.md` 中已核验的 DOI / GEO 条目；gate 会检查 DOI 是否在台账中。v0.2 新增 R25（Zhang 2020）、R26（Good 2005）与四个 GEO 条目。
- 科学表述：所有结论为计算再分析的预测性推断；必须湿实验验证（可执行路径见稿件 §3.5）。不确定性以区间估计、精确置换 p 下限、零集分位数表达。所有生物学外推在摘要与 §4.4 明确排除。

## 待办（v0.2 方向）

1. ~~目标期刊未定~~ 已锁定候选（BMC Bioinformatics 主投），指标均由官网核实，见 `docs/journal-selection_v0.3.md`；转投前仍须逐刊复核。
2. 摘要中"95% quantile"与正文"95% quantile"口径一致（单点分位），若期刊要求可改为同时报 q05–q95 区间。
3. GSE222430 的簇纯度中位 0.824 无独立产物字段，本稿未引用；若要写入需先补产物。
4. **投稿前必须**：① ~~将仓库真实上线并核对 tag v0.2.0 与校验和~~ **已完成 2026-12-01**：仓库公开、CI 通过、发布包含 `MANIFEST.sha256` 与 zip，包内稿件/图/清单与本地 SHA-256 逐一相符；② 按 BMC 要求重构 Declarations（7 个子标题）、补缩写表、参考文献转 Springer/Vancouver 风格；③ QQ 邮箱视期刊要求更换；④ 文件名前缀改 2–3 词（可选）。
5. 摘要硬指标已达标并由脚本守住：335 词（≤350）、四段式 4/4、关键词 7 个（3–10）。改动稿件后必须重跑 `07_format_check.py`，不要靠肉眼核字数。
