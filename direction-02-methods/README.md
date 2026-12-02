# 方法学独立稿（direction-02）

**状态：v0.5（2026-12-03）—— 目标期刊改为 **PLOS ONE**（Research Article），已完成期刊口径改造、39/39 格式门、490 个数字 token 的 docx 校验与投稿包 `submission_plos/`，未投稿。** BMC 版 v0.4 保留为存档（`submission/`，74/74 门），两条链路各自可复现。文献表已修正为 8 条且全部被正文引用（v0.4 的 9 条中 8 条从未被引用，属实质缺陷）。 投递规格见 `docs/plos-one-submission-spec_v0.5.md`（实测入口、APC、体例对照、风险）；数值零变更核验见 `docs/number-audit_v0.5.md`。

## 为什么独立

父项目 Stage 7 的结论是：mitoxyperiosis → PND 假设在所有可测层面（体外签名、两个 bulk、人脑 snRNA、小鼠单核、含对照单细胞、麻醉单独臂）全部阴性或不可测。继续加同质数据没有意义。阶段记录给出的两条出路中，①（换测量对象 + 双打击强度梯度）已作为 `direction-01-mito-pm-contact/` 独立执行；本目录执行②——把过程中得到的**方法学结论**独立成文。

不是把父稿的 Methods 章节搬过来，而是把三个可推广的统计教训写成一篇方法学实证：

1. **多基因 AND 规则在深度不等的小样本单细胞里天然无功效，并会制造假组间差**；
2. **检出率匹配零集**能把"看起来完全分离的信号"还原为检出率的平凡结果；
3. **零计数的分位陷阱**：当零集本身几乎全零时，上尾概率 P(null≥obs)=1.0 是代数平凡结果，不能读作"在零集内"；必须先算期望阳性数。

v0.3 在此之上补了两件事：**三个诊断在已知真值下的操作特性**（仿真），以及**阳性细胞本身是什么细胞**（细胞级审计）。

## 一句话结论

四臂规则在 GSE267933 给出 ratio 1.60、三对三完全分离；深度匹配到 5,000 UMI 后降到 0.97（p=0.90），检出率匹配零集中位数 1.569、观测上尾概率 0.46（第 54 常规百分位）——**该信号是深度差 + 共现统计的必然产物，不具模块特异性**。在 GSE222430 与 GSE279516，精确并集口径下的期望阳性数分别为 0.064/库与 0.0092 个核，**零计数不能当阴性**。细胞级审计进一步显示：阳性细胞在**同一库内**就比阴性深 1.25 倍，且 **66%** 的阳性其 BCL 臂只靠一个转录本。仿真标定显示零集在纯深度伪影下仅 6% 误报、在真实富集下 96% 检出。

## v0.3 相对 v0.2 的实质变化

| 项 | v0.2 | v0.3 | 依据 |
|---|---|---|---|
| 独立性期望公式 | Σp（成员边际率之和，包含-排斥上界） | 精确并集（经验臂指示变量） | Round 3 R3-1 |
| GSE267933 期望 | 4.10% | 1.88%（Σp/并集 = 2.18×） | 同上 |
| 观测 vs 独立 | "低于独立" | **高于独立**（2.39% vs 1.88%，1.27×） | 同上，方向翻转 |
| GSE222430 功效 | 0.075 / 18,473 / 66× | **0.064 / 21,708 / 78×** | 同上 |
| 诊断的操作特性 | 无 | 四情景 × 100 数据集 × 200 抽样 | R3-2 |
| 阳性细胞性质 | 未查 | 库内深度比、线粒体占比、核心转录本负载、单转录本脆弱性 | R3-3 |
| 组间深度差 | 仅报差值 | 补自身置换 p（基因 0.10 / UMI 0.20）并限定推论 | R3-5 |
| 术语 | 正文误拼 mitoxyperilysis | mitoxyperiosis（Crossref 核验）+ 禁词门 | R3-6 |
| 体裁 | Methods Note | Research article；摘要三段式 346 词；Declarations 七项；Vancouver | R3-4 |
| 零集有效分辨率 | "远低于 200" | 152/400 配对、20×20 网格，接近饱和 | R3-7 |

## 交付物

| 路径 | 内容 | 状态 |
|---|---|---|
| `docs/detection-rate-matched-null-sets_v0.3.md` | 英文 Research article（5,267 词；摘要 346 词 + 7 关键词；3 图 + 1 表；Declarations 七项；9 条 Vancouver 文献） | 完成 |
| `docs/number-audit_v0.3.md` | 数字溯源：口径变更、新增数字来源、74 条 needle 与出现次数、禁词、已知瑕疵 | 完成 |
| `docs/peer-review-round3_v0.2.md` | **本轮**：5 位新专家 Round 3 评审 + Round 4 复核 + 编辑结论 | 完成 |
| `docs/peer-review-round1_v0.2.md` | 上一轮：4 位专家 Round 1/2 评审记录（历史） | 保留 |
| `docs/journal-selection_v0.3.md` | 定刊备忘录：JIF / SCIE / 体裁字数 / APC / 投稿入口实测 | 完成 |
| `figures/..._flow.{png,pdf}` | Figure 1：四步决策路径 | 完成（v0.3 数字与副标题修正） |
| `figures/..._null.{png,pdf}` | Figure 2：GSE267933 零集分布 + GSE222430 退化零集 | 完成（v0.3 数字修正） |
| `figures/..._calibration.{png,pdf}` | **Figure 3（新）**：零集标定/功效 + 稀释前后比值 | 完成 |
| `results/methods_figure_audit.json` | 三张图的全部显示数字审计台账 | 完成 |
| `results/methods_manuscript_manifest.json` | 74 条 needle + 89 个数字 token 的期望出现次数 | 完成 |
| `results/independence_marginal_audit.json` | **新产物**：Σp 与精确并集逐库对照（含复现校验） | 完成 |
| `results/simulation_calibration.json` | **新产物**：四情景操作特性，含逐次重复明细 | 完成 |
| `results/positive_cell_audit.json` | **新产物**：阳性细胞的深度/线粒体/转录本负载 | 完成 |
| `pipeline/01_build_manuscript.py` | 从产物生成稿件与 manifest；无手抄数字 | 完成 |
| `pipeline/manuscript_checks.py` | 唯一检查定义源：74 条 needle、三路径校验、禁词表 | 完成 |
| `pipeline/02_gate_manuscript.py` | 稿件门：74/74；短语负向 74/74；数字负向 89/89 | 完成 |
| `pipeline/03_figures.py` | 生成三张图 + 图数字审计台账 | 完成 |
| `pipeline/04_gate_figures.py` | 图门：52/52；审计字段变异 44/44 被拒 | 完成 |
| `pipeline/05_negative_controls_e2e.py` | 真实落盘篡改 → 真实 gate → 自动恢复：6/6 被拒；含"变异必须真的改动文本"守卫 | 完成 |
| `pipeline/06_false_positive_probe.py` | 假阳性探针：18/18 模式命中；保持语义的改写给过；改错数字被拒 | 完成 |
| `pipeline/07_format_check.py` | 分节词数与逐刊硬指标；BMC COMPLIANT | 完成 |
| `pipeline/08_verify_independence_marginals.py` | **新**：从原始矩阵独立重算并集与 Σp，复现观测计数 | 完成 |
| `pipeline/09_simulation_calibration.py` | **新**：合成数据四情景标定 | 完成 |
| `pipeline/10_cell_level_audit.py` | **新**：阳性细胞的细胞级性质 | 完成 |
| `pipeline/11_build_submission_package.py` | BMC 投稿包（docx 双倍行距+行号+页码、图件、清单、zip） | 完成（v0.4 存档） |
| `pipeline/12_build_manuscript_plos.py` | **新**：v0.4→v0.5 的 PLOS 转换（摘要≤300 词、编号引用、图注随文、声明拆解） | 完成 |
| `pipeline/14_gate_plos.py` | **新**：PLOS 门 39/39（格式 + 引用完整性 + 图注邻接 + 缩写定义） | 完成 |
| `pipeline/15_crosscheck_v04_v05.py` | **新**：v0.4↔v0.5 正文数值逐 token 比对，两项非数据差异显式登记 | 完成 |
| `pipeline/16_build_submission_package_plos.py` | **新**：PLOS 投稿包（TIFF 图件、cover letter、系统字段清单） | 完成 |

## 复现

```bash
python pipeline/01_build_manuscript.py     # 重建稿件 + manifest
python pipeline/02_gate_manuscript.py      # 稿件门 + 两类负向测试
python pipeline/03_figures.py              # 三张图 + 图审计
python pipeline/04_gate_figures.py         # 图门 + 字段变异负向测试
python pipeline/05_negative_controls_e2e.py
python pipeline/06_false_positive_probe.py
python pipeline/07_format_check.py
python pipeline/12_build_manuscript_plos.py  # 生成 PLOS 版 v0.5
python pipeline/14_gate_plos.py              # PLOS 门 39/39
python pipeline/15_crosscheck_v04_v05.py     # 证明正文数值零变更
python pipeline/16_build_submission_package_plos.py  # 生成 submission_plos/
```

新增的三个产物脚本需读取父项目原始矩阵，故在项目根目录运行：

```bash
python direction-02-methods/pipeline/08_verify_independence_marginals.py config/central_config.yaml
python direction-02-methods/pipeline/09_simulation_calibration.py --reps 100 --draws 200
python direction-02-methods/pipeline/10_cell_level_audit.py config/central_config.yaml
```

## 边界

全部结论为公开数据的计算再分析，属预测性推断；不涉及任何通路（含 mitoxyperiosis）在 PND 中是否活跃。任何生物学解释需稿件 §3.6 所列湿实验验证。仿真为自设生成模型，绝对比值不可与真实数据直接比较，可迁移的是诊断行为。
