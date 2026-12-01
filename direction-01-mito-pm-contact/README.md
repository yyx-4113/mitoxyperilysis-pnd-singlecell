# 方向①：直接测量线粒体-质膜接触 / 氧化损伤 + 双打击强度梯度

**独立目录**｜版式 v0.1｜2026-12-01｜状态：**设计完成，零湿实验数据**

父项目：`mitoxyperilysis-pnd`（工作区根目录）。本目录是它的**平行分支**，不与父项目共享任何分析产物，也**不修改**父项目任何文件。

---

## 一句话

前七个阶段的终点全在转录本层，其"平坦"同时兼容"表型未发生"与"表型发生了但转录层看不见"——这两个世界只能靠**直接测表型**分开。本方向把主终点换成逐事件的线粒体-质膜接触驻留时长（D20 fraction），把双打击从"有/无"换成 5×5 剂量面，并把协同定义为 logit 交互项，而不是"单打击不显著 + 双打击显著"。

---

## 为什么单独一个文件夹

1. **结论性质不同**：父项目 v0.9 的结论是"转录层无可检出效应"；本方向的结论将是"表型层有/无"，两套结论不能混在同一份文档里引用。
2. **证据级别不同**：父项目全部是公共数据再分析（`predictive_only`）；本方向需要新做湿实验，涉及动物伦理、细胞培养、成像机时，不能与生信产物共用版本号。
3. **防止叙事串联**：一旦混在一起，很容易出现"转录层阴性 + 表型层弱阳性 → 该通路参与 PND"的滑坡。分开存放，强制每层各自给结论强度。

---

## 交付物

| 路径 | 内容 | 状态 |
|---|---|---|
| `docs/exp-design_v0.1.md` | 主设计：为什么换测量对象、五个操作化定义、2D 剂量面、三级测量方案、对照清单、功效、统计、PICO、风险、决策规则 | 完成（设计） |
| `docs/assay-validity_v0.1.md` | 读数合法性矩阵：每个读数能证明/不能证明什么、伪影、必需对照、命名纪律 | 完成 |
| `protocols/sop-checklist_v0.1.md` | 可执行 SOP：细胞、刺激矩阵、成像参数（2 min 帧间隔）、PLA、氧化读数、TEM、质控门槛、数据表结构 | 完成 |
| `docs/invivo-plan_v0.1.md` | **体内层分组与样本量方案**：12 格分组表、ICC 回填、随机化与盲法、分配表、手术取材、统计、预算、判定 | 完成（设计，待批件） |
| `print/invivo-plan_v0.1.html` | 可打印版（A4，浏览器 Ctrl+P）——与 md 同数字，由 gate 双向校验 | 完成 |
| `print/invivo-plan_v0.1.pdf` | 打印版 PDF（5 页，带页码页脚），签名页可直接打印 | 已生成 |
| `config/direction01_config.yaml` | 预注册参数：阈值、剂量梯度、功效网格、体内分组、判定规则 | 完成 |
| `pipeline/01_power_dwell.py` | 主终点功效：四种分析口径（伪重复 / 簇比例 / 簇 logit / 配对） | **已运行**（360 格，2000 次模拟） |
| `pipeline/02_power_synergy.py` | 双打击交互功效 + "假协同"模式的第一类错误 | **已运行**（90 格） |
| `pipeline/03_gate_direction01.py` | 文档数字 vs 产物断言（期望串由 JSON 派生，不硬编码） | **全部通过（以运行输出为准）** |
| `pipeline/04_figure_power.py` | 三面板功效图 | 已运行 |
| `pipeline/05_icc_backfill.py` | 体内样本量：ICC→DEFF→n 回填、交互 MDE、信度 | **已运行** |
| `pipeline/06_allocate_animals.py` | 分笼随机分配（笼为区组、四臂齐全、手术日/顺序平衡） | **已运行**（seed 20261201） |
| `pipeline/07_build_print_pdf.py` | HTML→A4 PDF 并加盖页码页脚 | 已运行 |
| `pipeline/08_gate_invivo.py` | 体内方案 gate：分配完整性 + 两个渲染版数字一致 + PDF 页脚 | **78/78 通过** |
| `results/power_dwell.json` / `_grid.tsv` / `_mde.tsv` | 主终点功效与最小可检出效应 | 已生成 |
| `results/power_synergy.json` / `_grid.tsv` / `_pattern.tsv` | 交互功效与假协同率 | 已生成 |
| `results/invivo_design.json` | 体内设计：n、MDE、各阶段动物数、ICC 回填表指针 | 已生成 |
| `results/in_vivo_n_by_icc.tsv` | ICC × k → DEFF、n、动物数、动物均值信度 | 已生成 |
| `results/invivo_power_interaction.tsv` | 交互检验功效网格（n × δ） | 已生成 |
| `results/invivo_allocation_V{1,2,3,4}_*.tsv` | 逐只分配表（含盲码、笼位、手术日与顺序） | 已生成 |
| `results/invivo_cage_cards.tsv` | 笼卡（已剔除禁食列，供术者/分析者使用） | 已生成 |
| `results/invivo_allocation_summary.json` | 分配平衡性摘要 | 已生成 |
| `results/direction01_audit.json` / `direction01_invivo_audit.json` | 全目录 SHA256 台账 | 已生成 |
| `figures/fig_direction01_power.{png,pdf}` | A 四种口径 / B 可检出交互 OR / C 假协同率 | 已生成 |

---

## 复现

```bash
cd direction-01-mito-pm-contact
python pipeline/01_power_dwell.py   config/direction01_config.yaml
python pipeline/02_power_synergy.py config/direction01_config.yaml
python pipeline/04_figure_power.py
python pipeline/05_icc_backfill.py   config/direction01_config.yaml
python pipeline/06_allocate_animals.py config/direction01_config.yaml
python pipeline/07_build_print_pdf.py
python pipeline/03_gate_direction01.py      # 主设计 gate
python pipeline/08_gate_invivo.py           # 体内方案 gate
```

种子固定为 20261201；同一环境重复运行结果一致（`np.random.default_rng`，无隐式随机源）。

---

## 体内层的一句话

n 不预先写死：V1（12 只）先测 ICC 与 σ_bio，再用 `DEFF = 1 + (1−ICC)/(k·ICC)` 回填 V2 的 n。默认 n=11、44 只，MDE = 1.731 σ_bio；**ICC 低反而是坏消息**（细胞噪声主导，需更多细胞/动物），ICC=0.05 时要 127 个细胞/动物才能把 DEFF 压到 1.15。

## 三条最重要的数字（其余见文档）

1. **n=3 的精确置换下限是 0.10** → α=0.05 结构上不可达。父项目里所有"p=0.10 恰在下限"的结果，是设计上限，不是效应弱。
2. **同一批数据，细胞级分析把功效虚高 5.32 倍**（0.8645 vs 0.1625）。这是 v0.8 四臂假信号的同型错误。
3. **同供体配对使 n=6、k=60、ICC 0.10 时功效达 0.9895**；非配对同一场景只有 0.7055，要 n=8–10。体外能配对却不配对，是纯浪费。

---

## 必须先解决的三个前置条件（否则不要开始）

1. **ICC 预实验**：3 只鼠 × 4 复孔，实测簇内相关。ICC 0.20 时 n=6 掉到 0.5355，需 n=8–10——n 由 ICC 决定，不能先定 n 再补 ICC。
2. **成像合作方**：12–16 h、2 min 帧间隔的活细胞成像 + 逐事件追踪，麻醉科单方不具备。没有这个，主终点无法测，只能退到 A 级 PLA（而 A 级只能给"存在性"，给不了驻留）。
3. **伦理与动物**：18 月龄雄性 C57BL/6J 采购周期 4–8 周；体内层需 IACUC；人源桥接层需 IRB（**本组目前无该批件**）。

---

## 硬性注意

1. 本目录所有功效数字是**设计假设下的模拟值**，不是观测数据；基线 D20 与 ICC 均未实测。
2. 光学"接触"（PSF ~250 nm）≠ TEM 30 nm 接触；两者在稿件中必须用不同名称，不可互换。
3. split-NanoLuc 互补不可逆，只能写"累计接触形成量"，不能写"接触时长"。
4. 体内 PLA 是静态量，不能支持"驻留延长"。
5. 不得用"单打击不显著 + 双打击显著"论证协同；在真实无交互时该模式的错误率是 24.9%–44.2%。
6. 本方向的阴性结果同样有价值（可终止该改编），**不允许**把阴性改写成"趋势"或"样本量不足待补"。
7. 父项目的转录层结论在本方向中按"**表型未测**"引用，不能按"阴性"引用。
