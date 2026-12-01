# Mitoxyperilysis → 围术期神经认知障碍（PND）：机制吃透、生信方法移植与研究改编框架

版本 v0.1｜生成日期 2026-11-30｜状态：**设计文档（保留原貌）**。执行结果、bug 修复与决策规则判定见 `docs/execution-report_v0.2.md`。本文件第 6 节状态表已随实际执行更新。

---

## 0. 结论先行

1. **这不是旧死亡方式的改名。** Wang 等 2025 年 *Cell* 论文定义的是一套独立的裂解性死亡：先天免疫激活 + 代谢破坏（IIAMD）协同 → BAX/BAK1/BID 依赖的线粒体氧化应激 → 受损线粒体与质膜**长时间接触**（对照多为 <4 min；IIAMD 可 >20 min）→ 接触点局部脂质过氧化累积 → 膜破裂。前半段叫 **mitoxyperiosis**，后半段叫 **mitoxyperilysis**。mTORC2（Rictor）通过抑制 RhoA/片足动力学"许可"接触时长；mTOR 抑制与抗氧化是**平行**作用，不是上下游。[R1]
2. **目前不存在经验证的"mitoxyperilysis 基因集"或临床标志物。** 原文只做了 RNA-seq（GSE235046，5 组×3 重复，刺激 9 h）用于通路筛选，没有发表可复用的特征基因列表；原文明确"does not report original code"。因此任何生信打分都是**研究者派生的假设性代理量**，必须命名、版本化、并在湿实验中验证。[R1][R2]
3. **最适合麻醉科的改编切口是"术前禁食/代谢应激 × 手术炎症"双 hit。** 围术期禁食是真实、可测、可干预的代谢 hit；手术/麻醉相关的 TLR4–MyD88 信号是免疫 hit；老年患者是天然易感背景。ERAS 的术前碳水化合物负荷可能直接削弱这个代谢 hit——这是一个可检验、可落地的改良假设，但目前**纯属假说**。
4. **可立即启动的干实验三件事**：①用 GSE235046 构建 MPS-v0（mitoxyperilysis permissiveness score）交互+救援双_filters 签名；②在 PND bulk / snRNA 数据上做细胞类型定位与患者分层；③用经典死亡通路与随机基因集做阴性对照。湿实验（活细胞成像测接触时长）才是判定该通路是否真的存在于 PND 的金标准。
5. **四个必须避开的坑**：把 ssGSEA 分数当作"发生了膜裂解"；用 rapamycin 的 PND 保护作用去证明 mTORC2（原文 rapamycin 无效，PND 文献多归因 mTORC1/自噬）；在 snRNA-seq 上把细胞当独立单位（伪重复）；把 snRNA 缺失胞质/线粒体转录本误读为"线粒体功能下降"。

---

## 1. 原文机制拆解（逐条可溯源）

书目：Wang Y, Lu J, Carisey AF, Chadchan SB, Lee HW, Malireddi RKS, Sharma BR, Pandian N, Tweedell RE, Palacios G, Becerra Mora N, Robinson CG, Pitre A, Vogel P, Chen T, Murphy MP, Kanneganti TD. *Innate immune and metabolic signals induce mitochondria-dependent membrane lysis via mitoxyperiosis.* **Cell** 2025;188(25):7155–7174.e25. PMID 41317732; DOI 10.1016/j.cell.2025.11.002. 全文 XML 本地存档：`data/source/PMC12875127.xml`（下方括号为该文件行号）。

### 1.1 诱导条件与判定标准

| 环节 | 原文事实 | 证据位置 |
|---|---|---|
| 模型 | 小鼠 BMDM；CS（无葡萄糖/谷氨酰胺/丙酮酸的 DMEM）+ TLR 配体，24 h 出现裂解性死亡；单独 CS 或单独 TLR 不致死 | XML L88–92, L650–656 |
| 有效刺激 | PAM3CSK4（TLR2）、LPS（TLR4）、R837/R848（TLR7/8）；**poly(I:C)（TLR3）无效**；TNF + CS 也致死（TNFR1/2 依赖） | L84–92, L182–185 |
| 代谢依赖性 | 回补葡萄糖、谷氨酰胺或丙酮酸任一碳源即完全阻断死亡 | L88–92 |
| 受体轴 | TLR 配体依赖 MyD88；LPS+CS 不依赖 TNF/TNF受体；TNF+CS 依赖 TNFR | L96–108 |
| 裂解标志 | LDH、HMGB1 释放；ASC speck、NLRP3 依赖的 CASP1 活化、IL-1β/IL-18 释放 concomitant，但**炎症小体不是死亡驱动** | L88–96, L335–337 |
| NINJ1 细节 | NINJ1 对"死亡"非必需，但对 LDH/HMGB1 **释放**必需 → 用 LDH/HMGB1 作终点时需注明这一依赖性 | L128–132 |

### 1.2 空间-时间核心表型（这是定义的本质）

- 活细胞共聚焦：CellROX-Deep Red 阳性 puncta 稳定停留在质膜附近 >20 min，随后该点质膜变形、破裂，膜不通透染料入核（L211–219）。
- 线粒体追踪：媒质/CS/LPS 单独处理时，线粒体-质膜接触多为**一过性（<4 min）**；LPS+CS 出现显著长接触（部分 >20 min）；LPS+nigericin（焦亡对照）仍为短暂接触（L231–243）。
- 局部氧化损伤：4-HNE-K/H/C 在外周线粒体共定位处升高、NAC 可降低；BODIPY-C11 比值成像显示每个破裂点在破裂前脂质过氧化**渐进升高**；TEM 见质膜破损处邻近线粒体基质肿胀（L250–272）。
- 命名：mitoxyperiosis = "线粒体把 ROS 送到周边"的早期接触-氧化阶段；mitoxyperilysis = 随后的局部膜破裂与细胞裂解（L273–278）。
- 成像参数：刺激后 14 h 开始采集，帧间 10 min；tauSTED 分辨率约 100 nm 用于片足；Imaris 追踪接触时长并导出分布（L791–873, L1297）。

### 1.3 上游与执行

- **BAX/BAK1/BID**：三敲 iBMDM 完全抵抗 IIAMD 死亡与炎症小体激活，氧化应激显著降低；环孢菌素 A 与 *Ppif*（cyclophilin D）siRNA 无保护 → 排除 MPTP 途径（L278–313）。
- **GSH/ROS**：代谢组学显示 209/231 个差异代谢物下降，GSH 代谢最显著；LPS 单独反而提升 GSH（解释"有氧化应激但不死"）；外源 GSH 与 NAC 剂量依赖保护；*Keap1* 敲低无保护 → 排除 oxeiptosis（L158–204）。
- **排除其他 RCD**：z-VAD、Nec-1s、Fer-1 单用/联用均无保护；*Casp1/Casp11/Casp8/Ripk3* 四敲 ± 抑制剂无保护；*Casp9* 敲低/敲除无保护；*Gsdmd*、*Gsdmd/Gsdme/Mlkl* 三敲、*Ninj1* 敲除均不阻止死亡（L126–156）。注意作者自述局限：执行分子被激活 ≠ 该通路执行死亡，存在冗余（L570–581）。

### 1.4 mTORC2 与细胞骨架（最容易被误读的部分）

- 2050 种小分子、约 1000 条通路筛选，前 10 个保护化合物中 3 个是 mTOR 激酶抑制剂（对照：TLR4 抑制剂内部验证）；RNA-seq 显示 mTOR 是 LPS+CS 上调最显著通路之一（L318–323）。
- p-S6(S235/236)（mTORC1）与 p-AKT(S473)（mTORC2）均升高；LPS/PAM3+CS 经 MyD88、TNF+CS 经 TNFR 激活 mTOR；三敲细胞中 mTOR 激活减弱（L324–330）。
- **Rictor（mTORC2）siRNA 保护，Rptor（mTORC1）siRNA 不保护；rapamycin 100 nM 无效**（L340–345, L659–661）。人 PBMC 来源巨噬细胞（huMAC）中 Torin-1 同样保护（L338–339）。
- 机制链：mTOR 激活 → RhoA-GTP 下降 → 片足形成/回缩减少 → 线粒体无法被"推离"质膜 → 接触时长延长。Torin-1 恢复片足；cytochalasin D（5 μM）与 ARP2/3 抑制剂 CK-666 剂量依赖逆转 Torin-1 的保护（L373–423）。
- **平行性**：Torin-1 不降低 CellROX、不恢复总 GSH、不恢复 OCR；NAC 不抑制 p-S6K，但部分恢复 OCR → 单靶向一条不足以完全阻断（L355–365）。
- 体内：B16 肿瘤，瘤内 LPS + 禁食缩小肿瘤；*Rictor*−/−（非 *Rptor*−/−）抵抗；禁食+LPS 小鼠死亡率和肝损伤升高、Torin-1 降低死亡率（L481–516）。

### 1.5 数据可用性（已核实）

- RNA-seq：**GSE235046**，BMDM，media / CS / LPS / LPS+CS / LPS+CS+Torin，各 3 重复，9 h，Illumina NovaSeq 6000，GPL24247；提供 `GSE235046_Count_table.txt.gz`（1.1 Mb）与 SRA PRJNA984253。[R2]
- 代谢组：Metabolomics Workbench ST002738，Project DOI 10.21228/M8K99P。[R1]
- 代码：**原文未报告原始代码**。[R1]

---

## 2. 生信方法学：哪些能移植，哪些只是装饰

| 方法 | 在本改编中的真实用途 | 可核验出处 | 边界/失败模式 |
|---|---|---|---|
| DESeq2 / limma-voom 交互项 | 从 GSE235046 提取"协同"基因：LPS+CS − LPS − CS + media；再用 Torin-1 救援方向过滤 | DESeq2 [R3] | n=3/组，交互项检验效能低；必须报告 FDR 与效应量，不能只报 p |
| ssGSEA / GSVA | 对样本计算通路/基因集活性 | Barbie 2009 [R4]；GSVA [R5] | 样本内排序 → 跨队列比较需同平台归一化；分数不是"通路是否执行"的证明 |
| AUCell / SCENIC | 单细胞层面基因集活性；SCENIC 可推 TF 调节子 | Aibar 2017 [R6] | scRNA 掉落效应大；snRNA 缺胞质/线粒体转录本 |
| Seurat / Scanpy | 单细胞/单核整合、注释 | Hao 2021 [R7]；Wolf 2018 [R8] | 整合过度校正会抹平疾病效应 |
| WGCNA | 找与 PND 表型/评分相关的共表达模块 | Langfelder & Horvath 2008 [R9] | 模块≠因果；小样本易过拟合 |
| MSigDB hallmark / GSEA | 阴性对照通路（mTORC1、凋亡、OXPHOS、ROS、谷胱甘肽）；GSEA 富集 | Liberzon 2015 [R10]；Subramanian 2005 [R11] | **无"mTORC2"hallmark 集**，p-AKT S473 只能靠蛋白检测 |
| PROGENy | 从表达推断信号通路活性（含 PI3K 等）；用于交叉验证 | Schubert 2018 [R12] | 无 mTORC2 专属footprint；不能替代磷酸化检测 |
| DoRothEA / TF 活性 | HIF1A、NFE2L2、ATF4、FOXO、NF-κB 等下游 TF footprint | Garcia-Alonso 2019 [R13] | 推测性，需与蛋白/ChIP 印证 |
| FerrDb | 铁死亡基因集作**阴性对照**（原文 Fer-1 无效） | Zhou & Bao 2020 [R14] | 阴性对照集与本通路共享 ROS 词汇，需解释重叠 |
| CIBERSORT / 反卷积 | 血 bulk 中免疫细胞构成校正 | Newman 2015 [R15] | 参考矩阵源自肿瘤/外周血，不能代表脑组织 |
| CellChat | 小胶质-神经元配受体通讯（探索性） | Jin 2021 [R16] | 只从表达推测，不能证明通讯发生 |
| scDRS | 把派生基因集定位到具体细胞类型 | Zhang 2022 [R17] | 需足够细胞数与高质量对照 |
| CMap / LINCS | 药物重定位线索（mTOR 抑制剂、NAC 等） | Lamb 2006 [R18] | 相关性匹配，非疗效证据 |
| 两样本 MR | 辅助因果三角验证（cis-eQTL → 谵妄/认知 GWAS） | Davey Smith & Hemani 2014 [R19] | 测终生表达效应，不反映急性围术期状态；工具变量强度通常不足 |

**结论**：真正有信息增量的组合是「交互+救援签名 → 细胞类型定位 → 阴性对照 →  imaging 验证」。WGCNA/PPI/分子对接/网络药理学可以锦上添花，但**不能替代**空间表型的验证。已有一篇 2026 年预印本把该概念用到顺铂耳毒性（多数据集 scRNA + LASSO/RF + WGCNA），可作为流程参照，但其"疾病组评分下降=幸存者耗竭"的解释属于推论，未经影像验证，不应照搬。[R20]

---

## 3. 改编为 PND 研究：科学假设与 PICO

### 3.1 核心改编逻辑

| 原论文要素 | PND 中的对应物 | 可测性 | 置信度 |
|---|---|---|---|
| TLR 配体（LPS/PAM3） | 手术组织损伤 DAMPs、内毒素移位、麻醉相关 TLR4/MyD88/NF-κB 激活 | 血浆 IL-6/TNF、TLR4 通路表达；动物模型可直接给 LPS | 中（TLR4/MyD88 在 PND 模型有证据 [R21]） |
| 碳饥饿 CS | 术前禁食（NPO）、肿瘤/老年低代谢状态；ERAS 碳水负荷为反向干预 | 禁食时长、术前血糖/酮体、乳酸 | 中低（机制类比，未直接验证） |
| BMDM | 外周单核/巨噬 + 脑内小胶质细胞 | sc/snRNA 定位、IBA1、流式 | 中 |
| 受损线粒体贴质膜 >20 min | **必须在动物/细胞活体成像中直接测**；人体无法直接测 | 活细胞三色成像 + Imaris 追踪（预设阈值 >20 min） | 低（PND 中尚未被证实） |
| mTORC2 / Rictor | 海马 p-AKT(S473)；Rictor 条件敲除动物 | WB / IHC；遗传模型 | 中（PND 有 mTOR 激活与 rapamycin 保护证据，但多指向 mTORC1/自噬 [R22][R23]） |
| 肿瘤缩小 | POD 发生率 /  delayed neurocognitive recovery | DSM-5 + CAM-ICU；神经心理测评 | — |

**可证伪的主假设 H1**：在老年手术患者中，术前较长时间禁食（代谢 hit）与手术炎症叠加时，外周免疫细胞的 MPS-v0 升高，并与 POD 发生率升高相关；在小鼠中，这一关联可被 Torin-1（mTORC1/2）或术前碳水负荷削弱，而 rapamycin（mTORC1 为主）不能复制全部保护效应。
**备择解释 H0**：MPS-v0 只是"炎症强度"的替代指标，与 POD 的关联可被 IL-6/CRP 完全解释；或 snRNA 中的评分来自存活细胞选择偏倚而非真实通路激活。

### 3.2 PICO（临床观察/验证层；动物层另行映射）

- **P（人群）**：≥65 岁、择期非心脏大手术、全身麻醉、预期手术 ≥2 h；排除术前已存在谵妄、严重肝肾功能不全、近期使用 mTOR 抑制剂、无法完成认知评估者。
- **I（暴露/指标）**：MPS-v0 高分（预设按术前样本分布三分位或连续每 1 SD）；伴术前禁食 >6 h 作为代谢 hit 分层变量。
- **C（对照）**：MPS-v0 低分；并设非手术同龄对照与术前自身基线。
- **术语依据**：PND 为围术期认知改变的总称，可分为 postoperative delirium、30 天内的 delayed neurocognitive recovery 与 12 个月内的 postoperative neurocognitive disorder [R24]。
- **O（结局）**：
  - **主要终点**：术后 7 天内或出院前（以先到者为准）按 DSM-5 诊断的 postoperative delirium 发生率。
  - **次要终点**：术后 30 天 delayed neurocognitive recovery（神经心理成套测评分）；血浆 IL-1β/IL-18/IL-6、NfL、GFAP；住院时长。
  - **探索性终点**：离体巨噬细胞线粒体-质膜接触时长分布、BODIPY-C11 局部脂质过氧化。
- **Time-zero**：麻醉诱导时刻 T0；生物样本在 T0 前 24 h 内（术前）与术后 6 h / 24 h 采集；POD 自术后第 1 天起每日评估至第 7 天或出院。
- **统计假设**：H0 为 MPS-v0 与 POD 发生率无关；双侧 α=0.05。主要分析用 logistic 回归，校正年龄、性别、ASA 分级、手术类型、基线认知、禁食时长；连续暴露做受限立方样条检验非线性。样本量需在获得本地预实验 MPS 分布后计算，**本框架不填假设性的效应量和 n**。
- **伦理**：本层为观察性、使用剩余血样；仍需本单位 IRB 批准与知情同意。注意：不得把本框架当成已获批方案。

### 3.3 候选公开数据（已逐个核实 GEO 记录）

| 数据集 | 类型 | 样本 | 用途 | 局限 |
|---|---|---|---|---|
| GSE235046 | 小鼠 BMDM bulk RNA-seq，9 h | 15（5 组×3） | **构建 MPS-v0 签名** | 细胞系/原代细胞，非脑；9 h 早于裂解 |
| GSE215410 | 小鼠海马 bulk RNA-seq | 4（naïve×2、手术 d3×2） | 探索性验证 | n 极小，仅假设生成 |
| GSE163943 | 人外周血 lncRNA+mRNA 芯片 | 8（POD 4 / 对照 4） | 人源探索 | 芯片、n 极小；无禁食信息 |
| GSE291019 | 人脑组织 snRNA-seq（癫痫手术） | 18 | 细胞类型定位 | GEO 记录截至核查日未挂 PMID；脑组织来自癫痫手术，外推受限 |
| GSE95426 / GSE174410 / GSE190880 / GSE95070 / GSE115440 | 小鼠海马/PFC、miRNA/ceRNA | 待逐个核验 | 备用验证 | **未核验，不得直接引用样本量或结论** |

---

## 4. 分析流水线（设计；脚本骨架见 `pipeline/`）

```
Stage 0  输入核验与版本冻结
   ├─ 下载 GSE235046 count table + series matrix；记录 SHA256
   └─ 校验 5 组×3、基因符号版本、SRA 对应关系
Stage 1  MPS-v0 签名构建（R / DESeq2）
   ├─ 交互对比 βint = (LPS+CS) − LPS − CS + media
   ├─ 救援过滤：Torin-1 相对 LPS+CS 的方向与 βint 相反
   ├─ 阈值 |log2FC|>log2(1.5)、FDR<0.05；Up / Down 分开保留
   ├─ 小鼠→人 1:1 直系同源转换；输出 mps_v0_up.txt / down.txt
   └─ 输出 signature_report.html（含基因数、富集、与 hallmark 重叠）
Stage 2  bulk 打分与阴性对照（R / GSVA + limma）
   ├─ 每样本 score = ssGSEA(Up) − ssGSEA(Down)
   ├─ 1000 个表达匹配的随机基因集 → 校准零分布
   ├─ 对照集：apoptosis / ferroptosis / mTORC1 / OXPHOS / ROS / GSH
   └─ 差异检验以"患者/动物"为单位，报告效应量 + 95% CI + FDR
Stage 3  snRNA 细胞类型定位（Python / Scanpy）
   ├─ QC → 整合 → 注释（small GTPase / microglia / neuron / astrocyte / oligodendrocyte）
   ├─ 每细胞 AUCell(MPS-v0)；**按供体聚合**（pseudobulk 均值 + 高分细胞比例）
   ├─ 供体级检验（n=供体数，不是细胞数）→ 避免伪重复
   └─ 输出细胞类型 × 组别的热图与森林图
Stage 4  调控与药物线索（探索）
   ├─ PROGENy / DoRothEA：mTORC1、NF-κB、HIF1A、NFE2L2、ATF4 活性
   ├─ CellChat：小胶质-神经元通讯变化（仅线索）
   └─ CMap/LINCS：与 MPS-v0 方向相反的候选化合物
Stage 5  湿实验验证（判定性）
   ├─ 离体：老化 BMDM/原代小胶质 + LPS/手术 DAMP + CS；预设 >20 min 接触阈值
   ├─ 读数：CellMask + MitoView + Sytox 三色活细胞成像、BODIPY-C11 ratio、4-HNE、MitoSOX、GSH
   ├─ 干预：Torin-1 1 µM、Rictor siRNA、rapamycin 100 nM（阴性对照）、NAC、CK-666、cytochalasin D
   └─ 在体：老年鼠麻醉+手术 ± 术前禁食/碳水负荷 ± Torin-1；行为学 + 海马 p-AKT(S473)/4-HNE/IBA1
```

### 4.1 决策规则（预先设定，防止事后叙事）

- 若 Stage 2 中 MPS-v0 在 PND 组不升高，或升高可被随机基因集复现 → **停止**，不宣称该通路参与 PND。
- 若 Stage 3 的评分升高只出现在神经元而小胶质不升高 → 不解释为"巨噬细胞机制"，改为神经元内源性氧化应激假设，需重做设计。
- 若评分升高但湿实验接触时长分布与对照无差异 → 该分数只是炎症代理，不得命名为"mitoxyperilysis 活性"。
- 若 Torin-1 与 rapamycin 保护效应相同 → 支持 mTORC1/自噬解释，不支持 mTORC2 特异性。
- 所有计算结果为**预测值/相关性**；任何"参与 PND 发病"的因果表述必须由在体遗传/影像实验支撑。

---

## 5. 置信度与不确定性清单

| 断言 | 置信度 | 依据 | 推翻条件 |
|---|---|---|---|
| IIAMD 在 BMDM 中诱导独立裂解性死亡 | 高（原文多层正交证据） | 遗传敲除、药物筛选、活细胞成像、代谢组 | 独立实验室无法重复 |
| 接触时长 >20 min 是核心空间表型 | 高（原文直接测量） | 三色活细胞成像 + Imaris 追踪 | 更高质量成像显示假阳性（如膜褶皱误判） |
| mTORC2 而非 mTORC1 驱动 | 高（siRNA + rapamycin 阴性 + Rictor−/− 体内） | L340–345, L481–516 | 不同细胞类型中结论不一致 |
| PND 患者存在相同通路 | **低（未验证）** | 仅有机制类比 + 已有 TLR4/mTOR 文献 | 需Stage 5 影像证据 |
| MPS-v0 能预测 POD | **很低（尚未计算）** | 无本地数据、无结果 | 必须由前瞻队列检验 |
| 术前碳水负荷可降低风险 | **很低（假说）** | ERAS 可操作性 + CS 回补碳源逻辑 | 需随机对照或严格观察性研究 |

---

## 6. 交付物与状态

| 文件 | 内容 | 状态 |
|---|---|---|
| `docs/mitoxyperilysis-pnd-framework_v0.1.md` | 本框架 | 已完成 |
| `docs/verified-references_v0.1.md` | DOI 逐条核验台账（核验日期、来源） | 已完成 |
| `config/central_config.yaml` | 中央配置：数据集、基因集、阈值、软件版本 | 已完成 |
| `pipeline/00_verify_inputs.py` | Stage 0 输入核验（GEO 元数据 → 权威样本映射） | **已运行 PASS** |
| `pipeline/01_build_mps_signature.R` | Stage 1 签名构建 | **已运行 PASS**（up 500 / down 500） |
| `pipeline/02_prepare_bulk.py` | Stage 2a 表达矩阵准备 | **两队列均完成** |
| `pipeline/02_map_probe_symbol.R` | GPL26963 探针 → RefSeq → SYMBOL | **完成**（93.86%） |
| `pipeline/02_score_bulk_pnd.R` | Stage 2b 打分 + 零集 + hallmark 对照 | **两队列均完成** |
| `pipeline/03_fetch_tar_members.py` | Stage 3b tar Range 抽取 6 例 | 运行中 |
| `pipeline/03_prepare_singlecell.py` | Stage 3a 10x → h5ad | 待输入 |
| `pipeline/03_score_singlecell_pnd.py` | Stage 3c 供体级聚合检验 | 语法通过，未运行 |
| `pipeline/04_audit_report.py` | 审计追踪表生成 | 已运行 |
| `data/source/PMC12875127.xml` | 原文全文，作为所有机制断言的溯源底稿 | 已下载 |
| `figures/mitoxyperilysis-pnd-adaptation.svg` | 机制-改编对照图 | 已完成 |
| `docs/execution-report_v0.2.md` | 实测结果、bug 清单、决策规则判定 | 已完成 |

> 实际数字、校验和与软件版本一律以 `results/` 产物和 `docs/execution-report_v0.2.md` 为准。所有评分均为预测性代理量；GSE215410 结果与假设方向相反，按预注册规则不得作阳性解释。
