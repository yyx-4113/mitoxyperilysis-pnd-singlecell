# 执行报告 v0.2 — mitoxyperilysis → PND 干实验流水线实测结果

日期 2026-11-30｜状态：**Stage 0/1 完成；Stage 2 完成 1/2 队列；Stage 3 数据抽取中；未做任何湿实验**

> 本报告所有数值均来自本地产物文件，可逐条回溯到 `results/`。**所有评分为预测性代理量，不是膜裂解或 mTORC2 活性的测量值。**任何"该通路参与 PND"的因果表述都需要活细胞成像与在体遗传/药理实验验证。

---

## 0. 一句话结论

按**预先注册的决策规则**，目前**不能**宣称 mitoxyperilysis 参与 PND：两个 bulk 队列均不显著且方向相反——小鼠海马术后组 MPS-v0 **下降**（log2FC = −0.0517，FDR = 0.218，经验 p ≥ 0.392，n=2/组），人血 POD 组**略升**（log2FC = +0.0381，FDR = 0.772，经验 p 全为 1.0，n=4/组）。这不是阴性定论，而是**低功效、无一致方向的不支持证据**。单核队列尚在抽取，不得用本报告做阳性推断。

---

## 1. 环境实测（纠正上一版"本机缺 R"的错误陈述）

R **已安装**，只是不在 PATH。使用 `C:/Program Files/R/R-4.4.3/bin/Rscript.exe`（R 4.4.3, 2025-02-28 ucrt）：

| 包 | 实测版本 | 用途 |
|---|---|---|
| edgeR | 4.4.2 | 过滤、voom |
| limma | 3.62.2 | 线性模型、eBayes、对比 |
| GSVA | 2.0.7 | ssGSEA 打分 |
| data.table | 1.18.2.1 | 读取 |
| yaml | 2.3.12 | 配置 |
| jsonlite | 2.0.0 | 审计 JSON |
| DESeq2 / biomaRt / org.Mm.eg.db | **未安装** | 未使用；正交映射改为 uppercase symbol 启发式 |

Python 栈（实测）：3.13.14 / scanpy 1.13.0 / numpy 2.5.4 / pandas 3.1.1 / scipy 1.18.1 / PyYAML 6.0.4 / openpyxl 3.1.5 / requests 2.34.2。

Windows C locale 下 R 的 `yaml` 与 `fread()` 无法可靠处理含中文的绝对路径；`config/central_config.yaml` 的 `workspace` 因此改为 `"."`，**所有脚本必须以仓库根目录为 cwd 运行**。

---

## 2. Stage 0 — 原始数据核验（PASS）

产物：`results/stage0_verification.json`、`data/processed/GSE235046_{counts_symbol,sample_map}.tsv`

| 项 | 实测值 |
|---|---|
| count table SHA256 | `683ec07b3d81ea8cb6b834b08e071ba9ec2b89f49c61ac303029864b1a110906` |
| series matrix SHA256 | `e3c13484c4e4062d86f348072ea6560e628e8bf31f541425088a82f33173c0a5` |
| 设计 | Media 3 / CS 3 / LPS 3 / LPS+CS 3 / LPS+CS+Torin 3（与 GEO 元数据完全一致） |
| 基因 | 原始 55,665 → 按 geneSymbol 去重后 55,543（移除 122 个重复符号） |
| 库大小 | 32,572,132 – 65,285,546 |
| top biotype | protein_coding 21,900；lncRNA 10,209；processed_pseudogene 9,964 |
| 组映射来源 | series matrix `!Sample_characteristics_ch1` 的 `treatment:` 行 |

**关键发现（上一版脚本的致命 bug）**：GEO count table 的样本列名是 `2544278_YW001` 这类数字 accession，不是处理组名；表内还夹带 `geneSymbol / bioType / annotationLevel` 三列注释。原 `01_build_mps_signature.R` 用列名正则推断分组会**全部失败**，并把注释列当样本读入。现在组映射只来自 series matrix，且按列顺序严格断言。

---

## 3. Stage 1 — MPS-v0 签名构建（PASS）

产物：`results/mps_v0_{up,down}.tsv`、`signature_report.txt`、`audit_stage1.json`

| 项 | 实测值 |
|---|---|
| edgeR+voom 过滤后基因 | 15,477（仅 protein_coding，且 filterByExpr 通过） |
| 预注册阈值 | \|log2FC\| > 0.5849625007（log2 1.5）；FDR_synergy < 0.05；FDR_rescue < 0.10；救援方向相反 |
| Up 基因 | 500（**触及预设上限**，按 synergy log2FC 降序截取） |
| Down 基因 | 500（同样触及上限） |
| 代表性 Up | Gm25745 (6.12), Tmem114 (5.61), Card14 (4.80), Gm38575 (4.64), Klrc1 (4.13) |
| 代表性 Down | Sectm1a (−5.35), Slc12a5 (−5.31), 5033406O09Rik (−4.72), St6galnac5 (−4.70), Fcrla (−4.67) |
| 正交映射 | `human_symbol = toupper(mouse symbol)`，**启发式，非经 biomaRt 验证的 1:1 直系同源** |

签名是**研究者派生的假设性代理量**：原文未发表基因集或代码，且 9 h 转录组时点早于可见膜破裂。

---

## 4. Stage 2 — bulk 评分与阴性对照

### 4.1 GSE215410（小鼠海马，naïve 2 / surgery day3 2）— 已完成

产物：`results/GSE215410_{scores,diff,control_scores,audit}.tsv/json`、`results/stage2a_GSE215410_verification.json`

| 项 | 实测值 |
|---|---|
| 来源 | `GSE215410_genes.rawcount.anno.xlsx`（含 Symbol 列），SHA256 `37ab32dcc6bdd54bb6cfe619dfe2eb80506e061fbefe2572397c3b7867a8a92e` |
| 组映射 | xlsx 列 C1/C2 → naïve、P1/P2 → surgery day3，**按列顺序与 series matrix 样本标题匹配推断**（xlsx 自身未标注组名） |
| 基因数 | 31,024（Symbol 去重后）→ 29,636（去掉恒定表达基因） |
| 签名覆盖 | up 475 / down 460 |
| 零校准 | 1000 个表达十分位+大小匹配随机集，seed 20261130；up 十分位 8、down 十分位 6；未触发回退 |
| ssGSEA 分数 | naïve 0.9944 / 0.9452；surgery day3 0.9337 / 0.9025 |
| 组间差异 | log2FC **−0.0517**，t = −1.774，p = 0.2180，**FDR = 0.2180** |
| 经验 p | 0.3916 – 1.0000（相对于匹配零集） |
| MPS_z | 138 – 167，但零分布标准差极小，**该 z 值不具可解释性，以经验 p 为准** |
| Hallmark 阴性对照 | Apoptosis / mTORC1 Signaling / Oxidative Phosphorylation / ROS Pathway 四组分数在两组间几乎相同（例如 OXPHOS 2.595/2.666 vs 2.619/2.612） |

**判定**：方向与假设相反、FDR 不显著、经验 p 不极端 → 按预注册规则**停止对该队列的阳性解释**。n=2/组意味着即使真实效应存在也基本无法检出；这是"不支持"，不是"证明无效"。

### 4.2 GSE163943（人外周血，POD 4 / 对照 4）— 已完成

产物：`results/GSE163943_{scores,diff,control_scores,audit}.tsv/json`、`results/stage2a_GSE163943_verification.json`

| 项 | 实测值 |
|---|---|
| 平台 | GPL26963（Agilent Human LncRNA 8×60k）；平台表**无 SYMBOL 列**，只有 ACC（RefSeq）/ ORF |
| 探针映射 | 60,495 探针 → 56,779 映射成功（**93.86%**）→ 41,400 个唯一符号；路径 `ACC/ORF → org.Hs.eg.db REFSEQ → SYMBOL` |
| 表达值 | log2 尺度 2.32–17.99；**8 个样本中位数均为 5.04**，说明 GEO 已做分位数归一化，组间全局分布相同 |
| 签名覆盖 | up 399 / down 320 |
| ssGSEA 分数 | control 0.653 / 0.557 / 0.834 / 0.352（均值 0.599）；POD 0.805 / 0.702 / 0.586 / 0.455（均值 0.637） |
| 组间差异 | POD vs control：log2FC **+0.0381**，t = 0.304，p = **0.772**，FDR = 0.772 |
| 经验 p | 全部 = 1.000（所有样本都落在匹配零集中央） |
| 参照水平 | 显式设为 control；`diff.tsv` 现含 `tested_level / reference_level / direction_note`，避免 R 默认字母序把 POD 当参照 |

**判定**：POD 组均值略高但完全不显著，n=4/组、组内方差极大（0.35–0.83）。与 GSE215410（术后降低）方向相反 → 两个 bulk 队列**无一致信号**，不能支持假设。

---

## 5. Stage 3 — snRNA 细胞类型定位（进行中）

GSE291019 元数据已核实为 9 例 non-POD / 9 例 POD（癫痫手术脑组织，10x snRNA）。单样本矩阵只存在于 2.34 GB 的 `GSE291019_RAW.tar` 内，GEO 不提供独立文件 URL。改用 HTTP Range 按 tar header 偏移抽取 6 例：N1–N3（non-POD）/ D1–D3（POD）。

- **子集规则按 GEO 样本顺序固定，非随机抽样** → 存在选择偏倚，结果只做可行性验证，不做疾病效应结论。
- 细胞类型注释使用简化 marker panel 的 z 分数 argmax（microglia / neuron / astrocyte / oligodendrocyte / OPC / endothelial），**探索性，非参考数据集注释**。
- 统计单位仍为供体（n=3/组），细胞只用于供体内聚合。
- **当前状态：部分完成。** 8 段并行后实测约 230 KB/s（单连接仅约 40 KB/s，16/32 连接反而下降）。N1 已完整取得（29,234,326 bytes，与 tar 记录一致）；N2/N3/D1/D2/D3 仍为不完整文件；全量约 878 MB，按当前速率约需 110 分钟，超出本次执行窗口，任务已停止。**未生成任何供体级检验结果，未报告疾病效应。**
- **代码路径已在 N1 单供体上验证通过**（`results/stage3_pilot_N1_qc.json`，仅作可行性检查，**无组间比较、无生物学结论**）：5,850 细胞 → QC 后 4,817；中位基因 486/细胞；中位 MT 0.84%；MPS-v0 在 snRNA 中检出 up 401/500（**80.2%**）、down 332/500（**66.4%**）；marker 注释分布为 microglia 1,230 / neuron 1,205 / oligodendrocyte 1,160 / astrocyte 687 / OPC 292 / endothelial 243。
- **关键可行性发现**：snRNA 对签名下调集检出率仅 66.4%，显著低于上调集；这会在单核层面系统性压低 MPS-v0 的动态范围（pilot 中 sd 仅 0.037），必须在正式分析中作为技术性混杂报告，不能解读为"通路活性低"。
- 解除阻塞的条件：带宽 >2 MB/s（约 10 分钟可完成），或改用本地/镜像数据源；脚本对每个成员做字节数校验，可直接续跑。

---

## 6. 本次实际修复的代码缺陷（逐条）

| # | 缺陷 | 后果 | 修复 |
|---|---|---|---|
| 1 | `00_verify_inputs.py` 用普通 `open()` 读 `.gz` | `KeyError: Sample_title` | 改 `gzip.open` |
| 2 | series matrix 多行同名 key 被合并成 45 项 | 元数据长度断言失败 | 按 n=15 切块取 treatment 行 |
| 3 | `01` 从 count 列名正则推断分组 | 全部样本无法映射；注释列被当样本 | Stage 0 生成权威 sample map |
| 4 | `01` 设计矩阵列名为 `grpMedia` 而代码找 `groupMedia` | 对比矩阵全零，`contrasts.fit` 报 `cov.coefficients` 维度 0 | 固定因子名 `group` |
| 5 | `01` 在 `contrasts.fit` 后漏 `eBayes` | `topTable` 报 "Need to run eBayes" | 加 `eBayes(trend=TRUE)` |
| 6 | R 在 C locale 下解析中文路径失败 | YAML 解析错误 / `fread` error 123 | 配置 workspace 改 `"."` |
| 7 | `02` 把评分写成 n×1 矩阵喂给 limma | 设计矩阵维度不匹配 | 改为 1×n，行名 `MPS_v0` |
| 8 | `02` 协变量留在 meta、未并入建模帧 | 变量找不到 | 合并；并剔除每样本唯一的 ID 列 |
| 9 | `02` 零集池含恒定表达基因 | GSVA 报"基因集无匹配" | 预先去除恒定基因 |
| 10 | `02` `cut()` 丢掉 gene names | `dec[genes]` 返回 NA，零集全 NA | 补 `names(dec) <- rownames(expr)` |

修复后全部下游输出重新生成；`results/audit_ledger.json` 中的 checksum 以最新产物为准。

---

## 7. 预注册决策规则的执行

| 规则 | 当前判定 |
|---|---|
| MPS-v0 在 PND 组不升高，或可被随机基因集复现 → 停止，不宣称参与 PND | **两队列均触发**：GSE215410 方向相反（经验 p ≥ 0.392）；GSE163943 不显著（FDR 0.772，经验 p 全 1.0）→ 已停止阳性解释 |
| 升高只出现在神经元而非小胶质 → 改为神经元内源性假设 | 未评估（Stage 3 未完成） |
| 评分升高但影像接触时长无差异 → 只是炎症代理 | 未评估（无影像数据） |
| Torin-1 与 rapamycin 保护相同 → 支持 mTORC1 | 未评估（无干预数据） |

---

## 8. 下一步（按优先级）

1. 完成 Stage 3 六供体子集抽取、细胞类型定位与供体级检验；若供体数不足或注释不可靠，如实报告为不可判定。
2. ~~补 GPL26963 注释、完成 GSE163943~~ —— 已完成（映射率 93.86%，结果见 4.2）。
3. **判定性实验**：老年鼠麻醉+手术 ± 术前禁食/碳水负荷；离体 BMDM/小胶质三色活细胞成像，预先设定 >20 min 接触阈值；Torin-1 1 µM、rapamycin 100 nM（阴性对照）、Rictor siRNA、NAC、CK-666。
4. 若 Stage 2/3 全部不升高，应把课题重心从"mitoxyperilysis 参与 PND"转为"围术期炎症/代谢应激的转录组代理与 PND 关联"，并明确与原机制脱钩。

**所有上述计算结果均为预测值；在本机与湿实验完成前，不得表述为已验证机制。**
