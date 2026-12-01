# 线粒体氧化裂解（mitoxyperilysis）→ 围术期神经认知障碍（PND）

> 本文件是中文工作日志（逐阶段记录，保留原文不改）。英文公开版说明、复现命令与数据可用性见 [`README.md`](README.md)。



**状态 v0.9（2026-12-01）：Stage 0/1 完成；Stage 2 两个 bulk 队列均不支持阳性结论；Stage 3 人血 snRNA 判定"检测层不可测定"；Stage 4 反卷积失败、改用标志打分仍无法归因；Stage 5 小鼠单核归因完成（感受端归到小胶质）；Stage 6 找到唯一含对照的小鼠 PND 海马单细胞数据集 GSE267933，「变多 / 变强 / 变状态」三轴全为受控阴性；Stage 6b 确认 GSE289098 与 GSE267933 为同一批六份文库，不是独立验证；Stage 7 用 GSE222430（七氟烷单独暴露 vs 空气）把「麻醉」与「手术炎症」拆开，核心模块仍然平坦，且两个臂里没有任何核心基因通过 CI + 精确置换的双重门槛。**

## 一句话

把 Wang & Kanneganti (*Cell* 2025) 的「先天免疫 + 代谢破坏 → 线粒体贴质膜 >20 min → 局部氧化损伤 → 膜裂解（mTORC2 许可）」机制，转译为「术前禁食 × 手术炎症 → PND」假设；已用原始 GSE235046 派生 MPS-v0 签名，并在小鼠海马队列检验——**该队列不升高（FDR 0.218），不能宣称通路参与 PND**。小鼠单核数据进一步显示：**海马中唯一以可用密度同时携带感受端（TLR4/TLR7 为神经元的 86/83 倍）与透化端（BAX/BAK1/BID 2.7–6.8 倍）的细胞类型是小胶质，RICTOR 则各类型均一**；但这只是细胞归因，不是 PND 效应。

**v0.8 结论（含对照小鼠单细胞，GSE267933，3 vs 3）**：微胶质内 10 个核心转录本 CPM 全部平坦（9/10 的 95% CI 含 1，p≥0.30）；微胶质占比 44.9%→52.2%（ratio 1.16，p=0.30），实质归一后 1.09、对少突比 1.18，**不能判定扩增**；DAM 比例反而下降（5.60%→3.69%）。唯一完全分离的「四臂可执行细胞」（1.84%→2.94%，p=0.10 下限）被两个对照否掉：深度匹配到 5,000 UMI 后 ratio 0.97（p=0.90），检出率匹配零集（n=200）中位数 1.569、观测 1.595 落在第 46 百分位。详见 `docs/mouse-pnd-singlecell-controls_v0.8.md`。

**v0.9 结论（麻醉单独臂，GSE222430，3 vs 3）**：麻醉单独暴露不推动该模块。微胶质占比 3.26%→3.35%（ratio 1.03，p=0.80），实质归一 1.02；微胶质内 10 个核心转录本 8/10 的 CI 覆盖 1、p 全 ≥0.20；DAM 3.33%→3.10%。四臂可执行细胞在七氟烷组全为 0，但每库仅 278 个微胶质、期望阳性 0.075 个/库，需 18,473 个才够 5 个期望（**差 66 倍，零不等于阴性**）。跨臂合成：0/10 基因在麻醉臂移动、0/10 在手术臂移动、8/10 两臂全平。另发现 Fos 在 8/8 种细胞类型升高而 Jun 仅 1/8（库级应激因子），故核心模块的平坦不能被解释为技术性抹平。详见 `docs/mouse-pnd-anaesthesia-arm_v0.9.md`。

## 运行前提

R **已安装但不在 PATH**：使用 `/c/Program Files/R/R-4.4.3/bin/Rscript.exe`。
**所有脚本必须以仓库根目录为 cwd 运行**（配置里 `workspace: "."`，避开 Windows C locale 下 R 对中文路径的解析失败）。

## 文件地图

| 路径 | 内容 | 状态 |
|---|---|---|
| `docs/mitoxyperilysis-pnd-framework_v0.1.md` | 机制拆解、方法学边界、PICO、流水线、置信度清单 | 完成（设计文档） |
| `docs/verified-references_v0.1.md` | 逐条核验的 DOI/GEO 台账（含 9 个被纠错的错误 DOI） | 完成 |
| `docs/execution-report_v0.2.md` | **实测结果、bug 修复清单、决策规则执行、阻塞项** | 完成 |
| `config/central_config.yaml` | 中央配置（相对工作区路径、阈值、版本） | 完成 |
| `data/source/PMC12875127.xml` | *Cell* 原文全文 XML，机制断言溯源底稿 | 已下载 |
| `data/raw/GSE235046_*` | 发现队列 count table + series matrix | 已下载、已核验 |
| `pipeline/00_verify_inputs.py` | Stage 0：解析 GEO 元数据，生成权威样本映射 | **已运行 PASS** |
| `pipeline/01_build_mps_signature.R` | Stage 1：交互 + Torin-1 救援双过滤构建 MPS-v0 | **已运行 PASS**（up 500 / down 500） |
| `pipeline/02_prepare_bulk.py` | Stage 2a：GEO 表达矩阵 → expr/meta TSV | **两队列均已运行** |
| `pipeline/02_map_probe_symbol.R` | GPL26963 探针 → RefSeq → SYMBOL（org.Hs.eg.db） | **已运行**（映射率 93.86%） |
| `pipeline/02_score_bulk_pnd.R` | Stage 2b：ssGSEA + 1000 匹配零集 + hallmark 对照 | **两队列均已运行** |
| `pipeline/05_parallel_fetch.py` | 8 段并行 Range 下载（单连接限速约 40 KB/s 时用） | 已用于平台注释下载 |
| `pipeline/03_fetch_tar_members.py` | Stage 3b：HTTP Range 从 2.34 GB tar 抽取 6 例 | **部分完成**：N1 完整，其余 5 例不完整（约需再 110 分钟） |
| `pipeline/03_pilot_check.py` | Stage 3 代码路径验证（单供体 N1） | **已运行**：签名检出 up 80.2% / down 66.4% |
| `pipeline/03_prepare_singlecell.py` | Stage 3a：10x → h5ad + 探索性细胞类型注释 | 待输入 |
| `pipeline/03_score_singlecell_pnd.py` | Stage 3c：供体级聚合与检验（防伪重复） | 语法通过，未运行 |
| `pipeline/04_audit_report.py` | SHA256 / 软件版本审计表 | 已运行 |
| `pipeline/06b_build_reference_mouse.py` | Stage 4a：GSE60361 小鼠参考谱（绝对表达打分、线性 pseudobulk） | 已运行 |
| `pipeline/08_deconvolve.py` | Stage 4b：NNLS 反卷积（含阈值敏感性、log 拟合） | **判定失败，不采用** |
| `pipeline/09_prepare_gse339068.py` / `10_pnd_scoring.py` | Stage 4c：GSE339068 标志打分与归因 | 已运行，归因不可判定 |
| `pipeline/11_gse279516_sc.py` | Stage 5a：GSE279516 单核聚类、注释、归因、剥离审计 | **已运行**（14,734 核 / 25 簇） |
| `pipeline/12_gse279516_robustness.py` | Stage 5b：六项审计（注释双验证、双尺子剥离、分辨率、深度、功效、bootstrap） | **已运行，23/25 通过** |
| `pipeline/13_figure_gse279516.py` | Stage 5c：UMAP + 点图 + 倍数森林图 | 已运行 |
| `pipeline/15_gse267933_sc.py` | Stage 6a：GSE267933（3 对照 / 3 手术）注释、组成、微胶质 CPM、四臂可执行细胞 | **已运行**（17,036 细胞 / 27 簇） |
| `pipeline/15b_verify_duplicate_deposit.py` | Stage 6b：GSE289098 与 GSE267933 是否同一批文库（barcode 集合比对） | **已运行：6/6 完全相同** |
| `pipeline/16_gse267933_sensitivity.py` | Stage 6c：深度匹配稀释 + 检出率匹配零集（200 次）+ 深度差检验 | **已运行** |
| `pipeline/17_figure_gse267933.py` | Stage 6d：UMAP / 组成 / CPM 森林 / 零集四面板图 | 已运行 |
| `pipeline/18_gate_gse267933.py` | Stage 6e：v0.8 文档与产物逐项断言 | **66/66 通过** |
| `pipeline/15c_purity_correction.py` | Stage 6-errata：GSE267933 真实簇纯度更正（原纯度列恒为 1.000） | 已运行 |
| `pipeline/19_gse222430_sc.py` | Stage 7a：GSE222430（空气 vs 2% 七氟烷 6 h）注释、组成、双口径微胶质 CPM、四臂功效、库级 IEG 审计 | **已运行**（50,249 细胞 / 35 簇） |
| `pipeline/19b_verify_independence.py` | Stage 7a-bis：GSE222430 与 GSE267933 是否同一批文库 | **已运行：独立**（Jaccard 0.0013） |
| `pipeline/20_gse222430_sensitivity.py` | Stage 7b：深度匹配 + 检出率零集（200 次）；判为退化 | 已运行 |
| `pipeline/21_crossarm_decomposition.py` | Stage 7c：麻醉 vs 手术炎症跨臂拆解（双重门槛） | 已运行 |
| `pipeline/22_figure_crossarm.py` | Stage 7d：三面板跨臂图 | 已运行 |
| `pipeline/23_doc_gse222430.py` | Stage 7e：从产物生成 v0.9 文档（无手抄数字） | 已运行 |
| `pipeline/24_gate_gse222430.py` | Stage 7f：v0.9 文档与产物逐项断言 | **65/65 通过** |
| `docs/mouse-pnd-singlecell-controls_v0.8.md` | 含对照小鼠单细胞：三轴结果、四臂信号的两个对照、混杂清单、可写/不可写 | 完成 |
| `docs/mouse-pnd-anaesthesia-arm_v0.9.md` | 麻醉单独臂 + 跨臂拆解：可排除效应范围、四臂功效、库级 IEG、纯度 bug 更正 | 完成（**由 `23_doc_gse222430.py` 从产物生成**） |
| `results/` | 全部阶段产物与审计 JSON | 见各 `docs/*_v0.*.md` |

## 复现顺序

```bash
cd <仓库根目录>
python pipeline/00_verify_inputs.py config/central_config.yaml
"/c/Program Files/R/R-4.4.3/bin/Rscript.exe" pipeline/01_build_mps_signature.R config/central_config.yaml
python pipeline/02_prepare_bulk.py config/central_config.yaml GSE215410
"/c/Program Files/R/R-4.4.3/bin/Rscript.exe" pipeline/02_score_bulk_pnd.R \
  data/processed/GSE215410_expr.tsv data/processed/GSE215410_meta.tsv \
  results/mps_v0_up.tsv results/mps_v0_down.tsv GSE215410 results \
  data/raw/MSigDB_Hallmark_2020_Enrichr.gmt
python pipeline/04_audit_report.py config/central_config.yaml results \
  data/raw/GSE235046_Count_table.txt.gz data/raw/GSE235046_series_matrix.txt.gz
```

## 硬性注意事项

1. **MPS-v0 是派生代理量，不是经验证标志物。** 原文未发表基因集，也没有原始代码。
2. 分数**不能**证明线粒体-质膜接触时长、膜破裂或 mTORC2 激活；这些只能靠活细胞成像 / p-AKT(S473) / Rictor 遗传模型。
3. **rapamycin 陷阱**：原论文 rapamycin 无效、Rictor 必需；PND 文献中 rapamycin 的保护作用多归因 mTORC1/自噬。
4. **伪重复**：单细胞/单核数据必须以供体或动物为统计单位。
5. **snRNA 陷阱**：snRNA 对胞质/线粒体转录本检出低，不能据此推断线粒体功能障碍。
6. **符号启发式**：human_symbol 是 mouse symbol 的大写形式，未经 1:1 直系同源验证；跨物种解释受限。
7. 所有计算结果为预测值；任何「参与 PND 发病」的因果结论必须经湿实验验证。
8. GSE215410 的组映射由 xlsx 列顺序 + series matrix 样本标题推断，非文件内显式标注。
9. 本仓库不含临床研究批件；PICO 仅为设计草案，实施前需 IRB 批准。
10. **GSE279516 只有 1 个 GSM 且仅存 PND 一侧**，结构上不可能做组间比较；任何"PND 后上调/增多"的表述对该数据集都是错的。
11. **"0 个细胞同时具备四臂"不是阴性结论**：独立期望值为 0.009 个核（小胶质），检验无功效，属检测下限。
12. 核内 CPM 与 bulk 全细胞 CPM **不可直接比大小**；两者分母含义不同，且各细胞类型 RNA 含量不同。
13. 剥离倍数必须注明尺子：按 UMI 份额本库为 3,788×，按检出比例为 9.2×，两者差 400 倍，不可混用。

## Stage 5 复现（小鼠单核归因）

```bash
curl -C - -o data/raw/GSE279516/GSE279516_RAW.tar \
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE279nnn/GSE279516/suppl/GSE279516_RAW.tar
# 校验：41,451,520 bytes；MD5 d16d41fb323a890cb68c605132f7a45f
tar -xf data/raw/GSE279516/GSE279516_RAW.tar -C data/raw/GSE279516/
python pipeline/11_gse279516_sc.py          config/central_config.yaml --resolution 1.0
python pipeline/12_gse279516_robustness.py  config/central_config.yaml
python pipeline/13_figure_gse279516.py      config/central_config.yaml
```
