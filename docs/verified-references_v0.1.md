# 核验过的引用台账 v0.1

核验日期：2026-11-30。核验方式：Crossref REST `api.crossref.org/works/<DOI>`、Europe PMC REST、NCBI GEO 条目页、 publisher/CRAN 引文页。**凡凭记忆写出的 DOI 一律先查后写；本次核验中作废了 9 个错误 DOI**（SSGSEA 误写 10.1038/ng.309、Seurat 误写 10.1016/j.cell.2021.04.007、PROGENy 误写 10.1038/s41467-018-06563-9、DoRothEA 误写 10.1038/s41588-018-0312-8、FerrDb 误写 10.1093/nar/gkaa946、MR 误写 10.1093/ije/dyu038、PND 命名误写 10.1016/j.bja.2017.10.021、NCCD 误写 10.1038/cdd.2018.36、MSigDB 误写 10.1093/bioinformatics/btv566）——均以核验后的正确 DOI 列在下方。

## 一手文献

| ID | 引用 | DOI / 入口 | 核验来源 |
|---|---|---|---|
| R1 | Wang Y, Lu J, Carisey AF, et al. Innate immune and metabolic signals induce mitochondria-dependent membrane lysis via mitoxyperiosis. *Cell*. 2025;188(25):7155–7174.e25. | 10.1016/j.cell.2025.11.002 | Crossref + Europe PMC (PMID 41317732, PMCID PMC12875127)；全文 XML 本地存档 |
| R2 | GEO GSE235046: Innate immune and metabolic signaling retain damaged mitochondria at cell membranes for mitoxyperilysis. | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235046 | GEO 条目页；15 samples, GPL24247, PRJNA984253 |
| — | Metabolomics Workbench ST002738 | 10.21228/M8K99P | R1 全文 Data and code availability |

## 生信方法 / 数据库

| ID | 引用 | DOI | 核验来源 |
|---|---|---|---|
| R3 | Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol*. 2014;15:550. | 10.1186/s13059-014-0550-8 | Crossref |
| R4 | Barbie DA, Tamayo P, Boehm JS, et al. Systematic RNA interference reveals that oncogenic KRAS-driven cancers require TBK1. *Nature*. 2009;462:108–112（ssGSEA 来源）. | 10.1038/nature08460 | Crossref |
| R5 | Hänzelmann S, Castelo R, Guinney J. GSVA: gene set variation analysis for microarray and RNA-Seq data. *BMC Bioinformatics*. 2013;14:7. | 10.1186/1471-2105-14-7 | Crossref |
| R6 | Aibar S, González-Blas CB, Moerman T, et al. SCENIC: single-cell regulatory network inference and clustering. *Nat Methods*. 2017;14:1083–1086. | 10.1038/nmeth.4463 | Crossref |
| R7 | Hao Y, Hao S, Andersen-Nissen E, et al. Integrated analysis of multimodal single-cell data. *Cell*. 2021;184:3573–3587.e29. | 10.1016/j.cell.2021.04.048 | CRAN Seurat citation 页 + NSTL |
| R8 | Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol*. 2018;19:15. | 10.1186/s13059-017-1382-0 | Crossref |
| R9 | Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. *BMC Bioinformatics*. 2008;9:559. | 10.1186/1471-2105-9-559 | Crossref |
| R10 | Liberzon A, Birger C, Thorvaldsdóttir H, et al. The Molecular Signatures Database Hallmark Gene Set Collection. *Cell Syst*. 2015;1:417–425. | 10.1016/j.cels.2015.12.004 | Crossref |
| R11 | Subramanian A, Tamayo P, Mootha VK, et al. Gene set enrichment analysis. *PNAS*. 2005;102:15545–15550. | 10.1073/pnas.0506580102 | Crossref（作为 R10 参考列出） |
| R12 | Schubert M, Klinger B, Klünemann M, et al. Perturbation-response genes reveal signaling footprints in cancer gene expression. *Nat Commun*. 2018;9:20（PROGENy）. | 10.1038/s41467-017-02391-6 | Nature PDF + Bioconductor progeny 页 |
| R13 | Garcia-Alonso L, Holland CH, Ibrahim MM, Turei D, Saez-Rodriguez J. Benchmark and integration of resources for the estimation of human transcription factor activities. *Genome Res*. 2019;29:1363–1375（DoRothEA）. | 10.1101/gr.240663.118 | Genome Research 页 + Bioconductor dorothea 页 |
| R14 | Zhou N, Bao J. FerrDb: a manually curated resource for regulators and markers of ferroptosis… *Database*. 2020:baaa021. | 10.1093/database/baaa021 | NSTL + PMC7100629 + bio.tools |
| R15 | Newman AM, Liu CL, Green MR, et al. Robust enumeration of cell subsets from tissue expression profiles. *Nat Methods*. 2015;12:453–457. | 10.1038/nmeth.3337 | Crossref |
| R16 | Jin S, Guerrero-Juarez CF, Zhang L, et al. Inference and analysis of cell-cell communication using CellChat. *Nat Commun*. 2021;12:1088. | 10.1038/s41467-021-21246-9 | Crossref |
| R17 | Zhang MJ, Hou K, Dey KK, et al. Polygenic enrichment distinguishes disease associations of individual cells in single-cell RNA-seq data. *Nat Genet*. 2022;54:1574–1582. | 10.1038/s41588-022-01167-z | Crossref |
| R18 | Lamb J, Crawford ED, Peck D, et al. The Connectivity Map. *Science*. 2006;313:1929–1935. | 10.1126/science.1132939 | Crossref |
| R19 | Davey Smith G, Hemani G. Mendelian randomization: genetic anchors for causal inference in epidemiological studies. *Hum Mol Genet*. 2014;23:R89–R98. | 10.1093/hmg/ddu328 | Crossref |
| R24 | Evered L, Silbert B, Knopman DS, et al. Recommendations for the Nomenclature of Cognitive Change Associated with Anaesthesia and Surgery—2018. *Br J Anaesth*. 2018;121:872–879. | 10.1016/j.bja.2017.11.087 | UCSF 预印本 PDF 页眉 DOI；同文同步发表于 *Anesthesiology*（10.1097/ALN.0000000000002334） |
| R25 | Zhang MJ, Ntranos V, Tse D. Determining sequencing depth in a single-cell RNA-seq experiment. *Nat Commun*. 2020;11:774. | 10.1038/s41467-020-14482-y | Crossref REST（2026-12-01）：题名/作者/卷 11 一致 |
| R26 | Good PI. *Permutation, Parametric and Bootstrap Tests of Hypotheses*. 3rd ed. Springer; 2005. | 10.1007/b138696 | Crossref REST（2026-12-01）：题名/出版年 2005、Springer Series in Statistics 一致 |

## PND 机制旁证

| ID | 引用 | DOI | 核验来源 |
|---|---|---|---|
| R21 | Yao Y, Lin D, Chen Y, et al. Fluoxetine alleviates POCD by attenuating TLR4/MyD88/NF-κB signaling in aged mice. 2023. | 10.1007/s00011-023-01738-8 | 检索结果页（PMID 37188940） |
| R22 | Gao S, Zhang S, Zhou H, et al. Role of mTOR-regulated autophagy in synaptic plasticity… induced by anesthesia/surgery in aged mice. *Front Aging Neurosci*. 2021;13:628541. | 10.3389/fnagi.2021.628541 | PubMed 页（PMID 33935683） |
| R23 | Jiang Y, Zhou Y, Ma H, et al. Autophagy dysfunction and mTOR hyperactivation… in aged C57BL/6J mice. *Neurochem Res*. 2020;45. | 10.1007/s11064-019-02918-x | PubMed 页（PMID 31865521） |
| — | Yuan H, Wu G, Zhai X, et al. Melatonin and rapamycin attenuate isoflurane-induced cognitive impairment… *Front Aging Neurosci*. 2019;11:314. | 10.3389/fnagi.2019.00314 | PubMed/PMC6877689 |

## 公开数据条目（PND 侧）

| 数据集 | 核验结论 | 入口 |
|---|---|---|
| GSE235046 | 小鼠 BMDM bulk RNA-seq，15 samples，5 组×3，9 h，含 count table | GEO 条目页 |
| GSE215410 | 小鼠海马 bulk RNA-seq，4 samples（naïve 2 / surgery d3 2） | GEO 条目页 |
| GSE163943 | 人外周血 lncRNA+mRNA 芯片，4 POD vs 4 对照，Agilent GPL26963 | GEO 条目页 |
| GSE291019 | 人脑组织 snRNA-seq，18 samples，POD/non-POD，癫痫手术来源；GEO 尚未挂 PMID | GEO 条目页 |
| GSE95426, GSE174410, GSE190880, GSE95070, GSE115440 | **仅见二手文献提及，尚未逐条核验**，不得引用其样本量/结论 | 待办 |

### 方法学稿件新增数据条目（2026-12-01 补登，来源：GEO 条目页 + 项目产物交叉核对）

| 数据集 | 核验结论 | 入口 |
|---|---|---|
| GSE267933 | 18 月龄雄性 C57BL/6 海马单细胞 10x 3' v2；手术 3 vs 对照 3；PMID 39540334；与 GSE289098 六库 barcode 集合完全相同（Jaccard=1.000） | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267933 |
| GSE222430 | 老龄小鼠海马单细胞；七氟烷 6 h vs 空气、无手术；3 vs 3；未检索到关联发表，稿件标注 "no associated publication identified" | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222430 |
| GSE279516 | 单核海马 snRNA-seq，单库无对照；PMID 42486944 | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279516 |
| GSE289098 | 仅整合矩阵无 GSM；六组 barcode 后缀与 GSE267933 完全对应；PMID 41176600 | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289098 |

## 非同行评议材料（仅作方法参照，不作为证据）

| ID | 内容 | 入口 | 警示 |
|---|---|---|---|
| R20 | Single-Cell Multi-Dataset Integration Reveals Mitoxyperilysis As A Conserved Temporal-Spatial Cell Death Mechanism In Cisplatin-Induced Ototoxicity（2026 预印本） | https://langtaosha.org.cn/lts/en/preprint/view/206 | 未同行评议；其"评分下降=幸存者耗竭"解释无影像验证，勿照搬 |
| — | Wen CY, Wu MY, Tsai AP, Yong SB, Li CJ. Mitoxyperilysis: Rethinking oxidative stress as a spatially constrained lethal signal. *Int J Biol Sci*. 2026;22(8):4139–4143. | 10.7150/ijbs.130535 (PMID 42088416) | 评论文章，非原始数据 |
