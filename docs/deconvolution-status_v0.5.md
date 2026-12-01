# 反卷积方案进展与阻塞判定

版本 v0.5｜日期 2026-11-30｜作者 Yongxin Yang
产物：`results/reference_signature_cpm.tsv`、`results/reference_markers.tsv`、`results/reference_pseudobulk_per_donor_cpm.tsv`、`results/deconvolution_validation.json`、`results/_selftest_deconv.tsv`
脚本：`06_build_reference.py`、`07_validate_deconvolution.py`、`08_deconvolve.py`

---

## 1. 已完成：参考谱 + 引擎 + 误差边界

### 1.1 参考谱

GSE291019（Homo sapiens，脑），供体 N1/N2/N3，共 23,892 核。

- 5 个细胞类型：OPC / astrocyte / microglia / neuron / oligodendrocyte
- 选择规则：CPM_自身 ≥ 20 且 ≥ 2× 其它细胞类型最大值，每类取前 300
- **1,491 个签名基因 × 5 类**
- endothelial 仅 1 个供体出现、pericyte 未检出，按"≥2 供体"规则剔除

### 1.2 留一供体交叉验证 + 偏倚压力测试

对每个留出供体，用另外两个供体建签名，再用留出供体自身剖面按 Dirichlet 比例合成 200 个混合样本，NNLS 反卷积后与真值比较。σ 为加在目标侧的逐基因对数正态扰动，用来模拟核内/胞质剥离这类乘性偏倚。

| 留出供体 | 签名基因 | σ=0 | σ=0.25 | σ=0.5 | σ=1.0 |
|---|---|---|---|---|---|
| N1 | 1,200 | r=0.99, TVD 0.17 | 0.97 | 0.91 | **0.74** |
| N2 | 1,500 | r=0.92, TVD 0.25 | 0.88 | 0.74 | **0.57** |
| N3 | 1,200 | r=0.98, TVD 0.29 | 0.96 | 0.91 | **0.77** |

预注册判定规则："σ=0 平均 r ≥ 0.80 且 σ=1.0 平均 r ≥ 0.60 才算可用"。
实测 **σ=0：0.964（通过）；σ=1.0：0.695（勉强通过）**。

**关键结论：参考谱跨供体迁移很好，但对逐基因乘性偏倚非常敏感。** σ=1.0 时 TVD 达 0.44，即比例估计平均偏差接近一半。

### 1.3 引擎

`08_deconvolve.py`：NNLS + 每样本诊断（r²、中位相对残差、签名条件数）。自测：已知比例 0.10/0.25/0.30/0.15/0.20 的合成样本恢复为 0.105/0.193/0.324/0.209/0.170，r²=0.960，条件数 2.6。

---

## 2. 阻塞：目标数据不存在

方案要求"人脑 POD 的 bulk 全组织转录组"。用 NCBI 官方接口（esearch/esummary on gds）穷举检索后确认：

| 检索词 | 命中 | 性质 |
|---|---|---|
| postoperative delirium + gse | GSE330869（血，甲基化）、GSE252572（血/免疫）、GSE242736（CSF 蛋白组）、GSE190880（小鼠 circRNA）、GSE163943（血，芯片） | **无脑组织 bulk** |
| postoperative cognitive dysfunction + gse | GSE334921、GSE276942、GSE215410、GSE178995、GSE147277、GSE113738、GSE95070 | 全为**小鼠** |
| perioperative neurocognitive + gse | GSE337348（人血）、GSE279516、GSE339068、GSE216016、GSE234493（狨猴）、GSE199318（**纯化星形胶质细胞**）、GSE165798、GSE139220（大鼠）、GSE115440 | 无人类脑 bulk |
| delirium + Homo sapiens + brain | 无结果 | — |

人类 POD 的脑组织数据**只有** GSE291019 这一套 snRNA（且 2026 年 J Mol Neurosci, DOI 10.1007/s12031-026-02568-z 已用它与 GSE129308 做过整合）。

**因此"人 snRNA 参考 → 人脑 bulk"这条路没有目标可反卷积。** 这不是方法问题，是数据可用性问题。

---

## 3. 为什么不能退而求其次

| 退路 | 为什么不行 |
|---|---|
| 用人参考谱反卷积**人外周血**（GSE163943） | 参照细胞类型完全不在血里；反卷积会强行分配出"神经元比例" |
| 用人参考谱反卷积**小鼠海马 bulk**（GSE215410） | 叠加两层未校准偏倚：物种间表达量差异 + 核内剥离。σ 压力测试显示 σ=1.0 时 r=0.70、TVD 0.44，两层叠加后不可解释 |
| 用 GSE199318 | 样本是**纯化星形胶质细胞**，不是全组织；反卷积无意义 |
| 用 GSE276942 | 设计最优（16 月龄、海马、con 4 / 24h 3 / 3d 3 / 7d 3 / 1m 4），但 series matrix 仅 4 KB，无表达值，只有 SRA 原始数据 |

---

## 4. 三条可执行路径

| 路径 | 需要什么 | 命题变成什么 | 代价 |
|---|---|---|---|
| **A. 小鼠全细胞参考 → 小鼠 PND 海马 bulk** | 一个小鼠脑全细胞 scRNA 参考 + GSE216016（n=3/3，有 fpkm）或 GSE276942（需 SRA） | "小鼠 PND 海马中小胶质比例与通路机器表达的关系" | 下载 100–300 MB；物种与compartment 都一致，**方法上最干净** |
| **B. 人 snRNA 参考 → 人脑 AD/衰老 bulk** | ROSMAP/MSBB 等（多为 Synapse 门控，需申请） | "通路机器是否随认知下降/胶质增生变化"——**不再是 PND** | 数据申请周期数周；与 2026 年那篇整合文重叠 |
| **C. 不做反卷积** | 无 | 转湿实验（路线 C） | 无额外数据成本 |

**我的判断：A 最可行且方法最干净；B 会丢掉 PND 命题；C 是唯一能撑机制主张的。**

若走 A，正确做法不是把人的签名往小鼠上套，而是建**小鼠全细胞**参考（同物种、同 compartment，同时消掉物种偏倚与核偏倚两层问题）。

---

## 5. 复算命令

```bash
python pipeline/06_build_reference.py config/central_config.yaml N1,N2,N3
python pipeline/07_validate_deconvolution.py config/central_config.yaml
python pipeline/08_deconvolve.py --sig results/reference_signature_cpm.tsv \
    --bulk <bulk_expr.tsv> --out results/deconv_<name>.tsv [--case-fold]
```
