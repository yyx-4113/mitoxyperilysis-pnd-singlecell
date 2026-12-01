# Detection-rate-matched null sets refute spurious multi-gene co-occurrence in single-cell cohorts

**Version 0.1 — first draft, 2026-12-01.** Methods Note. All numerical values below are generated from the parent project's result artifacts by `pipeline/01_build_manuscript.py`; see `docs/number-audit_v0.1.md` for the field-level trace.

**Author:** Yongxin Yang
**Affiliation:** Department of Anesthesiology, The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine, Fuzhou, Fujian 350003, China
**ORCID:** 0009-0004-9698-6552 | **Email:** 960856791@qq.com

---

## Abstract

**Background.** Multi-gene AND rules — declaring a cell positive only when it simultaneously expresses at least one gene from each of several panels — are used to claim that a signalling pathway is operational in a cell subset. Because transcript detection is monotonically related to sequencing depth, such rules can manufacture group differences whenever libraries differ in depth.

**Methods.** We re-analysed three public mouse single-cell/single-nucleus datasets (GSE267933, GSE222430, GSE279516). A four-arm rule (TLR panel AND Myd88 AND BCL2-family panel AND Rictor) was evaluated in microglia. Two controls were applied: (i) binomial thinning of core-gene counts toward a common UMI target (cells already below the target were left undiluted); and (ii) a detectability-matched null set in which, for each arm, genes were replaced by randomly drawn genes matched on per-library detection rate (200 draws; pool of 10,837 genes; top-20 detectability-matched candidates). The expected number of positive cells per library, computed from marginal detection probabilities, was used as an explicit power floor. Inference was at the animal level with exact permutation tests.

**Results.** In GSE267933 the four-arm fraction rose from 1.84% to 2.94% (ratio 1.60; complete separation of three versus three libraries). The detectability-matched null gave a median ratio of 1.569 (95% quantile 1.958); the observed value fell at the 46th percentile. After thinning to 5,000 UMI the ratio became 0.97 (permutation p=0.90). In GSE222430 the rule fired in 0/3 treated libraries and 2/3 control libraries; expected positives were 0.075 per library, and 18,473 microglia per library would be required to reach five expected positives (66-fold short). Its null median was 0.0, making the reported percentile degenerate. In GSE279516 the expected count in microglia was 0.0092 nuclei across 371 nuclei.

**Conclusions.** A multi-gene AND rule is not a valid pathway readout unless depth matching, a detectability-matched null, and an expected-count power floor agree. These are computational re-analyses of public, de-identified data; every biological interpretation remains a prediction requiring wet-lab validation. Where available, uncertainty is expressed as interval estimates, exact permutation p values with their attainable floor, and null-set quantiles.

**Keywords:** single-cell RNA sequencing; multi-gene co-occurrence; detection rate; binomial thinning; permutation test; statistical power; microglia; postoperative cognitive dysfunction

---

## 1. Introduction

Pathway claims from single-cell RNA sequencing often take the form of conjunctions: a cell is counted as "pathway-positive" only if it expresses one member of each of several gene panels. The appeal is obvious — a conjunction looks like a mechanism, not a score. The problem is equally obvious once stated: the probability of observing a transcript in a cell is a rising function of that cell's library size, and a conjunction of four independently detected panels multiplies four such probabilities. A modest depth difference between groups therefore propagates non-linearly into the conjunction count.

Here we formalise this failure mode and a two-part control. The motivating case is a four-arm rule derived from a proposed mechanism in which a Toll-like receptor, MYD88, a BCL2-family permeabilisation factor, and RICTOR must coexist in the same cell. We do not use the rule to make a biological claim; we use it as a stress test of the inference procedure.

## 2. Methods

### 2.1 Data sources

Three public datasets were re-analysed: GSE267933 (aged male C57BL/6 mice, 2.5% sevoflurane for 30 min plus laparotomy versus 50% oxygen, hippocampus harvested at 24 h, 10x 3' v2, three versus three libraries); GSE222430 (aged mice, 2% sevoflurane for 6 h versus air, no surgery, 24 h, three versus three libraries); and GSE279516 (single-nucleus hippocampus, one library only, no control group). GSE289098 was checked separately and found to share all six barcode sets with GSE267933 (Jaccard = 1.000 for every library pair), so it is not an independent replication.

### 2.2 The multi-gene AND rule

For each cell, the rule evaluates four arms: (1) at least one of the TLR-panel transcripts; (2) Myd88; (3) at least one BCL2-family permeabilisation transcript; and (4) Rictor. A cell is counted only if all four arms have at least one count. The fraction of microglia satisfying the rule is computed per library; the group summary is the mean of library fractions, never a pooled cell-level proportion. The complete decision path is shown in Figure 1.

### 2.3 Animal-level inference and the attainable p floor

With three animals per group there are C(6,3) = 20 two-sided label assignments, so the smallest attainable exact permutation p value is 0.10. No result in these data can reach p < 0.05 by construction. Confidence intervals for ratios were obtained by resampling libraries, and a metric was called "moved" only if the interval excluded 1 *and* the exact permutation p was at most the attainable floor. Interval-only signals were retained as a separate category rather than promoted to effects.

### 2.4 Control I — binomial thinning for depth matching

Each cell's core-gene counts were downsampled toward a common total-UMI target by binomial thinning, x' ~ Binomial(x, min(target/x_total, 1)), which is exact for multinomial subsampling when the cell is above the target. Targets of 3,000, 5,000 and 7,000 UMI were used; cells already below a target retained their counts rather than being excluded, so this is a partial rather than perfect depth equalisation. In GSE267933 the surgery libraries were deeper by 325 median genes and 1,159 median UMI per microglial cell, so this control is not cosmetic.

### 2.5 Control II — detectability-matched null sets

For each arm of the rule we sampled replacement genes from the expressed gene pool (detection rate above 0.5% and below 99.5% in every library) so that the arm's mean detection profile across the six libraries was matched in log space. Specifically, the 20 candidates with the smallest summed absolute log-detection distance were enumerated and as many genes as the arm contained were drawn at random, with replacement only when the arm exceeded 20 candidates; the conjunction was then recomputed. Repeating this 200 times yields a null distribution of group ratios generated by genes with the same marginal detectability but no proposed mechanistic relationship. If the observed ratio lies deep inside this null, the finding is a property of detectability, not of the module.

### 2.6 Power floor for zero counts

Let p_a be the detection probability of arm a, estimated from the pooled marginal detection rates of its member genes. Under independence the per-cell probability of the conjunction is the product of the four arm-level p_a. Multiplying by the number of microglia in that library gives the expected number of positive cells. A zero count is interpretable only when this expectation is of order several cells; otherwise zero and absence are indistinguishable. When the null distribution is also centred on zero, the percentile of the observed value is algebraically 1.0 and carries no information.

### 2.7 Cluster-purity audit

Purity must be computed from per-cell labels against cluster assignment. Computing it from the cluster consensus label makes it identically 1.000 by construction. In the GSE267933 audit the corrected median cluster purity was 0.931, with 10/27 clusters below 0.8; contamination of the microglial pseudobulk was only 1.57%, so the headline within-microglia ratios were unaffected.

### 2.8 Software and reproducibility

Analyses used Scanpy 1.13 with all stochastic steps (PCA, neighbours, harmony integration, Leiden) fixed to a single random seed; earlier unseeded runs changed microglial counts by 92 cells between repetitions, whereas 48/48 sample-by-cell-type counts matched exactly after seeding. Scripts, configurations and audit JSON files are in the parent repository.

## 3. Results

### 3.1 A fully separated signal that both controls remove

In GSE267933 the four-arm-positive counts among microglia were 22/1231, 22/1046, 23/1409, 48/1440, 41/1858, 42/1284 (control, surgery). The group means were 1.84% and 2.94%, a ratio of 1.60, with all three surgery libraries above all three controls and p=0.10, the attainable floor.

Depth matching changed the picture. At 3,000 UMI the ratio was 0.67; at 5,000 UMI it was 0.97 (p=0.90); at 7,000 UMI it was 1.27. The apparent increase is therefore a function of the depth target, not a stable biological effect.

The detectability-matched null was more decisive still. Across 200 draws from a pool of 10,837 genes, the median null ratio was 1.569 and the 95% quantile 1.958; the observed 1.60 sat at the 46th percentile. Four arbitrarily chosen but equally detectable gene sets reproduce the same "increase" (Figure 2A).

### 3.2 A zero-count comparison is not a negative result

In GSE222430 the four-arm counts were 1/243, 1/302, 0/213, 0/353, 0/284, 0/273. The per-cell probability implied by the marginals was 2.71e-04, with a mean of 278 microglia per library, giving 0.075 expected positives per library. Reaching five expected positives would require 18,473 microglia per library, a 66-fold deficit. The detectability-matched null had a median of 0.0 and a reported percentile of 100; both are degenerate because almost every null draw was zero. The absence of positives in treated libraries cannot be read as clearance of the relevant cell state (Figure 2B).

### 3.3 A large single-nucleus cohort still cannot evaluate the rule

In GSE279516, despite 371 microglia, the expected number of cells satisfying the four-arm rule was 0.0092. Zero observed cells is the only possible outcome under this design; it says nothing about whether the state exists in tissue.

### 3.4 The permutation floor constrains what "significant" can mean

With C(6,3) = 20 assignments, p = 0.10 is the lower bound. The interval-only category covered Tlr4 (p=0.20), Bid (p=0.20), where the confidence interval excluded 1 but the permutation p did not reach the floor; under the dual-gate rule these were not counted as effects. This prevents the n = 3 bootstrap interval from being mistaken for evidence.

## 4. Discussion

### 4.1 Why conjunctions are depth-sensitive

If arm a is detected with probability p_a(d) at depth d, and the four arms are approximately independent conditional on d, the conjunction probability is the product of the p_a(d). Detection probabilities rise with d and saturate; the product therefore rises faster than any single arm at low-to-moderate depth. Any group difference in median UMI is amplified by the conjunction. This is a measurement artefact, not a biological interaction, and it cannot be removed by cell-level testing because it operates within every cell.

### 4.2 What the detectability-matched null does and does not test

The null preserves each arm's marginal detection frequency across libraries while destroying any designated relationship among the arms. It therefore asks whether the observed group ratio is larger than what generic, equally detectable genes would produce. It does not test co-expression structure: a genuinely correlated module could be missed if its correlation is not required for the group difference. Conversely, it cannot rescue a module whose signal is absent. The two controls are complementary — thinning addresses depth directly, the null addresses the full pipeline including annotation and group labelling.

### 4.3 Reporting checklist

1. Report per-library counts and library depths side by side.
2. Compute group summaries at the animal or donor level, never at the cell level.
3. State the minimum attainable permutation p for the design.
4. Apply binomial thinning to a common depth and report all targets, including those that reverse the effect.
5. Run a detectability-matched null and report the observed percentile, not just a p value.
6. Compute the expected positive count per library before interpreting a zero.
7. Verify cluster purity from single-cell labels.
8. State explicitly that transcript-level conjunctions do not demonstrate protein-level pathway activity; wet-lab validation is required.

### 4.4 Limitations

The examples come from three datasets, of which GSE289098 and GSE267933 are the same six libraries under two accessions; one dataset is glia-enriched and its cell proportions cannot be read as in vivo abundance. All datasets use a single time point (24 h). The detectability-matched null is a computational prediction framework and does not validate any biological mechanism. Confidence intervals with three libraries per group are unstable; the exact permutation floor, not the interval alone, governs claims. Because cells already below a thinning target were left undiluted, depth matching is partial; the detectability-matched null is therefore the primary control, and thinning is its complement. No wet-lab validation was performed.

## Figure legends

**Figure 1. Decision path for a multi-gene AND rule.** Step 1: in GSE267933 the four-arm fraction rose from 1.84% to 2.94% (ratio 1.60; three versus three fully separated; exact p=0.10, the attainable floor). Step 2: binomial thinning to 5,000 UMI gave ratio 0.97 (p=0.90). Step 3: 200 detectability-matched null draws (pool 10,837 genes, top 20) gave median 1.569 and q95 1.958; the observed ratio sat at the 46th percentile. Step 4: GSE222430 expected 0.075 positives per library and would need 18,473 microglia per library (66-fold short). Verdict: all three controls must agree before a pathway claim, and transcript conjunctions require wet-lab validation.

**Figure 2. Detectability-matched null distributions.** (A) GSE267933: 200 defined null draws; the observed ratio 1.60 (red) falls at the 46th percentile, close to the null median 1.569 (dashed) and inside q95 1.958 (dotted). (B) GSE222430: 146/200 draws were undefined and 32 were exactly zero, so the reported percentile 100 for an observed value of 0 is an algebraic triviality, not evidence of specificity. The expected count of 0.075 positives per library governs this comparison.

## 5. Data, code and ethics

All source data are public and de-identified (GEO accessions above). This is a re-analysis; no institutional review board approval was obtained or required for the computational work. The scripts and result artifacts are archived in the parent project repository. Any prospective animal or human work designed from these findings requires separate ethical approval.

## References

1. Wang Y, Lu J, Carisey AF, et al. Innate immune and metabolic signals induce mitochondria-dependent membrane lysis via mitoxyperiosis. *Cell*. 2025;188(25):7155-7174.e25. doi:10.1016/j.cell.2025.11.002
2. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol*. 2018;19:15. doi:10.1186/s13059-017-1382-0
3. Zhang MJ, Hou K, Dey KK, et al. Polygenic enrichment distinguishes disease associations of individual cells in single-cell RNA-seq data. *Nat Genet*. 2022;54:1574-1582. doi:10.1038/s41588-022-01167-z
4. GEO GSE267933. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267933 (PMID 39540334)
5. GEO GSE222430. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222430
6. GEO GSE279516. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279516 (PMID 42486944)
7. GEO GSE289098. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289098 (PMID 41176600)

---

*Draft status: v0.1. Numerical trace in `docs/number-audit_v0.1.md`; consistency gate in `pipeline/02_gate_manuscript.py`.*
