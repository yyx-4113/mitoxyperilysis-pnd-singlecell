# Detection-rate-matched null sets expose depth-driven artefacts in multi-gene AND readouts from small single-cell cohorts

**Version 0.2 — revised after external review, 2026-12-01.** Methods Note. All numerical values below are generated from the parent project's result artifacts by `pipeline/01_build_manuscript.py`; see `docs/number-audit_v0.2.md` for the field-level trace and `docs/peer-review-round1_v0.2.md` for the review–revision record.

**Author:** Yongxin Yang
**Affiliation:** Department of Anesthesiology, The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine, Fuzhou, Fujian 350003, China
**ORCID:** https://orcid.org/0009-0004-9698-6552 | **Email:** 960856791@qq.com
**Corresponding author:** Yongxin Yang

---

## Abstract

**Background.** Multi-gene AND rules — a cell is positive only if it expresses one gene from each of several panels — are used as pathway readouts in single-cell RNA sequencing. Detection rises with sequencing depth, so such a conjunction can manufacture group differences whenever libraries differ in depth.

**Methods.** We re-analysed three public mouse single-cell/single-nucleus datasets (GSE267933, GSE222430, GSE279516) in which an investigator-derived four-arm conjunction (TLR panel AND Myd88 AND BCL2-family panel AND Rictor) had been applied to microglia. Three diagnostics were used: (i) Bernoulli thinning of core-gene counts toward a common UMI target; (ii) a detectability-matched null set in which each arm was replaced by genes matched on per-library detection rate (200 draws; pool of 10,837 genes; top-20 candidates); and (iii) an independence-based expected-positive count used as a power diagnostic for interpreting zeros. Inference was library-level, with exact permutation tests.

**Results.** In GSE267933 the four-arm fraction rose from 1.84% to 2.94% (ratio 1.60; complete separation of three versus three libraries). The detectability-matched null gave a median ratio of 1.569 and a 95% quantile of 1.958; the observed value had an upper-tail probability of 0.46 (54th conventional percentile), i.e. unremarkable. Bernoulli thinning to 5,000 UMI gave 0.97 (permutation p=0.90). In GSE222430 the rule fired in 0/3 treated and 2/3 control libraries; the independence-based expectation was 0.075 positives per library, so 18,473 microglia per library would be needed for five expected positives (66-fold short). Its null was degenerate (median 0.0, upper-tail probability 1.0), making its percentile uninformative. In GSE279516 the expected count was 0.0092 across 371 nuclei.

**Conclusions.** A multi-gene AND readout is not interpretable unless depth sensitivity, a detectability-matched null, and an expected-count diagnostic are reported together. These are computational re-analyses of public, de-identified data. They bear on the validity of one computational readout, not on whether any pathway — including mitoxyperilysis — is active in postoperative cognitive dysfunction; every biological interpretation remains a prediction requiring wet-lab validation. Uncertainty is expressed as interval estimates, exact permutation p values with their attainable floor, and null-set quantiles.

**Keywords:** single-cell RNA sequencing; multi-gene co-occurrence; detection rate; Bernoulli thinning; permutation test; statistical power; microglia

---

## 1. Introduction

Pathway claims from single-cell RNA sequencing often take the form of conjunctions: a cell is counted as "pathway-positive" only if it expresses one member of each of several gene panels. The appeal is that a conjunction looks like a mechanism rather than a score. The problem is equally obvious once stated: the probability of observing a transcript in a cell rises with that cell's library size, and a conjunction of four detected panels multiplies four such probabilities. A modest depth difference between groups therefore propagates non-linearly into the conjunction count, as recognised in the sequencing-depth literature (Zhang et al., 2020).

Here we formalise this failure mode and a three-part diagnostic framework. The motivating case is an investigator-derived four-arm conjunction assembled from a TLR panel, Myd88, a BCL2-family panel and Rictor. **We do not use the rule to make a biological claim**; we use it as a stress test of the inference procedure. The rule is an operational proxy and is not a defined readout of any published mechanism: for example, the source work on mitoxyperilysis defines its phenotype by sustained mitochondria–plasma-membrane contact and local lipid peroxidation, neither of which is measured by a transcript conjunction. We deliberately keep the biological narrative at arm's length throughout.

## 2. Methods

### 2.1 Data sources and inference unit

Three public datasets were re-analysed: GSE267933 (aged male C57BL/6 mice, 2.5% sevoflurane for 30 min plus laparotomy versus 50% oxygen, hippocampus harvested at 24 h, 10x 3' v2, three versus three libraries); GSE222430 (aged mice, 2% sevoflurane for 6 h versus air, no surgery, 24 h, three versus three libraries); and GSE279516 (single-nucleus hippocampus, one library, no control group). GSE289098 was checked separately and shares all six barcode sets with GSE267933 (Jaccard = 1.000 for every library pair), so it is not an independent replication and the effective design remains three versus three libraries.

The inference unit is the **library**, not the animal: the artifacts contain library/sample identifiers but no donor or animal ID, so a one-library–one-animal equivalence cannot be verified from the deposited data. All inference is therefore library-level; group summaries are means of library fractions and no cell-level pooling is used. Because GSE267933 is a glia-enriched preparation (neurons are a small minority of captured cells), within-microglia fractions describe the captured cell population, not in-vivo abundance. Only two effective independent designs are represented, and all are murine, single-time-point (24 h) and anaesthesia/surgery-related; generalisation beyond this setting was not tested.

### 2.2 The multi-gene AND rule

For each cell, the rule evaluates four arms: (1) at least one TLR-panel transcript (Tlr2/Tlr4/Tlr7); (2) Myd88; (3) at least one BCL2-family permeabilisation transcript (Bax/Bak1/Bid); and (4) Rictor. A cell is counted only if all four arms have at least one count. This panel is an investigator-derived operational conjunction, not a definition of any signalling pathway: it omits, among others, Ninj1 and the metabolic and imaging readouts used to define mitoxyperilysis. The fraction of microglia satisfying the rule is computed per library; the group summary is the mean of library fractions, never a pooled cell-level proportion. The complete decision path is shown in Figure 1.

### 2.3 Library-level inference and the attainable p floor

With three libraries per group there are C(6,3) = 20 two-sided label assignments, so the smallest attainable exact permutation p value is 0.10. No result in these data can reach p < 0.05 by construction; the two-sided test is used because the direction of any difference was not pre-specified. Exact permutation tests were preferred over asymptotic tests because the attainable resolution is coarse. Confidence intervals for ratios were obtained by resampling libraries. A metric was labelled "separation-and-CI concordant" only if the interval excluded 1 *and* the exact permutation p was at most the attainable floor; this label is a descriptive consistency check, **not** a significance claim, since p=0.10 exceeds the conventional 0.05 threshold. "Interval-only" comparisons were retained as a separate category and were not promoted to effects. No positive finding in this study survives the permutation threshold, so no multiplicity correction is applied; any future use of the p≤0.10 rule as a discovery criterion would require explicit false-discovery control across the 10 core transcripts and two arms.

### 2.4 Diagnostic I — Bernoulli thinning toward a common depth

Core-gene counts were thinned toward a common total-UMI target using x' ~ Binomial(x, min(target/x_total, 1)), with targets of 3,000, 5,000 and 7,000 UMI. This is **Bernoulli thinning of the four core-gene counts**, not fixed-total multinomial subsampling: the retained count per gene has the correct downsampling expectation, but the cell's core-gene total remains random, and cells already below a target were left undiluted rather than excluded. It is therefore a partial depth compression, not a perfect depth match; residual depth differences after thinning were not quantified and this diagnostic cannot by itself establish that depth explains an observation. In GSE267933 the surgery libraries were deeper by 325 median genes and 1,159 median UMI per microglial cell (means of per-library medians), so the compression is not cosmetic.

### 2.5 Diagnostic II — detectability-matched null sets

For each arm we sampled replacement genes from the expressed gene pool (detection rate above 0.5% and below 99.5% in every library) so that the arm's mean detection profile across the libraries was matched in log space. Specifically, the 20 candidates with the smallest summed absolute log-detection distance were enumerated and as many genes as the arm contained were drawn at random without replacement (no arm exceeded 20 candidates, so replacement never occurred). Repeating this 200 times yields a null distribution of group ratios from genes with the same marginal detectability but no designated relationship. Two limits matter. First, single-gene arms (Myd88, Rictor) can draw from only 20 candidates, so the 200 nominal draws contain just 20 distinct gene sets for Myd88 and 20 for Rictor: the effective independent sample is far below 200. Second, the procedure preserves marginal detection but not co-expression structure or the depth slope of individual genes. A value deep inside this null therefore argues against **specificity of the observed ratio to the chosen gene panel**, not against the existence of a correlated module or a biological state.

### 2.6 Diagnostic III — independence-based expected-positive count

Let p_a be the detection probability of arm a, estimated from pooled marginal detection rates of its member genes. Under independence the per-cell conjunction probability is the product of the four p_a; multiplying by microglia count gives an expected number of positive cells. This quantity is **not a guaranteed lower bound**: with positively associated arms the true joint probability exceeds the product, and with negatively associated arms it is lower. The direction is dataset-dependent — in GSE222430 the observed-to-independent ratios in the two libraries with any positives were 15.2 and 12.2 (above independence), whereas in GSE267933 the independence-based expectation (~4.10%) exceeded the observed 1.84–2.94% (below independence). The product is therefore reported as a scale check under an explicit, untested assumption, not as a formal power floor. A zero count is interpretable only when the expectation is of order several cells; otherwise zero and absence are indistinguishable. When the null is also centred on zero, the upper-tail probability is 1.0 and carries no information.

### 2.7 Cluster-purity audit

Purity was computed from per-cell labels against cluster assignment; computing it from the cluster consensus label makes it identically 1.000 by construction. In GSE267933 the corrected median cluster purity was 0.931 (minimum 0.312), with 10/27 clusters below 0.8. Contamination of the microglia pseudobulk was 1.57%. This low contamination does **not** establish that within-microglia ratios are unaffected: purity is a label-consistency metric, and a small number of contaminating cells with much higher target-gene detectability could contribute disproportionately to positive counts. No sensitivity analysis excluding low-purity clusters or using single-cell labels was performed; this is a limitation of the present work.

### 2.8 Software and reproducibility

Analyses used Scanpy 1.13.0 with PCA, neighbour search, harmony integration and Leiden clustering fixed to rng=0; unseeded runs previously changed microglial counts by 92 cells between repetitions, whereas 48/48 sample-by-cell-type counts matched exactly after seeding. Thinning, null sampling and bootstrap use separate fixed seeds (20261201–20261204). Bitwise determinism was verified for GSE267933 (48/48 sample-by-cell-type counts) and GSE222430 (54/54 counts); GSE279516 was not re-run for determinism. Scripts, configurations and audit JSON files are versioned in the project repository (see §5).

## 3. Results

### 3.1 A separated ranking that the diagnostics do not support

In GSE267933 the four-arm-positive counts among microglia were 22/1231, 22/1046, 23/1409, 48/1440, 41/1858, 42/1284 (control, surgery). The library means were 1.84% and 2.94%, a ratio of 1.60, with all three surgery libraries above all three controls and p=0.10, the attainable floor. This is the strongest ranking achievable at n=3 versus 3 and is reported descriptively, not as statistical significance.

Bernoulli thinning changed the picture. At 3,000 UMI the ratio was 0.67; at 5,000 UMI it was 0.97 (p=0.90); at 7,000 UMI it was 1.27. The target-dependence shows the ranking is not stable under depth compression, but — because compression is partial — it does not by itself prove depth as the sole cause.

The detectability-matched null was more decisive. Across 200 draws from a pool of 10,837 genes, the median null ratio was 1.569 and the 95% quantile 1.958. The observed 1.60 had upper-tail probability 0.46 and sat at the 54th conventional percentile — close to the null centre, with no evidence of specificity to the chosen gene set (Figure 2A). Both quantities were computed from the unrounded observed ratio (1.595399); rounding to 1.60 before comparison shifts the percentile by at most one rank. Given the limited effective independence of single-gene arms (§2.5), this conclusion is about panel specificity, not about module biology.

### 3.2 A zero-count comparison is not a negative result

In GSE222430 the four-arm counts were 1/243, 1/302, 0/213, 0/353, 0/284, 0/273. The independence-based per-cell probability was 2.71e-04, with a mean of 278 microglia per library, giving 0.075 expected positives per library. Reaching five expected positives would require 18,473 microglia per library, a 66-fold deficit. These figures hold only under independence (§2.6). The detectability-matched null had a median of 0.0 and upper-tail probability 1.0; with 146/200 draws undefined and 32 exactly zero, it is degenerate and its percentile is uninformative. The absence of positives in treated libraries cannot be read as clearance of the relevant cell state (Figure 2B).

### 3.3 A large single-nucleus cohort still cannot evaluate the rule

In GSE279516, despite 371 microglia, the independence-based expected count was 0.0092. Zero observed cells is the only plausible outcome under this design; it says nothing about whether the state exists in tissue.

### 3.4 What the permutation floor permits

With C(6,3) = 20 assignments, p = 0.10 is the lower bound and no two-sided result can reach 0.05. The separation-and-CI-concordant category was empty; the interval-only category covered Tlr4 [anaesthesia ci_only (p=0.20); surgery flat (p=0.30)]; Bid [anaesthesia ci_only (p=0.20); surgery ci_only (p=0.30)], where the interval excluded 1 but the permutation p did not reach the floor. These were not counted as effects. This prevents a n=3 bootstrap interval from being mistaken for evidence.

### 3.5 Validation path

Because transcript conjunctions do not demonstrate protein-level pathway activity, any biological claim built on this readout requires a separate, pre-specified validation. A minimal path is: (i) an in-vitro system in aged or stressed primary microglia/BMDM with a defined stimulus and a positive-control condition; (ii) live-cell imaging with a membrane marker, a mitochondrial marker and a cell-death dye to test the defining morphology (sustained mitochondria–plasma-membrane contact) rather than transcript co-occurrence; (iii) lipid-peroxidation readouts (e.g. BODIPY-C11 ratio or 4-HNE) and, if an mTORC2 arm is claimed, phospho-AKT(S473) by immunoblot or immunohistochemistry; (iv) genetic or pharmacological perturbation of the proposed arms with an appropriate negative control; and (v) pre-specified effect sizes and animal-level replication. None of these experiments was performed here, and the present manuscript makes no claim that would depend on them.

## 4. Discussion

### 4.1 Why conjunctions are depth-sensitive

If arm a is detected with probability p_a(d) at depth d, the conjunction probability is approximately the product of the p_a(d) when arms are independent conditional on d. Detection probabilities rise with d and saturate, so the product rises faster than any single arm at low-to-moderate depth. Any group difference in depth is amplified by the conjunction. This is a measurement artefact within each cell and cannot be removed by cell-level testing. Where arms are correlated, the product may under- or over-state the joint probability, which is why §2.6 treats it as a scale check rather than a floor.

### 4.2 What the detectability-matched null does and does not test

The null preserves each arm's marginal detection frequency across libraries while destroying any designated relationship among arms. It asks whether the observed group ratio is larger than what generic, equally detectable genes produce. It does not test co-expression structure: a genuinely correlated module could be missed if its correlation is not required for the group difference, and a module absent from the data cannot be rescued. The null is the primary specificity diagnostic here because thinning is only partial; it addresses the full pipeline including annotation and group labelling, but it is not a test of biological mechanism.

### 4.3 Reporting checklist

1. Report per-library counts and library depths side by side.
2. Summarise at the library/animal/donor level, never at the cell level; state the actual inference unit.
3. State the minimum attainable permutation p for the design and do not call a value above it significant.
4. Apply depth compression and report all targets, including those that reverse the ranking; state whether low-depth cells were excluded.
5. Run a detectability-matched null and report both the upper-tail probability and the conventional percentile, with the number of distinct gene sets.
6. Compute an independence-based expected count before interpreting a zero, and state that the assumption's direction is unverified.
7. Verify cluster purity from single-cell labels and report the distribution, not only the median.
8. State explicitly that transcript-level conjunctions do not demonstrate protein-level pathway activity.

### 4.4 Limitations

The three datasets reduce to two effective independent designs (GSE289098 duplicates GSE267933); one is glia-enriched and its cell proportions cannot be read as in-vivo abundance; all are murine, single-time-point and anaesthesia/surgery-related. Inference is library-level because animal IDs are unavailable, and n=3 per group precludes significance at 0.05. The null is a computational prediction framework and does not validate any biological mechanism. Confidence intervals with three libraries per group are unstable. Depth compression is partial and residual depth after thinning was not quantified; single-gene arms have only 20–20 distinct gene sets; the independence assumption is direction-undetermined; the purity audit did not exclude low-purity clusters. No multiplicity correction was needed because there are no positive permutation findings, and no wet-lab validation was performed. These results do not bear on whether mitoxyperilysis or any pathway is active in postoperative cognitive dysfunction.

## Figure legends

**Figure 1. Decision path for a multi-gene AND readout.** Step 1: in GSE267933 the four-arm fraction rose from 1.84% to 2.94% (ratio 1.60; three versus three separated; exact p=0.10, the attainable floor). Step 2: Bernoulli thinning to 5,000 UMI gave 0.97 (p=0.90). Step 3: 200 detectability-matched draws (pool 10,837 genes, top 20) gave median 1.569 and q95 1.958; the observed upper-tail probability was 0.46. Step 4: GSE222430 expected 0.075 positives per library and would need 18,473 microglia per library (66-fold short). Verdict: the three diagnostics must be jointly reported before a conjunction is read as a pathway readout, and transcript conjunctions require wet-lab validation.

**Figure 2. Detectability-matched null distributions.** (A) GSE267933: 200 defined null draws; the observed ratio 1.60 (red) has upper-tail probability 0.46 and sits at the 54th conventional percentile, close to the null median 1.569 (dashed) and inside q95 1.958 (dotted). (B) GSE222430: 146/200 draws were undefined and 32 were exactly zero (54 defined), so the upper-tail probability of 1.0 for an observed value of 0 is an algebraic triviality, not evidence of specificity. The expected count of 0.075 positives per library governs this comparison.

## 5. Data, code and ethics

All source data are public and de-identified (GEO accessions above); original animal studies were conducted under the ethics approvals recorded in the corresponding GEO entries and publications. This is a computational re-analysis; no institutional review board approval was obtained or required for the present work, and any prospective animal or human work designed from these findings requires separate ethical approval.

All code, configurations, manuscript source and audit JSON/TSV artifacts are versioned at https://github.com/yyx-4113/mitoxyperilysis-pnd-singlecell, release tag `v0.2.0`. Raw GEO matrices are not redistributed — they are large and remain under the submitters' terms — and are re-downloaded from the accessions above as documented in the repository README. Per-file SHA-256 checksums for every derived artifact and figure are recorded in `MANIFEST.sha256` at the repository root, regenerated by `tools/make_manifest.py`. Manuscript numbers are traceable through `direction-02-methods/docs/number-audit_v0.2.md`, with machine-readable expected values and their expected occurrence counts in `direction-02-methods/results/methods_manuscript_manifest.json`. The repository is public; the tag cited here is the one that contains this manuscript text.

## References

1. Wang Y, Lu J, Carisey AF, et al. Innate immune and metabolic signals induce mitochondria-dependent membrane lysis via mitoxyperiosis. *Cell*. 2025;188(25):7155-7174.e25. doi:10.1016/j.cell.2025.11.002
2. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol*. 2018;19:15. doi:10.1186/s13059-017-1382-0
3. Zhang MJ, Hou K, Dey KK, et al. Polygenic enrichment distinguishes disease associations of individual cells in single-cell RNA-seq data. *Nat Genet*. 2022;54:1574-1582. doi:10.1038/s41588-022-01167-z
4. Zhang MJ, Ntranos V, Tse D. Determining sequencing depth in a single-cell RNA-seq experiment. *Nat Commun*. 2020;11:774. doi:10.1038/s41467-020-14482-y
5. Good PI. *Permutation, Parametric and Bootstrap Tests of Hypotheses*. 3rd ed. Springer; 2005. doi:10.1007/b138696
6. GEO GSE267933. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267933 (PMID 39540334)
7. GEO GSE222430. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222430 (no associated publication identified)
8. GEO GSE279516. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279516 (PMID 42486944)
9. GEO GSE289098. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289098 (PMID 41176600)

---

*Revised status: v0.2. Numerical trace in `docs/number-audit_v0.2.md`; peer-review record in `docs/peer-review-round1_v0.2.md`; consistency gate in `pipeline/02_gate_manuscript.py`.*
