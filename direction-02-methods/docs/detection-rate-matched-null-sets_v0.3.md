# Depth artefacts in multi-gene conjunction readouts: a calibrated three-part diagnostic for single-cell cohorts

**Version 0.3 — revised after a second external review round, 2026-12-02. Research article.** All numerical values below are generated from result artifacts by `pipeline/01_build_manuscript.py`; see `docs/number-audit_v0.3.md` for the field-level trace, `docs/peer-review-round3_v0.2.md` for the review–revision record.

**Author:** Yongxin Yang
**Affiliation:** Department of Anesthesiology, The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine, Fuzhou, Fujian 350003, China
**ORCID:** https://orcid.org/0009-0004-9698-6552 | **Email:** 960856791@qq.com
**Corresponding author:** Yongxin Yang

---

## Abstract

**Background.** Pathway claims from single-cell RNA sequencing often take the form of a conjunction: a cell counts as positive only if it expresses one transcript from each of several panels. Because detection rises with sequencing depth, a four-arm conjunction multiplies four depth-dependent probabilities and can manufacture a group difference from a modest depth imbalance. We re-analysed three public mouse datasets (GSE267933, GSE222430, GSE279516) in which an investigator-derived four-arm rule (TLR panel AND Myd88 AND BCL2-family panel AND Rictor) had been applied to microglia, using library-level inference and exact permutation tests, and we calibrated the diagnostics against synthetic data with known ground truth.

**Results.** In GSE267933 the four-arm fraction rose from 1.84% to 2.94% (ratio 1.60; three versus three libraries separated; exact p=0.10, the attainable floor). Bernoulli thinning to 5,000 UMI gave 0.97 (p=0.90). The detectability-matched null (200 draws; pool 10,837 genes; top 20) gave a median ratio of 1.569 and a 95% quantile of 1.958; the observed value had an upper-tail probability of 0.46, i.e. unremarkable. The same cells carried 1.25 times the UMI of their negative neighbours within the same library, and 66% of them rested on a single BCL-family transcript. In GSE222430 the rule fired in 0/3 treated and 2/3 control libraries while the exact-union independence expectation was 0.064 positives per library, so 21,708 microglia per library would be needed for five expected positives (a 78-fold deficit); its null was degenerate. In GSE279516 the expected count was 0.0092 across 371 nuclei. In simulation the matched null called specificity in 0.06 of depth-free and 0.06 of depth-only datasets, but in 0.96 of datasets with a true enrichment, and thinning returned the depth-only ratio from 1.34 to 1.00.

**Conclusions.** A conjunction readout is interpretable only when depth sensitivity, a detectability-matched null and an expected-count diagnostic are reported together, and the trio has known operating characteristics. These are computational re-analyses of public, de-identified data. They bear on the validity of one computational readout, not on whether any pathway — including mitoxyperiosis — is active in postoperative cognitive dysfunction; every biological interpretation remains a prediction requiring wet-lab validation.

**Keywords:** single-cell RNA sequencing; multi-gene co-occurrence; detection rate; Bernoulli thinning; permutation test; statistical power; calibration

---

## Background

Pathway claims from single-cell RNA sequencing often take the form of conjunctions: a cell is counted as "pathway-positive" only if it expresses one member of each of several gene panels. The appeal is that a conjunction looks like a mechanism rather than a score. The problem is equally obvious once stated: the probability of observing a transcript in a cell rises with that cell's library size, and a conjunction of four detected panels multiplies four such probabilities. A modest depth difference between groups therefore propagates non-linearly into the conjunction count, as recognised in the sequencing-depth literature (Zhang et al., 2020).

Here we formalise this failure mode and a three-part diagnostic framework. The motivating case is an investigator-derived four-arm conjunction assembled from a TLR panel, Myd88, a BCL2-family panel and Rictor. **We do not use the rule to make a biological claim**; we use it as a stress test of the inference procedure. The rule is an operational proxy and is not a defined readout of any published mechanism: for example, the source work on mitoxyperiosis defines its phenotype by sustained mitochondria–plasma-membrane contact and local lipid peroxidation, neither of which is measured by a transcript conjunction. We deliberately keep the biological narrative at arm's length throughout.

Two questions are left open by existing practice. The first is whether a given conjunction is specific to its gene panel, or whether equally detectable genes would show the same group contrast. The second is whether the three controls that are usually applied in isolation — depth downsampling, matched null sets, and a power calculation for zero counts — actually behave as intended when the answer is known. This paper addresses both, and adds a third strand that neither addresses: what kind of cell the rule is selecting.

## Methods

### 2.1 Data sources and inference unit

Three public datasets were re-analysed: GSE267933 (aged male C57BL/6 mice, 2.5% sevoflurane for 30 min plus laparotomy versus 50% oxygen, hippocampus harvested at 24 h, 10x 3' v2, three versus three libraries); GSE222430 (aged mice, 2% sevoflurane for 6 h versus air, no surgery, 24 h, three versus three libraries); and GSE279516 (single-nucleus hippocampus, one library, no control group). GSE289098 was checked separately and shares all six barcode sets with GSE267933 (Jaccard = 1.000 for every library pair), so it is not an independent replication and the effective design remains three versus three libraries.

The inference unit is the **library**, not the animal: the artifacts contain library/sample identifiers but no donor or animal ID, so a one-library–one-animal equivalence cannot be verified from the deposited data. All inference is therefore library-level; group summaries are means of library fractions and no cell-level pooling is used for the ratio. Cell-level pooling is used only for the marginal detection rates that define the independence expectation, and for the descriptive audit in §3.5, and in both cases the cell-level quantity is reported alongside the library-level one. Because GSE267933 is a glia-enriched preparation (neurons are a small minority of captured cells), within-microglia fractions describe the captured cell population, not in-vivo abundance. Only two effective independent designs are represented, and all are murine, single-time-point (24 h) and anaesthesia/surgery-related; generalisation beyond this setting was not tested.

### 2.2 The multi-gene AND rule

For each cell, the rule evaluates four arms: (1) at least one TLR-panel transcript (Tlr2/Tlr4/Tlr7); (2) Myd88; (3) at least one BCL2-family permeabilisation transcript (Bax/Bak1/Bid); and (4) Rictor. A cell is counted only if all four arms have at least one count. This panel is an investigator-derived operational conjunction, not a definition of any signalling pathway: it omits, among others, Ninj1 and the metabolic and imaging readouts used to define mitoxyperiosis. The fraction of microglia satisfying the rule is computed per library; the group summary is the mean of library fractions, never a pooled cell-level proportion. The complete decision path is shown in Figure 1.

### 2.3 Library-level inference and the attainable p floor

With three libraries per group there are C(6,3) = 20 two-sided label assignments, so the smallest attainable exact permutation p value is 0.10. No result in these data can reach p < 0.05 by construction; the two-sided test is used because the direction of any difference was not pre-specified. Exact permutation tests were preferred over asymptotic tests because the attainable resolution is coarse. Confidence intervals for ratios were obtained by resampling libraries. A metric was labelled "separation-and-CI concordant" only if the interval excluded 1 *and* the exact permutation p was at most the attainable floor; this label is a descriptive consistency check, **not** a significance claim, since p=0.10 exceeds the conventional 0.05 threshold. "Interval-only" comparisons were retained as a separate category and were not promoted to effects. No positive finding in this study survives the permutation threshold, so no multiplicity correction is applied; any future use of the p≤0.10 rule as a discovery criterion would require explicit false-discovery control across the core transcripts and the two arms.

### 2.4 Diagnostic I — Bernoulli thinning toward a common depth

Core-gene counts were thinned toward a common total-UMI target using x' ~ Binomial(x, min(target/x_total, 1)), with targets of 3,000, 5,000 and 7,000 UMI. This is **Bernoulli thinning of the four core-gene counts**, not fixed-total multinomial subsampling: the retained count per gene has the correct downsampling expectation, but the cell's core-gene total remains random, and cells already below a target were left undiluted rather than excluded. It is therefore a partial depth compression, not a perfect depth match; residual depth differences after thinning were not quantified and this diagnostic cannot by itself establish that depth explains an observation.

The depth imbalance that motivates the diagnostic is real but not itself statistically resolvable at this sample size. In GSE267933 the surgery libraries were deeper by 325 median genes and 1,159 median UMI per microglial cell (means of per-library medians), with exact permutation p=0.10 for genes and p=0.20 for UMI across three versus three libraries. The compression is therefore not cosmetic, but neither is the group difference in depth demonstrable at conventional thresholds. This is precisely why the argument in §3.1 does not rest on the depth comparison: it rests on the detectability-matched null, which requires no group-level depth difference to be significant, and on the simulation in §2.9, where depth is set by construction.

### 2.5 Diagnostic II — detectability-matched null sets

For each arm we sampled replacement genes from the expressed gene pool (detection rate above 0.5% and below 99.5% in every library) so that the arm's mean detection profile across the libraries was matched in log space. Specifically, the 20 candidates with the smallest summed absolute log-detection distance were enumerated and as many genes as the arm contained were drawn at random without replacement (no arm exceeded 20 candidates, so replacement never occurred). Repeating this 200 times yields a null distribution of group ratios from genes with the same marginal detectability but no designated relationship.

The effective resolution of this null is limited in a way that the nominal draw count does not convey. The two single-gene arms (Myd88, Rictor) can each draw from only 20 candidates, so the 200 draws contain 20 distinct gene sets for Myd88 and 20 for Rictor, and they occupy 152 of the 400 possible pairings of those two arms: the draws nearly saturate a coarse grid rather than sampling 200 independent configurations. The three-gene arms supply most of the variation, and all 200 joint four-arm combinations are distinct, so the null is not degenerate; but its quantiles should be read as the 95th percentile of a 20-by-20 grid rather than of 200 independent draws.

The procedure preserves marginal detection but not co-expression structure, nor the depth slope of individual genes, and it does not restrict the pool to genes whose detection is stable across groups. A gene that is genuinely group-regulated is eligible for the pool, so part of the null width reflects real biology rather than pure sampling noise; this makes the null a conservative comparator for specificity, not a pure null. A value deep inside this null therefore argues against **specificity of the observed ratio to the chosen gene panel**, not against the existence of a correlated module or a biological state.

### 2.6 Diagnostic III — exact-union expected-positive count

Let p_a be the detection probability of arm a. For the two multi-gene arms this is a union — the probability that at least one member is detected — not the sum of the member genes' detection rates: P(∪A_i) ≤ ΣP(A_i), with equality only when the members are mutually exclusive, which TLR2/TLR4/TLR7 and Bax/Bak1/Bid are not in microglia. The expectation was therefore computed from the empirical arm indicator in the same cells used for the observed count, so that p_a = mean of the arm indicator over cells, and the per-cell conjunction probability under independence is the product of the four p_a.

The sum-based alternative, which an earlier version of this analysis used, inflates the product substantially and can invert a reported direction. Pooled over all microglia in GSE267933, the sum convention gives 4.10% against 1.88% for the union, a 2.18-fold inflation; in GSE222430 it gives 2.71e-04 against 2.30e-04. Because the arms are positively co-expressed, the union is far smaller than the sum of its parts. The choice matters: under the sum convention the expectation in GSE267933 appeared to exceed the observed four-arm rate, whereas under the union the observed mean rate of 2.39% against 1.88% gives a ratio of 1.27, i.e. the observed rate exceeds independence rather than falling below it. The product is therefore not a guaranteed bound in either direction: with positively associated arms the true joint probability exceeds it, with negatively associated arms it falls below. Both datasets here show the positive direction, so the shortfall computed below is an upper bound on the power deficit; the qualitative conclusion is unaffected because the deficit remains nearly two orders of magnitude.

A zero count is interpretable only when the expectation is of order several cells; otherwise zero and absence are indistinguishable. When the null is also centred on zero, the upper-tail probability is 1.0 and carries no information.

### 2.7 Cluster-purity audit

Purity was computed from per-cell labels against cluster assignment; computing it from the cluster consensus label makes it identically 1.000 by construction. In GSE267933 the corrected median cluster purity was 0.931 (minimum 0.312), with 10/27 clusters below 0.8. Contamination of the microglia pseudobulk was 1.57%. This low contamination does **not** establish that within-microglia ratios are unaffected: purity is a label-consistency metric, and a small number of contaminating cells with much higher target-gene detectability could contribute disproportionately to positive counts. No sensitivity analysis excluding low-purity clusters was performed; this is a limitation of the present work. The cell-level audit in §3.5 partially addresses the concern from the other direction, by asking what the positives look like rather than what the negatives contain.

### 2.8 Software and reproducibility

Analyses used Scanpy 1.13.0 with PCA, neighbour search, harmony integration and Leiden clustering fixed to rng=0; unseeded runs previously changed microglial counts by 92 cells between repetitions, whereas 48/48 sample-by-cell-type counts matched exactly after seeding. Thinning, null sampling and bootstrap use separate fixed seeds (20261201–20261204); the simulation in §2.9 uses a further fixed seed per scenario. Bitwise determinism was verified for GSE267933 (48/48 sample-by-cell-type counts) and GSE222430 (54/54 counts); GSE279516 was not re-run for determinism.

The three diagnostics were re-derived from the raw count matrices by an independent script (`pipeline/08_verify_independence_marginals.py`) rather than by reading the pipeline's own intermediate objects. That script reproduces the per-library microglial counts and the observed four-arm counts exactly (all six libraries), which is the check that the recomputation is on the same cells; it is the only route by which the union-based values in §2.6 were obtained. Scripts, configurations and audit JSON files are versioned in the project repository (see Declarations).

### 2.9 Operating characteristics on synthetic data

The three diagnostics are usually evaluated on the one dataset at hand, which cannot show what they do when the answer is unknown. We therefore generated synthetic data with four ground truths and applied the identical diagnostics: (A0) no depth difference and no enrichment; (A) a depth difference only; (B) a real enrichment of the panel in the treated group at equal depth; and (C) both. Each scenario comprised 100 synthetic datasets of six libraries, with 200 null draws per dataset, using the same matched-null construction as §2.5.

The generator fixes basal per-gene detection to the microglial range implied by the real data, so that the four arm unions multiply to about 1–2%, the observed four-arm fraction. Counts are Poisson with a log-normal cell size factor, a library depth multiplier, and an enrichment fold applied to the arm genes of treated libraries only; detection is counts > 0, so depth and enrichment act through the same channel as in real data. The depth multiplier in scenarios A and C is 1.17, matching the 16.8% median-UMI difference observed in GSE267933. Full parameters are written to `results/simulation_calibration.json`. This is a calibration harness, not a generative model of these datasets, and its absolute ratios are not directly comparable to the observed ones; what transfers is the behaviour of the diagnostics.

## Results

### 3.1 A separated ranking that the diagnostics do not support

In GSE267933 the four-arm-positive counts among microglia were 22/1231, 22/1046, 23/1409, 48/1440, 41/1858, 42/1284 (control, surgery). The library means were 1.84% and 2.94%, a ratio of 1.60, with all three surgery libraries above all three controls and p=0.10, the attainable floor. This is the strongest ranking achievable at n=3 versus 3 and is reported descriptively, not as statistical significance.

Bernoulli thinning changed the picture. At 3,000 UMI the ratio was 0.67; at 5,000 UMI it was 0.97 (p=0.90); at 7,000 UMI it was 1.27. The target-dependence shows the ranking is not stable under depth compression, but — because compression is partial — it does not by itself prove depth as the sole cause.

The detectability-matched null was more decisive. Across 200 draws from a pool of 10,837 genes, the median null ratio was 1.569 and the 95% quantile of 1.958. The observed 1.60 had upper-tail probability of 0.46 and sat at the 54th conventional percentile — close to the null centre, with no evidence of specificity to the chosen gene set (Figure 2A). Both quantities were computed from the unrounded observed ratio (1.595399); rounding to 1.60 before comparison shifts the percentile by at most one rank. Given the limited resolution of single-gene arms (§2.5), this conclusion is about panel specificity, not about module biology.

That the null is not merely reproducing noise is shown by the simulation. Under a depth-only ground truth the null called specificity in 0.06 of datasets — near the nominal 5% — while a real enrichment of the panel was called in 0.96, and 0.99 when both signals were present (Figure 3A). The null therefore discriminates between an artefact and a real group difference in the regime that produced the observed value, which is what licenses reading the GSE267933 result as non-specific rather than merely underpowered.

### 3.2 A zero-count comparison is not a negative result

In GSE222430 the four-arm counts were 1/243, 1/302, 0/213, 0/353, 0/284, 0/273. The exact-union per-cell probability was 2.30e-04, with a mean of 278 microglia per library, giving 0.064 expected positives per library. Reaching five expected positives would require 21,708 microglia per library, a 78-fold deficit. These figures assume independence and, because the arms are positively associated, they are an upper bound on the deficit (§2.6). The detectability-matched null had a median of 0.0 and upper-tail probability of 1.0; with 146/200 draws undefined and 32 exactly zero, it is degenerate and its percentile is uninformative. The absence of positives in treated libraries cannot be read as clearance of the relevant cell state (Figure 2B).

### 3.3 A large single-nucleus cohort still cannot evaluate the rule

In GSE279516, despite 371 microglia, the independence-based expected count was 0.0092. Zero observed cells is the only plausible outcome under this design; it says nothing about whether the state exists in tissue.

### 3.4 What the permutation floor permits

With C(6,3) = 20 assignments, p = 0.10 is the lower bound and no two-sided result can reach 0.05. The separation-and-CI-concordant category was empty; the interval-only category covered Tlr4 [anaesthesia ci_only (p=0.20); surgery flat (p=0.30)]; Bid [anaesthesia ci_only (p=0.20); surgery ci_only (p=0.30)], where the interval excluded 1 but the permutation p did not reach the floor. These were not counted as effects. This prevents an n=3 bootstrap interval from being mistaken for evidence.

### 3.5 The rule selects the deeper cell, and rests on a single transcript

Aggregate ratios do not show which cells carry the signal. We therefore compared the four-arm positives with the negatives in the same library (Table 1). Positives carried 1.25 times the UMI of negatives when pooled, and the excess held in every library individually (1.11 to 1.28), so the rule is selecting depth within a library and not only between groups. This is the cell-level counterpart of the group-level ratio in §3.1: a conjunction of four detections is close to a depth statistic.

The obvious alternative explanation — that positives are disintegrating cells with a leaked or ambient transcriptome — is not supported at the group level. Median mitochondrial content was 3.95% against 4.34% in negatives when pooled, slightly lower in positives; the direction varies by library (Table 1), so this excludes a uniform dying-cell signature rather than a library-specific one. Depth, not decay, is the consistent difference.

What the positives do not have is redundant support. The median positive carried 5 of 8 core transcripts, and 27% carried exactly the minimum of one per arm. A single transcript carried the TLR arm in 41% of positives and the BCL-family arm in 66%; two-thirds of the positives would therefore disappear if the BCL arm required two transcripts rather than one. The readout is not a graded measure of a state; it is a threshold on four events, two of which are frequently single-transcript events.

**Table 1. Four-arm-positive versus negative microglia within each library (GSE267933).**

| Library | Group | Microglia | Positive | UMI ratio (positive/negative) | Median mitochondrial % (positive / negative) |
|---|---|---|---|---|---|
| C1 | Control | 1,231 | 22 | 1.11 | 3.11 / 3.95 |
| C2 | Control | 1,046 | 22 | 1.18 | 4.82 / 4.61 |
| C3 | Control | 1,409 | 23 | 1.23 | 3.55 / 3.93 |
| S1 | Surgery | 1,440 | 48 | 1.22 | 4.41 / 4.54 |
| S2 | Surgery | 1,858 | 41 | 1.28 | 4.28 / 4.75 |
| S3 | Surgery | 1,284 | 42 | 1.23 | 3.60 / 4.08 |

### 3.6 Validation path

Because transcript conjunctions do not demonstrate protein-level pathway activity, any biological claim built on this readout requires a separate, pre-specified validation. A minimal path is: (i) an in-vitro system in aged or stressed primary microglia/BMDM with a defined stimulus and a positive-control condition; (ii) live-cell imaging with a membrane marker, a mitochondrial marker and a cell-death dye to test the defining morphology (sustained mitochondria–plasma-membrane contact) rather than transcript co-occurrence; (iii) lipid-peroxidation readouts (e.g. BODIPY-C11 ratio or 4-HNE) and, if an mTORC2 arm is claimed, phospho-AKT(S473) by immunoblot or immunohistochemistry; (iv) genetic or pharmacological perturbation of the proposed arms with an appropriate negative control; and (v) pre-specified effect sizes and animal-level replication. None of these experiments was performed here, and the present manuscript makes no claim that would depend on them.

## Discussion

### 4.1 Why conjunctions are depth-sensitive

If arm a is detected with probability p_a(d) at depth d, the conjunction probability is approximately the product of the p_a(d) when arms are independent conditional on d. Detection probabilities rise with d and saturate, so the product rises faster than any single arm at low-to-moderate depth. Any group difference in depth is amplified by the conjunction. This is a measurement artefact within each cell and cannot be removed by cell-level testing: §3.5 shows the rule preferring the deeper cell even inside a single library, where no group difference exists. Where arms are correlated, the product may under- or over-state the joint probability, which is why §2.6 treats it as a scale check rather than a bound.

### 4.2 What the detectability-matched null does and does not test

The null preserves each arm's marginal detection frequency across libraries while destroying any designated relationship among arms. It asks whether the observed group ratio is larger than what generic, equally detectable genes produce. Two consequences follow, and the simulation in §2.9 quantifies both. First, a panel that is equally present in both groups cannot be detected by this null, however strongly its genes are co-expressed, because the statistic is a between-group ratio; the null tests enrichment, not co-expression. Second, because the pool is not restricted to genes with stable between-group detection, part of the null width is real biology, which makes the test conservative. Neither property undermines the use made of it here, but both bound the claim: the null is a specificity filter for a group contrast, not a mechanism test.

### 4.3 Reporting checklist

1. Report per-library counts and library depths side by side, with the permutation p of the depth comparison itself.
2. Summarise at the library/animal/donor level, never at the cell level; state the actual inference unit.
3. State the minimum attainable permutation p for the design and do not call a value above it significant.
4. Apply depth compression and report all targets, including those that reverse the ranking; state whether low-depth cells were excluded.
5. Run a detectability-matched null and report the upper-tail probability, the conventional percentile, the distinct gene sets and the paired grid size actually used.
6. Compute the expected count from the exact arm-wise union, not the sum of member-gene marginals, and state the direction of any association.
7. Compare positives with negatives inside each library on depth and mitochondrial content, and report the core-transcript load of the positives.
8. State explicitly that transcript-level conjunctions do not demonstrate protein-level pathway activity.

### 4.4 Limitations

The three datasets reduce to two effective independent designs (GSE289098 duplicates GSE267933); one is glia-enriched and its cell proportions cannot be read as in-vivo abundance; all are murine, single-time-point and anaesthesia/surgery-related. Inference is library-level because animal IDs are unavailable, and n=3 per group precludes significance at 0.05; the depth difference itself is not significant at that size. The null is a computational specificity filter and does not validate any biological mechanism; its pool admits group-regulated genes, which makes it conservative. Confidence intervals with three libraries per group are unstable. Depth compression is partial and residual depth after thinning was not quantified. The single-gene arms take 20–20 distinct sets each. The simulation is a calibration harness with its own idealisations — Poisson counts, a single latent enrichment fold, no ambient RNA, no doublets — so its operating characteristics are indicative rather than guaranteed for any particular dataset. The purity audit did not exclude low-purity clusters. No multiplicity correction was needed because there are no positive permutation findings, and no wet-lab validation was performed. These results do not bear on whether mitoxyperiosis or any pathway is active in postoperative cognitive dysfunction.

## Figure legends

**Figure 1. Decision path for a multi-gene conjunction readout.** Step 1: in GSE267933 the four-arm fraction rose from 1.84% to 2.94% (ratio 1.60; three versus three separated; exact p=0.10, the attainable floor). Step 2: Bernoulli thinning to 5,000 UMI gave 0.97 (p=0.90). Step 3: 200 detectability-matched draws (pool 10,837 genes, top 20) gave median 1.569 and q95 1.958; the observed upper-tail probability was 0.46. Step 4: GSE222430 expected 0.064 positives per library and would need 21,708 microglia per library (78-fold short). Verdict: the three diagnostics must be jointly reported before a conjunction is read as a pathway readout, and transcript conjunctions require wet-lab validation.

**Figure 2. Detectability-matched null distributions.** (A) GSE267933: 200 defined null draws; the observed ratio 1.60 (red) has upper-tail probability 0.46 and sits at the 54th conventional percentile, close to the null median 1.569 (dashed) and inside q95 1.958 (dotted). (B) GSE222430: 146/200 draws were undefined and 32 were exactly zero (54 defined), so the upper-tail probability of 1.0 for an observed value of 0 is an algebraic triviality, not evidence of specificity. The expected count of 0.064 positives per library governs this comparison.

**Figure 3. Operating characteristics of the three diagnostics on synthetic data.** (A) Fraction of 100 synthetic datasets per ground truth in which the detectability-matched null called the panel specific (upper-tail probability ≤ 0.05), with Wilson 95% intervals; the dashed line is the nominal 5%. A0 (no depth, no enrichment) called 0.06; depth only, 0.06; true enrichment, 0.96; both, 0.99. (B) Median four-arm ratio before and after thinning to a common depth. Thinning returns the depth-only ratio from 1.34 to 1.00 while leaving the true-enrichment ratio at 2.18; the both-signals ratio of 1.91 is inflated above the true effect by the depth difference.

## Conclusions

A multi-gene conjunction is a depth statistic before it is a pathway statistic. Three diagnostics — depth compression, a detectability-matched null, and an expected count from the exact union — make the difference between an artefact and an effect visible, and each has now been characterised against a known ground truth: the null is calibrated at the nominal rate under a depth-only artefact and detects a real enrichment in the great majority of synthetic datasets, while thinning removes the artefact without removing the effect. Applied to one published-style four-arm conjunction in microglia, the diagnostics do not support a specific pathway claim: the observed contrast is indistinguishable from equally detectable genes, the positives are the deeper cells, and two-thirds of them rest on a single BCL-family transcript. We propose the eight-item reporting checklist in §4.3 for any conjunction readout, and we note that these data cannot establish whether any pathway, including mitoxyperiosis, is active in postoperative cognitive dysfunction.

## Declarations

### Ethics approval and consent to participate
Not applicable. This is a computational re-analysis of public, de-identified data. The original animal studies were conducted under the ethics approvals recorded in the corresponding GEO entries and publications (GSE267933, GSE222430, GSE279516, GSE289098); no new animals or human participants were involved, and no institutional review board approval was required for the present work.

### Consent for publication
Not applicable.

### Availability of data and materials
The datasets analysed are publicly available in the NCBI Gene Expression Omnibus under accessions GSE267933, GSE222430, GSE279516 and GSE289098. Raw matrices are not redistributed here because they remain under the submitters' terms and are re-downloaded from those accessions as documented in the repository README. All code, configurations, manuscript source, audit JSON/TSV artifacts and figures that support the conclusions of this article are available in the public repository at https://github.com/yyx-4113/mitoxyperilysis-pnd-singlecell, release tag `v0.3.0`, with per-file SHA-256 checksums in `MANIFEST.sha256` regenerated by `tools/make_manifest.py`. Manuscript numbers are traceable through `direction-02-methods/docs/number-audit_v0.3.md`, with machine-readable expected values and their occurrence counts in `direction-02-methods/results/methods_manuscript_manifest.json`. The repository is public and the cited tag is the one that contains this manuscript text.

### Competing interests
The author declares that he has no competing interests.

### Funding
No funding was received for this work.

### Authors' contributions
YY conceived the study, designed the diagnostics, performed all analyses, wrote the manuscript and approved the final version.

### Acknowledgements
The author thanks the submitters of GSE267933, GSE222430, GSE279516 and GSE289098 for depositing their data and the maintainers of Scanpy and SciPy for their software.

## Abbreviations

AND: logical conjunction (a cell is positive only if every arm is satisfied); BCL2: B-cell lymphoma 2 family; CI: confidence interval; GEO: Gene Expression Omnibus; mTORC2: mechanistic target of rapamycin complex 2; p-AKT: phosphorylated AKT; scRNA-seq: single-cell RNA sequencing; snRNA-seq: single-nucleus RNA sequencing; TLR: Toll-like receptor; UMI: unique molecular identifier.

## References

1. Wang Y, Lu J, Carisey AF, et al. Innate immune and metabolic signals induce mitochondria-dependent membrane lysis via mitoxyperiosis. *Cell*. 2025;188(25):7155-7174.e25. doi:10.1016/j.cell.2025.11.002
2. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol*. 2018;19:15. doi:10.1186/s13059-017-1382-0
3. Zhang MJ, Hou K, Dey KK, et al. Polygenic enrichment distinguishes disease associations of individual cells in single-cell RNA-seq data. *Nat Genet*. 2022;54:1574-1582. doi:10.1038/s41588-022-01167-z
4. Zhang MJ, Ntranos V, Tse D. Determining sequencing depth in a single-cell RNA-seq experiment. *Nat Commun*. 2020;11:774. doi:10.1038/s41467-020-14482-y
5. Good PI. *Permutation, Parametric and Bootstrap Tests of Hypotheses*. 3rd ed. New York: Springer; 2005. doi:10.1007/b138696
6. NCBI Gene Expression Omnibus. GSE267933: aged hippocampal single-cell atlas after sevoflurane and laparotomy. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267933. Accessed 2 December 2026.
7. NCBI Gene Expression Omnibus. GSE222430: hippocampal single-cell RNA-seq after sevoflurane alone in aged mice. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222430. Accessed 2 December 2026.
8. NCBI Gene Expression Omnibus. GSE279516: single-nucleus hippocampal transcriptome in a perioperative neurocognitive disorder model. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279516. Accessed 2 December 2026.
9. NCBI Gene Expression Omnibus. GSE289098: re-deposited hippocampal single-cell matrix overlapping GSE267933. https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289098. Accessed 2 December 2026.

---

*Revised status: v0.3. Numerical trace in `docs/number-audit_v0.3.md`; review record in `docs/peer-review-round3_v0.2.md`; consistency gate in `pipeline/02_gate_manuscript.py`.*
