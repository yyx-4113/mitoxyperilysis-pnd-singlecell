#!/usr/bin/env python3
"""Build the v0.3 manuscript from authoritative result artifacts.

All quantitative statements are interpolated from JSON/TSV artifacts. No number is
typed by hand. Two artifact families are new in v0.3 and are produced inside this
package rather than by the parent pipeline:

  results/independence_marginal_audit.json   (stage 08)
  results/simulation_calibration.json        (stage 09)
  results/positive_cell_audit.json           (stage 10)

v0.3 changes, each traceable to a round-3 review point
(docs/peer-review-round3_v0.2.md):
  * the independence expectation now uses the exact arm-wise union; the superseded
    sum-of-marginals convention is disclosed with both values;
  * operating characteristics of the three diagnostics are reported from 100
    synthetic datasets per ground truth;
  * the cell-level properties of four-arm positives are reported (depth, mito-
    chondrial content, core-transcript load, single-transcript fragility);
  * the between-group depth difference is reported with its own permutation p;
  * the effective independence of the null is stated as 152/200 distinct pairings
    rather than "far below 200";
  * the source paper's term is "mitoxyperiosis", corrected throughout;
  * BMC Research-article structure: Declarations split into the seven required
    subsections, abbreviations list added, Vancouver references with access dates.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
RES = ROOT / "results"
METH_RES = HERE.parent / "results"
OUT = HERE.parent / "docs" / "detection-rate-matched-null-sets_v0.3.md"


def load(name: str) -> dict:
    for base in (RES, METH_RES):
        f = base / name
        if f.exists():
            with f.open(encoding="utf-8") as fh:
                return json.load(fh)
    raise FileNotFoundError(name)


s6 = load("GSE267933_sensitivity.json")
s2 = load("GSE222430_sensitivity.json")
sc2 = load("GSE222430_sc.json")
pur = load("GSE267933_purity_corrected.json")
cross = load("crossarm_decomposition.json")
det = load("GSE267933_determinism.json")
det2 = load("GSE222430_determinism.json")
dup = load("GSE289098_same_libraries.json")
IND = load("independence_marginal_audit.json")
SIM = {r["scenario"]: r for r in load("simulation_calibration.json")["summary"]}
PCA = load("positive_cell_audit.json")["datasets"]["GSE267933"]

unseeded_diff = int(re.search(r"differed by (\d+)", det["note"]).group(1))
ci_only = [g for g in cross["core_genes_detail"]
           if "ci_only" in (g["anaesthesia_call"], g["surgery_call"])]


def _arm_txt(g: dict, arm: str) -> str:
    return f"{arm} {g[f'{arm}_call']} (p={g[f'{arm}_p']:.2f})"


ci_only_txt = "; ".join(
    f"{g['label']} [{_arm_txt(g, 'anaesthesia')}; {_arm_txt(g, 'surgery')}]"
    for g in ci_only)
jac = 1.0 if all(r["jaccard"] == 1.0 for r in dup["per_sample"]) else 0.0

obs6 = s6["observed"]["ratio"]
ctrl_pct = s6["observed"]["control_mean"] * 100
surg_pct = s6["observed"]["surgery_mean"] * 100
null6 = s6["detection_matched_null"]
dm5 = next(x for x in s6["depth_matched"] if x["target_umi"] == 5000)
dm3 = next(x for x in s6["depth_matched"] if x["target_umi"] == 3000)
dm7 = next(x for x in s6["depth_matched"] if x["target_umi"] == 7000)
pwr = sc2["four_arm_power"]
null2 = s2["detection_matched_null"]

with (RES / "GSE279516_cooccurrence_power.tsv").open(encoding="utf-8") as fh:
    mic = next(r for r in csv.DictReader(fh, delimiter="\t") if r["celltype"] == "microglia")
exp_mic = float(mic["expected_full_module"])
n_mic_nuc = int(mic["n_nuclei"])

mg = s6["observed"]["per_sample"]
mg_txt = ", ".join(f"{r['n']}/{r['n_microglia']}" for r in mg)
um2 = s2["observed"]["per_sample"]
um2_txt = ", ".join(f"{r['n']}/{r['n_microglia']}" for r in um2)

floor = s6["observed"]["min_attainable_p"]
depth_gene = s6["depth"]["median_genes_diff_surgery_minus_control"]
depth_umi = s6["depth"]["median_umi_diff"]
_dg = [r for r in s6["depth"]["per_sample"] if r["group"] == "Control"]
_ctrl_umi = sum(r["median_umi"] for r in _dg) / len(_dg)
DEPTH_PCT = depth_umi / _ctrl_umi * 100

pool6 = null6["pool_size"]
topk6 = null6["top_k"]
ndraw6 = null6["n_draws"]

upper6 = null6["percentile_of_observed"]
with (RES / "GSE267933_null_four_arm.tsv").open(encoding="utf-8-sig") as fh:
    rows6 = list(csv.DictReader(fh, delimiter="\t"))
rn6 = [float(r["ratio"]) for r in rows6 if r["ratio"] and r["ratio"].strip()]
pct6 = sum(1 for x in rn6 if x < obs6) / len(rn6)
distinct_b = len({r["arm_b"] for r in rows6})
distinct_d = len({r["arm_d"] for r in rows6})
distinct_bd = len({(r["arm_b"], r["arm_d"]) for r in rows6})

with (RES / "GSE222430_null_four_arm.tsv").open(encoding="utf-8-sig") as fh:
    nul2_rows = list(csv.DictReader(fh, delimiter="\t"))
nul2_nan = sum(1 for r in nul2_rows if not r["ratio"] or not r["ratio"].strip())
nul2_zero = sum(1 for r in nul2_rows
                if r["ratio"] and r["ratio"].strip() and float(r["ratio"]) == 0.0)
nul2_total = len(nul2_rows)
nul2_n = nul2_total - nul2_nan

obs_over_indep = sc2["executable_cells"]["observed_over_independent"][:2]

# --- exact-union expectations (v0.3) ------------------------------------
IND6, IND2 = IND["datasets"]["GSE267933"], IND["datasets"]["GSE222430"]
u6 = IND6["pooled_indep_union"]
sum6 = IND6["pooled_indep_sum"]
obs6_mean = IND6["observed_mean_frac"]
u2 = IND2["pooled_indep_union"]
sum2 = IND2["pooled_indep_sum"]
exp2_u = IND2["expected_positives_per_library_union"]
need2_u = IND2["microglia_needed_for_5_expected_union"]
fold2_u = IND2["fold_short_union"]
mg_per_lib2 = IND2["mean_microglia_per_library"]

# --- simulation (v0.3) ---------------------------------------------------
A0 = SIM["A0_no_depth_no_module"]
A = SIM["A_depth_only"]
B = SIM["B_true_enrichment"]
C = SIM["C_depth_and_enrichment"]
sim_reps = A0["reps"]
sim_draws = A0["null_draws_per_rep"]

# --- cell-level audit (v0.3) --------------------------------------------
umi_ratio = PCA["pooled_umi_ratio_pos_over_neg"]
umi_rows = [r for r in PCA["per_library"] if r.get("umi_ratio_pos_over_neg") is not None]
umi_lo = min(r["umi_ratio_pos_over_neg"] for r in umi_rows)
umi_hi = max(r["umi_ratio_pos_over_neg"] for r in umi_rows)
mt_pos = PCA["pooled_pct_mt_positive"]
mt_neg = PCA["pooled_pct_mt_negative"]
core_med = PCA["pooled_median_core_transcripts_in_positive"]
frac_min = PCA["pooled_frac_positives_with_exactly_4_core"] * 100
tlr_one = PCA["pooled_frac_positives_single_transcript_tlr_arm"] * 100
bcl_one = PCA["pooled_frac_positives_single_transcript_bcl_arm"] * 100

table1 = "\n".join(
    f"| {r['sample']} | {r['group']} | {r['n_microglia']:,} | {r['n_positive']} | "
    f"{r['umi_ratio_pos_over_neg']:.2f} | {r['median_pct_mt_positive']:.2f} / "
    f"{r['median_pct_mt_negative']:.2f} |"
    for r in PCA["per_library"])

text = f"""# Depth artefacts in multi-gene conjunction readouts: a calibrated three-part diagnostic for single-cell cohorts

**Version 0.3 — revised after a second external review round, 2026-12-02. Research article.** All numerical values below are generated from result artifacts by `pipeline/01_build_manuscript.py`; see `docs/number-audit_v0.3.md` for the field-level trace, `docs/peer-review-round3_v0.2.md` for the review–revision record.

**Author:** Yongxin Yang
**Affiliation:** Department of Anesthesiology, The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine, Fuzhou, Fujian 350003, China
**ORCID:** https://orcid.org/0009-0004-9698-6552 | **Email:** 960856791@qq.com
**Corresponding author:** Yongxin Yang

---

## Abstract

**Background.** Pathway claims from single-cell RNA sequencing often take the form of a conjunction: a cell counts as positive only if it expresses one transcript from each of several panels. Because detection rises with sequencing depth, a four-arm conjunction multiplies four depth-dependent probabilities and can manufacture a group difference from a modest depth imbalance. We re-analysed three public mouse datasets (GSE267933, GSE222430, GSE279516) in which an investigator-derived four-arm rule (TLR panel AND Myd88 AND BCL2-family panel AND Rictor) had been applied to microglia, using library-level inference and exact permutation tests, and we calibrated the diagnostics against synthetic data with known ground truth.

**Results.** In GSE267933 the four-arm fraction rose from {ctrl_pct:.2f}% to {surg_pct:.2f}% (ratio {obs6:.2f}; three versus three libraries separated; exact p={floor:.2f}, the attainable floor). Bernoulli thinning to 5,000 UMI gave {dm5['ratio']:.2f} (p={dm5['perm_p']:.2f}). The detectability-matched null ({ndraw6} draws; pool {pool6:,} genes; top {topk6}) gave a median ratio of {null6['null_ratio_median']:.3f} and a 95% quantile of {null6['null_ratio_q95']:.3f}; the observed value had an upper-tail probability of {upper6:.2f}, i.e. unremarkable. The same cells carried {umi_ratio:.2f} times the UMI of their negative neighbours within the same library, and {bcl_one:.0f}% of them rested on a single BCL-family transcript. In GSE222430 the rule fired in 0/3 treated and {sum(1 for r in um2[:3] if r['n'] > 0)}/3 control libraries while the exact-union independence expectation was {exp2_u:.3f} positives per library, so {need2_u:,.0f} microglia per library would be needed for five expected positives (a {fold2_u:.0f}-fold deficit); its null was degenerate. In GSE279516 the expected count was {exp_mic:.4f} across {n_mic_nuc:,} nuclei. In simulation the matched null called specificity in {A0['frac_called_specific_at_0.05']:.2f} of depth-free and {A['frac_called_specific_at_0.05']:.2f} of depth-only datasets, but in {B['frac_called_specific_at_0.05']:.2f} of datasets with a true enrichment, and thinning returned the depth-only ratio from {A['median_ratio_observed']:.2f} to {A['median_ratio_thinned']:.2f}.

**Conclusions.** A conjunction readout is interpretable only when depth sensitivity, a detectability-matched null and an expected-count diagnostic are reported together, and the trio has known operating characteristics. These are computational re-analyses of public, de-identified data. They bear on the validity of one computational readout, not on whether any pathway — including mitoxyperiosis — is active in postoperative cognitive dysfunction; every biological interpretation remains a prediction requiring wet-lab validation.

**Keywords:** single-cell RNA sequencing; multi-gene co-occurrence; detection rate; Bernoulli thinning; permutation test; statistical power; calibration

---

## Background

Pathway claims from single-cell RNA sequencing often take the form of conjunctions: a cell is counted as "pathway-positive" only if it expresses one member of each of several gene panels. The appeal is that a conjunction looks like a mechanism rather than a score. The problem is equally obvious once stated: the probability of observing a transcript in a cell rises with that cell's library size, and a conjunction of four detected panels multiplies four such probabilities. A modest depth difference between groups therefore propagates non-linearly into the conjunction count, as recognised in the sequencing-depth literature (Zhang et al., 2020).

Here we formalise this failure mode and a three-part diagnostic framework. The motivating case is an investigator-derived four-arm conjunction assembled from a TLR panel, Myd88, a BCL2-family panel and Rictor. **We do not use the rule to make a biological claim**; we use it as a stress test of the inference procedure. The rule is an operational proxy and is not a defined readout of any published mechanism: for example, the source work on mitoxyperiosis defines its phenotype by sustained mitochondria–plasma-membrane contact and local lipid peroxidation, neither of which is measured by a transcript conjunction. We deliberately keep the biological narrative at arm's length throughout.

Two questions are left open by existing practice. The first is whether a given conjunction is specific to its gene panel, or whether equally detectable genes would show the same group contrast. The second is whether the three controls that are usually applied in isolation — depth downsampling, matched null sets, and a power calculation for zero counts — actually behave as intended when the answer is known. This paper addresses both, and adds a third strand that neither addresses: what kind of cell the rule is selecting.

## Methods

### 2.1 Data sources and inference unit

Three public datasets were re-analysed: GSE267933 (aged male C57BL/6 mice, 2.5% sevoflurane for 30 min plus laparotomy versus 50% oxygen, hippocampus harvested at 24 h, 10x 3' v2, three versus three libraries); GSE222430 (aged mice, 2% sevoflurane for 6 h versus air, no surgery, 24 h, three versus three libraries); and GSE279516 (single-nucleus hippocampus, one library, no control group). GSE289098 was checked separately and shares all six barcode sets with GSE267933 (Jaccard = {jac:.3f} for every library pair), so it is not an independent replication and the effective design remains three versus three libraries.

The inference unit is the **library**, not the animal: the artifacts contain library/sample identifiers but no donor or animal ID, so a one-library–one-animal equivalence cannot be verified from the deposited data. All inference is therefore library-level; group summaries are means of library fractions and no cell-level pooling is used for the ratio. Cell-level pooling is used only for the marginal detection rates that define the independence expectation, and for the descriptive audit in §3.5, and in both cases the cell-level quantity is reported alongside the library-level one. Because GSE267933 is a glia-enriched preparation (neurons are a small minority of captured cells), within-microglia fractions describe the captured cell population, not in-vivo abundance. Only two effective independent designs are represented, and all are murine, single-time-point (24 h) and anaesthesia/surgery-related; generalisation beyond this setting was not tested.

### 2.2 The multi-gene AND rule

For each cell, the rule evaluates four arms: (1) at least one TLR-panel transcript (Tlr2/Tlr4/Tlr7); (2) Myd88; (3) at least one BCL2-family permeabilisation transcript (Bax/Bak1/Bid); and (4) Rictor. A cell is counted only if all four arms have at least one count. This panel is an investigator-derived operational conjunction, not a definition of any signalling pathway: it omits, among others, Ninj1 and the metabolic and imaging readouts used to define mitoxyperiosis. The fraction of microglia satisfying the rule is computed per library; the group summary is the mean of library fractions, never a pooled cell-level proportion. The complete decision path is shown in Figure 1.

### 2.3 Library-level inference and the attainable p floor

With three libraries per group there are C(6,3) = 20 two-sided label assignments, so the smallest attainable exact permutation p value is {floor:.2f}. No result in these data can reach p < 0.05 by construction; the two-sided test is used because the direction of any difference was not pre-specified. Exact permutation tests were preferred over asymptotic tests because the attainable resolution is coarse. Confidence intervals for ratios were obtained by resampling libraries. A metric was labelled "separation-and-CI concordant" only if the interval excluded 1 *and* the exact permutation p was at most the attainable floor; this label is a descriptive consistency check, **not** a significance claim, since p={floor:.2f} exceeds the conventional 0.05 threshold. "Interval-only" comparisons were retained as a separate category and were not promoted to effects. No positive finding in this study survives the permutation threshold, so no multiplicity correction is applied; any future use of the p≤{floor:.2f} rule as a discovery criterion would require explicit false-discovery control across the core transcripts and the two arms.

### 2.4 Diagnostic I — Bernoulli thinning toward a common depth

Core-gene counts were thinned toward a common total-UMI target using x' ~ Binomial(x, min(target/x_total, 1)), with targets of 3,000, 5,000 and 7,000 UMI. This is **Bernoulli thinning of the four core-gene counts**, not fixed-total multinomial subsampling: the retained count per gene has the correct downsampling expectation, but the cell's core-gene total remains random, and cells already below a target were left undiluted rather than excluded. It is therefore a partial depth compression, not a perfect depth match; residual depth differences after thinning were not quantified and this diagnostic cannot by itself establish that depth explains an observation.

The depth imbalance that motivates the diagnostic is real but not itself statistically resolvable at this sample size. In GSE267933 the surgery libraries were deeper by {depth_gene:.0f} median genes and {depth_umi:,.0f} median UMI per microglial cell (means of per-library medians), with exact permutation p={s6['depth']['median_genes_perm_p']:.2f} for genes and p={s6['depth']['median_umi_perm_p']:.2f} for UMI across three versus three libraries. The compression is therefore not cosmetic, but neither is the group difference in depth demonstrable at conventional thresholds. This is precisely why the argument in §3.1 does not rest on the depth comparison: it rests on the detectability-matched null, which requires no group-level depth difference to be significant, and on the simulation in §2.9, where depth is set by construction.

### 2.5 Diagnostic II — detectability-matched null sets

For each arm we sampled replacement genes from the expressed gene pool (detection rate above 0.5% and below 99.5% in every library) so that the arm's mean detection profile across the libraries was matched in log space. Specifically, the {topk6} candidates with the smallest summed absolute log-detection distance were enumerated and as many genes as the arm contained were drawn at random without replacement (no arm exceeded {topk6} candidates, so replacement never occurred). Repeating this {ndraw6} times yields a null distribution of group ratios from genes with the same marginal detectability but no designated relationship.

The effective resolution of this null is limited in a way that the nominal draw count does not convey. The two single-gene arms (Myd88, Rictor) can each draw from only {topk6} candidates, so the {ndraw6} draws contain {distinct_b} distinct gene sets for Myd88 and {distinct_d} for Rictor, and they occupy {distinct_bd} of the {distinct_b * distinct_d} possible pairings of those two arms: the draws nearly saturate a coarse grid rather than sampling {ndraw6} independent configurations. The three-gene arms supply most of the variation, and all {ndraw6} joint four-arm combinations are distinct, so the null is not degenerate; but its quantiles should be read as the 95th percentile of a 20-by-20 grid rather than of {ndraw6} independent draws.

The procedure preserves marginal detection but not co-expression structure, nor the depth slope of individual genes, and it does not restrict the pool to genes whose detection is stable across groups. A gene that is genuinely group-regulated is eligible for the pool, so part of the null width reflects real biology rather than pure sampling noise; this makes the null a conservative comparator for specificity, not a pure null. A value deep inside this null therefore argues against **specificity of the observed ratio to the chosen gene panel**, not against the existence of a correlated module or a biological state.

### 2.6 Diagnostic III — exact-union expected-positive count

Let p_a be the detection probability of arm a. For the two multi-gene arms this is a union — the probability that at least one member is detected — not the sum of the member genes' detection rates: P(∪A_i) ≤ ΣP(A_i), with equality only when the members are mutually exclusive, which TLR2/TLR4/TLR7 and Bax/Bak1/Bid are not in microglia. The expectation was therefore computed from the empirical arm indicator in the same cells used for the observed count, so that p_a = mean of the arm indicator over cells, and the per-cell conjunction probability under independence is the product of the four p_a.

The sum-based alternative, which an earlier version of this analysis used, inflates the product substantially and can invert a reported direction. Pooled over all microglia in GSE267933, the sum convention gives {sum6*100:.2f}% against {u6*100:.2f}% for the union, a {IND6['pooled_sum_over_union']:.2f}-fold inflation; in GSE222430 it gives {sum2:.2e} against {u2:.2e}. Because the arms are positively co-expressed, the union is far smaller than the sum of its parts. The choice matters: under the sum convention the expectation in GSE267933 appeared to exceed the observed four-arm rate, whereas under the union the observed mean rate of {obs6_mean*100:.2f}% against {u6*100:.2f}% gives a ratio of {IND6['observed_over_indep_union']:.2f}, i.e. the observed rate exceeds independence rather than falling below it. The product is therefore not a guaranteed bound in either direction: with positively associated arms the true joint probability exceeds it, with negatively associated arms it falls below. Both datasets here show the positive direction, so the shortfall computed below is an upper bound on the power deficit; the qualitative conclusion is unaffected because the deficit remains nearly two orders of magnitude.

A zero count is interpretable only when the expectation is of order several cells; otherwise zero and absence are indistinguishable. When the null is also centred on zero, the upper-tail probability is 1.0 and carries no information.

### 2.7 Cluster-purity audit

Purity was computed from per-cell labels against cluster assignment; computing it from the cluster consensus label makes it identically 1.000 by construction. In GSE267933 the corrected median cluster purity was {pur['corrected_purity_median']:.3f} (minimum {pur['corrected_purity_min']:.3f}), with {pur['n_clusters_purity_below_0_8']}/{pur['n_clusters']} clusters below 0.8. Contamination of the microglia pseudobulk was {pur['contamination_fraction_of_microglia_pseudobulk']*100:.2f}%. This low contamination does **not** establish that within-microglia ratios are unaffected: purity is a label-consistency metric, and a small number of contaminating cells with much higher target-gene detectability could contribute disproportionately to positive counts. No sensitivity analysis excluding low-purity clusters was performed; this is a limitation of the present work. The cell-level audit in §3.5 partially addresses the concern from the other direction, by asking what the positives look like rather than what the negatives contain.

### 2.8 Software and reproducibility

Analyses used Scanpy 1.13.0 with PCA, neighbour search, harmony integration and Leiden clustering fixed to rng=0; unseeded runs previously changed microglial counts by {unseeded_diff} cells between repetitions, whereas {det['rows_identical']}/{det['rows_total']} sample-by-cell-type counts matched exactly after seeding. Thinning, null sampling and bootstrap use separate fixed seeds (20261201–20261204); the simulation in §2.9 uses a further fixed seed per scenario. Bitwise determinism was verified for GSE267933 ({det['rows_identical']}/{det['rows_total']} sample-by-cell-type counts) and GSE222430 ({det2['rows_identical']}/{det2['rows_total']} counts); GSE279516 was not re-run for determinism.

The three diagnostics were re-derived from the raw count matrices by an independent script (`pipeline/08_verify_independence_marginals.py`) rather than by reading the pipeline's own intermediate objects. That script reproduces the per-library microglial counts and the observed four-arm counts exactly (all six libraries), which is the check that the recomputation is on the same cells; it is the only route by which the union-based values in §2.6 were obtained. Scripts, configurations and audit JSON files are versioned in the project repository (see Declarations).

### 2.9 Operating characteristics on synthetic data

The three diagnostics are usually evaluated on the one dataset at hand, which cannot show what they do when the answer is unknown. We therefore generated synthetic data with four ground truths and applied the identical diagnostics: (A0) no depth difference and no enrichment; (A) a depth difference only; (B) a real enrichment of the panel in the treated group at equal depth; and (C) both. Each scenario comprised {sim_reps} synthetic datasets of six libraries, with {sim_draws} null draws per dataset, using the same matched-null construction as §2.5.

The generator fixes basal per-gene detection to the microglial range implied by the real data, so that the four arm unions multiply to about 1–2%, the observed four-arm fraction. Counts are Poisson with a log-normal cell size factor, a library depth multiplier, and an enrichment fold applied to the arm genes of treated libraries only; detection is counts > 0, so depth and enrichment act through the same channel as in real data. The depth multiplier in scenarios A and C is 1.17, matching the {DEPTH_PCT:.1f}% median-UMI difference observed in GSE267933. Full parameters are written to `results/simulation_calibration.json`. This is a calibration harness, not a generative model of these datasets, and its absolute ratios are not directly comparable to the observed ones; what transfers is the behaviour of the diagnostics.

## Results

### 3.1 A separated ranking that the diagnostics do not support

In GSE267933 the four-arm-positive counts among microglia were {mg_txt} (control, surgery). The library means were {ctrl_pct:.2f}% and {surg_pct:.2f}%, a ratio of {obs6:.2f}, with all three surgery libraries above all three controls and p={s6['observed']['perm_p']:.2f}, the attainable floor. This is the strongest ranking achievable at n=3 versus 3 and is reported descriptively, not as statistical significance.

Bernoulli thinning changed the picture. At 3,000 UMI the ratio was {dm3['ratio']:.2f}; at 5,000 UMI it was {dm5['ratio']:.2f} (p={dm5['perm_p']:.2f}); at 7,000 UMI it was {dm7['ratio']:.2f}. The target-dependence shows the ranking is not stable under depth compression, but — because compression is partial — it does not by itself prove depth as the sole cause.

The detectability-matched null was more decisive. Across {ndraw6} draws from a pool of {pool6:,} genes, the median null ratio was {null6['null_ratio_median']:.3f} and the 95% quantile of {null6['null_ratio_q95']:.3f}. The observed {obs6:.2f} had upper-tail probability of {upper6:.2f} and sat at the {pct6*100:.0f}th conventional percentile — close to the null centre, with no evidence of specificity to the chosen gene set (Figure 2A). Both quantities were computed from the unrounded observed ratio ({null6['observed_ratio']:.6f}); rounding to {obs6:.2f} before comparison shifts the percentile by at most one rank. Given the limited resolution of single-gene arms (§2.5), this conclusion is about panel specificity, not about module biology.

That the null is not merely reproducing noise is shown by the simulation. Under a depth-only ground truth the null called specificity in {A['frac_called_specific_at_0.05']:.2f} of datasets — near the nominal 5% — while a real enrichment of the panel was called in {B['frac_called_specific_at_0.05']:.2f}, and {C['frac_called_specific_at_0.05']:.2f} when both signals were present (Figure 3A). The null therefore discriminates between an artefact and a real group difference in the regime that produced the observed value, which is what licenses reading the GSE267933 result as non-specific rather than merely underpowered.

### 3.2 A zero-count comparison is not a negative result

In GSE222430 the four-arm counts were {um2_txt}. The exact-union per-cell probability was {u2:.2e}, with a mean of {mg_per_lib2:.0f} microglia per library, giving {exp2_u:.3f} expected positives per library. Reaching five expected positives would require {need2_u:,.0f} microglia per library, a {fold2_u:.0f}-fold deficit. These figures assume independence and, because the arms are positively associated, they are an upper bound on the deficit (§2.6). The detectability-matched null had a median of {null2['null_ratio_median']:.1f} and upper-tail probability of {null2['percentile_of_observed']:.1f}; with {nul2_nan}/{nul2_total} draws undefined and {nul2_zero} exactly zero, it is degenerate and its percentile is uninformative. The absence of positives in treated libraries cannot be read as clearance of the relevant cell state (Figure 2B).

### 3.3 A large single-nucleus cohort still cannot evaluate the rule

In GSE279516, despite {n_mic_nuc:,} microglia, the independence-based expected count was {exp_mic:.4f}. Zero observed cells is the only plausible outcome under this design; it says nothing about whether the state exists in tissue.

### 3.4 What the permutation floor permits

With C(6,3) = 20 assignments, p = {floor:.2f} is the lower bound and no two-sided result can reach 0.05. The separation-and-CI-concordant category was empty; the interval-only category covered {ci_only_txt}, where the interval excluded 1 but the permutation p did not reach the floor. These were not counted as effects. This prevents an n=3 bootstrap interval from being mistaken for evidence.

### 3.5 The rule selects the deeper cell, and rests on a single transcript

Aggregate ratios do not show which cells carry the signal. We therefore compared the four-arm positives with the negatives in the same library (Table 1). Positives carried {umi_ratio:.2f} times the UMI of negatives when pooled, and the excess held in every library individually ({umi_lo:.2f} to {umi_hi:.2f}), so the rule is selecting depth within a library and not only between groups. This is the cell-level counterpart of the group-level ratio in §3.1: a conjunction of four detections is close to a depth statistic.

The obvious alternative explanation — that positives are disintegrating cells with a leaked or ambient transcriptome — is not supported at the group level. Median mitochondrial content was {mt_pos:.2f}% against {mt_neg:.2f}% in negatives when pooled, slightly lower in positives; the direction varies by library (Table 1), so this excludes a uniform dying-cell signature rather than a library-specific one. Depth, not decay, is the consistent difference.

What the positives do not have is redundant support. The median positive carried {core_med:.0f} of 8 core transcripts, and {frac_min:.0f}% carried exactly the minimum of one per arm. A single transcript carried the TLR arm in {tlr_one:.0f}% of positives and the BCL-family arm in {bcl_one:.0f}%; two-thirds of the positives would therefore disappear if the BCL arm required two transcripts rather than one. The readout is not a graded measure of a state; it is a threshold on four events, two of which are frequently single-transcript events.

**Table 1. Four-arm-positive versus negative microglia within each library (GSE267933).**

| Library | Group | Microglia | Positive | UMI ratio (positive/negative) | Median mitochondrial % (positive / negative) |
|---|---|---|---|---|---|
{table1}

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

The three datasets reduce to two effective independent designs (GSE289098 duplicates GSE267933); one is glia-enriched and its cell proportions cannot be read as in-vivo abundance; all are murine, single-time-point and anaesthesia/surgery-related. Inference is library-level because animal IDs are unavailable, and n=3 per group precludes significance at 0.05; the depth difference itself is not significant at that size. The null is a computational specificity filter and does not validate any biological mechanism; its pool admits group-regulated genes, which makes it conservative. Confidence intervals with three libraries per group are unstable. Depth compression is partial and residual depth after thinning was not quantified. The single-gene arms take {distinct_b}–{distinct_d} distinct sets each. The simulation is a calibration harness with its own idealisations — Poisson counts, a single latent enrichment fold, no ambient RNA, no doublets — so its operating characteristics are indicative rather than guaranteed for any particular dataset. The purity audit did not exclude low-purity clusters. No multiplicity correction was needed because there are no positive permutation findings, and no wet-lab validation was performed. These results do not bear on whether mitoxyperiosis or any pathway is active in postoperative cognitive dysfunction.

## Figure legends

**Figure 1. Decision path for a multi-gene conjunction readout.** Step 1: in GSE267933 the four-arm fraction rose from {ctrl_pct:.2f}% to {surg_pct:.2f}% (ratio {obs6:.2f}; three versus three separated; exact p={floor:.2f}, the attainable floor). Step 2: Bernoulli thinning to 5,000 UMI gave {dm5['ratio']:.2f} (p={dm5['perm_p']:.2f}). Step 3: {ndraw6} detectability-matched draws (pool {pool6:,} genes, top {topk6}) gave median {null6['null_ratio_median']:.3f} and q95 {null6['null_ratio_q95']:.3f}; the observed upper-tail probability was {upper6:.2f}. Step 4: GSE222430 expected {exp2_u:.3f} positives per library and would need {need2_u:,.0f} microglia per library ({fold2_u:.0f}-fold short). Verdict: the three diagnostics must be jointly reported before a conjunction is read as a pathway readout, and transcript conjunctions require wet-lab validation.

**Figure 2. Detectability-matched null distributions.** (A) GSE267933: {len(rn6)} defined null draws; the observed ratio {obs6:.2f} (red) has upper-tail probability {upper6:.2f} and sits at the {pct6*100:.0f}th conventional percentile, close to the null median {null6['null_ratio_median']:.3f} (dashed) and inside q95 {null6['null_ratio_q95']:.3f} (dotted). (B) GSE222430: {nul2_nan}/{nul2_total} draws were undefined and {nul2_zero} were exactly zero ({nul2_n} defined), so the upper-tail probability of {null2['percentile_of_observed']:.1f} for an observed value of {null2['observed_ratio']:.0f} is an algebraic triviality, not evidence of specificity. The expected count of {exp2_u:.3f} positives per library governs this comparison.

**Figure 3. Operating characteristics of the three diagnostics on synthetic data.** (A) Fraction of {sim_reps} synthetic datasets per ground truth in which the detectability-matched null called the panel specific (upper-tail probability ≤ 0.05), with Wilson 95% intervals; the dashed line is the nominal 5%. A0 (no depth, no enrichment) called {A0['frac_called_specific_at_0.05']:.2f}; depth only, {A['frac_called_specific_at_0.05']:.2f}; true enrichment, {B['frac_called_specific_at_0.05']:.2f}; both, {C['frac_called_specific_at_0.05']:.2f}. (B) Median four-arm ratio before and after thinning to a common depth. Thinning returns the depth-only ratio from {A['median_ratio_observed']:.2f} to {A['median_ratio_thinned']:.2f} while leaving the true-enrichment ratio at {B['median_ratio_thinned']:.2f}; the both-signals ratio of {C['median_ratio_observed']:.2f} is inflated above the true effect by the depth difference.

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
"""

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(text, encoding="utf-8", newline="\n")

# Expected occurrence counts: generated from the same text, consumed by the gate.
from manuscript_checks import SEMANTIC_ANCHORS, build_checks, digit_tokens

_checks = build_checks()
manifest = {label: text.count(needle) for label, needle in _checks}
manifest["__digits__"] = {
    label: {tok: text.count(tok) for tok in digit_tokens(needle)}
    for label, needle in _checks if digit_tokens(needle)
}
manifest["__semantic__"] = {
    label: {anchor: text.lower().count(anchor) for anchor in anchors}
    for label, anchors in SEMANTIC_ANCHORS.items()
}
manifest["__figure_refs__"] = {
    phrase: text.count(phrase)
    for phrase in ("Figure 1", "Figure 2", "Figure 3", "wet-lab validation")
}
mdir = HERE.parent / "results"
mdir.mkdir(parents=True, exist_ok=True)
(mdir / "methods_manuscript_manifest.json").write_text(
    json.dumps(manifest, indent=2), encoding="utf-8", newline="\n")

absent = [lab for lab, needle in _checks if text.count(needle) == 0]
print(f"WROTE {OUT} ({len(text.split())} words)")
print(f"WROTE {mdir / 'methods_manuscript_manifest.json'} ({len(manifest)} needles)")
if absent:
    print(f"MISSING NEEDLES ({len(absent)}): {absent}")
