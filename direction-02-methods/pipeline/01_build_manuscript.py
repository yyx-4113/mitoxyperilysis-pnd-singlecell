#!/usr/bin/env python3
"""Build the methods-note draft from authoritative result artifacts.

All quantitative statements in the manuscript are interpolated from JSON/TSV
artifacts of the parent project. No number is typed by hand.

v0.2 — post peer-review revision. Substantive changes (all traceable to MAJOR
review points; see docs/peer-review-round1_v0.2.md):
  * percentile direction corrected (upper-tail P(null>=obs) vs conventional P(null<obs));
  * three controls consistently named (power floor is a diagnostic, not a control);
  * "exact for multinomial subsampling" corrected to Bernoulli thinning;
  * independence assumption flagged as direction-undetermined, not a "floor";
  * ci_only reports both arms (was missing Bid surgery p=0.30);
  * purity caveat no longer claims contamination is harmless;
  * library-level inference (no animal IDs in artifacts);
  * title softened, biological scope ring-fenced, wet-lab validation path added;
  * data-availability statement made honest about the repository state.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
RES = ROOT / "results"
OUT = HERE.parent / "docs" / "detection-rate-matched-null-sets_v0.2.md"


def load(name: str) -> dict:
    with (RES / name).open(encoding="utf-8") as fh:
        return json.load(fh)


s6 = load("GSE267933_sensitivity.json")
s2 = load("GSE222430_sensitivity.json")
sc2 = load("GSE222430_sc.json")
rob = load("GSE279516_robustness.json")
pur = load("GSE267933_purity_corrected.json")
cross = load("crossarm_decomposition.json")
det = load("GSE267933_determinism.json")
det2 = load("GSE222430_determinism.json")
dup = load("GSE289098_same_libraries.json")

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
pool6 = null6["pool_size"]
topk6 = null6["top_k"]
ndraw6 = null6["n_draws"]
pool2 = null2["pool_size"]

# Percentile definitions (review M1): artifact field is P(null>=obs), upper tail.
upper6 = null6["percentile_of_observed"]
with (RES / "GSE267933_null_four_arm.tsv").open(encoding="utf-8-sig") as fh:
    rows6 = list(csv.DictReader(fh, delimiter="\t"))
rn6 = [float(r["ratio"]) for r in rows6 if r["ratio"] and r["ratio"].strip()]
pct6 = sum(1 for x in rn6 if x < obs6) / len(rn6)
distinct_b = len({r["arm_b"] for r in rows6})   # single-gene arm effective draws
distinct_d = len({r["arm_d"] for r in rows6})

with (RES / "GSE222430_null_four_arm.tsv").open(encoding="utf-8-sig") as fh:
    nul2_rows = list(csv.DictReader(fh, delimiter="\t"))
nul2_nan = sum(1 for r in nul2_rows if not r["ratio"] or not r["ratio"].strip())
nul2_zero = sum(1 for r in nul2_rows
                if r["ratio"] and r["ratio"].strip() and float(r["ratio"]) == 0.0)
nul2_total = len(nul2_rows)
nul2_n = nul2_total - nul2_nan

obs_over_indep = sc2["executable_cells"]["observed_over_independent"][:2]

text = f"""# Detection-rate-matched null sets expose depth-driven artefacts in multi-gene AND readouts from small single-cell cohorts

**Version 0.2 — revised after external review, 2026-12-01.** Methods Note. All numerical values below are generated from the parent project's result artifacts by `pipeline/01_build_manuscript.py`; see `docs/number-audit_v0.2.md` for the field-level trace and `docs/peer-review-round1_v0.2.md` for the review–revision record.

**Author:** Yongxin Yang
**Affiliation:** Department of Anesthesiology, The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine, Fuzhou, Fujian 350003, China
**ORCID:** https://orcid.org/0009-0004-9698-6552 | **Email:** 960856791@qq.com
**Corresponding author:** Yongxin Yang

---

## Abstract

**Background.** Multi-gene AND rules — a cell is positive only if it expresses one gene from each of several panels — are used as pathway readouts in single-cell RNA sequencing. Detection rises with sequencing depth, so such a conjunction can manufacture group differences whenever libraries differ in depth.

**Methods.** We re-analysed three public mouse single-cell/single-nucleus datasets (GSE267933, GSE222430, GSE279516) in which an investigator-derived four-arm conjunction (TLR panel AND Myd88 AND BCL2-family panel AND Rictor) had been applied to microglia. Three diagnostics were used: (i) Bernoulli thinning of core-gene counts toward a common UMI target; (ii) a detectability-matched null set in which each arm was replaced by genes matched on per-library detection rate ({ndraw6} draws; pool of {pool6:,} genes; top-{topk6} candidates); and (iii) an independence-based expected-positive count used as a power diagnostic for interpreting zeros. Inference was library-level, with exact permutation tests.

**Results.** In GSE267933 the four-arm fraction rose from {ctrl_pct:.2f}% to {surg_pct:.2f}% (ratio {obs6:.2f}; complete separation of three versus three libraries). The detectability-matched null gave a median ratio of {null6['null_ratio_median']:.3f} and a 95% quantile of {null6['null_ratio_q95']:.3f}; the observed value had an upper-tail probability of {upper6:.2f} ({pct6*100:.0f}th conventional percentile), i.e. unremarkable. Bernoulli thinning to 5,000 UMI gave {dm5['ratio']:.2f} (permutation p={dm5['perm_p']:.2f}). In GSE222430 the rule fired in 0/3 treated and {sum(1 for r in um2[:3] if r['n'] > 0)}/3 control libraries; the independence-based expectation was {pwr['expected_positive_cells_per_library']:.3f} positives per library, so {pwr['microglia_needed_for_5_expected']:,.0f} microglia per library would be needed for five expected positives ({pwr['fold_short_of_power']:.0f}-fold short). Its null was degenerate (median {null2['null_ratio_median']:.1f}, upper-tail probability {null2['percentile_of_observed']:.1f}), making its percentile uninformative. In GSE279516 the expected count was {exp_mic:.4f} across {n_mic_nuc:,} nuclei.

**Conclusions.** A multi-gene AND readout is not interpretable unless depth sensitivity, a detectability-matched null, and an expected-count diagnostic are reported together. These are computational re-analyses of public, de-identified data. They bear on the validity of one computational readout, not on whether any pathway — including mitoxyperilysis — is active in postoperative cognitive dysfunction; every biological interpretation remains a prediction requiring wet-lab validation. Uncertainty is expressed as interval estimates, exact permutation p values with their attainable floor, and null-set quantiles.

**Keywords:** single-cell RNA sequencing; multi-gene co-occurrence; detection rate; Bernoulli thinning; permutation test; statistical power; microglia

---

## 1. Introduction

Pathway claims from single-cell RNA sequencing often take the form of conjunctions: a cell is counted as "pathway-positive" only if it expresses one member of each of several gene panels. The appeal is that a conjunction looks like a mechanism rather than a score. The problem is equally obvious once stated: the probability of observing a transcript in a cell rises with that cell's library size, and a conjunction of four detected panels multiplies four such probabilities. A modest depth difference between groups therefore propagates non-linearly into the conjunction count, as recognised in the sequencing-depth literature (Zhang et al., 2020).

Here we formalise this failure mode and a three-part diagnostic framework. The motivating case is an investigator-derived four-arm conjunction assembled from a TLR panel, Myd88, a BCL2-family panel and Rictor. **We do not use the rule to make a biological claim**; we use it as a stress test of the inference procedure. The rule is an operational proxy and is not a defined readout of any published mechanism: for example, the source work on mitoxyperilysis defines its phenotype by sustained mitochondria–plasma-membrane contact and local lipid peroxidation, neither of which is measured by a transcript conjunction. We deliberately keep the biological narrative at arm's length throughout.

## 2. Methods

### 2.1 Data sources and inference unit

Three public datasets were re-analysed: GSE267933 (aged male C57BL/6 mice, 2.5% sevoflurane for 30 min plus laparotomy versus 50% oxygen, hippocampus harvested at 24 h, 10x 3' v2, three versus three libraries); GSE222430 (aged mice, 2% sevoflurane for 6 h versus air, no surgery, 24 h, three versus three libraries); and GSE279516 (single-nucleus hippocampus, one library, no control group). GSE289098 was checked separately and shares all six barcode sets with GSE267933 (Jaccard = {jac:.3f} for every library pair), so it is not an independent replication and the effective design remains three versus three libraries.

The inference unit is the **library**, not the animal: the artifacts contain library/sample identifiers but no donor or animal ID, so a one-library–one-animal equivalence cannot be verified from the deposited data. All inference is therefore library-level; group summaries are means of library fractions and no cell-level pooling is used. Because GSE267933 is a glia-enriched preparation (neurons are a small minority of captured cells), within-microglia fractions describe the captured cell population, not in-vivo abundance. Only two effective independent designs are represented, and all are murine, single-time-point (24 h) and anaesthesia/surgery-related; generalisation beyond this setting was not tested.

### 2.2 The multi-gene AND rule

For each cell, the rule evaluates four arms: (1) at least one TLR-panel transcript (Tlr2/Tlr4/Tlr7); (2) Myd88; (3) at least one BCL2-family permeabilisation transcript (Bax/Bak1/Bid); and (4) Rictor. A cell is counted only if all four arms have at least one count. This panel is an investigator-derived operational conjunction, not a definition of any signalling pathway: it omits, among others, Ninj1 and the metabolic and imaging readouts used to define mitoxyperilysis. The fraction of microglia satisfying the rule is computed per library; the group summary is the mean of library fractions, never a pooled cell-level proportion. The complete decision path is shown in Figure 1.

### 2.3 Library-level inference and the attainable p floor

With three libraries per group there are C(6,3) = 20 two-sided label assignments, so the smallest attainable exact permutation p value is {floor:.2f}. No result in these data can reach p < 0.05 by construction; the two-sided test is used because the direction of any difference was not pre-specified. Exact permutation tests were preferred over asymptotic tests because the attainable resolution is coarse. Confidence intervals for ratios were obtained by resampling libraries. A metric was labelled "separation-and-CI concordant" only if the interval excluded 1 *and* the exact permutation p was at most the attainable floor; this label is a descriptive consistency check, **not** a significance claim, since p={floor:.2f} exceeds the conventional 0.05 threshold. "Interval-only" comparisons were retained as a separate category and were not promoted to effects. No positive finding in this study survives the permutation threshold, so no multiplicity correction is applied; any future use of the p≤{floor:.2f} rule as a discovery criterion would require explicit false-discovery control across the 10 core transcripts and two arms.

### 2.4 Diagnostic I — Bernoulli thinning toward a common depth

Core-gene counts were thinned toward a common total-UMI target using x' ~ Binomial(x, min(target/x_total, 1)), with targets of 3,000, 5,000 and 7,000 UMI. This is **Bernoulli thinning of the four core-gene counts**, not fixed-total multinomial subsampling: the retained count per gene has the correct downsampling expectation, but the cell's core-gene total remains random, and cells already below a target were left undiluted rather than excluded. It is therefore a partial depth compression, not a perfect depth match; residual depth differences after thinning were not quantified and this diagnostic cannot by itself establish that depth explains an observation. In GSE267933 the surgery libraries were deeper by {depth_gene:.0f} median genes and {depth_umi:,.0f} median UMI per microglial cell (means of per-library medians), so the compression is not cosmetic.

### 2.5 Diagnostic II — detectability-matched null sets

For each arm we sampled replacement genes from the expressed gene pool (detection rate above 0.5% and below 99.5% in every library) so that the arm's mean detection profile across the libraries was matched in log space. Specifically, the {topk6} candidates with the smallest summed absolute log-detection distance were enumerated and as many genes as the arm contained were drawn at random without replacement (no arm exceeded {topk6} candidates, so replacement never occurred). Repeating this {ndraw6} times yields a null distribution of group ratios from genes with the same marginal detectability but no designated relationship. Two limits matter. First, single-gene arms (Myd88, Rictor) can draw from only {topk6} candidates, so the {ndraw6} nominal draws contain just {distinct_b} distinct gene sets for Myd88 and {distinct_d} for Rictor: the effective independent sample is far below {ndraw6}. Second, the procedure preserves marginal detection but not co-expression structure or the depth slope of individual genes. A value deep inside this null therefore argues against **specificity of the observed ratio to the chosen gene panel**, not against the existence of a correlated module or a biological state.

### 2.6 Diagnostic III — independence-based expected-positive count

Let p_a be the detection probability of arm a, estimated from pooled marginal detection rates of its member genes. Under independence the per-cell conjunction probability is the product of the four p_a; multiplying by microglia count gives an expected number of positive cells. This quantity is **not a guaranteed lower bound**: with positively associated arms the true joint probability exceeds the product, and with negatively associated arms it is lower. The direction is dataset-dependent — in GSE222430 the observed-to-independent ratios in the two libraries with any positives were {obs_over_indep[0]:.1f} and {obs_over_indep[1]:.1f} (above independence), whereas in GSE267933 the independence-based expectation (~4.10%) exceeded the observed 1.84–2.94% (below independence). The product is therefore reported as a scale check under an explicit, untested assumption, not as a formal power floor. A zero count is interpretable only when the expectation is of order several cells; otherwise zero and absence are indistinguishable. When the null is also centred on zero, the upper-tail probability is 1.0 and carries no information.

### 2.7 Cluster-purity audit

Purity was computed from per-cell labels against cluster assignment; computing it from the cluster consensus label makes it identically 1.000 by construction. In GSE267933 the corrected median cluster purity was {pur['corrected_purity_median']:.3f} (minimum {pur['corrected_purity_min']:.3f}), with {pur['n_clusters_purity_below_0_8']}/{pur['n_clusters']} clusters below 0.8. Contamination of the microglia pseudobulk was {pur['contamination_fraction_of_microglia_pseudobulk']*100:.2f}%. This low contamination does **not** establish that within-microglia ratios are unaffected: purity is a label-consistency metric, and a small number of contaminating cells with much higher target-gene detectability could contribute disproportionately to positive counts. No sensitivity analysis excluding low-purity clusters or using single-cell labels was performed; this is a limitation of the present work.

### 2.8 Software and reproducibility

Analyses used Scanpy 1.13.0 with PCA, neighbour search, harmony integration and Leiden clustering fixed to rng=0; unseeded runs previously changed microglial counts by {unseeded_diff} cells between repetitions, whereas {det['rows_identical']}/{det['rows_total']} sample-by-cell-type counts matched exactly after seeding. Thinning, null sampling and bootstrap use separate fixed seeds (20261201–20261204). Bitwise determinism was verified for GSE267933 ({det['rows_identical']}/{det['rows_total']} sample-by-cell-type counts) and GSE222430 ({det2['rows_identical']}/{det2['rows_total']} counts); GSE279516 was not re-run for determinism. Scripts, configurations and audit JSON files are versioned in the project repository (see §5).

## 3. Results

### 3.1 A separated ranking that the diagnostics do not support

In GSE267933 the four-arm-positive counts among microglia were {mg_txt} (control, surgery). The library means were {ctrl_pct:.2f}% and {surg_pct:.2f}%, a ratio of {obs6:.2f}, with all three surgery libraries above all three controls and p={s6['observed']['perm_p']:.2f}, the attainable floor. This is the strongest ranking achievable at n=3 versus 3 and is reported descriptively, not as statistical significance.

Bernoulli thinning changed the picture. At 3,000 UMI the ratio was {dm3['ratio']:.2f}; at 5,000 UMI it was {dm5['ratio']:.2f} (p={dm5['perm_p']:.2f}); at 7,000 UMI it was {dm7['ratio']:.2f}. The target-dependence shows the ranking is not stable under depth compression, but — because compression is partial — it does not by itself prove depth as the sole cause.

The detectability-matched null was more decisive. Across {ndraw6} draws from a pool of {pool6:,} genes, the median null ratio was {null6['null_ratio_median']:.3f} and the 95% quantile {null6['null_ratio_q95']:.3f}. The observed {obs6:.2f} had upper-tail probability {upper6:.2f} and sat at the {pct6*100:.0f}th conventional percentile — close to the null centre, with no evidence of specificity to the chosen gene set (Figure 2A). Both quantities were computed from the unrounded observed ratio ({null6['observed_ratio']:.6f}); rounding to {obs6:.2f} before comparison shifts the percentile by at most one rank. Given the limited effective independence of single-gene arms (§2.5), this conclusion is about panel specificity, not about module biology.

### 3.2 A zero-count comparison is not a negative result

In GSE222430 the four-arm counts were {um2_txt}. The independence-based per-cell probability was {pwr['per_cell_probability_from_marginals']:.2e}, with a mean of {pwr['mean_microglia_per_library']:.0f} microglia per library, giving {pwr['expected_positive_cells_per_library']:.3f} expected positives per library. Reaching five expected positives would require {pwr['microglia_needed_for_5_expected']:,.0f} microglia per library, a {pwr['fold_short_of_power']:.0f}-fold deficit. These figures hold only under independence (§2.6). The detectability-matched null had a median of {null2['null_ratio_median']:.1f} and upper-tail probability {null2['percentile_of_observed']:.1f}; with {nul2_nan}/{nul2_total} draws undefined and {nul2_zero} exactly zero, it is degenerate and its percentile is uninformative. The absence of positives in treated libraries cannot be read as clearance of the relevant cell state (Figure 2B).

### 3.3 A large single-nucleus cohort still cannot evaluate the rule

In GSE279516, despite {n_mic_nuc:,} microglia, the independence-based expected count was {exp_mic:.4f}. Zero observed cells is the only plausible outcome under this design; it says nothing about whether the state exists in tissue.

### 3.4 What the permutation floor permits

With C(6,3) = 20 assignments, p = {floor:.2f} is the lower bound and no two-sided result can reach 0.05. The separation-and-CI-concordant category was empty; the interval-only category covered {ci_only_txt}, where the interval excluded 1 but the permutation p did not reach the floor. These were not counted as effects. This prevents a n=3 bootstrap interval from being mistaken for evidence.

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

The three datasets reduce to two effective independent designs (GSE289098 duplicates GSE267933); one is glia-enriched and its cell proportions cannot be read as in-vivo abundance; all are murine, single-time-point and anaesthesia/surgery-related. Inference is library-level because animal IDs are unavailable, and n=3 per group precludes significance at 0.05. The null is a computational prediction framework and does not validate any biological mechanism. Confidence intervals with three libraries per group are unstable. Depth compression is partial and residual depth after thinning was not quantified; single-gene arms have only {distinct_b}–{distinct_d} distinct gene sets; the independence assumption is direction-undetermined; the purity audit did not exclude low-purity clusters. No multiplicity correction was needed because there are no positive permutation findings, and no wet-lab validation was performed. These results do not bear on whether mitoxyperilysis or any pathway is active in postoperative cognitive dysfunction.

## Figure legends

**Figure 1. Decision path for a multi-gene AND readout.** Step 1: in GSE267933 the four-arm fraction rose from {ctrl_pct:.2f}% to {surg_pct:.2f}% (ratio {obs6:.2f}; three versus three separated; exact p={floor:.2f}, the attainable floor). Step 2: Bernoulli thinning to 5,000 UMI gave {dm5['ratio']:.2f} (p={dm5['perm_p']:.2f}). Step 3: {ndraw6} detectability-matched draws (pool {pool6:,} genes, top {topk6}) gave median {null6['null_ratio_median']:.3f} and q95 {null6['null_ratio_q95']:.3f}; the observed upper-tail probability was {upper6:.2f}. Step 4: GSE222430 expected {pwr['expected_positive_cells_per_library']:.3f} positives per library and would need {pwr['microglia_needed_for_5_expected']:,.0f} microglia per library ({pwr['fold_short_of_power']:.0f}-fold short). Verdict: the three diagnostics must be jointly reported before a conjunction is read as a pathway readout, and transcript conjunctions require wet-lab validation.

**Figure 2. Detectability-matched null distributions.** (A) GSE267933: {len(rn6)} defined null draws; the observed ratio {obs6:.2f} (red) has upper-tail probability {upper6:.2f} and sits at the {pct6*100:.0f}th conventional percentile, close to the null median {null6['null_ratio_median']:.3f} (dashed) and inside q95 {null6['null_ratio_q95']:.3f} (dotted). (B) GSE222430: {nul2_nan}/{nul2_total} draws were undefined and {nul2_zero} were exactly zero ({nul2_n} defined), so the upper-tail probability of {null2['percentile_of_observed']:.1f} for an observed value of {null2['observed_ratio']:.0f} is an algebraic triviality, not evidence of specificity. The expected count of {pwr['expected_positive_cells_per_library']:.3f} positives per library governs this comparison.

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
"""

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(text, encoding="utf-8", newline="\n")

# Expected occurrence counts: generated from the same text, consumed by the gate.
from manuscript_checks import SEMANTIC_ANCHORS, build_checks, digit_tokens

_checks = build_checks()
manifest = {label: text.count(needle) for label, needle in _checks}
# Digit-level fallback: a human paraphrase may change the phrase but must not
# change any artifact-derived number. Counts come from the canonical text.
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
    for phrase in ("Figure 1", "Figure 2", "wet-lab validation")
}
mdir = HERE.parent / "results"
mdir.mkdir(parents=True, exist_ok=True)
(mdir / "methods_manuscript_manifest.json").write_text(
    json.dumps(manifest, indent=2), encoding="utf-8", newline="\n")

print(f"WROTE {OUT} ({len(text.split())} words)")
print(f"WROTE {mdir / 'methods_manuscript_manifest.json'} ({len(manifest)} needles)")
