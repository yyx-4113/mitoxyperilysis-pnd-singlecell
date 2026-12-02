# Author verification statement

**Repository:** https://github.com/yyx-4113/mitoxyperilysis-pnd-singlecell
**Tag covered by this statement:** `v0.4.0` (2026-12-03)
**Manuscript covered:** `direction-02-methods/docs/detection-rate-matched-null-sets_v0.4.md`

## 1. Identity and affiliation (as they must appear in any submission system)

| Field | Value |
|---|---|
| Name | Yongxin Yang |
| Degree to be printed | **Bachelor of Medicine (B.M.)** — no MD, no PhD, no MSc; the author holds no postgraduate degree |
| Affiliation | Department of Anesthesiology, The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine, Fuzhou, Fujian 350003, China |
| ORCID | 0009-0004-9698-6552 |
| Email | 960856791@qq.com |
| Authorship | Single author; no co-authors, no ghost authorship, no gift authorship |

If any submission system auto-fills "Yongxin Yang, MD" or "PhD", that field must be deleted rather than left as generated.

## 2. What the author verified, and how

Every numerical value in the manuscript is produced by `direction-02-methods/pipeline/01_build_manuscript.py` from files in `results/`; no value is typed by hand. Verification is machine-checked, not asserted:

| Check | Command | Result at this tag |
|---|---|---|
| Manuscript numbers vs artifacts | `python pipeline/02_gate_manuscript.py` | 43/43 checks pass |
| Negative controls, phrase level | same script | 43/43 needles reject a single-instance corruption |
| Negative controls, digit level | same script | 59/59 artifact digits reject corruption |
| Figure audit ledger vs artifacts | `python pipeline/04_gate_figures.py` | 34/34 pass, 28/28 negative controls |
| Tampering on disk is caught | `python pipeline/05_negative_controls_e2e.py` | 4/4 mutations rejected, files auto-restored |
| Correct text is not rejected | `python pipeline/06_false_positive_probe.py` | 14/14 semantics-preserving paraphrases pass; a wrong digit fails |
| Journal format limits | `python pipeline/07_format_check.py` | BMC Bioinformatics profile: compliant (abstract 335/350, 4/4 headings, 7 keywords) |
| Checksums | `python tools/make_manifest.py --check` | 224 files match |

## 3. Errors the author found and corrected during verification

These are recorded because they were real, not cosmetic:

1. **Percentile direction.** The artifact field `percentile_of_observed` is the upper-tail probability P(null ≥ observed), not the conventional percentile P(null < observed). The earlier text called 0.46 "the 46th percentile"; the correct conventional percentile is the 54th. Both are now reported, and the distinction is stated in §2.5.
2. **Under-reported interval-only calls.** Three gene-arm comparisons produced confidence intervals excluding 1 without passing the permutation gate; the earlier text named two. Both arms of each gene are now labelled with their actual call.
3. **Thinning description.** The text claimed exact multinomial subsampling; the implementation is Bernoulli thinning of core-gene counts with sampling probability capped at 1, so shallow cells are retained rather than dropped. The text now describes the implementation, and the limitation is stated.
4. **Contamination inference.** "1.57% contamination, therefore the ratio is unaffected" was a non sequitur and has been removed; corrected purity median 0.931, minimum 0.312, 10/27 clusters below 0.8 are now reported.
5. **Inference unit.** The deposited data contain library identifiers but no donor or animal identifier, so the text says library-level, not animal-level.
6. **Determinism scope.** The text claimed only GSE267933 had a determinism artifact; GSE222430 also has one (54/54 sample-by-cell-type counts). Corrected.
7. **Reference count.** Nine references, not twenty-one as stated verbally during drafting; the count is now produced by script.

## 4. What the author did **not** verify

- **No wet-lab experiment was performed.** No imaging of mitochondria–plasma-membrane contact, no lipid-peroxidation measurement, no phospho-AKT(S473) blot, no genetic perturbation. Every mechanistic reading in the manuscript is labelled a prediction.
- **No third party has independently reproduced the analysis.** Self-consistency (gates) is not independent replication; the gates verify that text matches artifacts, not that the statistical choices are the best available.
- **No independent replication dataset exists in this package.** GSE289098 shares all six barcode sets with GSE267933, so it is the same libraries and is treated as such.
- **One journal fact remains unverified** and is registered as such: whether the country-tiered APC pilot gives China a tier below the USD 3,090 list price, and whether the journal imposes a main-text limit. The list APC, the 2025 impact factor, the article-type list and the submission entry point were read from the publisher's own pages on 2026-12-03 and are recorded in `direction-02-methods/docs/journal-recommendation_v0.4.md`. No impact factor, quartile or indexing claim in the repository was taken from memory.

## 5. Data availability statement accuracy

The manuscript's Declarations section points to this repository, the tag `v0.4.0`, and `MANIFEST.sha256`. At the time of this statement:

- the repository is public and the tag exists;
- `MANIFEST.sha256` is generated by script and passes `--check`;
- raw GEO matrices are **not** redistributed, and §5 says so instead of implying otherwise;
- there is no Zenodo DOI, and none is claimed.

## 6. Declaration

I prepared the analyses, the text and this package myself. The values in the manuscript were not selected after seeing the results in a way that favours a positive claim; the two supported-looking findings (the four-arm fraction rising, and zero positives in the anaesthesia arm) are both reported as artefacts of depth and of power, respectively. I have no competing interests and no funding to declare for this work.

**Yongxin Yang**, 2026-12-01
