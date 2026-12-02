# mitoxyperilysis-pnd-singlecell

Reproducibility package for a computational assessment of the **mitoxyperiosis** (mitochondria–plasma-membrane contact → local lipid peroxidation → membrane lysis) hypothesis in murine models of perioperative neurocognitive disorder (PND), and for a methods note on why multi-gene AND readouts in small single-cell cohorts can report effects that do not exist.

**Status: v0.4.0 (2026-12-03).** Public re-analysis only. No new data were generated. No wet-lab experiment was performed. The Chinese working log is preserved verbatim in [`README.zh.md`](README.zh.md).

---

## Headline results

| Stage | Data | Outcome |
|---|---|---|
| Bulk signature transfer | GSE235046-derived MPS-v0 signature → human bulk PND cohorts | Not supported (FDR 0.218) |
| Human single-nucleus | GSE339068 / snRNA | Assay not informative for this signature (low cytoplasmic/mitochondrial transcript detection) |
| Mouse single-nucleus, with control | GSE267933 (3 vs 3 libraries) | Within-microglia core transcripts flat (9/10 CI includes 1); the one "positive" (four-arm executable cells, 1.84% → 2.94%) is explained by sequencing depth |
| Anaesthesia-only arm | GSE222430 (3 vs 3 libraries) | Module flat; zero four-arm cells but expected positives are 0.064 per library → the zero is not a negative |
| Duplicate-deposit check | GSE289098 vs GSE267933 | Same six libraries (Jaccard = 1.000), so **not** an independent replication |

The methods note (`direction-02-methods/`) formalises the third and fourth rows: a four-arm conjunction is depth-sensitive, the apparent group difference survives no depth-matched control, and the detectability-matched null puts the observed ratio at the 54th conventional percentile. Three diagnostics are proposed and implemented: Bernoulli thinning to a common UMI target, a detectability-matched null set, and an expected-positive count computed from the exact arm-wise union. From v0.3 the note also reports the operating characteristics of the three diagnostics on synthetic data with known ground truth (6% false calls under a depth-only artefact, 96% detection of a real enrichment) and a cell-level audit showing that the positives are the deeper cells within each library and that 66% of them rest on a single BCL-family transcript.

## What is **not** claimed

- This is not evidence that mitoxyperilysis is absent from PND, nor that it is present. A transcript conjunction does not measure membrane contact, lipid peroxidation or mTORC2 activity.
- The MPS-v0 signature is a derived proxy, not a validated biomarker. The source paper published no gene set and no code.
- No causal claim is made anywhere in this repository. All outputs are predictions; any mechanistic reading requires imaging, lipid-peroxidation and phospho-AKT(S473) experiments, and genetic perturbation (see the validation path in the methods note, §3.5).
- The mouse transcript proportions describe captured cells, not in-vivo abundance: GSE267933 is a glia-enriched preparation.

## Repository layout

| Path | Contents |
|---|---|
| `direction-02-methods/` | **Methods note** (manuscript, figures, audit ledger, peer-review record) + its own generation and gate pipeline |
| `pipeline/` | Upstream analysis, stages 0–7 (`00_*` … `24_*`), plus per-stage consistency gates |
| `results/` | Derived artifacts: per-stage JSON, null-set TSV, pseudobulk tables, cell metadata |
| `docs/` | Framework, capability verdicts, stage documents, verified reference ledger (DOI/GEO), publication decision memo |
| `direction-01-mito-pm-contact/` | Imaging/protocol design track for the membrane-contact readout (no primary data) |
| `config/central_config.yaml` | Central paths, thresholds, seeds |
| `figures/` | Project-level figures |
| `MANIFEST.sha256` | SHA-256 of every tracked artifact and figure; regenerate with `tools/make_manifest.py` |
| `data/` | **Not in the repository** (2.8 GB raw GEO downloads). Re-fetch per the commands below. |

## Reproduction

### A. Methods note only — no raw data required

Every number in the manuscript is generated from artifacts already in `results/`. Nothing is typed by hand.

```bash
cd direction-02-methods
python pipeline/01_build_manuscript.py   # writes docs/detection-rate-matched-null-sets_v0.4.md
python pipeline/02_gate_manuscript.py    # 74/74 checks; 74/74 phrase + 89/89 digit negative controls
python pipeline/03_figures.py            # Figure 1 (decision path), Figure 2 (nulls), Figure 3 (calibration)
python pipeline/04_gate_figures.py       # 52/52 checks; 44/44 negative controls
python pipeline/07_format_check.py       # per-journal word/format compliance
python pipeline/11_build_submission_package.py  # submission/ : .docx + cover letter + figures + zip
```

Two further scripts test the tests themselves:

```bash
python pipeline/05_negative_controls_e2e.py   # mutates files on disk, real gate must fail, auto-restores
python pipeline/06_false_positive_probe.py    # 14 semantics-preserving paraphrases must PASS; a wrong digit must FAIL
```

### B. Full pipeline from GEO

Raw matrices are downloaded from GEO (accessions listed in each stage document under `docs/`) into `data/`, which is excluded from version control. Then, from the repository root:

```bash
python pipeline/00_verify_inputs.py config/central_config.yaml
"/c/Program Files/R/R-4.4.3/bin/Rscript.exe" pipeline/01_build_mps_signature.R config/central_config.yaml
python pipeline/15_gse267933_sc.py               config/central_config.yaml
python pipeline/16_gse267933_sensitivity.py      config/central_config.yaml
python pipeline/19_gse222430_sc.py               config/central_config.yaml
python pipeline/20_gse222430_sensitivity.py      config/central_config.yaml
python pipeline/21_crossarm_decomposition.py     config/central_config.yaml
python pipeline/18_gate_gse267933.py             # 66/66
python pipeline/24_gate_gse222430.py             # 65/65
```

Scripts must be run with the repository root as the working directory (the config uses workspace-relative paths, which also avoids Windows C-locale failures on non-ASCII paths).

## Software versions used

| Component | Version |
|---|---|
| Python | 3.13.14 |
| Scanpy | 1.13.0 (PCA, neighbours, harmony, Leiden; `rng=0`) |
| NumPy / pandas / matplotlib | 2.5.4 / 3.1.1 / 3.11.1 |
| R | 4.4.3 (signature construction only) |

Seeds are fixed per module: thinning, null sampling and bootstrap use 20261201–20261204. Bitwise determinism was verified for GSE267933 (48/48 sample-by-cell-type counts) and GSE222430 (54/54); GSE279516 was not re-run.

## Caveats that change the reading of the results

1. **Zero is not a negative.** In GSE222430 the expected number of four-arm-positive microglia is 0.075 per library; 18,473 microglia per library would be needed for five expected positives (66-fold deficit). In GSE279516 the expectation is 0.0092 across 371 nuclei.
2. **Depth drives the conjunction.** Thinning to 5,000 UMI moves the GSE267933 ratio from 1.60 to 0.97 (p = 0.90).
3. **Not an independent replication.** GSE289098 and GSE267933 share all six barcode sets.
4. **Inference unit is the library.** No donor or animal identifier exists in the deposited data, so library-level inference is the strongest defensible unit; `n = 3` per group caps the attainable exact permutation p at 0.10.
5. **Only two effective designs**, both murine, single time-point (24 h), anaesthesia/surgery-related. Generalisation is untested.
6. **snRNA under-detects** cytoplasmic and mitochondrial transcripts; the human arm is a detection-floor statement, not a biological negative.
7. **Purity was corrected after a bug**: the deposited cluster purity column was constant 1.000; corrected median 0.931, minimum 0.312, 10/27 clusters below 0.8. Contamination of the microglial pseudobulk is 1.57%.
8. Human symbols are uppercased mouse symbols without 1:1 orthology verification; cross-species interpretation is limited.
9. No institutional review board approval was required: all data are public and de-identified. Any prospective animal or human work designed from these findings needs separate ethical approval.

## Data availability

Source data: NCBI GEO accessions GSE235046, GSE279516, GSE267933, GSE289098, GSE222430, GSE339068, GSE215410, GSE60361. Raw matrices are not redistributed here; download links and per-file checksums are given in the stage documents.

Derived artifacts, figures, manuscript source and audit ledgers are in this repository at tag `v0.4.0`; `MANIFEST.sha256` lists SHA-256 checksums for every tracked file and can be regenerated with:

```bash
python tools/make_manifest.py
```

## Citation, licence, contact

Citation metadata is in [`CITATION.cff`](CITATION.cff). Code and derived data are released under the MIT licence ([`LICENSE`](LICENSE)); the manuscript text is the author's.

**Yongxin Yang** — Department of Anesthesiology, The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine, Fuzhou, Fujian 350003, China. ORCID [0009-0004-9698-6552](https://orcid.org/0009-0004-9698-6552). 960856791@qq.com.

Verification statement for the author's own checks: [`author_verification_statement.md`](author_verification_statement.md). Deposit procedure: [`GITHUB_DEPOSIT_SOP.md`](GITHUB_DEPOSIT_SOP.md).
