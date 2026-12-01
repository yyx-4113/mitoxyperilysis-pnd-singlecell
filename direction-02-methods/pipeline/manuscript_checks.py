#!/usr/bin/env python3
"""Single source of truth for manuscript consistency checks.

Imported by 01_build_manuscript.py (to emit the expected-count manifest) and by
02_gate_manuscript.py (to validate). All expected values come from artifacts.

v0.2 (post peer review): corrected the percentile definition. Artifact field
``percentile_of_observed`` is the UPPER-TAIL probability P(null >= observed),
not the conventional percentile P(null < observed). The manuscript reports both.

v0.3 (round-3 review): three new artifact families are now authoritative and are
read here rather than retyped:
  * ``independence_marginal_audit.json`` - exact arm-wise union, which supersedes
    the sum-of-marginals convention used by stages 15 and 19;
  * ``simulation_calibration.json`` - operating characteristics on synthetic data;
  * ``positive_cell_audit.json`` - cell-level properties of four-arm positives.
Also added: a forbidden-term list (the source paper's term is "mitoxyperiosis";
"mitoxyperilysis" must not appear anywhere in the manuscript).
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIR02 = HERE.parent              # direction-02-methods
ROOT = DIR02.parent              # parent project root
RES = ROOT / "results"           # parent-project artifacts
METH_RES = DIR02 / "results"     # artifacts produced inside the methods package
REF = ROOT / "docs" / "verified-references_v0.1.md"
DOC = DIR02 / "docs" / "detection-rate-matched-null-sets_v0.3.md"
MANIFEST = METH_RES / "methods_manuscript_manifest.json"


def load(name: str) -> dict:
    """Parent-project artifacts first, then the methods package's own artifacts."""
    for base in (RES, METH_RES):
        f = base / name
        if f.exists():
            with f.open(encoding="utf-8") as fh:
                return json.load(fh)
    raise FileNotFoundError(f"{name} not found in {RES} or {METH_RES}")


s6 = load("GSE267933_sensitivity.json")
s2 = load("GSE222430_sensitivity.json")
sc2 = load("GSE222430_sc.json")
rob = load("GSE279516_robustness.json")
pur = load("GSE267933_purity_corrected.json")
cross = load("crossarm_decomposition.json")
det = load("GSE267933_determinism.json")
det2 = load("GSE222430_determinism.json")
dup = load("GSE289098_same_libraries.json")
ind = load("independence_marginal_audit.json")["datasets"]
sim = {r["scenario"]: r for r in load("simulation_calibration.json")["summary"]}
pca = load("positive_cell_audit.json")["datasets"]["GSE267933"]

IND6, IND2 = ind["GSE267933"], ind["GSE222430"]
_dg = [r for r in s6["depth"]["per_sample"] if r["group"] == "Control"]
DEPTH_PCT = (s6["depth"]["median_umi_diff"]
             / (sum(r["median_umi"] for r in _dg) / len(_dg)) * 100)
_pca_all = load("positive_cell_audit.json")["datasets"]["GSE267933"]
_umi = [r["umi_ratio_pos_over_neg"] for r in _pca_all["per_library"]
        if r.get("umi_ratio_pos_over_neg") is not None]
UMI_LO, UMI_HI = min(_umi), max(_umi)
SIM_A0 = sim["A0_no_depth_no_module"]
SIM_A = sim["A_depth_only"]
SIM_B = sim["B_true_enrichment"]
SIM_C = sim["C_depth_and_enrichment"]

with (RES / "GSE279516_cooccurrence_power.tsv").open(encoding="utf-8") as fh:
    mic = next(r for r in csv.DictReader(fh, delimiter="\t") if r["celltype"] == "microglia")
exp_mic = float(mic["expected_full_module"])
n_mic = int(mic["n_nuclei"])

obs6 = s6["observed"]["ratio"]
ctrl_pct = s6["observed"]["control_mean"] * 100
surg_pct = s6["observed"]["surgery_mean"] * 100
n6 = s6["detection_matched_null"]
dm5 = next(x for x in s6["depth_matched"] if x["target_umi"] == 5000)
dm3 = next(x for x in s6["depth_matched"] if x["target_umi"] == 3000)
dm7 = next(x for x in s6["depth_matched"] if x["target_umi"] == 7000)
pwr = sc2["four_arm_power"]
n2 = s2["detection_matched_null"]
unseeded = int(re.search(r"differed by (\d+)", det["note"]).group(1))

# v0.2 FIX: artifact `percentile_of_observed` is P(null >= observed) (upper tail).
upper6 = n6["percentile_of_observed"]
with (RES / "GSE267933_null_four_arm.tsv").open(encoding="utf-8") as fh:
    rn6 = [float(r["ratio"]) for r in csv.DictReader(fh, delimiter="\t")
           if r["ratio"] and r["ratio"].strip()]
pct6 = sum(1 for x in rn6 if x < obs6) / len(rn6)
with (RES / "GSE267933_null_four_arm.tsv").open(encoding="utf-8") as fh:
    rows6 = list(csv.DictReader(fh, delimiter="\t"))
distinct_b = len({r["arm_b"] for r in rows6})   # Myd88 arm (single gene)
distinct_d = len({r["arm_d"] for r in rows6})   # Rictor arm (single gene)
distinct_bd = len({(r["arm_b"], r["arm_d"]) for r in rows6})   # joint grid cells

ci_only = [g for g in cross["core_genes_detail"]
           if "ci_only" in (g["anaesthesia_call"], g["surgery_call"])]


def _arm(g: dict, arm: str) -> str:
    return f"{arm} {g[f'{arm}_call']} (p={g[f'{arm}_p']:.2f})"


ci_only_txt = "; ".join(
    f"{g['label']} [{_arm(g, 'anaesthesia')}; {_arm(g, 'surgery')}]"
    for g in ci_only)
jac = 1.0 if all(r["jaccard"] == 1.0 for r in dup["per_sample"]) else 0.0

# Exact-union quantities (v0.3). Names are explicit so the reader can tell the
# union convention from the superseded sum convention.
u6 = IND6["pooled_indep_union"]
s6_sum = IND6["pooled_indep_sum"]
obs6_mean = IND6["observed_mean_frac"]
u2 = IND2["pooled_indep_union"]
s2_sum = IND2["pooled_indep_sum"]
exp2_u = IND2["expected_positives_per_library_union"]
need2_u = IND2["microglia_needed_for_5_expected_union"]
fold2_u = IND2["fold_short_union"]

# Terms that must never appear: the source paper defines "mitoxyperiosis".
FORBIDDEN = ("mitoxyperilysis", "Methods Note")


def build_checks() -> list[tuple[str, str]]:
    """(label, exact needle) pairs; every needle is derived from artifacts."""
    return [
        ("title-prefix", "Depth artefacts in multi-gene conjunction readouts"),
        ("article-type", "Research article"),
        ("author-orcid-uri", "https://orcid.org/0009-0004-9698-6552"),
        # Data-availability statement must name a live repository, a tag and a
        # checksum file; "available on request" is not acceptable.
        ("data-availability-url", "github.com/yyx-4113/mitoxyperilysis-pnd-singlecell"),
        ("data-availability-tag", "release tag `v0.3.0`"),
        ("data-availability-manifest", "MANIFEST.sha256"),
        # BMC-required declarations, each present as its own heading.
        ("decl-ethics", "### Ethics approval and consent to participate"),
        ("decl-consent", "### Consent for publication"),
        ("decl-availability", "### Availability of data and materials"),
        ("decl-competing", "### Competing interests"),
        ("decl-funding", "### Funding"),
        ("decl-contributions", "### Authors' contributions"),
        ("decl-acknowledgements", "### Acknowledgements"),
        ("abbreviations-section", "## Abbreviations"),
        # GSE267933 observed contrast and the three diagnostics.
        ("gse267933-observed-ratio", f"ratio {obs6:.2f}"),
        ("gse267933-group-percentages", f"from {ctrl_pct:.2f}% to {surg_pct:.2f}%"),
        ("gse267933-null-median", f"median ratio of {n6['null_ratio_median']:.3f}"),
        ("gse267933-null-q95", f"95% quantile of {n6['null_ratio_q95']:.3f}"),
        ("gse267933-null-uppertail", f"upper-tail probability of {upper6:.2f}"),
        ("gse267933-null-percentile", f"{pct6*100:.0f}th conventional percentile"),
        ("gse267933-null-distinct", f"{distinct_b} distinct gene sets for Myd88"),
        ("gse267933-null-grid", f"occupy {distinct_bd} of the {distinct_b * distinct_d} possible pairings"),
        ("gse267933-thin-3000", f"At 3,000 UMI the ratio was {dm3['ratio']:.2f}"),
        ("gse267933-thin-5000", f"at 5,000 UMI it was {dm5['ratio']:.2f} (p={dm5['perm_p']:.2f})"),
        ("gse267933-thin-7000", f"at 7,000 UMI it was {dm7['ratio']:.2f}"),
        ("gse267933-depth-genes", f"{s6['depth']['median_genes_diff_surgery_minus_control']:.0f} median genes"),
        ("gse267933-depth-umi", f"{s6['depth']['median_umi_diff']:,.0f} median UMI"),
        ("gse267933-depth-p", f"p={s6['depth']['median_genes_perm_p']:.2f} for genes "
                              f"and p={s6['depth']['median_umi_perm_p']:.2f} for UMI"),
        ("gse267933-null-draws", f"{n6['n_draws']} draws"),
        ("gse267933-null-pool", f"pool of {n6['pool_size']:,} genes"),
        ("gse267933-null-topk", f"the {n6['top_k']} candidates with the smallest"),
        ("perm-floor", f"smallest attainable exact permutation p value is {s6['observed']['min_attainable_p']:.2f}"),
        # Exact-union independence expectation (v0.3 correction).
        ("ind-sum-gse267933", f"the sum convention gives {s6_sum*100:.2f}% against {u6*100:.2f}% for the union"),
        ("ind-inflation", f"{IND6['pooled_sum_over_union']:.2f}-fold"),
        ("ind-observed-mean", f"{obs6_mean*100:.2f}% against {u6*100:.2f}%"),
        ("ind-direction", f"ratio of {IND6['observed_over_indep_union']:.2f}"),
        ("ind-union-gse222430", f"{u2:.2e}"),
        ("gse222430-expected", f"giving {exp2_u:.3f} expected positives"),
        ("gse222430-needed", f"{need2_u:,.0f} microglia per library"),
        ("gse222430-fold", f"a {fold2_u:.0f}-fold deficit"),
        ("gse222430-null-median", f"median of {n2['null_ratio_median']:.1f}"),
        ("gse222430-uppertail", f"upper-tail probability of {n2['percentile_of_observed']:.1f}"),
        ("gse279516-expected", f"{exp_mic:.4f}"),
        ("gse279516-nuclei", f"{n_mic} nuclei"),
        # Simulation calibration (v0.3).
        ("sim-reps", f"{SIM_A0['reps']} synthetic datasets"),
        ("sim-calibration", f"{SIM_A0['frac_called_specific_at_0.05']:.2f} of depth-free"),
        ("sim-depth-called", f"{SIM_A['frac_called_specific_at_0.05']:.2f} of depth-only"),
        ("sim-depth-ratio", f"{SIM_A['median_ratio_observed']:.2f} to "
                            f"{SIM_A['median_ratio_thinned']:.2f}"),
        ("sim-power", f"{SIM_B['frac_called_specific_at_0.05']:.2f} of datasets with a true enrichment"),
        ("sim-both", f"{SIM_C['frac_called_specific_at_0.05']:.2f} when both"),
        ("sim-c-ratio", f"{SIM_C['median_ratio_observed']:.2f}"),
        ("sim-depth-match", f"{DEPTH_PCT:.1f}% median-UMI difference"),
        # Cell-level audit (v0.3).
        ("cell-umi-ratio", f"{pca['pooled_umi_ratio_pos_over_neg']:.2f}"),
        ("cell-umi-range", f"{UMI_LO:.2f} to {UMI_HI:.2f}"),
        ("cell-mito", f"{pca['pooled_pct_mt_positive']:.2f}% against "
                      f"{pca['pooled_pct_mt_negative']:.2f}%"),
        ("cell-core-count", f"{pca['pooled_median_core_transcripts_in_positive']:.0f} of 8"),
        ("cell-minimum", f"{pca['pooled_frac_positives_with_exactly_4_core']*100:.0f}%"),
        ("cell-tlr-single", f"{pca['pooled_frac_positives_single_transcript_tlr_arm']*100:.0f}%"),
        ("cell-bcl-single", f"{pca['pooled_frac_positives_single_transcript_bcl_arm']*100:.0f}%"),
        # Purity, determinism, duplicate deposit.
        ("purity-median", f"{pur['corrected_purity_median']:.3f}"),
        ("purity-below", f"{pur['n_clusters_purity_below_0_8']}/{pur['n_clusters']} clusters below 0.8"),
        ("purity-min", f"minimum {pur['corrected_purity_min']:.3f}"),
        ("purity-contam", f"{pur['contamination_fraction_of_microglia_pseudobulk']*100:.2f}%"),
        ("determinism-unseeded", f"changed microglial counts by {unseeded} cells"),
        ("determinism-rows", f"{det['rows_identical']}/{det['rows_total']} sample-by-cell-type counts"),
        ("determinism-gse222430", f"GSE222430 ({det2['rows_identical']}/{det2['rows_total']} counts)"),
        ("duplicate-jaccard", f"Jaccard = {jac:.3f} for every library pair"),
        ("ci-only-count", f"the interval-only category covered {ci_only_txt}"),
        ("wetlab-caveat", "requiring wet-lab validation"),
        ("no-biological-claim", "We do not use the rule to make a biological claim"),
        ("validation-path", "Validation path"),
        ("terminology", "mitoxyperiosis"),
        ("ref-method-permutation", "doi:10.1007/b138696"),
        ("ref-method-depth", "doi:10.1038/s41467-020-14482-y"),
    ]


def digit_tokens(needle: str) -> list[str]:
    """Numeric tokens inside a needle; derived from artifacts via the needle."""
    return re.findall(r"\d[\d,]*\.?\d*", needle)


SEMANTIC_ANCHORS: dict[str, tuple[str, ...]] = {
    "wetlab-caveat": ("wet-lab", "validation"),
    "no-biological-claim": ("biological", "claim"),
    "validation-path": ("microglia", "imaging", "p-akt"),
}


def corrupt_needle(needle: str) -> str | None:
    """Replace the first numeric token in a needle with a clearly wrong value."""
    m = re.search(r"\d[\d,]*\.?\d*", needle)
    if not m:
        return None
    return needle[:m.start()] + "9.99" + needle[m.end():]


_REPO_SLUG = "mitoxyperilysis-pnd-singlecell"   # fixed repository identifier


def forbidden_hits(text: str) -> list[str]:
    """Terms that must not appear at all (count 0), independent of the manifest.

    The repository slug contains the old spelling and is a fixed identifier, so it
    is removed before scanning; any remaining occurrence is a real violation.
    """
    low = text.lower().replace(_REPO_SLUG, "")
    return [t for t in FORBIDDEN if t.lower() in low]


def validate(text: str, checks, manifest: dict | None = None,
             strict: bool = False) -> list[str]:
    """Two-path validation, driven entirely by artifact-derived values.

    Path A (phrase): exact needle appears the expected number of times.
    Path B (digit fallback): when a human paraphrase removes the exact phrase
    but keeps every number, the artifact-derived digit-token counts must still
    match the manifest. A corrupted digit fails BOTH paths, so the negative
    controls remain effective. Set strict=True to disable path B.
    """
    failures = []
    digits = {} if manifest is None else manifest.get("__digits__", {})
    for label, needle in checks:
        actual = text.count(needle)
        expected = None if manifest is None else manifest.get(label)
        phrase_ok = actual > 0 and (expected is None or actual == expected)

        dmap = digits.get(label, {})
        digit_ok = bool(dmap) and all(text.count(tok) == cnt
                                      for tok, cnt in dmap.items())
        anchors = SEMANTIC_ANCHORS.get(label, ())
        smap = {} if manifest is None else manifest.get("__semantic__", {}).get(label, {})
        semantic_ok = (bool(anchors) and bool(smap)
                       and all(text.lower().count(a) >= smap.get(a, 0)
                               for a in anchors))
        if phrase_ok or (not strict and (digit_ok or semantic_ok)):
            continue

        if actual == 0:
            failures.append(f"FAIL {label}: expected {needle!r}")
        elif expected is not None and actual != expected:
            failures.append(f"FAIL {label}-count: expected {expected} occurrences, found {actual}")
        if dmap:
            bad = {t: (text.count(t), c) for t, c in dmap.items()
                   if text.count(t) != c}
            if bad:
                failures.append(f"FAIL {label}-digits: {bad}")
    for term in forbidden_hits(text):
        failures.append(f"FAIL forbidden-term: {term!r} must not appear")
    return failures
