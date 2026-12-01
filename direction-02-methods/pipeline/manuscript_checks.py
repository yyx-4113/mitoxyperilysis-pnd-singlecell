#!/usr/bin/env python3
"""Single source of truth for manuscript consistency checks.

Imported by 01_build_manuscript.py (to emit the expected-count manifest) and by
02_gate_manuscript.py (to validate). All expected values come from artifacts.

v0.2 (post peer review): corrected the percentile definition. Artifact field
``percentile_of_observed`` is the UPPER-TAIL probability P(null >= observed),
not the conventional percentile P(null < observed). The manuscript now reports
both, derived from the artifact and the authoritative null TSV respectively.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
DIR02 = HERE.parent              # direction-02-methods
ROOT = DIR02.parent              # parent project root
RES = ROOT / "results"           # authoritative artifacts
REF = ROOT / "docs" / "verified-references_v0.1.md"
DOC = DIR02 / "docs" / "detection-rate-matched-null-sets_v0.2.md"
MANIFEST = DIR02 / "results" / "methods_manuscript_manifest.json"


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
# Conventional percentile P(null < observed) computed from the authoritative TSV.
with (RES / "GSE267933_null_four_arm.tsv").open(encoding="utf-8") as fh:
    rn6 = [float(r["ratio"]) for r in csv.DictReader(fh, delimiter="\t")
           if r["ratio"] and r["ratio"].strip()]
pct6 = sum(1 for x in rn6 if x < obs6) / len(rn6)
# Effective independence of the null: distinct gene sets per arm (single-gene arms
# draw from only top_k candidates, so 200 nominal draws are NOT 200 distinct sets).
with (RES / "GSE267933_null_four_arm.tsv").open(encoding="utf-8") as fh:
    rows6 = list(csv.DictReader(fh, delimiter="\t"))
distinct_b = len({r["arm_b"] for r in rows6})   # Myd88 arm (single gene)
distinct_d = len({r["arm_d"] for r in rows6})   # Rictor arm (single gene)

ci_only = [g for g in cross["core_genes_detail"]
           if "ci_only" in (g["anaesthesia_call"], g["surgery_call"])]
# v0.2 FIX: report BOTH arms per gene with their ACTUAL call. Earlier text gave
# one p per gene and silently dropped Bid's surgery-arm ci_only call (p=0.30).
# Do not imply both arms are ci_only: Tlr4 surgery is flat (p=0.30).
def _arm(g: dict, arm: str) -> str:
    call = g[f"{arm}_call"]
    p = g[f"{arm}_p"]
    return f"{arm} {call} (p={p:.2f})"


ci_only_txt = "; ".join(
    f"{g['label']} [{_arm(g, 'anaesthesia')}; {_arm(g, 'surgery')}]"
    for g in ci_only)
jac = 1.0 if all(r["jaccard"] == 1.0 for r in dup["per_sample"]) else 0.0

# Independence direction: observed/independent-expectation ratio in GSE222430.
obs_over_indep = sc2["executable_cells"]["observed_over_independent"][:2]


def build_checks() -> list[tuple[str, str]]:
    """(label, exact needle) pairs; every needle is derived from artifacts."""
    return [
        ("title-prefix", "Detection-rate-matched null sets expose depth-driven"),
        ("author-orcid-uri", "https://orcid.org/0009-0004-9698-6552"),
        # Data-availability statement must name a live repository, a tag and a
        # checksum file; "available on request" is not acceptable.
        ("data-availability-url", "github.com/yyx-4113/mitoxyperilysis-pnd-singlecell"),
        ("data-availability-tag", "release tag `v0.2.0`"),
        ("data-availability-manifest", "MANIFEST.sha256"),
        ("gse267933-observed-ratio", f"ratio {obs6:.2f}"),
        ("gse267933-group-percentages", f"from {ctrl_pct:.2f}% to {surg_pct:.2f}%"),
        ("gse267933-null-median", f"median ratio of {n6['null_ratio_median']:.3f}"),
        ("gse267933-null-q95", f"95% quantile {n6['null_ratio_q95']:.3f}"),
        ("gse267933-null-uppertail", f"upper-tail probability {upper6:.2f}"),
        ("gse267933-null-percentile", f"{pct6*100:.0f}th conventional percentile"),
        ("gse267933-null-distinct", f"{distinct_b} distinct gene sets"),
        ("gse267933-thin-3000", f"At 3,000 UMI the ratio was {dm3['ratio']:.2f}"),
        ("gse267933-thin-5000", f"at 5,000 UMI it was {dm5['ratio']:.2f} (p={dm5['perm_p']:.2f})"),
        ("gse267933-thin-7000", f"at 7,000 UMI it was {dm7['ratio']:.2f}"),
        ("gse267933-depth-genes", f"{s6['depth']['median_genes_diff_surgery_minus_control']:.0f} median genes"),
        ("gse267933-depth-umi", f"{s6['depth']['median_umi_diff']:,.0f} median UMI"),
        ("gse267933-null-draws", f"{n6['n_draws']} draws"),
        ("gse267933-null-pool", f"pool of {n6['pool_size']:,} genes"),
        ("gse267933-null-topk", f"the {n6['top_k']} candidates with the smallest"),
        ("perm-floor", f"smallest attainable exact permutation p value is {s6['observed']['min_attainable_p']:.2f}"),
        ("gse222430-expected", f"giving {pwr['expected_positive_cells_per_library']:.3f} expected positives"),
        ("gse222430-needed", f"{pwr['microglia_needed_for_5_expected']:,.0f} microglia per library"),
        ("gse222430-fold", f"a {pwr['fold_short_of_power']:.0f}-fold deficit"),
        ("gse222430-null-median", f"median of {n2['null_ratio_median']:.1f}"),
        ("gse222430-uppertail", f"upper-tail probability {n2['percentile_of_observed']:.1f}"),
        ("gse222430-direction", f"{obs_over_indep[0]:.1f} and {obs_over_indep[1]:.1f}"),
        ("gse279516-expected", f"{exp_mic:.4f}"),
        ("gse279516-nuclei", f"{n_mic} nuclei"),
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
        ("ref-method-permutation", "doi:10.1007/b138696"),
        ("ref-method-depth", "doi:10.1038/s41467-020-14482-y"),
    ]


def digit_tokens(needle: str) -> list[str]:
    """Numeric tokens inside a needle; derived from artifacts via the needle."""
    return re.findall(r"\d[\d,]*\.?\d*", needle)


# For non-numeric caveat needles, accept any paraphrase that keeps the required
# semantic anchors. Each anchor must appear at least the stated number of times.
# Counts are derived from the canonical generated manuscript at build time.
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
        # Semantic fallback for non-numeric caveats (paraphrase-tolerant).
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
    return failures
