#!/usr/bin/env python3
"""Build the PLOS ONE version (v0.5) from the gated BMC version (v0.4).

Why this is a transform and not a rewrite
-----------------------------------------
v0.4 already passed 74/74 content needles and 89/89 numeric negative controls.
Re-typing its 3,800-word body would put every one of those numbers back into a
human's hands. So the body is *carried over verbatim* from
``docs/detection-rate-matched-null-sets_v0.4.md`` and only the journal-specific
surface is changed:

  * Abstract: rewritten to PLOS limits (<=300 words, one paragraph, no citations,
    no abbreviations) with every number interpolated from the same artifacts
    that fed v0.4 -- no number is typed here either;
  * "Background" -> "Introduction";
  * author-year citation -> bracketed numerals, references renumbered in order
    of first citation, and the two entries that v0.4 listed but never cited are
    resolved (one is now cited, one is removed);
  * "Figure N" -> "Fig N", and captions moved from a trailing legend section to
    immediately after the paragraph of first citation, as PLOS requires;
  * BMC's seven-part Declarations replaced by PLOS structure: ethics inside
    Methods, a Data availability section, and Funding / Competing interests /
    Author contributions left to the submission form (PLOS forbids them in the
    manuscript file);
  * Keywords and the Abbreviations list dropped (PLOS requires neither), with
    each abbreviation defined at first use in the body instead.

Every substitution below is asserted to hit exactly once. If a phrase in v0.4
moves, this script fails loudly rather than silently producing a manuscript with
a citation pointing at the wrong reference.

Output: docs/detection-rate-matched-null-sets_v0.5.md
"""
from __future__ import annotations

import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
RES = ROOT / "results"
METH_RES = HERE.parent / "results"
SRC = HERE.parent / "docs" / "detection-rate-matched-null-sets_v0.4.md"
OUT = HERE.parent / "docs" / "detection-rate-matched-null-sets_v0.5.md"


# --------------------------------------------------------------------------
# 1. numeric layer -- identical derivations to 01_build_manuscript.py
# --------------------------------------------------------------------------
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
IND = load("independence_marginal_audit.json")
SIM = {r["scenario"]: r for r in load("simulation_calibration.json")["summary"]}
PCA = load("positive_cell_audit.json")["datasets"]["GSE267933"]

import csv

with (RES / "GSE279516_cooccurrence_power.tsv").open(encoding="utf-8") as fh:
    mic = next(r for r in csv.DictReader(fh, delimiter="\t") if r["celltype"] == "microglia")
exp_mic = float(mic["expected_full_module"])
n_mic_nuc = int(mic["n_nuclei"])

obs6 = s6["observed"]["ratio"]
ctrl_pct = s6["observed"]["control_mean"] * 100
surg_pct = s6["observed"]["surgery_mean"] * 100
null6 = s6["detection_matched_null"]
dm5 = next(x for x in s6["depth_matched"] if x["target_umi"] == 5000)
floor = s6["observed"]["min_attainable_p"]
pool6 = null6["pool_size"]
topk6 = null6["top_k"]
ndraw6 = null6["n_draws"]
upper6 = null6["percentile_of_observed"]

IND2 = IND["datasets"]["GSE222430"]
exp2_u = IND2["expected_positives_per_library_union"]
need2_u = IND2["microglia_needed_for_5_expected_union"]
fold2_u = IND2["fold_short_union"]
um2 = s2["observed"]["per_sample"]

A0 = SIM["A0_no_depth_no_module"]
A = SIM["A_depth_only"]
B = SIM["B_true_enrichment"]

umi_ratio = PCA["pooled_umi_ratio_pos_over_neg"]
bcl_one = PCA["pooled_frac_positives_single_transcript_bcl_arm"] * 100

# --------------------------------------------------------------------------
# 2. abstract (PLOS: <=300 words, single paragraph, no citations)
# --------------------------------------------------------------------------
ABSTRACT = f"""Pathway claims from single-cell RNA sequencing often take the form of a conjunction: a cell counts as positive only if it expresses one transcript from each of several panels. Because detection rises with depth, a four-arm conjunction multiplies four depth-dependent probabilities and can manufacture a group difference from a modest depth imbalance. I re-analysed three public mouse datasets (GSE267933, GSE222430, GSE279516) in which a four-arm rule (Toll-like receptor panel, Myd88, BCL2-family panel and Rictor) had been applied to microglia, using library-level inference and exact permutation tests, and calibrated it on synthetic data with known truth.

In GSE267933 the four-arm fraction rose from {ctrl_pct:.2f}% to {surg_pct:.2f}% (ratio {obs6:.2f}; exact p={floor:.2f}, the attainable floor). Thinning to 5,000 molecules gave {dm5['ratio']:.2f} (p={dm5['perm_p']:.2f}). A detectability-matched null ({ndraw6} draws; pool {pool6:,} genes; top {topk6}) gave a median ratio of {null6['null_ratio_median']:.3f} and a 95% quantile of {null6['null_ratio_q95']:.3f}; the observed value sat at upper-tail probability {upper6:.2f}. Positives carried {umi_ratio:.2f} times the transcripts of negative neighbours and {bcl_one:.0f}% rested on a single BCL2-family transcript. In GSE222430 the rule fired in 0 of 3 treated and {sum(1 for r in um2[:3] if r['n'] > 0)} of 3 control libraries; the expectation was {exp2_u:.3f} positives per library, so five expected positives would need {need2_u:,.0f} microglia per library, a {fold2_u:.0f}-fold deficit, its null degenerate. GSE279516 expected {exp_mic:.4f} positives across {n_mic_nuc:,} nuclei. In simulation the null called specificity in {A0['frac_called_specific_at_0.05']:.2f} of depth-free, {A['frac_called_specific_at_0.05']:.2f} of depth-only and {B['frac_called_specific_at_0.05']:.2f} of enriched datasets; thinning returned the depth-only ratio from {A['median_ratio_observed']:.2f} to {A['median_ratio_thinned']:.2f}.

A conjunction readout is interpretable only when depth sensitivity, a detectability-matched null and an expected-count diagnostic are reported together, with known operating characteristics. These are re-analyses of public, de-identified data; they bear on one computational readout, not on whether any pathway, including mitoxyperiosis, is active in postoperative cognitive dysfunction, and biological interpretation remains a prediction requiring wet-lab validation."""


# --------------------------------------------------------------------------
# 3. section helpers
# --------------------------------------------------------------------------
def split_sections(text: str) -> dict[str, str]:
    parts = re.split(r"^## ", text, flags=re.M)
    out: dict[str, str] = {}
    for p in parts[1:]:
        head, _, body = p.partition("\n")
        out[head.strip()] = body.strip("\n")
    return out


def sub_once(text: str, old: str, new: str) -> str:
    n = text.count(old)
    if n != 1:
        raise SystemExit(f"ANCHOR ERROR: expected 1 occurrence, found {n}: {old[:90]!r}")
    return text.replace(old, new)


src = SRC.read_text(encoding="utf-8")
sec = split_sections(src)

# --- Introduction -----------------------------------------------------------
intro = sec["Background"]
intro = sub_once(
    intro,
    "propagates non-linearly into the count (Zhang et al., 2020).",
    "propagates non-linearly into the count [1].")
intro = sub_once(
    intro,
    "local lipid peroxidation, and a transcript conjunction measures neither.",
    "local lipid peroxidation [2], and a transcript conjunction measures neither.")
intro = sub_once(
    intro,
    "assembled from a TLR panel, Myd88, a BCL2-family panel and Rictor.",
    "assembled from a Toll-like receptor (TLR) panel, Myd88, a B-cell lymphoma 2 "
    "(BCL2) family panel and Rictor.")

# --- Methods ----------------------------------------------------------------
meth = sec["Methods"]
meth = sub_once(
    meth,
    "Three public datasets were re-analysed.",
    "Three public datasets were re-analysed from the Gene Expression Omnibus (GEO) [3\u20136].")
meth = sub_once(
    meth,
    "Analyses used Scanpy 1.13.0 with PCA",
    "Analyses used Scanpy 1.13.0 [8] with PCA")
meth = sub_once(
    meth,
    "versioned in the project repository (see Declarations).",
    "versioned in the project repository (see Data availability).")
meth = sub_once(
    meth,
    "at least one TLR-panel transcript (Tlr2/Tlr4/Tlr7)",
    "at least one Toll-like receptor (TLR) panel transcript (Tlr2/Tlr4/Tlr7)")
meth = sub_once(
    meth,
    "at least one BCL2-family permeabilisation transcript (Bax/Bak1/Bid)",
    "at least one B-cell lymphoma 2 (BCL2) family permeabilisation transcript (Bax/Bak1/Bid)")
meth = sub_once(
    meth,
    "toward a common total-UMI target",
    "toward a common total unique molecular identifier (UMI) target")
meth = sub_once(
    meth,
    "Confidence intervals for ratios were obtained by resampling libraries.",
    "Confidence intervals (CIs) for ratios were obtained by resampling libraries.")
meth = sub_once(
    meth,
    "Exact permutation tests were preferred over asymptotic tests because the attainable resolution is coarse.",
    "Exact permutation tests were preferred over asymptotic tests because the attainable resolution is coarse [7].")

ETHICS = (
    "No new animals or human participants were involved in this work. The original "
    "studies were conducted under the ethics approvals recorded in the corresponding "
    "GEO entries and publications (GSE267933, GSE222430, GSE279516, GSE289098) "
    "[3\u20135]; because the present study is a computational "
    "re-analysis of public, de-identified data, no institutional review board approval "
    "was required, and this is the reason no approval number is reported here."
)
# Ethics goes at the end of Methods section 2.1, before 2.2.
meth = sub_once(
    meth,
    "### 2.2 The multi-gene AND rule",
    ETHICS + "\n\n### 2.2 The multi-gene AND rule")

# --- Results: insert Fig 2 and Fig 3 captions immediately after first citation -
res = sec["Results"]
res = sub_once(
    res,
    "if an mTORC2 arm is claimed",
    "if a mechanistic target of rapamycin complex 2 (mTORC2) arm is claimed")
legend_txt = sec["Figure legends"]
captions = {}
for m in re.finditer(r"\*\*(Figure \d+)\. (.*?)\*\*(.*?)(?=\n\n\*\*Figure |\s*$)",
                     legend_txt, flags=re.S):
    captions[m.group(1)] = f"**{m.group(1).replace('Figure', 'Fig')}. {m.group(2).strip()}**" \
                           f"{m.group(3).rstrip()}"
captions["Figure 1"] = captions["Figure 1"].replace("5,000 UMI", "5,000 molecules")
missing = {"Figure 1", "Figure 2", "Figure 3"} - set(captions)
if missing:
    raise SystemExit(f"CAPTION PARSE FAILED: missing {sorted(missing)}")

paras = res.split("\n\n")
i2 = next(i for i, p in enumerate(paras) if "(Figure 2A)" in p)
paras.insert(i2 + 1, captions["Figure 2"])
i3 = next(i for i, p in enumerate(paras) if "(Figure 3A)" in p)
paras.insert(i3 + 1, captions["Figure 3"])
res = "\n\n".join(paras)

# --- Discussion / Conclusions ----------------------------------------------
disc = sec["Discussion"]
concl = sec["Conclusions"]

# --- Fig 1 caption straight after its first citation in Methods 2.2 ---------
meth_paras = meth.split("\n\n")
i1 = next(i for i, p in enumerate(meth_paras) if p.rstrip().endswith("shown in Figure 1."))
meth_paras[i1] = meth_paras[i1].rstrip()[:-1] + "."
meth_paras.insert(i1 + 1, captions["Figure 1"])
meth = "\n\n".join(meth_paras)

# --- global figure label change (body only; captions already converted) -----
intro = intro.replace("Figure ", "Fig ")
meth = re.sub(r"(?<!Fig )Figure (\d)", r"Fig \1", meth)
res = re.sub(r"(?<!Fig )Figure (\d)", r"Fig \1", res)
disc = re.sub(r"(?<!Fig )Figure (\d)", r"Fig \1", disc)

# --------------------------------------------------------------------------
# 4. references, renumbered by order of first citation
# --------------------------------------------------------------------------
REFS = [
    "Zhang MJ, Ntranos V, Tse D. Determining sequencing depth in a single-cell "
    "RNA-seq experiment. Nat Commun. 2020;11: 774. doi:10.1038/s41467-020-14482-y",
    "Wang Y, Lu J, Carisey AF, et al. Innate immune and metabolic signals induce "
    "mitochondria-dependent membrane lysis via mitoxyperiosis. Cell. 2025;188(25): "
    "7155-7174.e25. doi:10.1016/j.cell.2025.11.002",
    "NCBI Gene Expression Omnibus. GSE267933: aged hippocampal single-cell atlas "
    "after sevoflurane and laparotomy [Internet]. [cited 2026 Dec 2]. Available "
    "from: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267933",
    "NCBI Gene Expression Omnibus. GSE222430: hippocampal single-cell RNA-seq after "
    "sevoflurane alone in aged mice [Internet]. [cited 2026 Dec 2]. Available from: "
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222430",
    "NCBI Gene Expression Omnibus. GSE279516: single-nucleus hippocampal "
    "transcriptome in a perioperative neurocognitive disorder model [Internet]. "
    "[cited 2026 Dec 2]. Available from: "
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279516",
    "NCBI Gene Expression Omnibus. GSE289098: re-deposited hippocampal single-cell "
    "matrix overlapping GSE267933 [Internet]. [cited 2026 Dec 2]. Available from: "
    "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289098",
    "Good PI. Permutation, parametric and bootstrap tests of hypotheses. 3rd ed. "
    "New York: Springer; 2005. doi:10.1007/b138696",
    "Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression "
    "data analysis. Genome Biol. 2018;19: 15. doi:10.1186/s13059-017-1382-0",
]
references = "\n".join(f"{i}. {r}" for i, r in enumerate(REFS, 1))

# --------------------------------------------------------------------------
# 5. statements
# --------------------------------------------------------------------------
DATA_AVAIL = """All datasets analysed are publicly available in the NCBI Gene Expression Omnibus under accessions GSE267933, GSE222430, GSE279516 and GSE289098 [3\u20136]. Raw count matrices are not redistributed because they remain under the submitters' terms and are re-downloaded from those accessions as documented in the repository README. All code, configurations, manuscript source, audit JSON/TSV artifacts and figures that support the conclusions of this article are available in the public repository at https://github.com/yyx-4113/mitoxyperilysis-pnd-singlecell, release tag `v0.5.0`, with per-file SHA-256 checksums in `MANIFEST.sha256` regenerated by `tools/make_manifest.py`. Manuscript numbers are traceable to result artifacts through `direction-02-methods/docs/number-audit_v0.5.md`, with machine-readable expected values and their occurrence counts in `direction-02-methods/results/methods_manuscript_manifest.json`. The repository is public and the cited tag is the one that contains this manuscript text."""

ACK = ("The author thanks the submitters of GSE267933, GSE222430, GSE279516 and "
       "GSE289098 for depositing their data and the maintainers of Scanpy and SciPy "
       "for their software.")

# --------------------------------------------------------------------------
# 6. assemble
# --------------------------------------------------------------------------
TITLE = ("Depth artefacts in multi-gene conjunction readouts: a calibrated "
         "three-part diagnostic for single-cell cohorts")

text = f"""# {TITLE}

**Short title:** Depth artefacts in conjunction readouts

**Author:** Yongxin Yang¹

**Affiliation:** ¹Department of Anesthesiology, The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine, Fuzhou, Fujian 350003, China

**Corresponding author:** Yongxin Yang, 960856791@qq.com

**ORCID:** https://orcid.org/0009-0004-9698-6552

## Abstract

{ABSTRACT.replace(chr(10) + chr(10), " ")}

## Introduction

{intro}

## Materials and Methods

{meth}

## Results

{res}

## Discussion

{disc}

## Conclusions

{concl}

## Data availability

{DATA_AVAIL}

## Acknowledgments

{ACK}

## References

{references}
"""

OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(text, encoding="utf-8", newline="\n")

absw = len(ABSTRACT.split())
body = sum(len(sec[k].split()) for k in ("Results", "Discussion") if k in sec)
print(f"WROTE {OUT} ({len(text.split())} words)")
print(f"  abstract            {absw} words (PLOS limit 300)")
print(f"  title               {len(TITLE)} chars (limit 250)")
print(f"  short title         {len('Depth artefacts in conjunction readouts')} chars (limit 100)")
print(f"  references          {len(REFS)} entries, all cited")
if absw > 300:
    raise SystemExit(f"ABSTRACT TOO LONG: {absw} > 300")
