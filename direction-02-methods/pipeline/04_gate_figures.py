#!/usr/bin/env python3
"""Gate for the two figures, with true per-field negative controls.

Every audit field is mutation-tested: replacing it with a wrong value must make
at least one check fail. Run: python pipeline/04_gate_figures.py
"""
from __future__ import annotations

import csv
import json
from copy import deepcopy
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT.parent / "results"
AUDIT = ROOT / "results" / "methods_figure_audit.json"
DOC = ROOT / "docs" / "detection-rate-matched-null-sets_v0.4.md"
REF_MANIFEST = ROOT / "results" / "methods_manuscript_manifest.json"


def load(path: Path) -> dict:
    with path.open(encoding="utf-8") as fh:
        return json.load(fh)


s6 = load(RES / "GSE267933_sensitivity.json")
s2 = load(RES / "GSE222430_sensitivity.json")
sc2 = load(RES / "GSE222430_sc.json")
# v0.3: the GSE222430 expected count comes from the exact-union audit.
MRES = ROOT / "results"
ind2 = load(MRES / "independence_marginal_audit.json")["datasets"]["GSE222430"]
SIM = {r["scenario"]: r for r in load(MRES / "simulation_calibration.json")["summary"]}
text = DOC.read_text(encoding="utf-8")
dm5 = next(x for x in s6["depth_matched"] if x["target_umi"] == 5000)
pwr = sc2["four_arm_power"]

with (RES / "GSE267933_null_four_arm.tsv").open(encoding="utf-8") as fh:
    r6 = list(csv.DictReader(fh, delimiter="\t"))
with (RES / "GSE222430_null_four_arm.tsv").open(encoding="utf-8") as fh:
    r2 = list(csv.DictReader(fh, delimiter="\t"))


def build_checks(a: dict, txt: str) -> list[tuple[str, bool]]:
    f1, f2 = a["figure1"], a["figure2"]
    checks: list[tuple[str, bool]] = []
    for ext in ("png", "pdf"):
        for stem in ("flow", "null", "calibration"):
            p = ROOT / "figures" / f"fig_detection-rate-matched-null-sets_{stem}.{ext}"
            checks.append((f"file-{stem}-{ext}", p.is_file() and p.stat().st_size > 10_000))

    checks += [
        ("f1-control-pct", abs(f1["observed_control_pct"] - s6["observed"]["control_mean"] * 100) < 1e-9),
        ("f1-surgery-pct", abs(f1["observed_surgery_pct"] - s6["observed"]["surgery_mean"] * 100) < 1e-9),
        ("f1-observed-ratio", f1["observed_ratio"] == s6["observed"]["ratio"]),
        ("f1-perm-floor", f1["permutation_floor"] == s6["observed"]["min_attainable_p"]),
        ("f1-thin-ratio", f1["thin5000_ratio"] == dm5["ratio"]),
        ("f1-thin-p", f1["thin5000_p"] == dm5["perm_p"]),
        ("f1-null-median", f1["null_median"] == s6["detection_matched_null"]["null_ratio_median"]),
        ("f1-null-q95", f1["null_q95"] == s6["detection_matched_null"]["null_ratio_q95"]),
        ("f1-null-pct", f1["null_percentile"] == s6["detection_matched_null"]["percentile_of_observed"]),
        ("f1-null-draws", f1["null_draws"] == s6["detection_matched_null"]["n_draws"]),
        ("f1-gse222430-expected", f1["gse222430_expected"] == ind2["expected_positives_per_library_union"]),
        ("f1-gse222430-needed", f1["gse222430_needed"] == ind2["microglia_needed_for_5_expected_union"]),
        ("f1-gse222430-fold", f1["gse222430_fold"] == ind2["fold_short_union"]),
        ("f2-n6-draws", f2["gse267933_draws"] == sum(1 for r in r6 if r["ratio"])),
        ("f2-n6-median", abs(f2["gse267933_median"] - s6["detection_matched_null"]["null_ratio_median"]) < 0.002),
        ("f2-n6-q95", abs(f2["gse267933_q95"] - s6["detection_matched_null"]["null_ratio_q95"]) < 0.002),
        ("f2-n6-obs", f2["gse267933_observed"] == s6["observed"]["ratio"]),
        ("f2-n6-pct", f2["gse267933_percentile"] == s6["detection_matched_null"]["percentile_of_observed"]),
        ("f2-n2-total", f2["gse222430_total_draws"] == len(r2)),
        ("f2-n2-undefined", f2["gse222430_undefined"] == sum(1 for r in r2 if not r["ratio"])),
        ("f2-n2-zero", f2["gse222430_zero"] == sum(1 for r in r2 if r["ratio"] and float(r["ratio"]) == 0.0)),
        ("f2-n2-valid", f2["gse222430_valid"] == sum(1 for r in r2 if r["ratio"])),
        ("f2-n2-null-median", f2["gse222430_null_median"] == s2["detection_matched_null"]["null_ratio_median"]),
        ("f2-n2-obs", f2["gse222430_observed"] == s2["detection_matched_null"]["observed_ratio"]),
        ("f2-n2-pct", f2["gse222430_percentile"] == s2["detection_matched_null"]["percentile_of_observed"]),
    ]

    f3 = a["figure3"]
    for key, scen, field in (
            ("a0_called_specific", "A0_no_depth_no_module", "frac_called_specific_at_0.05"),
            ("a_called_specific", "A_depth_only", "frac_called_specific_at_0.05"),
            ("b_called_specific", "B_true_enrichment", "frac_called_specific_at_0.05"),
            ("c_called_specific", "C_depth_and_enrichment", "frac_called_specific_at_0.05"),
            ("a0_ratio_observed", "A0_no_depth_no_module", "median_ratio_observed"),
            ("a_ratio_observed", "A_depth_only", "median_ratio_observed"),
            ("b_ratio_observed", "B_true_enrichment", "median_ratio_observed"),
            ("c_ratio_observed", "C_depth_and_enrichment", "median_ratio_observed"),
            ("a_ratio_thinned", "A_depth_only", "median_ratio_thinned"),
            ("b_ratio_thinned", "B_true_enrichment", "median_ratio_thinned"),
            ("c_ratio_thinned", "C_depth_and_enrichment", "median_ratio_thinned"),
            ("a0_ratio_thinned", "A0_no_depth_no_module", "median_ratio_thinned"),
            ("depth_ratio_set", "A_depth_only", "depth_ratio_set"),
            ("module_fold_set", "B_true_enrichment", "module_fold")):
        checks.append((f"f3-{key}", f3[key] == SIM[scen][field]))
    checks.append(("f3-reps", f3["reps_per_scenario"]
                   == SIM["A0_no_depth_no_module"]["reps"]))

    exp2u = ind2["expected_positives_per_library_union"]
    cap1 = f"{exp2u:.3f} positives per library"
    cap2 = f"{f2['gse222430_undefined']}/{f2['gse222430_total_draws']} draws were undefined"
    refs = json.loads(REF_MANIFEST.read_text(encoding="utf-8")).get("__figure_refs__", {})
    checks += [
        ("manuscript-figure-1", "Figure 1" in txt and txt.count("Figure 1") == refs.get("Figure 1", -1)),
        ("manuscript-figure-2", "Figure 2" in txt and txt.count("Figure 2") == refs.get("Figure 2", -1)),
        ("manuscript-figure-3", "Figure 3" in txt and txt.count("Figure 3") == refs.get("Figure 3", -1)),
        ("caption-fig1-expected", cap1 in txt),
        ("caption-fig2-degenerate", cap2 in txt),
        ("caption-wetlab", "wet-lab validation" in txt
         and txt.count("wet-lab validation") == refs.get("wet-lab validation", -1)),
    ]
    return checks


def main() -> int:
    a = load(AUDIT)
    checks = build_checks(a, text)
    failed = [name for name, ok in checks if not ok]

    # True negative controls: mutate each audit field and require some check to fail.
    neg_ok = 0
    neg_bad = []
    for group in ("figure1", "figure2", "figure3"):
        for key, value in a[group].items():
            if not isinstance(value, (int, float)):
                continue
            mutated = deepcopy(a)
            mutated[group][key] = 9.99
            if any(not ok for _, ok in build_checks(mutated, text)):
                neg_ok += 1
            else:
                neg_bad.append(f"{group}.{key}: mutation NOT detected")
    # Text references are also mutation-tested.
    for phrase in ("Figure 1", "Figure 2", "Figure 3", "wet-lab validation"):
        if any(not ok for _, ok in build_checks(a, text.replace(phrase, "", 1))):
            neg_ok += 1
        else:
            neg_bad.append(f"manuscript-{phrase}: deletion NOT detected")

    n_numeric = sum(isinstance(v, (int, float)) for g in a for v in a[g].values())
    print(f"GATE {'PASS' if not failed else 'FAIL'}: {len(checks) - len(failed)}/{len(checks)} checks")
    print(f"NEGATIVE CONTROLS: {neg_ok}/{n_numeric + 4} audit fields/text refs reject mutation")
    for name in failed:
        print("FAIL", name)
    for name in neg_bad:
        print("NEG FAIL", name)
    return 1 if failed or neg_bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
