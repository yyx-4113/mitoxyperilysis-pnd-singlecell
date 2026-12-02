#!/usr/bin/env python3
"""Consistency gate with TRUE negative controls.

Unlike a presence-only gate, every check is mutation-tested: a single corrupted
instance of a needle (including needles that appear several times) must be
rejected. Expected counts come from a manifest generated alongside the manuscript.

Run: python pipeline/02_gate_manuscript.py
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from manuscript_checks import DOC, MANIFEST, REF, ROOT, build_checks, corrupt_needle, validate


def main() -> int:
    text = DOC.read_text(encoding="utf-8")
    reftext = REF.read_text(encoding="utf-8")
    checks = build_checks()
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))

    failures = validate(text, checks, manifest)

    # Guards that are not simple needle matches.
    if any("\u4e00" <= ch <= "\u9fff" for ch in text):
        failures.append("FAIL cjk-leak: Chinese characters present in English manuscript")
    for doi in {d.rstrip(".,;:") for d in re.findall(r"doi:([^\s)]+)", text)}:
        if doi not in reftext:
            failures.append(f"FAIL unverified-doi: {doi} not in verified reference ledger")
    if not (DOC.parent / "number-audit_v0.4.md").exists():
        failures.append("FAIL missing-number-audit")
    if DOC.name.split("_")[0] != "detection-rate-matched-null-sets":
        failures.append("FAIL filename-title-prefix rule")

    # True negative controls. Two layers:
    #  (1) phrase mutation at one occurrence -> strict gate must reject;
    #  (2) bare digit mutation of every artifact-derived number -> both paths
    #      must reject. Without (2) the digit fallback could hide a real error.
    neg_ok = 0
    neg_bad = []
    for label, needle in checks:
        corruption = corrupt_needle(needle)
        mutated = text.replace(needle, corruption if corruption else "", 1)
        if mutated == text:
            neg_bad.append(f"{label}: mutation anchor missing")
            continue
        rejected = any(f"FAIL {label}" in f
                       for f in validate(mutated, checks, manifest, strict=True))
        if rejected:
            neg_ok += 1
        else:
            neg_bad.append(f"{label}: single-instance corruption NOT detected")

    digit_ok = 0
    digit_bad = []
    needle_map = dict(checks)
    for label, dmap in manifest.get("__digits__", {}).items():
        needle = needle_map[label]
        pos = text.find(needle)
        if pos < 0:
            digit_bad.append(f"{label}: needle anchor missing for digit test")
            continue
        for tok in dmap:
            # Corrupt the digit INSIDE this needle, not the first global hit.
            inner = needle.find(tok)
            if inner < 0:
                digit_bad.append(f"{label}: digit {tok} missing inside needle")
                continue
            at = pos + inner
            mutated = text[:at] + "9.99" + text[at + len(tok):]
            if not any(f"FAIL {label}" in f
                       for f in validate(mutated, checks, manifest)):
                digit_bad.append(f"{label}: digit {tok} corruption NOT detected")
            else:
                digit_ok += 1

    bad = [f for f in failures if not f.startswith("FAIL negative")]
    print(f"GATE {'PASS' if not failures else 'FAIL'}: {len(checks) - len(bad)}/{len(checks)} numeric/content checks")
    print(f"NEGATIVE CONTROLS (phrase): {neg_ok}/{len(checks)} needles reject single-instance corruption")
    print(f"NEGATIVE CONTROLS (digit):  {digit_ok}/{digit_ok + len(digit_bad)} artifact digits reject single-instance corruption")
    for f in failures:
        print(f)
    for f in neg_bad:
        print("NEG FAIL", f)
    for f in digit_bad:
        print("DIGIT NEG FAIL", f)
    return 1 if failures or neg_bad or digit_bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
