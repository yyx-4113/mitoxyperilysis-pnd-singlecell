#!/usr/bin/env python3
"""False-positive probe: does the gate reject a CORRECT, human-paraphrased manuscript?

A gate that only recognises the exact phrases emitted by the generator is
useless in practice: a human edits wording without touching any number and the
gate cries foul. This script applies a set of semantics-preserving edits to the
real manuscript, runs the real validation logic, and then corrupts one digit in
the paraphrased text to prove errors are still caught.

Every pattern must actually hit the manuscript: a pattern that silently stops
matching would turn this probe into a no-op that still reports PASS.

Run: python pipeline/06_false_positive_probe.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from manuscript_checks import DOC, build_checks, validate  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "results" / "methods_manuscript_manifest.json"

# 18 wording changes; not a single number or conclusion is altered.
PARAPHRASES = [
    ("from 1.84% to 2.94%", "1.84% to 2.94%"),
    ("ratio 1.60", "a ratio of 1.60"),
    ("median ratio of 1.569", "median of 1.569"),
    ("95% quantile of 1.958", "q95 = 1.958"),
    ("200 draws", "200 random draws"),
    ("pool of 10,837 genes", "10,837-gene pool"),
    ("At 3,000 UMI the ratio was", "At 3,000 UMI the corresponding ratio was"),
    ("at 5,000 UMI it was", "at 5,000 UMI the estimate was"),
    ("at 7,000 UMI it was", "at 7,000 UMI the corresponding value was"),
    ("giving 0.064 expected positives", "giving 0.064 expected positive cells"),
    ("a 78-fold deficit", "a 78-fold shortfall"),
    ("smallest attainable exact permutation p value is",
     "minimum attainable exact permutation p value is"),
    ("requiring wet-lab validation",
     "requiring experimental validation in wet-lab experiments"),
    ("We do not use the rule to make a biological claim",
     "The rule is not used to support biological claims"),
    ("changed microglial counts by 92 cells",
     "changed microglial counts by 92 cells between runs"),
    ("20 distinct gene sets for Myd88", "20 unique gene sets for Myd88"),
    ("carried 1.25 times the UMI", "carried 1.25-fold the UMI"),
    ("0.06 of depth-free", "0.06 among depth-free"),
]


def main() -> int:
    text = DOC.read_text(encoding="utf-8")
    checks = build_checks()
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))

    base = validate(text, checks, manifest)
    rewritten = text
    hits = 0
    dead = []
    for old, new in PARAPHRASES:
        n = rewritten.count(old)
        if n == 0:
            dead.append(old)
        hits += n
        rewritten = rewritten.replace(old, new)

    para = validate(rewritten, checks, manifest)
    corrupted = rewritten.replace("1.569", "9.999", 1)
    wrong = validate(corrupted, checks, manifest)

    print(f"Paraphrases applied      : {hits} replacements, "
          f"{len(PARAPHRASES) - len(dead)}/{len(PARAPHRASES)} patterns hit")
    for d in dead:
        print(f"  DEAD PATTERN (no longer in manuscript): {d!r}")
    print(f"Canonical manuscript     : {'PASS' if not base else 'FAIL ' + str(base)}")
    print(f"Human-paraphrased version: {'PASS' if not para else 'FAIL ' + str(para)}")
    print(f"Paraphrase + wrong digit : {'FAIL (correct)' if wrong else 'PASS (BUG: error missed)'}")

    ok = not base and not para and bool(wrong) and not dead
    if not ok:
        for f in para:
            print("  FALSE POSITIVE:", f)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
PY