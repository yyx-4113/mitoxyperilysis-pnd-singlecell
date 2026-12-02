#!/usr/bin/env python3
"""Prove that the PLOS transform (v0.4 -> v0.5) changed no body number.

The claim "the journal conversion did not touch the data" is easy to make and
hard to check by eye, because the abstract was rewritten and the references were
renumbered. So this compares the two files mechanically:

  * scope: from the first body heading to the reference list, i.e. Abstract
    (rewritten on purpose) and References (renumbered on purpose) are excluded;
  * normalisation: bracketed citation numbers removed, and release tags
    (v0.4.0 / v0.5.0) collapsed, because those are exactly the two intentional
    changes that would otherwise show up as numeric drift;
  * comparison: multiset of numeric tokens, so a number that moved within the
    text is not a false positive, but a number that appeared, vanished or
    changed value is.

A non-empty difference set exits 1. Two differences are known in advance and are
listed in EXPLAINED with their cause; anything not on that list is a failure.
"""
from __future__ import annotations

import re
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
V04 = ROOT / "docs" / "detection-rate-matched-null-sets_v0.4.md"
V05 = ROOT / "docs" / "detection-rate-matched-null-sets_v0.5.md"

TOKEN = re.compile(r"\d[\d,]*(?:\.\d+)?")
CITE = re.compile(r"\[\d+(?:[–\-]\d+)?\]")
TAG = re.compile(r"v0\.\d+\.\d+|_v0\.\d+")
MD = re.compile(r"\*\*|`|\*")

# key -> (v0.4 count - v0.5 count, reason)
EXPLAINED = {
    "2": (1, "the words 'B-cell lymphoma 2' and 'rapamycin complex 2' now appear "
             "spelled out in the body, while the Abbreviations list that carried "
             "them was removed"),
    "2020": (1, "the author-year citation (Zhang et al., 2020) became [1]; the year "
                "now appears only in the reference list, which is outside the "
                "compared scope"),
}


def body(path: Path, start_marker: str) -> str:
    t = path.read_text(encoding="utf-8")
    body = t.split("## References")[0]
    body = body.split(start_marker, 1)[1]
    return MD.sub("", CITE.sub("", TAG.sub("vX", body)))


def profile(path: Path, marker: str) -> Counter:
    return Counter(t.rstrip(",") for t in TOKEN.findall(body(path, marker)))


def main() -> int:
    a = profile(V04, "## Background")
    b = profile(V05, "## Introduction")

    print(f"v0.4 body tokens : {sum(a.values()):,} ({len(a)} distinct)")
    print(f"v0.5 body tokens : {sum(b.values()):,} ({len(b)} distinct)")

    only_a = {k: a[k] - b.get(k, 0) for k in a if a[k] != b.get(k, 0)}
    only_b = {k: b[k] - a.get(k, 0) for k in b if b[k] != a.get(k, 0)}
    diff = set(only_a) | set(only_b)

    if not diff:
        print("\nBODY NUMBERS IDENTICAL -- the transform changed no numeric value.")
    else:
        unexplained = []
        print("\nDIFFERENCES (v0.4 count -> v0.5 count):")
        for k in sorted(diff, key=lambda x: (len(x), x)):
            delta = only_a.get(k, 0)
            if k in EXPLAINED:
                want, why = EXPLAINED[k]
                note = "EXPLAINED" if delta == want else "UNEXPECTED DIRECTION"
                if delta != want:
                    unexplained.append(k)
                print(f"  {k!r:8} {a.get(k, 0):>3} -> {b.get(k, 0):>3}  {note}: {why}")
            else:
                unexplained.append(k)
                print(f"  {k!r:8} {a.get(k, 0):>3} -> {b.get(k, 0):>3}  UNEXPLAINED")
        if unexplained:
            print(f"\nFAIL: {len(unexplained)} unexplained numeric difference(s): {unexplained}")
            return 1
        print("\nPASS: every numeric difference is in EXPLAINED and none is a measured value.")

    ab4 = V04.read_text(encoding="utf-8").split("## Abstract")[1].split("## Background")[0]
    ab5 = V05.read_text(encoding="utf-8").split("## Abstract")[1].split("## Introduction")[0]
    print(f"abstract words    : v0.4 {len(ab4.split())} -> v0.5 {len(ab5.split())} "
          f"(rewritten, plos limit 300)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
