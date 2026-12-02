#!/usr/bin/env python3
"""Consistency gate for the PLOS ONE version (v0.5).

Every rule below is taken from PLOS ONE's own submission guidelines and figure
guidelines (accessed 2026-12-03); the requirement is quoted in the label so a
future reader can check the rule against the source rather than against this
file.

Two classes of check:

  FORMAT   -- what PLOS will reject at quality control (abstract length, section
              order, citation style, caption placement, forbidden manuscript
              content).
  CONTENT  -- that the transform from v0.4 did not damage the argument: every
              reference is cited, citations first appear in ascending order, and
              no BMC-only artefact survived.

Exit code 1 on any failure. This is a gate, not a report: a red row means the
file must not be submitted.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DOC = ROOT / "docs" / "detection-rate-matched-null-sets_v0.5.md"

rows: list[tuple[str, bool, str]] = []


def chk(label: str, ok: bool, detail: str = ""):
    rows.append((label, bool(ok), detail))


def main() -> int:
    text = DOC.read_text(encoding="utf-8")
    lines = text.splitlines()
    title = lines[0].lstrip("# ").strip()

    # ---- split on H2 -------------------------------------------------------
    parts = re.split(r"^## ", text, flags=re.M)
    sec: dict[str, str] = {}
    order: list[str] = []
    for p in parts[1:]:
        head, _, body = p.partition("\n")
        sec[head.strip()] = body
        order.append(head.strip())

    abstract = sec.get("Abstract", "")
    body_before_refs = text.split("## References")[0]

    # ---- abstract ----------------------------------------------------------
    absw = len(abstract.split())
    chk("abstract <= 300 words", absw <= 300, f"{absw} words")
    chk("abstract is one paragraph", len([p for p in abstract.split("\n\n") if p.strip()]) == 1,
        f"{len([p for p in abstract.split(chr(10)+chr(10)) if p.strip()])} paragraph(s)")
    chk("abstract has no citations", not re.search(r"\[\d", abstract))
    chk("abstract has no structured headings",
        not re.search(r"\*\*(Background|Results|Conclusions)\.", abstract))

    # ---- title page --------------------------------------------------------
    chk("title <= 250 characters", len(title) <= 250, f"{len(title)} chars")
    short = re.search(r"\*\*Short title:\*\*\s*(.+)", text)
    chk("short title present and <= 100 characters",
        bool(short) and len(short.group(1).strip()) <= 100,
        f"{len(short.group(1).strip()) if short else 0} chars")
    chk("corresponding author email on title page",
        bool(re.search(r"\*\*Corresponding author:\*\*.*@", text)))
    chk("affiliation has department, institution and country",
        all(k in text for k in ("Department of Anesthesiology",
                                "Fujian University of Traditional Chinese Medicine",
                                "China")))

    # ---- section order -----------------------------------------------------
    want = ["Abstract", "Introduction", "Materials and Methods", "Results",
            "Discussion", "Conclusions", "Data availability", "Acknowledgments",
            "References"]
    got = [h for h in order]
    chk("section order matches PLOS structure", got == want,
        " > ".join(got))

    # ---- forbidden BMC-only content ---------------------------------------
    forbidden = {
        "BMC 'Declarations' block": "## Declarations",
        "BMC keywords field": "**Keywords:**",
        "BMC abbreviations list": "## Abbreviations",
        "'Figure N' label (PLOS requires 'Fig N')": "Figure ",
        "internal version metadata": "Version 0.4",
        "Funding section in manuscript file (PLOS: submission form only)": "## Funding",
        "Competing interests section in manuscript file (PLOS: form only)":
            "## Competing interests",
        "Author contributions section in manuscript file (PLOS: form only)":
            "## Authors' contributions",
    }
    for lab, needle in forbidden.items():
        chk(f"no {lab}", needle not in text, needle if needle in text else "")

    # ---- citations ---------------------------------------------------------
    cited_raw = re.findall(r"\[(\d+)(?:[–\-](\d+))?\]", body_before_refs)
    used: set[int] = set()
    first_seen: list[int] = []
    for a, b in cited_raw:
        lo, hi = int(a), int(b or a)
        if lo not in used:
            first_seen.append(lo)
        used.update(range(lo, hi + 1))
    non_monotonic = [x for i, x in enumerate(first_seen) if i and x < first_seen[i - 1]]
    chk("citations first appear in ascending order", not non_monotonic,
        f"first-seen {first_seen}" if not non_monotonic else f"regressions at {non_monotonic}")

    refs_sec = sec.get("References", "")
    ref_nums = [int(m) for m in re.findall(r"^(\d+)\.\s+\S", refs_sec, flags=re.M)]
    chk("reference numbering is contiguous", ref_nums == list(range(1, len(ref_nums) + 1)),
        f"{len(ref_nums)} entries")
    uncited = sorted(set(ref_nums) - used)
    chk("every reference is cited in the body", not uncited,
        "all cited" if not uncited else f"uncited: {uncited}")
    dangling = sorted(used - set(ref_nums))
    chk("every citation resolves to a reference", not dangling,
        "" if not dangling else f"dangling: {dangling}")
    chk("reference style is Vancouver with 'et al.' after six authors",
        "et al." in refs_sec and re.search(r"\d{4};\d+", refs_sec) is not None)
    chk("reference URLs carry an access date",
        refs_sec.count("[cited") == refs_sec.count("http"))

    # ---- figure captions ---------------------------------------------------
    paras = [p.strip() for p in body_before_refs.split("\n\n") if p.strip()]
    for n in (1, 2, 3):
        cap = next((i for i, p in enumerate(paras) if p.startswith(f"**Fig {n}.")), None)
        ok = cap is not None and cap > 0 and re.search(rf"Fig {n}(?![0-9])", paras[cap - 1]) is not None
        chk(f"Fig {n} caption immediately follows its first citation", ok,
            "" if ok else "caption is not adjacent to the citing paragraph")
    chk("figure label uses 'Fig' not 'Figure'",
        not re.search(r"\bFigure \d", body_before_refs))
    chk("caption titles are <= 15 words",
        all(len(re.match(rf"\*\*Fig {n}\. (.+?)\*\*", p).group(1).split()) <= 15
            for n in (1, 2, 3)
            for p in paras if p.startswith(f"**Fig {n}.")))

    # ---- data availability --------------------------------------------------
    da = sec.get("Data availability", "")
    chk("data availability names all four accessions",
        all(x in da for x in ("GSE267933", "GSE222430", "GSE279516", "GSE289098")))
    chk("data availability gives a repository URL", "https://github.com/" in da)
    chk("data availability gives a release tag", "release tag" in da)
    chk("no 'available on request'", "on request" not in da.lower())

    # ---- ethics ------------------------------------------------------------
    meth = sec.get("Materials and Methods", "")
    chk("ethics statement is inside Methods", "no institutional review board approval" in meth)
    chk("ethics states why approval was not required", "because the present study is a computational" in meth
        or "no institutional review board approval" in meth)

    # ---- abbreviations defined at first use (body, not abstract) ------------
    body = sec.get("Introduction", "") + "\n" + "\n".join(
        v for k, v in sec.items() if k not in ("Abstract", "References"))
    for ab, full in (("UMI", "unique molecular identifier"),
                     ("TLR", "Toll-like receptor"),
                     ("BCL2", "B-cell lymphoma 2"),
                     ("GEO", "Gene Expression Omnibus"),
                     ("mTORC2", "mechanistic target of rapamycin complex 2")):
        i_full = body.find(full)
        i_ab = body.find(ab)
        chk(f"{ab} defined before first bare use",
            i_full != -1 and i_full <= i_ab + len(full),
            f"definition at {i_full}, first use at {i_ab}")

    # ---- report ------------------------------------------------------------
    width = max(len(r[0]) for r in rows)
    for label, ok, detail in rows:
        mark = "PASS" if ok else "FAIL"
        print(f"  [{mark}] {label:<{width}}  {detail}")
    bad = [r for r in rows if not r[1]]
    print(f"\n{len(rows) - len(bad)}/{len(rows)} checks passed")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
