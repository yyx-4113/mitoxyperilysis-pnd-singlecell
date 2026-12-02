"""Format-compliance report against verified journal limits.

Every limit here was read from the publisher's own page on 2026-12-01 and is
recorded with its source in docs/journal-selection_v0.3.md. This script does not
re-run any upstream analysis; it only measures the manuscript.

Report-only by design: a failing row means the manuscript is not yet
submittable, which is a true statement about the current draft, not a bug.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DOC = (Path(sys.argv[1]).resolve() if len(sys.argv) > 1
       else ROOT / "docs" / "detection-rate-matched-null-sets_v0.4.md")

# Verified 2026-12-01; see docs/journal-selection_v0.3.md for sourcing.
PROFILES = {
    "BMC Bioinformatics (Research)": {
        "abstract_max": 350,
        "main_max": None,          # no stated main-text limit found on the journal's page
        "display_max": None,
        "title_max": None,
        "main_excludes": (),
        # BMC's Research-article page (accessed 2026-12-02) requires the structured
        # abstract sections Background, Results and Conclusions. A Methods section is
        # permitted but not required, so the v0.3 abstract uses the required three.
        # Keywords are a separate field, not abstract words.
        "abstract_structured": True,
        "keywords_range": (3, 10),
        "source": "link.springer.com/journal/12859 + BMC unified abstract policy",
    },
    "Briefings in Bioinformatics": {
        "abstract_max": None,      # article-type table not retrievable
        "main_max": None,
        "display_max": None,
        "title_max": None,
        "main_excludes": (),
        "source": "academic.oup.com/bib/pages/About (JIF only)",
    },
    "Scientific Reports (Article)": {
        "abstract_max": 200,
        "main_max": 4500,
        "display_max": 8,
        "title_max": 20,
        "main_excludes": ("abstract", "methods", "data", "refs", "legends"),
        "source": "nature.com/srep/author-instructions/submission-guidelines",
    },
    "PLOS ONE": {
        "abstract_max": 300,
        "main_max": None,          # "no restrictions on word count"
        "display_max": None,
        "title_max": 250,          # characters, not words -> checked separately
        "main_excludes": (),
        "source": "journals.plos.org/plosone/s/submission-guidelines",
    },
}


BODY_SECTIONS = ("Background", "Methods", "Results", "Discussion", "Conclusions")


def sections(text: str) -> dict[str, str]:
    """Split the manuscript on level-2 headings."""
    parts = re.split(r"^## ", text, flags=re.M)
    out = {}
    for p in parts[1:]:
        head, _, body = p.partition("\n")
        out[head.strip()] = body
    return out


def nwords(s: str) -> int:
    return len(s.split())


def main_body(sec: dict[str, str], excludes: tuple[str, ...]) -> int:
    """Main text word count per journal definition."""
    total = 0
    for k in BODY_SECTIONS:
        if k not in sec:
            continue
        low = k.lower()
        if "methods" in excludes and low == "methods":
            continue
        if "data" in excludes and low.startswith("declaration"):
            continue
        total += nwords(sec[k])
    return total


def main() -> int:
    text = DOC.read_text(encoding="utf-8")
    sec = sections(text)
    title = text.splitlines()[0].lstrip("# ").strip()

    abstract_raw = next((v for k, v in sec.items() if k.lower().startswith("abstract")), "")
    legends = next((v for k, v in sec.items() if k.lower().startswith("figure legend")), "")
    refs = next((v for k, v in sec.items() if k.lower().startswith("reference")), "")

    # Keywords are a separate journal field, not part of the abstract word count.
    kw_match = re.search(r"\*\*Keywords:\*\*(.*)", abstract_raw)
    keywords = [k.strip(" .;") for k in kw_match.group(1).split(";")] if kw_match else []
    abstract = abstract_raw[: kw_match.start()] if kw_match else abstract_raw
    headings = [h for h in ("Background", "Results", "Conclusions")
                if f"**{h}.**" in abstract]

    stats = {
        "title_words": nwords(title),
        "total": nwords(text),
        "abstract": nwords(abstract),
        "keywords": len(keywords),
        "headings": headings,
        "legends": nwords(legends),
        "references": nwords(refs),
        "reference_count": len(re.findall(r"^\d+\.\s+\S", refs, flags=re.M)),
        "figures": len(re.findall(r"^\*\*Figure \d+", legends, flags=re.M)) or text.count("Figure 1"),
    }

    print(f"DOC: {DOC.name}")
    print(f"title      {stats['title_words']:>5} words ({len(title)} chars)")
    print(f"abstract   {stats['abstract']:>5} words (excludes keywords)")
    print(f"keywords   {stats['keywords']:>5} terms")
    print(f"structure  {','.join(stats['headings']) or 'unstructured'}")
    print(f"total      {stats['total']:>5} words")
    print(f"legends    {stats['legends']:>5} words")
    print(f"references {stats['reference_count']:>5} entries / {stats['references']} words")
    body14 = 0
    for k in BODY_SECTIONS:
        if k in sec:
            print(f"  {k:40} {nwords(sec[k]):>5} words")
            if k in ("Background", "Methods", "Results", "Discussion"):
                body14 += nwords(sec[k])
    print(f"  {'body total (Background-Discussion)':40} {body14:>5} words")

    rows = []
    for name, p in PROFILES.items():
        body = main_body(sec, p["main_excludes"])
        checks = []
        if p["abstract_max"] is not None:
            checks.append(("abstract", stats["abstract"], p["abstract_max"]))
        if p["main_max"] is not None:
            checks.append(("main text", body, p["main_max"]))
        if p["display_max"] is not None:
            checks.append(("display items", stats["figures"], p["display_max"]))
        if p["title_max"] is not None and name.startswith("PLOS"):
            checks.append(("title chars", len(title), p["title_max"]))
        elif p["title_max"] is not None:
            checks.append(("title words", stats["title_words"], p["title_max"]))
        reqs = []
        if p.get("abstract_structured"):
            missing = [h for h in ("Background", "Results", "Conclusions")
                       if h not in stats["headings"]]
            reqs.append(("structured abstract", not missing,
                         "3/3 headings" if not missing else "missing " + ", ".join(missing)))
        if p.get("keywords_range"):
            lo, hi = p["keywords_range"]
            reqs.append(("keywords", lo <= stats["keywords"] <= hi,
                         f"{stats['keywords']} (need {lo}-{hi})"))
        bad = [c for c in checks if c[1] > c[2]]
        failed_reqs = [r for r in reqs if not r[1]]
        rows.append((name, checks, bad, reqs, failed_reqs, p["source"]))

    print("\nCOMPLIANCE")
    for name, checks, bad, reqs, failed_reqs, src in rows:
        verdict = "COMPLIANT" if not bad and not failed_reqs else "NOT COMPLIANT"
        detail = ", ".join(f"{lbl} {got}/{lim}" for lbl, got, lim in checks) or "no numeric limit verified"
        if reqs:
            detail += " | " + ", ".join(f"{lbl} {'ok' if ok else 'FAIL'} ({val})" for lbl, ok, val in reqs)
        print(f"  {name:32} {verdict:14} {detail}")
        if bad:
            print("    -> must cut: " + "; ".join(f"{lbl} by {got - lim}" for lbl, got, lim in bad))
        for lbl, ok, val in failed_reqs:
            print(f"    -> must fix: {lbl} ({val})")
    print("\nUnverified limits are left blank rather than guessed; see docs/journal-recommendation_v0.4.md.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
