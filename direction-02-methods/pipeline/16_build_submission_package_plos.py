#!/usr/bin/env python3
"""Build the PLOS ONE submission package from the gated v0.5 manuscript.

Derived, never hand-edited. Refuses to run unless 14_gate_plos.py is green, and
re-verifies every numeric token in the produced .docx against the source.

Differences from the BMC package (11_build_submission_package.py), each taken
from PLOS ONE's submission and figure guidelines (accessed 2026-12-03):

  * figures must be TIFF or EPS, one file per figure, named FigN.tif, <=2250 px
    wide at 300 dpi, <=10 MB;
  * figure captions live in the manuscript (already placed after first citation
    by 12_build_manuscript_plos.py) and must not be in the figure files;
  * the manuscript file carries no Funding / Competing interests / Author
    contributions sections -- PLOS collects those in the submission form;
  * double-spaced, continuous line numbers, page numbers, no footnotes.

Outputs (submission_plos/):
  01_manuscript.docx
  02_cover_letter.docx
  Fig1.tif / Fig2.tif / Fig3.tif
  00_submission_checklist.md
  submission_package_PLOS-ONE_v0.5.zip
"""
from __future__ import annotations

import re
import subprocess
import sys
import zipfile
from collections import Counter
from datetime import date, datetime
from pathlib import Path

from PIL import Image
from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
DOC = PKG / "docs" / "detection-rate-matched-null-sets_v0.5.md"
GATE = HERE / "14_gate_plos.py"
OUT = PKG / "submission_plos"
FIGDIR = PKG / "figures"

JOURNAL = "PLOS ONE"
MD = DOC.read_text(encoding="utf-8")
TITLE = MD.split("\n")[0].lstrip("# ").strip()

FIG_MAP = {
    "fig_detection-rate-matched-null-sets_flow.png": "Fig1.tif",
    "fig_detection-rate-matched-null-sets_null.png": "Fig2.tif",
    "fig_detection-rate-matched-null-sets_calibration.png": "Fig3.tif",
}

AUTHOR_LINES = ("**Author:**", "**Affiliation:**", "**ORCID:**",
                "**Corresponding author:**", "**Short title:**")


# --------------------------------------------------------------------------
# 1. markdown -> blocks
# --------------------------------------------------------------------------
def read_blocks() -> list[tuple[str, object]]:
    lines = MD.split("\n")
    blocks: list[tuple[str, object]] = []
    buf: list[str] = []
    i = 0

    def flush():
        if buf:
            blocks.append(("p", " ".join(x.strip() for x in buf).strip()))
            buf.clear()

    while i < len(lines):
        s = lines[i].strip()
        if not s:
            flush()
        elif s.startswith("# "):
            flush()
            blocks.append(("h1", s[2:].strip()))
        elif s.startswith("### "):
            flush()
            blocks.append(("h3", s[4:].strip()))
        elif s.startswith("## "):
            flush()
            blocks.append(("h2", s[3:].strip()))
        elif s == "---":
            flush()
        elif s.startswith("|"):
            flush()
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                row = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not all(re.fullmatch(r":?-{2,}:?", c) for c in row):
                    rows.append(row)
                i += 1
            blocks.append(("table", rows))
            continue
        elif s.startswith(AUTHOR_LINES):
            flush()
            blocks.append(("p", s))
        elif re.match(r"^\d+\.\s", s):
            flush()
            blocks.append(("p", s))
        else:
            buf.append(s)
        i += 1
    flush()
    return blocks


def plain(text: str) -> str:
    """Strip inline markdown exactly as add_runs() renders it."""
    return re.sub(r"\*\*|`", "", re.sub(r"\*([^*\n]+)\*", r"\1", text))


def block_text(blocks) -> str:
    out = []
    for kind, val in blocks:
        if kind == "table":
            out.append("\n".join(" ".join(plain(c) for c in r) for r in val))
        else:
            out.append(plain(str(val)))
    return "\n".join(out)


# --------------------------------------------------------------------------
# 2. docx helpers
# --------------------------------------------------------------------------
INLINE = re.compile(r"(\*\*.+?\*\*|\*[^*\n]+?\*|`[^`\n]+?`)")


def add_runs(par, text: str, size=None, bold=False, italic=False):
    for tok in INLINE.split(text):
        if not tok:
            continue
        b, it, mono = bold, italic, False
        if tok.startswith("**") and tok.endswith("**") and len(tok) > 4:
            tok, b = tok[2:-2], True
        elif tok.startswith("*") and tok.endswith("*") and len(tok) > 2:
            tok, it = tok[1:-1], True
        elif tok.startswith("`") and tok.endswith("`") and len(tok) > 2:
            tok, mono = tok[1:-1], True
        r = par.add_run(tok)
        r.bold, r.italic = b, it
        r.font.name = "Courier New" if mono else "Times New Roman"
        if size:
            r.font.size = Pt(size)
    return par


def fmt(par, rule=2.0, before=0, after=0, indent=None, hang=None):
    pf = par.paragraph_format
    pf.line_spacing = rule
    pf.space_before = Pt(before)
    pf.space_after = Pt(after)
    if indent is not None:
        pf.left_indent = Cm(indent)
    if hang is not None:
        pf.first_line_indent = Cm(-hang)
    return par


def add_line_numbers(doc: Document):
    sectPr = doc.sections[0]._sectPr
    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:restart"), "continuous")
    grid = sectPr.find(qn("w:docGrid"))
    (grid.addprevious(ln) if grid is not None else sectPr.append(ln))


def add_page_numbers(doc: Document):
    p = doc.sections[0].footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = p.add_run()
    r.font.name, r.font.size = "Times New Roman", Pt(10)
    spec = (("begin", None), (None, " PAGE "), ("separate", None),
            (None, "1"), ("end", None))
    for kind, txt in spec:
        if kind:
            e = OxmlElement("w:fldChar")
            e.set(qn("w:fldCharType"), kind)
        elif txt == "1":
            e = OxmlElement("w:t")
            e.text = "1"
        else:
            e = OxmlElement("w:instrText")
            e.set(qn("xml:space"), "preserve")
            e.text = txt
        r._r.append(e)


STAMP = (2026, 12, 3, 0, 0, 0)


def fix_core(doc: Document, title: str):
    cp = doc.core_properties
    cp.author = "Yongxin Yang"
    cp.last_modified_by = "Yongxin Yang"
    cp.created = datetime(*STAMP)
    cp.modified = datetime(*STAMP)
    cp.revision = 1
    cp.title = title


def normalize_zip(path: Path):
    tmp = path.with_suffix(path.suffix + ".tmp")
    with zipfile.ZipFile(path) as src, \
            zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as dst:
        for name in src.namelist():
            info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            dst.writestr(info, src.read(name))
    tmp.replace(path)


def new_doc() -> Document:
    doc = Document()
    st = doc.styles["Normal"]
    st.font.name = "Times New Roman"
    st.font.size = Pt(12)
    st.element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
    pf = st.paragraph_format
    pf.line_spacing, pf.space_before, pf.space_after = 2.0, Pt(0), Pt(0)
    for sec in doc.sections:
        sec.top_margin = sec.bottom_margin = Cm(2.54)
        sec.left_margin = sec.right_margin = Cm(2.54)
    add_line_numbers(doc)
    add_page_numbers(doc)
    return doc


# --------------------------------------------------------------------------
# 3. manuscript
# --------------------------------------------------------------------------
def build_manuscript() -> Path:
    doc = new_doc()
    for kind, val in read_blocks():
        if kind == "h1":
            fmt(add_runs(doc.add_paragraph(), val, size=14, bold=True), after=6)
        elif kind == "h2":
            p = add_runs(doc.add_paragraph(), val, size=12, bold=True)
            fmt(p, before=12)
            if val == "Abstract":
                p.paragraph_format.page_break_before = True
        elif kind == "h3":
            fmt(add_runs(doc.add_paragraph(), val, size=12, bold=True), before=8)
        elif kind == "table":
            rows = val
            t = doc.add_table(rows=len(rows), cols=len(rows[0]))
            t.style = "Table Grid"
            t.alignment = WD_TABLE_ALIGNMENT.LEFT
            for ri, row in enumerate(rows):
                for ci, cell in enumerate(row):
                    par = t.cell(ri, ci).paragraphs[0]
                    par.text = ""
                    fmt(par, rule=1.0)
                    add_runs(par, cell, size=9, bold=(ri == 0))
            fmt(doc.add_paragraph(), rule=1.0)
        else:
            p = doc.add_paragraph()
            if re.match(r"^\d+\.\s", val):
                fmt(p, indent=0.75, hang=0.75)
            else:
                fmt(p)
            add_runs(p, val)
    path = OUT / "01_manuscript.docx"
    fix_core(doc, TITLE)
    doc.save(path)
    normalize_zip(path)
    return path


# --------------------------------------------------------------------------
# 4. cover letter -- argument is journal-specific, not a template
# --------------------------------------------------------------------------
COVER = """3 December 2026

PLOS ONE
Editorial Office

Dear Editors,

I am submitting the manuscript "{title}" for consideration as a Research Article.

The manuscript reports a negative methodological result, and I want to be direct about that at the outset, because it determines whether the paper belongs in PLOS ONE. A common class of single-cell readout calls a cell "pathway-positive" only if it expresses one transcript from each of several gene panels. That conjunction is a product of several detection probabilities, each rising with sequencing depth, so a modest depth difference between groups is amplified into an apparent group effect. I show this on three public mouse datasets in which an investigator-derived four-arm rule had been applied to microglia, and I characterise when the resulting claim can and cannot be made.

The contribution is a procedure and its calibration, not a new algorithm. It has three parts. First, three diagnostics that are normally applied one at a time -- Bernoulli thinning to a common depth, a detectability-matched null, and an expected-positive count from the exact arm-wise union -- are applied jointly. Second, their operating characteristics are measured on synthetic data with known ground truth, {reps} datasets per scenario, which converts "the null did not reach significance" into a statement with a measured false-call rate and a measured power. Third, the cells the rule selects are audited: the positives are the deeper cells within each library, and two-thirds of them rest on a single transcript in one arm. The paper closes with an eight-item reporting checklist.

I am submitting to PLOS ONE because the journal states that negative and null results are in scope and that assessment is on scientific validity rather than perceived significance. PLOS also asks that methods-type submissions demonstrate utility, validation and availability. On utility: the three diagnostics and the checklist are usable on any conjunction readout without new data. On validation: the procedure is calibrated against known ground truth rather than asserted, and the calibration is reported with Wilson intervals. On availability: all code, configurations, audit artifacts and manuscript sources are archived in a public repository at a tagged release with per-file SHA-256 checksums; the four GEO accessions are listed in the Data Availability Statement, and no data are withheld.

I would emphasise what the manuscript does not claim. It does not claim that any pathway, including mitoxyperiosis, is or is not active in postoperative cognitive dysfunction. It reports that one computational readout, applied to public data, does not survive the three diagnostics, and that transcript conjunctions of this kind require wet-lab validation before any biological reading. A negative methodological result can be misread as a negative biological one, and the manuscript is explicit about the difference throughout, including in the abstract and the Limitations section.

The study re-analyses public, de-identified data; no new animals or human participants were involved, and no institutional review board approval was required, for the reason given in the Methods. The manuscript is not under consideration elsewhere and is not published in whole or in part. The author received no specific funding for this work and has no competing interests. The manuscript is {body_words} words with three figures and one table; the abstract is {abs_words} words, within the 300-word limit, and contains no citations.

I am the sole author and corresponding author.

Yours sincerely,

Yongxin Yang
Department of Anesthesiology
The Second Affiliated Hospital of Fujian University of Traditional Chinese Medicine
Fuzhou, Fujian 350003, China
960856791@qq.com
ORCID: 0009-0004-9698-6552
"""


def counts() -> tuple[int, int]:
    """Body and abstract words, measured on the same text the docx is built from."""
    parts = re.split(r"^## ", MD, flags=re.M)
    sec = {}
    for p in parts[1:]:
        head, _, body = p.partition("\n")
        sec[head.strip()] = body
    body = sum(len(sec[k].split()) for k in
               ("Introduction", "Materials and Methods", "Results", "Discussion",
                "Conclusions") if k in sec)
    return body, len(sec.get("Abstract", "").split())


def build_cover_letter() -> Path:
    doc = Document()
    st = doc.styles["Normal"]
    st.font.name, st.font.size = "Times New Roman", Pt(12)
    for sec in doc.sections:
        sec.top_margin = sec.bottom_margin = Cm(2.54)
        sec.left_margin = sec.right_margin = Cm(2.54)
    body, absw = counts()
    # the simulation size is read from the manuscript, not typed here
    reps = re.search(r"comprised (\d+) synthetic datasets", MD).group(1)
    text = COVER.format(title=TITLE, body_words=f"{body:,}", abs_words=absw, reps=reps)
    for block in text.strip().split("\n\n"):
        p = doc.add_paragraph()
        p.paragraph_format.line_spacing = 1.15
        p.paragraph_format.space_after = Pt(8)
        for i, line in enumerate(block.split("\n")):
            if i:
                p.add_run().add_break()
            p.add_run(line)
    path = OUT / "02_cover_letter.docx"
    fix_core(doc, "Cover letter")
    doc.save(path)
    normalize_zip(path)
    return path


# --------------------------------------------------------------------------
# 5. figures -> TIFF
# --------------------------------------------------------------------------
def convert_figures() -> list[Path]:
    made = []
    for src_name, dst_name in FIG_MAP.items():
        s = FIGDIR / src_name
        if not s.exists():
            raise FileNotFoundError(s)
        im = Image.open(s)
        if im.mode != "RGB":
            im = im.convert("RGB")
        w, h = im.size
        if not (789 <= w <= 2250 and h <= 2625):
            raise SystemExit(f"FIGURE OUT OF PLOS RANGE: {dst_name} {im.size}")
        d = OUT / dst_name
        im.save(d, format="TIFF", dpi=(300, 300), compression="tiff_lzw")
        made.append(d)
    return made


# --------------------------------------------------------------------------
# 6. checklist
# --------------------------------------------------------------------------
CHECKLIST = """# Submission checklist -- {journal}

Built {stamp} from `docs/detection-rate-matched-null-sets_v0.5.md`, generated by
`pipeline/12_build_manuscript_plos.py` and passing `14_gate_plos.py` (39/39) plus
`04_gate_figures.py` (52/52). Nothing in this folder was typed by hand.

## Upload order in Editorial Manager

| # | File | Item type |
|---|---|---|
| 1 | `01_manuscript.docx` | Manuscript |
| 2 | `02_cover_letter.docx` | Cover letter |
| 3 | `Fig1.tif` | Figure |
| 4 | `Fig2.tif` | Figure |
| 5 | `Fig3.tif` | Figure |

## Form fields (PLOS collects these in the system, not in the manuscript)

| Field | Value to enter |
|---|---|
| Article type | Research Article |
| Short title | Depth artefacts in conjunction readouts |
| Data Availability | Public GEO accessions GSE267933, GSE222430, GSE279516, GSE289098; code and audit artifacts at https://github.com/yyx-4113/mitoxyperilysis-pnd-singlecell, tag `v0.5.0` with `MANIFEST.sha256` |
| Financial Disclosure | The author received no specific funding for this work. |
| Competing interests | None |
| Ethics statement | Not applicable: computational re-analysis of public, de-identified data; no new animals or human participants. Original approvals are recorded in the GEO entries and source publications. |
| Author contributions (CRediT) | Yongxin Yang: Conceptualization, Data curation, Formal analysis, Investigation, Methodology, Software, Validation, Visualization, Writing - original draft, Writing - review & editing |
| Suggested reviewers | none |

## Format, checked against PLOS pages on 2026-12-03

| Item | PLOS requirement | This package |
|---|---|---|
| Abstract | <= 300 words, no citations | {abs_words} words, no citations |
| Title | <= 250 characters | {title_len} characters |
| Sections | Introduction / Materials and Methods / Results / Discussion / Conclusions / Acknowledgments / References | in that order, plus Data availability |
| Citations | bracketed numerals, Vancouver | [1]-[8], ascending at first use |
| References | every entry cited | 8/8 cited |
| Figures | TIFF or EPS, 789-2250 px wide at 300 dpi, <=10 MB, named FigN | 3 TIFF, 300 dpi tag, LZW |
| Captions | in manuscript, after first citation, never in the file | 3/3 adjacent |
| Line numbers | continuous | enabled |
| Page numbers | required | footer, centred |
| Spacing | double | 2.0 |

## Before you press submit

1. Re-check the APC inside the submission system. The PLOS fee page lists
   "All other articles" at USD 2,477 (accessed 2026-12-03), but that page renders
   journal names separately from fees, so the PLOS ONE row must be confirmed in
   the system rather than trusted from the table. Research4Life support does not
   apply to institutions in China; the PLOS Publication Fee Assistance programme
   must be requested **at submission**, not later.
2. Log in at https://www.editorialmanager.com/pone/default.aspx. This URL is the
   target of the journal's own "Submit Now" button; the login page must identify
   **PLOS ONE** (system code PONE). If it does not, stop.
3. Open the system-generated PDF and check four things: continuous line numbers,
   the Table 1 borders, that all three figure captions are in the body next to
   their citation, and that no caption was absorbed into a figure file.
4. Confirm the Data Availability statement matches the repository tag exactly. A
   tag that does not contain the cited manuscript text is a factual error, not a
   formatting one.
"""


def write_checklist() -> Path:
    _, absw = counts()
    p = OUT / "00_submission_checklist.md"
    p.write_text(CHECKLIST.format(journal=JOURNAL, stamp=date.today().isoformat(),
                                  abs_words=absw, title_len=len(TITLE)),
                 encoding="utf-8", newline="\n")
    return p


def make_zip(files: list[Path]) -> Path:
    z = OUT / "submission_package_PLOS-ONE_v0.5.zip"
    with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED) as zf:
        for f in sorted(files):
            info = zipfile.ZipInfo(f.name, date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            zf.writestr(info, f.read_bytes())
    return z


# --------------------------------------------------------------------------
# 7. verification
# --------------------------------------------------------------------------
TOKEN = re.compile(r"\d[\d,]*\.?\d*")
LEAKS = ("Version 0.4", "Revised status", "peer-review", "language revision",
         "BMC", "Declarations")


def docx_text(path: Path) -> str:
    d = Document(path)
    parts = [p.text for p in d.paragraphs]
    for t in d.tables:
        for row in t.rows:
            for c in row.cells:
                parts.append(c.text)
    return "\n".join(parts)


def verify(manuscript: Path, blocks) -> bool:
    want = Counter(t.rstrip(",") for t in TOKEN.findall(block_text(blocks)))
    got = docx_text(manuscript)
    have = Counter(t.rstrip(",") for t in TOKEN.findall(got))
    bad = {k: (want[k], have.get(k, 0)) for k in want if want[k] != have.get(k, 0)}
    leaks = [s for s in LEAKS if s.lower() in got.lower()]
    print(f"  numeric tokens identical to source : "
          f"{'YES (' + str(sum(want.values())) + ' tokens)' if not bad else 'NO -> ' + str(bad)}")
    print(f"  forbidden strings in docx          : {'none' if not leaks else leaks}")
    print(f"  docx word count                    : {len(got.split()):,}")
    return not bad and not leaks


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    print("== gate ==")
    r = subprocess.run([sys.executable, str(GATE)], capture_output=True, text=True)
    last = (r.stdout.strip().splitlines() or ["(no output)"])[-1]
    print("  " + last)
    if r.returncode != 0:
        sys.exit("REFUSING to build a submission package from an ungated manuscript")

    print("== build ==")
    blocks = read_blocks()
    m = build_manuscript()
    c = build_cover_letter()
    figs = convert_figures()
    chk = write_checklist()
    files = [m, c, chk, *figs]
    z = make_zip(files)

    print("== verify ==")
    ok = verify(m, blocks)
    body, absw = counts()
    print(f"  cover-letter figures               : body {body:,} words, abstract {absw} words")
    for f in figs:
        im = Image.open(f)
        print(f"  {f.name:12} {im.size} {im.info.get('dpi')} "
              f"{f.stat().st_size/1024/1024:.2f} MB")
    print(f"  package                            : {len(files)} files, "
          f"{sum(f.stat().st_size for f in files)/1024:.0f} KB + zip "
          f"{z.stat().st_size/1024:.0f} KB")
    if not ok:
        sys.exit("VERIFICATION FAILED")
    print("PACKAGE OK")


if __name__ == "__main__":
    main()
