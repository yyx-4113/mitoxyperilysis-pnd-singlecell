#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
08_gate_invivo.py  --  consistency gate for the in-vivo plan.

Same rule as the other gates: every expected value is derived from the artefacts
(config + results/*.json|tsv), never typed in by hand. A stale number in the plan,
the print HTML, or the allocation tables makes this fail.

Checks
  A  config vs allocation: per-arm counts, cage size, complete blocks, day balance
  B  plan (docs/invivo-plan_v0.1.md) numbers == results
  C  print HTML numbers == results  (the printed copy cannot drift from the plan)
  D  PDF exists, 4-6 pages, carries the footer with the document ID and page numbers
  E  audit ledger refresh

Run: python pipeline/08_gate_invivo.py
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent.parent
MD = ROOT / "docs" / "invivo-plan_v0.1.md"
HTML = ROOT / "print" / "invivo-plan_v0.1.html"
PDF = ROOT / "print" / "invivo-plan_v0.1.pdf"

checks: list[tuple[str, bool, str]] = []


def chk(label: str, ok: bool, detail: str = "") -> None:
    checks.append((label, bool(ok), detail))


def nums(text: str) -> list[float]:
    return [float(m.group()) for m in re.finditer(r"\d+\.\d+", text)]


def has_num(pool: list[float], v: float, rel: float = 2e-4, absolute: float = 5e-5) -> bool:
    return any(abs(x - v) <= max(absolute, abs(v) * rel) for x in pool)


def main() -> int:
    cfg = yaml.safe_load((ROOT / "config" / "direction01_config.yaml").read_text(encoding="utf-8"))
    plan = cfg["in_vivo_plan"]
    design = json.loads((ROOT / "results" / "invivo_design.json").read_text(encoding="utf-8"))
    summary = json.loads((ROOT / "results" / "invivo_allocation_summary.json").read_text(encoding="utf-8"))
    md = MD.read_text(encoding="utf-8")
    html = HTML.read_text(encoding="utf-8")
    md_nums, html_nums = nums(md), nums(html)

    # ---- A: allocation integrity ----------------------------------------
    for stage, spec in plan["stages"].items():
        n = int(spec["n_per_cell"])
        f = ROOT / "results" / f"invivo_allocation_{stage}.tsv"
        chk(f"{stage}: allocation file exists", f.exists())
        if not f.exists():
            continue
        df = pd.read_csv(f, sep="\t")
        counts = df.groupby(["fasting_h", "surgery"]).size()
        chk(f"{stage}: every arm has exactly n={n}", bool((counts == n).all()),
            f"min={counts.min()} max={counts.max()}")
        chk(f"{stage}: animal count == cells x n", len(df) == len(counts) * n, f"{len(df)}")
        cage_sizes = df.groupby("cage").size().unique().tolist()
        chk(f"{stage}: cage size == {plan['cage_size']}", cage_sizes == [int(plan["cage_size"])], str(cage_sizes))
        if len(counts) == 4:
            per_cage = df.groupby("cage").apply(lambda g: g.groupby(["fasting_h", "surgery"]).ngroups, include_groups=False)
            chk(f"{stage}: complete blocks (4 distinct arms per cage)", bool((per_cage == 4).all()),
                str(sorted(per_cage.unique().tolist())))
        day_counts = df.groupby(["surgery_day", "fasting_h", "surgery"]).size()
        chk(f"{stage}: day-by-arm balance within 1", int(day_counts.max() - day_counts.min()) <= 1,
            f"{int(day_counts.min())}-{int(day_counts.max())}")
        chk(f"{stage}: blinding codes unique", df.blinding_code.is_unique)

    # ---- B/C: numbers in both renderings --------------------------------
    totals = design["animals"]
    for k, v in totals.items():
        chk(f"plan states {k} = {v} animals", f"{v} 只" in md, str(v))
        chk(f"print states {k} = {v} animals", f"{v} 只" in html, str(v))

    # tripwire: no stray "N 只" counts anywhere in either rendering
    allowed = {1, 2, int(plan["cage_size"])} | {int(v) for v in totals.values()} | {
        int(spec["n_per_cell"]) for spec in plan["stages"].values()
    }
    allowed |= {int(v) for v in design["n_by_delta"].values()}
    allowed |= {4 * int(v) for v in design["n_by_delta"].values()}
    for name, text in (("plan", md), ("print", html)):
        found = {int(m.group(1)) for m in re.finditer(r"(\d+)\s*只", text)}
        extra = sorted(found - allowed)
        chk(f"{name}: no stray animal counts", not extra, f"stray={extra} allowed={sorted(allowed)}")

    chk("plan states n_main = 11", f"n={design['n_main']}" in md or f"× {design['n_main']}" in md, str(design["n_main"]))
    for key in ["mde_at_n_main", "mde_at_n8", "mde_at_n12"]:
        v = design[key]
        chk(f"plan quotes {key} = {v}", has_num(md_nums, v), f"{v}")
        chk(f"print quotes {key} = {v}", has_num(html_nums, v), f"{v}")

    # n by delta table, structural match
    deltas = ["1.2", "1.5", "1.8", "2.0", "2.5", "3.0"]
    ns = [design["n_by_delta"][d] for d in deltas]
    pat_md = r"\|\s*" + r"\s*\|\s*".join(rf"{d}" for d in deltas) + r"\s*\|"
    row_md = r"\|\s*所需 n/格\s*\|\s*" + r"\s*\|\s*".join(str(x) for x in ns) + r"\s*\|"
    chk("plan has the n-by-delta row matching results", bool(re.search(row_md, md)), row_md)
    chk("plan has the delta header row", bool(re.search(pat_md, md)))
    anchor = html.find(">n／格<")
    slice_html = html[anchor:] if anchor >= 0 else ""
    chk("print has the n-by-delta row label", anchor >= 0)
    chk("print has the n-by-delta values in order",
        all(f'>{x}<' in slice_html for x in ns)
        and slice_html.find(f">{ns[0]}<") < slice_html.find(f">{ns[5]}<"),
        str(ns))

    # ICC back-fill table
    icc_tab = pd.read_csv(ROOT / "results" / "in_vivo_n_by_icc.tsv", sep="\t")
    for _, r in icc_tab[icc_tab.icc.isin([0.05, 0.10, 0.20, 0.30, 0.50]) & (icc_tab.cells_per_animal == 30)].iterrows():
        for col in ["deff", "reliability_of_animal_mean"]:
            v = float(r[col])
            chk(f"plan quotes ICC {r.icc} k30 {col}={v}", has_num(md_nums, v), f"{v}")
            chk(f"print quotes ICC {r.icc} k30 {col}={v}", has_num(html_nums, v), f"{v}")

    # ---- D: PDF ----------------------------------------------------------
    chk("print PDF exists", PDF.exists())
    if PDF.exists():
        import pymupdf

        doc = pymupdf.open(PDF)
        chk("PDF page count 4-6", 4 <= doc.page_count <= 6, str(doc.page_count))
        first = doc[0].get_text()
        chk("PDF footer carries document ID", "DIR01-VIVO-v0.1" in first)
        chk("PDF footer carries page numbers", f"第 1 页 / 共 {doc.page_count} 页" in first)
        pdf_text = "".join(pg.get_text() for pg in doc)
        chk("PDF contains the MDE value", f"{design['mde_at_n_main']:.3f}" in pdf_text, f"{design['mde_at_n_main']:.3f}")
        chk("PDF contains the main-cohort animal count",
            f"{design['animals']['V2_main']} 只" in pdf_text, str(design["animals"]["V2_main"]))
        chk("PDF keeps all section headings",
            all(h in "".join(p.get_text() for p in doc) for h in ["摘要", "分组表", "样本量", "随机化", "终点与统计", "签署"]))

    # ---- E: ledger -------------------------------------------------------
    ledger = {}
    for p in sorted(
        list((ROOT / "docs").glob("*")) + list((ROOT / "results").glob("*"))
        + list((ROOT / "protocols").glob("*")) + list((ROOT / "pipeline").glob("*.py"))
        + list((ROOT / "config").glob("*.yaml")) + list((ROOT / "figures").glob("*"))
        + list((ROOT / "print").glob("*")) + [ROOT / "README.md"]
    ):
        if p.is_file() and p.name not in {"direction01_audit.json", "direction01_invivo_audit.json"}:
            ledger[str(p.relative_to(ROOT)).replace("\\", "/")] = hashlib.sha256(p.read_bytes()).hexdigest()
    (ROOT / "results" / "direction01_invivo_audit.json").write_text(
        json.dumps({"n_files": len(ledger), "sha256": ledger}, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    chk("in-vivo audit ledger written", (ROOT / "results" / "direction01_invivo_audit.json").exists())

    passed = sum(1 for _, ok, _ in checks if ok)
    for label, ok, detail in checks:
        if not ok:
            print(f"FAIL  {label}   [{detail}]")
    print(f"\ngate: {passed}/{len(checks)} passed")
    return 0 if passed == len(checks) else 1


if __name__ == "__main__":
    sys.exit(main())
