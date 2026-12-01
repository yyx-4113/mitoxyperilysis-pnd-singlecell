#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
07_build_print_pdf.py  --  render print/invivo-plan_v0.1.html to a page-numbered A4 PDF.

The HTML is the editable source; this script produces the artefact that actually
gets printed and signed. Page numbers are stamped afterwards because Chromium
does not support @page margin boxes (counter(page)).

Run: python pipeline/07_build_print_pdf.py
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
HTML = ROOT / "print" / "invivo-plan_v0.1.html"
PDF = ROOT / "print" / "invivo-plan_v0.1.pdf"

EDGE_CANDIDATES = [
    r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
    r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
    r"C:\Program Files\Google\Chrome\Application\chrome.exe",
    r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
]


def render() -> int:
    exe = next((p for p in EDGE_CANDIDATES if Path(p).exists()), None)
    if exe is None:
        print("no chromium-based browser found; open the HTML and print manually")
        return 1
    cmd = [
        exe,
        "--headless=new",
        "--disable-gpu",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF}",
        HTML.as_uri(),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return 0


def stamp() -> None:
    import pymupdf

    doc = pymupdf.open(PDF)
    n = doc.page_count
    for i, page in enumerate(doc, start=1):
        w, h = page.rect.width, page.rect.height
        y = h - 22
        page.draw_line(pymupdf.Point(34, y - 8), pymupdf.Point(w - 34, y - 8),
                       color=(0.72, 0.76, 0.78), width=0.5)
        left = "DIR01-VIVO-v0.1  ·  体内层动物分组与样本量分配方案  ·  2026-12-01"
        right = f"第 {i} 页 / 共 {n} 页"
        try:
            page.insert_text(pymupdf.Point(34, y + 2), left, fontsize=6.6,
                             fontname="china-ss", color=(0.42, 0.45, 0.47))
            tw = pymupdf.get_text_length(right, fontname="china-ss", fontsize=6.6)
            page.insert_text(pymupdf.Point(w - 34 - tw, y + 2), right, fontsize=6.6,
                             fontname="china-ss", color=(0.42, 0.45, 0.47))
        except Exception:  # CJK font unavailable -> Latin fallback, still numbered
            page.insert_text(pymupdf.Point(34, y + 2), "DIR01-VIVO-v0.1", fontsize=6.6,
                             fontname="helv", color=(0.42, 0.45, 0.47))
            page.insert_text(pymupdf.Point(w - 70, y + 2), f"p. {i} / {n}", fontsize=6.6,
                             fontname="helv", color=(0.42, 0.45, 0.47))
    doc.saveIncr()
    doc.close()


def main() -> int:
    if render() != 0:
        return 1
    stamp()
    import pymupdf

    doc = pymupdf.open(PDF)
    print(f"pages={doc.page_count} bytes={PDF.stat().st_size}")
    for i, p in enumerate(doc, start=1):
        print(f"  page {i}: {len(p.get_text())} chars")
    return 0


if __name__ == "__main__":
    sys.exit(main())
