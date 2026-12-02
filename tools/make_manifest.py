#!/usr/bin/env python3
"""Write MANIFEST.sha256 for every tracked file in this repository.

Excluded: raw downloads (data/), agent scratch (.workbuddy/), VCS metadata,
byte-code caches, and the manifest itself (it cannot hash itself).

Run from anywhere: the script anchors on its own location.

    python tools/make_manifest.py          # write MANIFEST.sha256
    python tools/make_manifest.py --check  # verify an existing manifest
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "MANIFEST.sha256"

SKIP_DIRS = {".git", "data", ".workbuddy", "__pycache__", ".ipynb_checkpoints",
             ".pytest_cache", "submission", "submission_plos"}   # submission/ is derived; see pipeline/11_*
SKIP_FILES = {"MANIFEST.sha256"}
SKIP_SUFFIX = {".pyc", ".pyo", ".swp"}


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def walk() -> list[Path]:
    files = []
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT)
        if any(part in SKIP_DIRS for part in rel.parts[:-1]):
            continue
        if rel.name in SKIP_FILES or rel.suffix in SKIP_SUFFIX:
            continue
        files.append(p)
    return files


def main(argv: list[str]) -> int:
    files = walk()
    lines = [f"{digest(p)}  {p.relative_to(ROOT).as_posix()}" for p in files]

    if "--check" in argv:
        if not OUT.exists():
            print("MANIFEST.sha256 missing")
            return 1
        recorded = {}
        for line in OUT.read_text(encoding="utf-8").splitlines():
            if line.strip():
                h, _, name = line.partition("  ")
                recorded[name] = h
        current = dict(reversed(line.split("  ", 1)) for line in lines)
        missing = [k for k in recorded if k not in current]
        changed = [k for k in recorded if k in current and recorded[k] != current[k]]
        added = [k for k in current if k not in recorded]
        for label, items in (("MISSING", missing), ("CHANGED", changed), ("UNTRACKED", added)):
            for item in items:
                print(f"{label:10} {item}")
        ok = not (missing or changed or added)
        print(f"MANIFEST {'OK' if ok else 'MISMATCH'}: {len(current)} files")
        return 0 if ok else 1

    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    total = sum(p.stat().st_size for p in files)
    print(f"WROTE {OUT} ({len(files)} files, {total / 1024 / 1024:.1f} MB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
