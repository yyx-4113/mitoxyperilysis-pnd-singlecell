#!/usr/bin/env python3
"""Stage 3b - extract pre-specified GSE291019 members from the 2.34 GB tar via HTTP Range.

GEO lists per-sample matrices only as members of GSE291019_RAW.tar; there are no
standalone URLs. Downloading the whole tar wastes bandwidth, so we parse tar headers
with 512-byte range requests and fetch only the six pre-specified donors.

Usage: python 03_fetch_tar_members.py <config.yaml>
"""

from __future__ import annotations

import json
import math
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests
import yaml

URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE291nnn/GSE291019/suppl/GSE291019_RAW.tar"
PREFIXES = ["GSM8827637_N1", "GSM8827638_N2", "GSM8827639_N3",
            "GSM8827646_D1", "GSM8827647_D2", "GSM8827648_D3"]
SUFFIXES = ["barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"]
WANTED = {f"{p}_{s}" for p in PREFIXES for s in SUFFIXES}


WORKERS = 8  # 8 parallel ranges ~= 230 KB/s; 16-32 tested worse on this link


def get_range(start: int, end: int, tries: int = 3) -> bytes:
    for attempt in range(1, tries + 1):
        try:
            r = requests.get(URL, headers={"Range": f"bytes={start}-{end}"}, timeout=180)
            r.raise_for_status()
            if r.status_code != 206:
                raise RuntimeError(f"Server ignored Range: {r.status_code}")
            return r.content
        except Exception:
            if attempt == tries:
                raise
    raise RuntimeError("unreachable")


def fetch_member(start: int, size: int, dest: Path) -> dict:
    """Fetch one tar member in WORKERS parallel byte ranges, then merge in order."""
    if dest.exists() and dest.stat().st_size == size:
        return {"name": dest.name, "size": size, "status": "cached"}
    span = math.ceil(size / WORKERS)
    parts = []
    for i in range(WORKERS):
        s = start + i * span
        e = min(start + size - 1, s + span - 1)
        if s <= e:
            parts.append((i, s, e, dest.with_suffix(dest.suffix + f".part{i}")))

    def grab(job):
        _, s, e, p = job
        p.write_bytes(get_range(s, e))
        return p.stat().st_size

    with ThreadPoolExecutor(max_workers=WORKERS) as ex:
        list(ex.map(grab, parts))
    with dest.open("wb") as w:
        for _, _, _, p in parts:
            w.write(p.read_bytes())
            p.unlink(missing_ok=True)
    if dest.stat().st_size != size:
        raise RuntimeError(f"size mismatch {dest.name}: {dest.stat().st_size} != {size}")
    return {"name": dest.name, "size": size, "status": "downloaded"}


def parse_header(block: bytes, offset: int) -> tuple[str, int, str]:
    name = block[0:100].split(b"\0")[0].decode("ascii", errors="replace")
    if not name:
        return "", 0, ""
    size_raw = block[124:136].split(b"\0")[0].strip()
    size = int(size_raw, 8) if size_raw else 0
    typeflag = chr(block[156]) if block[156] else "0"
    prefix = block[345:500].split(b"\0")[0].decode("ascii", errors="replace")
    if prefix:
        name = prefix + "/" + name
    return name, size, typeflag


def main() -> None:
    cfg = yaml.safe_load(Path("config/central_config.yaml").read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"])
    dest = ws / cfg["paths"]["raw_dir"] / "GSE291019"
    dest.mkdir(parents=True, exist_ok=True)
    h = requests.head(URL, allow_redirects=True, timeout=60)
    h.raise_for_status()
    total = int(h.headers["Content-Length"])
    if h.headers.get("Accept-Ranges") != "bytes":
        raise RuntimeError("Range requests unsupported")

    found: dict[str, tuple[int, int]] = {}
    off = 0
    n_headers = 0
    while off + 512 <= total:
        hdr = get_range(off, off + 511)
        if hdr == b"\0" * 512:
            break
        name, size, typ = parse_header(hdr, off)
        if not name:
            break
        n_headers += 1
        if name in WANTED:
            found[name] = (off + 512, size)
        off += 512 + int(math.ceil(size / 512.0) * 512)
        if off >= total:
            break

    missing = sorted(WANTED - set(found))
    if missing:
        raise RuntimeError("Members not found in tar: " + ", ".join(missing))

    # One member at a time, each internally parallel: 6 members x 8 ranges = 48
    # connections overloaded this link, so serialise members to stay near 230 KB/s.
    results = []
    for name in sorted(WANTED):
        start, size = found[name]
        res = fetch_member(start, size, dest / name)
        res["name"] = name
        res["tar_offset"] = start
        results.append(res)
        print(f"{name}: {res['status']} {size} bytes", flush=True)
    manifest = {
        "source": URL, "tar_bytes": total, "n_headers_scanned": n_headers,
        "subset_rule": "first 3 non-POD + first 3 POD by GEO sample order (not random)",
        "members": results,
    }
    (ws / cfg["paths"]["results_dir"] / "stage3b_tar_extraction.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
