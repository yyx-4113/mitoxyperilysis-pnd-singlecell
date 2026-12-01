#!/usr/bin/env python3
"""Stage 3b - extract GSE291019 10x matrices from the 2.34 GB RAW.tar via HTTP Range.

There are no per-sample URLs: every matrix lives inside GSE291019_RAW.tar. Parsing the
tar header stream with 512-byte range requests lets us skip the payload of donors we do
not need, and lets us fetch any donor independently.

Resume behaviour: an existing `*.gz` shorter than its tar-recorded size is treated as a
valid byte prefix and continued from that offset. This is safe because the member is a
plain byte string and we always append the exact remaining suffix.

Usage:
  python 03b_fetch_all.py --scan-only            # write tar_manifest.json, no payload
  python 03b_fetch_all.py --donors N1,N2,D1      # fetch a subset
  python 03b_fetch_all.py                        # fetch all members listed in filelist
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
import yaml

URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE291nnn/GSE291019/suppl/"
       "GSE291019_RAW.tar")
WORKERS = 8  # 8 ranges ~= 200-230 KB/s here; 16 and 32 both measured worse
CHUNK = 4 * 1024 * 1024


def get_range(start: int, end: int, tries: int = 4) -> bytes:
    last = None
    for _ in range(tries):
        try:
            r = requests.get(URL, headers={"Range": f"bytes={start}-{end}"}, timeout=240)
            r.raise_for_status()
            if r.status_code != 206:
                raise RuntimeError(f"server ignored Range: {r.status_code}")
            return r.content
        except Exception as exc:  # noqa: BLE001 - retried, then re-raised
            last = exc
    raise RuntimeError(f"range {start}-{end} failed: {last}")


def scan_tar(total: int) -> dict[str, dict]:
    members: dict[str, dict] = {}
    off = 0
    while off + 512 <= total:
        hdr = get_range(off, off + 511)
        if hdr == b"\0" * 512:
            break
        name = hdr[0:100].split(b"\0")[0].decode("ascii", errors="replace")
        if not name:
            break
        size_raw = hdr[124:136].split(b"\0")[0].strip()
        size = int(size_raw, 8) if size_raw else 0
        if hdr[156:157] not in (b"0", b"\0", b""):
            # non-regular member (dir/link): no payload
            size = size
        members[name] = {"offset": off + 512, "size": size}
        off += 512 + int(math.ceil(size / 512.0) * 512)
        if off >= total:
            break
    return members


def fetch_one(name: str, offset: int, size: int, dest: Path) -> dict:
    out = dest / name
    have = out.stat().st_size if out.exists() else 0
    if have > size:
        have = 0
        out.unlink()
    if have == size:
        return {"name": name, "size": size, "status": "cached"}

    remaining = size - have
    nsplit = max(1, min(WORKERS, math.ceil(remaining / CHUNK)))
    span = math.ceil(remaining / nsplit)
    jobs = []
    for i in range(nsplit):
        s = offset + have + i * span
        e = min(offset + size - 1, s + span - 1)
        if s <= e:
            jobs.append((i, s, e, dest / f"{name}.r{i}"))

    def grab(job):
        _, s, e, p = job
        p.write_bytes(get_range(s, e))
        return p.stat().st_size

    with ThreadPoolExecutor(max_workers=len(jobs)) as ex:
        list(ex.map(grab, jobs))

    mode = "ab" if have else "wb"
    with out.open(mode) as w:
        for _, _, _, p in jobs:
            w.write(p.read_bytes())
            p.unlink(missing_ok=True)

    got = out.stat().st_size
    if got != size:
        raise RuntimeError(f"size mismatch {name}: {got} != {size}")
    return {"name": name, "size": size, "resumed_from": have,
            "status": "resumed" if have else "downloaded"}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/central_config.yaml")
    ap.add_argument("--donors", default="", help="comma list like N1,N2,D1; empty = all")
    ap.add_argument("--scan-only", action="store_true")
    args = ap.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"])
    dest = ws / cfg["paths"]["raw_dir"] / "GSE291019"
    res_dir = ws / cfg["paths"]["results_dir"]
    dest.mkdir(parents=True, exist_ok=True)
    res_dir.mkdir(parents=True, exist_ok=True)

    h = requests.head(URL, allow_redirects=True, timeout=60)
    h.raise_for_status()
    total = int(h.headers["Content-Length"])

    members = scan_tar(total)
    donors: dict[str, list[str]] = {}
    for name in members:
        m = re.match(r"GSM(\d+)_([ND]\d+)_(barcodes\.tsv\.gz|features\.tsv\.gz|matrix\.mtx\.gz)$",
                     name)
        if m:
            donors.setdefault(m.group(2), []).append(name)
    manifest = {
        "source": URL, "tar_bytes": total,
        "n_members": len(members),
        "donors": {d: {"files": sorted(v),
                       "matrix_bytes": next(
                           (members[f]["size"] for f in v
                            if f.endswith("_matrix.mtx.gz")), None),
                       "gsm": sorted(v)[0].split("_")[0]}
                   for d, v in sorted(donors.items())},
        "total_matrix_bytes": sum(
            members[f]["size"] for f in members if f.endswith("_matrix.mtx.gz")),
        "members": members,
    }
    (dest / "tar_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"scanned {len(members)} members, {len(donors)} donors", flush=True)
    for d in sorted(donors):
        mb = manifest["donors"][d]["matrix_bytes"]
        print(f"  {d}: matrix {mb/1048576:.1f} MB" if mb else f"  {d}: no matrix",
              flush=True)

    if args.scan_only:
        return 0

    want = ([x.strip() for x in args.donors.split(",") if x.strip()]
            if args.donors else sorted(donors))
    missing = [d for d in want if d not in donors]
    if missing:
        raise SystemExit(f"donors not in tar: {missing}")

    results = []
    for d in want:
        for name in sorted(donors[d]):
            info = members[name]
            r = fetch_one(name, info["offset"], info["size"], dest)
            results.append(r)
            print(f"{name}: {r['status']} {info['size']} bytes", flush=True)

    log = {"source": URL, "tar_bytes": total, "requested_donors": want,
           "members": results}
    (res_dir / "stage3b_tar_extraction.json").write_text(
        json.dumps(log, indent=2), encoding="utf-8")
    print(f"done: {sum(1 for r in results if r['status'] != 'cached')} fetched, "
          f"{sum(1 for r in results if r['status'] == 'cached')} cached", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
