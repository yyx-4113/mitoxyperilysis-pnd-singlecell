#!/usr/bin/env python3
"""Parallel ranged downloader for slow NCBI links.

Single-connection throughput to ftp.ncbi.nlm.nih.gov is ~40 KB/s; 8 parallel
ranges reach ~180 KB/s (16/32 tested worse). Resumes from an existing partial
file by splitting only the remaining byte range.

Usage:
  python 05_parallel_fetch.py URL OUT_PATH [WORKERS]
"""

from __future__ import annotations

import math
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests


def size_of(url: str) -> int:
    r = requests.head(url, allow_redirects=True, timeout=60)
    r.raise_for_status()
    return int(r.headers["Content-Length"])


def fetch_range(url: str, start: int, end: int, dest: Path, tries: int = 4) -> int:
    want = end - start + 1
    for attempt in range(1, tries + 1):
        try:
            with requests.get(url, headers={"Range": f"bytes={start}-{end}"},
                              stream=True, timeout=300) as r:
                r.raise_for_status()
                if r.status_code != 206:
                    raise RuntimeError(f"Range ignored: {r.status_code}")
                with dest.open("wb") as fh:
                    for chunk in r.iter_content(1 << 20):
                        fh.write(chunk)
            got = dest.stat().st_size
            if got != want:
                raise RuntimeError(f"short read {got}/{want}")
            return got
        except Exception as e:  # noqa: BLE001
            if attempt == tries:
                raise
            print(f"retry {attempt}/{tries} bytes={start}-{end}: {e}", flush=True)
            time.sleep(2 * attempt)
    return 0


def main() -> None:
    if len(sys.argv) < 3:
        raise SystemExit("Need: URL OUT_PATH [WORKERS]")
    url, out = sys.argv[1], Path(sys.argv[2])
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    total = size_of(url)
    have = out.stat().st_size if out.exists() else 0
    if have > total:
        raise SystemExit(f"Existing file larger than remote: {have}>{total}")
    if have == total:
        print(f"already complete: {out} ({total} bytes)")
        return
    print(f"total={total} have={have} remaining={total - have} workers={workers}", flush=True)
    out.parent.mkdir(parents=True, exist_ok=True)

    remaining = total - have
    span = math.ceil(remaining / workers)
    jobs = []
    for i in range(workers):
        s = have + i * span
        e = min(total - 1, s + span - 1)
        if s <= e:
            jobs.append((i, s, e, out.with_suffix(out.suffix + f".part{i}")))

    done = 0
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = {ex.submit(fetch_range, url, s, e, p): (i, s, e, p) for i, s, e, p in jobs}
        for fut in as_completed(futs):
            n = fut.result()
            done += n
            print(f"part done {done}/{remaining} bytes ({done/1024/(time.time()-t0):.0f} KB/s)", flush=True)

    tmp = out.with_suffix(out.suffix + ".merge")
    with tmp.open("wb") as w:
        if have:
            with out.open("rb") as fh:
                while True:
                    b = fh.read(1 << 22)
                    if not b:
                        break
                    w.write(b)
        for _, _, _, p in jobs:
            with p.open("rb") as fh:
                while True:
                    b = fh.read(1 << 22)
                    if not b:
                        break
                    w.write(b)
    if tmp.stat().st_size != total:
        raise RuntimeError(f"merge size {tmp.stat().st_size} != {total}")
    os.replace(tmp, out)
    for _, _, _, p in jobs:
        p.unlink(missing_ok=True)
    print(f"complete: {out} {total} bytes in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
