#!/usr/bin/env python3
# Stage 4: audit ledger - checksums, software versions, no-result guard.
# Status: implemented; run after real inputs exist.
# Usage: python 04_audit_report.py <config.yaml> <outdir> [input files...]

import hashlib
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    if len(sys.argv) < 3:
        raise SystemExit("Need: config.yaml outdir [input files...]")
    cfg_path, outdir = Path(sys.argv[1]), Path(sys.argv[2])
    inputs = [Path(p) for p in sys.argv[3:]]
    outdir.mkdir(parents=True, exist_ok=True)

    try:
        import yaml
        cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    except ImportError:
        cfg = {"warning": "PyYAML unavailable; config not parsed"}

    versions = {"python": platform.python_version(), "platform": platform.platform()}
    for pkg in ("numpy", "pandas", "scanpy", "scipy", "yaml"):
        try:
            mod = __import__(pkg)
            versions[pkg] = getattr(mod, "__version__", "unknown")
        except Exception:
            versions[pkg] = "not installed"

    ledger = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "config": str(cfg_path),
        "config_sha256": sha256(cfg_path),
        "software": versions,
        "inputs": [{"path": str(p), "bytes": p.stat().st_size, "sha256": sha256(p)}
                   for p in inputs if p.exists()],
        "missing_inputs": [str(p) for p in inputs if not p.exists()],
        "declared_software_versions": cfg.get("software", {}),
        "result_claim_guard": (
            "This ledger records checksums and software versions only. Computed scores are "
            "predictive proxies, not evidence of membrane lysis or mTORC2 activation; "
            "interpretation and decision-rule outcomes are in docs/execution-report_v0.2.md."
        ),
    }
    (outdir / "audit_ledger.json").write_text(
        json.dumps(ledger, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(ledger, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
