#!/usr/bin/env python3
"""End-to-end negative controls: corrupt a real file, run the real gate, restore.

The in-gate mutation tests check the check logic. This script additionally proves
that the gate executable fails on an actually corrupted artifact on disk.

Run: python pipeline/05_negative_controls_e2e.py
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DOC = ROOT / "docs" / "detection-rate-matched-null-sets_v0.3.md"
AUDIT = ROOT / "results" / "methods_figure_audit.json"
G2 = ROOT / "pipeline" / "02_gate_manuscript.py"
G4 = ROOT / "pipeline" / "04_gate_figures.py"


def run_gate(script: Path) -> tuple[int, str]:
    p = subprocess.run([sys.executable, str(script)], cwd=ROOT,
                       capture_output=True, text=True)
    return p.returncode, (p.stdout + p.stderr).strip()


def main() -> int:
    original_doc = DOC.read_text(encoding="utf-8")
    original_audit = AUDIT.read_text(encoding="utf-8")
    results = []

    def check(name: str, mutate_doc: str | None, mutate_audit: dict | None, gate: Path):
        # A mutation that does not change the file proves nothing. Catch the silent
        # no-op explicitly: that failure mode is how this script previously reported
        # PASS while pointing at a superseded manuscript.
        if mutate_doc is not None and mutate_doc == original_doc:
            results.append((name + " [MUTATION WAS A NO-OP]", False, "(text unchanged)"))
            return
        try:
            if mutate_doc is not None:
                DOC.write_text(mutate_doc, encoding="utf-8", newline="\n")
            if mutate_audit is not None:
                AUDIT.write_text(json.dumps(mutate_audit, indent=2), encoding="utf-8", newline="\n")
            rc, out = run_gate(gate)
            first = out.splitlines()[0] if out else "(no output)"
            results.append((name, rc != 0, first))
        finally:
            DOC.write_text(original_doc, encoding="utf-8", newline="\n")
            AUDIT.write_text(original_audit, encoding="utf-8", newline="\n")

    # Repeated number: only ONE of several instances is corrupted.
    check("doc: abstract 'ratio 1.60'",
          original_doc.replace("ratio 1.60", "ratio 9.99", 1), None, G2)
    # Unique number.
    check("doc: null median 1.569",
          original_doc.replace("median ratio of 1.569", "median ratio of 9.999", 1), None, G2)
    # Text reference that appears in two places.
    check("doc: one of several 'Figure 1'",
          original_doc.replace("Figure 1", "", 1), None, G4)
    # Audit field consumed by the figure gate.
    a = json.loads(original_audit)
    a["figure2"]["gse222430_undefined"] = 9.99
    a2 = json.loads(original_audit)
    a2["figure3"]["b_called_specific"] = 0.11
    a3 = json.loads(original_audit)
    a3["figure1"]["gse222430_expected"] = 9.99
    check("audit: gse222430_undefined", None, a, G4)
    check("audit: figure3 b_called_specific", None, a2, G4)
    check("audit: figure1 gse222430_expected", None, a3, G4)

    ok = all(rejected for _, rejected, _ in results)
    print("END-TO-END NEGATIVE CONTROLS")
    for name, rejected, first in results:
        print(f"  {'PASS' if rejected else 'FAIL'}  {name} -> {first}")
    rc2, out2 = run_gate(G2)
    rc4, out4 = run_gate(G4)
    print(f"  RESTORED  gate2 rc={rc2}: {out2.splitlines()[0]}")
    print(f"  RESTORED  gate4 rc={rc4}: {out4.splitlines()[0]}")
    return 0 if ok and rc2 == 0 and rc4 == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
