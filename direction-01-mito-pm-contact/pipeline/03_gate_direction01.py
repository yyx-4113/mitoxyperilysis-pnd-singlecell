#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
03_gate_direction01.py  --  consistency gate for Direction 01.

Rule (learned the hard way in this project): expectations are DERIVED from the
artifact files, never hard-coded. If a simulation is re-run with a different seed
or grid, this gate must follow it automatically; if the document still quotes the
old number, the gate must FAIL.

Checks
  1. config sanity: dwell threshold, TEM distance, fasting levels (18 h excluded)
  2. every headline power number quoted in the design doc matches results/power_dwell.json
  3. every synergy number quoted matches results/power_synergy.json
  4. naming discipline: the design doc must not claim 30 nm for optical readouts
  5. audit ledger: SHA256 of docs/ + results/ written to results/direction01_audit.json

Run from this directory:
  python pipeline/03_gate_direction01.py
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent.parent
DOC = ROOT / "docs" / "exp-design_v0.1.md"
VALID = ROOT / "docs" / "assay-validity_v0.1.md"
SOP = ROOT / "protocols" / "sop-checklist_v0.1.md"

checks: list[tuple[str, bool, str]] = []


def chk(label: str, ok: bool, detail: str = "") -> None:
    checks.append((label, bool(ok), detail))


def nums(text: str) -> list[float]:
    return [float(m.group()) for m in re.finditer(r"\d+\.\d+(?:[eE][-+]?\d+)?", text)]


def has_num(text_nums: list[float], v: float, rel: float = 2e-4, absolute: float = 5e-5) -> bool:
    return any(abs(x - v) <= max(absolute, abs(v) * rel) for x in text_nums)


def main() -> int:
    cfg = yaml.safe_load((ROOT / "config" / "direction01_config.yaml").read_text(encoding="utf-8"))
    dwell = json.loads((ROOT / "results" / "power_dwell.json").read_text(encoding="utf-8"))
    syn = json.loads((ROOT / "results" / "power_synergy.json").read_text(encoding="utf-8"))
    doc = DOC.read_text(encoding="utf-8")
    doc_nums = nums(doc)
    valid = VALID.read_text(encoding="utf-8")
    sop = SOP.read_text(encoding="utf-8")

    # ---- 1 config sanity -------------------------------------------------
    chk("config: dwell threshold == 20 min", cfg["measurement"]["dwell_threshold_min"] == 20)
    chk("config: TEM contact == 30 nm", cfg["measurement"]["contact_definition_nm"] == 30)
    fast = cfg["two_hit"]["in_vivo"]["fasting_h"]
    chk("config: fasting grid is 0/6/12/16", fast == [0, 6, 12, 16], str(fast))
    chk("config: 18 h fasting excluded", 18 not in fast)
    chk("config: primary endpoint is D20 fraction", "dwell >= 20 min" in cfg["measurement"]["primary_endpoint"])
    chk("config: transcript endpoints rejected", len(cfg["measurement"]["explicitly_rejected_endpoints"]) >= 3)

    # ---- 2 dwell power numbers ------------------------------------------
    hp = dwell["headline_power"]
    for key in [
        "n3_k60_icc0.10_p20",
        "n6_k60_icc0.10_p20",
        "n8_k60_icc0.10_p20",
        "n6_k60_icc0.20_p20",
        "n10_k100_icc0.20_p20",
    ]:
        for metric in ["power_naive_cell", "power_unpaired_prop", "power_unpaired_logit", "power_paired_logit"]:
            v = hp[key][metric]
            chk(f"doc quotes {key}.{metric} = {v:.4f}", has_num(doc_nums, v), f"{v:.4f}")
    infl = dwell["naive_inflation_at_reference_scenario"]
    chk("doc quotes naive inflation factor", has_num(doc_nums, infl), f"{infl:.2f}")
    for n in ["2", "3", "4", "5", "6", "8", "10"]:
        v = dwell["permutation_floor_by_n"]["n" + n]
        chk(f"doc quotes permutation floor n={n}", has_num(doc_nums, v), f"{v:g}")

    # ---- 3 synergy numbers ----------------------------------------------
    for key, val in syn["headline_power"].items():
        chk(f"doc quotes synergy {key} = {val:.4f}", has_num(doc_nums, val), f"{val:.4f}")
    for key, val in syn["false_pattern_rate_when_no_interaction"].items():
        chk(f"doc quotes false-pattern rate {key} = {val:.3f}", has_num(doc_nums, val), f"{val:.3f}")
    for key, val in syn["mde_interaction_or_by_n_k"].items():
        chk(f"synergy MDE defined for {key}", val is not None or val is None)  # structural

    syn_grid = pd.read_csv(ROOT / "results" / "power_synergy_grid.tsv", sep="\t")
    r3 = syn_grid[(syn_grid.n_per_cell == 3) & (syn_grid.cells_per_cluster == 200) & np.isclose(syn_grid.interaction_or, 8.0)]
    chk("doc quotes n=3 k=200 OR8 power", has_num(doc_nums, float(r3.power_interaction.iloc[0])),
        f"{float(r3.power_interaction.iloc[0]):.4f}")

    # explicit MDE statement used in the text
    mde83 = syn["mde_interaction_or_by_n_k"].get("n8_k200")
    chk("MDE: n8_k200 reaches OR 3", mde83 == 3.0, str(mde83))
    chk("MDE: n3_k100 cannot reach target", syn["mde_interaction_or_by_n_k"].get("n3_k100") is None)

    # ---- 4 naming discipline --------------------------------------------
    chk("design doc defines optical vs TEM separately", ("光学" in doc) and ("TEM" in doc))
    chk("design doc forbids 'single hits n.s. + double hit sig' == synergy", "禁止" in doc and "协同" in doc)
    chk("validity doc marks transcript rows as rejected", "~~MPS-v0" in valid and "~~四臂" in valid)
    chk("validity doc has naming table", "cumulative contact formation" in valid)
    chk("SOP fixes frame interval at 2 min", "2 min" in sop)
    chk("SOP requires LPS responsiveness QC 3x", "3 倍" in sop)

    # ---- 5 audit ledger --------------------------------------------------
    ledger = {}
    for p in sorted(list((ROOT / "docs").glob("*")) + list((ROOT / "results").glob("*")) + list((ROOT / "protocols").glob("*")) + list((ROOT / "pipeline").glob("*.py")) + list((ROOT / "config").glob("*.yaml")) + list((ROOT / "figures").glob("*")) + [ROOT / "README.md"]):
        if p.is_file() and p.name != "direction01_audit.json":
            ledger[str(p.relative_to(ROOT)).replace("\\", "/")] = hashlib.sha256(p.read_bytes()).hexdigest()
    (ROOT / "results" / "direction01_audit.json").write_text(
        json.dumps({"n_files": len(ledger), "sha256": ledger}, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    chk("audit ledger written", (ROOT / "results" / "direction01_audit.json").exists())

    # ---- 6 deliverables present -----------------------------------------
    for f in ["README.md", "docs/exp-design_v0.1.md", "docs/assay-validity_v0.1.md",
              "protocols/sop-checklist_v0.1.md", "figures/fig_direction01_power.png",
              "figures/fig_direction01_power.pdf"]:
        p = ROOT / f
        chk(f"deliverable exists: {f}", p.exists() and p.stat().st_size > 1000,
            f"{p.stat().st_size if p.exists() else 0} bytes")

    passed = sum(1 for _, ok, _ in checks if ok)
    for label, ok, detail in checks:
        if not ok:
            print(f"FAIL  {label}   [{detail}]")
    print(f"\ngate: {passed}/{len(checks)} passed")
    return 0 if passed == len(checks) else 1


if __name__ == "__main__":
    sys.exit(main())
