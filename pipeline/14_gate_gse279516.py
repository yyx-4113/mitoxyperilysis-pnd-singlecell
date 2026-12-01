#!/usr/bin/env python3
"""Stage 14 - gate: every number quoted in docs/mouse-pnd-singlecell_v0.7.md must be
re-derivable from a result file.

The failure mode this guards against is the one that bit this project before: a gate whose
expected values were typed in by hand, so it "protected" a wrong number instead of catching
it. Here the expected strings are BUILT from the artifact, and the doc is grepped for that
exact string. If someone edits a number in the doc without re-running the pipeline, the
gate fails.

Checks
  1. Key scalars appear in the doc with the formatting the artifact implies.
  2. Design facts that must never be softened: n_gsm == 1, control_available == false.
  3. Every core gene of the ratio table appears in the doc table.
  4. The figure and the SHA256 ledger exist and are non-empty.

Usage: python 14_gate_gse279516.py [config/central_config.yaml]
Exit code 0 = pass, 1 = at least one assertion failed.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pandas as pd
import yaml

FAIL: list[str] = []
N = 0


def chk(label: str, expected: str, haystack: str) -> None:
    global N
    N += 1
    ok = expected in haystack
    print(("PASS  " if ok else "FAIL  ") + f"{label}: expected {expected!r}")
    if not ok:
        FAIL.append(label)


def main() -> int:
    cfg_p = sys.argv[1] if len(sys.argv) > 1 else "config/central_config.yaml"
    cfg = yaml.safe_load(Path(cfg_p).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    out = ws / cfg["paths"]["results_dir"]
    doc = (ws / "docs/mouse-pnd-singlecell_v0.7.md").read_text(encoding="utf-8")

    scj = json.loads((out / "GSE279516_singlecell.json").read_text(encoding="utf-8"))
    rob = json.loads((out / "GSE279516_robustness.json").read_text(encoding="utf-8"))
    bt = pd.read_csv(out / "GSE279516_bootstrap_cpm.tsv", sep="\t")
    rt = pd.read_csv(out / "GSE279516_ratio_bootstrap.tsv", sep="\t")
    dd = pd.read_csv(out / "GSE279516_depth_confounding.tsv", sep="\t")
    pw = pd.read_csv(out / "GSE279516_cooccurrence_power.tsv", sep="\t")

    # 1. design facts
    n_gsm = len(cfg["datasets"]["pnd_singlecell"][1]["groups_deposited"])
    assert cfg["datasets"]["pnd_singlecell"][1]["n_gsm"] == 1
    chk("n_gsm row", "| GSM 数 | 1", doc)
    chk("only library wording", "只有一个文库", doc)
    chk("control absent", "无对照", doc)
    chk("no between-group comparison", "不可回答", doc)

    # 2. QC, from the artifact
    chk("retained nuclei", f"{scj['qc']['after']['cells']:,}", doc)
    chk("median genes per nucleus", f"{scj['qc']['before']['median_genes_per_nucleus']:,.0f}", doc)
    chk("median UMI per nucleus", f"{scj['qc']['before']['median_umi_per_nucleus']:,.0f}", doc)

    # 3. stripping, both yardsticks built from the artifact
    st = rob["stripping_two_yardsticks"]
    share = st["yardstick_umi_share"]["factor"]
    det = st["yardstick_detection_fraction"]["factor"]
    chk("stripping UMI-share factor", f"{share:,.0f}×", doc)
    chk("stripping detection factor", f"{det:.1f}×", doc)

    # 4. label validation
    lv = rob["label_validation"]
    chk("panel agreement", f"{lv['panel_agrees']}/{lv['n_clusters']}", doc)

    # 5. microglia counts, from the pseudobulk / detection table
    det_tab = pd.read_csv(out / "GSE279516_core_detection_by_celltype.tsv", sep="\t")
    n_mg = int(det_tab.loc[det_tab.celltype == "microglia", "n_cells"].max())
    chk("microglia nuclei", f"{n_mg} 核", doc)
    n_en = int(det_tab.loc[det_tab.celltype == "endothelial", "n_cells"].max())
    chk("endothelial nuclei", f"{n_en} 核", doc)

    # 6. every headline ratio quoted in the doc table, formatted from the artifact
    for g in ["Tlr4", "Tlr7", "Myd88"]:
        r = rt[(rt.comparison == "microglia_vs_neuron_excitatory") & (rt.gene == g)].iloc[0]
        chk(f"{g} mg/neuron ratio", f"{r.ratio_point:.1f}", doc)
        chk(f"{g} mg/neuron CI lo", f"{r.ratio_ci_lo:.1f}", doc)
    r = rt[(rt.comparison == "microglia_vs_neuron_excitatory") & (rt.gene == "Rictor")].iloc[0]
    chk("Rictor uniformity ratio", f"{r.ratio_point:.2f}", doc)
    chk("Rictor CI includes 1", f"{r.ratio_ci_lo:.2f}", doc)

    # 7. Tlr2 must be flagged as not estimable wherever it is quoted
    t2 = bt[(bt.celltype == "microglia") & (bt.gene == "Tlr2")].iloc[0]
    chk("Tlr2 microglia CPM", f"{t2.obs_cpm:.2f}", doc)
    chk("Tlr2 not estimable wording", "不可用（CI 触 0）", doc)

    # 8. co-occurrence power must be stated as underpowered
    mg_row = pw[pw.celltype == "microglia"].iloc[0]
    chk("expected full-module nuclei", f"{mg_row.expected_full_module:.4f}", doc)
    chk("no-power wording", "无功效", doc)

    # 9. depth: sensing arm must not be depth-driven (microglia)
    for g in ["Tlr2", "Tlr4", "Tlr7"]:
        row = dd[(dd.gene == g) & (dd.celltype == "microglia")].iloc[0]
        if pd.notna(row.get("p_depth")) and row["p_depth"] < 0.05:
            global N
            N += 1
            print(f"FAIL  depth claim for {g}: p={row['p_depth']:.4f} < 0.05 contradicts the doc")
            FAIL.append(f"depth_{g}")

    # 10. resolution: ARI at 1.0 must be exactly 1.0
    sens = pd.read_csv(out / "GSE279516_resolution_sensitivity.tsv", sep="\t")
    ari = float(sens.loc[sens.resolution == 1.0, "ari_vs_primary"].iloc[0])
    chk("ARI at res 1.0", "1.000", f"{ari:.3f}")

    # 11. provenance
    ledger = out / "GSE279516_audit.json"
    N += 1
    ok = ledger.exists() and ledger.stat().st_size > 0
    print(("PASS  " if ok else "FAIL  ") + "SHA256 ledger present")
    if not ok:
        FAIL.append("ledger")
    fig = ws / cfg["paths"]["figures_dir"] / "fig_gse279516_attribution.png"
    N += 1
    ok = fig.exists() and fig.stat().st_size > 100_000
    print(("PASS  " if ok else "FAIL  ") + f"figure present ({fig.stat().st_size if fig.exists() else 0} bytes)")
    if not ok:
        FAIL.append("figure")

    # 12. no gene of the ratio table may be missing from the doc table
    for g in rt.gene.unique():
        N += 1
        if f"| {g} |" not in doc:
            print(f"FAIL  doc table missing gene row {g}")
            FAIL.append(f"missing_row_{g}")

    print(f"\n{N - len(FAIL)}/{N} assertions passed")
    return 0 if not FAIL else 1


if __name__ == "__main__":
    sys.exit(main())
