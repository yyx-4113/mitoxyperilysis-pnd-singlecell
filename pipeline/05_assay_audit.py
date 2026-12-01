#!/usr/bin/env python3
"""Stage 5 - assay suitability audit for snRNA-seq.

Before asking "which cells can execute the pathway", we must ask whether this
assay can measure the pathway at all. snRNA-seq depletes cytoplasmic transcripts,
and the mitoxyperilysis core machinery is dominated by cytoplasmic / transmembrane
mRNAs (TLR2/4/7/8, MYD88, BAX, BID, NINJ1).

This script quantifies that with positive and negative controls:

  nuclear-retained panel (should dominate in snRNA): MALAT1, NEAT1
  cytosolic housekeeping panel (should dominate in scRNA/bulk): ACTB, GAPDH, B2M,
      TPT1, EEF1A1, RPL13A, RPS18

Prespecified measurability rule for a later group comparison:
  a gene is "quantifiable" if it has >= 100 UMIs in the donor, so that splitting
  by cell type still leaves tens of counts per stratum. Below that, a group
  contrast is Poisson noise regardless of effect size.

Usage: python 05_assay_audit.py [config.yaml] [N1,N2,...]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import yaml

CORE = ["TLR2", "TLR4", "TLR7", "TLR8", "MYD88", "BAX", "BAK1", "BID", "RICTOR", "NINJ1"]
NUCLEAR = ["MALAT1", "NEAT1"]
CYTOSOLIC = ["ACTB", "GAPDH", "B2M", "TPT1", "EEF1A1", "RPL13A", "RPS18"]
MIN_UMI_QUANTIFIABLE = 100

MIN_GENES = 200
MAX_MT = 20.0


def main() -> int:
    cfg_p = sys.argv[1] if len(sys.argv) > 1 else "config/central_config.yaml"
    cfg = yaml.safe_load(Path(cfg_p).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"])
    raw = ws / cfg["paths"]["raw_dir"] / "GSE291019"
    out_dir = ws / cfg["paths"]["results_dir"]
    manifest = json.loads((raw / "tar_manifest.json").read_text(encoding="utf-8"))

    want = ([x.strip() for x in sys.argv[2].split(",") if x.strip()]
            if len(sys.argv) > 2 else sorted(manifest["donors"]))

    rows, per_donor = [], {}
    for d in want:
        info = manifest["donors"][d]
        ok = all((raw / f).exists() and (raw / f).stat().st_size == manifest["members"][f]["size"]
                 for f in info["files"])
        if not ok:
            print(f"skip {d}: incomplete", flush=True)
            continue

        ad = sc.read_10x_mtx(str(raw), prefix=f"{info['gsm']}_{d}_", var_names="gene_symbols",
                             make_unique=True)
        vn = ad.var_names.astype(str).str.upper()
        ad.var_names = vn
        ad.var["mt"] = vn.str.startswith("MT-")
        qc = sc.pp.calculate_qc_metrics(ad, qc_vars=["mt"], percent_top=None,
                                        log1p=False, inplace=False)[0]
        keep = (qc["n_genes_by_counts"] >= MIN_GENES) & (qc["pct_counts_mt"] < MAX_MT)
        ad = ad[np.asarray(keep).ravel()].copy()

        total = float(ad.X.sum())
        gene_tot = {}
        for g in set(CORE + NUCLEAR + CYTOSOLIC):
            if g in ad.var_names:
                gene_tot[g] = float(ad[:, g].X.sum())
            else:
                gene_tot[g] = None

        nuc = sum(v for g, v in gene_tot.items() if g in NUCLEAR and v)
        cyt = sum(v for g, v in gene_tot.items() if g in CYTOSOLIC and v)
        core_umis = {g: gene_tot[g] for g in CORE}
        measurable = [g for g, v in core_umis.items() if v is not None and v >= MIN_UMI_QUANTIFIABLE]

        per_donor[d] = {
            "group": "non-POD" if d.startswith("N") else "POD",
            "n_cells": int(ad.n_obs),
            "total_umis": total,
            "median_umis_per_cell": float(np.median(qc.loc[ad.obs_names, "total_counts"])),
            "nuclear_panel_umis": nuc, "nuclear_pct": 100 * nuc / total,
            "cytosolic_panel_umis": cyt, "cytosolic_pct": 100 * cyt / total,
            "nuclear_over_cytosolic": nuc / cyt if cyt else None,
            "core_umis": core_umis,
            "core_measurable": measurable,
            "core_measurable_n": f"{len(measurable)}/{len(CORE)}",
        }

        print(f"{d}: {ad.n_obs} cells, total {total:.0f} UMIs, "
              f"nuclear {100*nuc/total:.1f}% vs cytosolic {100*cyt/total:.2f}% "
              f"(ratio {nuc/cyt if cyt else float('nan'):.0f}x)", flush=True)
        for g in CORE:
            v = core_umis[g]
            flag = "quantifiable" if v is not None and v >= MIN_UMI_QUANTIFIABLE else "TOO SPARSE"
            print(f"    {g:7s} {('%.0f' % v) if v is not None else 'absent':>7s} UMIs  {flag}",
                  flush=True)
        for g in sorted(set(CORE + NUCLEAR + CYTOSOLIC)):
            rows.append({"donor": d, "gene": g, "umis": gene_tot[g],
                         "panel": ("core" if g in CORE else
                                   "nuclear" if g in NUCLEAR else "cytosolic")})

    pd.DataFrame(rows).to_csv(out_dir / "assay_audit_umis.tsv", sep="\t", index=False)
    verdict = {
        "purpose": "Decide whether snRNA-seq can measure the mitoxyperilysis core machinery",
        "prespecified_rule": f"gene quantifiable if >= {MIN_UMI_QUANTIFIABLE} UMIs in donor",
        "donors": per_donor,
        "positive_control": "nuclear MALAT1/NEAT1 should dominate; cytosolic ACTB/GAPDH should be near-absent",
        "interpretation": (
            "If cytosolic housekeeping UMIs are ~2 orders of magnitude below nuclear ones, "
            "the assay has removed the compartment where this pathway's mRNAs reside. "
            "Cell-type COMPOSITION remains measurable; pathway EXPRESSION does not."
        ),
    }
    (out_dir / "assay_audit.json").write_text(
        json.dumps(verdict, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nwrote assay_audit.json + assay_audit_umis.tsv ({len(per_donor)} donor(s))")
    return 0


if __name__ == "__main__":
    sys.exit(main())
