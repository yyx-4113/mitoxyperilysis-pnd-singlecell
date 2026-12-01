#!/usr/bin/env python3
"""Stage 12 - robustness and validity audit for the GSE279516 single-nucleus result.

The primary run (11_gse279516_sc.py) says the sensing arm of the mitoxyperilysis module
is denser in microglia than in neurons. Before that can be quoted, six things have to
survive audit:

A  Are the labels right?  Two independent checks: (i) per-cluster mean expression of a
   fixed canonical marker panel, z-scored across clusters, argmax must agree with the
   assigned label; (ii) Wilcoxon DE per cluster vs rest, then overlap of the top-50 DE
   genes with each canonical set. Ranking by mean expression is deliberately avoided -
   it returns Malat1/Meg3/Csmd1 for every cluster and validates nothing.
B  Is the stripping metric the same one? Recompute as share-of-UMI (comparable to the
   148x reported for GSE291019) and as a detection fraction, so the two datasets are
   never compared with different yardsticks.
C  Is the enrichment stable?  Re-cluster at 0.6 / 1.0 / 1.5 / 2.0 on the SAME graph the
   primary run used (same 30 PCs, same k), verify res 1.0 reproduces the primary
   partition by ARI, then recompute the CPM ratios each time.
D  Is the enrichment just sequencing depth? Compare total UMI of core-positive vs
   core-negative nuclei within the same cell type.
E  How much power did the co-occurrence test have? Expected number of nuclei carrying
   all four arms under independence, from the observed marginal rates.
F  Bootstrap CI on the ratio: Tlr2 rests on 3 counts, and a ratio built from 3 counts
   has no right to be quoted as a point estimate.

Usage: python 12_gse279516_robustness.py [config/central_config.yaml]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import yaml
from scipy import stats
from sklearn.metrics import adjusted_rand_score

CORE = ["Tlr2", "Tlr4", "Tlr7", "Tlr8", "Myd88", "Bax", "Bak1", "Bid", "Rictor", "Ninj1"]

MARKERS = {
    "microglia": ["Cx3cr1", "P2ry12", "Tmem119", "C1qa", "C1qb", "C1qc", "Csf1r",
                  "Hexb", "Itgam", "Aif1", "Ctss", "Trem2"],
    "border_macrophage": ["Mrc1", "Lyve1", "Cd163", "Pf4", "Ms4a7", "Ly6c2"],
    "astrocyte": ["Aqp4", "Gfap", "Slc1a2", "Gja1", "Aldh1l1", "Slc1a3", "Sox9"],
    "oligodendrocyte": ["Plp1", "Mbp", "Mog", "Cldn11", "Mag", "Mobp", "Cnp"],
    "opc": ["Pdgfra", "Cspg4", "Sox10", "Olig1", "Olig2", "Lhfpl3"],
    "neuron_excitatory": ["Slc17a7", "Camk2a", "Satb2", "Tbr1", "Nrgn", "Neurod6"],
    "neuron_inhibitory": ["Gad1", "Gad2", "Slc32a1", "Dlx1", "Dlx2", "Pvalb", "Sst"],
    "endothelial": ["Cldn5", "Pecam1", "Flt1", "Ly6c1", "Esam", "Slco1a4"],
    "pericyte_vsmc": ["Pdgfrb", "Rgs5", "Kcnj8", "Abcc9", "Des", "Acta2"],
    "ependymal": ["Foxj1", "Hdc", "Tmem212", "Dnah12", "S100b"],
    "choroid_plexus": ["Ttr", "Folr1", "Kl", "Prlr", "Otx2"],
}

PANEL = {
    "microglia": ["P2ry12", "Tmem119", "Cx3cr1", "Csf1r", "C1qb"],
    "border_macrophage": ["Mrc1", "Lyve1", "Cd163"],
    "astrocyte": ["Aqp4", "Gja1", "Slc1a2", "Aldh1l1"],
    "oligodendrocyte": ["Plp1", "Mbp", "Mog", "Cldn11"],
    "opc": ["Pdgfra", "Cspg4", "Lhfpl3"],
    "neuron_excitatory": ["Slc17a7", "Camk2a", "Satb2"],
    "neuron_inhibitory": ["Gad1", "Gad2", "Slc32a1"],
    "endothelial": ["Cldn5", "Pecam1", "Flt1"],
    "pericyte_vsmc": ["Pdgfrb", "Rgs5", "Kcnj8"],
}


def gene_counts(ad: sc.AnnData, g: str) -> np.ndarray:
    if g not in ad.var_names:
        return np.zeros(ad.n_obs)
    v = ad[:, g].layers["counts"]
    return np.asarray(v.todense()).ravel() if hasattr(v, "todense") else np.asarray(v).ravel()


def pseudobulk_cpm(ad: sc.AnnData, genes: list[str], mask: np.ndarray) -> dict:
    tot = np.asarray(ad[mask].layers["counts"].sum(axis=0)).ravel()
    lib = tot.sum()
    out = {}
    for g in genes:
        if g not in ad.var_names:
            out[g] = np.nan
            continue
        j = ad.var_names.get_loc(g)
        out[g] = tot[j] / lib * 1e6 if lib > 0 else np.nan
    return out


def main() -> int:
    cfg_p = sys.argv[1] if len(sys.argv) > 1 else "config/central_config.yaml"
    cfg = yaml.safe_load(Path(cfg_p).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    out = ws / cfg["paths"]["results_dir"]
    ad = sc.read_h5ad(ws / cfg["paths"]["processed_dir"] / "GSE279516_processed.h5ad")

    primary = json.loads((out / "GSE279516_singlecell.json").read_text(encoding="utf-8"))
    npcs = int(primary.get("clustering", {}).get("n_pcs_used", 30))
    # The cached object may carry more PCs than the primary graph consumed; truncating
    # reproduces that graph exactly, so any difference below is resolution, not the graph.
    if ad.obsm["X_pca"].shape[1] > npcs:
        ad.obsm["X_pca"] = ad.obsm["X_pca"][:, :npcs]
    ad.obs["celltype"] = ad.obs["celltype_cluster"].astype(str)
    ct = ad.obs["celltype"].to_numpy()
    res = {"graph_reconstruction": {"n_pcs": npcs, "n_neighbors": 15}}

    # ---------- B: stripping metric on two yardsticks ---------------------
    total_umi = float(ad.obs["total_counts"].sum())

    def umi_share(g):
        return float(gene_counts(ad, g).sum() / total_umi) if g in ad.var_names else np.nan

    def det_frac(g):
        return float((gene_counts(ad, g) > 0).mean()) if g in ad.var_names else np.nan

    cyto = ["Actb", "Gapdh", "B2m", "Sst", "Calb1"]
    mal_s, cyto_s = umi_share("Malat1"), {g: umi_share(g) for g in cyto}
    res["stripping_two_yardsticks"] = {
        "yardstick_umi_share": {
            "Malat1": mal_s, "cytoplasmic": cyto_s,
            "factor": float(mal_s / np.nanmean(list(cyto_s.values()))),
            "note": "comparable to the 148x in docs/capability-verdict_v0.4.md",
        },
        "yardstick_detection_fraction": {
            "Malat1": det_frac("Malat1"),
            "cytoplasmic": {g: det_frac(g) for g in cyto},
            "factor": float(det_frac("Malat1") / np.nanmean([det_frac(g) for g in cyto])),
            "note": "different statistic; never quote next to the 148x figure",
        },
    }

    # ---------- A: label validation, two independent ways -----------------
    mz = {}
    for name, genes in PANEL.items():
        present = [g for g in genes if g in ad.var_names]
        mz[name] = np.asarray(ad[:, present].X.mean(axis=1)).ravel()
    mzdf = pd.DataFrame(mz, index=ad.obs_names)
    per_cl = mzdf.groupby(ad.obs["leiden"].values).mean()

    sc.tl.rank_genes_groups(ad, groupby="leiden", method="wilcoxon",
                            n_genes=50, use_raw=True)
    de = {}
    for cl in ad.obs["leiden"].cat.categories if hasattr(ad.obs["leiden"], "cat") \
            else sorted(ad.obs["leiden"].unique()):
        de[str(cl)] = list(ad.uns["rank_genes_groups"]["names"][str(cl)][:50])

    rows = []
    for cl in per_cl.index:
        m = (ad.obs["leiden"] == cl).to_numpy()
        assigned = pd.Series(ct[m]).value_counts().index[0]
        # Absolute expression with a margin, NOT a z-score: a rare panel whose values
        # are all ~0.00-0.04 would otherwise win on z in whichever cluster happens to
        # carry 0.04, which is how the z-argmax rule mislabelled oligodendrocytes in
        # the GSE60361 reference build.
        vals = per_cl.loc[cl].sort_values(ascending=False)
        top_ct, top_v = vals.index[0], float(vals.iloc[0])
        run_v = float(vals.iloc[1])
        margin = top_v - run_v
        panel_call = top_ct if (top_v >= 0.10 and margin >= 0.05) else "ambiguous"
        top = de.get(str(cl), [])
        overlap = {k: len(set(v) & set(top)) for k, v in MARKERS.items()}
        best = max(overlap, key=overlap.get)
        rows.append({
            "leiden": cl, "n_nuclei": int(m.sum()), "assigned": assigned,
            "purity": float(pd.Series(ct[m]).value_counts(normalize=True).iloc[0]),
            "panel_argmax": panel_call, "panel_top_value": top_v,
            "panel_margin": margin,
            "panel_agrees": bool(panel_call == assigned),
            "de_best_set": best, "de_best_overlap": overlap[best],
            "de_overlap_assigned": overlap.get(assigned, 0),
            "de_top10": ",".join(top[:10]),
        })
    cl_tab = pd.DataFrame(rows)
    cl_tab.to_csv(out / "GSE279516_cluster_validation.tsv", sep="\t", index=False)
    per_cl.round(3).to_csv(out / "GSE279516_cluster_marker_panel.tsv", sep="\t")
    agree = int(cl_tab["panel_agrees"].sum())
    res["label_validation"] = {
        "method": "panel = mean log-expr of canonical markers per cluster; argmax on the "
                  "ABSOLUTE value, accepted only if top>=0.10 and margin over runner-up "
                  ">=0.05. Wilcoxon DE is reported as corroboration, not as a gate, because "
                  "neuronal top-50 lists are dominated by genes outside any short marker set.",
        "n_clusters": int(len(cl_tab)),
        "panel_agrees": agree,
        "panel_agreement_rate": float(agree / len(cl_tab)),
        "disagreements": cl_tab.loc[~cl_tab["panel_agrees"],
                                    ["leiden", "n_nuclei", "assigned", "panel_argmax",
                                     "panel_top_value", "panel_margin"]].to_dict(orient="records"),
        "de_corroborated": int((cl_tab["de_best_set"] == cl_tab["assigned"]).sum()),
        "verdict": ("annotation accepted" if agree >= 0.8 * len(cl_tab)
                    else "annotation NOT reliable - downstream attribution is void"),
    }

    # ---------- C: resolution sensitivity on the primary graph ------------
    sc.pp.neighbors(ad, use_rep="X_pca", n_neighbors=15)
    prim = ad.obs["leiden"].astype(str).to_numpy()
    sens = []
    for r in [0.6, 1.0, 1.5, 2.0]:
        key = f"leiden_{r}"
        sc.tl.leiden(ad, resolution=r, key_added=key, flavor="igraph",
                     n_iterations=2, directed=False)
        lab_cl = ad.obs[key].astype(str).to_numpy()
        maj = pd.DataFrame({"cl": lab_cl, "ct": ct}).groupby("cl")["ct"] \
            .agg(lambda s: s.value_counts().index[0])
        lab = pd.Series(lab_cl).map(maj).astype(str).to_numpy()
        row = {"resolution": r, "n_clusters": int(pd.Series(lab_cl).nunique()),
               "ari_vs_primary": float(adjusted_rand_score(prim, lab_cl))}
        pb = {}
        for c in ["microglia", "neuron_excitatory", "endothelial"]:
            mk = (lab == c)
            row[f"n_{c}"] = int(mk.sum())
            pb[c] = pseudobulk_cpm(ad, CORE, mk) if mk.sum() >= 20 else None
        if all(pb[c] for c in pb):
            for g in ["Tlr2", "Tlr4", "Tlr7", "Myd88", "Ninj1"]:
                mg, ne, en = (pb["microglia"][g], pb["neuron_excitatory"][g],
                              pb["endothelial"][g])
                row[f"{g}_mg_cpm"] = mg
                row[f"{g}_mg_over_neuron"] = mg / ne if ne else np.nan
                row[f"{g}_mg_over_endo"] = mg / en if en else np.nan
        else:
            row["note"] = "a comparator type had <20 nuclei at this resolution"
        sens.append(row)
    sens = pd.DataFrame(sens)
    sens.to_csv(out / "GSE279516_resolution_sensitivity.tsv", sep="\t", index=False)
    res["resolution_sensitivity"] = {"note": "labels re-derived by cluster majority at each "
                                             "resolution from the fixed primary labels",
                                     "rows": sens.replace({np.nan: None}).to_dict(orient="records")}

    # ---------- D: depth confounding -------------------------------------
    tot, ng = ad.obs["total_counts"].to_numpy(), ad.obs["n_genes_by_counts"].to_numpy()
    ddr = []
    for g in CORE:
        v = gene_counts(ad, g)
        for c in ["microglia", "neuron_excitatory"]:
            m = (ct == c)
            pos, neg = m & (v > 0), m & (v == 0)
            if pos.sum() < 3 or neg.sum() < 3:
                ddr.append({"gene": g, "celltype": c, "n_pos": int(pos.sum()),
                            "n_neg": int(neg.sum()), "p_depth": None,
                            "note": "too few positives to test"})
                continue
            ddr.append({
                "gene": g, "celltype": c, "n_pos": int(pos.sum()), "n_neg": int(neg.sum()),
                "median_umi_pos": float(np.median(tot[pos])),
                "median_umi_neg": float(np.median(tot[neg])),
                "median_genes_pos": float(np.median(ng[pos])),
                "median_genes_neg": float(np.median(ng[neg])),
                "umi_ratio": float(np.median(tot[pos]) / np.median(tot[neg])),
                "p_depth": float(stats.mannwhitneyu(tot[pos], tot[neg],
                                                    alternative="two-sided").pvalue),
                "note": "",
            })
    dd = pd.DataFrame(ddr)
    dd.to_csv(out / "GSE279516_depth_confounding.tsv", sep="\t", index=False)
    res["depth_confounding"] = {
        "method": "within cell type, Mann-Whitney on total UMI, core-positive vs negative",
        "flag": "umi_ratio >> 1 with p<0.05 means detection is depth-driven",
        "rows": dd.replace({np.nan: None}).to_dict(orient="records"),
    }

    # ---------- E: power of the co-occurrence test -----------------------
    pdf = pd.DataFrame({g: gene_counts(ad, g) > 0 for g in CORE})
    pw = []
    for c in pd.Series(ct).value_counts().index:
        m = (ct == c)
        n = int(m.sum())
        if n < 20:
            continue
        tlr = pdf.loc[m, ["Tlr2", "Tlr4", "Tlr7"]].any(axis=1)
        bbb = pdf.loc[m, ["Bax", "Bak1", "Bid"]].any(axis=1)
        p_tlr, p_my = float(tlr.mean()), float(pdf.loc[m, "Myd88"].mean())
        p_bbb, p_ri = float(bbb.mean()), float(pdf.loc[m, "Rictor"].mean())
        exp = n * p_tlr * p_my * p_bbb * p_ri
        obs = int((tlr & pdf.loc[m, "Myd88"] & bbb & pdf.loc[m, "Rictor"]).sum())
        pw.append({"celltype": c, "n_nuclei": n, "p_any_tlr": p_tlr, "p_myd88": p_my,
                   "p_bbb": p_bbb, "p_rictor": p_ri,
                   "expected_full_module": exp, "observed_full_module": obs,
                   "note": "expected <1 nucleus: cannot separate absent from undetectable"
                   if exp < 1 else ""})
    pwdf = pd.DataFrame(pw)
    pwdf.to_csv(out / "GSE279516_cooccurrence_power.tsv", sep="\t", index=False)
    res["cooccurrence_power"] = pwdf.round(6).replace({np.nan: None}).to_dict(orient="records")

    # ---------- F: bootstrap CI on the CPM estimates --------------------
    rng = np.random.default_rng(20261201)
    boot = []
    for c in ["microglia", "neuron_excitatory", "endothelial"]:
        idx = np.flatnonzero(ct == c)
        if len(idx) < 20:
            continue
        for g in CORE:
            v = gene_counts(ad, g)
            reps = rng.choice(idx, size=(1000, len(idx)), replace=True)
            cpm = v[reps].sum(axis=1) / tot[reps].sum(axis=1) * 1e6
            boot.append({"celltype": c, "gene": g,
                         "obs_cpm": float(v[idx].sum() / tot[idx].sum() * 1e6),
                         "n_counts": int(v[idx].sum()),
                         "boot_median": float(np.median(cpm)),
                         "ci_lo": float(np.percentile(cpm, 2.5)),
                         "ci_hi": float(np.percentile(cpm, 97.5)),
                         "ci_lo_above_1cpm": bool(np.percentile(cpm, 2.5) > 1)})
    bt = pd.DataFrame(boot)
    bt.to_csv(out / "GSE279516_bootstrap_cpm.tsv", sep="\t", index=False)
    res["bootstrap"] = {"n_resamples": 1000, "seed": 20261201,
                        "rows": bt.round(3).replace({np.nan: None}).to_dict(orient="records")}

    # ---------- F2: joint bootstrap CI on the enrichment ratio ----------
    # The point ratio is a quotient of two means computed from very different numbers of
    # nuclei and very different count totals. Resampling both populations independently
    # gives an interval that reflects both sources of noise, instead of a bare quotient.
    rng2 = np.random.default_rng(20261202)
    i_mg = np.flatnonzero(ct == "microglia")
    ratios = []
    for other in ["neuron_excitatory", "endothelial"]:
        i_ot = np.flatnonzero(ct == other)
        for g in CORE:
            v = gene_counts(ad, g)
            rep_mg = rng2.choice(i_mg, size=(1000, len(i_mg)), replace=True)
            rep_ot = rng2.choice(i_ot, size=(1000, min(len(i_ot), 1000)), replace=True)
            cpm_mg = v[rep_mg].sum(axis=1) / tot[rep_mg].sum(axis=1) * 1e6
            cpm_ot = v[rep_ot].sum(axis=1) / tot[rep_ot].sum(axis=1) * 1e6
            with np.errstate(divide="ignore", invalid="ignore"):
                r = cpm_mg / cpm_ot
            fin = r[np.isfinite(r)]
            ratios.append({
                "comparison": f"microglia_vs_{other}", "gene": g,
                "cpm_microglia": float(v[i_mg].sum() / tot[i_mg].sum() * 1e6),
                "cpm_other": float(v[i_ot].sum() / tot[i_ot].sum() * 1e6),
                "counts_microglia": int(v[i_mg].sum()), "counts_other": int(v[i_ot].sum()),
                "ratio_point": (float(v[i_mg].sum() / tot[i_mg].sum() * 1e6)
                                / float(v[i_ot].sum() / tot[i_ot].sum() * 1e6))
                if v[i_ot].sum() > 0 else None,
                "ratio_median": float(np.median(fin)) if len(fin) else None,
                "ratio_ci_lo": float(np.percentile(fin, 2.5)) if len(fin) else None,
                "ratio_ci_hi": float(np.percentile(fin, 97.5)) if len(fin) else None,
                "frac_reps_other_zero": float((cpm_ot == 0).mean()),
            })
    rt = pd.DataFrame(ratios)
    rt.to_csv(out / "GSE279516_ratio_bootstrap.tsv", sep="\t", index=False)
    res["ratio_bootstrap"] = {"n_resamples": 1000, "seed": 20261202,
                              "note": "ratio_ci is over bootstrap replicates; "
                                      "frac_reps_other_zero > 0 means the denominator hit "
                                      "zero in that share of replicates",
                              "rows": rt.replace({np.nan: None}).to_dict(orient="records")}

    (out / "GSE279516_robustness.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False, default=float), encoding="utf-8")

    pd.set_option("display.width", 250)
    print("=== A label validation ===")
    print(cl_tab[["leiden", "n_nuclei", "assigned", "panel_argmax", "panel_top_value",
                  "panel_margin", "panel_agrees", "de_best_set",
                  "de_overlap_assigned"]].round(3).to_string(index=False))
    print("\nVERDICT:", res["label_validation"]["verdict"],
          f"({res['label_validation']['panel_agrees']}/{res['label_validation']['n_clusters']})")
    print("\n=== A marker panel (mean log-expr per cluster) ===")
    print(per_cl.round(2).to_string())
    print("\n=== B stripping ===")
    print(json.dumps(res["stripping_two_yardsticks"], indent=2, default=float))
    print("\n=== C resolution sensitivity ===")
    print(sens.round(2).to_string(index=False))
    print("\n=== D depth confounding ===")
    print(dd.to_string(index=False))
    print("\n=== E co-occurrence power ===")
    print(pwdf.round(4).to_string(index=False))
    print("\n=== F bootstrap CPM ===")
    print(bt.round(2).to_string(index=False))
    print("\n=== F2 joint ratio bootstrap ===")
    print(rt.round(2).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
