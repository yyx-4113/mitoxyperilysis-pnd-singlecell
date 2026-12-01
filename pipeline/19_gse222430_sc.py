#!/usr/bin/env python
"""Stage 7a - GSE222430: sevoflurane ALONE vs air, old-mouse hippocampus, scRNA-seq.

Why this dataset exists in this project
---------------------------------------
GSE267933 (Stage 6) is sevoflurane + laparotomy vs 50% O2, so its contrast bundles
anaesthetic exposure with surgical inflammation. GSE222430 is sevoflurane alone vs air
in old mice, same 24 h hippocampus harvest. Running the identical pipeline on it asks a
strictly narrower question:

    does the anaesthetic alone move the mitoxyperilysis module?

If yes, the surgery arm cannot be attributed to inflammation. If no, the surgery arm's
flat result is not explained by anaesthesia either, and the "fasting x surgical
inflammation" limb of the hypothesis loses its anaesthetic confounder.

Design constraints carried over verbatim from Stage 6 (deliberately identical, because
two arms may only be compared when the measurement is the same):
  * QC: >=300 genes, <=15% mito  (the original paper used <=30%; noted as a deviation)
  * harmony on sample, rng=0; leiden res=1.0 with rng=0; PCA/neighbors rng=0
  * annotation: absolute mean log-expression per marker panel + margin (never z-argmax)
  * ALL group inference at the ANIMAL level (n=3 vs 3) -> minimum attainable two-sided
    permutation p is 0.10; nothing here can reach significance, so effect sizes rule
  * pseudobulk CPM from raw counts, not from the log-normalised matrix

Outputs are GSE222430_* twins of the Stage 6 files so scripts 20/21 can read either.
"""
from __future__ import annotations

import argparse
import gzip
import importlib.util
import json
import sys
from pathlib import Path

import anndata as adt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp
import yaml
from scipy import stats

sc.settings.verbosity = 1

ACC = "GSE222430"

# Reuse Stage 6 primitives verbatim so the two arms cannot drift apart.
_spec = importlib.util.spec_from_file_location(
    "m15", Path(__file__).with_name("15_gse267933_sc.py"))
m15 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(m15)
CORE = m15.CORE
EXTRA = m15.EXTRA
MARKERS = m15.MARKERS
MICROGLIA_STATES = m15.MICROGLIA_STATES
IEG = m15.IEG
annotate = m15.annotate
wilson = m15.wilson
exact_perm_p = m15.exact_perm_p
boot_diff = m15.boot_diff
ratio_ci = m15.ratio_ci

# name -> (GSM, file tag, group label)
SAMPLES = {
    "Air1": ("GSM6923198", "mCtrl-1", "Air"),
    "Air2": ("GSM6923199", "mCtrl-2", "Air"),
    "Air3": ("GSM6923200", "mCtrl-3", "Air"),
    "Sevo1": ("GSM6923201", "mSEV-1", "Sevo"),
    "Sevo2": ("GSM6923202", "mSEV-2", "Sevo"),
    "Sevo3": ("GSM6923203", "mSEV-3", "Sevo"),
}


def read_sample(raw: Path, gsm: str, tag: str, name: str, group: str) -> adt.AnnData:
    """Read one 10x triple. mtx is genes x cells with 1-based indices."""
    stem = raw / f"{gsm}_{tag}"
    b = gzip.open(f"{stem}.barcodes.tsv.gz", "rt").read().split()
    f = pd.read_csv(f"{stem}.features.tsv.gz", sep="\t", header=None, dtype=str)
    if f.shape[1] == 1:  # single-column features = symbol only
        f.columns = ["symbol"]
        f["ensembl"] = ""
    elif f.shape[1] == 2:
        f.columns = ["ensembl", "symbol"]
    else:
        f = f.iloc[:, :3]
        f.columns = ["ensembl", "symbol", "ftype"]
    m = scipy.io.mmread(f"{stem}.matrix.mtx.gz").tocsr()
    if m.shape != (len(f), len(b)):
        raise ValueError(f"{name}: matrix {m.shape} vs {len(f)} features / {len(b)} barcodes")
    a = adt.AnnData(
        X=m.T.astype(np.float32),
        obs=pd.DataFrame(index=[f"{name}_{x}" for x in b]),
        var=pd.DataFrame({"ensembl": f["ensembl"].values, "symbol": f["symbol"].values},
                         index=f["symbol"].values))
    a.var_names_make_unique()
    a.obs["sample"] = name
    a.obs["gsm"] = gsm
    a.obs["group"] = group
    return a


def report(out: Path) -> int:
    """Print the summary straight from the written artifacts, so it can be replayed
    without repeating the 37-minute analysis (and so the console text can never drift
    from the files)."""
    j = json.loads((out / f"{ACC}_sc.json").read_text(encoding="utf-8"))
    t = pd.read_csv(out / f"{ACC}_animal_level_tests.tsv", sep="\t").set_index("metric")
    pd.set_option("display.width", 240)

    print(f"\n=== retained {j['n_cells_retained']}/{j['n_cells_raw']} cells; "
          f"{j['clustering']['n_clusters']} clusters ===")
    print("panel agreement %.1f%% | DE corroborated %.1f%% | batch-dominated %.1f%%"
          % (100 * j["clustering"]["panel_agreement_rate"],
             100 * j["clustering"]["de_corroborated_rate"],
             100 * j["clustering"]["batch_dominated_cluster_rate"]))
    nd = j["neuronal_depletion_audit"]
    print("neuronal audit:", nd["verdict"],
          "neuron %.2f%% glia %.2f%%" % (100 * nd["neuron_fraction_of_cells"],
                                         100 * nd["glial_fraction_of_cells"]))
    print("\n=== composition: Air vs Sevo ===")
    for k in ["fraction_of_cells::microglia", "f_microglia_parenchyma",
              "microglia_over_oligodendrocyte", "fraction_of_cells::astrocyte",
              "fraction_of_cells::choroid_plexus", "nonparenchymal_frac"]:
        if k in t.index:
            r = t.loc[k]
            print(f"  {k:38s} {r.control_mean:8.4f} -> {r.sevo_mean:8.4f}  "
                  f"ratio {r.ratio_sevo_over_ctrl:5.2f} "
                  f"({r.ratio_ci95_lo:.2f}-{r.ratio_ci95_hi:.2f}) p={r.perm_p_two_sided:.2f}")
    print("\n=== within-microglia core CPM ===")
    for g in CORE:
        k = f"microglia_cpm::{g}"
        if k in t.index:
            r = t.loc[k]
            print(f"  {g:8s} {r.control_mean:8.2f} -> {r.sevo_mean:8.2f}  "
                  f"ratio {r.ratio_sevo_over_ctrl:5.2f} "
                  f"({r.ratio_ci95_lo:.2f}-{r.ratio_ci95_hi:.2f}) p={r.perm_p_two_sided:.2f}")
    n_span = sum(1 for g in CORE if f"microglia_cpm::{g}" in t.index
                 and t.loc[f"microglia_cpm::{g}", "ratio_ci95_lo"] <= 1
                 <= t.loc[f"microglia_cpm::{g}", "ratio_ci95_hi"])
    print(f"  CIs including 1: {n_span}/{len(CORE)}")
    print("\n=== four-arm rule ===")
    pw = j.get("four_arm_power") or {}
    if pw:
        print(f"  per-cell p={pw['per_cell_probability_from_marginals']:.2e}, "
              f"microglia/library={pw['mean_microglia_per_library']:.0f}, "
              f"expected positives={pw['expected_positive_cells_per_library']:.3f}")
        print(f"  needs {pw['microglia_needed_for_5_expected']:.0f} microglia for 5 "
              f"expected -> {pw['fold_short_of_power']:.0f}x short; {pw['verdict']}")
    print("\n=== library-wide IEG audit ===")
    for g, v in (j.get("library_wide_ieg") or {}).get("per_gene", {}).items():
        print(f"  {g:8s} rising in {v['n_celltypes_up']}/{v['n_celltypes']} cell types, "
              f"median ratio {v['median_ratio']:.2f}")
    print("  ->", (j.get("library_wide_ieg") or {}).get("interpretation", "n/a"))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("config", nargs="?", default="config/central_config.yaml")
    ap.add_argument("--resolution", type=float, default=1.0)
    ap.add_argument("--min-genes", type=int, default=300)
    ap.add_argument("--max-pct-mt", type=float, default=15.0)
    ap.add_argument("--no-harmony", action="store_true")
    ap.add_argument("--report-only", action="store_true",
                    help="skip the analysis and just print the summary from artifacts")
    args = ap.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    raw = ws / cfg["paths"]["raw_dir"] / ACC
    out = ws / cfg["paths"]["results_dir"]
    proc = ws / cfg["paths"]["processed_dir"]
    out.mkdir(parents=True, exist_ok=True)
    proc.mkdir(parents=True, exist_ok=True)

    if args.report_only:
        return report(out)

    gsm = {k: v[0] for k, v in SAMPLES.items()}
    grp_of = {k: v[2] for k, v in SAMPLES.items()}

    # ---- load ------------------------------------------------------------
    parts, raw_qc = [], {}
    for name, (g, tag, grp) in SAMPLES.items():
        a = read_sample(raw, g, tag, name, grp)
        raw_qc[name] = {"cells": int(a.n_obs), "genes": int(a.n_vars), "nnz": int(a.X.nnz)}
        parts.append(a)
        print(f"  {name}: {a.n_obs} cells x {a.n_vars} genes, {a.X.nnz/1e6:.1f}M nnz",
              flush=True)
    ad = adt.concat(parts, join="outer", merge="same", index_unique=None)
    ad.X = sp.csr_matrix(ad.X)
    n_raw = ad.n_obs

    # ---- QC --------------------------------------------------------------
    ad.var["mt"] = ad.var["symbol"].str.lower().str.startswith("mt-").values
    ad.var["ribo"] = ad.var["symbol"].str.match(r"^(Rps|Rpl)").values
    ad.var["hb"] = ad.var["symbol"].str.match(r"^Hb[ab]-").values
    sc.pp.calculate_qc_metrics(ad, qc_vars=["mt", "ribo", "hb"], percent_top=None,
                               log1p=False, inplace=True)
    qc_before = {s: {"median_genes": float(np.median(ad.obs.loc[ad.obs["sample"] == s,
                                                              "n_genes_by_counts"])),
                     "median_umi": float(np.median(ad.obs.loc[ad.obs["sample"] == s,
                                                            "total_counts"])),
                     "median_pct_mt": float(np.median(ad.obs.loc[ad.obs["sample"] == s,
                                                               "pct_counts_mt"]))}
                 for s in gsm}

    keep = ((ad.obs["n_genes_by_counts"] >= args.min_genes)
            & (ad.obs["pct_counts_mt"] <= args.max_pct_mt))
    ad = ad[keep].copy()
    qc_after_frac = {s: float((ad.obs["sample"] == s).sum() / raw_qc[s]["cells"]) for s in gsm}

    # ---- freeze raw counts for the genes we will quantify ----------------
    need = sorted({g for g in (CORE + EXTRA + IEG) if g in ad.var_names}
                  | {g for gs in MARKERS.values() for g in gs if g in ad.var_names}
                  | {g for gs in MICROGLIA_STATES.values() for g in gs if g in ad.var_names})
    cnt_small = ad[:, need].X
    cnt_small = cnt_small.toarray() if sp.issparse(cnt_small) else np.asarray(cnt_small)
    cnt_small = pd.DataFrame(cnt_small, index=ad.obs_names, columns=need).astype(np.float64)
    libsize = ad.obs["total_counts"].astype(float)

    # ---- normalise -------------------------------------------------------
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)

    # ---- embedding -------------------------------------------------------
    sc.pp.highly_variable_genes(ad, n_top_genes=2000, batch_key="sample")
    work = ad[:, ad.var["highly_variable"]].copy()
    sc.pp.scale(work, max_value=10)
    sc.tl.pca(work, n_comps=min(40, work.n_obs - 1), rng=0)
    npcs = min(30, work.obsm["X_pca"].shape[1])
    harmony_used = False
    rep = "X_pca"
    if not args.no_harmony:
        try:
            sc.external.pp.harmony_integrate(work, key="sample", basis="X_pca",
                                            adjusted_basis="X_pca_harmony",
                                            rng=0, seeding="kmeans++")
            rep = "X_pca_harmony"
            harmony_used = True
        except Exception as e:  # noqa: BLE001
            print(f"[warn] harmony unavailable ({type(e).__name__}: {e})", file=sys.stderr)
    if not harmony_used:
        X = np.array(work.obsm["X_pca"], dtype=float)
        smp = work.obs["sample"].to_numpy()
        for s_ in np.unique(smp):
            m = smp == s_
            X[m] -= X[m].mean(axis=0, keepdims=True)
        work.obsm["X_pca_bc"] = X
        rep = "X_pca_bc"

    sc.pp.neighbors(work, n_neighbors=15, use_rep=rep,
                    n_pcs=npcs if rep == "X_pca" else None, rng=0)
    sc.tl.leiden(work, resolution=args.resolution, key_added="leiden",
                 flavor="leidenalg", n_iterations=2, directed=False, rng=0)
    sc.tl.umap(work, random_state=0)
    ad.obs["leiden"] = work.obs["leiden"].values
    ad.obsm["X_umap"] = work.obsm["X_umap"]
    ad.obsm["X_emb"] = work.obsm[rep]

    # ---- annotation ------------------------------------------------------
    ev = annotate(ad)
    ad.obs["celltype"] = ev["__label__"].values
    ad.obs["margin"] = ev["__margin__"].values
    for c in MARKERS:
        if c in ev.columns:
            ad.obs[f"ev_{c}"] = ev[c].values
    g = pd.DataFrame({"l": ad.obs["leiden"].values, "ct": ad.obs["celltype"].values})
    cl = g.groupby("l")["ct"].agg(lambda s: s.value_counts().index[0])
    pur = g.groupby("l")["ct"].agg(lambda s: s.value_counts(normalize=True).iloc[0])
    ad.obs["celltype_cluster"] = ad.obs["leiden"].map(cl).values
    lab = ad.obs["celltype_cluster"]          # cluster consensus label
    cell_ct = ad.obs["celltype"]              # per-cell marker label
    # How often does a cell disagree with its own cluster? Needed because a mixed
    # cluster (e.g. 52% microglia) dilutes that cell type's pseudobulk CPM.
    label_agreement = float((cell_ct == lab).mean())

    # ---- neuronal depletion audit ---------------------------------------
    NEURONAL = ["Slc17a7", "Camk2a", "Snap25", "Rbfox3", "Syt1", "Gad1"]
    nd = {}
    for s in gsm:
        m = (ad.obs["sample"] == s).values
        nd[s] = {gn: float(cnt_small.loc[m, gn].gt(0).mean()) for gn in NEURONAL
                 if gn in cnt_small.columns}
    neuron_frac_of_cells = float((lab == "neuron_excitatory").mean()
                                 + (lab == "neuron_inhibitory").mean())
    glial_frac = float(pd.Series(lab).isin(
        ["microglia", "astrocyte", "oligodendrocyte", "opc"]).mean())
    neuronal_audit = {
        "detection_rate_by_sample": nd,
        "neuron_fraction_of_cells": neuron_frac_of_cells,
        "glial_fraction_of_cells": glial_frac,
        "verdict": ("GLIAL-ENRICHED LIBRARY" if neuron_frac_of_cells < 0.10
                    else "neuron-sufficient library"),
        "consequence": (
            "Cell-type proportions describe survival under dissociation, not in vivo "
            "abundance; only within-microglia density is directly interpretable."),
    }

    # ---- per-animal composition -----------------------------------------
    comp = (ad.obs.groupby(["sample", "group", "celltype_cluster"]).size()
            .rename("n_cells").reset_index())
    comp["frac"] = comp["n_cells"] / comp.groupby("sample")["n_cells"].transform("sum")
    comp.to_csv(out / f"{ACC}_composition_by_animal.tsv", sep="\t", index=False)

    types = [c for c in MARKERS if c in set(lab)]
    if "unassigned" in set(lab):
        types = types + ["unassigned"]
    wide = (comp.pivot_table(index=["sample", "group"], columns="celltype_cluster",
                             values="frac", fill_value=0.0)
            .reindex(columns=types, fill_value=0.0).reset_index())

    # ---- within-cell-type pseudobulk CPM per animal ----------------------
    # Computed TWICE on purpose. The primary definition uses the cluster consensus (so
    # every cell of a cluster belongs to it, the usual convention). The per-cell
    # definition keeps only cells whose own marker label matches the cell type, which is
    # the honest answer when a cluster is impure. If both give the same effect, cluster
    # dilution is not driving the result.
    obs_sample = ad.obs["sample"].to_numpy()

    def pseudobulk(label_series: pd.Series) -> pd.DataFrame:
        rows = []
        for s_, grp_ in ad.obs[["sample", "group"]].drop_duplicates().itertuples(index=False):
            m_ = (obs_sample == s_)
            for ct_ in ["microglia"] + [t_ for t_ in types if t_ != "microglia"]:
                mm_ = m_ & (label_series == ct_).to_numpy()
                if mm_.sum() < 10:
                    continue
                lib_ = libsize[mm_].sum()
                if lib_ <= 0:
                    continue
                cpm_ = cnt_small.loc[mm_].sum(axis=0) / lib_ * 1e6
                for gene_ in CORE + ["Fos", "Jun", "Hspa1a"]:
                    if gene_ in cpm_.index:
                        rows.append({"sample": s_, "group": grp_, "celltype": ct_,
                                     "gene": gene_, "n_cells": int(mm_.sum()),
                                     "cpm": float(cpm_[gene_])})
        return pd.DataFrame(rows)

    pb = pseudobulk(lab)
    pb.to_csv(out / f"{ACC}_pseudobulk_cpm_long.tsv", sep="\t", index=False)
    mg = (pb[pb["celltype"] == "microglia"]
          .pivot_table(index=["sample", "group"], columns="gene", values="cpm")
          .reset_index())
    mg.to_csv(out / f"{ACC}_microglia_cpm.tsv", sep="\t", index=False)

    pb_cell = pseudobulk(cell_ct)
    pb_cell.to_csv(out / f"{ACC}_pseudobulk_cpm_long_celllevel.tsv", sep="\t", index=False)
    mg_cell = (pb_cell[pb_cell["celltype"] == "microglia"]
               .pivot_table(index=["sample", "group"], columns="gene", values="cpm")
               .reset_index())
    mg_cell.to_csv(out / f"{ACC}_microglia_cpm_celllevel.tsv", sep="\t", index=False)

    # ---- decomposition: pool = f_microglia * cpm ------------------------
    mgfrac = (wide.set_index(["sample", "group"])["microglia"]
              if "microglia" in wide.columns
              else pd.Series(0.0, index=pd.MultiIndex.from_frame(wide[["sample", "group"]])))
    dec = wide.set_index(["sample", "group"]).copy()
    dec["f_microglia"] = mgfrac
    for gene in CORE:
        if gene not in mg.columns:
            continue
        cpm_series = mg.set_index(["sample", "group"])[gene]
        dec[f"cpm_{gene}"] = cpm_series
        dec[f"pool_{gene}"] = dec["f_microglia"] * cpm_series
    dec = dec.reset_index()

    nonparen = [c for c in ["choroid_plexus", "ependymal"] if c in wide.columns]
    paren = [c for c in types if c not in nonparen and c in wide.columns]
    dec["f_microglia_parenchyma"] = dec["microglia"] / dec[paren].sum(axis=1)
    dec["microglia_over_oligodendrocyte"] = (dec["microglia"]
                                             / dec["oligodendrocyte"].replace(0, np.nan))
    dec["nonparenchymal_frac"] = dec[nonparen].sum(axis=1)
    dec.to_csv(out / f"{ACC}_decomposition.tsv", sep="\t", index=False)

    # ---- executable-cell count (four arms in one cell) -------------------
    eff_rows, eff = [], pd.DataFrame()
    mgmask = (lab == "microglia").values
    if mgmask.sum() >= 50:
        mg_names = ad.obs_names[mgmask]
        pos = (cnt_small.loc[mg_names, [x for x in CORE if x in cnt_small.columns]] > 0)
        tlr = pos[[x for x in ["Tlr2", "Tlr4", "Tlr7"] if x in pos.columns]].any(axis=1)
        bcl = pos[[x for x in ["Bax", "Bak1", "Bid"] if x in pos.columns]].any(axis=1)
        perm_cell = (tlr & (pos["Myd88"] > 0) & bcl & (pos["Rictor"] > 0)).to_numpy()
        marg = pos.mean(axis=0)
        indep = (float(marg[[x for x in ["Tlr2", "Tlr4", "Tlr7"] if x in marg.index]].sum())
                 * float(marg["Myd88"])
                 * float(marg[[x for x in ["Bax", "Bak1", "Bid"] if x in marg.index]].sum())
                 * float(marg["Rictor"]))
        smp_mg = ad.obs["sample"].to_numpy()[mgmask]
        for s_ in sorted(set(smp_mg)):
            m_ = smp_mg == s_
            n_tot = int((ad.obs["sample"].to_numpy() == s_).sum())
            eff_rows.append({
                "sample": s_, "group": grp_of[s_], "n_microglia": int(m_.sum()),
                "n_permissive": int(perm_cell[m_].sum()),
                "frac_of_microglia": float(perm_cell[m_].mean()),
                "n_permissive_per_1000_cells": float(perm_cell[m_].sum() / n_tot * 1000),
                "independent_expected_frac": indep})
        eff = pd.DataFrame(eff_rows)
        eff["observed_over_independent"] = eff["frac_of_microglia"] / max(indep, 1e-12)
        eff.to_csv(out / f"{ACC}_executable_cells.tsv", sep="\t", index=False)

    # ---- animal-level tests (Air vs Sevo) -------------------------------
    tests = []

    def add(metric, unit, ctrl, sevo, note=""):
        ctrl, sevo = np.asarray(ctrl, float), np.asarray(sevo, float)
        if np.all(np.isnan(ctrl)) or np.all(np.isnan(sevo)):
            return
        obs, p, _maxd, nsplit = exact_perm_p(sevo, ctrl)
        lo, hi = boot_diff(sevo, ctrl)
        rlo, rhi = ratio_ci(sevo, ctrl)
        w = stats.mannwhitneyu(sevo, ctrl, alternative="two-sided", method="exact")
        tests.append({
            "metric": metric, "unit": unit,
            "control_mean": float(np.mean(ctrl)), "sevo_mean": float(np.mean(sevo)),
            "control_values": list(map(float, ctrl)), "sevo_values": list(map(float, sevo)),
            "diff_sevo_minus_ctrl": float(obs), "diff_ci95_lo": lo, "diff_ci95_hi": hi,
            "ratio_sevo_over_ctrl": float(np.mean(sevo) / max(np.mean(ctrl), 1e-12)),
            "ratio_ci95_lo": rlo, "ratio_ci95_hi": rhi,
            "perm_p_two_sided": p, "min_attainable_p": float(2 / nsplit),
            "n_splits": int(nsplit), "mannwhitney_exact_p": float(w.pvalue),
            "direction": ("higher in sevo" if obs > 0 else "lower in sevo"),
            "note": note})

    for ct in types:
        if ct in wide.columns:
            add(f"fraction_of_cells::{ct}", "fraction",
                wide.loc[wide.group == "Air", ct], wide.loc[wide.group == "Sevo", ct])
    for col, note in [("f_microglia_parenchyma",
                       "denominator = parenchymal cells only"),
                      ("microglia_over_oligodendrocyte",
                       "ratio to the most stable population"),
                      ("nonparenchymal_frac",
                       "choroid plexus + ependyma share = handling proxy")]:
        add(col, "fraction or ratio",
            dec.loc[dec.group == "Air", col], dec.loc[dec.group == "Sevo", col], note)
    if eff_rows:
        add("executable_cell_fraction_of_microglia", "fraction",
            eff.loc[eff.group == "Air", "frac_of_microglia"],
            eff.loc[eff.group == "Sevo", "frac_of_microglia"],
            "all four arms in one cell (TLR + Myd88 + BCL + Rictor)")
        add("executable_cells_per_1000_total", "count",
            eff.loc[eff.group == "Air", "n_permissive_per_1000_cells"],
            eff.loc[eff.group == "Sevo", "n_permissive_per_1000_cells"],
            "executor cells normalised to all recovered cells")
    for gene in CORE:
        if gene not in mg.columns:
            continue
        add(f"microglia_cpm::{gene}", "CPM",
            mg.loc[mg.group == "Air", gene], mg.loc[mg.group == "Sevo", gene],
            "within-microglia transcript density (cluster-level definition)")
        if gene in mg_cell.columns:
            add(f"microglia_cpm_celllevel::{gene}", "CPM",
                mg_cell.loc[mg_cell.group == "Air", gene],
                mg_cell.loc[mg_cell.group == "Sevo", gene],
                "within-microglia transcript density (per-cell label; clean-core check)")
        pool = (mgfrac * mg.set_index(["sample", "group"])[gene]).reset_index()
        pool.columns = ["sample", "group", "pool"]
        add(f"microglial_pool::{gene}", "fraction x CPM",
            pool.loc[pool.group == "Air", "pool"], pool.loc[pool.group == "Sevo", "pool"],
            "per total hippocampal cell")
    for gene in ["Fos", "Jun", "Hspa1a"]:
        sub = pb[(pb.celltype == "microglia") & (pb.gene == gene)]
        if len(sub):
            add(f"microglia_IEG_cpm::{gene}", "CPM",
                sub.loc[sub.group == "Air", "cpm"], sub.loc[sub.group == "Sevo", "cpm"],
                "dissociation-stress audit")
    tdf = pd.DataFrame(tests)
    if len(tdf):
        tdf["fdr_BH_within_family"] = stats.false_discovery_control(
            tdf["perm_p_two_sided"].values, method="bh")
        tdf.to_csv(out / f"{ACC}_animal_level_tests.tsv", sep="\t", index=False)

    # ---- microglial state composition -----------------------------------
    state_rows = []
    if mgmask.sum() >= 50:
        mgad = ad[mgmask].copy()
        st = {}
        for k, gs_ in MICROGLIA_STATES.items():
            pres = [x for x in gs_ if x in mgad.var_names]
            x = mgad[:, pres].X
            x = x.toarray() if sp.issparse(x) else np.asarray(x)
            st[k] = x.mean(axis=1)
        stdf = pd.DataFrame(st, index=mgad.obs_names)
        mgad.obs["mg_state"] = stdf.idxmax(axis=1).values
        s = (mgad.obs.groupby(["sample", "group", "mg_state"]).size()
             .rename("n").reset_index())
        s["frac_of_microglia"] = s["n"] / s.groupby("sample")["n"].transform("sum")
        s.to_csv(out / f"{ACC}_microglia_states.tsv", sep="\t", index=False)
        cnt_mg = cnt_small.loc[mgad.obs_names]
        lib_mg = libsize.loc[mgad.obs_names]
        st_pb = []
        for (smp, grp), idx in mgad.obs.groupby(["sample", "group"]).groups.items():
            for stname in MICROGLIA_STATES:
                sel = mgad.obs.index.isin(idx) & (mgad.obs["mg_state"] == stname).values
                if sel.sum() < 5:
                    continue
                cpmv = cnt_mg.loc[sel].sum(axis=0) / lib_mg[sel].sum() * 1e6
                for gene in CORE:
                    if gene in cpmv.index:
                        st_pb.append({"sample": smp, "group": grp, "state": stname,
                                      "gene": gene, "n_cells": int(sel.sum()),
                                      "cpm": float(cpmv[gene])})
        pd.DataFrame(st_pb).to_csv(out / f"{ACC}_state_cpm.tsv", sep="\t", index=False)

    # ---- cluster validation (panel primary, DE corroborative) -----------
    evcols = [c for c in MARKERS if c in ev.columns]
    per_cl = pd.DataFrame(ev.loc[:, evcols].values, index=ad.obs_names).groupby(lab.values).mean()
    per_cl.columns = evcols
    sc.tl.rank_genes_groups(ad, groupby="leiden", method="wilcoxon", n_genes=50)
    samp = ad.obs["sample"].values
    val = []
    for k in sorted(ad.obs["leiden"].unique(), key=lambda x: int(x)):
        m = (ad.obs["leiden"] == k).values
        assigned = pd.Series(lab[m]).value_counts().index[0]
        row = per_cl.loc[assigned] if assigned in per_cl.index else None
        panel_call, panel_val, panel_margin = "unassigned", np.nan, np.nan
        if row is not None and row.notna().any():
            ordered = row.sort_values(ascending=False)
            panel_call = ordered.index[0]
            panel_val = float(ordered.iloc[0])
            panel_margin = float(ordered.iloc[0] - ordered.iloc[1]) if len(ordered) > 1 else np.nan
        top = list(ad.uns["rank_genes_groups"]["names"][str(k)][:50])
        ov = {c: len(set(v) & set(top)) for c, v in MARKERS.items()}
        best = max(ov, key=ov.get)
        sc_shares = pd.Series(samp[m]).value_counts(normalize=True)
        # Purity was previously computed on `lab`, which IS the cluster consensus, so it
        # was identically 1.000 by construction and carried no information. Use the
        # per-cell marker label instead.
        val.append({"leiden": k, "n_cells": int(m.sum()), "assigned": assigned,
                    "purity": float(pd.Series(cell_ct.to_numpy()[m])
                                    .value_counts(normalize=True).iloc[0]),
                    "panel_call": panel_call, "panel_value": panel_val,
                    "panel_margin": panel_margin,
                    "panel_agrees": bool(panel_call == assigned),
                    "max_sample_share": float(sc_shares.iloc[0]),
                    "de_best_set": best, "de_best_overlap": ov[best],
                    "de_agrees": bool(best == assigned and ov[best] >= 2),
                    "de_top8": ",".join(top[:8])})
    vdf = pd.DataFrame(val)
    vdf.to_csv(out / f"{ACC}_cluster_validation.tsv", sep="\t", index=False)
    panel_rate = float(vdf["panel_agrees"].mean())
    de_rate = float(vdf["de_agrees"].mean())
    batch_rate = float((vdf["max_sample_share"] > 0.80).mean())

    # ---- persist ---------------------------------------------------------
    ad.obs[["sample", "group", "gsm", "leiden", "celltype", "celltype_cluster",
            "n_genes_by_counts", "total_counts", "pct_counts_mt"]].to_csv(
        out / f"{ACC}_cell_metadata.tsv", sep="\t")
    meta = adt.AnnData(X=np.zeros((ad.n_obs, 0), dtype=np.float32),
                       obs=ad.obs[["sample", "group", "leiden", "celltype",
                                   "celltype_cluster", "n_genes_by_counts",
                                   "total_counts", "pct_counts_mt"]].copy(),
                       obsm={"X_umap": ad.obsm["X_umap"]})
    meta.write_h5ad(proc / f"{ACC}_meta.h5ad", compression="gzip")

    # ---- library-wide IEG audit -----------------------------------------
    # Fos/Hspa1a can rise because the tissue was handled differently, not because
    # sevoflurane did something to microglia specifically. If the rise appears in every
    # cell type, it is a LIBRARY-level factor and every per-gene contrast inherits it.
    ieg_audit, ieg_cells = {}, []
    # A cell type represented by a handful of cells produces meaningless ratios (choroid
    # plexus has 11 Sevo cells and a Fos ratio of 22). Require >=20 cells in every library
    # of that type before it may enter the "rises in N types" count.
    _nmin = pb.groupby(["celltype", "sample"])["n_cells"].max().groupby("celltype").min()
    ieg_min_cells = 20
    # Basis is the set of cell types that actually entered the pseudobulk (>=10 cells per
    # library), which is also what 23_doc_gse222430.py uses when it re-derives this block.
    ieg_excluded = sorted(t_ for t_ in pb["celltype"].unique()
                          if _nmin.get(t_, 0) < ieg_min_cells)
    for gene in ["Fos", "Jun", "Hspa1a"]:
        per_ct = {}
        for ct in types:
            if ct in ieg_excluded:
                continue
            sub = pb[(pb.celltype == ct) & (pb.gene == gene)]
            if len(sub) < 2:
                continue
            a_ = sub.loc[sub.group == "Air", "cpm"].to_numpy()
            v_ = sub.loc[sub.group == "Sevo", "cpm"].to_numpy()
            per_ct[ct] = {"air_mean": float(np.mean(a_)), "sevo_mean": float(np.mean(v_)),
                          "ratio": float(np.mean(v_) / max(np.mean(a_), 1e-9))}
            ieg_cells.append({"gene": gene, "celltype": ct,
                              "air_mean": float(np.mean(a_)),
                              "sevo_mean": float(np.mean(v_)),
                              "ratio": float(np.mean(v_) / max(np.mean(a_), 1e-9))})
        ratios = [v["ratio"] for v in per_ct.values()]
        ieg_audit[gene] = {"by_celltype": per_ct,
                           "n_celltypes_up": int(sum(r > 1.2 for r in ratios)),
                           "n_celltypes": len(ratios),
                           "median_ratio": float(np.median(ratios)) if ratios else None}
    ieg_global = [g for g, v in ieg_audit.items()
                  if v["n_celltypes"] >= 4 and v["n_celltypes_up"] >= 0.8 * v["n_celltypes"]]
    pd.DataFrame(ieg_cells).to_csv(out / f"{ACC}_ieg_by_celltype.tsv", sep="\t", index=False)

    # ---- four-arm rule: power ceiling ------------------------------------
    # The rule needs a TLR AND Myd88 AND a BCL gene AND Rictor in ONE cell. With the
    # marginal detection rates observed, the per-cell probability is ~1e-4, so a library
    # holding ~600 microglia expects well under one positive cell. Absence is then not
    # evidence of absence, and the number below says how many microglia would be needed.
    power = {}
    if eff_rows:
        p_cell = float(eff["independent_expected_frac"].iloc[0])
        mg_per_lib = float(eff["n_microglia"].mean())
        power = {"per_cell_probability_from_marginals": p_cell,
                 "mean_microglia_per_library": mg_per_lib,
                 "expected_positive_cells_per_library": p_cell * mg_per_lib,
                 "microglia_needed_for_5_expected": (5.0 / p_cell) if p_cell > 0 else None,
                 "fold_short_of_power": ((5.0 / p_cell) / mg_per_lib) if p_cell > 0 else None,
                 "verdict": ("four-arm rule is structurally underpowered here; a zero "
                             "count cannot be read as biological absence"
                             if p_cell * mg_per_lib < 5 else "rule has usable power")}

    res = {
        "stage": "19 / GSE222430 sevoflurane-alone arm",
        "accession": ACC,
        "design": {"libraries": {k: v[0] for k, v in SAMPLES.items()},
                   "groups": {"Air": ["Air1", "Air2", "Air3"],
                              "Sevo": ["Sevo1", "Sevo2", "Sevo3"]},
                   "n_per_group": 3,
                   "contrast": "sevoflurane 2% x 6 h vs air, 24 h hippocampus, old mice",
                   "no_surgery": True},
        "raw_qc": raw_qc,
        "qc_before": qc_before,
        "retained_fraction_by_sample": qc_after_frac,
        "n_cells_raw": int(n_raw),
        "n_cells_retained": int(ad.n_obs),
        "integration": {"harmony": harmony_used, "rep": rep, "n_pcs": int(npcs)},
        "clustering": {"resolution": args.resolution,
                       "n_clusters": int(ad.obs["leiden"].nunique()),
                       "panel_agreement_rate": panel_rate,
                       "de_corroborated_rate": de_rate,
                       "batch_dominated_cluster_rate": batch_rate,
                       "verdict": ("annotation accepted" if panel_rate >= 0.80
                                   else "annotation weak - attribution provisional")},
        "label_agreement": {
            "fraction_cells_matching_cluster_label": label_agreement,
            "note": ("Cell-level marker label vs cluster consensus. Mixed clusters "
                     "dilute a cell type's pseudobulk, which is why the microglial CPM "
                     "is also computed from per-cell labels alone.")},
        "neuronal_depletion_audit": neuronal_audit,
        "executable_cells": ({"independent_expected_frac": float(eff["independent_expected_frac"].iloc[0]),
                              "observed_over_independent": eff["observed_over_independent"].tolist()}
                             if len(eff) else {}),
        "library_wide_ieg": {
            "min_cells_per_library": ieg_min_cells,
            "celltypes_excluded_low_n": ieg_excluded,
            "per_gene": ieg_audit,
            "genes_rising_in_most_celltypes": ieg_global,
            # Per-gene wording: gene A may rise everywhere while gene B rises in two
            # thirds of cell types, and a single blanket sentence would misstate B.
            "interpretation": (
                "; ".join(
                    f"{g} rises in {v['n_celltypes_up']}/{v['n_celltypes']} cell types "
                    f"(median ratio {v['median_ratio']:.2f})"
                    for g, v in ieg_audit.items())
                + ". A gene rising in nearly every cell type is a LIBRARY-level "
                  "stress/handling factor rather than microglial biology; core-module "
                  "flatness surviving that shift is not a technical washout."
                if ieg_global else "no library-wide IEG shift detected")},
        "four_arm_power": power,
        "min_attainable_p": 0.1,
        "caveats": [
            "n=3 vs 3: minimum attainable two-sided permutation p is 0.10, so no metric "
            "here can be significant by construction; read effect sizes and CIs.",
            "Control gas is AIR here but 50% O2 in GSE267933 - the two arms are not "
            "formally comparable and no cross-study test statistic is computed.",
            "Anaesthesia depth/temperature/monitoring are not reported by the depositors.",
        ],
    }
    (out / f"{ACC}_sc.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False, default=float), encoding="utf-8")

    return report(out)


    return 0


if __name__ == "__main__":
    sys.exit(main())
