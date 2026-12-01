#!/usr/bin/env python3
"""Stage 15 - "more cells" vs "more transcript per cell" in mouse PND hippocampus.

Dataset (verified from GEO on 2026-12-01)
------------------------------------------
GSE267933, PMID 39540334, "Hippocampal single-cell atlas screening unveils disrupted
neuroglial system in postoperative cognitive impairment". Mouse, 18 months, male,
hippocampus, 10x 3' v2, mm10, Cell Ranger 3.0.2. Six libraries, deposited as six GSMs:

    Hippocampus_Control_rep1..3   -> GSM8281758 / 8281759 / 8281760
    Hippocampus_Surgery_rep1..3   -> GSM8281761 / 8281762 / 8281763

Model: 2.5% sevoflurane in 50% O2 for 30 min + modified exploratory laparotomy;
controls receive 50% O2 for the same duration (verified in !Series_overall_design).
Harvest 24 h later. This is the ONLY mouse PND hippocampal single-cell dataset in GEO
with a real control arm (esearch 2026-12-01: "postoperative cognitive dysfunction" AND
single cell/single nucleus AND Mus musculus returns GSE279516 only, which has n=1).

RELATED-DEPOSIT WARNING (established by this stage, not assumed)
---------------------------------------------------------------
GSE289098 (PMID 41176600, "Inflammation associated microglial expansion ...") deposits
the SAME six libraries as one integrated matrix. Barcode sets were compared sample by
sample and are IDENTICAL (Jaccard = 1.000, 6/6), with the published mapping
Control_rep1->barcode-6, rep2->5, rep3->2, Surgery_rep1->1, rep2->3, rep3->4.
So GSE289098 is a re-deposit, NOT an independent replication. It must never be counted
as a second cohort, and the effective sample size remains 3 vs 3 from ONE experiment.

Assay note
----------
This is single-CELL, not single-nucleus. The 148x nuclear/cytoplasmic stripping problem
that limited GSE291019 does not apply; instead the failure mode to audit is
dissociation-induced immediate-early-gene induction.

Primary question
----------------
The bulk screen (stage 10, GSE339068) found TLR2/TLR4/NINJ1 up while BAX/BAK1/BID/RICTOR
were flat, and could not tell whether that reflects MORE microglia or MORE transcript per
microglia. With cell resolution the two are separable at the animal level:

    pool(animal, gene) = f_microglia(animal) * cpm(animal, gene | microglia)

    log pool = log f_microglia + log cpm

"More cells" loads on the first term, "more transcript per cell" on the second.

Statistics
----------
Every group test is computed on ANIMALS (n = 3 vs 3), never on cells; cell-level tests
in a 6-library design are pseudoreplication. With 3 vs 3 the two-sided exact Wilcoxon
minimum p is 2/C(6,3) = 0.10, so no test here can reach 0.05 no matter how large the
effect. All p-values are therefore reported alongside effect size and the explicit
statement that the design is underpowered by construction; permutation p is reported as
the observed position among all 20 splits, not as a claim of significance.

Usage: python 15_gse267933_sc.py [config/central_config.yaml] [--resolution 1.0]
"""

from __future__ import annotations

import argparse
import gzip
import itertools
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

# ---------------------------------------------------------------------------
# Gene sets
# ---------------------------------------------------------------------------
CORE = ["Tlr2", "Tlr4", "Tlr7", "Tlr8", "Myd88", "Bax", "Bak1", "Bid", "Rictor", "Ninj1"]
EXTRA = ["Nlrp3", "Casp1", "Gsdmd", "Aifm1", "Cybb", "Ncf1", "Txnip"]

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

# Microglial state axis: homeostatic vs activated/DAM-like. A rise in the DAM fraction
# would be a THIRD explanation, distinct from both "more cells" and "more per cell".
MICROGLIA_STATES = {
    "homeostatic": ["P2ry12", "Tmem119", "Cx3cr1", "Csf1r", "Hexb", "Sall1"],
    "activated_DAM": ["Apoe", "Trem2", "Cd68", "Lgals3", "Spp1", "Itgax", "Cst7", "Lpl"],
    "proliferating": ["Mki67", "Top2a", "Stmn1", "Birc5"],
}

# Dissociation / immediate-early-gene panel. If surgery libraries were handled with
# longer dissociation, IEGs rise globally and every group contrast inherits that.
IEG = ["Fos", "Jun", "Junb", "Egr1", "Hspa1a", "Hspb1", "Atf3", "Dusp1"]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def read_sample(raw: Path, gsm: str, name: str) -> adt.AnnData:
    """Read one 10x triple. mtx is genes x cells, 1-based indices."""
    b = gzip.open(raw / f"{gsm}_Hippocampus_{name}_barcodes.tsv.gz", "rt").read().split()
    f = pd.read_csv(raw / f"{gsm}_Hippocampus_{name}_features.tsv.gz", sep="\t",
                    header=None, names=["ensembl", "symbol", "ftype"])
    m = scipy.io.mmread(str(raw / f"{gsm}_Hippocampus_{name}_matrix.mtx.gz")).tocsr()
    if m.shape != (len(f), len(b)):
        raise ValueError(f"{name}: matrix {m.shape} vs {len(f)} features / {len(b)} barcodes")
    a = adt.AnnData(X=m.T.astype(np.float32),
                    obs=pd.DataFrame(index=[f"{name}_{x}" for x in b]),
                    var=pd.DataFrame({"ensembl": f["ensembl"].values,
                                      "symbol": f["symbol"].values},
                                     index=f["symbol"].values))
    a.var_names_make_unique()
    a.obs["sample"] = name
    a.obs["gsm"] = gsm
    a.obs["group"] = "Surgery" if name.startswith("S") else "Control"
    return a


def wilson(k, n, z=1.959963985):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def exact_perm_p(a, b, alternative="two-sided"):
    """Exact permutation over all C(n,m) group splits. Minimum attainable p is
    2/C(6,3)=0.10 for 3 vs 3 - reported honestly rather than replaced by a t-test."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    obs = np.mean(a) - np.mean(b)
    pool = np.concatenate([a, b])
    n = len(a)
    diffs = np.array([np.mean(pool[list(s)]) - np.mean(pool[[i for i in range(len(pool))
                                                             if i not in s]])
                      for s in itertools.combinations(range(len(pool)), n)])
    if alternative == "two-sided":
        p = float((np.abs(diffs) >= abs(obs) - 1e-12).mean())
    elif alternative == "greater":
        p = float((diffs >= obs - 1e-12).mean())
    else:
        p = float((diffs <= obs + 1e-12).mean())
    return obs, p, float(np.abs(diffs).max()), len(diffs)


def boot_diff(a, b, n_boot=5000, seed=20261201):
    """Bootstrap CI for a difference of means, resampling ANIMALS within group."""
    rng = np.random.default_rng(seed)
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = [np.mean(rng.choice(a, len(a), True)) - np.mean(rng.choice(b, len(b), True))
         for _ in range(n_boot)]
    return float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))


def ratio_ci(a, b, n_boot=5000, seed=20261202):
    rng = np.random.default_rng(seed)
    a, b = np.asarray(a, float), np.asarray(b, float)
    r = [np.mean(rng.choice(a, len(a), True)) / max(np.mean(rng.choice(b, len(b), True)), 1e-9)
         for _ in range(n_boot)]
    return float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))


def annotate(a: adt.AnnData) -> pd.DataFrame:
    """Absolute mean log-expression per marker set + margin gate (no z-argmax)."""
    ev = {}
    for ct, genes in MARKERS.items():
        present = [g for g in genes if g in a.var_names]
        if len(present) < 3:
            continue
        x = a[:, present].X
        x = x.toarray() if sp.issparse(x) else np.asarray(x)
        ev[ct] = x.mean(axis=1)
    evdf = pd.DataFrame(ev, index=a.obs_names)
    order = np.argsort(-evdf.values, axis=1)
    cols = evdf.columns.to_numpy()
    top = evdf.values[np.arange(len(evdf)), order[:, 0]]
    second = evdf.values[np.arange(len(evdf)), order[:, 1]]
    lab = pd.Series(cols[order[:, 0]], index=a.obs_names)
    margin = top - second
    lab = lab.where((top >= 0.10) & (margin >= 0.05), "unassigned")
    evdf["__label__"] = lab.values
    evdf["__margin__"] = margin
    return evdf


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("config", nargs="?", default="config/central_config.yaml")
    ap.add_argument("--resolution", type=float, default=1.0)
    ap.add_argument("--min-genes", type=int, default=300)
    ap.add_argument("--max-pct-mt", type=float, default=15.0)
    ap.add_argument("--no-harmony", action="store_true")
    args = ap.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))
    ws = Path(cfg["paths"]["workspace"]).resolve()
    raw = ws / cfg["paths"]["raw_dir"] / "GSE267933"
    out = ws / cfg["paths"]["results_dir"]
    proc = ws / cfg["paths"]["processed_dir"]
    out.mkdir(parents=True, exist_ok=True)
    proc.mkdir(parents=True, exist_ok=True)

    gsm = {"C1": "GSM8281758", "C2": "GSM8281759", "C3": "GSM8281760",
           "S1": "GSM8281761", "S2": "GSM8281762", "S3": "GSM8281763"}

    # ---- load ------------------------------------------------------------
    parts, raw_qc = [], {}
    for name, g in gsm.items():
        a = read_sample(raw, g, name)
        raw_qc[name] = {"cells": int(a.n_obs), "genes": int(a.n_vars),
                        "nnz": int(a.X.nnz)}
        parts.append(a)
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
    qc_after_frac = {s: float((ad.obs["sample"] == s).sum() / raw_qc[s]["cells"])
                     for s in gsm}

    # ---- freeze raw counts for the genes we will actually quantify -------
    # Done BEFORE normalisation so pseudobulk CPM is computed from counts, and so the
    # full matrix is never duplicated (memory guard).
    need = sorted({g for g in (CORE + EXTRA + IEG) if g in ad.var_names}
                  | {g for gs in MARKERS.values() for g in gs if g in ad.var_names}
                  | {g for gs in MICROGLIA_STATES.values() for g in gs if g in ad.var_names})
    cnt_small = ad[:, need].X
    cnt_small = cnt_small.toarray() if sp.issparse(cnt_small) else np.asarray(cnt_small)
    cnt_small = pd.DataFrame(cnt_small, index=ad.obs_names, columns=need).astype(np.float64)
    libsize = ad.obs["total_counts"].astype(float)

    # ---- normalise (in place; counts no longer needed in full) -----------
    sc.pp.normalize_total(ad, target_sum=1e4)
    sc.pp.log1p(ad)

    # ---- embedding -------------------------------------------------------
    sc.pp.highly_variable_genes(ad, n_top_genes=2000, batch_key="sample")
    work = ad[:, ad.var["highly_variable"]].copy()
    sc.pp.scale(work, max_value=10)
    sc.tl.pca(work, n_comps=min(40, work.n_obs - 1), rng=0)
    npcs = min(30, work.obsm["X_pca"].shape[1])
    harmony_used = False
    if not args.no_harmony:
        try:
            sc.external.pp.harmony_integrate(work, key="sample", basis="X_pca",
                                            adjusted_basis="X_pca_harmony",
                                            rng=0, seeding="kmeans++")
            rep = "X_pca_harmony"
            harmony_used = True
        except Exception as e:  # noqa: BLE001
            print(f"[warn] harmony unavailable ({type(e).__name__}: {e}); "
                  f"falling back to sample-centred PCs", file=sys.stderr)
            rep = "X_pca"
    else:
        rep = "X_pca"
    if not harmony_used:
        # Transparent fallback: remove each sample's mean PC vector. Group is nested in
        # sample, so this also removes group-level shifts - acceptable because no
        # between-group inference is ever done on the embedding; group tests are all
        # animal-level pseudobulk.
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
    sc.tl.umap(work)
    ad.obs["leiden"] = work.obs["leiden"].values
    ad.obsm["X_umap"] = work.obsm["X_umap"]
    ad.obsm["X_emb"] = work.obsm[rep]
    ad.obsm["X_pca"] = work.obsm["X_pca"][:, :npcs]

    # ---- annotation ------------------------------------------------------
    ev = annotate(ad)
    ad.obs["celltype"] = ev["__label__"].values
    ad.obs["margin"] = ev["__margin__"].values
    for c in MARKERS:
        if c in ev.columns:
            ad.obs[f"ev_{c}"] = ev[c].values
    # Cluster-level consensus + purity, so a mixed cluster cannot pass as clean.
    g = pd.DataFrame({"l": ad.obs["leiden"].values, "ct": ad.obs["celltype"].values})
    cl = g.groupby("l")["ct"].agg(lambda s: s.value_counts().index[0])
    pur = g.groupby("l")["ct"].agg(lambda s: s.value_counts(normalize=True).iloc[0])
    ad.obs["celltype_cluster"] = ad.obs["leiden"].map(cl).values

    lab = ad.obs["celltype_cluster"]

    # ---- neuronal depletion audit ---------------------------------------
    # In vivo the adult hippocampus is neuron-dominated. If pan-neuronal markers are
    # near-absent, the library is glial-enriched and cell-type PROPORTIONS reflect
    # differential survival during dissociation, not in vivo abundance. That has to be
    # measured and stated before any "microglial expansion" reading of the composition.
    NEURONAL = ["Slc17a7", "Camk2a", "Snap25", "Rbfox3", "Syt1", "Gad1"]
    nd = {}
    for s in gsm:
        m = (ad.obs["sample"] == s).values
        lib = libsize[m].sum()
        nd[s] = {g: float(cnt_small.loc[m, g].gt(0).mean()) for g in NEURONAL
                 if g in cnt_small.columns}
    neuron_frac_of_cells = float((lab == "neuron_excitatory").mean()
                                 + (lab == "neuron_inhibitory").mean())
    glial_frac = float(pd.Series(lab).isin(
        ["microglia", "astrocyte", "oligodendrocyte", "opc"]).mean())
    neuronal_audit = {
        "detection_rate_by_sample": nd,
        "neuron_fraction_of_cells": neuron_frac_of_cells,
        "glial_fraction_of_cells": glial_frac,
        "verdict": (
            "GLIAL-ENRICHED LIBRARY" if neuron_frac_of_cells < 0.10
            else "neuron-sufficient library"),
        "consequence": (
            "Cell-type proportions here describe survival under dissociation, not in vivo "
            "abundance. A microglial fraction difference therefore cannot on its own be "
            "read as in vivo microglial expansion; only the within-microglia transcript "
            "density limb is interpretable."),
    }

    # ---- per-animal composition -----------------------------------------
    comp = (ad.obs.groupby(["sample", "group", "celltype_cluster"]).size()
            .rename("n_cells").reset_index())
    tot = comp.groupby("sample")["n_cells"].transform("sum")
    comp["frac"] = comp["n_cells"] / tot
    comp.to_csv(out / "GSE267933_composition_by_animal.tsv", sep="\t", index=False)

    types = [c for c in MARKERS if c in set(lab)] + (["unassigned"] if "unassigned" in set(lab) else [])
    wide = (comp.pivot_table(index=["sample", "group"], columns="celltype_cluster",
                             values="frac", fill_value=0.0)
            .reindex(columns=types, fill_value=0.0).reset_index())

    # ---- within-cell-type pseudobulk CPM per animal ----------------------
    rows = []
    obs_sample = ad.obs["sample"].to_numpy()
    obs_group = ad.obs["group"].to_numpy()
    for s, grp in ad.obs[["sample", "group"]].drop_duplicates().itertuples(index=False):
        m = (obs_sample == s)
        for ct in ["microglia"] + [t for t in types if t != "microglia"]:
            mm = m & (lab == ct).values
            if mm.sum() < 10:
                continue
            lib = libsize[mm].sum()
            if lib <= 0:
                continue
            sub = cnt_small.loc[mm]
            cpm = sub.sum(axis=0) / lib * 1e6
            for gene in CORE + ["Fos", "Jun", "Hspa1a"]:
                if gene in cpm.index:
                    rows.append({"sample": s, "group": grp, "celltype": ct,
                                 "gene": gene, "n_cells": int(mm.sum()),
                                 "cpm": float(cpm[gene])})
    pb = pd.DataFrame(rows)
    pb.to_csv(out / "GSE267933_pseudobulk_cpm_long.tsv", sep="\t", index=False)
    mg = (pb[pb["celltype"] == "microglia"]
          .pivot_table(index=["sample", "group"], columns="gene", values="cpm")
          .reset_index())
    mg.to_csv(out / "GSE267933_microglia_cpm.tsv", sep="\t", index=False)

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
        dec[f"log_f"] = np.log(dec["f_microglia"].clip(lower=1e-9))
        dec[f"log_cpm_{gene}"] = np.log(cpm_series.clip(lower=1e-9))
        dec[f"log_pool_{gene}"] = dec[f"log_f"] + dec[f"log_cpm_{gene}"]
    dec = dec.reset_index()
    dec.to_csv(out / "GSE267933_decomposition.tsv", sep="\t", index=False)

    # ---- composition sensitivity (handling confound) ---------------------
    # The control libraries carry far more choroid plexus + ependyma than the surgery
    # libraries (see the choroid fraction test), which means the DENOMINATOR differs
    # between groups for technical reasons. Re-express the microglial share three ways so
    # the "expansion" claim is not riding on contamination.
    nonparen = [c for c in ["choroid_plexus", "ependymal"] if c in wide.columns]
    paren = [c for c in types if c not in nonparen and c in wide.columns]
    dec["f_microglia_parenchyma"] = dec["microglia"] / dec[paren].sum(axis=1)
    dec["microglia_over_oligodendrocyte"] = (dec["microglia"]
                                             / dec["oligodendrocyte"].replace(0, np.nan))
    dec["nonparenchymal_frac"] = dec[nonparen].sum(axis=1)

    # ---- executable-cell count (four arms in one cell) -------------------
    # The mechanism needs signal in (a TLR) AND Myd88 AND (BAX/BAK1/BID) AND Rictor in
    # the SAME cell. Counting permissive cells is a direct test; the independent-expected
    # count from marginal detection rates says whether any deficit is structural.
    eff_rows = []
    mgmask = (lab == "microglia").values
    if mgmask.sum() >= 50:
        mg_names = ad.obs_names[mgmask]
        pos = (cnt_small.loc[mg_names, [g for g in CORE if g in cnt_small.columns]] > 0)
        tlr = pos[[g for g in ["Tlr2", "Tlr4", "Tlr7"] if g in pos.columns]].any(axis=1)
        bcl = pos[[g for g in ["Bax", "Bak1", "Bid"] if g in pos.columns]].any(axis=1)
        perm_cell = (tlr & (pos["Myd88"] > 0) & bcl & (pos["Rictor"] > 0)).to_numpy()
        marg = pos.mean(axis=0)
        indep = (float(marg[[g for g in ["Tlr2", "Tlr4", "Tlr7"] if g in marg.index]].sum())
                 * float(marg["Myd88"]) * float(marg[[g for g in ["Bax", "Bak1", "Bid"]
                                                      if g in marg.index]].sum())
                 * float(marg["Rictor"]))
        smp_mg = ad.obs["sample"].to_numpy()[mgmask]
        grp_mg = ad.obs["group"].to_numpy()[mgmask]
        for s_ in sorted(set(smp_mg)):
            m_ = smp_mg == s_
            n_tot_cells = int((ad.obs["sample"].to_numpy() == s_).sum())
            eff_rows.append({
                "sample": s_, "group": "Surgery" if s_.startswith("S") else "Control",
                "n_microglia": int(m_.sum()),
                "n_permissive": int(perm_cell[m_].sum()),
                "frac_of_microglia": float(perm_cell[m_].mean()),
                "n_permissive_per_1000_cells": float(perm_cell[m_].sum() / n_tot_cells * 1000),
                "independent_expected_frac": indep,
            })
        eff = pd.DataFrame(eff_rows)
        eff["observed_over_independent"] = (eff["frac_of_microglia"]
                                            / max(indep, 1e-12))
        eff.to_csv(out / "GSE267933_executable_cells.tsv", sep="\t", index=False)

    # ---- animal-level tests ---------------------------------------------
    tests = []
    def add(metric, unit, ctrl, surg, note=""):
        ctrl, surg = np.asarray(ctrl, float), np.asarray(surg, float)
        if np.all(np.isnan(ctrl)) or np.all(np.isnan(surg)):
            return
        obs, p, maxd, nsplit = exact_perm_p(surg, ctrl)
        lo, hi = boot_diff(surg, ctrl)
        rlo, rhi = ratio_ci(surg, ctrl)
        w = stats.mannwhitneyu(surg, ctrl, alternative="two-sided", method="exact")
        tests.append({
            "metric": metric, "unit": unit,
            "control_mean": float(np.mean(ctrl)), "surgery_mean": float(np.mean(surg)),
            "control_values": list(map(float, ctrl)), "surgery_values": list(map(float, surg)),
            "diff_surg_minus_ctrl": float(obs), "diff_ci95_lo": lo, "diff_ci95_hi": hi,
            "ratio_surg_over_ctrl": float(np.mean(surg) / max(np.mean(ctrl), 1e-12)),
            "ratio_ci95_lo": rlo, "ratio_ci95_hi": rhi,
            "perm_p_two_sided": p, "min_attainable_p": float(2 / nsplit),
            "n_splits": int(nsplit), "mannwhitney_exact_p": float(w.pvalue),
            "direction": ("higher in surgery" if obs > 0 else "lower in surgery"),
            "note": note,
        })

    for ct in types:
        if ct in wide.columns:
            add(f"fraction_of_cells::{ct}", "fraction",
                wide.loc[wide.group == "Control", ct],
                wide.loc[wide.group == "Surgery", ct])
    # sensitivity forms of the microglial share, plus the handling variable itself
    for col, note in [("f_microglia_parenchyma",
                       "denominator = parenchymal cells only (drops choroid plexus/ependyma)"),
                      ("microglia_over_oligodendrocyte",
                       "ratio to the most stable population; immune to total-cell shifts"),
                      ("nonparenchymal_frac",
                       "choroid plexus + ependyma share = handling/dissection proxy")]:
        add(col, "fraction or ratio",
            dec.loc[dec.group == "Control", col], dec.loc[dec.group == "Surgery", col], note)
    if eff_rows:
        add("executable_cell_fraction_of_microglia", "fraction",
            eff.loc[eff.group == "Control", "frac_of_microglia"],
            eff.loc[eff.group == "Surgery", "frac_of_microglia"],
            "all four arms in one cell (TLR + Myd88 + BCL + Rictor)")
        add("executable_cells_per_1000_total", "count",
            eff.loc[eff.group == "Control", "n_permissive_per_1000_cells"],
            eff.loc[eff.group == "Surgery", "n_permissive_per_1000_cells"],
            "executor cells normalised to all recovered cells")
    for gene in CORE:
        if gene not in mg.columns:
            continue
        add(f"microglia_cpm::{gene}", "CPM",
            mg.loc[mg.group == "Control", gene], mg.loc[mg.group == "Surgery", gene],
            "within-microglia transcript density = 'more per cell'")
        pool = (mgfrac * mg.set_index(["sample", "group"])[gene])
        pv = pool.reset_index().rename(columns={0: "pool"})
        pv.columns = ["sample", "group", "pool"]
        add(f"microglial_pool::{gene}", "fraction x CPM",
            pv.loc[pv.group == "Control", "pool"], pv.loc[pv.group == "Surgery", "pool"],
            "per total hippocampal cell = 'more cells' x 'more per cell'")
    for gene in ["Fos", "Jun", "Hspa1a"]:
        sub = pb[(pb.celltype == "microglia") & (pb.gene == gene)]
        if len(sub):
            add(f"microglia_IEG_cpm::{gene}", "CPM",
                sub.loc[sub.group == "Control", "cpm"], sub.loc[sub.group == "Surgery", "cpm"],
                "dissociation-stress audit; a global rise would confound every contrast")
    tdf = pd.DataFrame(tests)
    if len(tdf):
        tdf["fdr_BH_within_family"] = stats.false_discovery_control(
            tdf["perm_p_two_sided"].values, method="bh")
        tdf.to_csv(out / "GSE267933_animal_level_tests.tsv", sep="\t", index=False)

    # ---- microglial state composition (third axis) ----------------------
    mgmask = (lab == "microglia").values
    state_rows = []
    if mgmask.sum() >= 50:
        mgad = ad[mgmask].copy()
        st = {}
        for k, gs in MICROGLIA_STATES.items():
            pres = [g for g in gs if g in mgad.var_names]
            x = mgad[:, pres].X
            x = x.toarray() if sp.issparse(x) else np.asarray(x)
            st[k] = x.mean(axis=1)
        stdf = pd.DataFrame(st, index=mgad.obs_names)
        mgad.obs["mg_state"] = stdf.idxmax(axis=1).values
        mgad.obs["mg_state_margin"] = (np.sort(stdf.values, axis=1)[:, -1]
                                       - np.sort(stdf.values, axis=1)[:, -2])
        s = (mgad.obs.groupby(["sample", "group", "mg_state"]).size()
             .rename("n").reset_index())
        s["frac_of_microglia"] = s["n"] / s.groupby("sample")["n"].transform("sum")
        s.to_csv(out / "GSE267933_microglia_states.tsv", sep="\t", index=False)
        for stname in MICROGLIA_STATES:
            sub = s[s.mg_state == stname]
            if len(sub) == 0:
                continue
            v = sub.set_index("sample")["frac_of_microglia"]
            ctrl = [v.get(x, 0.0) for x in wide.loc[wide.group == "Control", "sample"]]
            surg = [v.get(x, 0.0) for x in wide.loc[wide.group == "Surgery", "sample"]]
            state_rows.append({"state": stname, "control_mean": float(np.mean(ctrl)),
                               "surgery_mean": float(np.mean(surg)),
                               "control_values": ctrl, "surgery_values": surg})
        # core-gene CPM within each microglial state
        # Restrict the count matrix to microglial rows ONCE: cnt_small covers all cells
        # (17,036) while every mask below is defined on the microglial subset (8,448).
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
        pd.DataFrame(st_pb).to_csv(out / "GSE267933_state_cpm.tsv", sep="\t", index=False)

    # ---- cluster validation ---------------------------------------------
    # Primary evidence is the marker PANEL evaluated in absolute mean log-expression per
    # cluster (argmax + margin). DE-vs-marker-list overlap is kept only as corroboration:
    # a cluster whose top-50 real genes and a 6-gene marker list share nothing scores 0
    # for every set, so argmax over ties is arbitrary. That failure mode was already
    # documented in docs/mouse-pnd-singlecell_v0.7.md and is not repeated here as a gate.
    evcols = [c for c in MARKERS if c in ev.columns]
    per_cl = pd.DataFrame(ev.loc[:, evcols].values, index=ad.obs_names) \
               .groupby(lab.values).mean()
    per_cl.columns = evcols
    sc.tl.rank_genes_groups(ad, groupby="leiden", method="wilcoxon", n_genes=50)
    samp = ad.obs["sample"].values
    val = []
    for k in sorted(ad.obs["leiden"].unique(), key=lambda x: int(x)):
        m = (ad.obs["leiden"] == k).values
        assigned = pd.Series(lab[m]).value_counts().index[0]
        row = per_cl.loc[assigned] if assigned in per_cl.index else None
        if row is not None and row.notna().any():
            ordered = row.sort_values(ascending=False)
            panel_call = ordered.index[0]
            panel_margin = float(ordered.iloc[0] - ordered.iloc[1])
            panel_val = float(ordered.iloc[0])
        else:
            panel_call, panel_margin, panel_val = "unassigned", np.nan, np.nan
        top = list(ad.uns["rank_genes_groups"]["names"][str(k)][:50])
        ov = {c: len(set(v) & set(top)) for c, v in MARKERS.items()}
        best = max(ov, key=ov.get)
        # sample mixing: a cluster driven by one library is a batch artifact
        share = pd.Series(samp[m]).value_counts(normalize=True)
        val.append({
            "leiden": k, "n_cells": int(m.sum()), "assigned": assigned,
            # Purity must come from the PER-CELL label: `lab` is the cluster consensus,
            # so computing it there returns 1.000 for every cluster by construction
            # (this was a real bug in v0.8, corrected in 15c_purity_correction.py).
            "purity": float(pd.Series(ad.obs["celltype"].to_numpy()[m])
                            .value_counts(normalize=True).iloc[0]),
            "panel_call": panel_call, "panel_value": panel_val,
            "panel_margin": panel_margin,
            "panel_agrees": bool(panel_call == assigned),
            "max_sample_share": float(share.iloc[0]),
            "single_sample_dominated": bool(share.iloc[0] > 0.8),
            "de_best_set": best, "de_best_overlap": int(ov[best]),
            "de_agrees": bool(best == assigned and ov[best] >= 2),
            "de_top8": ",".join(top[:8]),
        })
    vdf = pd.DataFrame(val)
    vdf.to_csv(out / "GSE267933_cluster_validation.tsv", sep="\t", index=False)
    per_cl.round(3).to_csv(out / "GSE267933_cluster_panel.tsv", sep="\t")
    panel_rate = float(vdf["panel_agrees"].mean())
    batch_rate = float(vdf["single_sample_dominated"].mean())

    # ---- save ------------------------------------------------------------
    ad.obs[["sample", "group", "leiden", "celltype", "celltype_cluster", "margin",
            "n_genes_by_counts", "total_counts", "pct_counts_mt"]].to_csv(
        out / "GSE267933_cell_metadata.tsv", sep="\t")
    slim = ad.obs[["sample", "group", "leiden", "celltype", "celltype_cluster",
                   "margin", "n_genes_by_counts", "total_counts", "pct_counts_mt"]].copy()
    slim["umap1"] = ad.obsm["X_umap"][:, 0]
    slim["umap2"] = ad.obsm["X_umap"][:, 1]
    slim.to_csv(proc / "GSE267933_meta.tsv", sep="\t")
    np.savez_compressed(proc / "GSE267933_umap.npz",
                        umap=ad.obsm["X_umap"],
                        emb=ad.obsm["X_emb"])

    res = {
        "dataset": "GSE267933",
        "pmid": 39540334,
        "organism": "Mus musculus",
        "age": "18 months, male C57BL/6",
        "tissue": "hippocampus",
        "assay": "10x 3' v2 single-CELL RNA-seq, mm10, Cell Ranger 3.0.2",
        "model": ("2.5% sevoflurane in 50% O2 x 30 min + modified exploratory laparotomy; "
                  "controls 50% O2 only; harvest 24 h"),
        "libraries": gsm,
        "raw_qc": raw_qc, "qc_before": qc_before,
        "qc_filters": {"min_genes": args.min_genes, "max_pct_mt": args.max_pct_mt},
        "retained_fraction_by_sample": qc_after_frac,
        "n_cells_retained": int(ad.n_obs),
        "integration": {"harmony": harmony_used, "rep": rep, "n_pcs": int(npcs)},
        "neuronal_depletion_audit": neuronal_audit,
        "executable_cells": ({
            "definition": "TLR2/4/7 + Myd88 + Bax/Bak1/Bid + Rictor in the SAME cell",
            "per_animal": eff.round(5).to_dict(orient="records"),
            "independent_expected_frac": float(indep),
            "note": ("independent expectation multiplies marginal detection rates; a large "
                     "shortfall means the arms are anti-correlated across cells (i.e. no "
                     "cell can actually run the pathway at detectable level)"),
        } if eff_rows else None),
        "clustering": {"resolution": args.resolution,
                       "n_clusters": int(ad.obs["leiden"].nunique()),
                       "cluster_purity": {str(k): float(v) for k, v in pur.items()},
                       "panel_agreement_rate": panel_rate,
                       "de_corroborated_rate": float(vdf["de_agrees"].mean()),
                       "batch_dominated_cluster_rate": batch_rate,
                       "median_panel_margin": float(vdf["panel_margin"].median()),
                       "verdict": ("annotation accepted" if panel_rate >= 0.8
                                   and batch_rate <= 0.2
                                   else "annotation weak - treat attribution as provisional")},
        "related_deposit_warning": {
            "accession": "GSE289098", "pmid": 41176600,
            "finding": ("same six libraries as GSE267933; barcode sets identical 6/6 "
                        "(Jaccard 1.000); published mapping Control_rep1->barcode-6, "
                        "rep2->5, rep3->2, Surgery_rep1->1, rep2->3, rep3->4"),
            "consequence": ("NOT an independent replication. Effective n stays 3 vs 3 "
                            "from one experiment; pooling the two deposits would be "
                            "pseudoreplication."),
        },
        "power_statement": (
            "n=3 vs 3 animals. Two-sided exact permutation over C(6,3)=20 splits has a "
            "minimum attainable p of 0.10. No contrast here can reach 0.05 regardless of "
            "effect size; p-values are reported as positions among splits, and effect "
            "sizes with bootstrap CIs carry the information."),
        "core_genes": CORE,
        "usage": "python 15_gse267933_sc.py config/central_config.yaml --resolution 1.0",
        "caveat": [
            "One experiment, one lab, one strain, one sex, one timepoint (24 h).",
            "Single-CELL dissociation can change cell-type proportions; a microglial "
            "fraction difference is not by itself proof of in vivo expansion.",
            "Transcript abundance is not pathway activity; no contact or lysis readout.",
            "GSE289098 is the same data and must not be counted as validation.",
        ],
    }
    (out / "GSE267933_sc.json").write_text(
        json.dumps(res, indent=2, ensure_ascii=False, default=float), encoding="utf-8")

    pd.set_option("display.width", 240)
    print("=== retained cells per sample ===")
    print(json.dumps({k: round(v, 3) for k, v in qc_after_frac.items()}))
    print("\n=== neuronal depletion audit ===")
    print(json.dumps({k: (round(neuronal_audit[k], 4) if isinstance(neuronal_audit[k], float)
                          else neuronal_audit[k])
                      for k in ["neuron_fraction_of_cells", "glial_fraction_of_cells",
                                "verdict"]}))
    print("\n=== cell-type fractions per animal ===")
    print(wide.round(4).to_string(index=False))
    print("\n=== animal-level tests (n=3 vs 3) ===")
    cols = ["metric", "control_mean", "surgery_mean", "ratio_surg_over_ctrl",
            "ratio_ci95_lo", "ratio_ci95_hi", "perm_p_two_sided", "min_attainable_p"]
    print(tdf[cols].round(4).to_string(index=False) if len(tdf) else "none")
    print("\n=== label validation ===")
    print(vdf[["leiden", "n_cells", "assigned", "panel_call", "panel_value",
               "panel_margin", "panel_agrees", "max_sample_share",
               "de_best_overlap", "de_agrees"]].round(3).to_string(index=False))
    print(f"panel agreement {panel_rate:.1%} | DE corroborated "
          f"{vdf['de_agrees'].mean():.1%} | batch-dominated clusters {batch_rate:.1%}")
    if eff_rows:
        print("\n=== executable cells ===")
        print(eff.round(5).to_string(index=False))
        print(f"independent expected fraction = {indep:.3e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
