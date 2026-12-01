#!/usr/bin/env Rscript
# Stage 2b: score PND bulk cohorts with MPS-v0 + matched null sets + pathway controls.
# Usage:
#   Rscript 02_score_bulk_pnd.R <expr.tsv> <meta.tsv> <up.tsv> <down.tsv> <label> <outdir> [hallmark.gmt]
# Statistical unit = sample (animal/patient). Score is a CORRELATION proxy, not proof of lysis.

suppressPackageStartupMessages({ library(GSVA); library(limma); library(edgeR); library(jsonlite) })
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 6) stop("Need: expr.tsv meta.tsv up.tsv down.tsv label outdir [hallmark.gmt]")
expr_f <- read.delim(a[1], row.names = 1, check.names = FALSE)
meta   <- read.delim(a[2], check.names = FALSE)
up_t   <- read.delim(a[3], check.names = FALSE)
dn_t   <- read.delim(a[4], check.names = FALSE)
label  <- a[5]; outdir <- a[6]
gmt <- if (length(a) >= 7) a[7] else NA_character_
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

up <- toupper(up_t$gene); dn <- toupper(dn_t$gene)
expr <- as.matrix(expr_f)
storage.mode(expr) <- "numeric"
if (max(expr, na.rm = TRUE) > 50) expr <- log2(edgeR::cpm(expr) + 1)
expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
stopifnot(all(meta$sample %in% colnames(expr)))
expr <- expr[, meta$sample, drop = FALSE]
# GSVA drops constant genes internally; remove them up front so null pools cannot
# be drawn exclusively from genes that will be filtered out.
expr <- expr[apply(expr, 1, function(x) diff(range(x)) > 0), , drop = FALSE]
rownames(meta) <- meta$sample
up_present <- intersect(up, rownames(expr)); dn_present <- intersect(dn, rownames(expr))
if (min(length(up_present), length(dn_present)) < 15)
  stop(sprintf("Signature coverage insufficient: up=%d down=%d", length(up_present), length(dn_present)))

score_sets <- function(sets) {
  par <- GSVA::ssgseaParam(expr, sets)
  GSVA::gsva(par)
}
setlist <- list(MPS_up = up_present, MPS_down = dn_present)
sc <- score_sets(setlist)
score <- as.numeric(sc["MPS_up", ]) - as.numeric(sc["MPS_down", ])
names(score) <- colnames(expr)

# Expression-decile matched null sets; sampling separately for up/down, 1000 draws.
set.seed(20261130)
rowmean <- rowMeans(expr, na.rm = TRUE)
dec <- cut(rank(rowmean), breaks = 10, labels = FALSE)
names(dec) <- rownames(expr)   # cut() drops names; without this dec[genes] returns NA
pick_pool <- function(genes) {
  d0 <- median(dec[genes], na.rm = TRUE)
  pool <- rownames(expr)[dec == d0]
  if (length(pool) < length(genes)) pool <- rownames(expr)  # fallback, recorded in audit
  list(pool = pool, decile = d0, fallback = length(pool) < length(genes))
}
pup <- pick_pool(up_present); pdn <- pick_pool(dn_present)
n_null <- 1000L
null_scores <- matrix(NA_real_, nrow = n_null, ncol = ncol(expr),
                      dimnames = list(NULL, colnames(expr)))
for (i in seq_len(n_null)) {
  g1 <- sample(pup$pool, length(up_present))
  g2 <- sample(pdn$pool, length(dn_present))
  s0 <- score_sets(list(a = g1, b = g2))
  null_scores[i, ] <- as.numeric(s0["a", ]) - as.numeric(s0["b", ])
}
null_sd <- apply(null_scores, 2, sd)
z <- ifelse(null_sd > 0, score / null_sd, NA_real_)
p_emp <- vapply(seq_along(score), function(j)
  (1 + sum(abs(null_scores[, j]) >= abs(score[j]))) / (n_null + 1), numeric(1))

tab <- data.frame(sample = names(score), group = meta[names(score), "group"],
                  MPS_v0 = score, MPS_z = z, p_empirical = p_emp,
                  row.names = NULL, check.names = FALSE)
# Merge covariates from meta into the modelling frame (old bug: covariates lived in meta only).
# Explicit reference level: control-like group first, so logFC > 0 always means
# "higher in the disease/surgery group". R's alphabetical default is not reliable
# ("POD" sorts before "control").
lv <- levels(factor(tab$group))
pref <- c("control", "naive", "non-POD", "sham")
ref <- if (any(pref %in% lv)) pref[pref %in% lv][1] else lv[1]
tab$group <- relevel(factor(tab$group), ref = ref)

covars_all <- setdiff(colnames(meta), c("sample", "group"))
for (cv in covars_all) tab[[cv]] <- meta[names(score), cv]
usable <- vapply(covars_all, function(cv) {
  v <- tab[[cv]]
  if (is.numeric(v)) return(length(unique(v)) > 1)
  if (is.factor(v) || is.character(v)) {
    tb <- table(v)
    return(length(tb) > 1 && min(tb) >= 2)  # unique-per-sample IDs saturate the design
  }
  FALSE
}, logical(1))
covars <- covars_all[usable]
form <- as.formula(paste("~ group", if (length(covars)) paste("+", paste(covars, collapse = "+")) else ""))
design <- model.matrix(form, data = tab)
Y <- matrix(tab$MPS_v0, nrow = 1, dimnames = list("MPS_v0", tab$sample))  # old bug: n x 1
fit <- limma::eBayes(limma::lmFit(Y, design))
coef_name <- grep("^group", colnames(design), value = TRUE)[1]
tt <- limma::topTable(fit, coef = coef_name, number = Inf,
                      adjust.method = "BH", sort.by = "none")
tt$tested_level <- sub("^group", "", coef_name)
tt$reference_level <- ref
tt$direction_note <- "logFC > 0 means higher in tested_level than reference_level"

# Hallmark negative controls (public Enrichr MSigDB_Hallmark_2020 GMT).
ctrl <- NULL
if (!is.na(gmt) && file.exists(gmt)) {
  lines <- readLines(gmt, warn = FALSE)
  gs <- lapply(lines, function(l) { p <- strsplit(l, "\t")[[1]]; list(name = p[1], genes = toupper(p[-c(1, 2)])) })
  names_want <- c("Apoptosis", "mTORC1 Signaling", "Oxidative Phosphorylation", "Reactive Oxygen Species Pathway")
  gs <- Filter(function(x) x$name %in% names_want, gs)
  if (length(gs)) {
    sets <- lapply(gs, function(x) intersect(x$genes, rownames(expr)))
    names(sets) <- vapply(gs, function(x) x$name, character(1))
    sets <- Filter(function(x) length(x) >= 15, sets)
    csc <- score_sets(sets)
    ctrl <- as.data.frame(t(as.matrix(csc)), check.names = FALSE)
    ctrl$sample <- rownames(ctrl); ctrl$group <- meta[rownames(ctrl), "group"]
    rownames(ctrl) <- NULL
    write.table(ctrl, file.path(outdir, paste0(label, "_control_scores.tsv")),
                sep = "\t", row.names = FALSE, quote = FALSE)
  }
}

write.table(tab, file.path(outdir, paste0(label, "_scores.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(tt,  file.path(outdir, paste0(label, "_diff.tsv")),  sep = "\t", row.names = FALSE, quote = FALSE)
sha <- function(p) { o <- suppressWarnings(system2("sha256sum", shQuote(p), stdout = TRUE)); strsplit(o[1], "[[:space:]]+")[[1]][1] }
audit <- list(
  stage = "2b", label = label, r_version = R.version.string,
  package_versions = sapply(c("GSVA", "limma", "edgeR", "jsonlite"), function(p) as.character(utils::packageVersion(p))),
  inputs = list(expr = a[1], meta = a[2], up = a[3], down = a[4], hallmark = gmt),
  input_sha256 = list(expr = sha(a[1]), meta = sha(a[2]), up = sha(a[3]), down = sha(a[4])),
  n_genes = nrow(expr), n_samples = ncol(expr),
  groups = as.list(table(tab$group)),
  signature_present = list(up = length(up_present), down = length(dn_present)),
  null_sets = n_null, null_seed = 20261130,
  null_decile_up = pup$decile, null_decile_down = pdn$decile,
  null_fallback_up = pup$fallback, null_fallback_down = pdn$fallback,
  n_hallmark_controls = if (is.null(ctrl)) 0 else ncol(ctrl) - 2,
  regression_coef = coef_name,
  covariates_used = covars,
  covariates_excluded = setdiff(covars_all, covars),
  caveat = "Scores are permutation-calibrated proxies; no membrane-contact or lysis evidence."
)
write_json(audit, file.path(outdir, paste0(label, "_audit.json")), auto_unbox = TRUE, pretty = TRUE)
message(label, ": score range ", round(min(score), 3), " to ", round(max(score), 3),
        "; empirical p range ", round(min(p_emp), 4), " to ", round(max(p_emp), 4))
