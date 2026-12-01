#!/usr/bin/env Rscript
# Stage 1: derive MPS-v0 from GSE235046 (BMDM, 9 h, 5 conditions x 3).
# Inputs : data/processed/GSE235046_counts_symbol.tsv + GSE235046_sample_map.tsv
#          (both emitted by 00_verify_inputs.py; NEVER infer groups from column names)
# Outputs: results/mps_v0_up.tsv, mps_v0_down.tsv, signature_report.txt, audit_stage1.json
# Design : synergy = LPS+CS - LPS - CS + Media; rescue = (LPS+CS+Torin) - (LPS+CS).
#          The resulting gene lists are DERIVED HYPOTHESES, not a validated biomarker.

suppressPackageStartupMessages({
  library(yaml); library(edgeR); library(limma); library(data.table); library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
cfg_path <- if (length(args) >= 1) args[1] else "config/central_config.yaml"
cfg <- yaml::read_yaml(cfg_path)
ws <- cfg$paths$workspace
outdir <- file.path(ws, cfg$paths$results_dir)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------ inputs ------
cnt_path <- file.path(ws, cfg$paths$processed_dir, "GSE235046_counts_symbol.tsv")
map_path <- file.path(ws, cfg$paths$processed_dir, "GSE235046_sample_map.tsv")
stopifnot(file.exists(cnt_path), file.exists(map_path))
cnt <- fread(cnt_path, data.table = FALSE)
smap <- fread(map_path, data.table = FALSE)
mat <- as.matrix(cnt[, -1, drop = FALSE])
rownames(mat) <- as.character(cnt[[1]])
storage.mode(mat) <- "numeric"
stopifnot(identical(colnames(mat), smap$count_column))
grp <- smap$R_level
levels_wanted <- c("Media", "CS", "LPS", "LPSCS", "LPSCSTorin")
if (!setequal(unique(grp), levels_wanted)) stop("Unexpected groups: ", paste(unique(grp), collapse = ","))
if (!all(table(grp) == cfg$datasets$discovery$replicates_per_group)) stop("Replicate count mismatch")
message("Stage1 groups: ", paste(names(table(grp)), table(grp), sep = "=", collapse = " "))

# Keep protein-coding and well-expressed genes only (pre-specified).
if ("bioType" %in% names(cnt)) {
  keep_type <- cnt$bioType == "protein_coding"
} else {
  keep_type <- rep(TRUE, nrow(mat))
}
group <- factor(grp, levels = levels_wanted)   # name matters: design cols are groupMedia etc.
dge <- edgeR::DGEList(counts = mat[keep_type, , drop = FALSE], group = group)
keep_expr <- edgeR::filterByExpr(dge)
dge <- dge[keep_expr, , keep.lib.sizes = FALSE]
v <- limma::voom(dge, design = model.matrix(~ 0 + group), plot = FALSE)
fit <- limma::lmFit(v, design = v$design)

# ---------------------------------------------------------- contrasts ------
cn <- colnames(v$design)
cm <- matrix(0, nrow = length(cn), ncol = 2,
             dimnames = list(cn, c("synergy", "rescue")))
cm[cn == "groupLPSCS",      "synergy"] <-  1
cm[cn == "groupLPS",        "synergy"] <- -1
cm[cn == "groupCS",         "synergy"] <- -1
cm[cn == "groupMedia",      "synergy"] <-  1
cm[cn == "groupLPSCSTorin", "rescue"]  <-  1
cm[cn == "groupLPSCS",      "rescue"]  <- -1
stopifnot(all(colSums(cm) == 0))
fit2 <- limma::contrasts.fit(fit, cm)
fit2 <- limma::eBayes(fit2, trend = TRUE)   # voom: mean-variance trend
res_syn <- limma::topTable(fit2, coef = "synergy", number = Inf,
                           adjust.method = "BH", sort.by = "none")
res_res <- limma::topTable(fit2, coef = "rescue", number = Inf,
                           adjust.method = "BH", sort.by = "none")
stopifnot(identical(rownames(res_syn), rownames(res_res)))

# ------------------------------------------------------------ filters ------
b <- cfg$signature$build
lfc <- b$log2fc_threshold
up <- rownames(res_syn)[res_syn$logFC >  lfc & res_syn$adj.P.Val < b$fdr_threshold &
                          res_res$adj.P.Val < b$rescue_fdr_threshold & res_res$logFC < 0]
dn <- rownames(res_syn)[res_syn$logFC < -lfc & res_syn$adj.P.Val < b$fdr_threshold &
                          res_res$adj.P.Val < b$rescue_fdr_threshold & res_res$logFC > 0]
up <- head(up[order(-res_syn[up, "logFC"])], b$max_genes_per_direction)
dn <- head(dn[order( res_syn[dn, "logFC"])], b$max_genes_per_direction)
nmin <- b$min_genes_per_direction

audit <- list(
  stage = 1, timestamp = as.character(Sys.time()),
  inputs = list(counts = cnt_path, sample_map = map_path),
  input_sha256 = list(counts = unname(tools::md5sum(cnt_path)),  # replaced by sha256 below
                      sample_map = unname(tools::md5sum(map_path))),
  r_version = R.version.string,
  package_versions = sapply(c("edgeR", "limma", "data.table", "yaml", "jsonlite"),
                            function(p) as.character(utils::packageVersion(p))),
  n_genes_input = nrow(mat),
  n_genes_after_filter = nrow(dge),
  thresholds = list(log2fc = lfc, fdr_synergy = b$fdr_threshold,
                    fdr_rescue = b$rescue_fdr_threshold),
  n_up = length(up), n_down = length(dn),
  ortholog_policy = "uppercase symbol heuristic; NOT a verified 1:1 ortholog map",
  status = if (length(up) >= nmin && length(dn) >= nmin) "PASS" else "FAIL_TOO_SMALL"
)

# Replace md5 with real sha256 via system (portable, no extra R dependency).
sha <- function(p) {
  out <- suppressWarnings(system2("sha256sum", shQuote(p), stdout = TRUE, stderr = TRUE))
  strsplit(out[1], "[[:space:]]+")[[1]][1]
}
audit$input_sha256 <- list(counts = sha(cnt_path), sample_map = sha(map_path))

if (audit$status != "PASS") {
  write_json(audit, file.path(outdir, "audit_stage1.json"), auto_unbox = TRUE, pretty = TRUE)
  stop("Signature too small (up=", length(up), ", down=", length(dn),
       "; required >=", nmin, "). Thresholds are PRE-REGISTERED: do not relax post hoc.")
}

mk_tbl <- function(genes, dir) {
  data.frame(
    gene = genes,
    human_symbol = toupper(genes),
    direction = dir,
    log2FC_synergy = res_syn[genes, "logFC"],
    FDR_synergy = res_syn[genes, "adj.P.Val"],
    log2FC_rescue = res_res[genes, "logFC"],
    FDR_rescue = res_res[genes, "adj.P.Val"],
    row.names = NULL, check.names = FALSE
  )
}
write.table(mk_tbl(up, "up"),   file.path(outdir, "mps_v0_up.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(mk_tbl(dn, "down"), file.path(outdir, "mps_v0_down.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

writeLines(c(
  "MPS-v0 signature report (AUTOMATED; no biological interpretation added)",
  paste0("Input: ", cnt_path),
  paste0("Groups: ", paste(names(table(grp)), table(grp), sep = "=", collapse = " ")),
  paste0("Genes input / after edgeR+voom filter: ", nrow(mat), " / ", nrow(dge)),
  paste0("Thresholds: |log2FC|>", lfc, ", FDR_syn<", b$fdr_threshold,
         ", FDR_rescue<", b$rescue_fdr_threshold, ", opposite rescue direction"),
  paste0("Up genes: ", length(up), "; Down genes: ", length(dn)),
  "Top 15 up: ", paste(head(up, 15), collapse = ", "),
  "Top 15 down: ", paste(head(dn, 15), collapse = ", "),
  "CAVEAT: 9 h transcriptome precedes visible membrane lysis; permissiveness proxy only.",
  "CAVEAT: human_symbol=toupper(mouse symbol) is a heuristic, not verified 1:1 orthology."
), file.path(outdir, "signature_report.txt"))

write_json(audit, file.path(outdir, "audit_stage1.json"), auto_unbox = TRUE, pretty = TRUE)
message("Stage 1 PASS: up=", length(up), ", down=", length(dn), ". Outputs in ", outdir)
