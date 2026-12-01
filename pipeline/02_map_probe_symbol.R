#!/usr/bin/env Rscript
# Map GPL26963 probe IDs to HGNC symbols via RefSeq accessions (org.Hs.eg.db).
# GPL26963 has no SYMBOL column: only TRANSCRIPT_TYPE / ACC (RefSeq) / ORF / GENE DESCRIPTION.
# Usage: Rscript 02_map_probe_symbol.R <probe_annot.tsv> <out.tsv>
# Input columns: probe, acc, orf  (acc may hold several accessions separated by , ; or space)

suppressPackageStartupMessages({ library(org.Hs.eg.db) })
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 2) stop("Need: probe_annot.tsv out.tsv")
d <- read.delim(a[1], colClasses = "character", quote = "")
d$acc[is.na(d$acc)] <- ""; d$orf[is.na(d$orf)] <- ""

split_acc <- function(x) {
  z <- unlist(strsplit(x, "[,;[:space:]]+"))
  z[nzchar(z)]
}
acc_all <- unique(unlist(lapply(d$acc, split_acc)))
message("unique accessions: ", length(acc_all))

map <- suppressMessages(try(
  AnnotationDbi::select(org.Hs.eg.db, keys = acc_all, keytype = "REFSEQ",
                        columns = c("SYMBOL")), silent = TRUE))
if (inherits(map, "try-error") || is.null(map)) {
  stop("org.Hs.eg.db REFSEQ mapping failed")
}
map <- map[!is.na(map$SYMBOL) & nzchar(map$SYMBOL), ]
map <- map[!duplicated(map$REFSEQ), ]
lookup <- setNames(map$SYMBOL, map$REFSEQ)
message("accessions mapped to symbol: ", length(lookup))

first_symbol <- function(acc_string, orf) {
  z <- split_acc(acc_string)
  for (x in z) if (!is.na(lookup[x])) return(unname(lookup[x]))
  # Fallback: ORF sometimes carries a real symbol (not a FANTOM CATG id).
  if (nzchar(orf) && !grepl("^CATG|^LOC[0-9]+$", orf)) return(orf)
  NA_character_
}
sym <- mapply(first_symbol, d$acc, d$orf, USE.NAMES = FALSE)
out <- data.frame(probe = d$probe, symbol = sym, stringsAsFactors = FALSE)
out <- out[!is.na(out$symbol) & nzchar(out$symbol), ]
out <- out[!duplicated(out$probe), ]
write.table(out, a[2], sep = "\t", row.names = FALSE, quote = FALSE)
message("probes mapped: ", nrow(out), " / ", nrow(d),
        " (", sprintf("%.1f", 100 * nrow(out) / nrow(d)), "%)")
