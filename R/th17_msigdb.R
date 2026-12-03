# th17_msigdb.R ----------------------------------------------------------------
#
# MSigDB Th17 pathway-set enrichment with two SINGLE-SAMPLE methods:
#
#   1. ssGSEA  — rank-based enrichment (Barbie et al. 2009, Nature)
#   2. GSVA    — "classical" enrichment (Hanzelmann et al. 2013, BMC Bioinformatics)
#
# Both compute ONE number per gene set per sample, so the output of either is a
# matrix with gene sets in rows and samples in columns. The two methods answer
# subtly different questions (see the notebook for the plain-language
# explanation); here we just provide the plumbing.

suppressPackageStartupMessages({
  library(msigdbr)
  library(GSVA)
})

#' All MSigDB gene sets whose NAME mentions TH17 (C7 immunologic signatures,
#' plus a few in C8 and C2 that also mention TH17).
#' @return A named list: set name -> character vector of gene symbols.
msigdb_th17_sets <- function() {
  m <- msigdbr(species = "Homo sapiens")
  th17 <- m[grepl("TH17", m$gs_name, ignore.case = TRUE), ]
  split(th17$gene_symbol, th17$gs_name)
}

#' Drop gene sets that have too few genes present in our expression matrix.
#' (A set needs a minimum number of measurable genes to give a stable score.)
#' @return A filtered named list.
filter_sets_present <- function(sets, expr_genes, min_genes = 10) {
  keep <- vapply(sets, function(gs) sum(gs %in% expr_genes) >= min_genes, logical(1))
  sets[keep]
}

#' ssGSEA enrichment scores (single-sample GSEA, rank-based).
#' @param expr Genes x samples matrix of log-normalised expression.
#' @param sets Named list of gene symbols.
#' @return Matrix, gene sets in rows, samples in columns.
run_ssgsea <- function(expr, sets) {
  gsva(ssgseaParam(expr, sets), verbose = FALSE)
}

#' Classical GSVA enrichment scores (per-gene CDF normalisation + KS-style
#' comparison). kcdf = "Gaussian" because the data are log-normalised
#' continuous values, not counts.
#' @return Matrix, gene sets in rows, samples in columns.
run_gsva <- function(expr, sets) {
  gsva(gsvaParam(expr, sets, kcdf = "Gaussian"), verbose = FALSE)
}
