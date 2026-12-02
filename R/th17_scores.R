# th17_scores.R ----------------------------------------------------------------
#
# Two per-sample "Th17 activity" scores for Objective 3 (association with
# clinicopathological features). Both return one number per sample.

#' ssGSEA (single-sample GSEA) score
#'
#' A rank-based enrichment score (Barbie et al. 2009). For each sample we rank all
#' genes by expression (highest = rank 1), then compare the rank distribution of
#' the gene set against the rest of the genome. Positive = the set is enriched
#' (expressed higher than the genome background); negative = depleted.
#'
#' IMPORTANT: run this on the FULL expression matrix (all genes), not just the
#' gene set — the ranking needs the whole-genome background.
ssgsea_score <- function(expr, gene_set, alpha = 0.25) {
  in_set <- rownames(expr) %in% gene_set
  apply(expr, 2, function(x) {
    N  <- length(x)
    ng <- sum(in_set)
    r  <- rank(-x, ties.method = "average")            # 1 = highest expression
    w  <- r[in_set]^alpha / sum(r[in_set]^alpha)       # weighted ranks (set genes)
    # difference of the two "reverse CDF" running sums:
    sum(w * (N - r[in_set] + 1)) -
      sum((1 / (N - ng)) * (N - r[!in_set] + 1))
  })
}

#' Mean z-score signature score
#'
#' Standardise each gene across samples (z-score), then average the gene set per
#' sample. Simple, transparent, and widely used as a "signature score".
mean_zscores <- function(expr, gene_set) {
  sub <- expr[gene_set, , drop = FALSE]
  z   <- t(scale(t(sub)))   # z-score each gene (row) across samples (columns)
  colMeans(z)
}
