# th17_pathway_network.R -------------------------------------------------------
#
# Helpers for a "pathway network" around Th17 cells.
#
# Idea in one line: pick a short panel of MSigDB gene sets that describe the
# signals in the introduction (IL-17, IL-6/STAT3, TGF-beta, PI3K/mTOR, NF-kB,
# MAPK, IL-23/IL-1), then draw a network where each set is a dot and two dots
# are joined by a line when their gene lists overlap.
#
# A line means "these two gene lists share genes". It does NOT mean
# "pathway A switches on pathway B". MSigDB does not store that kind of
# arrow, so this network shows structure, not cause and effect.

suppressPackageStartupMessages({
  library(msigdbr)
  library(GSVA)
  library(dplyr)
  library(tibble)
  library(igraph)
})

#' The curated panel: which MSigDB sets, grouped by the signal they represent.
#' @return A tibble: family (colour group), msigdb_name, why (short plain label).
th17_driver_panel <- function() {
  tribble(
    ~family,                      ~msigdb_name,                                                        ~why,
    "IL-17",                      "WP_IL17_SIGNALING",                                                 "IL-17 signalling (WikiPathways)",
    "IL-17",                      "BIOCARTA_IL17_PATHWAY",                                             "IL-17 pathway (BioCarta)",
    "IL-6 / JAK-STAT3",           "HALLMARK_IL6_JAK_STAT3_SIGNALING",                                  "IL-6 JAK-STAT3 (Hallmark)",
    "IL-6 / JAK-STAT3",           "WP_IL6_SIGNALING",                                                  "IL-6 signalling (WikiPathways)",
    "IL-6 / JAK-STAT3",           "PID_IL6_7_PATHWAY",                                                 "IL-6 family (NCI PID)",
    "IL-6 / JAK-STAT3",           "KEGG_MEDICUS_REFERENCE_IL6_FAMILY_TO_JAK_STAT_SIGNALING_PATHWAY",   "IL-6 family to JAK-STAT (KEGG MEDICUS)",
    "IL-23 / IL-1 (Th17 support)", "PID_IL23_PATHWAY",                                                 "IL-23 (NCI PID)",
    "IL-23 / IL-1 (Th17 support)", "WP_IL1_SIGNALING",                                                 "IL-1 signalling (WikiPathways)",
    "IL-23 / IL-1 (Th17 support)", "PID_IL1_PATHWAY",                                                  "IL-1 (NCI PID)",
    "TGF-beta",                   "HALLMARK_TGF_BETA_SIGNALING",                                       "TGF-beta response (Hallmark)",
    "TGF-beta",                   "KEGG_TGF_BETA_SIGNALING_PATHWAY",                                   "TGF-beta signalling (KEGG)",
    "TGF-beta",                   "PID_TGFBR_PATHWAY",                                                 "TGF-beta receptor (NCI PID)",
    "NF-kB",                      "HALLMARK_TNFA_SIGNALING_VIA_NFKB",                                  "TNF / NF-kB response (Hallmark)",
    "NF-kB",                      "PID_NFKAPPAB_CANONICAL_PATHWAY",                                    "Canonical NF-kB (NCI PID)",
    "NF-kB",                      "BIOCARTA_NFKB_PATHWAY",                                             "NF-kB pathway (BioCarta)",
    "MAPK",                       "KEGG_MAPK_SIGNALING_PATHWAY",                                       "MAPK cascade (KEGG)",
    "MAPK",                       "BIOCARTA_MAPK_PATHWAY",                                             "MAPK pathway (BioCarta)",
    "PI3K / AKT / mTOR",          "HALLMARK_PI3K_AKT_MTOR_SIGNALING",                                  "PI3K AKT mTOR (Hallmark)",
    "PI3K / AKT / mTOR",          "KEGG_MTOR_SIGNALING_PATHWAY",                                       "mTOR signalling (KEGG)",
    "PI3K / AKT / mTOR",          "BIOCARTA_MTOR_PATHWAY",                                             "mTOR pathway (BioCarta)",
    "Th17 identity",              "WP_TH17_CELL_DIFFERENTIATION_PATHWAY",                              "Th17 differentiation (WikiPathways)",
    "Th17 identity",              "GSE27241_WT_VS_RORGT_KO_TH17_POLARIZED_CD4_TCELL_UP",               "Th17 core, RORgt-dependent (C7)",
    "Tumour output",              "HALLMARK_ANGIOGENESIS",                                             "Angiogenesis (Hallmark)",
    "Tumour output",              "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",                        "EMT / invasion (Hallmark)",
    "Tumour output",              "HALLMARK_INFLAMMATORY_RESPONSE",                                    "Inflammatory response (Hallmark)",
    "Tumour output",              "KEGG_VEGF_SIGNALING_PATHWAY",                                       "VEGF signalling (KEGG)"
  )
}

#' Gene lists for the panel. The full MSigDB table is large (about 4.5 million
#' rows), so the first call saves just the panel's lists to a small CSV in
#' `cache`; later calls read that CSV instead of loading all of MSigDB again.
#' @return Named list: msigdb_name -> character vector of gene symbols.
panel_gene_sets <- function(panel, cache = NULL) {
  if (!is.null(cache) && file.exists(cache)) {
    long <- readr::read_csv(cache, show_col_types = FALSE)
  } else {
    m <- msigdbr(species = "Homo sapiens") %>% select(gs_name, gene_symbol)
    long <- m %>%
      filter(gs_name %in% unique(panel$msigdb_name)) %>%
      transmute(msigdb_name = gs_name, gene_symbol) %>%
      distinct()
    rm(m); invisible(gc())
    if (!is.null(cache)) readr::write_csv(long, cache)
  }
  sets <- split(long$gene_symbol, long$msigdb_name)
  missing <- setdiff(panel$msigdb_name, names(sets))
  if (length(missing) > 0) stop("Not found in MSigDB: ", paste(missing, collapse = ", "))
  lapply(sets[unique(panel$msigdb_name)], unique)
}

#' Jaccard overlap between every pair of gene sets.
#' Jaccard = genes shared / genes in either set. 0 = nothing shared, 1 = identical.
#' @return Square numeric matrix, rows and columns named by set.
jaccard_matrix <- function(sets) {
  nm <- names(sets)
  J <- matrix(0, length(nm), length(nm), dimnames = list(nm, nm))
  for (i in seq_along(nm)) for (j in seq_along(nm)) {
    a <- sets[[i]]; b <- sets[[j]]
    J[i, j] <- length(intersect(a, b)) / length(union(a, b))
  }
  J
}

#' Single-sample scores for each set in each sample.
#' Default is ssGSEA, the same method as the 06 and 07 notebooks.
#' Set method = "gsva" for classical GSVA (needs kcdf = "Gaussian" because the
#' data are log-scaled continuous values, not counts).
#' @return Matrix: sets in rows, samples in columns.
pathway_scores <- function(expr, sets, method = c("ssgsea", "gsva")) {
  method <- match.arg(method)
  if (method == "ssgsea") {
    gsva(ssgseaParam(expr, sets), verbose = FALSE)
  } else {
    gsva(gsvaParam(expr, sets, kcdf = "Gaussian"), verbose = FALSE)
  }
}

#' Build the gene-overlap network.
#' One node per set. An edge joins two sets when their Jaccard >= min_jaccard.
#' @param nodes A tibble with column `msigdb_name` plus any node attributes
#'   (family, why, and numbers such as effect size).
#' @return igraph object (undirected).
build_overlap_graph <- function(sets, nodes, min_jaccard = 0.10) {
  J <- jaccard_matrix(sets)
  J[lower.tri(J, diag = TRUE)] <- 0          # keep each pair once
  pairs <- which(J >= min_jaccard, arr.ind = TRUE)
  edges <- tibble(
    from = rownames(J)[pairs[, 1]],
    to   = colnames(J)[pairs[, 2]],
    jaccard = J[pairs]
  )
  # igraph uses the FIRST column of `vertices` as the node name, so put `name` first
  vertices <- nodes %>%
    rename(name = msigdb_name) %>%
    mutate(n_genes = lengths(sets[name])) %>%
    select(name, everything())
  graph_from_data_frame(edges, directed = FALSE, vertices = vertices)
}

#' Colour for each family. Kept in one place so every figure matches.
family_colours <- function() {
  c("IL-17"                        = "#E64B35",
    "IL-6 / JAK-STAT3"             = "#F39B7F",
    "IL-23 / IL-1 (Th17 support)"  = "#8491B4",
    "TGF-beta"                     = "#4DBBD5",
    "NF-kB"                        = "#00A087",
    "MAPK"                         = "#3C5488",
    "PI3K / AKT / mTOR"            = "#B09C85",
    "Th17 identity"                = "#7E6148",
    "Tumour output"                = "#91D1C2")
}

#' Wrap long labels onto several lines (one string per input label).
wrap_label <- function(x, width = 18) {
  vapply(x, function(z) paste(strwrap(z, width = width), collapse = "\n"),
         character(1), USE.NAMES = FALSE)
}

#' Static picture of the network (base R plot via igraph).
#' Node fill = family; node size = number of genes in the set;
#' edge width = Jaccard overlap.
plot_overlap_static <- function(g, file = NULL, seed = 42) {
  set.seed(seed)
  lay <- layout_with_fr(g, niter = 2000)
  cols <- family_colours()[V(g)$family]
  size <- 6 + 14 * (V(g)$n_genes - min(V(g)$n_genes)) / (max(V(g)$n_genes) - min(V(g)$n_genes))
  lab <- wrap_label(V(g)$why)
  draw <- function() {
    par(mar = c(1, 1, 3, 1))
    plot(g, layout = lay,
         vertex.color = cols, vertex.frame.color = "grey30",
         vertex.size = size, vertex.label = lab,
         vertex.label.cex = 0.6, vertex.label.color = "black",
         vertex.label.family = "sans",
         edge.width = 1 + 10 * E(g)$jaccard, edge.color = "grey60",
         main = "Th17 driver pathways: lines join sets that share genes")
    legend("bottomleft", legend = names(family_colours()),
           fill = family_colours(), border = NA, bty = "n", cex = 0.7,
           title = "Pathway family")
    legend("bottomright", legend = c("small set", "large set"),
           pt.cex = c(1, 2.2), pch = 21, pt.bg = "grey80", bty = "n", cex = 0.7,
           title = "Circle size = genes in set")
  }
  if (!is.null(file)) {
    png(file, width = 2400, height = 1800, res = 220)
    draw()
    dev.off()
  } else {
    draw()
  }
  invisible(lay)
}

#' Interactive version (visNetwork): hover a node to see its numbers,
#' drag nodes around, click a family in the legend to highlight it.
#' Writes a self-contained HTML file if `file` is given.
plot_overlap_interactive <- function(g, file = NULL, seed = 42) {
  if (!requireNamespace("visNetwork", quietly = TRUE)) stop("Install visNetwork first.")
  nodes <- tibble(
    id    = V(g)$name,
    label = wrap_label(V(g)$why),
    group = V(g)$family,
    value = V(g)$n_genes,
    title = paste0("<b>", V(g)$why, "</b><br>", V(g)$name,
                   "<br>genes in set: ", V(g)$n_genes,
                   "<br>tumour minus normal (ssGSEA): ", round(V(g)$effect, 3),
                   "<br>Spearman r with Th17 core, tumours only: ", round(V(g)$rho_th17, 2))
  )
  e <- igraph::as_data_frame(g, what = "edges")
  edges <- tibble(from = e$from, to = e$to,
                  width = 1 + 10 * e$jaccard,
                  title = paste0("Jaccard overlap = ", round(e$jaccard, 3)))
  w <- visNetwork::visNetwork(nodes, edges, main = "Th17 driver pathways (gene-overlap network)") %>%
    visNetwork::visNodes(font = list(size = 16)) %>%
    (function(net) {
      for (f in names(family_colours()))
        net <- visNetwork::visGroups(net, groupname = f, color = family_colours()[[f]])
      net
    })() %>%
    visNetwork::visOptions(selectedBy = "group", highlightNearest = TRUE) %>%
    visNetwork::visLegend(main = "Pathway family", useGroups = TRUE, position = "right") %>%
    visNetwork::visPhysics(solver = "forceAtlas2Based", stabilization = list(iterations = 300)) %>%
    visNetwork::visInteraction(navigationButtons = TRUE)
  if (!is.null(file)) visNetwork::visSave(w, file = file, selfcontained = TRUE)
  w
}
