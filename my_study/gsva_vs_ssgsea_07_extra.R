# extra checks: composition confounder, and is the Jaccard network size-biased?
suppressPackageStartupMessages({
  library(dplyr); library(tibble); library(readr); library(purrr); library(GSVA); library(igraph)
})
source(here::here("R/load_my_study.R")); source(here::here("R/th17_pathway_network.R"))
expr  <- load_my_study()$genes
study <- read_csv(here::here("my_study/tables/study_table.csv"), show_col_types = FALSE)
panel <- th17_driver_panel()
sets  <- panel_gene_sets(panel, cache = here::here("my_study/tables/th17_panel_genes.csv"))
S_ss <- gsva(ssgseaParam(expr, sets), verbose = FALSE)
S_gv <- gsva(gsvaParam(expr, sets, kcdf = "Gaussian"), verbose = FALSE)
all_tum <- study %>% filter(tissue == "tumor", sample_id %in% colnames(expr)) %>% pull(sample_id)
th17 <- "GSE27241_WT_VS_RORGT_KO_TH17_POLARIZED_CD4_TCELL_UP"

# --- 1. is the Th17 core score partly just "amount of immune/stromal tissue"? ---
mk <- c(Immune_PTPRC = "PTPRC", Tcell_CD3E = "CD3E", Fat_ADIPOQ = "ADIPOQ", Epi_KRT8 = "KRT8")
cat("== Th17 core score vs tissue markers (49 tumours, Spearman) ==\n")
for (m in names(mk))
  cat(sprintf("  %-14s rho = %5.2f\n", m,
              cor(S_ss[th17, all_tum], expr[mk[[m]], all_tum], method = "spearman")))

# --- 2. partial correlation of MAPK and Th17 core, controlling for CD3E (T-cell content) ---
pcor <- function(x, y, z) {
  rx <- residuals(lm(x ~ z)); ry <- residuals(lm(y ~ z))
  cor(rx, ry, method = "spearman")
}
mapk <- "KEGG_MAPK_SIGNALING_PATHWAY"
z <- expr["CD3E", all_tum]
for (nm in c("ssGSEA", "GSVA")) {
  M <- if (nm == "ssGSEA") S_ss else S_gv
  cat(sprintf("\n%s: MAPK vs Th17 core  raw rho = %5.2f   partial (| CD3E) = %5.2f\n", nm,
              cor(M[mapk, all_tum], M[th17, all_tum], method = "spearman"),
              pcor(M[mapk, all_tum], M[th17, all_tum], z)))
}

# --- 3. Jaccard is size-biased: observed vs expected under random gene lists ---
N <- length(unique(unlist(sets)))          # universe used here
J <- jaccard_matrix(sets); J[lower.tri(J, diag = TRUE)] <- 0
sizes <- lengths(sets)
pairs <- which(J > 0, arr.ind = TRUE)
obs <- tibble(from = rownames(J)[pairs[, 1]], to = colnames(J)[pairs[, 2]], J = J[pairs]) %>%
  mutate(nA = sizes[from], nB = sizes[to],
         expected = (nA * nB / N) / (nA + nB - nA * nB / N),
         fold = J / expected)
cat(sprintf("\n== Jaccard vs chance (universe N = %d) ==\n", N))
cat(sprintf("edges at J>=0.10: %d\ntheir observed/expected ratio: median %.1f, range %.1f - %.1f\n",
            sum(obs$J >= 0.10), median(obs$fold[obs$J >= 0.10]),
            min(obs$fold[obs$J >= 0.10]), max(obs$fold[obs$J >= 0.10])))
cat("mean set size of pairs joined at J>=0.10:", round(mean(c(obs$nA[obs$J>=.1], obs$nB[obs$J>=.1]))),
    "|  unjoined sets:", round(mean(sizes[!(names(sizes) %in% c(obs$from[obs$J>=.1], obs$to[obs$J>=.1]))])), "\n")
print(as.data.frame(obs %>% filter(J >= 0.10) %>% arrange(desc(J)) %>%
  transmute(from, to, J = round(J, 3), expected = round(expected, 3), fold = round(fold, 1))),
  row.names = FALSE)

# --- 4. which set disagrees most between the two score methods? ---
ag <- map_dbl(rownames(S_ss), ~ cor(S_ss[.x, all_tum], S_gv[.x, all_tum], method = "spearman"))
cat("\nweakest ssGSEA/GSVA agreement (tumours):\n")
print(as.data.frame(tibble(set = names(ag), r = round(ag, 2)) %>% arrange(r) %>% head(4)), row.names = FALSE)