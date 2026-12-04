# gsva_vs_ssgsea_07_check.R
# Does notebook 07's conclusion change if we score the 26-set panel with GSVA
# instead of ssGSEA? Reproduces sections 4 and 5 of 07 both ways.

suppressPackageStartupMessages({
  library(dplyr); library(tibble); library(tidyr); library(readr); library(purrr); library(GSVA)
})
source(here::here("R/load_my_study.R"))
source(here::here("R/th17_pathway_network.R"))

expr  <- load_my_study()$genes
study <- read_csv(here::here("my_study/tables/study_table.csv"), show_col_types = FALSE)
panel <- th17_driver_panel()
sets  <- panel_gene_sets(panel, cache = here::here("my_study/tables/th17_panel_genes.csv"))

S_ss <- gsva(ssgseaParam(expr, sets), verbose = FALSE)
S_gv <- gsva(gsvaParam(expr, sets, kcdf = "Gaussian"), verbose = FALSE)

# ---- the 46 paired patients (same code as 07) ----
pairs <- study %>% filter(sample_id %in% colnames(expr)) %>%
  group_by(pair_id) %>%
  filter(sum(tissue == "tumor") == 1, sum(tissue == "normal") == 1) %>% ungroup()
tum_ids <- pairs %>% filter(tissue == "tumor")  %>% arrange(pair_id) %>% pull(sample_id)
nor_ids <- pairs %>% filter(tissue == "normal") %>% arrange(pair_id) %>% pull(sample_id)
all_tum <- study %>% filter(tissue == "tumor", sample_id %in% colnames(expr)) %>% pull(sample_id)
cat("paired patients:", length(tum_ids), "| tumours:", length(all_tum), "\n\n")

paired_test <- function(M) {
  tibble(
    msigdb_name = rownames(M),
    effect = rowMeans(M[, tum_ids]) - rowMeans(M[, nor_ids]),
    p = map_dbl(rownames(M), ~ wilcox.test(M[.x, tum_ids], M[.x, nor_ids], paired = TRUE)$p.value)
  ) %>% mutate(fdr = p.adjust(p, "BH"))
}

set.seed(1); eff_ss <- paired_test(S_ss)
set.seed(1); eff_gv <- paired_test(S_gv)

cmp <- eff_ss %>% select(msigdb_name, effect_ss = effect, fdr_ss = fdr) %>%
  left_join(eff_gv %>% select(msigdb_name, effect_gv = effect, fdr_gv = fdr), by = "msigdb_name") %>%
  left_join(panel %>% select(msigdb_name, family, why), by = "msigdb_name")

cat("== SECTION 4: tumour vs normal, paired ==\n")
cat("sets with fdr<0.05  ssGSEA:", sum(cmp$fdr_ss < 0.05), "/26   GSVA:", sum(cmp$fdr_gv < 0.05), "/26\n")
cat("ssGSEA: lower in tumour", sum(cmp$fdr_ss < .05 & cmp$effect_ss < 0),
    " higher", sum(cmp$fdr_ss < .05 & cmp$effect_ss > 0), "\n")
cat("GSVA  : lower in tumour", sum(cmp$fdr_gv < .05 & cmp$effect_gv < 0),
    " higher", sum(cmp$fdr_gv < .05 & cmp$effect_gv > 0), "\n")
cat("Spearman of the 26 effect sizes (ssGSEA vs GSVA):",
    round(cor(cmp$effect_ss, cmp$effect_gv, method = "spearman"), 3), "\n")
cat("Pearson:", round(cor(cmp$effect_ss, cmp$effect_gv), 3), "\n\n")
cat("Rank of the RORgt set by effect (1 = highest in tumour):\n")
cat("  ssGSEA:", rank(-cmp$effect_ss)[cmp$msigdb_name == "GSE27241_WT_VS_RORGT_KO_TH17_POLARIZED_CD4_TCELL_UP"],
    " GSVA:", rank(-cmp$effect_gv)[cmp$msigdb_name == "GSE27241_WT_VS_RORGT_KO_TH17_POLARIZED_CD4_TCELL_UP"], "\n\n")

print(as.data.frame(cmp %>% arrange(effect_ss) %>%
  transmute(why, fam = family, eff_ss = round(effect_ss, 3), fdr_ss = signif(fdr_ss, 2),
            eff_gv = round(effect_gv, 3), fdr_gv = signif(fdr_gv, 2))), row.names = FALSE)

# ---- Section 5: link to the Th17 core, tumours only ----
th17 <- "GSE27241_WT_VS_RORGT_KO_TH17_POLARIZED_CD4_TCELL_UP"
link <- function(M) {
  tibble(msigdb_name = rownames(M),
         rho = map_dbl(rownames(M), ~ cor(M[th17, all_tum], M[.x, all_tum], method = "spearman")),
         p = map_dbl(rownames(M), ~ suppressWarnings(cor.test(M[th17, all_tum], M[.x, all_tum],
                                              method = "spearman", exact = FALSE)$p.value))) %>%
    mutate(ci_low  = tanh(atanh(rho) - 1.96/sqrt(length(all_tum) - 3)),
           ci_high = tanh(atanh(rho) + 1.96/sqrt(length(all_tum) - 3)),
           clear = ci_low > 0 | ci_high < 0,
           fdr = p.adjust(p, "BH"))
}
set.seed(1); l_ss <- link(S_ss)
set.seed(1); l_gv <- link(S_gv)

lc <- l_ss %>% select(msigdb_name, rho_ss = rho, lo_ss = ci_low, hi_ss = ci_high,
                      fdr_ss = fdr, clear_ss = clear) %>%
  left_join(l_gv %>% select(msigdb_name, rho_gv = rho, lo_gv = ci_low, hi_gv = ci_high,
                            fdr_gv = fdr, clear_gv = clear), by = "msigdb_name") %>%
  left_join(panel %>% select(msigdb_name, family, why), by = "msigdb_name") %>%
  filter(msigdb_name != th17)

cat("\n== SECTION 5: Spearman rho with Th17 core (49 tumours) ==\n")
cat("paths with 95% range excluding 0   ssGSEA:", sum(lc$clear_ss), "/25   GSVA:", sum(lc$clear_gv), "/25\n")
cat("set names clearing in ssGSEA:", paste(lc$why[lc$clear_ss], collapse = "; "), "\n")
cat("set names clearing in GSVA  :", paste(lc$why[lc$clear_gv], collapse = "; "), "\n")
cat("Spearman of the 25 rho values:", round(cor(lc$rho_ss, lc$rho_gv, method = "spearman"), 3), "\n")
cat("biggest |rho| change between methods:", round(max(abs(lc$rho_ss - lc$rho_gv)), 3), "\n\n")

print(as.data.frame(lc %>% arrange(rho_ss) %>%
  transmute(why, rho_ss = round(rho_ss, 2), rng_ss = paste0(round(lo_ss,2), " to ", round(hi_ss,2)),
            rho_gv = round(rho_gv, 2), rng_gv = paste0(round(lo_gv,2), " to ", round(hi_gv,2)),
            cl = paste0(ifelse(clear_ss,"Y","-"), "/", ifelse(clear_gv,"Y","-")))),
  row.names = FALSE)

# ---- how correlated are the two score matrices themselves ----
agree <- map_dbl(rownames(S_ss), ~ cor(S_ss[.x, all_tum], S_gv[.x, all_tum], method = "spearman"))
cat("\nPer-set ssGSEA-vs-GSVA agreement (tumours): median",
    round(median(agree), 3), "range", round(min(agree), 2), "-", round(max(agree), 2), "\n")