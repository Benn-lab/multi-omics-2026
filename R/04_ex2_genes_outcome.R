# Exercise 2, Steps 5-6 + Reach of 04-differential.qmd -----------------------
# Genes against outcome, the three-test comparison, the Nugent grouping, and
# species against outcome on all 471 samples.

library(tidyverse)
library(here)
library(DESeq2)

source(here("R/count_tables.R"))
d <- read_counts("instructional")

meta18 <- d$metadata |> filter(time_point == "week_18") |>
  mutate(outcome = relevel(factor(outcome), ref = "term"))
g18 <- d$genes[, meta18$sample_id]

# ---- Step 5: the gene table against outcome --------------------------------
stopifnot(identical(colnames(g18), meta18$sample_id))
g_f <- g18[rowSums(g18 >= 10) >= ncol(g18) / 4, ]
cat("Genes tested (outcome):", nrow(g_f), "\n")
dds_go <- DESeq(DESeqDataSetFromMatrix(round(g_f), as.data.frame(meta18), ~ outcome))
res_go <- as_tibble(results(dds_go, contrast = c("outcome", "preterm", "term")),
                    rownames = "feature") |>
  left_join(d$gene_info, by = c("feature" = "ensembl_gene_id"))
cat("padj < 0.05:", sum(res_go$padj < 0.05, na.rm = TRUE),
    "| of those |lfc|>1:", sum(res_go$padj < 0.05 & abs(res_go$log2FoldChange) > 1, na.rm = TRUE), "\n")
write_csv(res_go |> select(feature, baseMean, log2FoldChange, lfcSE, stat,
                           pvalue, padj, symbol, gene_name),
          here("data", "genes_by_outcome.csv"))
cat("Saved", here("data", "genes_by_outcome.csv"), "\n\n")

# Three-test comparison table
genes_comm <- read_csv(here("data", "genes_by_community.csv"), show_col_types = FALSE)
species_pos <- read_csv(here("data", "species_by_outcome.csv"), show_col_types = FALSE)
cmp <- tibble(
  test = c("genes ~ community (wk18)", "species ~ outcome (wk18)", "genes ~ outcome (wk18)"),
  features_tested = c(nrow(genes_comm), nrow(species_pos), nrow(res_go)),
  padj_lt_0.05 = c(sum(genes_comm$padj < 0.05, na.rm = TRUE),
                   sum(species_pos$padj < 0.05, na.rm = TRUE),
                   sum(res_go$padj < 0.05, na.rm = TRUE)),
  also_gt_2fold = c(sum(genes_comm$padj < 0.05 & abs(genes_comm$log2FoldChange) > 1, na.rm = TRUE),
                    sum(species_pos$padj < 0.05 & abs(species_pos$log2FoldChange) > 1, na.rm = TRUE),
                    sum(res_go$padj < 0.05 & abs(res_go$log2FoldChange) > 1, na.rm = TRUE)))
cat("Three-test comparison:\n"); print(cmp); cat("\n")

# Volcano side by side
v1 <- ggplot(genes_comm |> filter(!is.na(padj)),
             aes(log2FoldChange, -log10(padj))) +
  geom_point(aes(colour = padj < 0.05 & abs(log2FoldChange) > 1), size = 0.3, alpha = 0.5) +
  scale_colour_manual(values = c("grey60", "firebrick"), guide = "none") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "Genes by community", x = "log2FC (anaerobe vs lactobacillus)")
v2 <- ggplot(res_go |> filter(!is.na(padj)),
             aes(log2FoldChange, -log10(padj))) +
  geom_point(aes(colour = padj < 0.05 & abs(log2FoldChange) > 1), size = 0.3, alpha = 0.5) +
  scale_colour_manual(values = c("grey60", "firebrick"), guide = "none") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "Genes by outcome", x = "log2FC (preterm vs term)")
library(patchwork)
ggsave(here("plots/04_ex2_volcanos.png"), v1 | v2, width = 10, height = 4.5, dpi = 150)
cat("Side-by-side volcanoes saved.\n\n")

# ---- Step 6: Nugent >= 7 grouping ------------------------------------------
# Nugent: 0-10 score, 7+ suggests bacterial vaginosis. NOTE: 60 of 157 week-18
# samples have no Nugent score -- they get dropped, and that must be reported.
mn <- meta18 |> filter(!is.na(nugent)) |>
  mutate(nugent_group = factor(ifelse(nugent >= 7, "bv_likely", "normal"),
                               levels = c("normal", "bv_likely")))
gn <- g18[, mn$sample_id]
gn_f <- gn[rowSums(gn >= 10) >= ncol(gn) / 4, ]
cat("Step 6 Nugent: dropped", nrow(meta18) - nrow(mn), "samples (missing Nugent), kept",
    nrow(mn), "\n")
print(table(mn$nugent_group))
cat("Genes tested (Nugent):", nrow(gn_f), "\n")
dds_ng <- DESeq(DESeqDataSetFromMatrix(round(gn_f), as.data.frame(mn), ~ nugent_group))
res_ng <- results(dds_ng, contrast = c("nugent_group", "bv_likely", "normal"))
cat("Nugent test: padj<0.05:", sum(res_ng$padj < 0.05, na.rm = TRUE),
    "| |lfc|>1 among them:", sum(res_ng$padj < 0.05 & abs(res_ng$log2FoldChange) > 1, na.rm = TRUE), "\n\n")

# ---- Reach: species ~ outcome on all 471 samples ---------------------------
meta_all <- d$metadata |> mutate(outcome = relevel(factor(outcome), ref = "term"))
sp_all <- d$species[, meta_all$sample_id]
sp_all_f <- sp_all[rowSums(sp_all > 0) >= nrow(meta_all) * 0.10, ]
stopifnot(identical(colnames(sp_all_f), meta_all$sample_id))
cat("Reach: species tested on all 471:", nrow(sp_all_f), "\n")
dds471 <- DESeqDataSetFromMatrix(round(sp_all_f), as.data.frame(meta_all), ~ outcome)
# Default size factors fail here: every species has at least one zero across
# 471 samples, so the log geometric means cannot be computed. poscounts can.
dds471 <- DESeq(estimateSizeFactors(dds471, type = "poscounts"))
res471 <- results(dds471, contrast = c("outcome", "preterm", "term"))
cat("Reach: padj<0.05 on 471 samples:", sum(res471$padj < 0.05, na.rm = TRUE),
    "(poscounts on 157 gave 0)\n")
r471 <- as_tibble(res471, rownames = "feature") |> filter(!is.na(padj)) |>
  arrange(padj) |> left_join(d$taxonomy, by = c("feature" = "taxon"))
cat("Top 5 at 471:\n")
print(r471 |> select(feature, Genus, log2FoldChange, padj) |> slice_head(n = 5), n = 5)
cat("\nCaveat: the same participant appears three times -- these are not",
    "independent samples, so the p-values are too confident (pseudoreplication).\n")
