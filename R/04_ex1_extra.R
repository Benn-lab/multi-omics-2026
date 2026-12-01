# Exercise 1, Steps 3-6 of 04-differential.qmd -----------------------------
# Four plots of one result, cutoff grid, loose/strict filters, and the CPM
# argument. Re-runs the Step 1 test so we have `dds` for normalised counts.

library(tidyverse)
library(here)
library(DESeq2)

dir.create(here("plots"), showWarnings = FALSE)

source(here("R/count_tables.R"))
d <- read_counts("instructional")
sample_groups <- read_csv(here("data/my_sample_groups.csv"), show_col_types = FALSE)
metadata <- d$metadata |> left_join(sample_groups, by = "sample_id")

meta18 <- metadata |> filter(time_point == "week_18") |>
  mutate(community = relevel(factor(community), ref = "lactobacillus"))
counts18 <- d$genes[, meta18$sample_id]
counts_f <- counts18[rowSums(counts18 >= 10) >= ncol(counts18) / 4, ]

dds <- DESeq(DESeqDataSetFromMatrix(round(counts_f), as.data.frame(meta18), ~ community))
res <- as_tibble(results(dds, contrast = c("community", "anaerobe", "lactobacillus")),
                 rownames = "feature") |>
  left_join(d$gene_info |> mutate(symbol = coalesce(symbol, ensembl_gene_id)),
            by = c("feature" = "ensembl_gene_id"))

# ---- Step 3: one result, four plots ---------------------------------------
vol <- ggplot(res |> filter(!is.na(padj)),
              aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(colour = padj < 0.05 & abs(log2FoldChange) > 1), size = 0.4, alpha = 0.5) +
  scale_colour_manual(values = c("grey60", "firebrick"), guide = "none") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "Volcano: genes by community (week 18)", x = "log2 fold change (positive = higher in anaerobe)")
ggsave(here("plots/04_ex1_volcano.png"), vol, width = 6, height = 5, dpi = 150)

png(here("plots/04_ex1_ma.png"), 1200, 900, res = 150)
plotMA(dds, alpha = 0.05, main = "MA plot: genes by community")
dev.off()

ph <- ggplot(res, aes(x = pvalue)) +
  geom_histogram(binwidth = 0.01, colour = "white") +
  geom_hline(yintercept = nrow(res) * 0.01, linetype = "dashed", colour = "blue") +
  labs(title = "Raw p-values; dashed line = flat no-difference level",
       subtitle = "Excess near zero = real signal; the flat part is the null noise")
ggsave(here("plots/04_ex1_phist.png"), ph, width = 6, height = 4, dpi = 150)

norm <- counts(dds, normalized = TRUE)
top6 <- res |> arrange(padj) |> slice_head(n = 6)
bp <- as_tibble(norm[top6$feature, ]) |> mutate(feature = rownames(norm)[match(top6$feature, top6$feature)]) |>
  pivot_longer(-feature, names_to = "sample_id") |>
  left_join(meta18 |> select(sample_id, community), by = "sample_id") |>
  left_join(top6 |> select(feature, symbol), by = "feature") |>
  mutate(symbol = factor(symbol, levels = top6$symbol))
box <- ggplot(bp, aes(x = community, y = value + 1, fill = community)) +
  geom_boxplot(outlier.size = 0.5) +
  facet_wrap(~ symbol, scales = "free_y") +
  scale_y_log10() +
  labs(title = "Top 6 genes by community (log scale)") +
  theme(legend.position = "none")
ggsave(here("plots/04_ex1_boxplots.png"), box, width = 8, height = 5, dpi = 150)
cat("Step 3: 4 plots saved.\n")

# ---- Step 4: cutoffs are choices ------------------------------------------
cat("\nStep 4 cutoff grid (number of genes passing):\n")
grid <- expand_grid(padj_cut = c(0.01, 0.05, 0.1), lfc_cut = c(0, 1.5, 2, 4)) |>
  mutate(n = map2_int(padj_cut, lfc_cut,
    ~ sum(res$padj < .x & abs(res$log2FoldChange) > .y, na.rm = TRUE)))
print(grid |> pivot_wider(names_from = lfc_cut, values_from = n,
                          names_prefix = "lfc>"), n = 3)

run_test <- function(fracs) {
  cf <- counts18[rowSums(counts18 >= 10) >= ncol(counts18) * fracs, ]
  dd <- DESeq(DESeqDataSetFromMatrix(round(cf), as.data.frame(meta18), ~ community))
  r <- results(dd, contrast = c("community", "anaerobe", "lactobacillus"))
  c(genes_tested = nrow(cf), padj_0.05 = sum(r$padj < 0.05, na.rm = TRUE))
}
cat("\nStep 4 filter sensitivity (quarter=25% is the default):\n")
cat("  10% filter:", run_test(0.10), "\n")
cat("  50% filter:", run_test(0.50), "\n")

# ---- Step 5: argue with it (CPM) ------------------------------------------
# WRONG on purpose: DESeq2 expects raw counts. CPM destroys the link between
# count size and library size, so the dispersion estimates are nonsense.
lib <- colSums(counts_f)
cpm <- sweep(counts_f, 2, lib / 1e6, "/")
dds_cpm <- DESeq(DESeqDataSetFromMatrix(round(cpm), as.data.frame(meta18), ~ community))
res_cpm <- results(dds_cpm, contrast = c("community", "anaerobe", "lactobacillus"))
cat("\nStep 5 CPM run: padj<0.05 =", sum(res_cpm$padj < 0.05, na.rm = TRUE),
    "(raw counts gave 1815)\n")
cat("size factors with CPM (should vary if sane):",
    round(range(sizeFactors(dds_cpm)), 3), "\n")
cat("Note on all 471 samples: the community column is built per visit, and",
    "repeated participants are not independent -- DESeq2 would treat three",
    "visits of one person as three people. Week 18 avoids pseudoreplication.\n")

# ---- Step 6: polished volcano ----------------------------------------------
top10 <- res |> filter(padj < 0.05, abs(log2FoldChange) > 1) |>
  arrange(padj) |> slice_head(n = 10)
pol <- ggplot(res |> filter(!is.na(padj)),
              aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(colour = padj < 0.05 & abs(log2FoldChange) > 1), size = 0.4, alpha = 0.5) +
  scale_colour_manual(values = c("grey60", "firebrick"), guide = "none") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  ggrepel::geom_text_repel(data = top10, aes(label = symbol), size = 2.6,
                           max.overlaps = 20, seed = 1) +
  scale_x_continuous(breaks = c(-6, -4, -2, 0, 2, 4),
                     labels = c("higher in\nlactobacillus", "", "", "no change", "", "higher in\nanaerobe")) +
  labs(title = "Genes by community, week 18 (padj < 0.05, |lfc| > 1)",
       x = NULL, y = "-log10 adjusted p-value") +
  theme_minimal()
ggsave(here("plots/04_ex1_volcano_polished.png"), pol, width = 7, height = 5, dpi = 150)
cat("Step 6: polished volcano saved.\n")
