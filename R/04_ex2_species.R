# Exercise 2, Steps 1-4 of 04-differential.qmd ------------------------------
# Species table against OUTCOME (preterm vs term), week 18. The grouping
# (outcome) comes from metadata, not from this table, so the test is allowed.

library(tidyverse)
library(here)
library(DESeq2)

source(here("R/count_tables.R"))
d <- read_counts("instructional")

meta18 <- d$metadata |> filter(time_point == "week_18") |>
  mutate(outcome = relevel(factor(outcome), ref = "term"))
sp18 <- d$species[, meta18$sample_id]

# ---- Step 1: the default run ----------------------------------------------
sp_f <- sp18[rowSums(sp18 > 0) >= nrow(meta18) * 0.10, ]  # present in >=10%
cat("Species tested:", nrow(sp_f), "\n")

# CHECK: column order matches metadata rows
stopifnot(identical(colnames(sp_f), meta18$sample_id))

dds_sp <- DESeq(DESeqDataSetFromMatrix(round(sp_f), as.data.frame(meta18), ~ outcome))
res_sp <- results(dds_sp, contrast = c("outcome", "preterm", "term"))
cat("Contrast:", resultsNames(dds_sp), "(positive log2FC = higher in preterm)\n")

res_sp_df <- as_tibble(res_sp, rownames = "feature") |>
  left_join(d$taxonomy, by = c("feature" = "taxon"))
cat("Significant species (padj < 0.05):", sum(res_sp_df$padj < 0.05, na.rm = TRUE), "\n")
cat("\nSignificant species with fold changes:\n")
print(res_sp_df |> filter(padj < 0.05) |> arrange(padj) |>
      select(feature, Genus, log2FoldChange, padj), n = 25)

# ---- Step 2: look behind it ------------------------------------------------
cat("\nSpecies with NO zero in any week-18 sample:",
    sum(rowSums(sp_f == 0) == 0), "of", nrow(sp_f), "\n")
sf <- data.frame(sample_id = names(sizeFactors(dds_sp)),
                 size_factor = sizeFactors(dds_sp)) |>
  left_join(meta18, by = "sample_id")
lib <- tibble(sample_id = colnames(sp_f), library_size = colSums(sp_f))
sf <- sf |> left_join(lib, by = "sample_id")
# L. iners share from the full species table
liners_row <- d$taxonomy |> filter(str_detect(species, regex("iners", TRUE))) |> pull(taxon)
cat("L. iners taxon:", liners_row, "\n")
liners <- d$species[liners_row, sf$sample_id]
sf$liners_share <- liners / colSums(d$species[, sf$sample_id])

p1 <- ggplot(sf, aes(x = liners_share, y = size_factor)) +
  geom_point(size = 0.8) + scale_x_log10() + scale_y_log10() +
  labs(title = "Size factor vs L. iners share",
       x = "L. iners relative abundance (log)", y = "DESeq2 size factor (log)")
ggsave(here("plots/04_ex2_sf_vs_liners.png"), p1, width = 5, height = 4, dpi = 150)
p2 <- ggplot(sf, aes(x = library_size, y = size_factor)) +
  geom_point(size = 0.8) + scale_x_log10() + scale_y_log10() +
  labs(title = "Size factor vs library size")
ggsave(here("plots/04_ex2_sf_vs_libsize.png"), p2, width = 5, height = 4, dpi = 150)
cat("Correlation (Spearman) size factor ~ L. iners share:",
    cor(sf$size_factor, sf$liners_share, method = "spearman"), "\n")
cat("Correlation (Spearman) size factor ~ library size:",
    cor(sf$size_factor, sf$library_size, method = "spearman"), "\n\n")

# ---- Step 3: poscounts alternative ------------------------------------------
dds_pos <- estimateSizeFactors(dds_sp, type = "poscounts")
dds_pos <- DESeq(dds_pos)
res_pos <- results(dds_pos, contrast = c("outcome", "preterm", "term"))
res_pos_df <- as_tibble(res_pos, rownames = "feature") |>
  left_join(d$taxonomy, by = c("feature" = "taxon"))

cat("Comparison: default vs poscounts\n")
cat("  default   padj<0.05:", sum(res_sp_df$padj < 0.05, na.rm = TRUE), "\n")
cat("  poscounts padj<0.05:", sum(res_pos_df$padj < 0.05, na.rm = TRUE), "\n")
both <- full_join(
  res_sp_df |> select(feature, Genus, lfc_def = log2FoldChange, padj_def = padj),
  res_pos_df |> select(feature, lfc_pos = log2FoldChange, padj_pos = padj),
  by = "feature")
cat("  species significant in one run but not the other:",
    sum(xor(both$padj_def < 0.05, both$padj_pos < 0.05), na.rm = TRUE), "\n")
cat("  Spearman correlation of log2FCs between runs:",
    cor(both$lfc_def, both$lfc_pos, method = "spearman", use = "complete.obs"), "\n\n")

# The file tomorrow's notebook reads: the poscounts version.
write_csv(res_pos_df |>
            select(feature, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj,
                   Genus, Family),
          here("data", "species_by_outcome.csv"))
cat("Saved", here("data", "species_by_outcome.csv"), "(poscounts run)\n\n")

# ---- Step 4: many views of a null result -----------------------------------
top10 <- res_pos_df |> filter(!is.na(padj)) |> arrange(padj) |> slice_head(n = 10)
cat("Top 10 species by padj (poscounts):\n")
print(top10 |> select(Genus, Family, log2FoldChange, padj), n = 10)
cat("\nOf the top 10, how many lean toward preterm (lfc > 0):",
    sum(top10$log2FoldChange > 0), "\n")

norm_sp <- counts(dds_pos, normalized = TRUE)
top3 <- top10 |> slice_head(n = 3)
bp <- as_tibble(norm_sp[top3$feature, ]) |>
  mutate(feature = top3$feature) |>
  pivot_longer(-feature, names_to = "sample_id") |>
  left_join(meta18 |> select(sample_id, outcome), by = "sample_id") |>
  left_join(top3 |> select(feature, Genus), by = "feature") |>
  mutate(Genus = factor(Genus, levels = top3$Genus))
g1 <- ggplot(bp, aes(outcome, value + 1, fill = outcome)) +
  geom_boxplot(outlier.size = 0.5) +
  facet_wrap(~ Genus, scales = "free_y") + scale_y_log10() +
  labs(title = "Top 3 species by outcome, log scale") + theme(legend.position = "none")
ggsave(here("plots/04_ex2_top3_box.png"), g1, width = 8, height = 4, dpi = 150)

# presence: proportion of samples with any count, per group
pres <- bp |> group_by(Genus, outcome, sample_id) |>
  summarise(present = value > 0, .groups = "drop_last") |>
  summarise(frac = mean(present), .groups = "drop")
g2 <- ggplot(pres, aes(outcome, frac, fill = outcome)) +
  geom_col() + facet_wrap(~ Genus) +
  labs(title = "Presence: fraction of samples with the species", y = "fraction present") +
  theme(legend.position = "none")
ggsave(here("plots/04_ex2_top3_presence.png"), g2, width = 8, height = 4, dpi = 150)

# across all three visits
meta_all <- d$metadata |> left_join(d$taxonomy |> select(taxon, Genus),
                                    by = character()) |> filter(FALSE)
mv <- as_tibble(d$species[top3$feature, ], rownames = "feature") |>
  pivot_longer(-feature, names_to = "sample_id") |>
  left_join(d$metadata |> select(sample_id, time_point, outcome), by = "sample_id") |>
  left_join(d$taxonomy |> select(taxon, Genus), by = c("feature" = "taxon")) |>
  mutate(Genus = factor(Genus, levels = top3$Genus))
g3 <- ggplot(mv, aes(time_point, value + 1, fill = outcome)) +
  geom_boxplot(outlier.size = 0.4) +
  facet_wrap(~ Genus, scales = "free_y") + scale_y_log10() +
  labs(title = "Top 3 species across all three visits")
ggsave(here("plots/04_ex2_top3_visits.png"), g3, width = 8, height = 4, dpi = 150)
cat("Step 4 plots saved.\n")
