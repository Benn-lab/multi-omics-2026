# Exercise 1, Step 1 of 04-differential.qmd -------------------------------
# Test the GENE table against `community` (a grouping built from the SPECIES
# table -- different table, so the test is allowed).

library(tidyverse)
library(here)
library(DESeq2)

source(here("R/count_tables.R"))
d <- read_counts("instructional")
sample_groups <- read_csv(here("data/my_sample_groups.csv"))
metadata <- d$metadata |> left_join(sample_groups, by = "sample_id")

# ---- CHECK 1: sample order ----------------------------------------------
# The rule: count-matrix columns must match the sample-table rows, in order.
# DESeq2 pairs them by position and will NOT warn if they disagree.
cat("First 5 metadata sample_id:  ", head(metadata$sample_id, 5), "\n")
cat("First 5 gene-table colnames: ", head(colnames(d$genes), 5), "\n")
stopifnot(identical(colnames(d$genes), metadata$sample_id))
cat("CHECK 1 passed: columns and rows are in the same order.\n\n")

# ---- Subset to week 18 ----------------------------------------------------
keep_samples <- metadata$time_point == "week_18"
meta18 <- metadata |> filter(time_point == "week_18")
counts18 <- d$genes[, meta18$sample_id]   # reorder columns to match rows
cat("Week-18 samples:", nrow(meta18), "\n")
stopifnot(identical(colnames(counts18), meta18$sample_id))  # order again, after subsetting

# ---- Gene filter: raw count >= 10 in at least a quarter of the samples ----
keep_genes <- rowSums(counts18 >= 10) >= ncol(counts18) / 4
counts_f <- counts18[keep_genes, ]
cat("Genes tested:", nrow(counts_f), "\n\n")

# ---- Make sure the contrast runs anaerobe vs lactobacillus ---------------
# DESeq2 compares the SECOND factor level against the FIRST. We set the first
# level explicitly instead of trusting the alphabetical default.
meta18$community <- factor(meta18$community)
cat("Levels as DESeq2 sees them:", levels(meta18$community), "\n")
meta18$community <- relevel(meta18$community, ref = "lactobacillus")
cat("Reference level (denominator):", levels(meta18$community)[1], "\n")
print(table(meta18$community))

# ---- Run DESeq2 on RAW counts ---------------------------------------------
dds <- DESeqDataSetFromMatrix(
  countData = round(counts_f),
  colData   = as.data.frame(meta18),
  design    = ~ community
)
dds <- DESeq(dds)
res <- results(dds, contrast = c("community", "anaerobe", "lactobacillus"))
cat("\nResults contrast:", resultsNames(dds), "\n")

# ---- CHECK 2: direction of the contrast -----------------------------------
# A positive log2FoldChange must mean HIGHER in anaerobe. Take the 5 most
# significant genes and compare their mean NORMALISED counts per group.
norm <- counts(dds, normalized = TRUE)
top5 <- head(res[order(res$padj), ], 5)
check <- tibble(
  feature   = rownames(top5),
  log2FC    = top5$log2FoldChange,
  mean_anaero  = rowMeans(norm[rownames(top5), meta18$community == "anaerobe"]),
  mean_lacto   = rowMeans(norm[rownames(top5), meta18$community == "lactobacillus"])
) |>
  mutate(sign_agrees = sign(log2FC) == sign(mean_anaero - mean_lacto))
print(check, width = 200)
stopifnot(all(check$sign_agrees))
cat("CHECK 2 passed: positive log2FC = higher in anaerobe.\n\n")

# ---- Assemble and save the results table ----------------------------------
res_df <- as_tibble(res, rownames = "feature") |>
  left_join(d$gene_info |> select(ensembl_gene_id, symbol, gene_name),
            by = c("feature" = "ensembl_gene_id")) |>
  select(feature, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj,
         symbol, gene_name)

write_csv(res_df, here("data", "genes_by_community.csv"))
cat("Saved", here("data", "genes_by_community.csv"), "\n\n")

# ---- Short report (Step 2 numbers) ----------------------------------------
cat("pvalue < 0.05 :", sum(res_df$pvalue < 0.05, na.rm = TRUE), "\n")
cat("padj   < 0.05 :", sum(res_df$padj   < 0.05, na.rm = TRUE), "\n")
cat("|lfc| > 1 among padj<0.05 (i.e. > two-fold):",
    sum(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1, na.rm = TRUE), "\n")
sig <- res_df |> filter(padj < 0.05)
cat("  higher in anaerobe (lfc > +1):", sum(sig$log2FoldChange >  1, na.rm = TRUE), "\n")
cat("  higher in lactobacillus (lfc < -1):", sum(sig$log2FoldChange < -1, na.rm = TRUE), "\n")

cat("\nTop 20 by padj:\n")
print(head(res_df |> arrange(padj) |> select(symbol, gene_name, baseMean,
      log2FoldChange, padj), 20), n = 20)
