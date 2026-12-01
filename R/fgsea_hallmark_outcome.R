# Rank all genes by their DESeq2 statistic, then ask whether known gene sets
# (Hallmark) sit unusually high or low in that ranking.
#
# Input : data/genes_by_outcome.csv  (one row per gene, from notebook 04)
# Output: data/fgsea_hallmark_outcome.csv  (one row per gene set)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(fgsea)
  library(msigdbr)
})

genes <- read_csv(here::here("data", "genes_by_outcome.csv"), show_col_types = FALSE)

# The ranking: DESeq2's `stat` for every gene, named by its Ensembl ID.
# Big positive stat = more active in preterm, big negative = more active in term.
# Genes with a missing stat (all-zero counts etc.) can't be ranked, so drop them.
stats <- genes$stat
names(stats) <- genes$feature
stats <- stats[!is.na(stats)]
stats <- sort(stats, decreasing = TRUE)   # fgsea wants highest first

# The gene sets: 50 Hallmark pathways, matched by Ensembl ID.
hallmark <- msigdbr(species = "Homo sapiens", collection = "H")
sets <- split(hallmark$ensembl_gene, hallmark$gs_name)
sets <- lapply(sets, unique)

set.seed(1)  # fgsea uses random sampling; a seed makes results repeatable
fg <- fgsea(pathways = sets, stats = stats, minSize = 15, maxSize = 500)

fg_sorted <- fg |>
  as_tibble() |>
  arrange(padj) |>
  mutate(sizes = leadingEdge |> lengths())   # genes driving each set

write_csv(fg_sorted, here::here("data", "fgsea_hallmark_outcome.csv"))

cat("Genes in ranking:", length(stats), "\n")
cat("Genes found in >=1 Hallmark set:",
    sum(names(stats) %in% unique(hallmark$ensembl_gene)), "\n")
cat("Sets tested:", nrow(fg_sorted), "\n")
cat("Significant at padj < 0.05:", sum(fg_sorted$padj < 0.05), "\n")
sig <- fg_sorted[fg_sorted$padj < 0.05, ]
cat("  higher in preterm (NES > 0):", sum(sig$NES > 0), "\n")
cat("  higher in term    (NES < 0):", sum(sig$NES < 0), "\n")
cat("\nTop 10 sets:\n")
print(as.data.frame(fg_sorted[1:10, c("pathway", "size", "NES", "pval", "padj")]))
