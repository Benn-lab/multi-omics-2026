# load_my_study.R ---------------------------------------------------------------
#
# Load the custom RNA‑seq dataset (Kenya tumor/normal).
# Returns a list with the same structure as read_counts():
#   metadata, genes, gene_info, path
# (species, taxonomy, cytokines are NULL).
#
# Usage:
#   source("R/load_my_study.R")
#   d <- load_my_study()
#   d$metadata   # sample table
#   d$genes      # gene expression matrix (features in rows, samples in columns)
#   d$gene_info  # gene annotation (gene_id, symbol)
#
# The expression values are normalized (non‑integer) and likely log‑transformed.
# Use for ordination and visualization; for differential expression consider
# limma‑voom or obtaining raw counts.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readxl)
})

#' Load the custom Kenya RNA‑seq dataset
#'
#' @param data_dir Path to the folder containing the uploaded files.
#'   Default is "data/my_study/RNAseq data".
#' @return A list with components metadata, genes, gene_info, path.
#'   The genes matrix has genes in rows, samples in columns, with column order
#'   matching metadata$sample_id.
load_my_study <- function(data_dir = "data/my_study/RNAseq data") {
  # Resolve data_dir relative to project root
  if (requireNamespace("here", quietly = TRUE)) {
    data_dir <- here::here(data_dir)
  } else {
    # If data_dir is not an absolute path, assume it's relative to current directory
    if (!grepl("^/", data_dir)) {
      # Could try to find project root by looking for .Rproj or .git
      # For simplicity, we assume working directory is project root
      # User can provide absolute path if needed
    }
  }

  # ---- 1. Read counts matrix ----
  count_file <- file.path(data_dir, "normal_vs_tumor_normalized_counts.txt")
  # First line is tab‑separated sample IDs
  header <- readLines(count_file, n = 1)
  sample_ids <- unlist(strsplit(header, "\t"))
  
  # Read the numeric data (skip the header row)
  # Using read_tsv because the file is tab‑separated
  count_data <- read_tsv(count_file, col_names = FALSE, skip = 1, show_col_types = FALSE)
  # First column is gene IDs
  gene_ids <- count_data[[1]]
  # Convert to numeric matrix
  expr <- as.matrix(count_data[, -1])
  rownames(expr) <- gene_ids
  colnames(expr) <- sample_ids
  # Keep as numeric (not integer)
  storage.mode(expr) <- "double"
  
  # ---- 2. Read metadata from three sources ----
  
  # 2a. CSV mapping (tumor samples)
  csv_meta <- read_csv(file.path(data_dir, "tumor-normal-RNAseq_kenya.csv"),
                       show_col_types = FALSE)
  csv_meta <- csv_meta %>%
    mutate(sample_id = str_remove(Label, "sample"),
           source = "csv",
           group_csv = Specimen) %>%
    select(sample_id, group_csv, source)
  
  # 2b. First Excel (CS034879...) – tumor samples with extra clinical info
  excel1 <- read_excel(file.path(data_dir, "CS034879_RNAseq_Kenya_set2_data.xlsx"),
                       sheet = 1, .name_repair = "minimal")
  # Clean column names: keep only those that are unique
  colnames(excel1) <- make.names(colnames(excel1), unique = TRUE)
  excel1_meta <- excel1 %>%
    mutate(sample_id = as.character(SampleName),
           source = "excel1",
           tissue_excel1 = tissue) %>%
    select(sample_id, tissue_excel1, source, everything())
  
  # 2c. Second Excel (Kijabe...) – Ambs samples (normal/tumor)
  excel2 <- read_excel(
    file.path(data_dir, "Kijabe-Copy of Kenyan sample_Pathology_Demographics_Clinical_set1_data.xlsx"),
    sheet = "Sample COdes"
  )
  excel2_meta <- excel2 %>%
    rename(sample_number = `sample numbers`,
           tube_label = `tube label`,
           type_excel2 = type) %>%
    mutate(
      # Build sample_id as "X_Ambs_sample_number"
      # Need to match the count column names like "13_Ambs_213"
      # The mapping is not direct; we assume the numeric part after last underscore
      # is the sample_number. We'll create a lookup from sample_number to count ID.
      sample_number = as.numeric(sample_number),
      source = "excel2"
    )
  
  # ---- 3. Merge metadata ----
  
  # Start with all sample IDs from the count matrix
  metadata <- tibble(sample_id = sample_ids)
  
  # Add CSV info (tumor samples)
  metadata <- metadata %>%
    left_join(csv_meta, by = "sample_id")
  
  # Add Excel1 info (tumor samples)
  metadata <- metadata %>%
    left_join(select(excel1_meta, sample_id, tissue_excel1), by = "sample_id")
  
  # Add Excel2 info (Ambs samples) via sample_number mapping
  # Extract numeric suffix from sample_id
  metadata <- metadata %>%
    mutate(
      sample_number = as.numeric(str_extract(sample_id, "[0-9]+$"))
    ) %>%
    left_join(select(excel2_meta, sample_number, type_excel2), by = "sample_number") %>%
    select(-sample_number)
  
  # Create a unified 'group' column:
  #   If sample is in CSV → group_csv (tumor)
  #   If sample is in Excel2 → type_excel2 (tumor/normal)
  #   If both exist, prefer CSV (should be consistent)
  metadata <- metadata %>%
    mutate(
      group = case_when(
        !is.na(group_csv) ~ group_csv,
        !is.na(type_excel2) ~ type_excel2,
        TRUE ~ NA_character_
      )
    )
  
  # Ensure column order matches count matrix
  stopifnot(setequal(metadata$sample_id, colnames(expr)))
  expr <- expr[, metadata$sample_id, drop = FALSE]
  
  # ---- 4. Create minimal gene annotation ----
  gene_info <- tibble(
    gene_id = gene_ids,
    symbol = gene_ids   # use gene ID as symbol (can be replaced later)
  )
  
  # ---- 5. Return list ----
  list(
    metadata = metadata,
    genes = expr,
    gene_info = gene_info,
    path = data_dir,
    species = NULL,
    taxonomy = NULL,
    cytokines = NULL
  )
}

# Example usage (commented out)
# d <- load_my_study()
# str(d, max.level = 1)