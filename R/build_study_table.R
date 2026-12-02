# build_study_table.R ----------------------------------------------------------
#
# Build ONE tidy "study table" that links every RNA-seq sample to:
#   - which cohort it came from (Kenya set2 vs Kijabe set1)
#   - its tissue (tumor / normal)
#   - its patient ID
#   - its matched tumor-normal pair (pair_id)
#   - its clinicopathological features (age, diagnosis, grade, stage, ER/PR/HER2,
#     LVI, percent tumour, specimen type)
#
# Why this matters: the uploaded files store this information in three different
# spreadsheets using three different ID systems. This script joins them all onto
# the COUNT-MATRIX COLUMN NAMES (e.g. "1_247", "13_Ambs_213"), which is the key
# every downstream analysis must line up with.
#
# The unified join key is the *sample number* (the trailing number in each column
# name): set1 samples are 201-246, set2 samples are 247-311. They never overlap.

suppressPackageStartupMessages({
  library(readr)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
})

#' Build the unified study table
#'
#' @param data_dir Path to the folder containing the uploaded files.
#' @return A list with `study` (one row per sample) and `pairs` (one row per
#'   matched tumor-normal pair).
build_study_table <- function(data_dir = "data/my_study/RNAseq data") {
  if (requireNamespace("here", quietly = TRUE)) {
    data_dir <- here::here(data_dir)
  }

  # ---- 1. Sample IDs straight from the count matrix header -----------------
  count_file <- file.path(data_dir, "normal_vs_tumor_normalized_counts.txt")
  header <- readLines(count_file, n = 1)
  count_ids <- unlist(strsplit(header, "\t"))

  # The trailing number is the unified sample number.
  # "38_Ambs_238_resent" -> strip "_resent" -> trailing number = 238.
  sample_number <- as.numeric(str_extract(str_remove(count_ids, "_resent$"), "[0-9]+$"))
  base <- tibble(
    sample_id = count_ids,
    sample_number = sample_number,
    cohort = if_else(sample_number <= 246, "Kijabe set1", "Kenya set2")
  )
  stopifnot(!anyDuplicated(base$sample_number))   # the key must be unique

  # ---- 2. Kenya set2: tissue + clinical from CS034879 Sheet1 ---------------
  f1 <- file.path(data_dir, "CS034879_RNAseq_Kenya_set2_data.xlsx")
  sheet1 <- read_excel(f1, sheet = "Sheet1", .name_repair = "minimal")
  names(sheet1) <- make.names(names(sheet1), unique = TRUE)

  set2 <- sheet1 %>%
    transmute(
      sample_number = as.numeric(Sample.number),
      tissue = tolower(str_trim(tissue)),
      age = as.numeric(Age),
      diagnosis = str_trim(Diagnosis),
      grade = as.numeric(Grade),
      stage_raw = str_trim(Stage),
      er = ER,
      pr = PR,
      her2 = HER2,
      lvi = LVI,
      percent_tumor = as.numeric(Percent.Tumor),
      specimen_type = str_trim(specimen.type)
    ) %>%
    filter(!is.na(sample_number))

  # ---- 3. Kenya set2: matched pairs from Sheet2 ----------------------------
  # Read with col_names=FALSE so we can address the messy columns by position.
  # Validated layout (the "tumor"/"normal" words are merged header cells):
  #   col 2 = tumor sample number,  col 3 = tumor label,
  #   col 5 = normal sample number, col 6 = normal label.
  # Labels look like "AKU093-FROZEN,T-FT11" (FT=frozen tumor) / "...-FN11"
  # (FN=frozen normal); the patient is the "AKU093" prefix.
  sheet2 <- read_excel(f1, sheet = "Sheet2", col_names = FALSE)
  pairs2 <- tibble(
    tumor_num    = as.numeric(sheet2[[2]][-1]),
    tumor_label  = as.character(sheet2[[3]][-1]),
    normal_num   = as.numeric(sheet2[[5]][-1]),
    normal_label = as.character(sheet2[[6]][-1])
  ) %>%
    filter(!is.na(tumor_num), !is.na(normal_num)) %>%
    mutate(patient = str_extract(tumor_label, "^[A-Z]+[0-9]+"))

  # Sanity checks on the pairing
  stopifnot(all(pairs2$tumor_num  >= 247 & pairs2$tumor_num  <= 279))
  stopifnot(all(pairs2$normal_num >= 280 & pairs2$normal_num <= 311))
  stopifnot(all(str_extract(pairs2$normal_label, "^[A-Z]+[0-9]+") == pairs2$patient))

  pairs2_long <- bind_rows(
    pairs2 %>% transmute(sample_number = tumor_num,  tissue = "tumor",  patient),
    pairs2 %>% transmute(sample_number = normal_num, tissue = "normal", patient)
  )

  # ---- 4. Kenya set2: patient IDs for unpaired tumours, from Sheet4 --------
  # Sheet4 ("NCI Sample ID" -> "Kenyan BC Cohort ID") covers every set2 tumour
  # sample number, including the 3 unpaired tumours. We use it only to fill the
  # patient column (kept to set2 range so it can't clash with set1 numbering).
  sheet4 <- read_excel(f1, sheet = "Sheet4", .name_repair = "minimal")
  names(sheet4) <- make.names(names(sheet4), unique = TRUE)
  patients4 <- sheet4 %>%
    transmute(
      sample_number = as.numeric(NCI.Sample.ID),
      patient = str_trim(Kenyan.BC.Cohort.ID)
    ) %>%
    filter(!is.na(sample_number), sample_number >= 247)

  # ---- 5. Kijabe set1: tissue + patient from "Sample COdes", clinical from
  #        "Pathology" --------------------------------------------------------
  f2 <- file.path(data_dir, "Kijabe-Copy of Kenyan sample_Pathology_Demographics_Clinical_set1_data.xlsx")
  codes <- read_excel(f2, sheet = "Sample COdes", .name_repair = "minimal")
  names(codes) <- make.names(names(codes), unique = TRUE)
  codes <- codes %>%
    transmute(
      sample_number = as.numeric(sample.numbers),
      tissue = tolower(str_trim(type)),
      patient = str_extract(tube.label, "^[A-Z]+[0-9]+")
    )

  path <- read_excel(f2, sheet = "Pathology", .name_repair = "minimal")
  names(path) <- make.names(names(path), unique = TRUE)
  path <- path %>%
    transmute(
      patient = str_trim(STUDY.NUMBER),
      age = as.numeric(AGE),
      diagnosis = str_trim(Diagnosis),
      grade = as.numeric(Grade),
      stage_raw = str_trim(Stage),
      er = ER,
      pr = PR,
      her2 = HER2,
      lvi = LVI,
      specimen_type = str_trim(Specimen.type)
    )

  set1 <- codes %>%
    left_join(path, by = "patient") %>%
    filter(!is.na(sample_number))

  # ---- 6. Combine both cohorts onto the count-matrix columns ---------------
  clinical <- bind_rows(set2, set1 %>% select(-patient))

  # patient map: set2 tumours from Sheet4, set2 normals from Sheet2, set1 from codes
  patient_map <- bind_rows(
    patients4 %>% select(sample_number, patient),
    pairs2_long %>% filter(tissue == "normal") %>% select(sample_number, patient),
    set1 %>% select(sample_number, patient)
  )

  study <- base %>%
    left_join(clinical, by = "sample_number") %>%
    left_join(patient_map, by = "sample_number")

  # ---- 7. Standardise receptor / LVI values --------------------------------
  clean_receptor <- function(x) {
    x <- str_to_title(tolower(str_trim(as.character(x))))
    x[!x %in% c("Positive", "Negative", "Equivocal")] <- NA_character_
    x
  }
  clean_lvi <- function(x) {
    x <- tolower(str_trim(as.character(x)))
    case_when(
      grepl("present", x) ~ "Present",
      grepl("not", x)     ~ "Not identified",
      TRUE                ~ NA_character_
    )
  }
  study <- study %>%
    mutate(
      er = clean_receptor(er),
      pr = clean_receptor(pr),
      her2 = clean_receptor(her2),
      lvi = clean_lvi(lvi),
      tissue = factor(tissue, levels = c("normal", "tumor")),
      grade = factor(grade, levels = c(1, 2, 3), labels = paste0("Grade ", 1:3))
    )

  # ---- 8. Mark matched pairs -----------------------------------------------
  # A pair = one patient with BOTH a tumor and a normal RNA-seq sample.
  set1_paired_patients <- set1 %>%
    group_by(patient) %>%
    tally() %>%
    filter(n == 2) %>%
    pull(patient)

  pair_map <- bind_rows(
    pairs2_long %>% select(sample_number, patient),
    set1 %>% filter(patient %in% set1_paired_patients) %>% select(sample_number, patient)
  ) %>%
    mutate(pair_id = patient)

  study <- study %>%
    left_join(pair_map %>% select(sample_number, pair_id), by = "sample_number") %>%
    arrange(cohort, sample_number) %>%
    select(sample_id, sample_number, cohort, tissue, patient, pair_id,
           age, diagnosis, grade, stage_raw, er, pr, her2,
           lvi, percent_tumor, specimen_type)

  # ---- 9. The pairs table for reporting ------------------------------------
  pairs <- bind_rows(
    pairs2 %>% transmute(cohort = "Kenya set2", pair_id = patient,
                         tumor_num, normal_num),
    codes %>%
      filter(tissue == "tumor") %>%
      transmute(cohort = "Kijabe set1", pair_id = patient, tumor_num = sample_number) %>%
      left_join(codes %>% filter(tissue == "normal") %>%
                  transmute(pair_id = patient, normal_num = sample_number),
                by = "pair_id")
  ) %>%
    filter(tumor_num %in% base$sample_number,
           normal_num %in% base$sample_number) %>%
    arrange(cohort, pair_id)

  list(study = study, pairs = pairs)
}

#' Curated Th17-associated gene panel
#'
#' A starting point compiled from the canonical Th17 program (RORC / IL-17 /
#' IL-22 / IL-23R / CCR6 / CCL20 axis) plus well-known Th17 cytokines, chemokines
#' and receptors. Replace or extend this with your chosen published signature.
th17_panel <- function() {
  tribble(
    ~gene,            ~category,
    # --- lineage transcription factors ---
    "RORC",           "Transcription factor",
    "STAT3",          "Transcription factor",
    "AHR",            "Transcription factor",
    "BATF",           "Transcription factor",
    "IRF4",           "Transcription factor",
    "IKZF3",          "Transcription factor",
    "MAF",            "Transcription factor",
    "NFKBIZ",         "Transcription factor",
    # --- cytokines ---
    "IL17A",          "Cytokine",
    "IL17F",          "Cytokine",
    "IL21",           "Cytokine",
    "IL22",           "Cytokine",
    "IL26",           "Cytokine",
    "CSF2",           "Cytokine (pleiotropic)",
    "TNF",            "Cytokine (pleiotropic)",
    "IL10",           "Cytokine (pleiotropic)",
    # --- chemokines ---
    "CCL20",          "Chemokine",
    "CCL2",           "Chemokine",
    "CCL3",           "Chemokine",
    "CCL4",           "Chemokine",
    "CCL5",           "Chemokine",
    "CXCL1",          "Chemokine",
    "CXCL2",          "Chemokine",
    "CXCL5",          "Chemokine",
    "CXCL6",          "Chemokine",
    "CXCL8",          "Chemokine",
    # --- receptors ---
    "IL23R",          "Interleukin receptor",
    "IL1R1",          "Interleukin receptor",
    "IL17RA",         "Interleukin receptor",
    "IL17RC",         "Interleukin receptor",
    "IL18R1",         "Interleukin receptor",
    "IL18RAP",        "Interleukin receptor",
    "IL12RB1",        "Interleukin receptor",
    "IL21R",          "Interleukin receptor",
    "CCR6",           "Chemokine receptor",
    "CCR4",           "Chemokine receptor",
    # --- surface markers ---
    "KLRB1",          "Surface marker",
    "ICOS",           "Surface marker",
    "CD247",          "Surface marker"
  )
}
