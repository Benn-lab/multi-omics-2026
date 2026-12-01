# Quality control — group_b_contraception

Plain-language results of running quality checks on the 93-sample contraception
dataset (`data/2-workshop2/group_b_contraception/`). Every number below was
computed from the actual files, not guessed. Advice is at the bottom of each
section and summarised at the end.

## 1. Do the tables line up?

Every test assumes that column *k* of the count tables is row *k* of the
metadata. If they are out of order, DESeq2 will quietly attach the wrong labels
to the wrong samples — no warning, just wrong answers.

**Result: pass.** The sample order is identical (`TRUE` for both tables) in the
microbiome table, the gene table, and the metadata.

- Advice: keep using `read_counts("group_b")` — it re-checks this every time
  you load the data (it stops with an error if the samples don't match).

## 2. Sequencing depth (are the samples deep enough?)

Depth = total reads collected per sample. A very shallow sample gives noisy
estimates.

**Microbiome:** median depth ~29,000 reads per sample; the shallowest is
sample **B006 with 5,247** reads, the deepest ~77,000 — a 15-fold spread.

- Advice: that spread is normal, but B006 is worth a second look. Relative
  abundances handle the differences automatically; just never compare raw
  counts between samples.

**Genes (RNA-seq):** median ~12.9 million reads per sample; range 5.9–24.0
million. All comfortably deep.

- Advice: fine for DESeq2 as-is, no filtering needed for depth.

## 3. Zeros and sparse features

**Microbiome:** 88% of the table is zero — that is normal for microbiome data
(most species are absent from most people). But of the 220 species:

- **86 species are all-zero** (never seen in anyone) — dead weight.
- **148 species appear in fewer than 5 samples** — too rare to test reliably.

The real signal lives in a handful of species: *Lactobacillus iners* and
*L. crispatus* are in all 93 samples; *Gardnerella*, *Fannyhessea vaginae* and
*Ca. Lachnocurva vaginae* (a BV-associated bacterium) are in ~80–88.

**Genes:** only 3% zeros, no all-zero genes. Very dense by comparison.

- Advice: filter the microbiome table (microViz's `tax_filter` with
  `prev_cut = 0.1`, i.e. present in ≥10% of samples, leaves ~20–30 species)
  before ordination and differential-abundance tests. Don't pre-filter the
  gene table the same way — DESeq2 prefers to see everything.

## 4. Missing values

**Metadata: none.** All 93 rows complete.

**Cytokines: 30 missing values, but from only 2 samples — B018 and B029 —
where all 15 cytokines are missing** (likely a failed assay plate, not random
missingness). Every other sample is complete.

- Advice: drop B018 and B029 from cytokine analyses (e.g.
  `cyt |> filter(!sample_id %in% c("B018","B029"))`). Keep them for microbiome
  and gene analyses — those tables have no missing data.

## 5. Do the metadata columns make sense internally?

- **BV vs Nugent score agree perfectly:** everyone labelled BV-positive has a
  Nugent score of 7+, everyone negative/intermediate is below 7. No labelling
  errors.
- **pH tracks BV the way it should:** BV-positive median pH 5.0 vs 4.4 for
  BV-negative. Biology behaving as expected — a good sign the metadata is real.
- **Cytokines have extreme outliers** (e.g. IL-1β median 12.7 but maximum
  8,039). That is typical of cytokine data; log-transform before any test that
  assumes symmetric distributions.
- **Batch is balanced across arms** (injectable 20/19, pill 14/14, ring 13/13
  across batches B1/B2), so batch won't masquerade as a treatment effect.
- **STI status is uneven across arms** (injectable 19/39 STI-positive vs ring
  17/26). Worth remembering if arm effects look strong — STI could contribute.

## 6. Top-expressed genes sanity check

The five highest-expression genes are **HBB, MUC5B, HBA2, FCGBP, HBA1** —
haemoglobin genes and mucus proteins. For vaginal tissue that is exactly what
you'd expect (blood and mucus), so the gene table looks like human tissue RNA,
not a mislabelled file.

## Overall verdict and advice

| Check | Verdict |
|---|---|
| Sample order matches metadata | ✅ Pass |
| Sequencing depth | ✅ Good (watch B006 for microbiome) |
| Missing data | ⚠️ Cytokines missing for B018, B029 only |
| Metadata consistency | ✅ Pass (BV, Nugent, pH all agree) |
| Feature sparsity | ⚠️ Filter rare microbiome species before testing |
| Batch balance | ✅ Pass |
| Confounders | ⚠️ STI status uneven across arms |

**My advice in one line:** the dataset is in good shape — the only three things
you *must* act on are (1) drop B018 and B029 from cytokine work, (2) filter
rare microbiome species before ordination/differential abundance, and (3) keep
STI status in mind as a possible confounder when comparing arms.

## Choices made

- Ran the QC fresh from the raw files with an R script rather than copying
  numbers from `01-qc.qmd`, so the figures here reflect the files as they are
  now. Alternative: reuse the rendered notebook's numbers.
- Reported thresholds by eye (e.g. "present in <5 samples", "pH < 4.5") rather
  than by formal rules, because this is a description. Alternative: pre-register
  filtering thresholds before testing.
- Did not test anything statistically — QC here only describes the data.
  Alternative: formal batch-effect or outlier tests.

## How to check this yourself

```r
source(here::here("R/count_tables.R"))
d <- read_counts("group_b")

table(d$metadata$arm)                 # 39 / 28 / 26
identical(colnames(d$genes), d$metadata$sample_id)  # TRUE
sort(colSums(d$species))[1]           # 5247  (B006, shallowest)
sum(rowSums(d$species) == 0)          # 86 all-zero species
```

And for the cytokines:

```r
cyt <- read_csv(here::here("data/2-workshop2/group_b_contraception/06_cytokines.csv"))
which(rowSums(is.na(cyt)) > 0)        # rows for B018 and B029
```
