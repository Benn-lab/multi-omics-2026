# Dataset description — group_b_contraception

A plain-language tour of the `data/2-workshop2/group_b_contraception/` dataset.
It is the simplest of the three: **93 people, one sample each** (no repeat
visits), all in one folder.

## The people (`01_metadata.csv`)

One row per participant, 93 rows. This is the "sample table" — who they are and
which group they're in.

**The three study arms** (contraceptive method):

| Arm | Participants |
|---|---|
| Injectable (e.g. the shot) | 39 |
| Pill (oral contraceptive) | 28 |
| Ring (vaginal ring) | 26 |

**What each column means:**

- `sample_id` — the lab label for that person's sample (B001…). Every other
  file uses these to line up with the metadata.
- `participant_id` — who the person is (here it's identical to sample_id,
  since one sample per person).
- `arm` — which contraceptive method they use (the groups to compare).
- `bv` — bacterial vaginosis status: negative (51), positive (39),
  intermediate (3). A clinical diagnosis.
- `nugent` — Nugent score (0–10), a microscope-based score for BV;
  higher = more BV-like.
- `ph` — vaginal pH. Healthy is usually below ~4.5; BV tends to raise it.
- `any_sti` — 48 had any sexually transmitted infection (1), 45 did not (0).
- `rnaseq_batch` — which lab batch the gene sequencing ran in (B1: 47,
  B2: 46). Batch effects are worth keeping in mind.

## The microbes (`02` + `03`)

- `02_microbiome_counts.csv` — **220 bacterial species × 93 samples**. Each
  number is how many DNA sequencing reads matched that species in that sample
  (raw counts, not percentages).
- `03_microbiome_taxonomy.csv` — the "address book" for those 220 species:
  which phylum, family, genus each belongs to. microViz uses this to colour
  plots by taxonomy.

## The host genes (`04` + `05`)

- `04_rnaseq_counts.csv.gz` — **14,226 human genes × 93 samples**. Each number
  is how many RNA reads came from that gene — a rough measure of how active
  that gene is in that person's tissue. This file is compressed (`.gz`), so
  load it through the helper, not by hand.
- `05_gene_annotation.csv` — the "address book" for the genes: Ensembl ID (the
  official code, e.g. ENSG00000188976), short symbol (NOC2L), full name, and
  whether it's protein-coding.

## The immune signals (`06_cytokines.csv`)

One row per sample, **15 cytokines** (signalling molecules like IL-6 and TNF-α
that indicate inflammation). Values are concentrations — mostly small numbers
because many are near the detection limit.

## How it all fits together

Every file is keyed on `sample_id` / taxon / gene ID, so the helper in
`R/count_tables.R` stitches them into one object:

```r
source(here::here("R/count_tables.R"))
d <- read_counts("group_b")
d$metadata   # 93 rows
d$species    # 220 x 93
d$genes      # 14,226 x 93
```

The typical question here: **does the vaginal microbiome or the host gene
expression differ between pill, injectable and ring users?** A nice setup for
that is defining the groups from the metadata and testing the count tables —
never the other way round.

## Choices made

- Presented this as a plain Markdown file, not a rendered Quarto document —
  it is reference text, not an analysis. Alternative: a `.qmd` rendered to
  HTML like the other group-project documents.
- Described arm sizes, BV status, STI and batch counts directly from the
  metadata file rather than computing them in code. Alternative: code chunks
  that print `table()` output, which would guard against the file changing.
