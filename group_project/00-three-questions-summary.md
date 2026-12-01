# The three questions — questions, methods and results in one place

Three analyses of the group B contraception dataset (93 people; pill 28,
injectable 39, ring 26; one sample each). Each section restates the question,
explains the method briefly, gives the results, and points to the full notebook.
All numbers were computed from the data files. **This version replaces an
earlier one whose Question 2 and Question 3 conclusions were overstated; the
corrections are listed at the end.**

**Where everything lives:**

| Item | Path |
|---|---|
| Dataset description | `group_project/dataset-description-group-b.md` |
| Quality control | `group_project/qc-group-b/QC-group-b.md` |
| Question 1 (notebook + figures + tables) | `group_project/q1-community-composition/01-community-composition.html` |
| Question 2 | `group_project/q2-ring-vs-systemic-genes/01-ring-vs-systemic-genes.html` |
| Question 3 | `group_project/q3-community-type-vs-method/01-community-type-vs-method.html` |
| Slide deck | `group_project/slides/three-questions.pptx` |

---

## Question 1 — Do the three contraceptive methods differ in community composition?

**In plain words:** do pill, injectable and ring users carry different vaginal
bacterial *communities* — the whole collection of species and their
proportions, not one species at a time?

**The method.** An **ordination** squeezes the species table into a 2-D map
where more similar communities sit closer together. Similarity is the
**Bray–Curtis distance** (the share of the community two samples do not share);
the map is drawn by **PCoA**. As a compositional check we also used
**Aitchison** (CLR + Euclidean) and as a presence/absence check **Jaccard**.
The test is **PERMANOVA**: how often would shuffled labels give groups this
different (p), and how much variation does the grouping explain (R²)?

**The results:**

| Analysis | R² | p |
|---|---|---|
| Bray–Curtis, 3 arms (primary) | 3.3% | 0.110 |
| Bray–Curtis + STI adjustment | 3.3% | 0.112 |
| Aitchison (CLR) | 2.9% | 0.139 |
| Jaccard (presence/absence) | 2.7% | 0.182 |
| Without the shallow sample B006 | 3.4% | 0.096 |
| Ring vs pill + injectable | 0.6% | 0.819 |

Bootstrap 95% CI for the arm R²: **2.7–9.3%**. Dispersion does not differ
between arms, no pairwise comparison survives Holm correction, and sequencing
depth is unrelated to arm (Kruskal–Wallis p = 0.53).

**Answer: no.** The three methods do not show convincingly different
communities. Because the p-value sits near the line, this is "no evidence of an
effect", not "evidence of no effect" — the effect could be as large as 9% of
variation and still be undetectable at n = 93.

---

## Question 2 — Does the ring differ from the systemic methods in host gene expression?

**In plain words:** the ring delivers hormone locally; the pill and injectable
systemically. Does ring use show up in which of the person's genes are switched
on in their tissue?

**The method.** **DESeq2** on raw counts, ring (n = 26) vs systemic (n = 67),
design `~ batch + group`, with **apeglm-shrunken** effect sizes (shrinkage
corrects fold changes that are inflated simply because a gene has few counts).
Group defined from metadata only, tested on the gene table.

**The results:**

| Analysis | Genes at FDR<0.05 |
|---|---|
| `~ batch + group` (primary) | **165** |
| `~ batch + STI + group` | 70 |
| `~ batch + BV + STI + group` | 66 |
| `~ group` (no batch adjustment) | 235 |
| ring vs pill / ring vs injectable / pill vs injectable | 60 / 162 / 4 |

**What kind of change** (Hallmark enrichment, fgsea): cell-cycle programmes
rank highest (E2F NES 3.38, G2M 3.30), immune programmes are also up (TNFα/NF-κB
3.06, interferon-γ 2.22, inflammatory response 2.15), and structural/epithelial
genes appear in the top hits (KRT1, LORICRIN, RPTN).

**Effect sizes** are modest: the top gene BPIFA1 is 9–36× higher depending on
estimator and samples; the median hit moves about 1.6×.

**Answer: yes, modestly.** Ring users differ in host gene expression, and the
signal is robust to dropping single samples and consistent against both systemic
methods. But two caveats limit it: the effect is **not the same in both
sequencing batches** (310 genes show a batch × group interaction), and route is
confounded with hormone class (ring = etonogestrel/EE; injectable = typically
DMPA), which this dataset cannot separate.

---

## Question 3 — Does community type explain more than the method does?

**In plain words:** instead of comparing methods, group people by the *type* of
bacterial community they carry, test gene expression between types, and ask
which grouping explains more.

**The method.** People clustered into types by **PAM** on Bray–Curtis distances
(k = 2 chosen deliberately over the better-scoring k = 3, so that type and
method are both two-level and comparable). Type derived from the microbe table,
tested on the gene table. The head-to-head is judged four ways, including two
that do not depend on any significance threshold.

**The types:** *crispatus* (n = 26; 76% *L. crispatus*, 1 BV-positive) and
**mixed/other** (n = 67; 2% *L. crispatus*, 38 BV-positive, but 22 members are
still >50% *Lactobacillus* — which is why "diverse" was the wrong name).

| Measure | Community type | Method | What it means |
|---|---|---|---|
| DESeq2 genes (FDR<0.05) | 535 | 165 | type looks 3× stronger |
| **Confirmed by a batch-stratified rank test** | **0 of 535** | **15 of 165** | the type list does not replicate |
| Median per-gene R² | 0.007 | 0.007 | tied |
| Genes with R² > 0.10 | 92 | 113 | method slightly higher |
| PERMANOVA R² | 1.8% | 1.8% | tied |
| Continuous *L. crispatus* share instead of clusters | 0 genes | — | result depends on the cut-point |

**Answer: no.** The data do not show that community type explains more than the
method. The apparent 3× advantage is a property of the grouping and of counting
significance, not of the biology.

---

## The storyline across all three

1. The **bacterial community** is not visibly shaped by the contraceptive
   method (Q1: 3.3% of variation, p ≈ 0.11, stable across six choices).
2. The **host tissue** does respond to the method, modestly (Q2: 165 genes,
   cell-cycle and immune programmes up in ring users).
3. The **microbiome grouping** that looks strongest (Q3: 535 genes) does not
   survive an independent test or a continuous measure — so it is not evidence
   that community type dominates.

One-sentence version for a slide:

> "Contraceptive method leaves the vaginal bacterial community essentially
> unchanged (R² 3.3%, p ≈ 0.11) but is associated with a modest host
> gene-expression difference (165 genes); a community-type grouping produces
> more DESeq2 hits, but those do not replicate and account for the same share
> of variation."

**Universal caveat:** one visit per person — everything here is association,
never causation.

---

## What changed from the first version

| Issue | Was | Now |
|---|---|---|
| Q3 "adding BV collapses the type signal" | 20 genes | 180 — `results()` returns the **last** term by default, so 20 was BV's own effect |
| Q3 conclusion | "type explains 3× more" | **No evidence**; gene counts are not comparable, and the type list fails replication |
| Q3 type label | "diverse" | "mixed/other" (38 of 67 BV-positive, 22 still Lactobacillus-dominant) |
| Q1 species kept | "22" | 62 |
| Q1 BV adjustment | adjusted for BV, "BV explains 22%" as a finding | removed as circular; replaced with a bootstrap CI |
| Q2 biological reading | "innate-immune dominated" | tested with fgsea; cell-cycle ranks highest, immune also up |
| Q2 headline fold change | "40×" | 9–36× (shrunken, and robust to removing samples) |
| Q2 missing check | none | batch × group interaction (310 genes) |
| Q2 "68% ellipses" | wrong | 95% (and the old figure had no ellipses at all) |
| All figures | 192 dpi | 300 dpi, exported to PNG |
| My claim that DESeq2 was miscalibrated | "up to 51 false positives" | **my error** — labels were shuffled without respecting batch; stratified shuffling gives 0 |

## Choices made (summary)

- Bray–Curtis primary through the microbiome work, with Aitchison and Jaccard
  as sensitivity checks — not UniFrac.
- Species present in ≥10% of samples kept (62 of 220) — not all species.
- DESeq2 on raw counts with the batch always in the design; shrunken effect
  sizes — not limma-voom, not raw MLE fold changes.
- STI as a sensitivity model, not the primary, because it may lie on the causal
  path; the adjusted number is reported as the conservative floor.
- k = 2 community types deliberately, over the better-scoring k = 3, for
  comparability with the two-level method grouping.
- Four measures of explanatory power, including two threshold-free ones —
  not gene counts alone.
- Where two explanations are entangled (type vs BV, route vs hormone class),
  the entanglement is reported rather than resolved by assumption.

## How to check this yourself

```r
source(here::here("R/count_tables.R"))
d <- read_counts("group_b")
table(d$metadata$arm)                                  # 39 / 28 / 26
sum(rowSums(as_counts("group_b", "microbiome")@otu_table@.Data) == 0)   # 86 all-zero species
```

The three numbers that would catch an error:

1. **Q1** arm R² must stay ~3.3% (p 0.09–0.13 across seeds).
2. **Q2** must give exactly 165 genes, and `BPIFA1` must be positive.
3. **Q3** must give 535 DESeq2 hits but **0** rank-test confirmations, and
   `results()` without `name=` returns the last term — check `resultsNames()`.
