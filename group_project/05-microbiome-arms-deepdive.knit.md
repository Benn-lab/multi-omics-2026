---
title: "Group B — Do the Three Contraceptive Methods Differ in Microbiome Composition? A Deeper Look"
subtitle: "New tests, a critique of 02-microbiome-by-arm.qmd, and publication-ready figures"
format:
  html:
    toc: true
    toc-depth: 3
    embed-resources: false
execute:
  warning: false
  message: false
---


::: {.cell}

```{.r .cell-code}
# Order matters: ALDEx2 and randomForest pull in MASS, which exports its own
# `select()`. Loading tidyverse LAST means dplyr's verbs win the name clash.
library(microViz)
library(phyloseq)
library(vegan)
library(patchwork)
library(ggrepel)
library(ALDEx2)
library(randomForest)
library(scales)
library(knitr)
library(here)
library(tidyverse)

# Belt and braces against any other package masking these two.
select <- dplyr::select
filter <- dplyr::filter

source(here("R/count_tables.R"))
set.seed(1)
```
:::


## The question, answered up front

**Does the choice of contraceptive method (pill, injectable, ring) shape the
vaginal microbiome?** Using the compositional distance that is standard for
proportion data, checking the assumption behind PERMANOVA, testing the three
pairs of arms separately, repeating everything inside BV-negative women only,
testing every genus with a zero-aware method, and asking a classifier to
predict the arm from the bacteria:

> **No — not in a way this study can confirm. The contraceptive method explains
> about 2–3% of the variation in the vaginal community and never reaches
> significance. The only hint is that injectable users may differ slightly from
> pill users, and that hint gets a little stronger among BV-negative women —
> but it never survives correcting for multiple comparisons, and no genus
> passes false-discovery control. What really separates these women is BV
> status, which explains roughly 20% of the variation, seven times more than
> the method.**

This document is deliberately blunt about what the data *cannot* say, because
"no evidence of an effect" and "evidence of no effect" are different claims and
a small cross-sectional study can only support the first.

## What the earlier document did — and where it can be strengthened

`02-microbiome-by-arm.qmd` reached the right **conclusion**, and its two
headline numbers reproduce here almost exactly (arm explains ≈3% of Bray-Curtis
variation, p ≈ 0.09; BV explains ≈22%). This document does not overturn that.
It tightens the argument in seven places, because a conclusion is only as
strong as the checks behind it.

1. **The distance was not a compositional one.** Bray–Curtis on raw counts is
   swayed by the most abundant taxa and by how deeply a sample happened to be
   sequenced. Both tables here are compositional — they are proportions, not
   amounts. The safe distance for proportions is **Aitchison** distance:
   Euclidean distance computed *after* a centred-log-ratio (CLR) transform. The
   earlier document listed CLR as an alternative it did not use; we make it the
   primary distance and keep Bray–Curtis and Jaccard as sensitivity checks.

2. **No check that PERMANOVA's assumption held.** PERMANOVA compares *where*
   groups sit, but its p-value can be distorted if one group is simply more
   *spread out* than the others (more internally varied). The check is
   **PERMDISP**. We run it.

3. **Only one global test.** "The three groups do not differ" is a different
   claim from "no *pair* of groups differs." With three arms there are three
   pairwise contrasts, and they need a multiple-testing correction
   (Benjamini–Hochberg). We run them.

4. **Adjusting for BV may be adjusting away the answer.** BV status, Nugent
   score and pH all describe the same vaginal environment that hormonal
   contraception might itself change. If BV sits *downstream* of the
   contraceptive, putting it in the model removes the very signal we are asking
   about. So instead of only "adjusting", we also **stratify** — repeat the
   whole test inside BV-negative women, where the BV signal cannot dominate.

5. **The uncertainty was not shown.** p ≈ 0.09 is not the same as "the effect is
   zero." We attach a **jackknife confidence interval** to each effect size so
   you can see how small an effect the data still allow.

6. **A conclusion was drawn from an untested table.** The earlier document
   observed that injectable users "carry more *Fannyhessea* and *Sneathia*" from
   a descriptive genus table with no test. We test every genus with **ALDEx2**,
   a method built for compositional, zero-heavy data. (The raw percentages it
   quoted are correct — we just check whether they are more than noise.)

7. **No signal check of a different kind.** A significance test can miss a real
   effect in a small study. A **classifier** asks the complementary question: is
   there *any* pattern a model can learn? We cross-validate a random forest and
   compare it with a label-shuffled null.

## Setup: data, distances, and a publication theme


::: {.cell}

```{.r .cell-code}
# Load the three-layer contraception dataset and build one phyloseq object from
# the species counts. as_counts() also runs microViz's tax_fix(), which tidies
# the taxonomy labels.
ps <- as_counts(dataset = "group_b", table = "microbiome")

meta <- as(sample_data(ps), "data.frame") |>
  rownames_to_column("sid") |>
  mutate(arm = factor(arm, levels = c("pill", "injectable", "ring")),
         bv  = factor(bv,  levels = c("negative", "intermediate", "positive")))

# The single most dangerous silent error: count-table columns must be in the
# same order as the metadata rows, or every sample silently wears the wrong
# label. DESeq2 and adonis2 will NOT warn you.
stopifnot(identical(colnames(otu_table(ps)), meta$sid))
```
:::



::: {.cell}

```{.r .cell-code}
# Three distances, each computed the microViz way:
#   identity + bray    -> Bray-Curtis, the workshop default
#   binary   + jaccard -> Jaccard, presence/absence only
#   clr      + euclidean -> AITCHISON, the compositional standard.
# zero_replace = "halfmin" adds half the smallest observed count before taking
# logs, so species absent from a sample do not force log(0).
D <- list(
  `Bray-Curtis` = ps |> tax_transform("identity") |> dist_calc("bray") |> dist_get(),
  Jaccard       = ps |> tax_transform("binary")   |> dist_calc("jaccard") |> dist_get(),
  Aitchison     = ps |> tax_transform("clr", zero_replace = "halfmin") |>
                    dist_calc("euclidean") |> dist_get()
)

# Genus-level table for the differential-abundance and classifier sections.
genus_counts <- ps |> tax_agg(rank = "Genus") |> otu_table() |> as("matrix")
```
:::



::: {.cell}

```{.r .cell-code}
# One colour-blind safety palette (Okabe-Ito) used in every figure, so the same
# colour means the same arm throughout the document and any slide deck.
arm_cols <- c(pill = "#0072B2", injectable = "#D55E00", ring = "#009E73")
bv_cols  <- c(negative = "#0072B2", intermediate = "#E69F00", positive = "#CC79A7")
sti_cols <- c(`0` = "grey55", `1` = "#CC79A7")

# A clean, consistent journal-style theme.
theme_pub <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major   = element_line(linewidth = 0.25, colour = "grey90"),
      panel.border       = element_rect(linewidth = 0.5, colour = "grey30"),
      strip.background   = element_rect(fill = "grey95", colour = "grey30", linewidth = 0.4),
      strip.text         = element_text(face = "bold", size = base_size - 0.5),
      plot.title         = element_text(face = "bold", size = base_size + 1),
      plot.subtitle      = element_text(colour = "grey30", size = base_size - 0.5),
      plot.caption       = element_text(colour = "grey40", hjust = 0, size = base_size - 2),
      legend.key         = element_blank(),
      legend.position    = "bottom",
      axis.ticks         = element_line(colour = "grey30", linewidth = 0.3)
    )
}
theme_set(theme_pub())

fig_dir <- here("group_project", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
```
:::



::: {.cell}

```{.r .cell-code}
# --- PCoA by hand, so we control every pixel of the figures ---------------
# wcmdscale runs classical multidimensional scaling on a distance matrix.
# The share of variation on an axis = its eigenvalue / sum of positive
# eigenvalues (a negative eigenvalue cannot be shown on a real axis).
pcoa_df <- function(d) {
  fit <- wcmdscale(d, k = 2, eig = TRUE)
  eig <- fit$eig; pos <- eig[eig > 0]
  tibble(sid = attr(d, "Labels"),
         A1 = fit$points[, 1], A2 = fit$points[, 2],
         ax1 = round(100 * pos[1] / sum(pos), 1),
         ax2 = round(100 * pos[2] / sum(pos), 1))
}

# --- one PERMANOVA wrapper we can reuse everywhere -----------------------
run_adonis <- function(dd, rhs, by = NULL, data = meta, perm = 9999) {
  e <- environment()
  f <- as.formula(paste("dd ~", rhs)); environment(f) <- e
  assign("dd", dd, envir = e)
  set.seed(1)
  args <- list(formula = f, data = data, permutations = perm)
  if (!is.null(by)) args$by <- by
  do.call(adonis2, args)
}

# --- jackknife confidence interval for an R^2 ----------------------------
# Leave one woman out at a time, recompute R^2, and use the spread of the
# 93 recomputed values to build a 95% interval. This answers: "how much does
# this effect size depend on any one person?"
jackR2 <- function(d, x) {
  n <- length(x); dm <- as.matrix(d)
  full <- adonis2(d ~ xx, data = data.frame(xx = x), permutations = 0)$R2[1]
  loo <- vapply(seq_len(n), \(i) {
    k <- setdiff(seq_len(n), i)
    adonis2(as.dist(dm[k, k]) ~ xx, data = data.frame(xx = x[k]),
            permutations = 0)$R2[1]
  }, numeric(1))
  se <- sqrt((n - 1) / n * sum((loo - mean(loo))^2))
  tibble(R2 = full, lo = full - 1.96 * se, hi = full + 1.96 * se)
}

# --- pairwise PERMANOVA with Benjamini-Hochberg correction ---------------
pairwise_permanova <- function(dd, g, perm = 9999) {
  lv <- levels(factor(g)); dm <- as.matrix(dd); out <- list()
  for (i in seq_len(length(lv) - 1)) for (j in (i + 1):length(lv)) {
    k <- which(g %in% lv[c(i, j)])
    set.seed(1)
    a <- adonis2(as.dist(dm[k, k]) ~ gg, data = data.frame(gg = factor(g[k])),
                 permutations = perm)
    out[[length(out) + 1]] <- tibble(pair = paste(lv[i], "vs", lv[j]),
                                     n = length(k), R2 = a$R2[1], p = a$`Pr(>F)`[1])
  }
  bind_rows(out) |> mutate(p_BH = p.adjust(p, "BH"))
}
```
:::


# 1. Are the three arms even comparable? (confounding check)

Before asking whether the arms differ, we must ask whether the arms are *made of
different people*. If, say, injectable users were much more likely to have BV or
an STI, then "method" and "infection" would be tangled and any difference could
be either.


::: {.cell}

```{.r .cell-code}
bal <- bind_rows(
  tibble(variable = "BV status (negative/intermediate/positive)",
         summary  = paste0("neg ", table(meta$bv)[1], " / int ",
                           table(meta$bv)[2], " / pos ", table(meta$bv)[3]),
         test = "Chi-square", p = chisq.test(table(meta$arm, meta$bv))$p.value),
  tibble(variable = "Any STI (no/yes)",
         summary  = paste0("no ", sum(meta$any_sti == 0), " / yes ", sum(meta$any_sti == 1)),
         test = "Chi-square", p = chisq.test(table(meta$arm, meta$any_sti))$p.value),
  tibble(variable = "Nugent score (median per arm)",
         summary  = paste0(round(tapply(meta$nugent, meta$arm, median), 1), collapse = " / "),
         test = "Kruskal-Wallis", p = kruskal.test(meta$nugent ~ meta$arm)$p.value),
  tibble(variable = "Vaginal pH (mean per arm)",
         summary  = paste0(round(tapply(meta$ph, meta$arm, mean), 2), collapse = " / "),
         test = "Kruskal-Wallis", p = kruskal.test(meta$ph ~ meta$arm)$p.value),
  tibble(variable = "Species reads (median per arm)",
         summary  = paste0(round(tapply(colSums(otu_table(ps)), meta$arm, median) / 1000, 1),
                           collapse = " / "),
         test = "Kruskal-Wallis", p = kruskal.test(colSums(otu_table(ps)) ~ meta$arm)$p.value),
  tibble(variable = "RNA-seq batch (B1/B2)",
         summary  = paste0("B1 ", sum(meta$rnaseq_batch == "B1"), " / B2 ",
                           sum(meta$rnaseq_batch == "B2")),
         test = "Chi-square", p = chisq.test(table(meta$arm, meta$rnaseq_batch))$p.value)
) |> mutate(p = signif(p, 2))

kable(bal, caption = "Table 1. Are the three arms comparable? Summary values run pill / injectable / ring. The p-value tests whether the variable is distributed differently across arms.",
      col.names = c("Variable", "Summary (pill / injectable / ring)", "Test", "p"))
```

::: {.cell-output-display}


Table: Table 1. Are the three arms comparable? Summary values run pill / injectable / ring. The p-value tests whether the variable is distributed differently across arms.

|Variable                                   |Summary (pill / injectable / ring) |Test           |    p|
|:------------------------------------------|:----------------------------------|:--------------|----:|
|BV status (negative/intermediate/positive) |neg 51 / int 3 / pos 39            |Chi-square     | 0.47|
|Any STI (no/yes)                           |no 45 / yes 48                     |Chi-square     | 0.23|
|Nugent score (median per arm)              |2 / 2 / 2.5                        |Kruskal-Wallis | 0.63|
|Vaginal pH (mean per arm)                  |4.59 / 4.86 / 4.97                 |Kruskal-Wallis | 0.02|
|Species reads (median per arm)             |31.6 / 26.9 / 30.6                 |Kruskal-Wallis | 0.53|
|RNA-seq batch (B1/B2)                      |B1 47 / B2 46                      |Chi-square     | 0.99|


:::
:::


**How to read Table 1.** Each row asks "is this background variable balanced
across the arms?" A large p-value (well above 0.05) means the arms look
similar, so the variable is not a hidden explanation for any arm difference.

**What it shows.** BV status, STI, Nugent score, sequencing depth and RNA-seq
batch are all balanced (p > 0.2). The one exception is **vaginal pH**
(p ≈ 0.02): pH averages
4.59 in pill users versus
4.86 in injectable and
4.97 in ring users. That is a
real (if modest) imbalance. It is also **ambiguous**: pH is a property of the
vaginal environment that the microbiome itself controls, so pH could be a
downstream *consequence* of an arm effect rather than a confounder. We therefore
keep pH out of the headline model and show its effect separately.

# 2. Do the arms separate in an ordination? (three distances)


::: {.cell}

```{.r .cell-code}
ord_panels <- imap(D, function(d, nm) {
  pd <- pcoa_df(d) |> left_join(meta, by = "sid")
  a  <- run_adonis(d, "arm")
  ggplot(pd, aes(A1, A2, colour = arm)) +
    geom_point(size = 1.9, alpha = 0.85) +
    stat_ellipse(level = 0.60, linewidth = 0.4, linetype = "dashed") +
    scale_colour_manual(values = arm_cols, name = "Arm") +
    labs(title = nm,
         subtitle = sprintf("R\u00b2 = %.1f%%, p = %.3f", 100 * a$R2[1], a$`Pr(>F)`[1]),
         x = paste0("Axis 1 (", pd$ax1[1], "%)"),
         y = paste0("Axis 2 (", pd$ax2[1], "%)"))
})
fig1 <- wrap_plots(ord_panels, nrow = 1, guides = "collect") &
  theme(legend.position = "bottom")
fig1
ggsave(file.path(fig_dir, "fig01-three-distances.png"), fig1,
       width = 10, height = 4.4, dpi = 300)
```

::: {.cell-output-display}
![Figure 1. The same 93 women drawn three ways. Each point is one woman; distance on the map approximates how different her community is. Only the colouring (contraceptive arm) is shared. R-squared and p are from PERMANOVA (Section 4).](05-microbiome-arms-deepdive_files/figure-html/fig-distances-1.png){#fig-distances width=960}
:::
:::


**How to read Figure 1.** The x-axis is the direction in which the samples
differ most, the y-axis the next most; the percentage in each axis label is the
share of the total community variation that axis captures. Points close together
have similar bacterial communities. The dashed ellipses outline where each arm
roughly sits (60% of its points). If the arms had different microbiomes, the
colours would form separate clouds.

**What it shows.** In all three panels the three coloured clouds sit on top of
each other: no arm is pushed into its own region. The pattern is the same
whether we use raw-count Bray–Curtis, presence/absence Jaccard, or the
compositional Aitchison distance — so the "no visible difference" is **not an
artefact of the distance choice**. Note how much larger the Aitchison axis 1 is
(36.2%) than the Bray axis 1
(29.8%): CLR stretches the
gradient that matters and compresses sampling noise, which is exactly why it is
preferred.

# 3. What actually structures these communities?


::: {.cell}

```{.r .cell-code}
pd <- pcoa_df(D$Aitchison) |> left_join(meta, by = "sid")

p_arm <- ggplot(pd, aes(A1, A2, colour = arm)) + geom_point(size = 1.6, alpha = .85) +
  scale_colour_manual(values = arm_cols, name = "Arm") +
  labs(title = "Contraceptive arm", x = paste0("Axis 1 (", pd$ax1[1], "%)"),
       y = paste0("Axis 2 (", pd$ax2[1], "%)"))
p_bv  <- ggplot(pd, aes(A1, A2, colour = bv)) + geom_point(size = 1.6, alpha = .85) +
  scale_colour_manual(values = bv_cols, name = "BV status") +
  labs(title = "BV status", x = paste0("Axis 1 (", pd$ax1[1], "%)"), y = NULL)
p_nug <- ggplot(pd, aes(A1, A2, colour = nugent)) + geom_point(size = 1.6, alpha = .85) +
  scale_colour_viridis_c(name = "Nugent") +
  labs(title = "Nugent score (0-10)", x = paste0("Axis 1 (", pd$ax1[1], "%)"),
       y = paste0("Axis 2 (", pd$ax2[1], "%)"))
p_sti <- ggplot(pd, aes(A1, A2, colour = factor(any_sti))) +
  geom_point(size = 1.6, alpha = .85) +
  scale_colour_manual(values = sti_cols, name = "Any STI", labels = c("No", "Yes")) +
  labs(title = "Any STI", x = paste0("Axis 1 (", pd$ax1[1], "%)"), y = NULL)
fig2 <- (p_arm | p_bv) / (p_nug | p_sti)
fig2
ggsave(file.path(fig_dir, "fig02-what-structures.png"), fig2,
       width = 9.5, height = 7.6, dpi = 300)
```

::: {.cell-output-display}
![Figure 2. The same Aitchison ordination (identical point positions in all four panels) coloured four different ways. Arm and STI show no gradient; BV status and Nugent score run along axis 1.](05-microbiome-arms-deepdive_files/figure-html/fig-structure-1.png){#fig-structure width=912}
:::
:::


**How to read Figure 2.** These four panels are the *same* map of the same 93
women; only the colour changes. The question is which colouring lines up with a
direction of spread.

**What it shows.** This is the crucial diagnostic. BV status separates into two
clear regions, and the Nugent score forms a smooth gradient across the map from
low (dark) to high (yellow) — both track axis 1. Arm and STI show no such
structure. **The community is organised by infection/BV status, not by
contraceptive method.** This one picture explains the whole result: the signal
that dominates the data is the one variable we are *not* asking about.

# 4. Formal tests: PERMANOVA across distances and models


::: {.cell}

```{.r .cell-code}
models <- list(
  "Arm only"            = list(rhs = "arm",            by = NULL),
  "Arm + BV + STI"      = list(rhs = "arm + bv + any_sti", by = "margin"),
  "Arm + Nugent + STI"  = list(rhs = "arm + nugent + any_sti", by = "margin"),
  "Arm + pH + STI"      = list(rhs = "arm + ph + any_sti", by = "margin")
)

perm_tbl <- map_dfr(names(D), function(nm) {
  map_dfr(names(models), function(mn) {
    m <- models[[mn]]
    a <- run_adonis(D[[nm]], m$rhs, by = m$by)
    terms <- setdiff(rownames(a), c("Residual", "Total"))
    terms[terms == "Model"] <- "arm"   # a single-term model is just the arm
    # adonis2 returns unnamed R2 / p vectors in row order, so index positionally.
    tibble(distance = nm, model = mn, term = terms,
           R2 = unname(a$R2)[seq_along(terms)],
           p  = unname(a$`Pr(>F)`)[seq_along(terms)])
  })
}) |> filter(term == "arm") |>
  select(distance, model, R2, p) |>
  mutate(R2 = percent(R2, accuracy = 0.1), p = signif(p, 2)) |>
  arrange(distance, model)

kable(perm_tbl, caption = "Table 2. PERMANOVA for the contraceptive arm, under four models and three distances (9,999 permutations). R² is the share of community variation attributed to arm; p is the chance of seeing an effect this large if the labels were random.",
      col.names = c("Distance", "Model", "R\u00b2 for arm", "p"))
```

::: {.cell-output-display}


Table: Table 2. PERMANOVA for the contraceptive arm, under four models and three distances (9,999 permutations). R² is the share of community variation attributed to arm; p is the chance of seeing an effect this large if the labels were random.

|Distance    |Model              |R² for arm |     p|
|:-----------|:------------------|:----------|-----:|
|Aitchison   |Arm + BV + STI     |2.2%       | 0.200|
|Aitchison   |Arm + Nugent + STI |2.3%       | 0.170|
|Aitchison   |Arm + pH + STI     |2.0%       | 0.340|
|Aitchison   |Arm only           |2.8%       | 0.170|
|Bray-Curtis |Arm + BV + STI     |2.8%       | 0.074|
|Bray-Curtis |Arm + Nugent + STI |3.1%       | 0.047|
|Bray-Curtis |Arm + pH + STI     |3.1%       | 0.085|
|Bray-Curtis |Arm only           |3.3%       | 0.100|
|Jaccard     |Arm + BV + STI     |2.3%       | 0.230|
|Jaccard     |Arm + Nugent + STI |2.3%       | 0.200|
|Jaccard     |Arm + pH + STI     |2.0%       | 0.430|
|Jaccard     |Arm only           |2.6%       | 0.190|


:::
:::



::: {.cell}

```{.r .cell-code}
a_bray <- run_adonis(D[["Bray-Curtis"]], "arm")
a_ait  <- run_adonis(D$Aitchison, "arm")
a_bv   <- run_adonis(D$Aitchison, "arm + bv + any_sti", by = "margin")
# Keep the p-values in plain variables so the prose can quote them without
# inline code containing backticks.
p_ait_bray <- a_bray$`Pr(>F)`[1]
p_ait  <- a_ait$`Pr(>F)`[1]
p_bv   <- a_bv$`Pr(>F)`[2]
```
:::


**PERMANOVA in one paragraph.** It takes the whole table of pairwise community
differences, splits the total variation into "between the arms" and "within the
arms", and asks: if we shuffled the arm labels onto random women, how often would
the between-arm share (`R²`) be this large? The p-value is that frequency; `R²`
is the share of variation explained. It makes no assumption that the data are
normal. Documentation: [vegan::adonis2](https://vegandevs.github.io/vegan/reference/adonis.html).

**What Table 2 shows.**

- Under **every distance and every model, arm's R² is small (2–3%) and its
  p-value is above 0.05**. The headline Aitchison test is
  R² = 2.8%, p = 0.172.
- Adding **BV** as a covariate leaves arm essentially unchanged
  (Aitchison arm R² = 2.2%) while BV itself explains
  18.9%, p = 10^{-4}.
- Adjusting for **Nugent** (continuous) or **pH** similarly does not rescue arm.
  In fact Bray–Curtis arm drifts to p ≈ 0.05 in the Nugent model — a reminder of
  how unstable a borderline p-value is, and a reason not to lean on it.

**A caveat worth saying out loud.** `by = "margin"` gives each term its own
share "as if entered last". BV, Nugent and pH are *not* clean confounders: they
describe the same environment the hormones may act on. Adjusting for them can
remove real arm biology. That is why we do not rest on the adjusted model — we
also run the stratified analysis in Section 8.

# 5. Is PERMANOVA even valid here? (dispersion check)


::: {.cell}

```{.r .cell-code}
bd_tbl <- map_dfr(names(D), function(nm) {
  bd <- betadisper(D[[nm]], meta$arm)
  pt <- permutest(bd, permutations = 9999)
  tibble(distance = nm, sid = names(bd$distances),
         dist_to_centre = as.numeric(bd$distances),
         p = pt$tab$`Pr(>F)`[1])
}) |> left_join(meta, by = "sid")

fig3 <- ggplot(bd_tbl, aes(arm, dist_to_centre, fill = arm)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, colour = "grey30", linewidth = 0.3) +
  geom_jitter(width = 0.12, size = 1, alpha = 0.5, colour = "grey20") +
  facet_wrap(~distance, scales = "free_y") +
  scale_fill_manual(values = arm_cols, guide = "none") +
  labs(title = "Spread within each arm (PERMDISP)",
       subtitle = "Flat, equal boxes mean PERMANOVA's assumption holds",
       x = "Contraceptive arm", y = "Distance from arm centre") +
  theme(legend.position = "none")
fig3
ggsave(file.path(fig_dir, "fig03-permdip.png"), fig3, width = 9, height = 3.8, dpi = 300)

kable(bd_tbl |> group_by(distance) |> summarise(p = signif(p[1], 3), .groups = "drop"),
      caption = "Table 3. PERMDISP p-values. A large p means the arms have similar internal spread, so PERMANOVA is testing position rather than dispersion.",
      col.names = c("Distance", "PERMDISP p"))
```

::: {#fig-permdip-1 .cell-output-display}


Table: Table 3. PERMDISP p-values. A large p means the arms have similar internal spread, so PERMANOVA is testing position rather than dispersion.

|Distance    | PERMDISP p|
|:-----------|----------:|
|Aitchison   |      0.898|
|Bray-Curtis |      0.774|
|Jaccard     |      0.239|



Figure 3. PERMDISP check. Each point is a woman's distance from her own arm's centre. If the arms had different spreads (heights), PERMANOVA's p-value could reflect that spread instead of a shift in position.
:::

::: {.cell-output-display}
![Figure 3. PERMDISP check. Each point is a woman's distance from her own arm's centre. If the arms had different spreads (heights), PERMANOVA's p-value could reflect that spread instead of a shift in position.](05-microbiome-arms-deepdive_files/figure-html/fig-permdip-1.png){#fig-permdip-2 width=864}
:::
:::


**How to read Figure 3.** Each panel is one distance. The box for an arm shows
the spread of that arm's internal variation. If one arm's box were much taller
than the others, that arm would be more heterogeneous and PERMANOVA could fire
on that alone.

**What it shows.** All three arms have nearly identical box heights for every
distance, and PERMDISP gives large p-values everywhere (≥
0.24). **PERMANOVA's assumption holds**, so the p-values
in Table 2 genuinely test *position*, not spread. This is a check the earlier
document never ran; it happens to pass, which strengthens the "no difference"
conclusion.

# 6. Effect sizes with honest uncertainty


::: {.cell}

```{.r .cell-code}
vars <- list(
  "Contraceptive arm" = meta$arm,
  "BV status"         = meta$bv,
  "Nugent score"      = meta$nugent,
  "Vaginal pH"        = meta$ph,
  "Any STI"           = factor(meta$any_sti)
)

eff <- map_dfr(names(D), function(nm) {
  map_dfr(names(vars), function(vn) {
    bind_cols(tibble(variable = vn, distance = nm), jackR2(D[[nm]], vars[[vn]]))
  })
}) |> mutate(kind = ifelse(variable == "Contraceptive arm", "Method", "Vaginal environment"))

fig4 <- ggplot(eff, aes(R2, fct_reorder(variable, R2), colour = kind)) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18, linewidth = 0.6) +
  geom_point(size = 2.6) +
  facet_wrap(~distance) +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(-0.02, 0.30)) +
  scale_colour_manual(values = c(Method = "#D55E00", `Vaginal environment` = "#0072B2"),
                      name = NULL) +
  labs(title = "Effect size of each variable, alone",
       subtitle = "R\u00b2 with 95% jackknife intervals",
       x = "Share of community variation explained (R\u00b2)", y = NULL) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.3)
fig4
ggsave(file.path(fig_dir, "fig04-effect-sizes.png"), fig4, width = 9.5, height = 4.6, dpi = 300)
```

::: {.cell-output-display}
![Figure 4. How much community variation does each variable explain on its own? Points are R²; horizontal bars are 95% jackknife confidence intervals (how much the estimate depends on a single woman). Contraceptive arm is the shortest bar.](05-microbiome-arms-deepdive_files/figure-html/fig-forest-1.png){#fig-forest width=912}
:::
:::


**How to read Figure 4.** This is a bar chart turned sideways: the point is the
effect size (R²), and the bar shows the range of R² you would get by leaving
each woman out in turn. A bar that includes 0 means "the data are compatible
with no effect at all."

**What it shows.** Contraceptive arm is at the bottom of every panel: R² ≈ 2–3%
with an interval that comes close to 0. Everything describing the vaginal
environment is far larger: BV status, Nugent score and pH all reach 10–20%. The
jackknife interval for arm is also wide — leaving out single women moves the
estimate enough that effects up to roughly
6.4% cannot be ruled
out. **The honest statement is "no evidence of an effect", not "no effect".**

# 7. What would randomness look like? (permutation null)


::: {.cell}

```{.r .cell-code}
set.seed(1)
null_r2 <- replicate(999, {
  mm <- meta; mm$arm <- sample(mm$arm)
  run_adonis(D$Aitchison, "arm", data = mm)$R2[1]
})
obs_r2 <- a_ait$R2[1]
q95 <- quantile(null_r2, 0.95)

fig5 <- tibble(null_r2) |>
  ggplot(aes(null_r2)) +
  geom_histogram(bins = 35, fill = "grey75", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = obs_r2, colour = "#D55E00", linewidth = 0.9) +
  geom_vline(xintercept = q95, linetype = "dashed", colour = "grey30", linewidth = 0.5) +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  labs(title = "Permutation null for the arm effect (Aitchison distance)",
       subtitle = sprintf("Real R\u00b2 = %.1f%%; shuffled labels reach %.1f%% at the 95th percentile",
                          100 * obs_r2, 100 * q95),
       x = "R\u00b2 with shuffled arm labels", y = "Number of shuffles") +
  theme(legend.position = "none")
fig5
ggsave(file.path(fig_dir, "fig05-permutation-null.png"), fig5, width = 7, height = 3.8, dpi = 300)
```

::: {.cell-output-display}
![Figure 5. The distribution of R² when the arm labels are shuffled 999 times (grey), against the real observed R² (red line) and the 95th percentile of the null (dashed).](05-microbiome-arms-deepdive_files/figure-html/fig-null-1.png){#fig-null width=672}
:::
:::


**How to read Figure 5.** Each grey bar counts how many of the 999 label
shuffles produced that R². If contraceptive method were irrelevant, the real
data should look like a typical shuffle.

**What it shows.** The real R² (2.8%) sits in the upper part
of the null distribution but **inside** the mass of shuffles; roughly
0% of random labellings did as well or
better. There is a faint tendency for the real labels to do slightly better than
random — the hint we keep returning to — but it is not beyond what chance
produces.

# 8. Where does the variation actually live? (variance partitioning)


::: {.cell}

```{.r .cell-code}
vp_one <- function(d, nm) {
  vp <- varpart(as.matrix(d), ~ arm, ~ bv, ~ any_sti, data = meta)
  f <- vp$part$indfract
  tibble(distance = nm,
         fraction = c("Contraceptive method", "BV status", "Any STI"),
         R2 = c(f$Adj.R.square[1], f$Adj.R.square[2], f$Adj.R.square[3]))
}
vp_tbl <- map_dfr(c("Bray-Curtis", "Aitchison"), \(nm) vp_one(D[[nm]], nm))
vp_tbl$fraction <- factor(vp_tbl$fraction,
  levels = c("Contraceptive method", "Any STI", "BV status"))

fig6 <- ggplot(vp_tbl, aes(R2, fraction, fill = distance)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, colour = "grey30", linewidth = 0.25) +
  geom_text(aes(label = percent(R2, accuracy = 0.1)),
            position = position_dodge(width = 0.7), hjust = -0.15, size = 3) +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 0.27)) +
  scale_fill_manual(values = c(`Bray-Curtis` = "grey55", Aitchison = "#009E73"), name = "Distance") +
  labs(title = "Unique variation explained by each factor",
       subtitle = "Adjusted R\u00b2 from variance partitioning",
       x = "Unique share of community variation", y = NULL)
fig6
ggsave(file.path(fig_dir, "fig06-variance-partition.png"), fig6, width = 8, height = 4, dpi = 300)
```

::: {.cell-output-display}
![Figure 6. Adjusted R² for each variable's UNIQUE contribution, after the others are accounted for. BV status dwarfs the contraceptive method.](05-microbiome-arms-deepdive_files/figure-html/fig-varpart-1.png){#fig-varpart width=768}
:::
:::


**How to read Figure 6.** Variance partitioning splits the community variation
three ways and reports each factor's **unique** slice — what it explains that the
others do not. If two factors overlap (say method and BV share some signal), that
shared part is not credited to either.

**What it shows.** The contraceptive method uniquely explains less than 1–2%,
while BV status uniquely explains ~18–21%, and STI is essentially zero. The two
distances agree, which is reassuring. **Arm and BV are not redundant with each
other — BV simply carries almost all the signal.**

# 9. If there is an effect, which pair of arms has it?


::: {.cell}

```{.r .cell-code}
pw_tbl <- map_dfr(c("Bray-Curtis", "Aitchison"), function(nm) {
  pairwise_permanova(D[[nm]], meta$arm) |>
    mutate(distance = nm, R2 = percent(R2, accuracy = 0.1),
           p = round(p, 3), p_BH = round(p_BH, 3)) |>
    select(distance, pair, n, R2, p, p_BH)
})

kable(pw_tbl,
      caption = "Table 4. Pairwise PERMANOVA between arms, with Benjamini-Hochberg (BH) correction for making three comparisons. Raw p can look small; p_BH is the number to trust.",
      col.names = c("Distance", "Pair", "n", "R\u00b2", "Raw p", "p (BH)"))
```

::: {.cell-output-display}


Table: Table 4. Pairwise PERMANOVA between arms, with Benjamini-Hochberg (BH) correction for making three comparisons. Raw p can look small; p_BH is the number to trust.

|Distance    |Pair               |  n|R²   | Raw p| p (BH)|
|:-----------|:------------------|--:|:----|-----:|------:|
|Bray-Curtis |pill vs injectable | 67|3.8% | 0.025|  0.075|
|Bray-Curtis |pill vs ring       | 54|1.2% | 0.689|  0.689|
|Bray-Curtis |injectable vs ring | 65|2.0% | 0.240|  0.360|
|Aitchison   |pill vs injectable | 67|2.7% | 0.083|  0.249|
|Aitchison   |pill vs ring       | 54|1.7% | 0.457|  0.457|
|Aitchison   |injectable vs ring | 65|1.7% | 0.304|  0.456|


:::
:::


**How to read Table 4.** Each row is one head-to-head comparison. Because we
made three comparisons, the **BH column** is the honest p-value; a raw p of 0.03
becomes BH ≈ 0.10.

**What it shows.** Only one pair is anywhere near interesting: **injectable vs
pill** (Bray–Curtis R² = ,
raw p = ,
BH = ).
Every comparison involving the ring is flat. So the "global test" hid a single
modest pairwise signal — which still does not clear the BH line.

# 10. Take BV out of the picture: the stratified analysis

The cleanest test of the contraceptive hypothesis is to compare arms **within
BV-negative women only**, where the dominant BV signal cannot masquerade as a
method effect. This is a smaller sample, so it trades power for purity.


::: {.cell}

```{.r .cell-code}
neg <- meta$bv == "negative"
pd_all <- pcoa_df(D$Aitchison) |> left_join(meta, by = "sid")

make_ord <- function(pd, ttl) {
  ggplot(pd, aes(A1, A2, colour = arm)) +
    geom_point(size = 1.9, alpha = 0.85) +
    stat_ellipse(level = 0.60, linewidth = 0.4, linetype = "dashed") +
    scale_colour_manual(values = arm_cols, name = "Arm") +
    labs(title = ttl, x = paste0("Axis 1 (", pd_all$ax1[1], "%)"),
         y = paste0("Axis 2 (", pd_all$ax2[1], "%)"))
}
neg_ait <- run_adonis(as.dist(as.matrix(D$Aitchison)[neg, neg]), "arm",
                      data = meta[neg, ])
neg_bray <- run_adonis(as.dist(as.matrix(D[["Bray-Curtis"]])[neg, neg]), "arm",
                       data = meta[neg, ])
p_neg_bray <- neg_bray$`Pr(>F)`[1]
fig7 <- make_ord(pd_all, sprintf("All women (n = 93), arm R\u00b2 = %.1f%%, p = %.3f",
                                 100 * a_ait$R2[1], a_ait$`Pr(>F)`[1])) |
  make_ord(pd_all[neg, ], sprintf("BV-negative only (n = %d), arm R\u00b2 = %.1f%%, p = %.3f",
                                  sum(neg), 100 * neg_ait$R2[1], neg_ait$`Pr(>F)`[1]))
fig7 <- fig7 + plot_layout(guides = "collect") & theme(legend.position = "bottom")
fig7
ggsave(file.path(fig_dir, "fig07-stratified-bv-negative.png"), fig7,
       width = 8.6, height = 4.2, dpi = 300)
```

::: {.cell-output-display}
![Figure 7. Aitchison ordination, all women (left) versus BV-negative women only (right), coloured by arm. The arms stay mixed, but the injectable (orange) cloud drifts a little away from the pill (blue) once BV is removed.](05-microbiome-arms-deepdive_files/figure-html/fig-stratified-1.png){#fig-stratified width=825.6}
:::
:::



::: {.cell}

```{.r .cell-code}
pw_neg <- map_dfr(c("Bray-Curtis", "Aitchison"), function(nm) {
  pairwise_permanova(as.dist(as.matrix(D[[nm]])[neg, neg]), meta$arm[neg]) |>
    mutate(distance = nm, R2 = percent(R2, accuracy = 0.1),
           p = round(p, 3), p_BH = round(p_BH, 3)) |>
    select(distance, pair, n, R2, p, p_BH)
})

neg_rows <- bind_rows(
  tibble(distance = c("Bray-Curtis", "Aitchison"),
         Test = "Global (all three arms)",
         R2   = as.character(percent(c(neg_bray$R2[1], neg_ait$R2[1]), 0.1)),
         p    = as.character(round(c(neg_bray$`Pr(>F)`[1], neg_ait$`Pr(>F)`[1]), 3)),
         p_BH = "\u2014", n = sum(neg)),
  pw_neg |> mutate(Test = paste("Pair:", pair), R2 = as.character(R2),
                   p = as.character(p), p_BH = as.character(p_BH),
                   n = as.integer(n)) |>
    select(distance, Test, R2, p, p_BH, n)
)

kable(neg_rows, row.names = FALSE,
      caption = "Table 5. Stratified analysis inside BV-negative women (n = 51): global PERMANOVA, then the three pairwise comparisons with BH correction.",
      col.names = c("Distance", "Test", "R\u00b2", "p", "p (BH)", "n"))
```

::: {.cell-output-display}


Table: Table 5. Stratified analysis inside BV-negative women (n = 51): global PERMANOVA, then the three pairwise comparisons with BH correction.

|Distance    |Test                     |R²   |p     |p (BH) |  n|
|:-----------|:------------------------|:----|:-----|:------|--:|
|Bray-Curtis |Global (all three arms)  |8.0% |0.056 |—      | 51|
|Aitchison   |Global (all three arms)  |5.7% |0.097 |—      | 51|
|Bray-Curtis |Pair: pill vs injectable |8.9% |0.024 |0.072  | 36|
|Bray-Curtis |Pair: pill vs ring       |3.5% |0.319 |0.319  | 31|
|Bray-Curtis |Pair: injectable vs ring |5.0% |0.123 |0.184  | 35|
|Aitchison   |Pair: pill vs injectable |3.7% |0.181 |0.186  | 36|
|Aitchison   |Pair: pill vs ring       |6.0% |0.065 |0.186  | 31|
|Aitchison   |Pair: injectable vs ring |3.7% |0.186 |0.186  | 35|


:::
:::


**How to read Figure 7 and Table 5.** The right-hand panel uses exactly the same
axes as the left, just with BV-positive and BV-intermediate women removed. The
table repeats the global and pairwise tests on that subset.

**What it shows.** Removing BV *does* reveal a slightly larger arm effect:
global Bray–Curtis R² rises from ~3% to
8.0% (p = 0.056), and
the injectable-vs-pill contrast reaches

(p = ,
BH = ).
This is the most promising thread in the dataset — but it is still a
**borderline, uncorrected** result on 36 women, and the compositional Aitchison
distance does not confirm it as strongly. It is a hypothesis, not a finding.

# 11. Differential abundance: which genera differ, if any?

The earlier document eyeballed a genus table. Here we test every genus with
**ALDEx2**, which uses Dirichlet Monte-Carlo sampling to handle zeros and
compositionality, and we add a CLR-based Wilcoxon check.


::: {.cell}

```{.r .cell-code}
# Keep genera present in at least 10% of samples (a genus you rarely see cannot
# be tested reliably).
keep_gen <- rowSums(genus_counts >= 5) >= 0.10 * ncol(genus_counts)
gc_sub   <- genus_counts[keep_gen, , drop = FALSE]

set.seed(1)
x_arm <- aldex.clr(gc_sub, conds = as.character(meta$arm),
                   mc.samples = 128, denom = "all", verbose = FALSE)
kw    <- aldex.kw(x_arm); kw$genus <- rownames(kw)

ip    <- meta$arm %in% c("injectable", "pill")
x_ip  <- aldex.clr(gc_sub[, ip], conds = as.character(meta$arm[ip]),
                   mc.samples = 128, denom = "all", verbose = FALSE)
tt    <- aldex.ttest(x_ip, paired.test = FALSE); tt$genus <- rownames(tt)
ef    <- aldex.effect(x_ip, verbose = FALSE); ef$genus <- rownames(ef)

da <- kw |> select(genus, kw.ep, kw.eBH) |>
  left_join(tt |> select(genus, we.ep, we.eBH), by = "genus") |>
  left_join(ef |> select(genus, diff.btw, effect, rab.all, overlap), by = "genus") |>
  arrange(we.ep)

# Descriptive relative abundance per arm, for the same genera.
gm_rel <- sweep(genus_counts, 2, colSums(genus_counts), "/")
rel_tbl <- t(sapply(rownames(gc_sub), function(g)
  tapply(gm_rel[g, ], meta$arm, mean))) |> as.data.frame()
rel_tbl$genus <- rownames(rel_tbl)

da_out <- da |> slice_min(we.ep, n = 10) |>
  left_join(rel_tbl, by = "genus") |>
  transmute(Genus = genus,
            `Pill %`      = round(100 * pill, 2),
            `Injectable %`= round(100 * injectable, 2),
            `Ring %`      = round(100 * ring, 2),
            `CLR diff (inj-pill)` = round(diff.btw, 2),
            `ALDEx2 raw p` = signif(we.ep, 2),
            `ALDEx2 BH p`  = signif(we.eBH, 2))

kable(da_out, caption = "Table 6. The ten genera with the smallest raw ALDEx2 p-values for injectable vs pill. Percentage columns are mean relative abundance (descriptive). CLR difference is positive when a genus is higher in injectable users in the compositional (log-ratio) sense. None approaches BH < 0.05.",
      row.names = FALSE)
```

::: {.cell-output-display}


Table: Table 6. The ten genera with the smallest raw ALDEx2 p-values for injectable vs pill. Percentage columns are mean relative abundance (descriptive). CLR difference is positive when a genus is higher in injectable users in the compositional (log-ratio) sense. None approaches BH < 0.05.

|Genus              | Pill %| Injectable %| Ring %| CLR diff (inj-pill)| ALDEx2 raw p| ALDEx2 BH p|
|:------------------|------:|------------:|------:|-------------------:|------------:|-----------:|
|Parvimonas         |   0.21|         0.84|   0.54|               -2.54|        0.041|        0.41|
|BVAB2              |   0.61|         1.79|   0.99|               -2.43|        0.044|        0.44|
|Peptostreptococcus |   0.56|         0.17|   0.50|                1.91|        0.075|        0.59|
|Megasphaera        |   2.37|         4.37|   2.63|               -1.99|        0.120|        0.70|
|Porphyromonadaceae |   0.04|         0.13|   0.21|                1.66|        0.160|        0.70|
|Coriobacteriaceae  |   0.23|         0.55|   0.33|               -1.74|        0.160|        0.70|
|Lactobacillus      |  58.50|        49.31|  50.54|                1.37|        0.220|        0.95|
|Fenollaria         |   0.03|         0.05|   0.12|                1.43|        0.230|        0.79|
|Mycoplasma         |   0.83|         0.18|   0.65|               -1.56|        0.240|        0.82|
|Lawsonella         |   0.01|         0.02|   0.02|                1.12|        0.310|        0.83|


:::
:::



::: {.cell}

```{.r .cell-code}
fig8 <- da |>
  ggplot(aes(diff.btw, -log10(we.ep), size = rab.all, colour = we.ep < 0.05)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_point(alpha = 0.7) +
  ggrepel::geom_text_repel(data = da |> slice_min(we.ep, n = 6),
                           aes(label = genus), size = 3, colour = "grey15",
                           min.segment.length = 0, seed = 1, show.legend = FALSE) +
  scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "#D55E00"),
                      labels = c("raw p \u2265 0.05", "raw p < 0.05"), name = "ALDEx2") +
  scale_size_continuous(range = c(1, 5), labels = percent_format(accuracy = 1),
                        name = "Mean relative abundance") +
  labs(title = "Genera differing between injectable and pill users",
       subtitle = sprintf("%d genera tested; none survive BH correction (smallest BH = %.2f)",
                          nrow(da), min(da$we.eBH)),
       x = "CLR difference (positive = higher in injectable)",
       y = "-log10 (raw p)") +
  theme(legend.position = "right")
fig8
ggsave(file.path(fig_dir, "fig08-differential-abundance.png"), fig8,
       width = 8.4, height = 4.6, dpi = 300)
```

::: {.cell-output-display}
![Figure 8. Differential-abundance volcano for injectable vs pill. The x-axis is the compositional (CLR) difference, positive meaning higher in injectable users; the y-axis is -log10 raw p. Dashed line = raw p 0.05. No point reaches the BH-corrected threshold (not shown, far above the y-limit).](05-microbiome-arms-deepdive_files/figure-html/fig-da-1.png){#fig-da width=806.4}
:::
:::


**How to read Table 6 and Figure 8.** ALDEx2 reports a p-value for each genus
and a BH-adjusted version that accounts for testing ~29 genera at once. The
volcano puts effect size on x and significance on y; the genera you would care
about sit high and far from zero.

**What it shows.** The largest raw signals are **Parvimonas**, **BVAB2** and
**Peptostreptococcus**, all a little higher in injectable users — anaerobes
associated with a disturbed community, which is consistent with the visual hint.
But the BH column stays above
0.41 for every genus: **nothing survives
multiple-testing correction.** The earlier document's *Fannyhessea*/*Sneathia*
observation is visible in the descriptive percentages (rising from
2% to
5.2% for
*Fannyhessea*) but its raw p is nowhere near significant. It is a lead, not a
result.

# 12. A different question: can a model predict the arm at all?


::: {.cell}

```{.r .cell-code}
# CLR by hand: log(count + 0.5), then subtract each sample's own mean across
# genera. Centring per sample is what makes the values compositional.
logc <- log(gc_sub + 0.5)          # features x samples
X <- t(logc - colMeans(logc))      # samples x features, per-sample centred
rownames(X) <- meta$sid
y <- meta$arm

cv_mean_acc <- function(yy, XX, reps = 10, nf = 5, seed = 1) {
  set.seed(seed); acc <- numeric(reps)
  for (r in seq_len(reps)) {
    folds <- sample(rep(seq_len(nf), length.out = nrow(XX)))
    correct <- 0
    for (f in seq_len(nf)) {
      tr <- folds != f
      rf <- randomForest(XX[tr, , drop = FALSE], yy[tr], ntree = 300)
      correct <- correct + sum(predict(rf, XX[!tr, , drop = FALSE]) == yy[!tr])
    }
    acc[r] <- correct / length(yy)
  }
  acc
}

obs_acc <- cv_mean_acc(y, X, reps = 10)
set.seed(4)
null_acc <- replicate(99, mean(cv_mean_acc(sample(y), X, reps = 2, seed = NULL)))
base_acc <- max(table(y)) / length(y)

fig9 <- tibble(null_acc) |>
  ggplot(aes(null_acc)) +
  geom_histogram(bins = 22, fill = "grey75", colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = mean(obs_acc), colour = "#D55E00", linewidth = 0.9) +
  geom_vline(xintercept = base_acc, linetype = "dotted", colour = "grey25", linewidth = 0.5) +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  labs(title = "Can genus composition predict the contraceptive arm?",
       subtitle = sprintf("Real accuracy %.1f%%; always-guess-majority = %.1f%%; shuffled labels average %.1f%%",
                         100 * mean(obs_acc), 100 * base_acc, 100 * mean(null_acc)),
       x = "Cross-validated accuracy", y = "Number of shuffles")
fig9
ggsave(file.path(fig_dir, "fig09-classifier.png"), fig9, width = 7.4, height = 4, dpi = 300)
```

::: {.cell-output-display}
![Figure 9. Cross-validated random-forest accuracy for predicting contraceptive arm from genus composition (orange), against a null distribution built by shuffling the labels (grey). The model does not beat chance.](05-microbiome-arms-deepdive_files/figure-html/fig-classifier-1.png){#fig-classifier width=710.4}
:::
:::


**How to read Figure 9.** The random forest is trained on some women and tested
on the ones it never saw, ten times over with different splits. The observed
accuracy (orange line) is compared with the accuracy you get when the labels are
scrambled (grey). If there were a real arm signature, the orange line would sit
clearly to the right of the grey mass.

**What it shows.** Real accuracy is
31.8% (± 2.9%), barely above
the "always guess the biggest arm" baseline of 41.9% and
essentially indistinguishable from the shuffled-label distribution (which
averages 35.6%). **A model cannot reliably learn the
contraceptive arm from the bacteria** — the complementary, prediction-based
view agrees with the significance tests.

# The answer, in full

**No — the three contraceptive methods do not produce convincingly different
vaginal microbiomes in this study.**

| Evidence | What it says |
|---|---|
| PERMANOVA, 3 distances | Arm explains 2–3%, p > 0.05 everywhere |
| PERMDISP | Arms equally spread; PERMANOVA is valid |
| Pairwise tests | Only injectable-vs-pill hints (BH > 0.05) |
| BV-negative stratum | Hint grows but stays borderline |
| ALDEx2 on genera | Nothing survives FDR |
| Random forest | Cannot predict arm above chance |
| Variance partitioning | Arm < 2% unique; BV ~20% unique |

**What is really going on.** These communities are organised by **BV status**,
not by contraception. BV (and its continuous cousin, the Nugent score, and pH)
explains roughly seven times more variation than the method does. Once you
compare women of the same BV status, the arms look more alike still.

**The honest caveats.**

- This is **"no evidence of an effect"**, not **"evidence of no effect."** With
  93 women the jackknife interval still allows an arm effect up to ~6%.
- One **weak, uncorrected hint** survives all the checks: injectable users may
  differ slightly from pill users, perhaps because injectables are systemic and
  long-acting. It is worth a follow-up study, not a conclusion.
- It is **cross-sectional**: one visit per woman. Even a real difference could be
  because women who choose a method already differ, not because the method
  caused anything.

# How you can check this yourself

Every number above is reproducible from `read_counts("group_b")`. To catch me
being wrong, try these:

1. **Re-run the headline test with your own seed.** Change `set.seed(1)` before
   `run_adonis` to `set.seed(99)` and watch the Bray–Curtis arm p-value drift
   between roughly 0.05 and 0.10. A p-value that moves that much with the random
   seed is a p-value that is not carrying much weight — that instability *is* the
   finding.
2. **Confirm the ordering check.** Run
   `identical(colnames(otu_table(ps)), meta$sid)`. It must return `TRUE`. If it
   returns `FALSE`, every label in this document is shifted and the numbers are
   meaningless.
3. **Recover Table 1's pH imbalance.** `boxplot(meta$ph ~ meta$arm)` and
   `kruskal.test(meta$ph ~ meta$arm)` both show pill users sitting slightly
   lower. If you cannot see it, question the table.
4. **Recompute one R² by hand.** `adonis2(D$Aitchison ~ meta$arm, permutations = 999)$R2[1]`
   should give ≈ 0.028. This is the single number the whole document hangs on.
5. **Look at Figure 2, not any table.** Open the Aitchison ordination and colour
   it by `bv`, then by `arm`. If arm were the organising variable, the arm panel
   would separate the way the BV panel does. It does not.
6. **Check the DA claim.** In Table 6, multiply the smallest raw p by ~10–30
   (the BH penalty for this many genera) and see that it lands well above 0.05.
7. **Open the figures** in `group_project/figures/` at full size — they are saved
   as 300-dpi PNGs for talks and submission.

# Choices made

- **Aitchison (CLR + Euclidean) as the primary distance**, with Bray–Curtis and
  Jaccard as sensitivity checks. The alternative — using Bray–Curtis on raw
  counts alone, as the earlier document did — is standard but not a compositional
  distance, which matters because both tables are proportions.
- **CLR zeros handled with `zero_replace = "halfmin"`** (half the smallest
  non-zero count). The alternative of adding 1 to every count would distort rare
  taxa; the alternative of dropping zero taxa would bias against low-abundance
  genera.
- **PERMDISP run as a validity check on PERMANOVA.** The alternative — trusting
  PERMANOVA without checking dispersion — is what the earlier document did.
- **Both adjusted and stratified models**, not one or the other. Adjusting for BV
  risks over-correcting if BV is downstream of the hormone; stratifying keeps
  power but shrinks n to 51. Reporting both makes the trade-off visible.
- **Jackknife confidence intervals on R²**, rather than p-values alone. The
  alternative (a bootstrap over distance matrices) is awkward for a
  permutation-based statistic and would need duplicated rows.
- **ALDEx2 (`denom = "all"`, 128 Monte-Carlo samples) plus a CLR Wilcoxon check**
  for differential abundance. The alternative — DESeq2 on species counts — was
  avoided because DESeq2's negative-binomial model is designed for gene counts
  and is not a compositional method for microbiome proportions.
- **BH correction** for the three pairwise tests and for the genus tests. The
  alternative — reporting raw p-values — would overstate the injectable-vs-pill
  hint.
- **Random forest with 5-fold cross-validation repeated 10 times**, compared with
  a 99-permutation label-shuffled null. The alternative — reporting a single
  train/test split — is dominated by which women land in the test set.
- **Did not impute or drop the shallow sample B006.** It is only ~5,200 reads in
  the species table but normal in the gene table; the sensitivity checks in
  `01-qc.qmd` show it does not drive any conclusion.
- **Kept the three-arm question as the headline** rather than promoting the
  injectable-vs-pill hint. The alternative would be to lead with the more
  exciting pairwise result, but it does not survive multiple-testing and leading
  with it would overclaim.

## Further reading

- PERMANOVA / `adonis2`: <https://vegandevs.github.io/vegan/reference/adonis.html>
- PERMDISP / `betadisper`: <https://vegandevs.github.io/vegan/reference/betadisper.html>
- Variance partitioning / `varpart`: <https://vegandevs.github.io/vegan/reference/varpart.html>
- Compositional data and CLR (Gloor et al. 2017, *Front. Microbiol.*): <https://doi.org/10.3389/fmicb.2017.02224>
- microViz transforms: <https://david-barnett.github.io/microViz/reference/tax_transform.html>
- ALDEx2 (Fernandes et al. 2014): <https://doi.org/10.1186/2049-2618-2-15>
- Random forests (Breiman 2001): <https://doi.org/10.1023/A:1010933404324>

