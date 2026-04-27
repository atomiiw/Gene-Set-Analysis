# Gene Set Analysis (GSA)

`GSA` is an R package for **gene set analysis of rare variants in case control studies**.

> **About this repo:** I'm Maidou Wang ([@atomiiw](https://github.com/atomiiw)), one of the two co-authors of this package. It was originally developed **April to November 2022** during high school at RDFZ, in collaboration with Xiaoyi Wang. This is the version I maintain under my current GitHub account; the original team repository remains at [Bioinformatician-Club/GSA](https://github.com/Bioinformatician-Club/GSA).

## What it does

In rare variant studies a common question is: do rare mutations in a specific set of genes (a pathway, a gene family, a custom panel) raise the risk of a disease? Testing one gene at a time has too little power because each rare variant is, well, rare. Aggregating signal across a gene set is the standard workaround.

This package handles the full pipeline:

1. **Per gene per sample counts.** Convert a raw genotype table into per gene per sample counts. Three counting modes: allele count, locus count, or binary carrier status.
2. **Per gene set per sample counts.** Sum those counts over any user defined gene set for each individual.
3. **Statistical testing.** Run logistic regressions of disease status against the gene set count, controlling for covariates (age, sex, principal components, etc). One call runs many regressions in parallel for any list of variables of interest.

## Functions

| Function | What it does |
|---|---|
| `count_vars_per_gene_per_sample()` | Raw genotype table to per gene per sample counts. Mode: `"allele"`, `"locus"`, or `"carrier"`. |
| `count_vars_in_gene_set_per_sample()` | Per gene per sample counts to per gene set per sample sum. |
| `glm_for_multiple_tests()` | Run many independent logistic regressions at once with shared covariates. Returns either tidy summary or full models. |

## Installation

```r
# install.packages("remotes")
remotes::install_github("atomiiw/Gene-Set-Analysis")
```

## Quick example

The package includes an example dataset from the 1000 Genomes Project (`variants` and `ped` tables).

```r
library(GSA)
library(tidyverse)

data("1000g")

# 1. Per gene per sample allele counts
gene.ac <- count_vars_per_gene_per_sample(
  table = variants, gene.col = 8, gt.col = 12, type = "allele"
)

# 2. Sum allele counts over a gene set (use any gene list you care about)
gene.set <- gene.ac$GENE[10:14]
geneset.ac <- count_vars_in_gene_set_per_sample(
  table = gene.ac, gene.set = gene.set, gene.set.name = "genesetA"
)

# 3. Test if the gene set count is associated with disease, controlling for QT and SEX
ped.with.count <- ped %>%
  as_tibble() %>%
  left_join(geneset.ac, by = c("IND_ID" = "sampleID")) %>%
  replace_na(list(genesetA = 0)) %>%
  mutate(DISEASE = DISEASE - 1, SEX = factor(SEX))

results <- glm_for_multiple_tests(
  ped = ped.with.count,
  outcome = "DISEASE",
  interested.variables = c("genesetA", "AGE"),
  covariates = c("QT", "SEX"),
  tidy.output = TRUE,
  conf.int = TRUE
)
```

The full example script is in [`example/example.R`](example/example.R).

## Dependencies

`broom`, `dplyr`, `magrittr`, `purrr`, `rlang`, `stringr`, `tibble`, `tidyr`

## Contributors

[Maidou Wang](https://github.com/atomiiw) from RDFZ China. Email: xiaoaojianghu1357@qq.com

[Xiaoyi Wang](https://github.com/Alice0606) from UWC Pearson. Email：2823594880@qq.com
