# AgeScret | Human single-cell aging analysis

Companion analysis for *The Context Dependence of Human Aging-Associated Transcriptional Programs Revealed by Cross-Tissue Single-Cell Analysis*.

## Run the worked example

From this directory in a terminal, run

```sh
Rscript --vanilla run.R
```

Only base R is needed. The input contains six genes in 12,441 post-QC Tabula Sapiens bladder cells. Cell IDs and donor IDs are omitted. The source study is [Tabula Sapiens (2022)](https://doi.org/10.1126/science.abl4896). This example uses two younger donors and one older donor. It illustrates exploratory cell-level statistics. Donors are the independent units for age inference.

The code selects a raw count above 10 and positive normalized expression for each gene. It computes the log2 ratio of mean expression in older versus younger cells and Welch tests. The historical pair pre-screen requires two-sided P < 0.2 and ≥50 qualifying cells per group per gene. For the selected pair, it intersects cells, sorts on the first gene, breaks ties on the second gene and group, and averages consecutive bins of ten including the last partial bin.

The check fails if the MTATP6P1–IL1B result differs from Supplementary Table S4 beyond rounding tolerance.

| Shared cells | Younger | Older | Pearson r | Pearson r across bin means |
|---:|---:|---:|---:|---:|
| 376 | 291 | 85 | 0.386793 | 0.711725 |

See `results/bladder_genes.csv` and `results/bladder_pair.csv`. The >10 threshold applies to this worked example. Study-specific workflows differ.

## Figures and supplementary tables

Install the following R packages once if needed. Tested versions are in [docs/tested-versions.txt](docs/tested-versions.txt).

```r
install.packages(c("ggplot2","reshape2","RColorBrewer","gplots","fields","igraph","mgcv","readxl"))
```

```sh
Rscript --vanilla run.R figures
Rscript --vanilla run.R tables "/path/to/supplementary-tables"
Rscript --vanilla run.R all "/path/to/supplementary-tables"
```

The tables directory must contain a single workbook per number named `Supplementary Table S6. ...xlsx` through S10. The scripts write to `results/` and replace their own prior outputs. No database connection is needed for these commands.

| Analysis | Inputs and scope |
|---|---|
| Figures 1–2 | Replot QC counts, cell proportions, age summaries, marker means and fibroblast expression using prepared inputs. |
| Figures 3–4 | Recompute Jaccard matrices and recurrence from S6 and S8. Plot descriptive summaries and the top GO terms per context from S7 and S9. No fresh GO query is performed. |
| Figure 5 | Recompute one-sided Fisher enrichment and Bonferroni adjustment separately for each S10 sheet. Check the three colon results and plot score 700 with zero shell expansion. Network expansion is upstream of this check. |
| Figure 6 | Plot the supplied pancreas network with a new layout and regenerate the four expression-ordering profiles from ranked observations. |

These commands provide selected analyses and panel checks. They do not recreate the final manually composed figures or process every cohort from raw sequencing files. See [workflow notes](docs/workflows.md) for input definitions and archive dependencies.
