# Workflow notes

## Inputs

The analysis scripts run from the repository root. The files under inputs are prepared derivatives. To regenerate the bladder example with the original Seurat object and donor table, use

```sh
Rscript --vanilla scripts/extract_example.R /path/to/Bladder.rds /path/to/donor_summaries.txt
```

The object must contain the original RNA counts and normalized data assays, with TSP identifiers in the cell names. The donor table uses ID in column 1 and age in years in column 3. Ages ≥60 years are assigned to the older group. The extraction script requires SeuratObject. It drops cell names and shuffles rows with a fixed seed. Source objects and donor records are not bundled.

The original study-specific scripts for this example are in archive/conversion and archive/studies. The sequence is H5AD conversion, QC and clustering, marker-based annotation, single-gene screening, then gene-pair statistics at tissue and tissue-by-cell-type levels. Historical scripts use paths under work/data and work/output. Stage the source assets and create the corresponding output directories first. The cluster range placeholders in the example use a serial loop. The full all-pairs stage is resource-intensive. The archive is provided for method inspection and was not run end to end.

## Figure inputs and interpretation

- scripts/prepare.R takes the historical figure directory and the 20241217 expression-ordering directory as positional arguments. It regenerates the figure inputs from local intermediate data, including celltypingMarker_exp.rds, agingMarker_exp.rds, the network edge table and the per-gene expression files. These intermediates are not distributed here.
- Figure 1C uses distinct study-age labels, midpoints for interval labels, and means with ±1 SD for Luo groups. This is not a donor-weighted empirical distribution. Figure 1D shows cell fractions. Fibroblast violins use positive expression on a logarithmic axis.
- The table checks use distinct gene symbols per tissue or cell type. Ward linkage is applied to 1 minus Jaccard similarity, following the archived Python implementation. The descriptive gene plot uses strict >60% and <10% recurrence for global and specific subsets. Its point sizes and layout differ from the manuscript. The fourth column of S7 and S9 is used on the stored negative log10 scale, consistent with gsea.R.
- S10 columns I through L are the overlap, reference-only, marker-only and neither counts. The upper hypergeometric tail equals the greater-sided Fisher test conditional on the margins. The testing families contain 3,600 and 21,150 rows. The absolute tolerance is scaled to each result. Values below 1e-300 are treated as numerical zeros for comparison.
- Figure 6 uses the Enge pancreas subset of the historical correlation 0.7, coverage 0.6 and edge threshold 0.7 export. Network colors in the new plot identify edge contexts. For each anchor, rank is assigned separately within recipient cell types. Curves group expression observations by the source cell type of each gene set. They do not track cells over time. The original profile script uses LOESS with span 0.6 for small groups and ggplot2 default smoothing with span 0.4 otherwise.

## Historical source files

The files under archive are separate from the supported run.R commands. Machine-specific roots were replaced by relative paths. Positional path parsing was adjusted in summary scripts. The path lists are records of study inputs and do not include the files they reference.

- The Figure 3 and 4 scripts are in archive/figures. config_.py holds parameters, main2.py selects genes, and main_enrichment.py, enrichment.py and gsea.R cover enrichment analysis and plotting. These historical files require the original package layout, helper modules and intermediate data. For runnable table checks use scripts/tables.R.
- archive/figures contains the original plotting and STRING analysis logic. STRING v12.0 networks, harmonized reference sets and the exact shell files are required upstream. The scripts labeled obsolete or known to be faulty were excluded.
- The archival scripts use additional packages, including Seurat, Rcpp, anndata, readr, stringr, ComplexHeatmap, dplyr, tidyr, patchwork, circlize, glue and viridis. Python source uses pandas, numpy, seaborn, scipy, networkx, matplotlib, gseapy and goatools. Historical versions were not inferred.
