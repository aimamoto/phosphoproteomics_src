# phosphoproteomics_src

This repository contains the scripts used for SRC phosphoproteomic analysis in HEK293T cells. It also includes the parallel analysis of the HCK and FYN activation-loop deletion variants that was added during revision (see the *HCK and FYN activation-loop variants* section below). If you use this repository, please cite:

Jain, P. et al. (2025), “Minimal Perturbation of Activation Loop Dynamics Rewires Kinase Signaling,” bioRxiv, p. 2025.10.15.682502. doi: 10.1101/2025.10.15.682502

## Scripts and Data

The R scripts are numbered in the order of execution within the "scripts" folder. Note that some parts may include redundancies for additional cosmetic improvements. The "data" folder in this repository includes data files required for analysis.

**IMPORTANT:** The directory paths and initial input filenames used in the scripts are configured for local settings on Ubuntu 22.04 and 24.04 LTS. Ensure that you update these paths as needed for your specific computing environment.

- **`summarize_combined_modified_peptide.R`** — generates the site-level (`combined_modified_peptide`) supplemental table for the SRC experiment (its per-kinase counterpart is `scripts_perKinase/summarize_combined_modified_peptide_FYN_HCK.R`).

## HCK and FYN activation-loop variants

In response to reviewer requests to test whether activation-loop shortening generalizes beyond SRC, we generated the structurally equivalent A-loop deletion variants in two additional SRC-family kinases, HCK and FYN (HCK-Del and FYN-Del), and profiled their cellular signaling by phosphoproteomics in HEK293T cells. The corresponding scripts and data are provided in the **`scripts_perKinase`** and **`data_perKinase`** folders, which mirror the layout and execution order of the main SRC `scripts`/`data` folders.

The experiment compares five conditions in two biological replicates each: a GFP control and the wild-type and A-loop-deletion variants of each kinase (`HCK_WT`, `HCK_Del`, `FYN_WT`, `FYN_Del`). The pipeline follows the same numbering as the SRC analysis:

- **`1_`–`B2_`** — filtering/normalization/imputation, differential expression, K-means clustering, volcano plots, cluster bar graphs and specificity statistics, GO enrichment, and phospho-pattern (pS/pT/pY) annotation of the modified peptides, adapted per-kinase.
- **`summarize_combined_modified_peptide_FYN_HCK.R`** — generates the site-level (`combined_modified_peptide`) supplemental table.
- **`harmonizome_substrate_overlap_rev3.R`**, **`harmonizome_substrate_pTyr_peptide_check.R`**, **`harmonizome_plot_results.R`** — cross-reference the differentially regulated proteins against the curated PhosphoSitePlus SRC-substrate list (Harmonizome) and resolve which hits are backed by a differentially expressed pTyr-modified peptide, including the cross-experiment SRC-vs-HCK comparison. The substrate list used is provided as `data_perKinase/SRC_substrate_list_Harmonizome_PhosphoSitePlus.csv`; the substrate-overlap scripts additionally require the `httr`, `jsonlite`, `readr`, and `ggVennDiagram` packages.

A pY-stratified FDR sensitivity analysis (**A1-alt**) is provided for both the SRC contrasts (`scripts/A1_alt_SRC_pY_stratified_FDR.R`) and the HCK/FYN contrasts (`scripts_perKinase/A1_alt_perKinase_pY_stratified_FDR.R`). It does not refit, renormalize, or re-impute; it reuses the identical global limma fit and only re-applies Benjamini-Hochberg within the a-priori pTyr peptide stratum, as a sensitivity layer alongside the global calls.

The `data_perKinase` package-version set used for this analysis corresponds to Bioconductor 3.22 (e.g. `AnnotationDbi` 1.72.0, `clusterProfiler` 4.18.4, `ComplexHeatmap` 2.26.1, `org.Hs.eg.db` 3.22.0, `SummarizedExperiment` 1.40.0); `FragPipeAnalystR` 1.1.0 was used throughout.

## Software and Dependencies

The analysis was conducted using R version 4.5.1 with the following packages:

| Package                | Version |  
|------------------------|---------|  
| AnnotationDbi          | 1.70.0  |  
| clusterProfiler        | 4.16.0  |  
| ComplexHeatmap         | 2.24.1  |  
| dplyr                  | 1.1.4   |  
| enrichplot             | 1.28.2  |  
| FragPipeAnalystR       | 1.1.0   |  
| ggplot2                | 4.0.0   |  
| ggrepel                | 0.9.6   |  
| magick                 | 2.9.0   |  
| matrixStats            | 1.5.0   |  
| msigdbr                | 25.1.1  |  
| org.Hs.eg.db           | 3.21.0  |  
| patchwork              | 1.3.2   |  
| RColorBrewer           | 1.1.3   |  
| stringr                | 1.5.2   |  
| SummarizedExperiment   | 1.38.1  |  
| tibble                 | 3.3.0   |  
| tidyr                  | 1.3.1   |  
| tidyverse              | 2.0.0   |  

## Additional Notes

Please be aware that, in the main SRC `scripts` folder, the scripts labeled **A0-B2** were not used to generate the results shown in the manuscript. (In `scripts_perKinase`, the corresponding `A`/`B` phospho-pattern annotation scripts were used for the site-level and pS/pT/pY analyses described above.)

