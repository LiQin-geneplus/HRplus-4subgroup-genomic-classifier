# Analysis Scripts for Actionable driver-defined subgroups refine neoadjuvant patient stratification in hormone receptor-positive breast cancer

This repository contains the analysis scripts accompanying our study:

**Actionable driver-defined subgroups refine neoadjuvant patient stratification in hormone receptor-positive breast cancer**  
*npj Breast Cancer*  
DOI: [10.1038/s41523-026-01104-x](https://doi.org/10.1038/s41523-026-01104-x)

The manuscript has been accepted for publication, and the code is now publicly available to support transparency and reproducibility. Citation details will be updated upon publication.

## Overview

This repository **only contains the R scripts** used to reproduce the main analyses and figures in the manuscript. It covers the identification of driver-defined subgroups via consensus clustering, mutation landscape visualization, subgroup characterization, and the development/evaluation of the neoadjuvant multivariate model and 6-gene classifier.

**Note:** Input data and generated results are **NOT** included in this repository. 

## Repository structure

```text
.
├── R_scripts/                     # Directory containing all R analysis scripts
│   ├── 1. Oncoplot for all.R
│   ├── 2. SomaticInteractions_BH_FDR.R
│   ├── 3. Mutation_rate_comparison_BH_FDR.R
│   ├── 4. Consensus clustering-main script.R
│   ├── 5. Consensus clustering result plotting.R
│   ├── 6. Oncoplot for subgroups.R
│   ├── 7. Subgroup characterization analysis.R
│   ├── 8. Analysis_neoadjuvant_multivariate_forest_ROC.R
│   └── 9. Confusion Matrix Analysis of the 6-Gene Classifier.R
├── README.md
└── LICENSE
