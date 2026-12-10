# Code for Ferreira et al.: "Head-to-head comparison of plasma p-tau217 with Flortaucipir and MK-6240 tau PET across the Alzheimer's disease continuum"

R code of the data analysis for the paper *"Head-to-head comparison of plasma
p-tau217 with [18F]Flortaucipir and [18F]MK-6240 tau PET across the
Alzheimer's disease continuum"* (HEAD study).

## Required R packages

```
library(tidyverse)
library(tools)
library(ggpubr)
library(boot)
library(psych)
```

## Usage

Fill in the three file paths at the top of block 0 and run:

```
source("analysis.R")
```

Figures and tables are written to `output/`. Individual-level data are not
included in this repository; see the Data availability statement in the paper.

## Contents

| Block | Output |
| --- | --- |
| 0 | data loading, merge of regional SUVRs, QC filters |
| 1 | positivity thresholds derived from the young reference group |
| 2 | derived variables: biomarker status, categories, strata |
| 3 | Figure 1, voxelwise models (fitted with RMINC; see note in the script) |
| 4 | Figure 2, tau PET burden and positivity by p-tau217 category |
| 5 | Figure 3, biomarker positivity across clinical and biological groups |
| 6 | Figure 4, concordance between plasma p-tau217 and tau PET |
| 7 | Figure 5, memory performance and biomarker discrimination |
| 8 | Table 2, comparison of partial Spearman correlations |
| 9 | Supplementary tables: regional regressions, sex effects, threshold sensitivity |

All analyses were performed using open-source R packages.
