Aim 1 - Fitting Cox-PH Models
================
Swarna Chowdhury
2025-06-13

``` r
# General info 
#
# Created: 2025-06-13
#
# Author: Swarna Chowdhury
#
# Program: fitting_CoxPH.rmd
# 
# Description: Implementation of aim 1 from the SAP. 
#    
# 
#              
#--- --- --- --- --- --- --- --- --- --- --- --- --- 
#--- --- --- --- --- --- --- --- --- --- --- --- --- 
```

``` r
library(readxl)
library(tidyverse)
library(knitr)
library(mice)
library(VIM)
library(ggplot2)
library(umap)
```

# Introduction

### Study Objective:

To evaluate whether individual IgG antibody responses are associated
with time to SHIV infection.

### Analysis Approach:

For each of the 34 IgG biomarkers, we will fit four separate Cox
proportional hazards models to estimate the association with time to
infection using the following exposures:

1.  Log10-transformed SAS_AUC_22KT at week 56 (peak immunity).
2.  Log10-transformed SAS_AUC_22KT at week 72 (pre-challenge).
3.  Fold rise: calculated as fibackgroundnegative at week 56 divided by
    fibackgroundnegative at baseline.
4.  Fold decline: calculated as fibackgroundnegative at week 56 divided
    by fibackgroundnegative at week 72.

Proportional hazards assumptions will be checked using Schoenfeld
residuals.

To control for multiple testing, we will apply a False Discovery Rate
(FDR) adjustment using the Benjamini-Hochberg procedure separately for
the two timepoints, with a significance threshold set at FDR-adjusted p
\< 0.2.
