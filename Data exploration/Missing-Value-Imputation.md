Missing Value Imputation
================
Swarna Chowdhury

``` r
# General info 
#
# Created: 2025-06-03
#
# Author: Swarna Chowdhury
#
# Program: Missing Value Imputation.rmd
# 
# Description: Impute the missing data for peak immunity and pre-challenge time points 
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
```

# Introduction

Reading in the NHP 13-19 data and impute the missing data for peak
immunity and pre-challenge time points using the MICE package
(predictive mean matching).

# Load the data

``` r
pathtofile <- "/Users/schowdh7/Library/CloudStorage/Box-Box/Swarna Chowdhury_Summer2025/Data/Original/"

#--- --- --- --- --- ---
# Name of files
#--- --- --- --- --- ---

file_nhp <-"13-19_NHP.xlsx"
file_bama <-"Tomaras_Lab_BAMA_IgG_NHP_13_19_analysis_data_v1.xlsx"

df_nhp <- read_excel(file.path(pathtofile,
                               file_nhp)) %>% 
  mutate(infected=ifelse(Uninfected==1, 0, 1))

df_bama <- read_excel(file.path(pathtofile,
                               file_bama))
```

We will not use the sham group in our analysis, and so we’ll exclude
this group.

``` r
df_nhp_nosham <-df_nhp %>% 
  filter(str_detect(Regimen,"Sham",negate=T))

df_bama_nosham <- df_bama %>% 
  anti_join(df_nhp %>% 
              filter(str_detect(Regimen,"Sham",
                                negate=F)) %>% 
              select(participantid=animal_ID),
              by="participantid")
```

The data only includes observed rows (i.e., combinations that were
measured). The missingness is “structural” - a value should exist but
it’s missing entirely from the dataset, which is why we will use
complete().

``` r
# Filter by dilution 80 and visits of interest
df_filtered <- df_bama_nosham %>%
  filter(dilution == 80, visitid %in% c(56, 72))

df_complete_wk56 <- df_filtered %>%
  filter(visitid == 56) %>%
  complete(participantid, analyte) 

df_complete_wk72 <- df_filtered %>%
  filter(visitid == 72) %>%
  complete(participantid, analyte) 

df_complete_all <- bind_rows(df_complete_wk56, df_complete_wk72) %>%
  mutate(
    visitid = as.factor(visitid),
    participantid = as.factor(participantid),
    analyte = as.factor(analyte),
    well = as.factor(well)
  )
```

# Using mice for looking at missing data pattern

``` r
md.pattern(df_complete_all)
```

<img src="Missing-Value-Imputation_files/figure-gfm/missingpattern, options-1.png"  style="display: block; margin: auto;" />

    ##      participantid analyte data_run_notebookno data_acquisitiondate
    ## 3877             1       1                   1                    1
    ## 203              1       1                   0                    0
    ##                  0       0                 203                  203
    ##      data_run_isotype well description fibackground fibackgroundnegative  cv
    ## 3877                1    1           1            1                    1   1
    ## 203                 0    0           0            0                    0   0
    ##                   203  203         203          203                  203 203
    ##      visitid dilution FI_Bkgd_Neg_c FI_Bkgd_c Positivity_cutoff positivity_1
    ## 3877       1        1             1         1                 1            1
    ## 203        0        0             0         0                 0            0
    ##          203      203           203       203               203          203
    ##      SAS_AUC_22KT     
    ## 3877            1    0
    ## 203             0   15
    ##               203 3045

``` r
aggr_plot <- aggr(df_complete_all, col=c('navyblue','red'), numbers=TRUE, sortVars=TRUE, labels=names(df_complete_all), cex.axis=.7, gap=3, ylab=c("Histogram of missing data","Pattern"))
```

<img src="Missing-Value-Imputation_files/figure-gfm/missingpattern, options-2.png"  style="display: block; margin: auto;" />

    ## 
    ##  Variables sorted by number of missings: 
    ##              Variable     Count
    ##   data_run_notebookno 0.0497549
    ##  data_acquisitiondate 0.0497549
    ##      data_run_isotype 0.0497549
    ##                  well 0.0497549
    ##           description 0.0497549
    ##          fibackground 0.0497549
    ##  fibackgroundnegative 0.0497549
    ##                    cv 0.0497549
    ##               visitid 0.0497549
    ##              dilution 0.0497549
    ##         FI_Bkgd_Neg_c 0.0497549
    ##             FI_Bkgd_c 0.0497549
    ##     Positivity_cutoff 0.0497549
    ##          positivity_1 0.0497549
    ##          SAS_AUC_22KT 0.0497549
    ##         participantid 0.0000000
    ##               analyte 0.0000000

# Implementing Mice to impute the missing data

``` r
# Use predictive mean matching
temp <- mice(df_complete_all %>%
              select(-data_acquisitiondate, -data_run_notebookno), 
             # dropping unnecessary columns 
            method = "pmm",
            m = 5,
            seed = 603)
```

    ## 
    ##  iter imp variable
    ##   1   1  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   1   2  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   1   3  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   1   4  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   1   5  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   2   1  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   2   2  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   2   3  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   2   4  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   2   5  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   3   1  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   3   2  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   3   3  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   3   4  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   3   5  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   4   1  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   4   2  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   4   3  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   4   4  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   4   5  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   5   1  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   5   2  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   5   3  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   5   4  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT
    ##   5   5  well  fibackground  cv  visitid  FI_Bkgd_Neg_c  Positivity_cutoff  SAS_AUC_22KT

``` r
# Extract imputed dataset (1st of 5 completed sets)
df_imputed <- complete(temp, 1)
```
