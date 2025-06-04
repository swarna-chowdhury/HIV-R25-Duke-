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

``` r
table(df_filtered$participantid[df_filtered$visitid ==56])
table(df_filtered$participantid[df_filtered$visitid ==72])

table(df_complete_wk56$participantid)
table(df_complete_wk72$participantid)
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
              select(SAS_AUC_22KT, participantid, analyte, visitid, well), 
             # keeping a few relevant variables 
            method = "pmm",
            m = 5,
            seed = 603)

saveRDS(temp, "temp.rds")
```

``` r
# Load the RDS data
temp <- readRDS("temp.rds")

# Extract imputed dataset (1st of 5 completed sets)
df_imputed <- complete(temp, 1)

# Summary of the imputed dataframe
summary(df_imputed)
```

    ##   SAS_AUC_22KT      participantid                      analyte     visitid  
    ##  Min.   :    3.49   DECR   :  68   1012_11.TC21D11gp120.avi: 120   56:2046  
    ##  1st Qu.:  495.24   DEGB   :  68   1012_gp140C.avi/293F    : 120   72:2034  
    ##  Median : 3360.69   DEGG   :  68   1086C gp140C_avi        : 120            
    ##  Mean   : 8418.22   DEGM   :  68   1086C_D7gp120.avi/293F  : 120            
    ##  3rd Qu.:13592.15   DEGT   :  68   1394C9_G1.D11gp120.avi  : 120            
    ##  Max.   :58850.04   DEGV   :  68   1394C9_gp140C.avi/293F  : 120            
    ##                     (Other):3672   (Other)                 :3360            
    ##       well    
    ##  E1,F1  :641  
    ##  A7,B7  :608  
    ##  G1,H1  :603  
    ##  C1,D1  :509  
    ##  E7,F7  :495  
    ##  C7,D7  :490  
    ##  (Other):734

``` r
# Table of counts of participants for peak-immunity
table(df_imputed$participantid[df_imputed$visitid == 56])
```

    ## 
    ## DECR DEGB DEGG DEGM DEGT DEGV DEHK DEHL DEIC DEIF DEIJ DEIL DEJA DEJE DEJG DEKF 
    ##   34   33   34   40   34   34   34   34   34   34   34   34   34   34   35   34 
    ## DEKG DELM DEM5 DEMN DEMP DEMX DEMZ DENA DENB DENH DENJ DENL DENM DEPK DETF DETG 
    ##   34   34   34   34   34   34   34   34   34   33   29   34   33   34   34   34 
    ## DETI DETJ DETK DETM DETT DETV DETW DEVA DEVB DEVC DEVD DEWE DEWF DEWM DEWN DFBA 
    ##   41   38   34   33   44   32   34   22   34   34   34   34   34   34   34   34 
    ## DFBE DFBX DFCJ DFFZ DFHE DFHV DFIB DFII  MH3  MHD  MIM  MLC 
    ##   34   34   34   35   34   34   34   34   34   34   34   34

``` r
# Table of counts of participants for pre-challenge
table(df_imputed$participantid[df_imputed$visitid == 72])
```

    ## 
    ## DECR DEGB DEGG DEGM DEGT DEGV DEHK DEHL DEIC DEIF DEIJ DEIL DEJA DEJE DEJG DEKF 
    ##   34   35   34   28   34   34   34   34   34   34   34   34   34   34   33   34 
    ## DEKG DELM DEM5 DEMN DEMP DEMX DEMZ DENA DENB DENH DENJ DENL DENM DEPK DETF DETG 
    ##   34   34   34   34   34   34   34   34   34   35   39   34   35   34   34   34 
    ## DETI DETJ DETK DETM DETT DETV DETW DEVA DEVB DEVC DEVD DEWE DEWF DEWM DEWN DFBA 
    ##   27   30   34   35   24   36   34   46   34   34   34   34   34   34   34   34 
    ## DFBE DFBX DFCJ DFFZ DFHE DFHV DFIB DFII  MH3  MHD  MIM  MLC 
    ##   34   34   34   33   34   34   34   34   34   34   34   34
