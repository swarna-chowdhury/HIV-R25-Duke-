Data Preparation and Imputation
================
Swarna Chowdhury
2025-07-10

# Introduction

Reading in the NHP 13-19 data, creating fold rise and fold decline
variables, and impute the missing data (on log10 scale) for peak
immunity and pre-challenge time points using the MICE package
(predictive mean matching).

## Prepare the data

We will not use the sham group in our analysis, and so we’ll exclude
this group.

The data only includes observed rows (i.e., combinations that were
measured). The missingness is “structural” — a value should exist but
it’s missing entirely from the dataset, which is why we will use
complete().

We’ll next calculate the fold change variable on the log10 scale:

- Log10-transformed Fold rise: calculated as log10(FI_bkgd_new) at week
  56 (peak) - log10(FI_bkgd_new) at week 3 (baseline).
- Log10-transformed Fold decline: calculated as log10(FI_bkgd_new) at
  week 56 (peak) - log10(FI_bkgd_new) at week 72 (pre-challenge).

There are some missing values in the log_fold_change variable.

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
    ## -2.3309  0.5161  1.1614  1.7683  3.0653  4.5141     215

## Using mice for looking at missing data pattern

<img src="data_preparation_imputation_files/figure-gfm/missingpattern, options-1.png"  style="display: block; margin: auto;" />

    ##      participantid analyte visitid fold_type data_run_notebookno
    ## 3865             1       1       1         1                   1
    ## 12               1       1       1         1                   1
    ## 203              1       1       1         1                   0
    ##                  0       0       0         0                 203
    ##      data_acquisitiondate data_run_isotype well description fibackground
    ## 3865                    1                1    1           1            1
    ## 12                      1                1    1           1            1
    ## 203                     0                0    0           0            0
    ##                       203              203  203         203          203
    ##      fibackgroundnegative  cv dilution FI_Bkgd_Neg_c FI_Bkgd_c
    ## 3865                    1   1        1             1         1
    ## 12                      1   1        1             1         1
    ## 203                     0   0        0             0         0
    ##                       203 203      203           203       203
    ##      Positivity_cutoff positivity_1 SAS_AUC_22KT FI_bkgd_new log_FI_bkgd_new
    ## 3865                 1            1            1           1               1
    ## 12                   1            1            1           1               1
    ## 203                  0            0            0           0               0
    ##                    203          203          203         203             203
    ##      log_AUC log_fold_change     
    ## 3865       1               1    0
    ## 12         1               0    1
    ## 203        0               0   18
    ##          203             215 3666

<img src="data_preparation_imputation_files/figure-gfm/missingpattern, options-2.png"  style="display: block; margin: auto;" />

    ## 
    ##  Variables sorted by number of missings: 
    ##              Variable      Count
    ##       log_fold_change 0.05269608
    ##   data_run_notebookno 0.04975490
    ##  data_acquisitiondate 0.04975490
    ##      data_run_isotype 0.04975490
    ##                  well 0.04975490
    ##           description 0.04975490
    ##          fibackground 0.04975490
    ##  fibackgroundnegative 0.04975490
    ##                    cv 0.04975490
    ##              dilution 0.04975490
    ##         FI_Bkgd_Neg_c 0.04975490
    ##             FI_Bkgd_c 0.04975490
    ##     Positivity_cutoff 0.04975490
    ##          positivity_1 0.04975490
    ##          SAS_AUC_22KT 0.04975490
    ##           FI_bkgd_new 0.04975490
    ##       log_FI_bkgd_new 0.04975490
    ##               log_AUC 0.04975490
    ##         participantid 0.00000000
    ##               analyte 0.00000000
    ##               visitid 0.00000000
    ##             fold_type 0.00000000

## Implementing Mice to impute the missing data

We imputed the missing data (on log10 scale) for peak immunity and
pre-challenge time points using predictive mean matching.

    ## Summary of the imputed dataframe:

    ##     log_AUC       log_fold_change   participantid        analyte         
    ##  Min.   :0.5434   Min.   :-2.3309   Length:4080        Length:4080       
    ##  1st Qu.:2.7235   1st Qu.: 0.5234   Class :character   Class :character  
    ##  Median :3.5653   Median : 1.1744   Mode  :character   Mode  :character  
    ##  Mean   :3.3209   Mean   : 1.7696                                        
    ##  3rd Qu.:4.1529   3rd Qu.: 3.0636                                        
    ##  Max.   :4.7697   Max.   : 4.5141                                        
    ##     visitid    imputed_auc       imputed_fold   
    ##  Min.   :56   Min.   :0.00000   Min.   :0.0000  
    ##  1st Qu.:56   1st Qu.:0.00000   1st Qu.:0.0000  
    ##  Median :64   Median :0.00000   Median :0.0000  
    ##  Mean   :64   Mean   :0.04975   Mean   :0.0527  
    ##  3rd Qu.:72   3rd Qu.:0.00000   3rd Qu.:0.0000  
    ##  Max.   :72   Max.   :1.00000   Max.   :1.0000

### Distribution of Fold Rise

<img src="data_preparation_imputation_files/figure-gfm/foldrise_dist, options-1.png"  style="display: block; margin: auto;" /><img src="data_preparation_imputation_files/figure-gfm/foldrise_dist, options-2.png"  style="display: block; margin: auto;" />

### Distribution of Fold decline

<img src="data_preparation_imputation_files/figure-gfm/folddecline_dist, options-1.png"  style="display: block; margin: auto;" /><img src="data_preparation_imputation_files/figure-gfm/folddecline_dist, options-2.png"  style="display: block; margin: auto;" />
