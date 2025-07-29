Data Preparation and Imputation
================
Swarna Chowdhury
2025-07-29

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

# Session Info

    ## R version 4.5.1 (2025-06-13)
    ## Platform: aarch64-apple-darwin20
    ## Running under: macOS Sonoma 14.3
    ## 
    ## Matrix products: default
    ## BLAS:   /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRblas.0.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: America/New_York
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] grid      stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] e1071_1.7-16     VIM_6.2.2        colorspace_2.1-1 mice_3.18.0     
    ##  [5] knitr_1.50       lubridate_1.9.4  forcats_1.0.0    stringr_1.5.1   
    ##  [9] dplyr_1.1.4      purrr_1.0.4      readr_2.1.5      tidyr_1.3.1     
    ## [13] tibble_3.3.0     ggplot2_3.5.2    tidyverse_2.0.0  readxl_1.4.5    
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] tidyselect_1.2.1    farver_2.1.2        fastmap_1.2.0      
    ##  [4] digest_0.6.37       rpart_4.1.24        timechange_0.3.0   
    ##  [7] lifecycle_1.0.4     survival_3.8-3      magrittr_2.0.3     
    ## [10] compiler_4.5.1      rlang_1.1.6         tools_4.5.1        
    ## [13] yaml_2.3.10         data.table_1.17.6   labeling_0.4.3     
    ## [16] sp_2.2-0            RColorBrewer_1.1-3  abind_1.4-8        
    ## [19] withr_3.0.2         nnet_7.3-20         jomo_2.7-6         
    ## [22] scales_1.4.0        iterators_1.0.14    MASS_7.3-65        
    ## [25] cli_3.6.5           rmarkdown_2.29      reformulas_0.4.1   
    ## [28] generics_0.1.4      rstudioapi_0.17.1   robustbase_0.99-4-1
    ## [31] tzdb_0.5.0          minqa_1.2.8         proxy_0.4-27       
    ## [34] splines_4.5.1       cellranger_1.1.0    vctrs_0.6.5        
    ## [37] boot_1.3-31         glmnet_4.1-9        Matrix_1.7-3       
    ## [40] carData_3.0-5       car_3.1-3           hms_1.1.3          
    ## [43] mitml_0.4-5         Formula_1.2-5       vcd_1.4-13         
    ## [46] foreach_1.5.2       glue_1.8.0          nloptr_2.2.1       
    ## [49] pan_1.9             DEoptimR_1.1-3-1    codetools_0.2-20   
    ## [52] stringi_1.8.7       shape_1.4.6.1       gtable_0.3.6       
    ## [55] lmtest_0.9-40       lme4_1.1-37         pillar_1.10.2      
    ## [58] htmltools_0.5.8.1   R6_2.6.1            Rdpack_2.6.4       
    ## [61] evaluate_1.0.4      lattice_0.22-7      rbibutils_2.3      
    ## [64] backports_1.5.0     broom_1.0.8         class_7.3-23       
    ## [67] Rcpp_1.0.14         nlme_3.1-168        laeken_0.5.3       
    ## [70] ranger_0.17.0       xfun_0.52           zoo_1.8-14         
    ## [73] pkgconfig_2.0.3
