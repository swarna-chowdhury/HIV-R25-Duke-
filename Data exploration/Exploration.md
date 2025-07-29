Data Exploration
================
Swarna Chowdhury

# Introduction

Reading in the NHP 13-19 data and exploring the data and any
missingness.

# Load the data

## Head of the data:

    ##   data_run_notebookno data_acquisitiondate data_run_isotype  well  description
    ## 1          AHP-000093  2023-05-16 21:27:00              IgG E7,F7 DECR,28,,PLA
    ## 2          AHP-000093  2023-05-16 21:27:00              IgG E7,F7 DECR,28,,PLA
    ## 3          AHP-000093  2023-05-16 21:27:00              IgG E7,F7 DECR,28,,PLA
    ## 4          AHP-000093  2023-05-16 21:27:00              IgG E7,F7 DECR,28,,PLA
    ## 5          AHP-000093  2023-05-16 21:27:00              IgG E7,F7 DECR,28,,PLA
    ## 6          AHP-000093  2023-05-16 21:27:00              IgG E7,F7 DECR,28,,PLA
    ##   fibackground fibackgroundnegative         cv                  analyte
    ## 1      4940.75              4919.50 0.01225586 1012_11.TC21D11gp120.avi
    ## 2     26052.25             26031.00 0.00578435     1012_gp140C.avi/293F
    ## 3     11879.50             11858.25 0.01220273   1086C_D7gp120.avi/293F
    ## 4     17630.75             17609.50 0.01987405         1086C gp140C_avi
    ## 5      4026.75              4005.50 0.01590558   1394C9_G1.D11gp120.avi
    ## 6     14123.25             14102.00 0.02289437   1394C9_gp140C.avi/293F
    ##   participantid visitid dilution FI_Bkgd_Neg_c FI_Bkgd_c Positivity_cutoff
    ## 1          DECR      28       80       4919.50   4940.75             512.5
    ## 2          DECR      28       80      22000.00  22000.00             100.0
    ## 3          DECR      28       80      11858.25  11879.50             335.0
    ## 4          DECR      28       80      17609.50  17630.75             100.0
    ## 5          DECR      28       80       4005.50   4026.75             243.0
    ## 6          DECR      28       80      14102.00  14123.25             100.0
    ##   positivity_1 SAS_AUC_22KT
    ## 1     positive     4474.981
    ## 2     positive    15980.202
    ## 3     positive     9540.766
    ## 4     positive    12993.765
    ## 5     positive     2259.246
    ## 6     positive     7577.184

## Summary of each variables in the data:

    ##  data_run_notebookno data_acquisitiondate          data_run_isotype  
    ##  Length:42166        Min.   :2023-05-11 22:35:00   Length:42166      
    ##  Class :character    1st Qu.:2023-05-18 20:37:00   Class :character  
    ##  Mode  :character    Median :2023-05-25 19:48:00   Mode  :character  
    ##                      Mean   :2023-06-05 14:05:54                     
    ##                      3rd Qu.:2023-06-14 20:43:00                     
    ##                      Max.   :2023-10-10 19:56:00                     
    ##                                                                      
    ##      well           description         fibackground     fibackgroundnegative
    ##  Length:42166       Length:42166       Min.   :  -25.0   Min.   :-3362.25    
    ##  Class :character   Class :character   1st Qu.:   10.5   1st Qu.:    4.00    
    ##  Mode  :character   Mode  :character   Median :  101.5   Median :   73.38    
    ##                                        Mean   : 3068.4   Mean   : 3027.52    
    ##                                        3rd Qu.: 1406.2   3rd Qu.: 1355.75    
    ##                                        Max.   :32694.5   Max.   :32669.25    
    ##                                                                              
    ##        cv             analyte          participantid         visitid     
    ##  Min.   :0.000000   Length:42166       Length:42166       Min.   : 3.00  
    ##  1st Qu.:0.008894   Class :character   Class :character   1st Qu.:28.00  
    ##  Median :0.020496   Mode  :character   Mode  :character   Median :56.00  
    ##  Mean   :0.028363                                         Mean   :48.04  
    ##  3rd Qu.:0.039284                                         3rd Qu.:72.00  
    ##  Max.   :0.675051                                         Max.   :72.00  
    ##                                                                          
    ##     dilution      FI_Bkgd_Neg_c        FI_Bkgd_c       Positivity_cutoff
    ##  Min.   :    80   Min.   :    1.00   Min.   :    1.0   Min.   : 100.0   
    ##  1st Qu.:   400   1st Qu.:    4.00   1st Qu.:   10.5   1st Qu.: 129.2   
    ##  Median :  2000   Median :   73.38   Median :  101.5   Median : 260.0   
    ##  Mean   : 49167   Mean   : 2750.12   Mean   : 2775.3   Mean   : 405.8   
    ##  3rd Qu.: 50000   3rd Qu.: 1355.75   3rd Qu.: 1406.2   3rd Qu.: 457.2   
    ##  Max.   :250000   Max.   :22000.00   Max.   :22000.0   Max.   :2807.8   
    ##                                                        NA's   :33170    
    ##  positivity_1        SAS_AUC_22KT      
    ##  Length:42166       Min.   :    3.495  
    ##  Class :character   1st Qu.:  250.559  
    ##  Mode  :character   Median : 3451.427  
    ##                     Mean   : 8876.669  
    ##                     3rd Qu.:14944.197  
    ##                     Max.   :58850.042  
    ##                     NA's   :35532

## Count of missing values per variable:

    ##  data_run_notebookno data_acquisitiondate     data_run_isotype 
    ##                    0                    0                    0 
    ##                 well          description         fibackground 
    ##                    0                    0                    0 
    ## fibackgroundnegative                   cv              analyte 
    ##                    0                    0                    0 
    ##        participantid              visitid             dilution 
    ##                    0                    0                    0 
    ##        FI_Bkgd_Neg_c            FI_Bkgd_c    Positivity_cutoff 
    ##                    0                    0                33170 
    ##         positivity_1         SAS_AUC_22KT 
    ##                35532                35532

The high counts of missingness for “Positivity_cutoff”, “positivity_1”
and “SAS_AUC_22KT” is mostly due to the fact that AUC values are only
reported on “dilution = 80” rows.

Once we filter the data to retain “dilution = 80” only, we see that
there are 2362 missing values for the “SAS_AUC_22KT” variable.

    ##  data_run_notebookno data_acquisitiondate     data_run_isotype 
    ##                    0                    0                    0 
    ##                 well          description         fibackground 
    ##                    0                    0                    0 
    ## fibackgroundnegative                   cv              analyte 
    ##                    0                    0                    0 
    ##        participantid              visitid             dilution 
    ##                    0                    0                    0 
    ##        FI_Bkgd_Neg_c            FI_Bkgd_c    Positivity_cutoff 
    ##                    0                    0                    0 
    ##         positivity_1         SAS_AUC_22KT 
    ##                 2362                 2362

This is because the AUC was not calculated for baseline visit. We can
look at the count of missing values per visit to get a clearer picture:

| visitid | missing_auc | total_n | percent_missing |
|--------:|------------:|--------:|----------------:|
|       3 |        2362 |    2362 |             100 |
|      28 |           0 |    2362 |               0 |
|      56 |           0 |    2329 |               0 |
|      72 |           0 |    1943 |               0 |

## Count of missing values for each biomarker at peak immunity:

| analyte                        | total_expected | missing_AUC | percent_missing |
|:-------------------------------|---------------:|------------:|----------------:|
| gp70-1394C9G1 V1V2             |             72 |          12 |       16.666667 |
| gp70-A244/PP V1V2              |             72 |          11 |       15.277778 |
| SHIV-SF162P3 gp70 V1V2         |             72 |           9 |       12.500000 |
| gp70-1012.11.TC21.3257 V1V2    |             72 |           9 |       12.500000 |
| gp70-62357.14 V1V2             |             72 |           9 |       12.500000 |
| gp70-9004SS_A3_4 V1V2          |             72 |           9 |       12.500000 |
| gp70-BF1266_431a_V1V2          |             72 |           9 |       12.500000 |
| gp70-RHPA4259.7 V1V2           |             72 |           9 |       12.500000 |
| gp70_B.CaseA_V1_V2             |             72 |           9 |       12.500000 |
| gp70-001428.2.42 V1V2          |             72 |           8 |       11.111111 |
| gp70-700010058 V1V2            |             72 |           8 |       11.111111 |
| gp70-Ce1086_B2 V1V2            |             72 |           8 |       11.111111 |
| gp41                           |             72 |           3 |        4.166667 |
| SF162.LS.D11gp120C.avi/293F    |             72 |           2 |        2.777778 |
| 14281FD6                       |             72 |           1 |        1.388889 |
| 1428_D11gp120.avi/293F         |             72 |           1 |        1.388889 |
| A2441FD6                       |             72 |           1 |        1.388889 |
| AE.A244 V1V2 Tags/293F         |             72 |           1 |        1.388889 |
| 1012_11.TC21D11gp120.avi       |             72 |           0 |        0.000000 |
| 1012_gp140C.avi/293F           |             72 |           0 |        0.000000 |
| 1086C gp140C_avi               |             72 |           0 |        0.000000 |
| 1086C_D7gp120.avi/293F         |             72 |           0 |        0.000000 |
| 1394C9_G1.D11gp120.avi         |             72 |           0 |        0.000000 |
| 1394C9_gp140C.avi/293F         |             72 |           0 |        0.000000 |
| 1428_gp140C.avi/293F           |             72 |           0 |        0.000000 |
| 9004S.gp140C.avi               |             72 |           0 |        0.000000 |
| BF1266_gp140C.avi/293F         |             72 |           0 |        0.000000 |
| C.1086C_V1_V2 Tags             |             72 |           0 |        0.000000 |
| Con 6 gp120/B                  |             72 |           0 |        0.000000 |
| Con S gp140 CFI                |             72 |           0 |        0.000000 |
| SF162.LS.gp140C                |             72 |           0 |        0.000000 |
| SHIVSF162P3.5gp140opt_avi/293F |             72 |           0 |        0.000000 |
| gp140 C97ZA fibritin           |             72 |           0 |        0.000000 |
| gp140 Mos1 fibritin            |             72 |           0 |        0.000000 |

## Count of missing values for each biomarker at pre-challenge:

| analyte                        | total_expected | missing_AUC | percent_missing |
|:-------------------------------|---------------:|------------:|----------------:|
| gp70-1394C9G1 V1V2             |             60 |          10 |       16.666667 |
| gp70-A244/PP V1V2              |             60 |           8 |       13.333333 |
| SHIV-SF162P3 gp70 V1V2         |             60 |           7 |       11.666667 |
| gp70-001428.2.42 V1V2          |             60 |           7 |       11.666667 |
| gp70-1012.11.TC21.3257 V1V2    |             60 |           7 |       11.666667 |
| gp70-62357.14 V1V2             |             60 |           7 |       11.666667 |
| gp70-700010058 V1V2            |             60 |           7 |       11.666667 |
| gp70-9004SS_A3_4 V1V2          |             60 |           7 |       11.666667 |
| gp70-BF1266_431a_V1V2          |             60 |           7 |       11.666667 |
| gp70-Ce1086_B2 V1V2            |             60 |           7 |       11.666667 |
| gp70-RHPA4259.7 V1V2           |             60 |           7 |       11.666667 |
| gp70_B.CaseA_V1_V2             |             60 |           7 |       11.666667 |
| gp41                           |             60 |           3 |        5.000000 |
| SF162.LS.D11gp120C.avi/293F    |             60 |           2 |        3.333333 |
| 14281FD6                       |             60 |           1 |        1.666667 |
| 1428_D11gp120.avi/293F         |             60 |           1 |        1.666667 |
| A2441FD6                       |             60 |           1 |        1.666667 |
| AE.A244 V1V2 Tags/293F         |             60 |           1 |        1.666667 |
| 1012_11.TC21D11gp120.avi       |             60 |           0 |        0.000000 |
| 1012_gp140C.avi/293F           |             60 |           0 |        0.000000 |
| 1086C gp140C_avi               |             60 |           0 |        0.000000 |
| 1086C_D7gp120.avi/293F         |             60 |           0 |        0.000000 |
| 1394C9_G1.D11gp120.avi         |             60 |           0 |        0.000000 |
| 1394C9_gp140C.avi/293F         |             60 |           0 |        0.000000 |
| 1428_gp140C.avi/293F           |             60 |           0 |        0.000000 |
| 9004S.gp140C.avi               |             60 |           0 |        0.000000 |
| BF1266_gp140C.avi/293F         |             60 |           0 |        0.000000 |
| C.1086C_V1_V2 Tags             |             60 |           0 |        0.000000 |
| Con 6 gp120/B                  |             60 |           0 |        0.000000 |
| Con S gp140 CFI                |             60 |           0 |        0.000000 |
| SF162.LS.gp140C                |             60 |           0 |        0.000000 |
| SHIVSF162P3.5gp140opt_avi/293F |             60 |           0 |        0.000000 |
| gp140 C97ZA fibritin           |             60 |           0 |        0.000000 |
| gp140 Mos1 fibritin            |             60 |           0 |        0.000000 |

## Visualizing the AUC values for peak immunity and pre-challenge time points:

<img src="Exploration_files/figure-gfm/aucdist, options-1.png"  style="display: block; margin: auto;" />

This histogram shows the distribution of SAS_AUC_22KT values - a summary
antibody response metric - for two key time points in our study:

- Visit 56: Represents the peak immunity time point.

- Visit 72: Represents the pre-challenge time point.

**Takeaways from the Plot:**

1.  Distributions are right-skewed. For both visits, a large number of
    AUC values are low or zero, indicating that for many (participant,
    analyte) pairs, the immune response (AUC) was minimal or
    undetectable. But a smaller number of measurements have very high
    AUC values, indicating strong responses in a subset of cases.

2.  Overall shape looks similar between visits - both visits show the
    same zero-inflated, right-skewed pattern.

3.  The right panel (Visit 72) has noticeably fewer total bars (lower
    counts) - since 12 samples are missing from the Sham group at Visit
    72.

**Potential implications:** Consider transformations before modeling.

## Longitudinal Trends for each animal

To explore subject-level antibody trajectories across visits.

<img src="Exploration_files/figure-gfm/longitudinaltrend-1.png" width="200%"  style="display: block; margin: auto;" />

**Takeaways from the Plot:**

1.  For nearly every analyte, antibody AUC drops from Week 56 to
    Week 72. This reflects a decreasing immune response over time -
    which is expected as the peak response after immunization naturally
    declines by the time of challenge.

2.  Animals are grouped by well (experimental groups or plate layouts),
    but the parallel trajectories suggest no dramatic well-specific
    differences - decline trends look similar across groups.

3.  Some analytes (e.g., gp41, gp140C, S gp140) show very high AUCs,
    indicating strong immunogenicity. Others (e.g., 2441FD, 4281FD) show
    low AUCs, suggesting weak or low-frequency responses. The steepness
    of decline also varies - some analytes show sharper drops, while
    others are relatively stable.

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
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ##  [1] knitr_1.50      lubridate_1.9.4 forcats_1.0.0   stringr_1.5.1  
    ##  [5] dplyr_1.1.4     purrr_1.0.4     readr_2.1.5     tidyr_1.3.1    
    ##  [9] tibble_3.3.0    ggplot2_3.5.2   tidyverse_2.0.0 readxl_1.4.5   
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] gtable_0.3.6       compiler_4.5.1     tidyselect_1.2.1   scales_1.4.0      
    ##  [5] yaml_2.3.10        fastmap_1.2.0      R6_2.6.1           labeling_0.4.3    
    ##  [9] generics_0.1.4     pillar_1.10.2      RColorBrewer_1.1-3 tzdb_0.5.0        
    ## [13] rlang_1.1.6        stringi_1.8.7      xfun_0.52          timechange_0.3.0  
    ## [17] cli_3.6.5          withr_3.0.2        magrittr_2.0.3     digest_0.6.37     
    ## [21] grid_4.5.1         rstudioapi_0.17.1  hms_1.1.3          lifecycle_1.0.4   
    ## [25] vctrs_0.6.5        evaluate_1.0.4     glue_1.8.0         farver_2.1.2      
    ## [29] cellranger_1.1.0   rmarkdown_2.29     tools_4.5.1        pkgconfig_2.0.3   
    ## [33] htmltools_0.5.8.1
