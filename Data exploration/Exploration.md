Data Exploration
================
Swarna Chowdhury
May 20, 2025

Head of the data:

``` r
library(tidyverse)
```

    ## ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ## ✔ dplyr     1.1.4     ✔ readr     2.1.5
    ## ✔ forcats   1.0.0     ✔ stringr   1.5.1
    ## ✔ ggplot2   3.5.1     ✔ tibble    3.2.1
    ## ✔ lubridate 1.9.3     ✔ tidyr     1.3.1
    ## ✔ purrr     1.0.2     
    ## ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ## ✖ dplyr::filter() masks stats::filter()
    ## ✖ dplyr::lag()    masks stats::lag()
    ## ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
library(knitr)
df_bama %>% head() %>% as.data.frame()
```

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

Summary of each variables in the data:

``` r
df_bama %>% summary()
```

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
    ##  Length:42166       Min.   :    3.49  
    ##  Class :character   1st Qu.:  250.56  
    ##  Mode  :character   Median : 3451.43  
    ##                     Mean   : 8876.67  
    ##                     3rd Qu.:14944.20  
    ##                     Max.   :58850.04  
    ##                     NA's   :35532

Count of missing values per variable:

``` r
sapply(df_bama, function(x) sum(is.na(x)))
```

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

Count of missing values of each biomarker for peak immunity and
pre-challenge time points:

``` r
# Filter visits
df_filtered <- df_bama %>%
  filter(visitid %in% c(56, 72))

# Summarize missingness function
summarize_missing <- function(data, week) {
  data %>%
    filter(visitid == week) %>%
    group_by(analyte) %>%
    summarise(
      missing_AUC = sum(is.na(SAS_AUC_22KT)),
      missing_Positivity_cutoff = sum(is.na(Positivity_cutoff)),
      missing_positivity1 = sum(is.na(positivity_1)),
      total_n = n(),
      .groups = "drop"
    ) %>%
    arrange(desc(missing_AUC))
}

# Separate tables
missing_week56 <- summarize_missing(df_filtered, 56)
missing_week72 <- summarize_missing(df_filtered, 72)

kable(missing_week56, caption = "Missing values per analyte at Week 56 (Peak Immunity)")
```

| analyte | missing_AUC | missing_Positivity_cutoff | missing_positivity1 | total_n |
|:---|---:|---:|---:|---:|
| 1012_11.TC21D11gp120.avi | 360 | 360 | 360 | 432 |
| 1012_gp140C.avi/293F | 360 | 360 | 360 | 432 |
| 1086C gp140C_avi | 360 | 360 | 360 | 432 |
| 1086C_D7gp120.avi/293F | 360 | 360 | 360 | 432 |
| 1394C9_G1.D11gp120.avi | 360 | 360 | 360 | 432 |
| 1394C9_gp140C.avi/293F | 360 | 360 | 360 | 432 |
| 1428_gp140C.avi/293F | 360 | 360 | 360 | 432 |
| 9004S.gp140C.avi | 360 | 360 | 360 | 432 |
| BF1266_gp140C.avi/293F | 360 | 360 | 360 | 432 |
| C.1086C_V1_V2 Tags | 360 | 360 | 360 | 432 |
| Con 6 gp120/B | 360 | 360 | 360 | 432 |
| Con S gp140 CFI | 360 | 360 | 360 | 432 |
| SF162.LS.gp140C | 360 | 360 | 360 | 432 |
| SHIVSF162P3.5gp140opt_avi/293F | 360 | 360 | 360 | 432 |
| gp140 C97ZA fibritin | 360 | 360 | 360 | 432 |
| gp140 Mos1 fibritin | 360 | 360 | 360 | 432 |
| 14281FD6 | 355 | 355 | 355 | 426 |
| 1428_D11gp120.avi/293F | 355 | 355 | 355 | 426 |
| A2441FD6 | 355 | 355 | 355 | 426 |
| AE.A244 V1V2 Tags/293F | 355 | 355 | 355 | 426 |
| SF162.LS.D11gp120C.avi/293F | 350 | 350 | 350 | 420 |
| gp41 | 345 | 345 | 345 | 414 |
| gp70-001428.2.42 V1V2 | 320 | 320 | 320 | 384 |
| gp70-700010058 V1V2 | 320 | 320 | 320 | 384 |
| gp70-Ce1086_B2 V1V2 | 320 | 320 | 320 | 384 |
| SHIV-SF162P3 gp70 V1V2 | 315 | 315 | 315 | 378 |
| gp70-1012.11.TC21.3257 V1V2 | 315 | 315 | 315 | 378 |
| gp70-62357.14 V1V2 | 315 | 315 | 315 | 378 |
| gp70-9004SS_A3_4 V1V2 | 315 | 315 | 315 | 378 |
| gp70-BF1266_431a_V1V2 | 315 | 315 | 315 | 378 |
| gp70-RHPA4259.7 V1V2 | 315 | 315 | 315 | 378 |
| gp70_B.CaseA_V1_V2 | 315 | 315 | 315 | 378 |
| gp70-A244/PP V1V2 | 305 | 305 | 305 | 366 |
| gp70-1394C9G1 V1V2 | 300 | 300 | 300 | 360 |

Missing values per analyte at Week 56 (Peak Immunity)

``` r
kable(missing_week72, caption = "Missing values per analyte at Week 72 (Pre-Challenge)")
```

| analyte | missing_AUC | missing_Positivity_cutoff | missing_positivity1 | total_n |
|:---|---:|---:|---:|---:|
| 1012_11.TC21D11gp120.avi | 300 | 300 | 300 | 360 |
| 1012_gp140C.avi/293F | 300 | 300 | 300 | 360 |
| 1086C gp140C_avi | 300 | 300 | 300 | 360 |
| 1086C_D7gp120.avi/293F | 300 | 300 | 300 | 360 |
| 1394C9_G1.D11gp120.avi | 300 | 300 | 300 | 360 |
| 1394C9_gp140C.avi/293F | 300 | 300 | 300 | 360 |
| 1428_gp140C.avi/293F | 300 | 300 | 300 | 360 |
| 9004S.gp140C.avi | 300 | 300 | 300 | 360 |
| BF1266_gp140C.avi/293F | 300 | 300 | 300 | 360 |
| C.1086C_V1_V2 Tags | 300 | 300 | 300 | 360 |
| Con 6 gp120/B | 300 | 300 | 300 | 360 |
| Con S gp140 CFI | 300 | 300 | 300 | 360 |
| SF162.LS.gp140C | 300 | 300 | 300 | 360 |
| SHIVSF162P3.5gp140opt_avi/293F | 300 | 300 | 300 | 360 |
| gp140 C97ZA fibritin | 300 | 300 | 300 | 360 |
| gp140 Mos1 fibritin | 300 | 300 | 300 | 360 |
| 14281FD6 | 295 | 295 | 295 | 354 |
| 1428_D11gp120.avi/293F | 295 | 295 | 295 | 354 |
| A2441FD6 | 295 | 295 | 295 | 354 |
| AE.A244 V1V2 Tags/293F | 295 | 295 | 295 | 354 |
| SF162.LS.D11gp120C.avi/293F | 290 | 290 | 290 | 348 |
| gp41 | 285 | 285 | 285 | 342 |
| SHIV-SF162P3 gp70 V1V2 | 265 | 265 | 265 | 318 |
| gp70-001428.2.42 V1V2 | 265 | 265 | 265 | 318 |
| gp70-1012.11.TC21.3257 V1V2 | 265 | 265 | 265 | 318 |
| gp70-62357.14 V1V2 | 265 | 265 | 265 | 318 |
| gp70-700010058 V1V2 | 265 | 265 | 265 | 318 |
| gp70-9004SS_A3_4 V1V2 | 265 | 265 | 265 | 318 |
| gp70-BF1266_431a_V1V2 | 265 | 265 | 265 | 318 |
| gp70-Ce1086_B2 V1V2 | 265 | 265 | 265 | 318 |
| gp70-RHPA4259.7 V1V2 | 265 | 265 | 265 | 318 |
| gp70_B.CaseA_V1_V2 | 265 | 265 | 265 | 318 |
| gp70-A244/PP V1V2 | 260 | 260 | 260 | 312 |
| gp70-1394C9G1 V1V2 | 250 | 250 | 250 | 300 |

Missing values per analyte at Week 72 (Pre-Challenge)
