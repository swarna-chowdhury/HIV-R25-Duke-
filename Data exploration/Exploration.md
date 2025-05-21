Data Exploration
================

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
    ##  Length:42166       Min.   :    3.49  
    ##  Class :character   1st Qu.:  250.56  
    ##  Mode  :character   Median : 3451.43  
    ##                     Mean   : 8876.67  
    ##                     3rd Qu.:14944.20  
    ##                     Max.   :58850.04  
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

## Count of missing values for each biomarker at peak immunity:

| analyte | missing_AUC | missing_Positivity_cutoff | missing_positivity1 | percent_missing_AUC | total_n |
|:---|---:|---:|---:|---:|---:|
| 1012_11.TC21D11gp120.avi | 360 | 360 | 360 | 83.33333 | 432 |
| 1012_gp140C.avi/293F | 360 | 360 | 360 | 83.33333 | 432 |
| 1086C gp140C_avi | 360 | 360 | 360 | 83.33333 | 432 |
| 1086C_D7gp120.avi/293F | 360 | 360 | 360 | 83.33333 | 432 |
| 1394C9_G1.D11gp120.avi | 360 | 360 | 360 | 83.33333 | 432 |
| 1394C9_gp140C.avi/293F | 360 | 360 | 360 | 83.33333 | 432 |
| 1428_gp140C.avi/293F | 360 | 360 | 360 | 83.33333 | 432 |
| 9004S.gp140C.avi | 360 | 360 | 360 | 83.33333 | 432 |
| BF1266_gp140C.avi/293F | 360 | 360 | 360 | 83.33333 | 432 |
| C.1086C_V1_V2 Tags | 360 | 360 | 360 | 83.33333 | 432 |
| Con 6 gp120/B | 360 | 360 | 360 | 83.33333 | 432 |
| Con S gp140 CFI | 360 | 360 | 360 | 83.33333 | 432 |
| SF162.LS.gp140C | 360 | 360 | 360 | 83.33333 | 432 |
| SHIVSF162P3.5gp140opt_avi/293F | 360 | 360 | 360 | 83.33333 | 432 |
| gp140 C97ZA fibritin | 360 | 360 | 360 | 83.33333 | 432 |
| gp140 Mos1 fibritin | 360 | 360 | 360 | 83.33333 | 432 |
| 14281FD6 | 355 | 355 | 355 | 83.33333 | 426 |
| 1428_D11gp120.avi/293F | 355 | 355 | 355 | 83.33333 | 426 |
| A2441FD6 | 355 | 355 | 355 | 83.33333 | 426 |
| AE.A244 V1V2 Tags/293F | 355 | 355 | 355 | 83.33333 | 426 |
| SF162.LS.D11gp120C.avi/293F | 350 | 350 | 350 | 83.33333 | 420 |
| gp41 | 345 | 345 | 345 | 83.33333 | 414 |
| gp70-001428.2.42 V1V2 | 320 | 320 | 320 | 83.33333 | 384 |
| gp70-700010058 V1V2 | 320 | 320 | 320 | 83.33333 | 384 |
| gp70-Ce1086_B2 V1V2 | 320 | 320 | 320 | 83.33333 | 384 |
| SHIV-SF162P3 gp70 V1V2 | 315 | 315 | 315 | 83.33333 | 378 |
| gp70-1012.11.TC21.3257 V1V2 | 315 | 315 | 315 | 83.33333 | 378 |
| gp70-62357.14 V1V2 | 315 | 315 | 315 | 83.33333 | 378 |
| gp70-9004SS_A3_4 V1V2 | 315 | 315 | 315 | 83.33333 | 378 |
| gp70-BF1266_431a_V1V2 | 315 | 315 | 315 | 83.33333 | 378 |
| gp70-RHPA4259.7 V1V2 | 315 | 315 | 315 | 83.33333 | 378 |
| gp70_B.CaseA_V1_V2 | 315 | 315 | 315 | 83.33333 | 378 |
| gp70-A244/PP V1V2 | 305 | 305 | 305 | 83.33333 | 366 |
| gp70-1394C9G1 V1V2 | 300 | 300 | 300 | 83.33333 | 360 |

## Count of missing values for each biomarker at pre-challenge:

| analyte | missing_AUC | missing_Positivity_cutoff | missing_positivity1 | percent_missing_AUC | total_n |
|:---|---:|---:|---:|---:|---:|
| 1012_11.TC21D11gp120.avi | 300 | 300 | 300 | 83.33333 | 360 |
| 1012_gp140C.avi/293F | 300 | 300 | 300 | 83.33333 | 360 |
| 1086C gp140C_avi | 300 | 300 | 300 | 83.33333 | 360 |
| 1086C_D7gp120.avi/293F | 300 | 300 | 300 | 83.33333 | 360 |
| 1394C9_G1.D11gp120.avi | 300 | 300 | 300 | 83.33333 | 360 |
| 1394C9_gp140C.avi/293F | 300 | 300 | 300 | 83.33333 | 360 |
| 1428_gp140C.avi/293F | 300 | 300 | 300 | 83.33333 | 360 |
| 9004S.gp140C.avi | 300 | 300 | 300 | 83.33333 | 360 |
| BF1266_gp140C.avi/293F | 300 | 300 | 300 | 83.33333 | 360 |
| C.1086C_V1_V2 Tags | 300 | 300 | 300 | 83.33333 | 360 |
| Con 6 gp120/B | 300 | 300 | 300 | 83.33333 | 360 |
| Con S gp140 CFI | 300 | 300 | 300 | 83.33333 | 360 |
| SF162.LS.gp140C | 300 | 300 | 300 | 83.33333 | 360 |
| SHIVSF162P3.5gp140opt_avi/293F | 300 | 300 | 300 | 83.33333 | 360 |
| gp140 C97ZA fibritin | 300 | 300 | 300 | 83.33333 | 360 |
| gp140 Mos1 fibritin | 300 | 300 | 300 | 83.33333 | 360 |
| 14281FD6 | 295 | 295 | 295 | 83.33333 | 354 |
| 1428_D11gp120.avi/293F | 295 | 295 | 295 | 83.33333 | 354 |
| A2441FD6 | 295 | 295 | 295 | 83.33333 | 354 |
| AE.A244 V1V2 Tags/293F | 295 | 295 | 295 | 83.33333 | 354 |
| SF162.LS.D11gp120C.avi/293F | 290 | 290 | 290 | 83.33333 | 348 |
| gp41 | 285 | 285 | 285 | 83.33333 | 342 |
| SHIV-SF162P3 gp70 V1V2 | 265 | 265 | 265 | 83.33333 | 318 |
| gp70-001428.2.42 V1V2 | 265 | 265 | 265 | 83.33333 | 318 |
| gp70-1012.11.TC21.3257 V1V2 | 265 | 265 | 265 | 83.33333 | 318 |
| gp70-62357.14 V1V2 | 265 | 265 | 265 | 83.33333 | 318 |
| gp70-700010058 V1V2 | 265 | 265 | 265 | 83.33333 | 318 |
| gp70-9004SS_A3_4 V1V2 | 265 | 265 | 265 | 83.33333 | 318 |
| gp70-BF1266_431a_V1V2 | 265 | 265 | 265 | 83.33333 | 318 |
| gp70-Ce1086_B2 V1V2 | 265 | 265 | 265 | 83.33333 | 318 |
| gp70-RHPA4259.7 V1V2 | 265 | 265 | 265 | 83.33333 | 318 |
| gp70_B.CaseA_V1_V2 | 265 | 265 | 265 | 83.33333 | 318 |
| gp70-A244/PP V1V2 | 260 | 260 | 260 | 83.33333 | 312 |
| gp70-1394C9G1 V1V2 | 250 | 250 | 250 | 83.33333 | 300 |

## Count of missing values per visit

| visitid | missing_auc | total | percent_missing |
|--------:|------------:|------:|----------------:|
|       3 |        2362 |  2362 |       100.00000 |
|      28 |       11810 | 14172 |        83.33333 |
|      56 |       11645 | 13974 |        83.33333 |
|      72 |        9715 | 11658 |        83.33333 |

## Count of missing values per participant

| participantid | missing_auc | total | percent_missing |
|:--------------|------------:|------:|----------------:|
| DF05          |         314 |   370 |        84.86486 |
| DEWW          |         374 |   442 |        84.61538 |
| DEXA          |         374 |   442 |        84.61538 |
| DEXB          |         374 |   442 |        84.61538 |
| DEZI          |         374 |   442 |        84.61538 |
| DEZP          |         374 |   442 |        84.61538 |
| DF10          |         374 |   442 |        84.61538 |
| DF16          |         363 |   429 |        84.61538 |
| DF25          |         374 |   442 |        84.61538 |
| DF88          |         374 |   442 |        84.61538 |
| DFIX          |         374 |   442 |        84.61538 |
| DFIZ          |         374 |   442 |        84.61538 |
| DEJE          |         439 |   520 |        84.42308 |
| DEVA          |         484 |   574 |        84.32056 |
| DECR          |         544 |   646 |        84.21053 |
| DEGB          |         528 |   627 |        84.21053 |
| DEGG          |         544 |   646 |        84.21053 |
| DEGM          |         352 |   418 |        84.21053 |
| DEGT          |         544 |   646 |        84.21053 |
| DEGV          |         544 |   646 |        84.21053 |
| DEHK          |         544 |   646 |        84.21053 |
| DEHL          |         544 |   646 |        84.21053 |
| DEIC          |         544 |   646 |        84.21053 |
| DEIF          |         544 |   646 |        84.21053 |
| DEIJ          |         544 |   646 |        84.21053 |
| DEIL          |         544 |   646 |        84.21053 |
| DEJA          |         544 |   646 |        84.21053 |
| DEJG          |         528 |   627 |        84.21053 |
| DEKF          |         544 |   646 |        84.21053 |
| DEKG          |         544 |   646 |        84.21053 |
| DELM          |         544 |   646 |        84.21053 |
| DEM5          |         544 |   646 |        84.21053 |
| DEMN          |         544 |   646 |        84.21053 |
| DEMP          |         544 |   646 |        84.21053 |
| DEMX          |         544 |   646 |        84.21053 |
| DEMZ          |         544 |   646 |        84.21053 |
| DENA          |         544 |   646 |        84.21053 |
| DENB          |         544 |   646 |        84.21053 |
| DENH          |         528 |   627 |        84.21053 |
| DENJ          |         272 |   323 |        84.21053 |
| DENL          |         544 |   646 |        84.21053 |
| DENM          |         528 |   627 |        84.21053 |
| DEPK          |         544 |   646 |        84.21053 |
| DETF          |         544 |   646 |        84.21053 |
| DETG          |         544 |   646 |        84.21053 |
| DETI          |         352 |   418 |        84.21053 |
| DETJ          |         352 |   418 |        84.21053 |
| DETK          |         544 |   646 |        84.21053 |
| DETM          |         528 |   627 |        84.21053 |
| DETT          |         352 |   418 |        84.21053 |
| DETV          |         352 |   418 |        84.21053 |
| DETW          |         544 |   646 |        84.21053 |
| DEVB          |         544 |   646 |        84.21053 |
| DEVC          |         528 |   627 |        84.21053 |
| DEVD          |         544 |   646 |        84.21053 |
| DEWE          |         544 |   646 |        84.21053 |
| DEWF          |         544 |   646 |        84.21053 |
| DEWM          |         544 |   646 |        84.21053 |
| DEWN          |         544 |   646 |        84.21053 |
| DFBA          |         544 |   646 |        84.21053 |
| DFBE          |         544 |   646 |        84.21053 |
| DFBX          |         544 |   646 |        84.21053 |
| DFCJ          |         544 |   646 |        84.21053 |
| DFFZ          |         528 |   627 |        84.21053 |
| DFHE          |         544 |   646 |        84.21053 |
| DFHV          |         544 |   646 |        84.21053 |
| DFIB          |         544 |   646 |        84.21053 |
| DFII          |         544 |   646 |        84.21053 |
| MH3           |         544 |   646 |        84.21053 |
| MHD           |         544 |   646 |        84.21053 |
| MIM           |         528 |   627 |        84.21053 |
| MLC           |         544 |   646 |        84.21053 |
