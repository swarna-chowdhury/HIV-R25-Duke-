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
library(survival)
library(dplyr)
library(purrr)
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
3.  Log10-transformed Fold rise: calculated as log10(FI_bkgd_new) at
    week 56 - log10(FI_bkgd_new) at baseline.
4.  Log10-transformed Fold decline: calculated as log10(FI_bkgd_new) at
    week 56 - log10(FI_bkgd_new) at week 72.

Proportional hazards assumptions will be checked using Schoenfeld
residuals.

To control for multiple testing, we will apply a False Discovery Rate
(FDR) adjustment using the Benjamini-Hochberg procedure separately for
each biomarker across the four exposure types, with a significance
threshold set at FDR-adjusted p \< 0.2.

``` r
pathtofile <- "/Users/schowdh7/Library/CloudStorage/Box-Box/Swarna Chowdhury_Summer2025/1_Data/Original/"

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

``` r
df_imputed <- readRDS("~/swarna-chowdhury-hiv-r25-2025/Data exploration/df_imputed.rds")
str(df_imputed)
```

    ## tibble [4,080 × 24] (S3: tbl_df/tbl/data.frame)
    ##  $ participantid       : chr [1:4080] "DECR" "DECR" "DECR" "DECR" ...
    ##  $ analyte             : chr [1:4080] "1012_11.TC21D11gp120.avi" "1012_gp140C.avi/293F" "1086C gp140C_avi" "1086C_D7gp120.avi/293F" ...
    ##  $ data_run_notebookno : chr [1:4080] "AHP-000093" "AHP-000093" "AHP-000093" "AHP-000093" ...
    ##  $ data_acquisitiondate: POSIXct[1:4080], format: "2023-05-16 21:27:00" "2023-05-16 21:27:00" ...
    ##  $ data_run_isotype    : chr [1:4080] "IgG" "IgG" "IgG" "IgG" ...
    ##  $ well                : chr [1:4080] "G1,H1" "G1,H1" "G1,H1" "G1,H1" ...
    ##  $ description         : chr [1:4080] "DECR,56,,PLA" "DECR,56,,PLA" "DECR,56,,PLA" "DECR,56,,PLA" ...
    ##  $ fibackground        : num [1:4080] 8701 28771 26408 20524 8459 ...
    ##  $ fibackgroundnegative: num [1:4080] 8657 28727 26363 20480 8415 ...
    ##  $ cv                  : num [1:4080] 0.03544 0.00721 0.00291 0.01628 0.01278 ...
    ##  $ visitid             : num [1:4080] 56 56 56 56 56 56 56 56 56 56 ...
    ##  $ dilution            : num [1:4080] 80 80 80 80 80 80 80 80 80 80 ...
    ##  $ FI_Bkgd_Neg_c       : num [1:4080] 8657 22000 22000 20480 8415 ...
    ##  $ FI_Bkgd_c           : num [1:4080] 8701 22000 22000 20524 8459 ...
    ##  $ Positivity_cutoff   : num [1:4080] 512 100 100 335 243 ...
    ##  $ positivity_1        : chr [1:4080] "positive" "positive" "positive" "positive" ...
    ##  $ SAS_AUC_22KT        : num [1:4080] 9608 22700 22730 21007 5247 ...
    ##  $ FI_bkgd_new         : num [1:4080] 8657 28727 26363 20480 8415 ...
    ##  $ log_FI_bkgd_new     : num [1:4080] 3.94 4.46 4.42 4.31 3.93 ...
    ##  $ log_AUC             : num [1:4080] 3.98 4.36 4.36 4.32 3.72 ...
    ##  $ log_fold_change     : num [1:4080] 1.94 3.1 2.77 2.47 2.17 ...
    ##  $ fold_type           : chr [1:4080] "rise" "rise" "rise" "rise" ...
    ##  $ imputed_auc         : num [1:4080] 0 0 0 0 0 0 0 0 0 0 ...
    ##  $ imputed_fold        : num [1:4080] 0 0 0 0 0 0 0 0 0 0 ...

``` r
str(df_nhp)
```

    ## tibble [72 × 7] (S3: tbl_df/tbl/data.frame)
    ##  $ Group           : num [1:72] 1 1 1 1 1 1 1 1 1 1 ...
    ##  $ Regimen         : chr [1:72] "Ad26 / Ad26" "Ad26 / Ad26" "Ad26 / Ad26" "Ad26 / Ad26" ...
    ##  $ animal_ID       : chr [1:72] "DECR" "DEGB" "DEGG" "DEGM" ...
    ##  $ timeToInfection : num [1:72] 1 2 1 5 1 1 3 3 5 1 ...
    ##  $ Uninfected      : num [1:72] 0 0 0 0 0 0 0 0 0 0 ...
    ##  $ timeToInfection2: num [1:72] 1 2 1 5 1 1 3 3 5 1 ...
    ##  $ infected        : num [1:72] 1 1 1 1 1 1 1 1 1 1 ...

``` r
# Merge timeToInfection2 and infected info into df_imputed
df_merged <- df_imputed %>%
  left_join(df_nhp %>% select(animal_ID, timeToInfection2, infected),
            by = c("participantid" = "animal_ID"))

# Define exposures with filters
exposures <- list(
  list(name = "log_AUC", visit = 56, label = "log_AUC_wk56"),
  list(name = "log_AUC", visit = 72, label = "log_AUC_wk72"),
  list(name = "log_fold_change", visit = 56, fold_type = "rise", label = "log_fold_rise"),
  list(name = "log_fold_change", visit = 72, fold_type = "decline", label = "log_fold_decline")
)

# List of 34 biomarkers
biomarkers <- unique(df_merged$analyte)

# Function to run Cox PH model
run_cox_model <- function(df, biomarker, exposure, visit_filter, fold_type_filter = NULL, label) {
  df_sub <- df %>%
    filter(analyte == biomarker, visitid == visit_filter)

  if (!is.null(fold_type_filter)) {
    df_sub <- df_sub %>% filter(fold_type == fold_type_filter)
  }

  # Build formula and fit
  model_formula <- as.formula(paste("Surv(timeToInfection2, infected) ~", exposure))
  cox_fit <- coxph(model_formula, data = df_sub)
  cox_summary <- summary(cox_fit)
  ph_test <- cox.zph(cox_fit)

  tibble(
    biomarker = biomarker,
    exposure = label,
    HR = cox_summary$conf.int[1, "exp(coef)"],
    CI_lower = cox_summary$conf.int[1, "lower .95"],
    CI_upper = cox_summary$conf.int[1, "upper .95"],
    p_value = cox_summary$coefficients[1, "Pr(>|z|)"],
    ph_p_value = ph_test$table[1, "p"]
  )
}


# Run models for all exposures and biomarkers
results <- map_dfr(
  exposures,
  function(exp_def) {
    map_dfr(
      biomarkers,
      ~ run_cox_model(df_merged, .x,
                      exposure = exp_def$name,
                      visit_filter = exp_def$visit,
                      fold_type_filter = exp_def$fold_type %||% NULL,
                      label = exp_def$label)
    )
  }
)

# Adjust for multiple testing (FDR) within each exposure
results <- results %>%
  group_by(biomarker) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         significant = p_adj < 0.2) %>%
  ungroup()


# Split results by exposure
results_split <- split(results, results$exposure)

# Display results
for (exp_label in names(results_split)) {
  cat("\n\n### Results for Exposure:", exp_label, "\n\n")
  print(
    kable(results_split[[exp_label]] %>%
            select(biomarker, HR, CI_lower, CI_upper, p_value, p_adj, significant, ph_p_value),
          digits = 3,
          caption = paste("Cox PH Results for", exp_label))
  )
}
```

    ## 
    ## 
    ## ### Results for Exposure: log_AUC_wk56 
    ## 
    ## 
    ## 
    ## Table: Cox PH Results for log_AUC_wk56
    ## 
    ## |biomarker                      |    HR| CI_lower| CI_upper| p_value| p_adj|significant | ph_p_value|
    ## |:------------------------------|-----:|--------:|--------:|-------:|-----:|:-----------|----------:|
    ## |1012_11.TC21D11gp120.avi       | 0.291|    0.081|    1.052|   0.060| 0.119|TRUE        |      0.867|
    ## |1012_gp140C.avi/293F           | 0.095|    0.010|    0.870|   0.037| 0.149|TRUE        |      0.992|
    ## |1086C gp140C_avi               | 0.091|    0.018|    0.465|   0.004| 0.016|TRUE        |      0.916|
    ## |1086C_D7gp120.avi/293F         | 0.126|    0.026|    0.596|   0.009| 0.036|TRUE        |      0.751|
    ## |1394C9_G1.D11gp120.avi         | 0.191|    0.063|    0.580|   0.004| 0.014|TRUE        |      0.552|
    ## |1394C9_gp140C.avi/293F         | 0.113|    0.027|    0.476|   0.003| 0.012|TRUE        |      0.849|
    ## |1428_D11gp120.avi/293F         | 0.813|    0.503|    1.314|   0.398| 0.398|FALSE       |      0.695|
    ## |1428_gp140C.avi/293F           | 0.228|    0.073|    0.714|   0.011| 0.045|TRUE        |      0.590|
    ## |14281FD6                       | 0.453|    0.279|    0.735|   0.001| 0.005|TRUE        |      0.631|
    ## |9004S.gp140C.avi               | 0.284|    0.103|    0.781|   0.015| 0.059|TRUE        |      0.354|
    ## |A2441FD6                       | 0.772|    0.465|    1.281|   0.316| 0.633|FALSE       |      0.457|
    ## |AE.A244 V1V2 Tags/293F         | 0.717|    0.480|    1.072|   0.105| 0.140|TRUE        |      0.154|
    ## |BF1266_gp140C.avi/293F         | 0.116|    0.026|    0.516|   0.005| 0.019|TRUE        |      0.905|
    ## |C.1086C_V1_V2 Tags             | 0.762|    0.515|    1.128|   0.174| 0.232|FALSE       |      0.558|
    ## |Con 6 gp120/B                  | 0.259|    0.080|    0.836|   0.024| 0.095|TRUE        |      0.965|
    ## |Con S gp140 CFI                | 0.031|    0.003|    0.338|   0.004| 0.017|TRUE        |      0.966|
    ## |gp140 C97ZA fibritin           | 0.205|    0.070|    0.601|   0.004| 0.016|TRUE        |      0.675|
    ## |gp140 Mos1 fibritin            | 0.076|    0.007|    0.787|   0.031| 0.123|TRUE        |      0.605|
    ## |gp41                           | 0.236|    0.093|    0.601|   0.002| 0.010|TRUE        |      0.332|
    ## |gp70_B.CaseA_V1_V2             | 0.535|    0.334|    0.857|   0.009| 0.019|TRUE        |      0.268|
    ## |gp70-001428.2.42 V1V2          | 0.492|    0.335|    0.724|   0.000| 0.001|TRUE        |      0.265|
    ## |gp70-1012.11.TC21.3257 V1V2    | 0.777|    0.512|    1.181|   0.238| 0.475|FALSE       |      0.340|
    ## |gp70-1394C9G1 V1V2             | 0.955|    0.736|    1.240|   0.732| 0.732|FALSE       |      0.735|
    ## |gp70-62357.14 V1V2             | 0.652|    0.483|    0.881|   0.005| 0.021|TRUE        |      0.875|
    ## |gp70-700010058 V1V2            | 0.620|    0.417|    0.920|   0.018| 0.035|TRUE        |      0.350|
    ## |gp70-9004SS_A3_4 V1V2          | 0.501|    0.338|    0.743|   0.001| 0.002|TRUE        |      0.357|
    ## |gp70-A244/PP V1V2              | 0.768|    0.529|    1.117|   0.167| 0.334|FALSE       |      0.177|
    ## |gp70-BF1266_431a_V1V2          | 0.856|    0.614|    1.193|   0.359| 0.549|FALSE       |      0.227|
    ## |gp70-Ce1086_B2 V1V2            | 0.774|    0.567|    1.058|   0.109| 0.217|FALSE       |      0.160|
    ## |gp70-RHPA4259.7 V1V2           | 0.905|    0.653|    1.253|   0.547| 0.829|FALSE       |      0.248|
    ## |SF162.LS.D11gp120C.avi/293F    | 0.541|    0.125|    2.351|   0.413| 0.776|FALSE       |      0.802|
    ## |SF162.LS.gp140C                | 0.049|    0.005|    0.494|   0.011| 0.042|TRUE        |      0.941|
    ## |SHIV-SF162P3 gp70 V1V2         | 0.837|    0.615|    1.138|   0.257| 0.373|FALSE       |      0.812|
    ## |SHIVSF162P3.5gp140opt_avi/293F | 0.072|    0.011|    0.484|   0.007| 0.027|TRUE        |      0.981|
    ## 
    ## 
    ## ### Results for Exposure: log_AUC_wk72 
    ## 
    ## 
    ## 
    ## Table: Cox PH Results for log_AUC_wk72
    ## 
    ## |biomarker                      |    HR| CI_lower| CI_upper| p_value| p_adj|significant | ph_p_value|
    ## |:------------------------------|-----:|--------:|--------:|-------:|-----:|:-----------|----------:|
    ## |1012_11.TC21D11gp120.avi       | 1.128|    0.378|    3.363|   0.829| 0.829|FALSE       |      0.141|
    ## |1012_gp140C.avi/293F           | 0.706|    0.222|    2.244|   0.555| 0.740|FALSE       |      0.246|
    ## |1086C gp140C_avi               | 0.379|    0.136|    1.059|   0.064| 0.128|TRUE        |      0.204|
    ## |1086C_D7gp120.avi/293F         | 0.647|    0.218|    1.915|   0.431| 0.575|FALSE       |      0.060|
    ## |1394C9_G1.D11gp120.avi         | 0.664|    0.215|    2.048|   0.476| 0.590|FALSE       |      0.016|
    ## |1394C9_gp140C.avi/293F         | 0.528|    0.194|    1.437|   0.211| 0.282|FALSE       |      0.068|
    ## |1428_D11gp120.avi/293F         | 0.577|    0.218|    1.522|   0.266| 0.398|FALSE       |      0.687|
    ## |1428_gp140C.avi/293F           | 0.568|    0.240|    1.341|   0.197| 0.393|FALSE       |      0.655|
    ## |14281FD6                       | 0.534|    0.293|    0.974|   0.041| 0.082|TRUE        |      0.610|
    ## |9004S.gp140C.avi               | 0.813|    0.474|    1.394|   0.451| 0.868|FALSE       |      0.643|
    ## |A2441FD6                       | 0.621|    0.308|    1.255|   0.185| 0.633|FALSE       |      0.844|
    ## |AE.A244 V1V2 Tags/293F         | 0.848|    0.553|    1.300|   0.449| 0.449|FALSE       |      0.359|
    ## |BF1266_gp140C.avi/293F         | 0.528|    0.187|    1.492|   0.229| 0.457|FALSE       |      0.168|
    ## |C.1086C_V1_V2 Tags             | 0.958|    0.615|    1.493|   0.850| 0.850|FALSE       |      0.102|
    ## |Con 6 gp120/B                  | 0.772|    0.318|    1.873|   0.568| 0.568|FALSE       |      0.354|
    ## |Con S gp140 CFI                | 0.425|    0.113|    1.595|   0.205| 0.409|FALSE       |      0.229|
    ## |gp140 C97ZA fibritin           | 0.491|    0.235|    1.025|   0.058| 0.115|TRUE        |      0.457|
    ## |gp140 Mos1 fibritin            | 0.604|    0.182|    1.999|   0.409| 0.545|FALSE       |      0.353|
    ## |gp41                           | 0.852|    0.485|    1.495|   0.576| 0.576|FALSE       |      0.800|
    ## |gp70_B.CaseA_V1_V2             | 0.888|    0.625|    1.262|   0.507| 0.507|FALSE       |      0.109|
    ## |gp70-001428.2.42 V1V2          | 0.822|    0.572|    1.182|   0.291| 0.296|FALSE       |      0.302|
    ## |gp70-1012.11.TC21.3257 V1V2    | 1.003|    0.663|    1.517|   0.990| 0.990|FALSE       |      0.401|
    ## |gp70-1394C9G1 V1V2             | 1.095|    0.848|    1.413|   0.489| 0.732|FALSE       |      0.511|
    ## |gp70-62357.14 V1V2             | 0.994|    0.713|    1.386|   0.973| 0.973|FALSE       |      0.127|
    ## |gp70-700010058 V1V2            | 0.979|    0.675|    1.421|   0.913| 0.913|FALSE       |      0.656|
    ## |gp70-9004SS_A3_4 V1V2          | 0.936|    0.662|    1.323|   0.707| 0.707|FALSE       |      0.706|
    ## |gp70-A244/PP V1V2              | 1.079|    0.792|    1.469|   0.631| 0.631|FALSE       |      0.993|
    ## |gp70-BF1266_431a_V1V2          | 0.929|    0.684|    1.261|   0.635| 0.635|FALSE       |      0.252|
    ## |gp70-Ce1086_B2 V1V2            | 1.135|    0.785|    1.642|   0.501| 0.501|FALSE       |      0.047|
    ## |gp70-RHPA4259.7 V1V2           | 0.934|    0.691|    1.263|   0.657| 0.829|FALSE       |      0.099|
    ## |SF162.LS.D11gp120C.avi/293F    | 0.561|    0.190|    1.655|   0.295| 0.776|FALSE       |      0.024|
    ## |SF162.LS.gp140C                | 0.561|    0.152|    2.075|   0.386| 0.772|FALSE       |      0.227|
    ## |SHIV-SF162P3 gp70 V1V2         | 1.047|    0.751|    1.460|   0.786| 0.786|FALSE       |      0.441|
    ## |SHIVSF162P3.5gp140opt_avi/293F | 0.699|    0.218|    2.240|   0.547| 0.729|FALSE       |      0.217|
    ## 
    ## 
    ## ### Results for Exposure: log_fold_decline 
    ## 
    ## 
    ## 
    ## Table: Cox PH Results for log_fold_decline
    ## 
    ## |biomarker                      |    HR| CI_lower| CI_upper| p_value| p_adj|significant | ph_p_value|
    ## |:------------------------------|-----:|--------:|--------:|-------:|-----:|:-----------|----------:|
    ## |1012_11.TC21D11gp120.avi       | 0.203|    0.053|    0.772|   0.019| 0.077|TRUE        |      0.119|
    ## |1012_gp140C.avi/293F           | 1.009|    0.246|    4.145|   0.990| 0.990|FALSE       |      0.161|
    ## |1086C gp140C_avi               | 2.771|    0.701|   10.963|   0.146| 0.195|TRUE        |      0.119|
    ## |1086C_D7gp120.avi/293F         | 0.687|    0.178|    2.647|   0.586| 0.586|FALSE       |      0.070|
    ## |1394C9_G1.D11gp120.avi         | 0.148|    0.036|    0.619|   0.009| 0.018|TRUE        |      0.039|
    ## |1394C9_gp140C.avi/293F         | 1.004|    0.294|    3.431|   0.995| 0.995|FALSE       |      0.041|
    ## |1428_D11gp120.avi/293F         | 0.253|    0.088|    0.725|   0.011| 0.042|TRUE        |      0.651|
    ## |1428_gp140C.avi/293F           | 1.338|    0.371|    4.818|   0.656| 0.656|FALSE       |      0.235|
    ## |14281FD6                       | 0.575|    0.309|    1.068|   0.080| 0.087|TRUE        |      0.288|
    ## |9004S.gp140C.avi               | 1.020|    0.498|    2.085|   0.958| 0.958|FALSE       |      0.708|
    ## |A2441FD6                       | 1.227|    0.700|    2.150|   0.476| 0.634|FALSE       |      0.301|
    ## |AE.A244 V1V2 Tags/293F         | 0.589|    0.329|    1.054|   0.074| 0.140|TRUE        |      0.745|
    ## |BF1266_gp140C.avi/293F         | 1.171|    0.311|    4.405|   0.816| 0.816|FALSE       |      0.068|
    ## |C.1086C_V1_V2 Tags             | 0.512|    0.264|    0.996|   0.049| 0.194|TRUE        |      0.205|
    ## |Con 6 gp120/B                  | 0.702|    0.256|    1.930|   0.494| 0.568|FALSE       |      0.837|
    ## |Con S gp140 CFI                | 1.689|    0.231|   12.349|   0.605| 0.807|FALSE       |      0.262|
    ## |gp140 C97ZA fibritin           | 2.210|    0.735|    6.648|   0.158| 0.158|TRUE        |      0.218|
    ## |gp140 Mos1 fibritin            | 1.457|    0.316|    6.713|   0.629| 0.629|FALSE       |      0.346|
    ## |gp41                           | 1.887|    0.673|    5.290|   0.227| 0.304|FALSE       |      0.846|
    ## |gp70_B.CaseA_V1_V2             | 0.656|    0.364|    1.184|   0.162| 0.216|FALSE       |      0.609|
    ## |gp70-001428.2.42 V1V2          | 0.737|    0.416|    1.306|   0.296| 0.296|FALSE       |      0.530|
    ## |gp70-1012.11.TC21.3257 V1V2    | 0.528|    0.297|    0.937|   0.029| 0.117|TRUE        |      0.494|
    ## |gp70-1394C9G1 V1V2             | 0.941|    0.685|    1.294|   0.709| 0.732|FALSE       |      0.668|
    ## |gp70-62357.14 V1V2             | 0.738|    0.492|    1.109|   0.144| 0.192|TRUE        |      0.388|
    ## |gp70-700010058 V1V2            | 0.796|    0.485|    1.307|   0.367| 0.489|FALSE       |      0.728|
    ## |gp70-9004SS_A3_4 V1V2          | 0.918|    0.606|    1.391|   0.688| 0.707|FALSE       |      0.944|
    ## |gp70-A244/PP V1V2              | 0.765|    0.482|    1.215|   0.257| 0.342|FALSE       |      0.281|
    ## |gp70-BF1266_431a_V1V2          | 0.808|    0.520|    1.256|   0.344| 0.549|FALSE       |      0.444|
    ## |gp70-Ce1086_B2 V1V2            | 0.665|    0.341|    1.294|   0.230| 0.306|FALSE       |      0.265|
    ## |gp70-RHPA4259.7 V1V2           | 0.950|    0.599|    1.508|   0.829| 0.829|FALSE       |      0.301|
    ## |SF162.LS.D11gp120C.avi/293F    | 0.827|    0.223|    3.062|   0.776| 0.776|FALSE       |      0.019|
    ## |SF162.LS.gp140C                | 1.401|    0.243|    8.084|   0.706| 0.830|FALSE       |      0.236|
    ## |SHIV-SF162P3 gp70 V1V2         | 0.481|    0.252|    0.916|   0.026| 0.104|TRUE        |      0.818|
    ## |SHIVSF162P3.5gp140opt_avi/293F | 0.885|    0.213|    3.676|   0.867| 0.867|FALSE       |      0.182|
    ## 
    ## 
    ## ### Results for Exposure: log_fold_rise 
    ## 
    ## 
    ## 
    ## Table: Cox PH Results for log_fold_rise
    ## 
    ## |biomarker                      |    HR| CI_lower| CI_upper| p_value| p_adj|significant | ph_p_value|
    ## |:------------------------------|-----:|--------:|--------:|-------:|-----:|:-----------|----------:|
    ## |1012_11.TC21D11gp120.avi       | 0.924|    0.636|    1.341|   0.676| 0.829|FALSE       |      0.100|
    ## |1012_gp140C.avi/293F           | 0.763|    0.491|    1.187|   0.231| 0.461|FALSE       |      0.858|
    ## |1086C gp140C_avi               | 0.857|    0.601|    1.221|   0.394| 0.394|FALSE       |      0.940|
    ## |1086C_D7gp120.avi/293F         | 0.681|    0.428|    1.085|   0.106| 0.212|FALSE       |      0.170|
    ## |1394C9_G1.D11gp120.avi         | 0.907|    0.637|    1.292|   0.590| 0.590|FALSE       |      0.145|
    ## |1394C9_gp140C.avi/293F         | 0.709|    0.463|    1.086|   0.114| 0.229|FALSE       |      0.727|
    ## |1428_D11gp120.avi/293F         | 0.854|    0.610|    1.195|   0.357| 0.398|FALSE       |      0.159|
    ## |1428_gp140C.avi/293F           | 0.911|    0.641|    1.293|   0.600| 0.656|FALSE       |      0.322|
    ## |14281FD6                       | 0.759|    0.554|    1.041|   0.087| 0.087|TRUE        |      0.376|
    ## |9004S.gp140C.avi               | 0.898|    0.564|    1.431|   0.651| 0.868|FALSE       |      0.805|
    ## |A2441FD6                       | 0.989|    0.742|    1.318|   0.942| 0.942|FALSE       |      0.264|
    ## |AE.A244 V1V2 Tags/293F         | 0.696|    0.521|    0.929|   0.014| 0.056|TRUE        |      0.320|
    ## |BF1266_gp140C.avi/293F         | 0.835|    0.570|    1.223|   0.355| 0.474|FALSE       |      0.692|
    ## |C.1086C_V1_V2 Tags             | 0.800|    0.602|    1.063|   0.124| 0.232|FALSE       |      0.289|
    ## |Con 6 gp120/B                  | 0.694|    0.461|    1.045|   0.080| 0.160|TRUE        |      0.215|
    ## |Con S gp140 CFI                | 0.962|    0.650|    1.425|   0.848| 0.848|FALSE       |      0.174|
    ## |gp140 C97ZA fibritin           | 0.738|    0.521|    1.045|   0.087| 0.115|TRUE        |      0.796|
    ## |gp140 Mos1 fibritin            | 0.830|    0.547|    1.259|   0.380| 0.545|FALSE       |      0.558|
    ## |gp41                           | 0.679|    0.362|    1.274|   0.228| 0.304|FALSE       |      0.641|
    ## |gp70_B.CaseA_V1_V2             | 0.756|    0.615|    0.930|   0.008| 0.019|TRUE        |      0.630|
    ## |gp70-001428.2.42 V1V2          | 0.814|    0.641|    1.035|   0.093| 0.185|TRUE        |      0.624|
    ## |gp70-1012.11.TC21.3257 V1V2    | 0.897|    0.705|    1.142|   0.378| 0.504|FALSE       |      0.924|
    ## |gp70-1394C9G1 V1V2             | 0.963|    0.798|    1.161|   0.693| 0.732|FALSE       |      0.524|
    ## |gp70-62357.14 V1V2             | 0.758|    0.600|    0.958|   0.020| 0.041|TRUE        |      0.899|
    ## |gp70-700010058 V1V2            | 0.744|    0.595|    0.931|   0.010| 0.035|TRUE        |      0.818|
    ## |gp70-9004SS_A3_4 V1V2          | 0.691|    0.526|    0.909|   0.008| 0.016|TRUE        |      0.320|
    ## |gp70-A244/PP V1V2              | 0.839|    0.671|    1.050|   0.125| 0.334|FALSE       |      0.117|
    ## |gp70-BF1266_431a_V1V2          | 0.895|    0.687|    1.166|   0.412| 0.549|FALSE       |      0.275|
    ## |gp70-Ce1086_B2 V1V2            | 0.754|    0.574|    0.989|   0.041| 0.166|TRUE        |      0.107|
    ## |gp70-RHPA4259.7 V1V2           | 0.820|    0.655|    1.027|   0.084| 0.337|FALSE       |      0.696|
    ## |SF162.LS.D11gp120C.avi/293F    | 1.086|    0.764|    1.546|   0.645| 0.776|FALSE       |      0.738|
    ## |SF162.LS.gp140C                | 1.041|    0.720|    1.506|   0.830| 0.830|FALSE       |      0.478|
    ## |SHIV-SF162P3 gp70 V1V2         | 0.878|    0.694|    1.112|   0.280| 0.373|FALSE       |      0.705|
    ## |SHIVSF162P3.5gp140opt_avi/293F | 0.834|    0.578|    1.203|   0.331| 0.662|FALSE       |      0.964|
