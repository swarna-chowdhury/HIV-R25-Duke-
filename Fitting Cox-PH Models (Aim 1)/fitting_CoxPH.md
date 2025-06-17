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
    logHR = cox_summary$coefficients[1, "coef"],
    CI_lower = confint(cox_fit)[1,1],
    CI_upper = confint(cox_fit)[1,2],
    p_value = cox_summary$coefficients[1, "Pr(>|z|)"],
    ph_p_value = ph_test[[1]][1,"p"],
    coxph_asssumption = ifelse(ph_p_value>0.05, "Holds", "Doesn't hold")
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
  print(
    kable(results_split[[exp_label]] %>%
            select(biomarker, logHR, CI_lower, CI_upper, p_value, p_adj, significant, ph_p_value, coxph_asssumption),
          digits = 3,
          caption = paste("Cox PH Results for", exp_label))
  )
}
```

    ## 
    ## 
    ## Table: Cox PH Results for log_AUC_wk56
    ## 
    ## |biomarker                      |  logHR| CI_lower| CI_upper| p_value| p_adj|significant | ph_p_value|coxph_asssumption |
    ## |:------------------------------|------:|--------:|--------:|-------:|-----:|:-----------|----------:|:-----------------|
    ## |1012_11.TC21D11gp120.avi       | -1.234|   -2.519|    0.051|   0.060| 0.119|TRUE        |      0.867|Holds             |
    ## |1012_gp140C.avi/293F           | -2.351|   -4.563|   -0.139|   0.037| 0.149|TRUE        |      0.992|Holds             |
    ## |1086C gp140C_avi               | -2.393|   -4.019|   -0.767|   0.004| 0.016|TRUE        |      0.916|Holds             |
    ## |1086C_D7gp120.avi/293F         | -2.075|   -3.634|   -0.517|   0.009| 0.036|TRUE        |      0.751|Holds             |
    ## |1394C9_G1.D11gp120.avi         | -1.658|   -2.772|   -0.544|   0.004| 0.014|TRUE        |      0.552|Holds             |
    ## |1394C9_gp140C.avi/293F         | -2.182|   -3.623|   -0.742|   0.003| 0.012|TRUE        |      0.849|Holds             |
    ## |1428_D11gp120.avi/293F         | -0.207|   -0.687|    0.273|   0.398| 0.398|FALSE       |      0.695|Holds             |
    ## |1428_gp140C.avi/293F           | -1.480|   -2.624|   -0.337|   0.011| 0.045|TRUE        |      0.590|Holds             |
    ## |14281FD6                       | -0.792|   -1.275|   -0.308|   0.001| 0.005|TRUE        |      0.631|Holds             |
    ## |9004S.gp140C.avi               | -1.258|   -2.270|   -0.247|   0.015| 0.059|TRUE        |      0.354|Holds             |
    ## |A2441FD6                       | -0.259|   -0.766|    0.248|   0.316| 0.633|FALSE       |      0.457|Holds             |
    ## |AE.A244 V1V2 Tags/293F         | -0.332|   -0.733|    0.069|   0.105| 0.140|TRUE        |      0.154|Holds             |
    ## |BF1266_gp140C.avi/293F         | -2.158|   -3.654|   -0.661|   0.005| 0.019|TRUE        |      0.905|Holds             |
    ## |C.1086C_V1_V2 Tags             | -0.271|   -0.663|    0.120|   0.174| 0.232|FALSE       |      0.558|Holds             |
    ## |Con 6 gp120/B                  | -1.351|   -2.523|   -0.180|   0.024| 0.095|TRUE        |      0.965|Holds             |
    ## |Con S gp140 CFI                | -3.470|   -5.855|   -1.086|   0.004| 0.017|TRUE        |      0.966|Holds             |
    ## |gp140 C97ZA fibritin           | -1.587|   -2.665|   -0.509|   0.004| 0.016|TRUE        |      0.675|Holds             |
    ## |gp140 Mos1 fibritin            | -2.581|   -4.922|   -0.240|   0.031| 0.123|TRUE        |      0.605|Holds             |
    ## |gp41                           | -1.442|   -2.375|   -0.509|   0.002| 0.010|TRUE        |      0.332|Holds             |
    ## |gp70_B.CaseA_V1_V2             | -0.626|   -1.098|   -0.155|   0.009| 0.019|TRUE        |      0.268|Holds             |
    ## |gp70-001428.2.42 V1V2          | -0.708|   -1.094|   -0.322|   0.000| 0.001|TRUE        |      0.265|Holds             |
    ## |gp70-1012.11.TC21.3257 V1V2    | -0.252|   -0.670|    0.166|   0.238| 0.475|FALSE       |      0.340|Holds             |
    ## |gp70-1394C9G1 V1V2             | -0.046|   -0.307|    0.215|   0.732| 0.732|FALSE       |      0.735|Holds             |
    ## |gp70-62357.14 V1V2             | -0.428|   -0.728|   -0.127|   0.005| 0.021|TRUE        |      0.875|Holds             |
    ## |gp70-700010058 V1V2            | -0.479|   -0.874|   -0.083|   0.018| 0.035|TRUE        |      0.350|Holds             |
    ## |gp70-9004SS_A3_4 V1V2          | -0.692|   -1.086|   -0.298|   0.001| 0.002|TRUE        |      0.357|Holds             |
    ## |gp70-A244/PP V1V2              | -0.264|   -0.637|    0.110|   0.167| 0.334|FALSE       |      0.177|Holds             |
    ## |gp70-BF1266_431a_V1V2          | -0.155|   -0.488|    0.177|   0.359| 0.549|FALSE       |      0.227|Holds             |
    ## |gp70-Ce1086_B2 V1V2            | -0.256|   -0.568|    0.057|   0.109| 0.217|FALSE       |      0.160|Holds             |
    ## |gp70-RHPA4259.7 V1V2           | -0.100|   -0.427|    0.226|   0.547| 0.829|FALSE       |      0.248|Holds             |
    ## |SF162.LS.D11gp120C.avi/293F    | -0.614|   -2.082|    0.855|   0.413| 0.776|FALSE       |      0.802|Holds             |
    ## |SF162.LS.gp140C                | -3.015|   -5.324|   -0.705|   0.011| 0.042|TRUE        |      0.941|Holds             |
    ## |SHIV-SF162P3 gp70 V1V2         | -0.178|   -0.486|    0.130|   0.257| 0.373|FALSE       |      0.812|Holds             |
    ## |SHIVSF162P3.5gp140opt_avi/293F | -2.624|   -4.522|   -0.726|   0.007| 0.027|TRUE        |      0.981|Holds             |
    ## 
    ## 
    ## Table: Cox PH Results for log_AUC_wk72
    ## 
    ## |biomarker                      |  logHR| CI_lower| CI_upper| p_value| p_adj|significant | ph_p_value|coxph_asssumption |
    ## |:------------------------------|------:|--------:|--------:|-------:|-----:|:-----------|----------:|:-----------------|
    ## |1012_11.TC21D11gp120.avi       |  0.121|   -0.972|    1.213|   0.829| 0.829|FALSE       |      0.141|Holds             |
    ## |1012_gp140C.avi/293F           | -0.349|   -1.505|    0.808|   0.555| 0.740|FALSE       |      0.246|Holds             |
    ## |1086C gp140C_avi               | -0.969|   -1.996|    0.057|   0.064| 0.128|TRUE        |      0.204|Holds             |
    ## |1086C_D7gp120.avi/293F         | -0.436|   -1.522|    0.650|   0.431| 0.575|FALSE       |      0.060|Holds             |
    ## |1394C9_G1.D11gp120.avi         | -0.409|   -1.535|    0.717|   0.476| 0.590|FALSE       |      0.016|Doesn't hold      |
    ## |1394C9_gp140C.avi/293F         | -0.638|   -1.639|    0.362|   0.211| 0.282|FALSE       |      0.068|Holds             |
    ## |1428_D11gp120.avi/293F         | -0.551|   -1.521|    0.420|   0.266| 0.398|FALSE       |      0.687|Holds             |
    ## |1428_gp140C.avi/293F           | -0.566|   -1.426|    0.293|   0.197| 0.393|FALSE       |      0.655|Holds             |
    ## |14281FD6                       | -0.627|   -1.229|   -0.026|   0.041| 0.082|TRUE        |      0.610|Holds             |
    ## |9004S.gp140C.avi               | -0.207|   -0.746|    0.332|   0.451| 0.868|FALSE       |      0.643|Holds             |
    ## |A2441FD6                       | -0.476|   -1.179|    0.227|   0.185| 0.633|FALSE       |      0.844|Holds             |
    ## |AE.A244 V1V2 Tags/293F         | -0.165|   -0.593|    0.262|   0.449| 0.449|FALSE       |      0.359|Holds             |
    ## |BF1266_gp140C.avi/293F         | -0.638|   -1.676|    0.400|   0.229| 0.457|FALSE       |      0.168|Holds             |
    ## |C.1086C_V1_V2 Tags             | -0.043|   -0.486|    0.401|   0.850| 0.850|FALSE       |      0.102|Holds             |
    ## |Con 6 gp120/B                  | -0.258|   -1.144|    0.628|   0.568| 0.568|FALSE       |      0.354|Holds             |
    ## |Con S gp140 CFI                | -0.857|   -2.180|    0.467|   0.205| 0.409|FALSE       |      0.229|Holds             |
    ## |gp140 C97ZA fibritin           | -0.712|   -1.448|    0.025|   0.058| 0.115|TRUE        |      0.457|Holds             |
    ## |gp140 Mos1 fibritin            | -0.505|   -1.702|    0.693|   0.409| 0.545|FALSE       |      0.353|Holds             |
    ## |gp41                           | -0.161|   -0.723|    0.402|   0.576| 0.576|FALSE       |      0.800|Holds             |
    ## |gp70_B.CaseA_V1_V2             | -0.119|   -0.470|    0.232|   0.507| 0.507|FALSE       |      0.109|Holds             |
    ## |gp70-001428.2.42 V1V2          | -0.196|   -0.558|    0.167|   0.291| 0.296|FALSE       |      0.302|Holds             |
    ## |gp70-1012.11.TC21.3257 V1V2    |  0.003|   -0.411|    0.416|   0.990| 0.990|FALSE       |      0.401|Holds             |
    ## |gp70-1394C9G1 V1V2             |  0.090|   -0.165|    0.346|   0.489| 0.732|FALSE       |      0.511|Holds             |
    ## |gp70-62357.14 V1V2             | -0.006|   -0.338|    0.326|   0.973| 0.973|FALSE       |      0.127|Holds             |
    ## |gp70-700010058 V1V2            | -0.021|   -0.393|    0.351|   0.913| 0.913|FALSE       |      0.656|Holds             |
    ## |gp70-9004SS_A3_4 V1V2          | -0.067|   -0.413|    0.280|   0.707| 0.707|FALSE       |      0.706|Holds             |
    ## |gp70-A244/PP V1V2              |  0.076|   -0.233|    0.384|   0.631| 0.631|FALSE       |      0.993|Holds             |
    ## |gp70-BF1266_431a_V1V2          | -0.074|   -0.380|    0.232|   0.635| 0.635|FALSE       |      0.252|Holds             |
    ## |gp70-Ce1086_B2 V1V2            |  0.127|   -0.242|    0.496|   0.501| 0.501|FALSE       |      0.047|Doesn't hold      |
    ## |gp70-RHPA4259.7 V1V2           | -0.068|   -0.370|    0.233|   0.657| 0.829|FALSE       |      0.099|Holds             |
    ## |SF162.LS.D11gp120C.avi/293F    | -0.577|   -1.659|    0.504|   0.295| 0.776|FALSE       |      0.024|Doesn't hold      |
    ## |SF162.LS.gp140C                | -0.578|   -1.887|    0.730|   0.386| 0.772|FALSE       |      0.227|Holds             |
    ## |SHIV-SF162P3 gp70 V1V2         |  0.046|   -0.286|    0.378|   0.786| 0.786|FALSE       |      0.441|Holds             |
    ## |SHIVSF162P3.5gp140opt_avi/293F | -0.358|   -1.522|    0.806|   0.547| 0.729|FALSE       |      0.217|Holds             |
    ## 
    ## 
    ## Table: Cox PH Results for log_fold_decline
    ## 
    ## |biomarker                      |  logHR| CI_lower| CI_upper| p_value| p_adj|significant | ph_p_value|coxph_asssumption |
    ## |:------------------------------|------:|--------:|--------:|-------:|-----:|:-----------|----------:|:-----------------|
    ## |1012_11.TC21D11gp120.avi       | -1.596|   -2.933|   -0.259|   0.019| 0.077|TRUE        |      0.119|Holds             |
    ## |1012_gp140C.avi/293F           |  0.009|   -1.404|    1.422|   0.990| 0.990|FALSE       |      0.161|Holds             |
    ## |1086C gp140C_avi               |  1.019|   -0.356|    2.394|   0.146| 0.195|TRUE        |      0.119|Holds             |
    ## |1086C_D7gp120.avi/293F         | -0.375|   -1.724|    0.973|   0.586| 0.586|FALSE       |      0.070|Holds             |
    ## |1394C9_G1.D11gp120.avi         | -1.909|   -3.338|   -0.479|   0.009| 0.018|TRUE        |      0.039|Doesn't hold      |
    ## |1394C9_gp140C.avi/293F         |  0.004|   -1.225|    1.233|   0.995| 0.995|FALSE       |      0.041|Doesn't hold      |
    ## |1428_D11gp120.avi/293F         | -1.376|   -2.431|   -0.321|   0.011| 0.042|TRUE        |      0.651|Holds             |
    ## |1428_gp140C.avi/293F           |  0.291|   -0.991|    1.572|   0.656| 0.656|FALSE       |      0.235|Holds             |
    ## |14281FD6                       | -0.554|   -1.174|    0.066|   0.080| 0.087|TRUE        |      0.288|Holds             |
    ## |9004S.gp140C.avi               |  0.019|   -0.696|    0.735|   0.958| 0.958|FALSE       |      0.708|Holds             |
    ## |A2441FD6                       |  0.204|   -0.357|    0.766|   0.476| 0.634|FALSE       |      0.301|Holds             |
    ## |AE.A244 V1V2 Tags/293F         | -0.530|   -1.111|    0.052|   0.074| 0.140|TRUE        |      0.745|Holds             |
    ## |BF1266_gp140C.avi/293F         |  0.158|   -1.167|    1.483|   0.816| 0.816|FALSE       |      0.068|Holds             |
    ## |C.1086C_V1_V2 Tags             | -0.668|   -1.333|   -0.004|   0.049| 0.194|TRUE        |      0.205|Holds             |
    ## |Con 6 gp120/B                  | -0.353|   -1.364|    0.658|   0.494| 0.568|FALSE       |      0.837|Holds             |
    ## |Con S gp140 CFI                |  0.524|   -1.465|    2.514|   0.605| 0.807|FALSE       |      0.262|Holds             |
    ## |gp140 C97ZA fibritin           |  0.793|   -0.308|    1.894|   0.158| 0.158|TRUE        |      0.218|Holds             |
    ## |gp140 Mos1 fibritin            |  0.376|   -1.151|    1.904|   0.629| 0.629|FALSE       |      0.346|Holds             |
    ## |gp41                           |  0.635|   -0.395|    1.666|   0.227| 0.304|FALSE       |      0.846|Holds             |
    ## |gp70_B.CaseA_V1_V2             | -0.421|   -1.011|    0.169|   0.162| 0.216|FALSE       |      0.609|Holds             |
    ## |gp70-001428.2.42 V1V2          | -0.305|   -0.878|    0.267|   0.296| 0.296|FALSE       |      0.530|Holds             |
    ## |gp70-1012.11.TC21.3257 V1V2    | -0.639|   -1.213|   -0.065|   0.029| 0.117|TRUE        |      0.494|Holds             |
    ## |gp70-1394C9G1 V1V2             | -0.061|   -0.379|    0.258|   0.709| 0.732|FALSE       |      0.668|Holds             |
    ## |gp70-62357.14 V1V2             | -0.303|   -0.710|    0.103|   0.144| 0.192|TRUE        |      0.388|Holds             |
    ## |gp70-700010058 V1V2            | -0.228|   -0.724|    0.267|   0.367| 0.489|FALSE       |      0.728|Holds             |
    ## |gp70-9004SS_A3_4 V1V2          | -0.085|   -0.500|    0.330|   0.688| 0.707|FALSE       |      0.944|Holds             |
    ## |gp70-A244/PP V1V2              | -0.268|   -0.730|    0.195|   0.257| 0.342|FALSE       |      0.281|Holds             |
    ## |gp70-BF1266_431a_V1V2          | -0.213|   -0.654|    0.228|   0.344| 0.549|FALSE       |      0.444|Holds             |
    ## |gp70-Ce1086_B2 V1V2            | -0.409|   -1.075|    0.258|   0.230| 0.306|FALSE       |      0.265|Holds             |
    ## |gp70-RHPA4259.7 V1V2           | -0.051|   -0.513|    0.411|   0.829| 0.829|FALSE       |      0.301|Holds             |
    ## |SF162.LS.D11gp120C.avi/293F    | -0.191|   -1.500|    1.119|   0.776| 0.776|FALSE       |      0.019|Doesn't hold      |
    ## |SF162.LS.gp140C                |  0.338|   -1.415|    2.090|   0.706| 0.830|FALSE       |      0.236|Holds             |
    ## |SHIV-SF162P3 gp70 V1V2         | -0.732|   -1.377|   -0.088|   0.026| 0.104|TRUE        |      0.818|Holds             |
    ## |SHIVSF162P3.5gp140opt_avi/293F | -0.122|   -1.546|    1.302|   0.867| 0.867|FALSE       |      0.182|Holds             |
    ## 
    ## 
    ## Table: Cox PH Results for log_fold_rise
    ## 
    ## |biomarker                      |  logHR| CI_lower| CI_upper| p_value| p_adj|significant | ph_p_value|coxph_asssumption |
    ## |:------------------------------|------:|--------:|--------:|-------:|-----:|:-----------|----------:|:-----------------|
    ## |1012_11.TC21D11gp120.avi       | -0.079|   -0.452|    0.293|   0.676| 0.829|FALSE       |      0.100|Holds             |
    ## |1012_gp140C.avi/293F           | -0.270|   -0.712|    0.172|   0.231| 0.461|FALSE       |      0.858|Holds             |
    ## |1086C gp140C_avi               | -0.154|   -0.509|    0.200|   0.394| 0.394|FALSE       |      0.940|Holds             |
    ## |1086C_D7gp120.avi/293F         | -0.384|   -0.849|    0.081|   0.106| 0.212|FALSE       |      0.170|Holds             |
    ## |1394C9_G1.D11gp120.avi         | -0.097|   -0.451|    0.257|   0.590| 0.590|FALSE       |      0.145|Holds             |
    ## |1394C9_gp140C.avi/293F         | -0.343|   -0.770|    0.083|   0.114| 0.229|FALSE       |      0.727|Holds             |
    ## |1428_D11gp120.avi/293F         | -0.158|   -0.494|    0.178|   0.357| 0.398|FALSE       |      0.159|Holds             |
    ## |1428_gp140C.avi/293F           | -0.094|   -0.444|    0.257|   0.600| 0.656|FALSE       |      0.322|Holds             |
    ## |14281FD6                       | -0.276|   -0.591|    0.040|   0.087| 0.087|TRUE        |      0.376|Holds             |
    ## |9004S.gp140C.avi               | -0.108|   -0.573|    0.358|   0.651| 0.868|FALSE       |      0.805|Holds             |
    ## |A2441FD6                       | -0.011|   -0.298|    0.276|   0.942| 0.942|FALSE       |      0.264|Holds             |
    ## |AE.A244 V1V2 Tags/293F         | -0.363|   -0.652|   -0.073|   0.014| 0.056|TRUE        |      0.320|Holds             |
    ## |BF1266_gp140C.avi/293F         | -0.180|   -0.561|    0.202|   0.355| 0.474|FALSE       |      0.692|Holds             |
    ## |C.1086C_V1_V2 Tags             | -0.223|   -0.507|    0.061|   0.124| 0.232|FALSE       |      0.289|Holds             |
    ## |Con 6 gp120/B                  | -0.366|   -0.775|    0.044|   0.080| 0.160|TRUE        |      0.215|Holds             |
    ## |Con S gp140 CFI                | -0.038|   -0.431|    0.354|   0.848| 0.848|FALSE       |      0.174|Holds             |
    ## |gp140 C97ZA fibritin           | -0.304|   -0.651|    0.044|   0.087| 0.115|TRUE        |      0.796|Holds             |
    ## |gp140 Mos1 fibritin            | -0.187|   -0.604|    0.230|   0.380| 0.545|FALSE       |      0.558|Holds             |
    ## |gp41                           | -0.387|   -1.017|    0.242|   0.228| 0.304|FALSE       |      0.641|Holds             |
    ## |gp70_B.CaseA_V1_V2             | -0.279|   -0.486|   -0.073|   0.008| 0.019|TRUE        |      0.630|Holds             |
    ## |gp70-001428.2.42 V1V2          | -0.205|   -0.445|    0.034|   0.093| 0.185|TRUE        |      0.624|Holds             |
    ## |gp70-1012.11.TC21.3257 V1V2    | -0.108|   -0.349|    0.133|   0.378| 0.504|FALSE       |      0.924|Holds             |
    ## |gp70-1394C9G1 V1V2             | -0.038|   -0.225|    0.150|   0.693| 0.732|FALSE       |      0.524|Holds             |
    ## |gp70-62357.14 V1V2             | -0.277|   -0.511|   -0.043|   0.020| 0.041|TRUE        |      0.899|Holds             |
    ## |gp70-700010058 V1V2            | -0.295|   -0.519|   -0.072|   0.010| 0.035|TRUE        |      0.818|Holds             |
    ## |gp70-9004SS_A3_4 V1V2          | -0.369|   -0.643|   -0.095|   0.008| 0.016|TRUE        |      0.320|Holds             |
    ## |gp70-A244/PP V1V2              | -0.176|   -0.400|    0.049|   0.125| 0.334|FALSE       |      0.117|Holds             |
    ## |gp70-BF1266_431a_V1V2          | -0.111|   -0.376|    0.154|   0.412| 0.549|FALSE       |      0.275|Holds             |
    ## |gp70-Ce1086_B2 V1V2            | -0.283|   -0.554|   -0.011|   0.041| 0.166|TRUE        |      0.107|Holds             |
    ## |gp70-RHPA4259.7 V1V2           | -0.198|   -0.423|    0.027|   0.084| 0.337|FALSE       |      0.696|Holds             |
    ## |SF162.LS.D11gp120C.avi/293F    |  0.083|   -0.270|    0.436|   0.645| 0.776|FALSE       |      0.738|Holds             |
    ## |SF162.LS.gp140C                |  0.040|   -0.329|    0.410|   0.830| 0.830|FALSE       |      0.478|Holds             |
    ## |SHIV-SF162P3 gp70 V1V2         | -0.130|   -0.366|    0.106|   0.280| 0.373|FALSE       |      0.705|Holds             |
    ## |SHIVSF162P3.5gp140opt_avi/293F | -0.182|   -0.548|    0.185|   0.331| 0.662|FALSE       |      0.964|Holds             |
