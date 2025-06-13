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

    ## tibble [4,080 × 21] (S3: tbl_df/tbl/data.frame)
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
    ##  $ fold_change         : num [1:4080] 86.4 1262.7 592.4 294.7 148.9 ...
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

# Make sure log10 transformation is done
df_merged <- df_merged %>%
  mutate(log10_auc = log10(SAS_AUC_22KT))

# Define exposures with filters
exposures <- list(
  list(name = "log10_auc", visit = 56, label = "log10_auc_wk56"),
  list(name = "log10_auc", visit = 72, label = "log10_auc_wk72"),
  list(name = "fold_change", visit = 56, fold_type = "rise", label = "fold_rise"),
  list(name = "fold_change", visit = 72, fold_type = "decline", label = "fold_decline")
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
  group_by(exposure) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"),
         significant = p_adj < 0.2) %>%
  ungroup()


# Split results by exposure
results_split <- split(results, results$exposure)

# Create nicely formatted tables using kable
for (exp_label in names(results_split)) {
  cat("\n\n### Results for Exposure:", exp_label, "\n\n")
  print(
    kable(results_split[[exp_label]] %>%
            select(biomarker, HR, CI_lower, CI_upper, p_value, p_adj, significant),
          digits = 3,
          caption = paste("Cox PH Results for", exp_label))
  )
}
```

    ## 
    ## 
    ## ### Results for Exposure: fold_decline 
    ## 
    ## 
    ## 
    ## Table: Cox PH Results for fold_decline
    ## 
    ## |biomarker                      |    HR| CI_lower| CI_upper| p_value| p_adj|significant |
    ## |:------------------------------|-----:|--------:|--------:|-------:|-----:|:-----------|
    ## |1012_11.TC21D11gp120.avi       | 0.875|    0.776|    0.987|   0.029| 0.250|FALSE       |
    ## |1012_gp140C.avi/293F           | 1.012|    0.796|    1.287|   0.924| 0.981|FALSE       |
    ## |1086C gp140C_avi               | 1.122|    0.919|    1.370|   0.257| 0.867|FALSE       |
    ## |1086C_D7gp120.avi/293F         | 0.967|    0.803|    1.164|   0.722| 0.902|FALSE       |
    ## |1394C9_G1.D11gp120.avi         | 0.858|    0.751|    0.979|   0.023| 0.250|FALSE       |
    ## |1394C9_gp140C.avi/293F         | 0.998|    0.859|    1.160|   0.982| 0.982|FALSE       |
    ## |1428_D11gp120.avi/293F         | 0.896|    0.821|    0.979|   0.015| 0.250|FALSE       |
    ## |1428_gp140C.avi/293F           | 1.026|    0.878|    1.199|   0.743| 0.902|FALSE       |
    ## |14281FD6                       | 0.989|    0.968|    1.010|   0.295| 0.867|FALSE       |
    ## |9004S.gp140C.avi               | 0.949|    0.839|    1.074|   0.408| 0.867|FALSE       |
    ## |A2441FD6                       | 0.918|    0.822|    1.026|   0.130| 0.634|FALSE       |
    ## |AE.A244 V1V2 Tags/293F         | 0.996|    0.985|    1.007|   0.471| 0.867|FALSE       |
    ## |BF1266_gp140C.avi/293F         | 1.017|    0.847|    1.222|   0.854| 0.968|FALSE       |
    ## |C.1086C_V1_V2 Tags             | 0.943|    0.901|    0.988|   0.014| 0.250|FALSE       |
    ## |Con 6 gp120/B                  | 0.945|    0.889|    1.003|   0.065| 0.439|FALSE       |
    ## |Con S gp140 CFI                | 1.087|    0.747|    1.583|   0.663| 0.867|FALSE       |
    ## |gp140 C97ZA fibritin           | 1.076|    0.950|    1.219|   0.248| 0.867|FALSE       |
    ## |gp140 Mos1 fibritin            | 1.059|    0.817|    1.374|   0.663| 0.867|FALSE       |
    ## |gp41                           | 1.002|    0.997|    1.007|   0.441| 0.867|FALSE       |
    ## |gp70_B.CaseA_V1_V2             | 0.999|    0.995|    1.003|   0.619| 0.867|FALSE       |
    ## |gp70-001428.2.42 V1V2          | 1.001|    0.997|    1.004|   0.644| 0.867|FALSE       |
    ## |gp70-1012.11.TC21.3257 V1V2    | 1.001|    0.999|    1.002|   0.364| 0.867|FALSE       |
    ## |gp70-1394C9G1 V1V2             | 0.999|    0.996|    1.002|   0.485| 0.867|FALSE       |
    ## |gp70-62357.14 V1V2             | 1.003|    0.999|    1.007|   0.108| 0.612|FALSE       |
    ## |gp70-700010058 V1V2            | 1.001|    0.998|    1.004|   0.599| 0.867|FALSE       |
    ## |gp70-9004SS_A3_4 V1V2          | 0.999|    0.996|    1.002|   0.579| 0.867|FALSE       |
    ## |gp70-A244/PP V1V2              | 1.000|    0.997|    1.003|   0.888| 0.974|FALSE       |
    ## |gp70-BF1266_431a_V1V2          | 1.000|    0.997|    1.003|   0.982| 0.982|FALSE       |
    ## |gp70-Ce1086_B2 V1V2            | 0.999|    0.996|    1.002|   0.509| 0.867|FALSE       |
    ## |gp70-RHPA4259.7 V1V2           | 0.999|    0.996|    1.001|   0.402| 0.867|FALSE       |
    ## |SF162.LS.D11gp120C.avi/293F    | 1.001|    0.999|    1.002|   0.414| 0.867|FALSE       |
    ## |SF162.LS.gp140C                | 1.043|    0.721|    1.509|   0.825| 0.967|FALSE       |
    ## |SHIV-SF162P3 gp70 V1V2         | 0.998|    0.996|    1.001|   0.178| 0.757|FALSE       |
    ## |SHIVSF162P3.5gp140opt_avi/293F | 0.942|    0.747|    1.189|   0.617| 0.867|FALSE       |
    ## 
    ## 
    ## ### Results for Exposure: fold_rise 
    ## 
    ## 
    ## 
    ## Table: Cox PH Results for fold_rise
    ## 
    ## |biomarker                      |    HR| CI_lower| CI_upper| p_value| p_adj|significant |
    ## |:------------------------------|-----:|--------:|--------:|-------:|-----:|:-----------|
    ## |1012_11.TC21D11gp120.avi       | 1.000|    1.000|    1.000|   0.872| 0.949|FALSE       |
    ## |1012_gp140C.avi/293F           | 1.000|    1.000|    1.000|   0.672| 0.949|FALSE       |
    ## |1086C gp140C_avi               | 1.000|    1.000|    1.000|   0.858| 0.949|FALSE       |
    ## |1086C_D7gp120.avi/293F         | 1.000|    1.000|    1.000|   0.439| 0.946|FALSE       |
    ## |1394C9_G1.D11gp120.avi         | 1.000|    1.000|    1.000|   0.416| 0.946|FALSE       |
    ## |1394C9_gp140C.avi/293F         | 1.000|    1.000|    1.000|   0.341| 0.946|FALSE       |
    ## |1428_D11gp120.avi/293F         | 0.999|    0.997|    1.001|   0.311| 0.946|FALSE       |
    ## |1428_gp140C.avi/293F           | 1.000|    1.000|    1.000|   0.775| 0.949|FALSE       |
    ## |14281FD6                       | 0.996|    0.978|    1.014|   0.626| 0.949|FALSE       |
    ## |9004S.gp140C.avi               | 1.000|    1.000|    1.000|   0.408| 0.946|FALSE       |
    ## |A2441FD6                       | 1.000|    0.991|    1.009|   0.960| 0.960|FALSE       |
    ## |AE.A244 V1V2 Tags/293F         | 1.001|    1.000|    1.002|   0.131| 0.946|FALSE       |
    ## |BF1266_gp140C.avi/293F         | 1.000|    1.000|    1.000|   0.256| 0.946|FALSE       |
    ## |C.1086C_V1_V2 Tags             | 1.000|    1.000|    1.000|   0.837| 0.949|FALSE       |
    ## |Con 6 gp120/B                  | 1.000|    1.000|    1.000|   0.883| 0.949|FALSE       |
    ## |Con S gp140 CFI                | 1.000|    1.000|    1.000|   0.839| 0.949|FALSE       |
    ## |gp140 C97ZA fibritin           | 1.000|    1.000|    1.000|   0.391| 0.946|FALSE       |
    ## |gp140 Mos1 fibritin            | 1.000|    1.000|    1.000|   0.904| 0.949|FALSE       |
    ## |gp41                           | 0.996|    0.986|    1.006|   0.449| 0.946|FALSE       |
    ## |gp70_B.CaseA_V1_V2             | 1.000|    1.000|    1.000|   0.770| 0.949|FALSE       |
    ## |gp70-001428.2.42 V1V2          | 1.000|    0.998|    1.001|   0.501| 0.946|FALSE       |
    ## |gp70-1012.11.TC21.3257 V1V2    | 1.000|    1.000|    1.000|   0.410| 0.946|FALSE       |
    ## |gp70-1394C9G1 V1V2             | 1.000|    0.999|    1.001|   0.921| 0.949|FALSE       |
    ## |gp70-62357.14 V1V2             | 1.001|    0.995|    1.006|   0.836| 0.949|FALSE       |
    ## |gp70-700010058 V1V2            | 1.000|    1.000|    1.001|   0.236| 0.946|FALSE       |
    ## |gp70-9004SS_A3_4 V1V2          | 1.000|    1.000|    1.001|   0.228| 0.946|FALSE       |
    ## |gp70-A244/PP V1V2              | 1.000|    1.000|    1.000|   0.256| 0.946|FALSE       |
    ## |gp70-BF1266_431a_V1V2          | 0.999|    0.998|    1.000|   0.144| 0.946|FALSE       |
    ## |gp70-Ce1086_B2 V1V2            | 1.000|    1.000|    1.000|   0.142| 0.946|FALSE       |
    ## |gp70-RHPA4259.7 V1V2           | 1.000|    0.999|    1.001|   0.874| 0.949|FALSE       |
    ## |SF162.LS.D11gp120C.avi/293F    | 1.000|    0.999|    1.001|   0.484| 0.946|FALSE       |
    ## |SF162.LS.gp140C                | 1.000|    1.000|    1.000|   0.562| 0.949|FALSE       |
    ## |SHIV-SF162P3 gp70 V1V2         | 1.002|    1.000|    1.004|   0.081| 0.946|FALSE       |
    ## |SHIVSF162P3.5gp140opt_avi/293F | 1.000|    1.000|    1.000|   0.917| 0.949|FALSE       |
    ## 
    ## 
    ## ### Results for Exposure: log10_auc_wk56 
    ## 
    ## 
    ## 
    ## Table: Cox PH Results for log10_auc_wk56
    ## 
    ## |biomarker                      |    HR| CI_lower| CI_upper| p_value| p_adj|significant |
    ## |:------------------------------|-----:|--------:|--------:|-------:|-----:|:-----------|
    ## |1012_11.TC21D11gp120.avi       | 0.291|    0.081|    1.052|   0.060| 0.078|TRUE        |
    ## |1012_gp140C.avi/293F           | 0.095|    0.010|    0.870|   0.037| 0.053|TRUE        |
    ## |1086C gp140C_avi               | 0.091|    0.018|    0.465|   0.004| 0.016|TRUE        |
    ## |1086C_D7gp120.avi/293F         | 0.126|    0.026|    0.596|   0.009| 0.022|TRUE        |
    ## |1394C9_G1.D11gp120.avi         | 0.191|    0.063|    0.580|   0.004| 0.016|TRUE        |
    ## |1394C9_gp140C.avi/293F         | 0.113|    0.027|    0.476|   0.003| 0.016|TRUE        |
    ## |1428_D11gp120.avi/293F         | 0.329|    0.143|    0.755|   0.009| 0.022|TRUE        |
    ## |1428_gp140C.avi/293F           | 0.228|    0.073|    0.714|   0.011| 0.022|TRUE        |
    ## |14281FD6                       | 0.454|    0.280|    0.735|   0.001| 0.015|TRUE        |
    ## |9004S.gp140C.avi               | 0.284|    0.103|    0.781|   0.015| 0.028|TRUE        |
    ## |A2441FD6                       | 0.758|    0.466|    1.234|   0.265| 0.291|FALSE       |
    ## |AE.A244 V1V2 Tags/293F         | 0.708|    0.476|    1.054|   0.089| 0.112|TRUE        |
    ## |BF1266_gp140C.avi/293F         | 0.116|    0.026|    0.516|   0.005| 0.016|TRUE        |
    ## |C.1086C_V1_V2 Tags             | 0.762|    0.515|    1.128|   0.174| 0.204|FALSE       |
    ## |Con 6 gp120/B                  | 0.259|    0.080|    0.836|   0.024| 0.039|TRUE        |
    ## |Con S gp140 CFI                | 0.031|    0.003|    0.338|   0.004| 0.016|TRUE        |
    ## |gp140 C97ZA fibritin           | 0.205|    0.070|    0.601|   0.004| 0.016|TRUE        |
    ## |gp140 Mos1 fibritin            | 0.076|    0.007|    0.787|   0.031| 0.045|TRUE        |
    ## |gp41                           | 0.408|    0.164|    1.017|   0.054| 0.074|TRUE        |
    ## |gp70_B.CaseA_V1_V2             | 0.524|    0.321|    0.854|   0.009| 0.022|TRUE        |
    ## |gp70-001428.2.42 V1V2          | 0.433|    0.293|    0.639|   0.000| 0.001|TRUE        |
    ## |gp70-1012.11.TC21.3257 V1V2    | 0.525|    0.320|    0.860|   0.011| 0.022|TRUE        |
    ## |gp70-1394C9G1 V1V2             | 0.917|    0.709|    1.186|   0.509| 0.509|FALSE       |
    ## |gp70-62357.14 V1V2             | 0.639|    0.471|    0.867|   0.004| 0.016|TRUE        |
    ## |gp70-700010058 V1V2            | 0.568|    0.340|    0.949|   0.031| 0.045|TRUE        |
    ## |gp70-9004SS_A3_4 V1V2          | 0.452|    0.299|    0.683|   0.000| 0.003|TRUE        |
    ## |gp70-A244/PP V1V2              | 0.825|    0.561|    1.215|   0.331| 0.341|FALSE       |
    ## |gp70-BF1266_431a_V1V2          | 0.812|    0.581|    1.134|   0.221| 0.251|FALSE       |
    ## |gp70-Ce1086_B2 V1V2            | 0.771|    0.557|    1.069|   0.119| 0.145|TRUE        |
    ## |gp70-RHPA4259.7 V1V2           | 0.840|    0.592|    1.191|   0.327| 0.341|FALSE       |
    ## |SF162.LS.D11gp120C.avi/293F    | 0.283|    0.096|    0.829|   0.021| 0.038|TRUE        |
    ## |SF162.LS.gp140C                | 0.049|    0.005|    0.494|   0.011| 0.022|TRUE        |
    ## |SHIV-SF162P3 gp70 V1V2         | 0.596|    0.382|    0.929|   0.022| 0.038|TRUE        |
    ## |SHIVSF162P3.5gp140opt_avi/293F | 0.072|    0.011|    0.484|   0.007| 0.021|TRUE        |
    ## 
    ## 
    ## ### Results for Exposure: log10_auc_wk72 
    ## 
    ## 
    ## 
    ## Table: Cox PH Results for log10_auc_wk72
    ## 
    ## |biomarker                      |    HR| CI_lower| CI_upper| p_value| p_adj|significant |
    ## |:------------------------------|-----:|--------:|--------:|-------:|-----:|:-----------|
    ## |1012_11.TC21D11gp120.avi       | 1.128|    0.378|    3.363|   0.829| 0.974|FALSE       |
    ## |1012_gp140C.avi/293F           | 0.706|    0.222|    2.244|   0.555| 0.919|FALSE       |
    ## |1086C gp140C_avi               | 0.379|    0.136|    1.059|   0.064| 0.741|FALSE       |
    ## |1086C_D7gp120.avi/293F         | 0.647|    0.218|    1.915|   0.431| 0.919|FALSE       |
    ## |1394C9_G1.D11gp120.avi         | 0.664|    0.215|    2.048|   0.476| 0.919|FALSE       |
    ## |1394C9_gp140C.avi/293F         | 0.528|    0.194|    1.437|   0.211| 0.919|FALSE       |
    ## |1428_D11gp120.avi/293F         | 0.860|    0.379|    1.949|   0.718| 0.974|FALSE       |
    ## |1428_gp140C.avi/293F           | 0.568|    0.240|    1.341|   0.197| 0.919|FALSE       |
    ## |14281FD6                       | 0.541|    0.282|    1.040|   0.065| 0.741|FALSE       |
    ## |9004S.gp140C.avi               | 0.813|    0.474|    1.394|   0.451| 0.919|FALSE       |
    ## |A2441FD6                       | 0.585|    0.301|    1.136|   0.113| 0.919|FALSE       |
    ## |AE.A244 V1V2 Tags/293F         | 0.845|    0.553|    1.292|   0.438| 0.919|FALSE       |
    ## |BF1266_gp140C.avi/293F         | 0.528|    0.187|    1.492|   0.229| 0.919|FALSE       |
    ## |C.1086C_V1_V2 Tags             | 0.958|    0.615|    1.493|   0.850| 0.974|FALSE       |
    ## |Con 6 gp120/B                  | 0.772|    0.318|    1.873|   0.568| 0.919|FALSE       |
    ## |Con S gp140 CFI                | 0.425|    0.113|    1.595|   0.205| 0.919|FALSE       |
    ## |gp140 C97ZA fibritin           | 0.491|    0.235|    1.025|   0.058| 0.741|FALSE       |
    ## |gp140 Mos1 fibritin            | 0.604|    0.182|    1.999|   0.409| 0.919|FALSE       |
    ## |gp41                           | 0.997|    0.607|    1.636|   0.989| 0.989|FALSE       |
    ## |gp70_B.CaseA_V1_V2             | 0.991|    0.691|    1.422|   0.962| 0.989|FALSE       |
    ## |gp70-001428.2.42 V1V2          | 0.864|    0.609|    1.226|   0.413| 0.919|FALSE       |
    ## |gp70-1012.11.TC21.3257 V1V2    | 0.950|    0.650|    1.387|   0.789| 0.974|FALSE       |
    ## |gp70-1394C9G1 V1V2             | 1.131|    0.862|    1.484|   0.374| 0.919|FALSE       |
    ## |gp70-62357.14 V1V2             | 0.936|    0.664|    1.319|   0.704| 0.974|FALSE       |
    ## |gp70-700010058 V1V2            | 1.035|    0.708|    1.514|   0.859| 0.974|FALSE       |
    ## |gp70-9004SS_A3_4 V1V2          | 0.947|    0.691|    1.299|   0.737| 0.974|FALSE       |
    ## |gp70-A244/PP V1V2              | 1.120|    0.811|    1.547|   0.490| 0.919|FALSE       |
    ## |gp70-BF1266_431a_V1V2          | 0.981|    0.715|    1.347|   0.907| 0.989|FALSE       |
    ## |gp70-Ce1086_B2 V1V2            | 1.038|    0.758|    1.422|   0.817| 0.974|FALSE       |
    ## |gp70-RHPA4259.7 V1V2           | 1.040|    0.746|    1.451|   0.816| 0.974|FALSE       |
    ## |SF162.LS.D11gp120C.avi/293F    | 0.610|    0.221|    1.683|   0.340| 0.919|FALSE       |
    ## |SF162.LS.gp140C                | 0.561|    0.152|    2.075|   0.386| 0.919|FALSE       |
    ## |SHIV-SF162P3 gp70 V1V2         | 1.011|    0.718|    1.424|   0.950| 0.989|FALSE       |
    ## |SHIVSF162P3.5gp140opt_avi/293F | 0.699|    0.218|    2.240|   0.547| 0.919|FALSE       |
