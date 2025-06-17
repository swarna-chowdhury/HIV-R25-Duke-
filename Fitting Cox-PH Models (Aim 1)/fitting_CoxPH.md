Aim 1 - Fitting Cox-PH Models
================
Swarna Chowdhury
2025-06-17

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
# Modified 20250616: updated for log scaled exposures  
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
library(survminer)

library(dplyr)
library(purrr)
library(kableExtra)
library(ggbeeswarm)  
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
residuals. We will adjust for regimen in the analysis.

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
# Survival data matches original paper
our_fit<-survfit(Surv(timeToInfection2,infected)~Regimen,data = df_nhp)
ggsurvplot(our_fit)
```

<img src="fitting_CoxPH_files/figure-gfm/survplot, options-1.png"  style="display: block; margin: auto;" />

``` r
# Merge timeToInfection2 and infected info into df_imputed
df_merged <- df_imputed %>%
  left_join(df_nhp %>% select(animal_ID, timeToInfection2, infected, Regimen),
            by = c("participantid" = "animal_ID"))
```

``` r
# Prepare plot df
df_plot <- df_merged %>%
  # Keep only relevant visits and exposures
  mutate(
    log_fold_rise     = if_else(visitid == 56 & fold_type == "rise", log_fold_change, NA_real_),
    log_fold_decline  = if_else(visitid == 72 & fold_type == "decline", log_fold_change, NA_real_),
    log_AUC_wk56      = if_else(visitid == 56, log_AUC, NA_real_),
    log_AUC_wk72      = if_else(visitid == 72, log_AUC, NA_real_)
  ) %>%
  select(participantid, Regimen, analyte, visitid,
         log_AUC_wk56, log_AUC_wk72,
         log_fold_rise, log_fold_decline)

# Plotting function
plot_exposure <- function(df, exposure_col, title_text) {
  ggplot(df, aes(x = Regimen, y = .data[[exposure_col]])) +
    geom_boxplot(outlier.shape = NA) +
    geom_beeswarm(size = 1, alpha = 0.6) +
    facet_wrap(~ analyte, scales = "free_y", ncol = 4) +
    theme_bw() +
    coord_flip() +
    labs(title = paste("Figure:", title_text),
         y = exposure_col, x = "Regimen") +
    theme(strip.background = element_rect(fill = "grey90"))
}

# Generate plots
p1 <- plot_exposure(df_plot, "log_AUC_wk56",     "Week 56 log10 AUC")
p2 <- plot_exposure(df_plot, "log_AUC_wk72",     "Week 72 log10 AUC")
p3 <- plot_exposure(df_plot, "log_fold_rise",    "log10 Fold Rise (peak to baseline)")
p4 <- plot_exposure(df_plot, "log_fold_decline", "log10 Fold Decline (peak to baseline)")

# Display plots
print(p1)
```

<img src="fitting_CoxPH_files/figure-gfm/boxplots-1.png" width="150%"  style="display: block; margin: auto;" />

``` r
print(p2)
```

<img src="fitting_CoxPH_files/figure-gfm/boxplots-2.png" width="150%"  style="display: block; margin: auto;" />

``` r
print(p3)
```

<img src="fitting_CoxPH_files/figure-gfm/boxplots-3.png" width="150%"  style="display: block; margin: auto;" />

``` r
print(p4)
```

<img src="fitting_CoxPH_files/figure-gfm/boxplots-4.png" width="150%"  style="display: block; margin: auto;" />

``` r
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
  model_formula <- as.formula(paste("Surv(timeToInfection2, infected) ~", exposure, "+ Regimen"))
  cox_fit <- coxph(model_formula, data = df_sub)
  cox_summary <- summary(cox_fit)
  ph_test <- cox.zph(cox_fit)

  tibble(
    biomarker = biomarker,
    exposure = label,
    logHR = cox_summary$coefficients[1, "coef"],
    se = cox_summary$coefficients[1,"se(coef)"], 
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
    ## |1012_11.TC21D11gp120.avi       |  1.591|   -0.450|    3.632|   0.126| 0.342|FALSE       |      0.646|Holds             |
    ## |1012_gp140C.avi/293F           |  0.793|   -2.382|    3.968|   0.625| 0.775|FALSE       |      0.797|Holds             |
    ## |1086C gp140C_avi               |  1.524|   -1.424|    4.473|   0.311| 0.652|FALSE       |      0.937|Holds             |
    ## |1086C_D7gp120.avi/293F         |  0.081|   -2.246|    2.409|   0.945| 0.945|FALSE       |      0.477|Holds             |
    ## |1394C9_G1.D11gp120.avi         | -0.056|   -1.880|    1.768|   0.952| 0.952|FALSE       |      0.374|Holds             |
    ## |1394C9_gp140C.avi/293F         | -0.010|   -2.289|    2.268|   0.993| 0.993|FALSE       |      0.581|Holds             |
    ## |1428_D11gp120.avi/293F         |  0.941|   -0.406|    2.289|   0.171| 0.418|FALSE       |      0.876|Holds             |
    ## |1428_gp140C.avi/293F           |  0.643|   -1.367|    2.654|   0.531| 0.815|FALSE       |      0.797|Holds             |
    ## |14281FD6                       | -0.437|   -1.050|    0.175|   0.162| 0.636|FALSE       |      0.634|Holds             |
    ## |9004S.gp140C.avi               | -0.010|   -1.552|    1.533|   0.990| 0.990|FALSE       |      0.689|Holds             |
    ## |A2441FD6                       | -0.111|   -0.678|    0.456|   0.700| 0.700|FALSE       |      0.568|Holds             |
    ## |AE.A244 V1V2 Tags/293F         | -0.161|   -0.605|    0.282|   0.476| 0.635|FALSE       |      0.299|Holds             |
    ## |BF1266_gp140C.avi/293F         |  0.146|   -2.394|    2.687|   0.910| 0.915|FALSE       |      0.891|Holds             |
    ## |C.1086C_V1_V2 Tags             | -0.109|   -0.540|    0.322|   0.621| 0.827|FALSE       |      0.735|Holds             |
    ## |Con 6 gp120/B                  |  0.552|   -1.203|    2.307|   0.537| 0.987|FALSE       |      0.783|Holds             |
    ## |Con S gp140 CFI                |  0.370|   -3.493|    4.233|   0.851| 0.851|FALSE       |      0.822|Holds             |
    ## |gp140 C97ZA fibritin           |  0.662|   -1.654|    2.978|   0.575| 0.888|FALSE       |      0.961|Holds             |
    ## |gp140 Mos1 fibritin            |  0.874|   -2.824|    4.572|   0.643| 0.677|FALSE       |      0.919|Holds             |
    ## |gp41                           |  0.047|   -1.582|    1.676|   0.955| 0.955|FALSE       |      0.599|Holds             |
    ## |gp70_B.CaseA_V1_V2             | -0.319|   -0.867|    0.228|   0.253| 0.772|FALSE       |      0.334|Holds             |
    ## |gp70-001428.2.42 V1V2          | -0.341|   -0.866|    0.184|   0.203| 0.720|FALSE       |      0.142|Holds             |
    ## |gp70-1012.11.TC21.3257 V1V2    | -0.059|   -0.501|    0.383|   0.795| 0.870|FALSE       |      0.476|Holds             |
    ## |gp70-1394C9G1 V1V2             |  0.043|   -0.259|    0.344|   0.781| 0.781|FALSE       |      0.516|Holds             |
    ## |gp70-62357.14 V1V2             | -0.282|   -0.596|    0.032|   0.078| 0.292|FALSE       |      0.767|Holds             |
    ## |gp70-700010058 V1V2            | -0.296|   -0.743|    0.151|   0.195| 0.389|FALSE       |      0.212|Holds             |
    ## |gp70-9004SS_A3_4 V1V2          | -0.394|   -0.830|    0.043|   0.077| 0.310|FALSE       |      0.384|Holds             |
    ## |gp70-A244/PP V1V2              | -0.185|   -0.606|    0.237|   0.391| 0.391|FALSE       |      0.550|Holds             |
    ## |gp70-BF1266_431a_V1V2          | -0.121|   -0.515|    0.272|   0.546| 0.804|FALSE       |      0.523|Holds             |
    ## |gp70-Ce1086_B2 V1V2            | -0.230|   -0.640|    0.180|   0.271| 0.542|FALSE       |      0.386|Holds             |
    ## |gp70-RHPA4259.7 V1V2           | -0.079|   -0.447|    0.289|   0.674| 0.674|FALSE       |      0.443|Holds             |
    ## |SF162.LS.D11gp120C.avi/293F    |  0.941|   -1.159|    3.041|   0.380| 0.760|FALSE       |      0.822|Holds             |
    ## |SF162.LS.gp140C                |  0.057|   -3.448|    3.561|   0.975| 0.995|FALSE       |      0.589|Holds             |
    ## |SHIV-SF162P3 gp70 V1V2         |  0.218|   -0.180|    0.615|   0.283| 0.387|FALSE       |      0.946|Holds             |
    ## |SHIVSF162P3.5gp140opt_avi/293F | -0.298|   -3.272|    2.676|   0.844| 0.952|FALSE       |      0.745|Holds             |
    ## 
    ## 
    ## Table: Cox PH Results for log_AUC_wk72
    ## 
    ## |biomarker                      |  logHR| CI_lower| CI_upper| p_value| p_adj|significant | ph_p_value|coxph_asssumption |
    ## |:------------------------------|------:|--------:|--------:|-------:|-----:|:-----------|----------:|:-----------------|
    ## |1012_11.TC21D11gp120.avi       |  0.835|   -0.361|    2.030|   0.171| 0.342|FALSE       |      0.084|Holds             |
    ## |1012_gp140C.avi/293F           |  0.191|   -1.117|    1.499|   0.775| 0.775|FALSE       |      0.123|Holds             |
    ## |1086C gp140C_avi               |  0.477|   -0.833|    1.787|   0.475| 0.652|FALSE       |      0.188|Holds             |
    ## |1086C_D7gp120.avi/293F         |  0.250|   -0.941|    1.440|   0.681| 0.945|FALSE       |      0.049|Doesn't hold      |
    ## |1394C9_G1.D11gp120.avi         |  0.167|   -1.029|    1.363|   0.784| 0.952|FALSE       |      0.014|Doesn't hold      |
    ## |1394C9_gp140C.avi/293F         | -0.025|   -1.156|    1.106|   0.966| 0.993|FALSE       |      0.047|Doesn't hold      |
    ## |1428_D11gp120.avi/293F         |  0.572|   -0.485|    1.629|   0.289| 0.418|FALSE       |      0.569|Holds             |
    ## |1428_gp140C.avi/293F           |  0.283|   -0.808|    1.375|   0.611| 0.815|FALSE       |      0.438|Holds             |
    ## |14281FD6                       | -0.255|   -0.882|    0.372|   0.425| 0.636|FALSE       |      0.803|Holds             |
    ## |9004S.gp140C.avi               |  0.020|   -0.629|    0.669|   0.952| 0.990|FALSE       |      0.987|Holds             |
    ## |A2441FD6                       | -0.160|   -0.856|    0.535|   0.651| 0.700|FALSE       |      0.971|Holds             |
    ## |AE.A244 V1V2 Tags/293F         |  0.000|   -0.466|    0.467|   0.998| 0.998|FALSE       |      0.310|Holds             |
    ## |BF1266_gp140C.avi/293F         |  0.067|   -1.171|    1.306|   0.915| 0.915|FALSE       |      0.120|Holds             |
    ## |C.1086C_V1_V2 Tags             | -0.016|   -0.474|    0.442|   0.946| 0.946|FALSE       |      0.191|Holds             |
    ## |Con 6 gp120/B                  |  0.192|   -0.817|    1.202|   0.709| 0.987|FALSE       |      0.235|Holds             |
    ## |Con S gp140 CFI                |  0.162|   -1.386|    1.710|   0.837| 0.851|FALSE       |      0.156|Holds             |
    ## |gp140 C97ZA fibritin           |  0.162|   -0.901|    1.225|   0.765| 0.888|FALSE       |      0.304|Holds             |
    ## |gp140 Mos1 fibritin            |  0.294|   -1.089|    1.676|   0.677| 0.677|FALSE       |      0.184|Holds             |
    ## |gp41                           |  0.495|   -0.384|    1.374|   0.270| 0.540|FALSE       |      0.648|Holds             |
    ## |gp70_B.CaseA_V1_V2             | -0.162|   -0.538|    0.215|   0.400| 0.772|FALSE       |      0.199|Holds             |
    ## |gp70-001428.2.42 V1V2          |  0.088|   -0.323|    0.500|   0.674| 0.741|FALSE       |      0.732|Holds             |
    ## |gp70-1012.11.TC21.3257 V1V2    |  0.036|   -0.396|    0.468|   0.870| 0.870|FALSE       |      0.569|Holds             |
    ## |gp70-1394C9G1 V1V2             |  0.135|   -0.123|    0.393|   0.304| 0.781|FALSE       |      0.621|Holds             |
    ## |gp70-62357.14 V1V2             |  0.080|   -0.243|    0.403|   0.628| 0.628|FALSE       |      0.248|Holds             |
    ## |gp70-700010058 V1V2            |  0.166|   -0.267|    0.599|   0.452| 0.602|FALSE       |      0.742|Holds             |
    ## |gp70-9004SS_A3_4 V1V2          |  0.074|   -0.295|    0.444|   0.693| 0.924|FALSE       |      0.984|Holds             |
    ## |gp70-A244/PP V1V2              |  0.268|   -0.069|    0.606|   0.119| 0.373|FALSE       |      0.751|Holds             |
    ## |gp70-BF1266_431a_V1V2          | -0.051|   -0.347|    0.245|   0.734| 0.804|FALSE       |      0.498|Holds             |
    ## |gp70-Ce1086_B2 V1V2            |  0.136|   -0.246|    0.519|   0.485| 0.590|FALSE       |      0.139|Holds             |
    ## |gp70-RHPA4259.7 V1V2           | -0.077|   -0.377|    0.222|   0.614| 0.674|FALSE       |      0.243|Holds             |
    ## |SF162.LS.D11gp120C.avi/293F    | -0.110|   -1.277|    1.057|   0.854| 0.854|FALSE       |      0.013|Doesn't hold      |
    ## |SF162.LS.gp140C                |  0.005|   -1.504|    1.513|   0.995| 0.995|FALSE       |      0.126|Holds             |
    ## |SHIV-SF162P3 gp70 V1V2         |  0.200|   -0.171|    0.570|   0.291| 0.387|FALSE       |      0.622|Holds             |
    ## |SHIVSF162P3.5gp140opt_avi/293F |  0.040|   -1.280|    1.360|   0.952| 0.952|FALSE       |      0.117|Holds             |
    ## 
    ## 
    ## Table: Cox PH Results for log_fold_decline
    ## 
    ## |biomarker                      |  logHR| CI_lower| CI_upper| p_value| p_adj|significant | ph_p_value|coxph_asssumption |
    ## |:------------------------------|------:|--------:|--------:|-------:|-----:|:-----------|----------:|:-----------------|
    ## |1012_11.TC21D11gp120.avi       | -0.673|   -2.272|    0.926|   0.409| 0.409|FALSE       |      0.080|Holds             |
    ## |1012_gp140C.avi/293F           | -0.427|   -1.984|    1.130|   0.591| 0.775|FALSE       |      0.070|Holds             |
    ## |1086C gp140C_avi               | -0.493|   -2.070|    1.083|   0.540| 0.652|FALSE       |      0.136|Holds             |
    ## |1086C_D7gp120.avi/293F         | -0.624|   -2.070|    0.822|   0.398| 0.945|FALSE       |      0.040|Doesn't hold      |
    ## |1394C9_G1.D11gp120.avi         | -0.537|   -2.294|    1.220|   0.549| 0.952|FALSE       |      0.040|Doesn't hold      |
    ## |1394C9_gp140C.avi/293F         | -0.186|   -1.615|    1.243|   0.798| 0.993|FALSE       |      0.018|Doesn't hold      |
    ## |1428_D11gp120.avi/293F         | -0.268|   -1.824|    1.287|   0.735| 0.735|FALSE       |      0.488|Holds             |
    ## |1428_gp140C.avi/293F           | -0.378|   -1.836|    1.080|   0.611| 0.815|FALSE       |      0.149|Holds             |
    ## |14281FD6                       | -0.271|   -1.137|    0.596|   0.540| 0.636|FALSE       |      0.596|Holds             |
    ## |9004S.gp140C.avi               | -0.055|   -0.796|    0.687|   0.885| 0.990|FALSE       |      0.999|Holds             |
    ## |A2441FD6                       |  0.322|   -0.409|    1.053|   0.387| 0.700|FALSE       |      0.404|Holds             |
    ## |AE.A244 V1V2 Tags/293F         | -0.365|   -0.968|    0.238|   0.235| 0.470|FALSE       |      0.791|Holds             |
    ## |BF1266_gp140C.avi/293F         | -0.268|   -1.851|    1.314|   0.740| 0.915|FALSE       |      0.033|Doesn't hold      |
    ## |C.1086C_V1_V2 Tags             | -0.386|   -1.122|    0.350|   0.304| 0.608|FALSE       |      0.147|Holds             |
    ## |Con 6 gp120/B                  | -0.006|   -0.738|    0.726|   0.987| 0.987|FALSE       |      0.993|Holds             |
    ## |Con S gp140 CFI                | -0.578|   -2.722|    1.565|   0.597| 0.851|FALSE       |      0.232|Holds             |
    ## |gp140 C97ZA fibritin           | -0.193|   -1.623|    1.236|   0.791| 0.888|FALSE       |      0.159|Holds             |
    ## |gp140 Mos1 fibritin            | -0.513|   -2.194|    1.167|   0.549| 0.677|FALSE       |      0.209|Holds             |
    ## |gp41                           | -0.550|   -2.002|    0.902|   0.458| 0.611|FALSE       |      0.902|Holds             |
    ## |gp70_B.CaseA_V1_V2             |  0.091|   -0.525|    0.707|   0.772| 0.772|FALSE       |      0.438|Holds             |
    ## |gp70-001428.2.42 V1V2          | -0.280|   -0.880|    0.320|   0.360| 0.720|FALSE       |      0.449|Holds             |
    ## |gp70-1012.11.TC21.3257 V1V2    | -0.322|   -0.892|    0.248|   0.268| 0.757|FALSE       |      0.415|Holds             |
    ## |gp70-1394C9G1 V1V2             |  0.053|   -0.262|    0.367|   0.743| 0.781|FALSE       |      0.831|Holds             |
    ## |gp70-62357.14 V1V2             | -0.203|   -0.592|    0.187|   0.308| 0.410|FALSE       |      0.300|Holds             |
    ## |gp70-700010058 V1V2            | -0.375|   -0.926|    0.175|   0.181| 0.389|FALSE       |      0.799|Holds             |
    ## |gp70-9004SS_A3_4 V1V2          |  0.006|   -0.411|    0.422|   0.979| 0.979|FALSE       |      0.705|Holds             |
    ## |gp70-A244/PP V1V2              | -0.287|   -0.714|    0.139|   0.187| 0.373|FALSE       |      0.464|Holds             |
    ## |gp70-BF1266_431a_V1V2          | -0.127|   -0.561|    0.307|   0.568| 0.804|FALSE       |      0.527|Holds             |
    ## |gp70-Ce1086_B2 V1V2            | -0.156|   -0.725|    0.413|   0.590| 0.590|FALSE       |      0.484|Holds             |
    ## |gp70-RHPA4259.7 V1V2           |  0.115|   -0.355|    0.584|   0.632| 0.674|FALSE       |      0.439|Holds             |
    ## |SF162.LS.D11gp120C.avi/293F    | -0.188|   -1.571|    1.195|   0.790| 0.854|FALSE       |      0.011|Doesn't hold      |
    ## |SF162.LS.gp140C                | -0.152|   -2.081|    1.777|   0.877| 0.995|FALSE       |      0.150|Holds             |
    ## |SHIV-SF162P3 gp70 V1V2         | -0.658|   -1.359|    0.043|   0.066| 0.263|FALSE       |      0.615|Holds             |
    ## |SHIVSF162P3.5gp140opt_avi/293F | -0.447|   -2.058|    1.163|   0.586| 0.952|FALSE       |      0.073|Holds             |
    ## 
    ## 
    ## Table: Cox PH Results for log_fold_rise
    ## 
    ## |biomarker                      |  logHR| CI_lower| CI_upper| p_value| p_adj|significant | ph_p_value|coxph_asssumption |
    ## |:------------------------------|------:|--------:|--------:|-------:|-----:|:-----------|----------:|:-----------------|
    ## |1012_11.TC21D11gp120.avi       |  0.234|   -0.170|    0.637|   0.256| 0.342|FALSE       |      0.317|Holds             |
    ## |1012_gp140C.avi/293F           | -0.100|   -0.541|    0.341|   0.657| 0.775|FALSE       |      0.766|Holds             |
    ## |1086C gp140C_avi               |  0.096|   -0.320|    0.511|   0.652| 0.652|FALSE       |      0.765|Holds             |
    ## |1086C_D7gp120.avi/293F         |  0.038|   -0.431|    0.507|   0.873| 0.945|FALSE       |      0.422|Holds             |
    ## |1394C9_G1.D11gp120.avi         |  0.065|   -0.310|    0.441|   0.732| 0.952|FALSE       |      0.415|Holds             |
    ## |1394C9_gp140C.avi/293F         | -0.085|   -0.533|    0.363|   0.710| 0.993|FALSE       |      0.502|Holds             |
    ## |1428_D11gp120.avi/293F         |  0.203|   -0.192|    0.599|   0.314| 0.418|FALSE       |      0.416|Holds             |
    ## |1428_gp140C.avi/293F           | -0.012|   -0.372|    0.348|   0.947| 0.947|FALSE       |      0.723|Holds             |
    ## |14281FD6                       |  0.090|   -0.284|    0.464|   0.636| 0.636|FALSE       |      0.539|Holds             |
    ## |9004S.gp140C.avi               | -0.049|   -0.672|    0.573|   0.877| 0.990|FALSE       |      0.692|Holds             |
    ## |A2441FD6                       |  0.166|   -0.154|    0.485|   0.309| 0.700|FALSE       |      0.358|Holds             |
    ## |AE.A244 V1V2 Tags/293F         | -0.228|   -0.529|    0.073|   0.137| 0.470|FALSE       |      0.612|Holds             |
    ## |BF1266_gp140C.avi/293F         | -0.060|   -0.495|    0.376|   0.788| 0.915|FALSE       |      0.791|Holds             |
    ## |C.1086C_V1_V2 Tags             | -0.168|   -0.481|    0.146|   0.294| 0.608|FALSE       |      0.542|Holds             |
    ## |Con 6 gp120/B                  |  0.038|   -0.389|    0.465|   0.860| 0.987|FALSE       |      0.510|Holds             |
    ## |Con S gp140 CFI                |  0.139|   -0.309|    0.587|   0.543| 0.851|FALSE       |      0.427|Holds             |
    ## |gp140 C97ZA fibritin           |  0.028|   -0.362|    0.418|   0.888| 0.888|FALSE       |      0.594|Holds             |
    ## |gp140 Mos1 fibritin            |  0.170|   -0.272|    0.612|   0.450| 0.677|FALSE       |      0.863|Holds             |
    ## |gp41                           | -0.469|   -1.029|    0.090|   0.100| 0.401|FALSE       |      0.966|Holds             |
    ## |gp70_B.CaseA_V1_V2             | -0.062|   -0.329|    0.205|   0.647| 0.772|FALSE       |      0.513|Holds             |
    ## |gp70-001428.2.42 V1V2          |  0.050|   -0.249|    0.350|   0.741| 0.741|FALSE       |      0.533|Holds             |
    ## |gp70-1012.11.TC21.3257 V1V2    |  0.119|   -0.146|    0.385|   0.379| 0.757|FALSE       |      0.830|Holds             |
    ## |gp70-1394C9G1 V1V2             |  0.051|   -0.160|    0.261|   0.636| 0.781|FALSE       |      0.441|Holds             |
    ## |gp70-62357.14 V1V2             | -0.190|   -0.447|    0.066|   0.146| 0.292|FALSE       |      0.495|Holds             |
    ## |gp70-700010058 V1V2            | -0.047|   -0.315|    0.221|   0.731| 0.731|FALSE       |      0.725|Holds             |
    ## |gp70-9004SS_A3_4 V1V2          | -0.142|   -0.507|    0.223|   0.446| 0.892|FALSE       |      0.476|Holds             |
    ## |gp70-A244/PP V1V2              | -0.124|   -0.381|    0.133|   0.344| 0.391|FALSE       |      0.298|Holds             |
    ## |gp70-BF1266_431a_V1V2          | -0.036|   -0.321|    0.249|   0.804| 0.804|FALSE       |      0.149|Holds             |
    ## |gp70-Ce1086_B2 V1V2            | -0.352|   -0.696|   -0.008|   0.045| 0.181|TRUE        |      0.295|Holds             |
    ## |gp70-RHPA4259.7 V1V2           | -0.082|   -0.337|    0.173|   0.528| 0.674|FALSE       |      0.981|Holds             |
    ## |SF162.LS.D11gp120C.avi/293F    |  0.419|    0.013|    0.826|   0.043| 0.173|TRUE        |      0.872|Holds             |
    ## |SF162.LS.gp140C                |  0.086|   -0.266|    0.437|   0.633| 0.995|FALSE       |      0.757|Holds             |
    ## |SHIV-SF162P3 gp70 V1V2         |  0.079|   -0.193|    0.351|   0.568| 0.568|FALSE       |      0.596|Holds             |
    ## |SHIVSF162P3.5gp140opt_avi/293F | -0.075|   -0.427|    0.277|   0.676| 0.952|FALSE       |      0.557|Holds             |

## Summary of Findings

### 1. log_AUC_wk56 (Peak Immunity)

- No biomarkers reached significance after Benjamini–Hochberg correction
  (FDR \< 0.2).

- The proportional hazards (PH) assumption held for all biomarkers
  (ph_p_value \> 0.05). No further modeling adjustments needed.

### 2. log_AUC_wk72 (Pre‑challenge)

- Similar pattern: no significant associations after FDR correction.

- A few biomarkers (e.g., “1086C_D7gp120…” and “1394C9_G1…”) failed the
  PH test (ph_p_value \< 0.05), indicating a potential violation.
  **Recommendation:** For these few, we can consider incorporating
  time-varying covariates.

### 3. log_fold_rise (Baseline to Peak)

- gp70–Ce1086_B2 V1V2 and SF162.LS.D11gp120C.avi/293F both have
  FDR-adjusted p \< 0.2 — indicating significant associations.
  **gp70–Ce1086_B2 V1V2:** logHR ≈ –0.352, adjusted p ≈ 0.181 → log
  hazard rate decreases by 0.352 per log10 rise from baseline to peak.
  **SF162.LS.D11gp120C.avi/293F:** logHR ≈ 0.419, adjusted p ≈ 0.143 →
  Higher fold rise corresponds to increased risk.

- PH assumption generally held.

- **Interpretation:** A 10x increase in antibody from baseline to peak
  is associated with lower infection risk for gp70–Ce1086_B2 and higher
  risk for SF162.LS…, both statistically significant within this family
  of tests.

### 4. log_fold_decline (Peak to Pre-challenge)

- Again, no biomarkers remained significant post-FDR.

- PH assumption largely held, except a few marginal cases — though still
  no need for extensive correction.

- Example: A few biomarkers had logHR ≈ –0.5, suggesting that slower
  decline (higher values) is associated with reduced risk, but none are
  significant after multiple testing.

### Key Takeaways

1.  Overall, no significant associations in either log-transformed AUC
    exposures.

2.  Exceptionally, two biomarkers (gp70–Ce1086_B2 V1V2 and
    SF162.LS.D11gp120C…) show significant associations in log fold rise,
    surviving FDR correction.

3.  For gp70–Ce1086_B2 V1V2, each 1-unit log10 rise (10-fold increase)
    from baseline to peak is associated with a ~30% lower hazard of SHIV
    infection — suggesting potential protective effect.

4.  Conversely, a higher fold rise in SF162.LS.D11gp120C.avi/293F
    correlates with increased risk, which is biologically intriguing and
    merits further examination.

5.  PH violations occur in isolated cases, maybe we can consider
    time-varying covariates.
