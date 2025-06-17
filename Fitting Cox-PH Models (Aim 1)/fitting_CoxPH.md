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

# Function to format and display table for each exposure
show_exposure_results <- function(df_exp, exp_name) {
  df_exp %>%
    mutate(across(where(is.numeric), ~ formatC(.x, digits = 3, format = "f"))) %>%
    rename(
      "log(HR)" = logHR,
      "lower_CI" = CI_lower,
      "upper_CI" = CI_upper,
      "pvalue" = p_value,
      "ph_test" = ph_p_value,
      "p_adjusted" = p_adj
    ) %>%
    mutate(
      CI = paste0(lower_CI, ", ", upper_CI),
      significant = ifelse(significant, "yes", "no")
    ) %>%
    select(biomarker, `log(HR)`, CI, pvalue, p_adjusted, significant, ph_test, coxph_asssumption) %>%
    kbl(
      caption = paste("Cox PH Results for", exp_name),
      align = "c",
      format = "html"
    ) %>%
    kable_classic(full_width = FALSE) %>%
    footnote(
      general = c(
        "Results from Cox PH models adjusted for Regimen.",
        "PH test p-value should be > 0.05; significant indicates FDR < 0.20."
      ),
      footnote_as_chunk = TRUE
    ) %>%
    print()
}

# Display for each exposure
for (exp_label in names(results_split)) {
  show_exposure_results(results_split[[exp_label]], exp_label)
}
```

    ## <table class=" lightable-classic" style='font-family: "Arial Narrow", "Source Sans Pro", sans-serif; width: auto !important; margin-left: auto; margin-right: auto;border-bottom: 0;'>
    ## <caption>Cox PH Results for log_AUC_wk56</caption>
    ##  <thead>
    ##   <tr>
    ##    <th style="text-align:center;"> biomarker </th>
    ##    <th style="text-align:center;"> log(HR) </th>
    ##    <th style="text-align:center;"> CI </th>
    ##    <th style="text-align:center;"> pvalue </th>
    ##    <th style="text-align:center;"> p_adjusted </th>
    ##    <th style="text-align:center;"> significant </th>
    ##    <th style="text-align:center;"> ph_test </th>
    ##    <th style="text-align:center;"> coxph_asssumption </th>
    ##   </tr>
    ##  </thead>
    ## <tbody>
    ##   <tr>
    ##    <td style="text-align:center;"> 1012_11.TC21D11gp120.avi </td>
    ##    <td style="text-align:center;"> 1.591 </td>
    ##    <td style="text-align:center;"> -0.450, 3.632 </td>
    ##    <td style="text-align:center;"> 0.126 </td>
    ##    <td style="text-align:center;"> 0.342 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.646 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1012_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> 0.793 </td>
    ##    <td style="text-align:center;"> -2.382, 3.968 </td>
    ##    <td style="text-align:center;"> 0.625 </td>
    ##    <td style="text-align:center;"> 0.775 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.797 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1086C gp140C_avi </td>
    ##    <td style="text-align:center;"> 1.524 </td>
    ##    <td style="text-align:center;"> -1.424, 4.473 </td>
    ##    <td style="text-align:center;"> 0.311 </td>
    ##    <td style="text-align:center;"> 0.652 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.937 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1086C_D7gp120.avi/293F </td>
    ##    <td style="text-align:center;"> 0.081 </td>
    ##    <td style="text-align:center;"> -2.246, 2.409 </td>
    ##    <td style="text-align:center;"> 0.945 </td>
    ##    <td style="text-align:center;"> 0.945 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.477 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1394C9_G1.D11gp120.avi </td>
    ##    <td style="text-align:center;"> -0.056 </td>
    ##    <td style="text-align:center;"> -1.880, 1.768 </td>
    ##    <td style="text-align:center;"> 0.952 </td>
    ##    <td style="text-align:center;"> 0.952 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.374 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1394C9_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> -0.010 </td>
    ##    <td style="text-align:center;"> -2.289, 2.268 </td>
    ##    <td style="text-align:center;"> 0.993 </td>
    ##    <td style="text-align:center;"> 0.993 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.581 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1428_D11gp120.avi/293F </td>
    ##    <td style="text-align:center;"> 0.941 </td>
    ##    <td style="text-align:center;"> -0.406, 2.289 </td>
    ##    <td style="text-align:center;"> 0.171 </td>
    ##    <td style="text-align:center;"> 0.418 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.876 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1428_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> 0.643 </td>
    ##    <td style="text-align:center;"> -1.367, 2.654 </td>
    ##    <td style="text-align:center;"> 0.531 </td>
    ##    <td style="text-align:center;"> 0.815 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.797 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 14281FD6 </td>
    ##    <td style="text-align:center;"> -0.437 </td>
    ##    <td style="text-align:center;"> -1.050, 0.175 </td>
    ##    <td style="text-align:center;"> 0.162 </td>
    ##    <td style="text-align:center;"> 0.636 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.634 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 9004S.gp140C.avi </td>
    ##    <td style="text-align:center;"> -0.010 </td>
    ##    <td style="text-align:center;"> -1.552, 1.533 </td>
    ##    <td style="text-align:center;"> 0.990 </td>
    ##    <td style="text-align:center;"> 0.990 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.689 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> A2441FD6 </td>
    ##    <td style="text-align:center;"> -0.111 </td>
    ##    <td style="text-align:center;"> -0.678, 0.456 </td>
    ##    <td style="text-align:center;"> 0.700 </td>
    ##    <td style="text-align:center;"> 0.700 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.568 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> AE.A244 V1V2 Tags/293F </td>
    ##    <td style="text-align:center;"> -0.161 </td>
    ##    <td style="text-align:center;"> -0.605, 0.282 </td>
    ##    <td style="text-align:center;"> 0.476 </td>
    ##    <td style="text-align:center;"> 0.635 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.299 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> BF1266_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> 0.146 </td>
    ##    <td style="text-align:center;"> -2.394, 2.687 </td>
    ##    <td style="text-align:center;"> 0.910 </td>
    ##    <td style="text-align:center;"> 0.915 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.891 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> C.1086C_V1_V2 Tags </td>
    ##    <td style="text-align:center;"> -0.109 </td>
    ##    <td style="text-align:center;"> -0.540, 0.322 </td>
    ##    <td style="text-align:center;"> 0.621 </td>
    ##    <td style="text-align:center;"> 0.827 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.735 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> Con 6 gp120/B </td>
    ##    <td style="text-align:center;"> 0.552 </td>
    ##    <td style="text-align:center;"> -1.203, 2.307 </td>
    ##    <td style="text-align:center;"> 0.537 </td>
    ##    <td style="text-align:center;"> 0.987 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.783 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> Con S gp140 CFI </td>
    ##    <td style="text-align:center;"> 0.370 </td>
    ##    <td style="text-align:center;"> -3.493, 4.233 </td>
    ##    <td style="text-align:center;"> 0.851 </td>
    ##    <td style="text-align:center;"> 0.851 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.822 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp140 C97ZA fibritin </td>
    ##    <td style="text-align:center;"> 0.662 </td>
    ##    <td style="text-align:center;"> -1.654, 2.978 </td>
    ##    <td style="text-align:center;"> 0.575 </td>
    ##    <td style="text-align:center;"> 0.888 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.961 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp140 Mos1 fibritin </td>
    ##    <td style="text-align:center;"> 0.874 </td>
    ##    <td style="text-align:center;"> -2.824, 4.572 </td>
    ##    <td style="text-align:center;"> 0.643 </td>
    ##    <td style="text-align:center;"> 0.677 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.919 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp41 </td>
    ##    <td style="text-align:center;"> 0.047 </td>
    ##    <td style="text-align:center;"> -1.582, 1.676 </td>
    ##    <td style="text-align:center;"> 0.955 </td>
    ##    <td style="text-align:center;"> 0.955 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.599 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70_B.CaseA_V1_V2 </td>
    ##    <td style="text-align:center;"> -0.319 </td>
    ##    <td style="text-align:center;"> -0.867, 0.228 </td>
    ##    <td style="text-align:center;"> 0.253 </td>
    ##    <td style="text-align:center;"> 0.772 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.334 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-001428.2.42 V1V2 </td>
    ##    <td style="text-align:center;"> -0.341 </td>
    ##    <td style="text-align:center;"> -0.866, 0.184 </td>
    ##    <td style="text-align:center;"> 0.203 </td>
    ##    <td style="text-align:center;"> 0.720 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.142 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-1012.11.TC21.3257 V1V2 </td>
    ##    <td style="text-align:center;"> -0.059 </td>
    ##    <td style="text-align:center;"> -0.501, 0.383 </td>
    ##    <td style="text-align:center;"> 0.795 </td>
    ##    <td style="text-align:center;"> 0.870 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.476 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-1394C9G1 V1V2 </td>
    ##    <td style="text-align:center;"> 0.043 </td>
    ##    <td style="text-align:center;"> -0.259, 0.344 </td>
    ##    <td style="text-align:center;"> 0.781 </td>
    ##    <td style="text-align:center;"> 0.781 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.516 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-62357.14 V1V2 </td>
    ##    <td style="text-align:center;"> -0.282 </td>
    ##    <td style="text-align:center;"> -0.596, 0.032 </td>
    ##    <td style="text-align:center;"> 0.078 </td>
    ##    <td style="text-align:center;"> 0.292 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.767 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-700010058 V1V2 </td>
    ##    <td style="text-align:center;"> -0.296 </td>
    ##    <td style="text-align:center;"> -0.743, 0.151 </td>
    ##    <td style="text-align:center;"> 0.195 </td>
    ##    <td style="text-align:center;"> 0.389 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.212 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-9004SS_A3_4 V1V2 </td>
    ##    <td style="text-align:center;"> -0.394 </td>
    ##    <td style="text-align:center;"> -0.830, 0.043 </td>
    ##    <td style="text-align:center;"> 0.077 </td>
    ##    <td style="text-align:center;"> 0.310 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.384 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-A244/PP V1V2 </td>
    ##    <td style="text-align:center;"> -0.185 </td>
    ##    <td style="text-align:center;"> -0.606, 0.237 </td>
    ##    <td style="text-align:center;"> 0.391 </td>
    ##    <td style="text-align:center;"> 0.391 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.550 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-BF1266_431a_V1V2 </td>
    ##    <td style="text-align:center;"> -0.121 </td>
    ##    <td style="text-align:center;"> -0.515, 0.272 </td>
    ##    <td style="text-align:center;"> 0.546 </td>
    ##    <td style="text-align:center;"> 0.804 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.523 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-Ce1086_B2 V1V2 </td>
    ##    <td style="text-align:center;"> -0.230 </td>
    ##    <td style="text-align:center;"> -0.640, 0.180 </td>
    ##    <td style="text-align:center;"> 0.271 </td>
    ##    <td style="text-align:center;"> 0.542 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.386 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-RHPA4259.7 V1V2 </td>
    ##    <td style="text-align:center;"> -0.079 </td>
    ##    <td style="text-align:center;"> -0.447, 0.289 </td>
    ##    <td style="text-align:center;"> 0.674 </td>
    ##    <td style="text-align:center;"> 0.674 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.443 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SF162.LS.D11gp120C.avi/293F </td>
    ##    <td style="text-align:center;"> 0.941 </td>
    ##    <td style="text-align:center;"> -1.159, 3.041 </td>
    ##    <td style="text-align:center;"> 0.380 </td>
    ##    <td style="text-align:center;"> 0.760 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.822 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SF162.LS.gp140C </td>
    ##    <td style="text-align:center;"> 0.057 </td>
    ##    <td style="text-align:center;"> -3.448, 3.561 </td>
    ##    <td style="text-align:center;"> 0.975 </td>
    ##    <td style="text-align:center;"> 0.995 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.589 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SHIV-SF162P3 gp70 V1V2 </td>
    ##    <td style="text-align:center;"> 0.218 </td>
    ##    <td style="text-align:center;"> -0.180, 0.615 </td>
    ##    <td style="text-align:center;"> 0.283 </td>
    ##    <td style="text-align:center;"> 0.387 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.946 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SHIVSF162P3.5gp140opt_avi/293F </td>
    ##    <td style="text-align:center;"> -0.298 </td>
    ##    <td style="text-align:center;"> -3.272, 2.676 </td>
    ##    <td style="text-align:center;"> 0.844 </td>
    ##    <td style="text-align:center;"> 0.952 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.745 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ## </tbody>
    ## <tfoot><tr><td style="padding: 0; " colspan="100%">
    ## <span style="font-style: italic;">Note: </span> <sup></sup> Results from Cox PH models adjusted for Regimen. <sup></sup> PH test p-value should be &gt; 0.05; significant indicates FDR &lt; 0.20.</td></tr></tfoot>
    ## </table><table class=" lightable-classic" style='font-family: "Arial Narrow", "Source Sans Pro", sans-serif; width: auto !important; margin-left: auto; margin-right: auto;border-bottom: 0;'>
    ## <caption>Cox PH Results for log_AUC_wk72</caption>
    ##  <thead>
    ##   <tr>
    ##    <th style="text-align:center;"> biomarker </th>
    ##    <th style="text-align:center;"> log(HR) </th>
    ##    <th style="text-align:center;"> CI </th>
    ##    <th style="text-align:center;"> pvalue </th>
    ##    <th style="text-align:center;"> p_adjusted </th>
    ##    <th style="text-align:center;"> significant </th>
    ##    <th style="text-align:center;"> ph_test </th>
    ##    <th style="text-align:center;"> coxph_asssumption </th>
    ##   </tr>
    ##  </thead>
    ## <tbody>
    ##   <tr>
    ##    <td style="text-align:center;"> 1012_11.TC21D11gp120.avi </td>
    ##    <td style="text-align:center;"> 0.835 </td>
    ##    <td style="text-align:center;"> -0.361, 2.030 </td>
    ##    <td style="text-align:center;"> 0.171 </td>
    ##    <td style="text-align:center;"> 0.342 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.084 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1012_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> 0.191 </td>
    ##    <td style="text-align:center;"> -1.117, 1.499 </td>
    ##    <td style="text-align:center;"> 0.775 </td>
    ##    <td style="text-align:center;"> 0.775 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.123 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1086C gp140C_avi </td>
    ##    <td style="text-align:center;"> 0.477 </td>
    ##    <td style="text-align:center;"> -0.833, 1.787 </td>
    ##    <td style="text-align:center;"> 0.475 </td>
    ##    <td style="text-align:center;"> 0.652 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.188 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1086C_D7gp120.avi/293F </td>
    ##    <td style="text-align:center;"> 0.250 </td>
    ##    <td style="text-align:center;"> -0.941, 1.440 </td>
    ##    <td style="text-align:center;"> 0.681 </td>
    ##    <td style="text-align:center;"> 0.945 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.049 </td>
    ##    <td style="text-align:center;"> Doesn't hold </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1394C9_G1.D11gp120.avi </td>
    ##    <td style="text-align:center;"> 0.167 </td>
    ##    <td style="text-align:center;"> -1.029, 1.363 </td>
    ##    <td style="text-align:center;"> 0.784 </td>
    ##    <td style="text-align:center;"> 0.952 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.014 </td>
    ##    <td style="text-align:center;"> Doesn't hold </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1394C9_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> -0.025 </td>
    ##    <td style="text-align:center;"> -1.156, 1.106 </td>
    ##    <td style="text-align:center;"> 0.966 </td>
    ##    <td style="text-align:center;"> 0.993 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.047 </td>
    ##    <td style="text-align:center;"> Doesn't hold </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1428_D11gp120.avi/293F </td>
    ##    <td style="text-align:center;"> 0.572 </td>
    ##    <td style="text-align:center;"> -0.485, 1.629 </td>
    ##    <td style="text-align:center;"> 0.289 </td>
    ##    <td style="text-align:center;"> 0.418 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.569 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1428_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> 0.283 </td>
    ##    <td style="text-align:center;"> -0.808, 1.375 </td>
    ##    <td style="text-align:center;"> 0.611 </td>
    ##    <td style="text-align:center;"> 0.815 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.438 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 14281FD6 </td>
    ##    <td style="text-align:center;"> -0.255 </td>
    ##    <td style="text-align:center;"> -0.882, 0.372 </td>
    ##    <td style="text-align:center;"> 0.425 </td>
    ##    <td style="text-align:center;"> 0.636 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.803 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 9004S.gp140C.avi </td>
    ##    <td style="text-align:center;"> 0.020 </td>
    ##    <td style="text-align:center;"> -0.629, 0.669 </td>
    ##    <td style="text-align:center;"> 0.952 </td>
    ##    <td style="text-align:center;"> 0.990 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.987 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> A2441FD6 </td>
    ##    <td style="text-align:center;"> -0.160 </td>
    ##    <td style="text-align:center;"> -0.856, 0.535 </td>
    ##    <td style="text-align:center;"> 0.651 </td>
    ##    <td style="text-align:center;"> 0.700 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.971 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> AE.A244 V1V2 Tags/293F </td>
    ##    <td style="text-align:center;"> 0.000 </td>
    ##    <td style="text-align:center;"> -0.466, 0.467 </td>
    ##    <td style="text-align:center;"> 0.998 </td>
    ##    <td style="text-align:center;"> 0.998 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.310 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> BF1266_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> 0.067 </td>
    ##    <td style="text-align:center;"> -1.171, 1.306 </td>
    ##    <td style="text-align:center;"> 0.915 </td>
    ##    <td style="text-align:center;"> 0.915 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.120 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> C.1086C_V1_V2 Tags </td>
    ##    <td style="text-align:center;"> -0.016 </td>
    ##    <td style="text-align:center;"> -0.474, 0.442 </td>
    ##    <td style="text-align:center;"> 0.946 </td>
    ##    <td style="text-align:center;"> 0.946 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.191 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> Con 6 gp120/B </td>
    ##    <td style="text-align:center;"> 0.192 </td>
    ##    <td style="text-align:center;"> -0.817, 1.202 </td>
    ##    <td style="text-align:center;"> 0.709 </td>
    ##    <td style="text-align:center;"> 0.987 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.235 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> Con S gp140 CFI </td>
    ##    <td style="text-align:center;"> 0.162 </td>
    ##    <td style="text-align:center;"> -1.386, 1.710 </td>
    ##    <td style="text-align:center;"> 0.837 </td>
    ##    <td style="text-align:center;"> 0.851 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.156 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp140 C97ZA fibritin </td>
    ##    <td style="text-align:center;"> 0.162 </td>
    ##    <td style="text-align:center;"> -0.901, 1.225 </td>
    ##    <td style="text-align:center;"> 0.765 </td>
    ##    <td style="text-align:center;"> 0.888 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.304 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp140 Mos1 fibritin </td>
    ##    <td style="text-align:center;"> 0.294 </td>
    ##    <td style="text-align:center;"> -1.089, 1.676 </td>
    ##    <td style="text-align:center;"> 0.677 </td>
    ##    <td style="text-align:center;"> 0.677 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.184 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp41 </td>
    ##    <td style="text-align:center;"> 0.495 </td>
    ##    <td style="text-align:center;"> -0.384, 1.374 </td>
    ##    <td style="text-align:center;"> 0.270 </td>
    ##    <td style="text-align:center;"> 0.540 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.648 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70_B.CaseA_V1_V2 </td>
    ##    <td style="text-align:center;"> -0.162 </td>
    ##    <td style="text-align:center;"> -0.538, 0.215 </td>
    ##    <td style="text-align:center;"> 0.400 </td>
    ##    <td style="text-align:center;"> 0.772 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.199 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-001428.2.42 V1V2 </td>
    ##    <td style="text-align:center;"> 0.088 </td>
    ##    <td style="text-align:center;"> -0.323, 0.500 </td>
    ##    <td style="text-align:center;"> 0.674 </td>
    ##    <td style="text-align:center;"> 0.741 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.732 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-1012.11.TC21.3257 V1V2 </td>
    ##    <td style="text-align:center;"> 0.036 </td>
    ##    <td style="text-align:center;"> -0.396, 0.468 </td>
    ##    <td style="text-align:center;"> 0.870 </td>
    ##    <td style="text-align:center;"> 0.870 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.569 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-1394C9G1 V1V2 </td>
    ##    <td style="text-align:center;"> 0.135 </td>
    ##    <td style="text-align:center;"> -0.123, 0.393 </td>
    ##    <td style="text-align:center;"> 0.304 </td>
    ##    <td style="text-align:center;"> 0.781 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.621 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-62357.14 V1V2 </td>
    ##    <td style="text-align:center;"> 0.080 </td>
    ##    <td style="text-align:center;"> -0.243, 0.403 </td>
    ##    <td style="text-align:center;"> 0.628 </td>
    ##    <td style="text-align:center;"> 0.628 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.248 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-700010058 V1V2 </td>
    ##    <td style="text-align:center;"> 0.166 </td>
    ##    <td style="text-align:center;"> -0.267, 0.599 </td>
    ##    <td style="text-align:center;"> 0.452 </td>
    ##    <td style="text-align:center;"> 0.602 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.742 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-9004SS_A3_4 V1V2 </td>
    ##    <td style="text-align:center;"> 0.074 </td>
    ##    <td style="text-align:center;"> -0.295, 0.444 </td>
    ##    <td style="text-align:center;"> 0.693 </td>
    ##    <td style="text-align:center;"> 0.924 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.984 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-A244/PP V1V2 </td>
    ##    <td style="text-align:center;"> 0.268 </td>
    ##    <td style="text-align:center;"> -0.069, 0.606 </td>
    ##    <td style="text-align:center;"> 0.119 </td>
    ##    <td style="text-align:center;"> 0.373 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.751 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-BF1266_431a_V1V2 </td>
    ##    <td style="text-align:center;"> -0.051 </td>
    ##    <td style="text-align:center;"> -0.347, 0.245 </td>
    ##    <td style="text-align:center;"> 0.734 </td>
    ##    <td style="text-align:center;"> 0.804 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.498 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-Ce1086_B2 V1V2 </td>
    ##    <td style="text-align:center;"> 0.136 </td>
    ##    <td style="text-align:center;"> -0.246, 0.519 </td>
    ##    <td style="text-align:center;"> 0.485 </td>
    ##    <td style="text-align:center;"> 0.590 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.139 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-RHPA4259.7 V1V2 </td>
    ##    <td style="text-align:center;"> -0.077 </td>
    ##    <td style="text-align:center;"> -0.377, 0.222 </td>
    ##    <td style="text-align:center;"> 0.614 </td>
    ##    <td style="text-align:center;"> 0.674 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.243 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SF162.LS.D11gp120C.avi/293F </td>
    ##    <td style="text-align:center;"> -0.110 </td>
    ##    <td style="text-align:center;"> -1.277, 1.057 </td>
    ##    <td style="text-align:center;"> 0.854 </td>
    ##    <td style="text-align:center;"> 0.854 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.013 </td>
    ##    <td style="text-align:center;"> Doesn't hold </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SF162.LS.gp140C </td>
    ##    <td style="text-align:center;"> 0.005 </td>
    ##    <td style="text-align:center;"> -1.504, 1.513 </td>
    ##    <td style="text-align:center;"> 0.995 </td>
    ##    <td style="text-align:center;"> 0.995 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.126 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SHIV-SF162P3 gp70 V1V2 </td>
    ##    <td style="text-align:center;"> 0.200 </td>
    ##    <td style="text-align:center;"> -0.171, 0.570 </td>
    ##    <td style="text-align:center;"> 0.291 </td>
    ##    <td style="text-align:center;"> 0.387 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.622 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SHIVSF162P3.5gp140opt_avi/293F </td>
    ##    <td style="text-align:center;"> 0.040 </td>
    ##    <td style="text-align:center;"> -1.280, 1.360 </td>
    ##    <td style="text-align:center;"> 0.952 </td>
    ##    <td style="text-align:center;"> 0.952 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.117 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ## </tbody>
    ## <tfoot><tr><td style="padding: 0; " colspan="100%">
    ## <span style="font-style: italic;">Note: </span> <sup></sup> Results from Cox PH models adjusted for Regimen. <sup></sup> PH test p-value should be &gt; 0.05; significant indicates FDR &lt; 0.20.</td></tr></tfoot>
    ## </table><table class=" lightable-classic" style='font-family: "Arial Narrow", "Source Sans Pro", sans-serif; width: auto !important; margin-left: auto; margin-right: auto;border-bottom: 0;'>
    ## <caption>Cox PH Results for log_fold_decline</caption>
    ##  <thead>
    ##   <tr>
    ##    <th style="text-align:center;"> biomarker </th>
    ##    <th style="text-align:center;"> log(HR) </th>
    ##    <th style="text-align:center;"> CI </th>
    ##    <th style="text-align:center;"> pvalue </th>
    ##    <th style="text-align:center;"> p_adjusted </th>
    ##    <th style="text-align:center;"> significant </th>
    ##    <th style="text-align:center;"> ph_test </th>
    ##    <th style="text-align:center;"> coxph_asssumption </th>
    ##   </tr>
    ##  </thead>
    ## <tbody>
    ##   <tr>
    ##    <td style="text-align:center;"> 1012_11.TC21D11gp120.avi </td>
    ##    <td style="text-align:center;"> -0.673 </td>
    ##    <td style="text-align:center;"> -2.272, 0.926 </td>
    ##    <td style="text-align:center;"> 0.409 </td>
    ##    <td style="text-align:center;"> 0.409 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.080 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1012_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> -0.427 </td>
    ##    <td style="text-align:center;"> -1.984, 1.130 </td>
    ##    <td style="text-align:center;"> 0.591 </td>
    ##    <td style="text-align:center;"> 0.775 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.070 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1086C gp140C_avi </td>
    ##    <td style="text-align:center;"> -0.493 </td>
    ##    <td style="text-align:center;"> -2.070, 1.083 </td>
    ##    <td style="text-align:center;"> 0.540 </td>
    ##    <td style="text-align:center;"> 0.652 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.136 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1086C_D7gp120.avi/293F </td>
    ##    <td style="text-align:center;"> -0.624 </td>
    ##    <td style="text-align:center;"> -2.070, 0.822 </td>
    ##    <td style="text-align:center;"> 0.398 </td>
    ##    <td style="text-align:center;"> 0.945 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.040 </td>
    ##    <td style="text-align:center;"> Doesn't hold </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1394C9_G1.D11gp120.avi </td>
    ##    <td style="text-align:center;"> -0.537 </td>
    ##    <td style="text-align:center;"> -2.294, 1.220 </td>
    ##    <td style="text-align:center;"> 0.549 </td>
    ##    <td style="text-align:center;"> 0.952 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.040 </td>
    ##    <td style="text-align:center;"> Doesn't hold </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1394C9_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> -0.186 </td>
    ##    <td style="text-align:center;"> -1.615, 1.243 </td>
    ##    <td style="text-align:center;"> 0.798 </td>
    ##    <td style="text-align:center;"> 0.993 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.018 </td>
    ##    <td style="text-align:center;"> Doesn't hold </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1428_D11gp120.avi/293F </td>
    ##    <td style="text-align:center;"> -0.268 </td>
    ##    <td style="text-align:center;"> -1.824, 1.287 </td>
    ##    <td style="text-align:center;"> 0.735 </td>
    ##    <td style="text-align:center;"> 0.735 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.488 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1428_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> -0.378 </td>
    ##    <td style="text-align:center;"> -1.836, 1.080 </td>
    ##    <td style="text-align:center;"> 0.611 </td>
    ##    <td style="text-align:center;"> 0.815 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.149 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 14281FD6 </td>
    ##    <td style="text-align:center;"> -0.271 </td>
    ##    <td style="text-align:center;"> -1.137, 0.596 </td>
    ##    <td style="text-align:center;"> 0.540 </td>
    ##    <td style="text-align:center;"> 0.636 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.596 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 9004S.gp140C.avi </td>
    ##    <td style="text-align:center;"> -0.055 </td>
    ##    <td style="text-align:center;"> -0.796, 0.687 </td>
    ##    <td style="text-align:center;"> 0.885 </td>
    ##    <td style="text-align:center;"> 0.990 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.999 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> A2441FD6 </td>
    ##    <td style="text-align:center;"> 0.322 </td>
    ##    <td style="text-align:center;"> -0.409, 1.053 </td>
    ##    <td style="text-align:center;"> 0.387 </td>
    ##    <td style="text-align:center;"> 0.700 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.404 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> AE.A244 V1V2 Tags/293F </td>
    ##    <td style="text-align:center;"> -0.365 </td>
    ##    <td style="text-align:center;"> -0.968, 0.238 </td>
    ##    <td style="text-align:center;"> 0.235 </td>
    ##    <td style="text-align:center;"> 0.470 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.791 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> BF1266_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> -0.268 </td>
    ##    <td style="text-align:center;"> -1.851, 1.314 </td>
    ##    <td style="text-align:center;"> 0.740 </td>
    ##    <td style="text-align:center;"> 0.915 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.033 </td>
    ##    <td style="text-align:center;"> Doesn't hold </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> C.1086C_V1_V2 Tags </td>
    ##    <td style="text-align:center;"> -0.386 </td>
    ##    <td style="text-align:center;"> -1.122, 0.350 </td>
    ##    <td style="text-align:center;"> 0.304 </td>
    ##    <td style="text-align:center;"> 0.608 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.147 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> Con 6 gp120/B </td>
    ##    <td style="text-align:center;"> -0.006 </td>
    ##    <td style="text-align:center;"> -0.738, 0.726 </td>
    ##    <td style="text-align:center;"> 0.987 </td>
    ##    <td style="text-align:center;"> 0.987 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.993 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> Con S gp140 CFI </td>
    ##    <td style="text-align:center;"> -0.578 </td>
    ##    <td style="text-align:center;"> -2.722, 1.565 </td>
    ##    <td style="text-align:center;"> 0.597 </td>
    ##    <td style="text-align:center;"> 0.851 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.232 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp140 C97ZA fibritin </td>
    ##    <td style="text-align:center;"> -0.193 </td>
    ##    <td style="text-align:center;"> -1.623, 1.236 </td>
    ##    <td style="text-align:center;"> 0.791 </td>
    ##    <td style="text-align:center;"> 0.888 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.159 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp140 Mos1 fibritin </td>
    ##    <td style="text-align:center;"> -0.513 </td>
    ##    <td style="text-align:center;"> -2.194, 1.167 </td>
    ##    <td style="text-align:center;"> 0.549 </td>
    ##    <td style="text-align:center;"> 0.677 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.209 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp41 </td>
    ##    <td style="text-align:center;"> -0.550 </td>
    ##    <td style="text-align:center;"> -2.002, 0.902 </td>
    ##    <td style="text-align:center;"> 0.458 </td>
    ##    <td style="text-align:center;"> 0.611 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.902 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70_B.CaseA_V1_V2 </td>
    ##    <td style="text-align:center;"> 0.091 </td>
    ##    <td style="text-align:center;"> -0.525, 0.707 </td>
    ##    <td style="text-align:center;"> 0.772 </td>
    ##    <td style="text-align:center;"> 0.772 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.438 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-001428.2.42 V1V2 </td>
    ##    <td style="text-align:center;"> -0.280 </td>
    ##    <td style="text-align:center;"> -0.880, 0.320 </td>
    ##    <td style="text-align:center;"> 0.360 </td>
    ##    <td style="text-align:center;"> 0.720 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.449 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-1012.11.TC21.3257 V1V2 </td>
    ##    <td style="text-align:center;"> -0.322 </td>
    ##    <td style="text-align:center;"> -0.892, 0.248 </td>
    ##    <td style="text-align:center;"> 0.268 </td>
    ##    <td style="text-align:center;"> 0.757 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.415 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-1394C9G1 V1V2 </td>
    ##    <td style="text-align:center;"> 0.053 </td>
    ##    <td style="text-align:center;"> -0.262, 0.367 </td>
    ##    <td style="text-align:center;"> 0.743 </td>
    ##    <td style="text-align:center;"> 0.781 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.831 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-62357.14 V1V2 </td>
    ##    <td style="text-align:center;"> -0.203 </td>
    ##    <td style="text-align:center;"> -0.592, 0.187 </td>
    ##    <td style="text-align:center;"> 0.308 </td>
    ##    <td style="text-align:center;"> 0.410 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.300 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-700010058 V1V2 </td>
    ##    <td style="text-align:center;"> -0.375 </td>
    ##    <td style="text-align:center;"> -0.926, 0.175 </td>
    ##    <td style="text-align:center;"> 0.181 </td>
    ##    <td style="text-align:center;"> 0.389 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.799 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-9004SS_A3_4 V1V2 </td>
    ##    <td style="text-align:center;"> 0.006 </td>
    ##    <td style="text-align:center;"> -0.411, 0.422 </td>
    ##    <td style="text-align:center;"> 0.979 </td>
    ##    <td style="text-align:center;"> 0.979 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.705 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-A244/PP V1V2 </td>
    ##    <td style="text-align:center;"> -0.287 </td>
    ##    <td style="text-align:center;"> -0.714, 0.139 </td>
    ##    <td style="text-align:center;"> 0.187 </td>
    ##    <td style="text-align:center;"> 0.373 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.464 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-BF1266_431a_V1V2 </td>
    ##    <td style="text-align:center;"> -0.127 </td>
    ##    <td style="text-align:center;"> -0.561, 0.307 </td>
    ##    <td style="text-align:center;"> 0.568 </td>
    ##    <td style="text-align:center;"> 0.804 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.527 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-Ce1086_B2 V1V2 </td>
    ##    <td style="text-align:center;"> -0.156 </td>
    ##    <td style="text-align:center;"> -0.725, 0.413 </td>
    ##    <td style="text-align:center;"> 0.590 </td>
    ##    <td style="text-align:center;"> 0.590 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.484 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-RHPA4259.7 V1V2 </td>
    ##    <td style="text-align:center;"> 0.115 </td>
    ##    <td style="text-align:center;"> -0.355, 0.584 </td>
    ##    <td style="text-align:center;"> 0.632 </td>
    ##    <td style="text-align:center;"> 0.674 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.439 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SF162.LS.D11gp120C.avi/293F </td>
    ##    <td style="text-align:center;"> -0.188 </td>
    ##    <td style="text-align:center;"> -1.571, 1.195 </td>
    ##    <td style="text-align:center;"> 0.790 </td>
    ##    <td style="text-align:center;"> 0.854 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.011 </td>
    ##    <td style="text-align:center;"> Doesn't hold </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SF162.LS.gp140C </td>
    ##    <td style="text-align:center;"> -0.152 </td>
    ##    <td style="text-align:center;"> -2.081, 1.777 </td>
    ##    <td style="text-align:center;"> 0.877 </td>
    ##    <td style="text-align:center;"> 0.995 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.150 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SHIV-SF162P3 gp70 V1V2 </td>
    ##    <td style="text-align:center;"> -0.658 </td>
    ##    <td style="text-align:center;"> -1.359, 0.043 </td>
    ##    <td style="text-align:center;"> 0.066 </td>
    ##    <td style="text-align:center;"> 0.263 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.615 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SHIVSF162P3.5gp140opt_avi/293F </td>
    ##    <td style="text-align:center;"> -0.447 </td>
    ##    <td style="text-align:center;"> -2.058, 1.163 </td>
    ##    <td style="text-align:center;"> 0.586 </td>
    ##    <td style="text-align:center;"> 0.952 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.073 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ## </tbody>
    ## <tfoot><tr><td style="padding: 0; " colspan="100%">
    ## <span style="font-style: italic;">Note: </span> <sup></sup> Results from Cox PH models adjusted for Regimen. <sup></sup> PH test p-value should be &gt; 0.05; significant indicates FDR &lt; 0.20.</td></tr></tfoot>
    ## </table><table class=" lightable-classic" style='font-family: "Arial Narrow", "Source Sans Pro", sans-serif; width: auto !important; margin-left: auto; margin-right: auto;border-bottom: 0;'>
    ## <caption>Cox PH Results for log_fold_rise</caption>
    ##  <thead>
    ##   <tr>
    ##    <th style="text-align:center;"> biomarker </th>
    ##    <th style="text-align:center;"> log(HR) </th>
    ##    <th style="text-align:center;"> CI </th>
    ##    <th style="text-align:center;"> pvalue </th>
    ##    <th style="text-align:center;"> p_adjusted </th>
    ##    <th style="text-align:center;"> significant </th>
    ##    <th style="text-align:center;"> ph_test </th>
    ##    <th style="text-align:center;"> coxph_asssumption </th>
    ##   </tr>
    ##  </thead>
    ## <tbody>
    ##   <tr>
    ##    <td style="text-align:center;"> 1012_11.TC21D11gp120.avi </td>
    ##    <td style="text-align:center;"> 0.234 </td>
    ##    <td style="text-align:center;"> -0.170, 0.637 </td>
    ##    <td style="text-align:center;"> 0.256 </td>
    ##    <td style="text-align:center;"> 0.342 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.317 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1012_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> -0.100 </td>
    ##    <td style="text-align:center;"> -0.541, 0.341 </td>
    ##    <td style="text-align:center;"> 0.657 </td>
    ##    <td style="text-align:center;"> 0.775 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.766 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1086C gp140C_avi </td>
    ##    <td style="text-align:center;"> 0.096 </td>
    ##    <td style="text-align:center;"> -0.320, 0.511 </td>
    ##    <td style="text-align:center;"> 0.652 </td>
    ##    <td style="text-align:center;"> 0.652 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.765 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1086C_D7gp120.avi/293F </td>
    ##    <td style="text-align:center;"> 0.038 </td>
    ##    <td style="text-align:center;"> -0.431, 0.507 </td>
    ##    <td style="text-align:center;"> 0.873 </td>
    ##    <td style="text-align:center;"> 0.945 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.422 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1394C9_G1.D11gp120.avi </td>
    ##    <td style="text-align:center;"> 0.065 </td>
    ##    <td style="text-align:center;"> -0.310, 0.441 </td>
    ##    <td style="text-align:center;"> 0.732 </td>
    ##    <td style="text-align:center;"> 0.952 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.415 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1394C9_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> -0.085 </td>
    ##    <td style="text-align:center;"> -0.533, 0.363 </td>
    ##    <td style="text-align:center;"> 0.710 </td>
    ##    <td style="text-align:center;"> 0.993 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.502 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1428_D11gp120.avi/293F </td>
    ##    <td style="text-align:center;"> 0.203 </td>
    ##    <td style="text-align:center;"> -0.192, 0.599 </td>
    ##    <td style="text-align:center;"> 0.314 </td>
    ##    <td style="text-align:center;"> 0.418 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.416 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 1428_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> -0.012 </td>
    ##    <td style="text-align:center;"> -0.372, 0.348 </td>
    ##    <td style="text-align:center;"> 0.947 </td>
    ##    <td style="text-align:center;"> 0.947 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.723 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 14281FD6 </td>
    ##    <td style="text-align:center;"> 0.090 </td>
    ##    <td style="text-align:center;"> -0.284, 0.464 </td>
    ##    <td style="text-align:center;"> 0.636 </td>
    ##    <td style="text-align:center;"> 0.636 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.539 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> 9004S.gp140C.avi </td>
    ##    <td style="text-align:center;"> -0.049 </td>
    ##    <td style="text-align:center;"> -0.672, 0.573 </td>
    ##    <td style="text-align:center;"> 0.877 </td>
    ##    <td style="text-align:center;"> 0.990 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.692 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> A2441FD6 </td>
    ##    <td style="text-align:center;"> 0.166 </td>
    ##    <td style="text-align:center;"> -0.154, 0.485 </td>
    ##    <td style="text-align:center;"> 0.309 </td>
    ##    <td style="text-align:center;"> 0.700 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.358 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> AE.A244 V1V2 Tags/293F </td>
    ##    <td style="text-align:center;"> -0.228 </td>
    ##    <td style="text-align:center;"> -0.529, 0.073 </td>
    ##    <td style="text-align:center;"> 0.137 </td>
    ##    <td style="text-align:center;"> 0.470 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.612 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> BF1266_gp140C.avi/293F </td>
    ##    <td style="text-align:center;"> -0.060 </td>
    ##    <td style="text-align:center;"> -0.495, 0.376 </td>
    ##    <td style="text-align:center;"> 0.788 </td>
    ##    <td style="text-align:center;"> 0.915 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.791 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> C.1086C_V1_V2 Tags </td>
    ##    <td style="text-align:center;"> -0.168 </td>
    ##    <td style="text-align:center;"> -0.481, 0.146 </td>
    ##    <td style="text-align:center;"> 0.294 </td>
    ##    <td style="text-align:center;"> 0.608 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.542 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> Con 6 gp120/B </td>
    ##    <td style="text-align:center;"> 0.038 </td>
    ##    <td style="text-align:center;"> -0.389, 0.465 </td>
    ##    <td style="text-align:center;"> 0.860 </td>
    ##    <td style="text-align:center;"> 0.987 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.510 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> Con S gp140 CFI </td>
    ##    <td style="text-align:center;"> 0.139 </td>
    ##    <td style="text-align:center;"> -0.309, 0.587 </td>
    ##    <td style="text-align:center;"> 0.543 </td>
    ##    <td style="text-align:center;"> 0.851 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.427 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp140 C97ZA fibritin </td>
    ##    <td style="text-align:center;"> 0.028 </td>
    ##    <td style="text-align:center;"> -0.362, 0.418 </td>
    ##    <td style="text-align:center;"> 0.888 </td>
    ##    <td style="text-align:center;"> 0.888 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.594 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp140 Mos1 fibritin </td>
    ##    <td style="text-align:center;"> 0.170 </td>
    ##    <td style="text-align:center;"> -0.272, 0.612 </td>
    ##    <td style="text-align:center;"> 0.450 </td>
    ##    <td style="text-align:center;"> 0.677 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.863 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp41 </td>
    ##    <td style="text-align:center;"> -0.469 </td>
    ##    <td style="text-align:center;"> -1.029, 0.090 </td>
    ##    <td style="text-align:center;"> 0.100 </td>
    ##    <td style="text-align:center;"> 0.401 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.966 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70_B.CaseA_V1_V2 </td>
    ##    <td style="text-align:center;"> -0.062 </td>
    ##    <td style="text-align:center;"> -0.329, 0.205 </td>
    ##    <td style="text-align:center;"> 0.647 </td>
    ##    <td style="text-align:center;"> 0.772 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.513 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-001428.2.42 V1V2 </td>
    ##    <td style="text-align:center;"> 0.050 </td>
    ##    <td style="text-align:center;"> -0.249, 0.350 </td>
    ##    <td style="text-align:center;"> 0.741 </td>
    ##    <td style="text-align:center;"> 0.741 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.533 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-1012.11.TC21.3257 V1V2 </td>
    ##    <td style="text-align:center;"> 0.119 </td>
    ##    <td style="text-align:center;"> -0.146, 0.385 </td>
    ##    <td style="text-align:center;"> 0.379 </td>
    ##    <td style="text-align:center;"> 0.757 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.830 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-1394C9G1 V1V2 </td>
    ##    <td style="text-align:center;"> 0.051 </td>
    ##    <td style="text-align:center;"> -0.160, 0.261 </td>
    ##    <td style="text-align:center;"> 0.636 </td>
    ##    <td style="text-align:center;"> 0.781 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.441 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-62357.14 V1V2 </td>
    ##    <td style="text-align:center;"> -0.190 </td>
    ##    <td style="text-align:center;"> -0.447, 0.066 </td>
    ##    <td style="text-align:center;"> 0.146 </td>
    ##    <td style="text-align:center;"> 0.292 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.495 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-700010058 V1V2 </td>
    ##    <td style="text-align:center;"> -0.047 </td>
    ##    <td style="text-align:center;"> -0.315, 0.221 </td>
    ##    <td style="text-align:center;"> 0.731 </td>
    ##    <td style="text-align:center;"> 0.731 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.725 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-9004SS_A3_4 V1V2 </td>
    ##    <td style="text-align:center;"> -0.142 </td>
    ##    <td style="text-align:center;"> -0.507, 0.223 </td>
    ##    <td style="text-align:center;"> 0.446 </td>
    ##    <td style="text-align:center;"> 0.892 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.476 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-A244/PP V1V2 </td>
    ##    <td style="text-align:center;"> -0.124 </td>
    ##    <td style="text-align:center;"> -0.381, 0.133 </td>
    ##    <td style="text-align:center;"> 0.344 </td>
    ##    <td style="text-align:center;"> 0.391 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.298 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-BF1266_431a_V1V2 </td>
    ##    <td style="text-align:center;"> -0.036 </td>
    ##    <td style="text-align:center;"> -0.321, 0.249 </td>
    ##    <td style="text-align:center;"> 0.804 </td>
    ##    <td style="text-align:center;"> 0.804 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.149 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-Ce1086_B2 V1V2 </td>
    ##    <td style="text-align:center;"> -0.352 </td>
    ##    <td style="text-align:center;"> -0.696, -0.008 </td>
    ##    <td style="text-align:center;"> 0.045 </td>
    ##    <td style="text-align:center;"> 0.181 </td>
    ##    <td style="text-align:center;"> yes </td>
    ##    <td style="text-align:center;"> 0.295 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> gp70-RHPA4259.7 V1V2 </td>
    ##    <td style="text-align:center;"> -0.082 </td>
    ##    <td style="text-align:center;"> -0.337, 0.173 </td>
    ##    <td style="text-align:center;"> 0.528 </td>
    ##    <td style="text-align:center;"> 0.674 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.981 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SF162.LS.D11gp120C.avi/293F </td>
    ##    <td style="text-align:center;"> 0.419 </td>
    ##    <td style="text-align:center;"> 0.013, 0.826 </td>
    ##    <td style="text-align:center;"> 0.043 </td>
    ##    <td style="text-align:center;"> 0.173 </td>
    ##    <td style="text-align:center;"> yes </td>
    ##    <td style="text-align:center;"> 0.872 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SF162.LS.gp140C </td>
    ##    <td style="text-align:center;"> 0.086 </td>
    ##    <td style="text-align:center;"> -0.266, 0.437 </td>
    ##    <td style="text-align:center;"> 0.633 </td>
    ##    <td style="text-align:center;"> 0.995 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.757 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SHIV-SF162P3 gp70 V1V2 </td>
    ##    <td style="text-align:center;"> 0.079 </td>
    ##    <td style="text-align:center;"> -0.193, 0.351 </td>
    ##    <td style="text-align:center;"> 0.568 </td>
    ##    <td style="text-align:center;"> 0.568 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.596 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ##   <tr>
    ##    <td style="text-align:center;"> SHIVSF162P3.5gp140opt_avi/293F </td>
    ##    <td style="text-align:center;"> -0.075 </td>
    ##    <td style="text-align:center;"> -0.427, 0.277 </td>
    ##    <td style="text-align:center;"> 0.676 </td>
    ##    <td style="text-align:center;"> 0.952 </td>
    ##    <td style="text-align:center;"> no </td>
    ##    <td style="text-align:center;"> 0.557 </td>
    ##    <td style="text-align:center;"> Holds </td>
    ##   </tr>
    ## </tbody>
    ## <tfoot><tr><td style="padding: 0; " colspan="100%">
    ## <span style="font-style: italic;">Note: </span> <sup></sup> Results from Cox PH models adjusted for Regimen. <sup></sup> PH test p-value should be &gt; 0.05; significant indicates FDR &lt; 0.20.</td></tr></tfoot>
    ## </table>
