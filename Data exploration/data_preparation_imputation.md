Data Preparation and Imputation
================
Swarna Chowdhury

``` r
# General info 
#
# Created: 2025-06-03
#
# Author: Swarna Chowdhury
#
# Program: data_preparation_imputation.Rmd
# 
# Description: Data preparation by creating fold rise and fold decline variables, and imputing the missing data for peak immunity and pre-challenge time points, and preliminary PCA and UMAP analysis for log AUC. 
#     
# Modified 20250604: added PCA and UMAP
# Modified 20250610: added imputed column, log10 transformed AUC
# Modified 20250613: added fold change variables using fibackgroundnegative
# Modified 20250616: updated fold change calculation by using FI_bkgd_new (setting <1 to 1 from fibackgroundnegative) and imputation on log10 scale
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
library(e1071) 
```

# Introduction

Reading in the NHP 13-19 data, creating fold rise and fold decline
variables, and impute the missing data (on log10 scale) for peak
immunity and pre-challenge time points using the MICE package
(predictive mean matching). Also, we project the 34 immunogenicity
measurements (log AUC) into 2 (latent) dimensions for visualization
using two different dimension reduction methods: principal component
analysis (PCA), and uniform manifold approximation and projection
(UMAP). Lastly, performed K-means clustering for both PCA and UMAP.

## Prepare the data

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

We will not use the sham group in our analysis, and so we’ll exclude
this group.

``` r
df_nhp_nosham <-df_nhp %>% 
  filter(str_detect(Regimen,"Sham",negate=T))

df_bama_nosham <- df_bama %>% 
  anti_join(df_nhp %>% 
              filter(str_detect(Regimen,"Sham",
                                negate=F)) %>% 
              select(participantid=animal_ID),
              by="participantid")
```

The data only includes observed rows (i.e., combinations that were
measured). The missingness is “structural” — a value should exist but
it’s missing entirely from the dataset, which is why we will use
complete().

``` r
# Filter by dilution 80 and visits of interest, and adding new variables
df_filtered <- df_bama_nosham %>%
  filter(dilution == 80, visitid %in% c(3, 56, 72)) %>%
  mutate(
    FI_bkgd_new = ifelse(fibackgroundnegative < 1, 1, fibackgroundnegative), # for fold change calculation
    log_FI_bkgd_new = log10(FI_bkgd_new),  # log10 scale for all exposures
    log_AUC = log10(SAS_AUC_22KT)
  )

df_complete_wk3 <- df_filtered %>%
  filter(visitid == 3) %>%
  complete(participantid, analyte) %>%
  mutate(visitid = 3) # keeping for computing fold change

df_complete_wk56 <- df_filtered %>%
  filter(visitid == 56) %>%
  complete(participantid, analyte) %>%
  mutate(visitid = 56)

df_complete_wk72 <- df_filtered %>%
  filter(visitid == 72) %>%
  complete(participantid, analyte) %>%
  mutate(visitid = 72)

df_complete_all <- bind_rows(df_complete_wk3, df_complete_wk56, df_complete_wk72)
```

We’ll now calculate the fold change variable on the log10 scale:

- Log10-transformed Fold rise: calculated as log10(FI_bkgd_new) at week
  56 (peak) - log10(FI_bkgd_new) at week 3 (baseline).
- Log10-transformed Fold decline: calculated as log10(FI_bkgd_new) at
  week 56 (peak) - log10(FI_bkgd_new) at week 72 (pre-challenge).

``` r
# Reshape to wide and calculate fold changes
df_foldchange <- df_complete_all %>%
  select(participantid, analyte, visitid, log_FI_bkgd_new) %>%
  pivot_wider(
    names_from = visitid,
    values_from = log_FI_bkgd_new,
    names_prefix = "wk_"
  ) %>%
  mutate(
    log_fold_rise = wk_56 - wk_3,
    log_fold_decline = wk_56 - wk_72
  ) %>%
  select(participantid, analyte, log_fold_rise, log_fold_decline)

# Merge into long-format data
df_complete_all <- df_complete_all  %>%
  filter(visitid %in% c(56, 72)) %>% # removing week 3 
  left_join(df_foldchange, by = c("participantid", "analyte")) %>%
  mutate(
    log_fold_change = case_when(
      visitid == 56 ~ log_fold_rise,
      visitid == 72 ~ log_fold_decline
    ),
    fold_type = case_when(
      visitid == 56 ~ "rise",
      visitid == 72 ~ "decline"
    )
  ) %>%
  select(-log_fold_rise, -log_fold_decline)  # removing intermediate columns
```

There are some missing values in the log_fold_change variable.

``` r
# Summary
summary(df_complete_all$log_fold_change)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
    ## -2.3309  0.5161  1.1614  1.7683  3.0653  4.5141     215

## Using mice for looking at missing data pattern

``` r
md.pattern(df_complete_all)
```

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

``` r
aggr_plot <- aggr(df_complete_all, col=c('navyblue','red'), numbers=TRUE, sortVars=TRUE, labels=names(df_complete_all), cex.axis=.7, gap=3, ylab=c("Histogram of missing data","Pattern"))
```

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

``` r
# Use predictive mean matching
temp <- mice(df_complete_all %>%
              select(log_AUC, log_fold_change, participantid, analyte, visitid), 
             # keeping a few relevant variables 
            method = "pmm",
            m = 5,
            seed = 616)

saveRDS(temp, "temp.rds")
```

``` r
# Load the RDS data
temp <- readRDS("temp.rds")

# Create two indicators for imputation
imputed_auc <- rep(0, nrow(df_complete_all))
imputed_fold <- rep(0, nrow(df_complete_all))

# Identify row indices that were imputed for each variable
imputed_auc_rows <- as.numeric(rownames(temp$imp$log_AUC))
imputed_fold_rows <- as.numeric(rownames(temp$imp$log_fold_change))

# Assign flags
imputed_auc[imputed_auc_rows] <- 1
imputed_fold[imputed_fold_rows] <- 1

# Extract imputed dataset (1st completed set)
df_imputed <- complete(temp, 1)

# Add imputation flags
df_imputed$imputed_auc <- imputed_auc
df_imputed$imputed_fold <- imputed_fold

# Summary of the imputed dataframe
cat("Summary of the imputed dataframe:")
```

    ## Summary of the imputed dataframe:

``` r
summary(df_imputed)
```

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

``` r
# Update older data
df_complete_all$log_AUC <- df_imputed$log_AUC
df_complete_all$log_fold_change   <- df_imputed$log_fold_change
df_complete_all$imputed_auc   <- df_imputed$imputed_auc
df_complete_all$imputed_fold  <- df_imputed$imputed_fold

# save as rds data
saveRDS(df_complete_all, "df_imputed.rds")
```

## Distribution of Fold Rise

``` r
# Read data
df_imputed <- readRDS("df_imputed.rds")

# Filter for fold rise rows (visitid == 56)
df_rise <- df_imputed %>% filter(visitid == 56, fold_type == "rise")

# Plot histogram
ggplot(df_rise, aes(x = log_fold_change)) +
  geom_histogram(bins = 30, fill = "skyblue", color = "white") +
  labs(title = "Distribution of log10-transformed Fold Rise", x = "log10(Fold Rise)", y = "Count")
```

<img src="data_preparation_imputation_files/figure-gfm/foldrise_dist, options-1.png"  style="display: block; margin: auto;" />

``` r
# Q-Q plot
qqnorm(df_rise$log_fold_change, main = "Q-Q Plot: log10(Fold Rise)")
qqline(df_rise$log_fold_change)
```

<img src="data_preparation_imputation_files/figure-gfm/foldrise_dist, options-2.png"  style="display: block; margin: auto;" />

## Distribution of Fold decline

``` r
# Filter for fold decline rows (visitid == 72)
df_decline <- df_imputed %>% filter(visitid == 72, fold_type == "decline")

# Plot histogram
ggplot(df_decline, aes(x = log_fold_change)) +
  geom_histogram(bins = 30, fill = "skyblue", color = "white") +
  labs(title = "Distribution of log10-transformed Fold Decline", x = "log10(Fold Decline)", y = "Count")
```

<img src="data_preparation_imputation_files/figure-gfm/folddecline_dist, options-1.png"  style="display: block; margin: auto;" />

``` r
# Q-Q plot
qqnorm(df_decline$log_fold_change, main = "Q-Q Plot: log10(Fold Decline)")
qqline(df_decline$log_fold_change)
```

<img src="data_preparation_imputation_files/figure-gfm/folddecline_dist, options-2.png"  style="display: block; margin: auto;" />

# Principal Component Analysis (PCA): log AUC

``` r
# Peak immunity: Week 56
df_wide_56 <- df_imputed %>%
  filter(visitid == 56) %>%
  pivot_wider(
    id_cols = participantid,
    names_from = analyte,
    values_from = log_AUC
  )

# Pre-challenge: Week 72
df_wide_72 <- df_imputed %>%
  filter(visitid == 72) %>%
  pivot_wider(
    id_cols = participantid,
    names_from = analyte,
    values_from = log_AUC
  )

# PCA for Week 56
pca_56 <- prcomp(df_wide_56 %>% select(-participantid), scale. = TRUE)

# PCA for Week 72
pca_72 <- prcomp(df_wide_72 %>% select(-participantid), scale. = TRUE)

# PCA plot for Week 56
pca_56_df <- data.frame(participantid = df_wide_56$participantid,
                        PC1 = pca_56$x[,1],
                        PC2 = pca_56$x[,2])

ggplot(pca_56_df, aes(x = PC1, y = PC2)) +
  geom_point() +
  labs(title = "PCA: Week 56 (Peak Immunity)")
```

<img src="data_preparation_imputation_files/figure-gfm/pca, options-1.png"  style="display: block; margin: auto;" />

``` r
# PCA plot for Week 72
pca_72_df <- data.frame(participantid = df_wide_72$participantid,
                        PC1 = pca_72$x[,1],
                        PC2 = pca_72$x[,2])

ggplot(pca_72_df, aes(x = PC1, y = PC2)) +
  geom_point() +
  labs(title = "PCA: Week 72 (Pre-challenge)")
```

<img src="data_preparation_imputation_files/figure-gfm/pca, options-2.png"  style="display: block; margin: auto;" />

# Uniform Manifold Approximation and Projection (UMAP): log AUC

``` r
# UMAP for Week 56
umap_56 <- umap(df_wide_56 %>% select(-participantid) %>% scale())

# UMAP for Week 72
umap_72 <- umap(df_wide_72 %>% select(-participantid) %>% scale())

# UMAP plot for Week 56
umap_56_df <- data.frame(participantid = df_wide_56$participantid,
                         UMAP1 = umap_56$layout[,1],
                         UMAP2 = umap_56$layout[,2])

ggplot(umap_56_df, aes(x = UMAP1, y = UMAP2)) +
  geom_point() +
  labs(title = "UMAP: Week 56 (Peak Immunity)")
```

<img src="data_preparation_imputation_files/figure-gfm/unnamed-chunk-1-1.png"  style="display: block; margin: auto;" />

``` r
# UMAP plot for Week 72
umap_72_df <- data.frame(participantid = df_wide_72$participantid,
                         UMAP1 = umap_72$layout[,1],
                         UMAP2 = umap_72$layout[,2])

ggplot(umap_72_df, aes(x = UMAP1, y = UMAP2)) +
  geom_point() +
  labs(title = "UMAP: Week 72 (Pre-challenge)")
```

<img src="data_preparation_imputation_files/figure-gfm/unnamed-chunk-1-2.png"  style="display: block; margin: auto;" />
\# K-means clustering for peak-immunity: log AUC

``` r
set.seed(123)
kmeans_pca <- kmeans(pca_56_df[, c("PC1", "PC2")], centers = 2)
pca_56_df$cluster <- as.factor(kmeans_pca$cluster)

kmeans_umap <- kmeans(umap_56_df[, c("UMAP1", "UMAP2")], centers = 2)
umap_56_df$cluster <- as.factor(kmeans_umap$cluster)

# PCA cluster plot
ggplot(pca_56_df, aes(x = PC1, y = PC2, color = cluster)) +
  geom_point(size = 2) +
  labs(title = "PCA with K-means Clusters (k=2) for week 56 (Peak Immunity)") +
  theme_minimal()
```

<img src="data_preparation_imputation_files/figure-gfm/unnamed-chunk-2-1.png"  style="display: block; margin: auto;" />

``` r
# UMAP cluster plot
ggplot(umap_56_df, aes(x = UMAP1, y = UMAP2, color = cluster)) +
  geom_point(size = 2) +
  labs(title = "UMAP with K-means Clusters (k=2) for week 56 (Peak Immunity)") +
  theme_minimal()
```

<img src="data_preparation_imputation_files/figure-gfm/unnamed-chunk-2-2.png"  style="display: block; margin: auto;" />

# K-means clustering for pre-challenge: log AUC

``` r
set.seed(123)
kmeans_pca <- kmeans(pca_72_df[, c("PC1", "PC2")], centers = 2)
pca_72_df$cluster <- as.factor(kmeans_pca$cluster)

kmeans_umap <- kmeans(umap_72_df[, c("UMAP1", "UMAP2")], centers = 2)
umap_72_df$cluster <- as.factor(kmeans_umap$cluster)

# PCA cluster plot
ggplot(pca_72_df, aes(x = PC1, y = PC2, color = cluster)) +
  geom_point(size = 2) +
  labs(title = "PCA with K-means Clusters (k=2) for week 72 (Pre-challenge)") +
  theme_minimal()
```

<img src="data_preparation_imputation_files/figure-gfm/unnamed-chunk-3-1.png"  style="display: block; margin: auto;" />

``` r
# UMAP cluster plot
ggplot(umap_72_df, aes(x = UMAP1, y = UMAP2, color = cluster)) +
  geom_point(size = 2) +
  labs(title = "UMAP with K-means Clusters (k=2) for week 72 (Pre-challenge)") +
  theme_minimal()
```

<img src="data_preparation_imputation_files/figure-gfm/unnamed-chunk-3-2.png"  style="display: block; margin: auto;" />
