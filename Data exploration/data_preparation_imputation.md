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
# Description: Data preparation by creating fold rise and fold decline variables, and imputing the missing data for peak immunity and pre-challenge time points, and preliminary PCA and UMAP analysis. 
#     
# Modified 20250604: added PCA and UMAP
# Modified 20250610: added imputed column, log10 transformed AUC
# Modified 20250613: added fold change variables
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
variables, and impute the missing data for peak immunity and
pre-challenge time points using the MICE package (predictive mean
matching). Also, we project the 34 immunogenicity measurements into 2
(latent) dimensions for visualization using two different dimension
reduction methods: principal component analysis (PCA), and uniform
manifold approximation and projection (UMAP). Lastly, performed K-means
clustering for both PCA and UMAP.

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
measured). The missingness is “structural” - a value should exist but
it’s missing entirely from the dataset, which is why we will use
complete().

``` r
# Filter by dilution 80 and visits of interest
df_filtered <- df_bama_nosham %>%
  filter(dilution == 80, visitid %in% c(3, 56, 72))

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

We’ll now calculate the fold change variable:

- Fold rise: calculated as fibackgroundnegative at week 56 (peak)
  divided by fibackgroundnegative at week 3 (baseline).
- Fold decline: calculated as fibackgroundnegative at week 56 (peak)
  divided by fibackgroundnegative at week 72 (pre-challenge).

``` r
# Reshape to wide and calculate fold changes
df_foldchange <- df_complete_all %>%
  select(participantid, analyte, visitid, fibackgroundnegative) %>%
  pivot_wider(
    names_from = visitid,
    values_from = fibackgroundnegative,
    names_prefix = "wk_"
  ) %>%
  mutate(
    fold_rise = wk_56 / wk_3,
    fold_decline = wk_56 / wk_72
  ) %>%
  select(participantid, analyte, fold_rise, fold_decline)

# Merge into long-format data
df_complete_all <- df_complete_all  %>%
  filter(visitid %in% c(56, 72)) %>% # removing week 3 
  left_join(df_foldchange, by = c("participantid", "analyte")) %>%
  mutate(
    fold_change = case_when(
      visitid == 56 ~ fold_rise,
      visitid == 72 ~ fold_decline
    ),
    fold_type = case_when(
      visitid == 56 ~ "rise",
      visitid == 72 ~ "decline"
    )
  ) %>%
  select(-fold_rise, -fold_decline)  # removing intermediate columns
```

There are some Infs in the fold_change variable because of the
denominator fibackgroundnegative value being 0. We will replace them
with NAs.

``` r
# Summary
summary(df_complete_all$fold_change)
```

    ##       Min.    1st Qu.     Median       Mean    3rd Qu.       Max.       NA's 
    ## -117223.00       0.66       3.52        Inf      19.20        Inf        215

``` r
# Count of inf
table(df_complete_all$fold_change == Inf)
```

    ## 
    ## FALSE  TRUE 
    ##  3859     6

``` r
# Replace Inf with NAs
df_complete_all <- df_complete_all %>%
  mutate(
    fold_change = ifelse(is.infinite(fold_change), NA, fold_change)
  )
summary(df_complete_all$fold_change)
```

    ##       Min.    1st Qu.     Median       Mean    3rd Qu.       Max.       NA's 
    ## -117223.00       0.64       3.50      83.86      18.75  130516.00        221

We may need log-transformation on fold change.

## Using mice for looking at missing data pattern

``` r
md.pattern(df_complete_all)
```

<img src="data_preparation_imputation_files/figure-gfm/missingpattern, options-1.png"  style="display: block; margin: auto;" />

    ##      participantid analyte visitid fold_type data_run_notebookno
    ## 3859             1       1       1         1                   1
    ## 18               1       1       1         1                   1
    ## 203              1       1       1         1                   0
    ##                  0       0       0         0                 203
    ##      data_acquisitiondate data_run_isotype well description fibackground
    ## 3859                    1                1    1           1            1
    ## 18                      1                1    1           1            1
    ## 203                     0                0    0           0            0
    ##                       203              203  203         203          203
    ##      fibackgroundnegative  cv dilution FI_Bkgd_Neg_c FI_Bkgd_c
    ## 3859                    1   1        1             1         1
    ## 18                      1   1        1             1         1
    ## 203                     0   0        0             0         0
    ##                       203 203      203           203       203
    ##      Positivity_cutoff positivity_1 SAS_AUC_22KT fold_change     
    ## 3859                 1            1            1           1    0
    ## 18                   1            1            1           0    1
    ## 203                  0            0            0           0   15
    ##                    203          203          203         221 3063

``` r
aggr_plot <- aggr(df_complete_all, col=c('navyblue','red'), numbers=TRUE, sortVars=TRUE, labels=names(df_complete_all), cex.axis=.7, gap=3, ylab=c("Histogram of missing data","Pattern"))
```

<img src="data_preparation_imputation_files/figure-gfm/missingpattern, options-2.png"  style="display: block; margin: auto;" />

    ## 
    ##  Variables sorted by number of missings: 
    ##              Variable      Count
    ##           fold_change 0.05416667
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
    ##         participantid 0.00000000
    ##               analyte 0.00000000
    ##               visitid 0.00000000
    ##             fold_type 0.00000000

## Implementing Mice to impute the missing data

``` r
# Use predictive mean matching
temp <- mice(df_complete_all %>%
              select(SAS_AUC_22KT, fold_change, participantid, analyte, visitid), 
             # keeping a few relevant variables 
            method = "pmm",
            m = 5,
            seed = 603)

saveRDS(temp, "temp.rds")
```

``` r
# Load the RDS data
temp <- readRDS("temp.rds")

# Create two indicators for imputation
imputed_auc <- rep(0, nrow(df_complete_all))
imputed_fold <- rep(0, nrow(df_complete_all))

# Identify row indices that were imputed for each variable
imputed_auc_rows <- as.numeric(rownames(temp$imp$SAS_AUC_22KT))
imputed_fold_rows <- as.numeric(rownames(temp$imp$fold_change))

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

    ##   SAS_AUC_22KT       fold_change         fibackgroundnegative
    ##  Min.   :    3.49   Min.   :-117223.00   Min.   :-3362.2     
    ##  1st Qu.:  545.50   1st Qu.:      0.42   1st Qu.:  917.2     
    ##  Median : 3807.16   Median :      3.52   Median : 6223.6     
    ##  Mean   : 8674.46   Mean   :     76.22   Mean   :10793.5     
    ##  3rd Qu.:14065.00   3rd Qu.:     20.64   3rd Qu.:22817.2     
    ##  Max.   :58850.04   Max.   : 130516.00   Max.   :32669.2     
    ##  participantid        analyte             visitid    imputed_auc     
    ##  Length:4080        Length:4080        Min.   :56   Min.   :0.00000  
    ##  Class :character   Class :character   1st Qu.:56   1st Qu.:0.00000  
    ##  Mode  :character   Mode  :character   Median :64   Median :0.00000  
    ##                                        Mean   :64   Mean   :0.04975  
    ##                                        3rd Qu.:72   3rd Qu.:0.00000  
    ##                                        Max.   :72   Max.   :1.00000  
    ##   imputed_fold    
    ##  Min.   :0.00000  
    ##  1st Qu.:0.00000  
    ##  Median :0.00000  
    ##  Mean   :0.05417  
    ##  3rd Qu.:0.00000  
    ##  Max.   :1.00000

``` r
# Update older data
df_complete_all$SAS_AUC_22KT <- df_imputed$SAS_AUC_22KT
df_complete_all$fold_change   <- df_imputed$fold_change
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
ggplot(df_rise, aes(x = fold_change)) +
  geom_histogram(bins = 30, fill = "skyblue", color = "white") +
  labs(title = "Distribution of Fold Rise", x = "Fold Rise", y = "Count")
```

<img src="data_preparation_imputation_files/figure-gfm/foldrise_dist, options-1.png"  style="display: block; margin: auto;" />

``` r
# Plot log-transformed histogram
ggplot(df_rise, aes(x = log10(fold_change))) +
  geom_histogram(bins = 30, fill = "tomato", color = "white") +
  labs(title = "Distribution of log10-transformed Fold Rise", x = "log10(Fold Rise)", y = "Count")
```

<img src="data_preparation_imputation_files/figure-gfm/foldrise_dist, options-2.png"  style="display: block; margin: auto;" />

``` r
# Q-Q plot
qqnorm(df_rise$fold_change, main = "Q-Q Plot: Fold Rise (Raw)")
qqline(df_rise$fold_change)
```

<img src="data_preparation_imputation_files/figure-gfm/foldrise_dist, options-3.png"  style="display: block; margin: auto;" />

## Distribution of Fold decline

``` r
# Filter for fold decline rows (visitid == 72)
df_decline <- df_imputed %>% filter(visitid == 72, fold_type == "decline")

# Plot histogram
ggplot(df_decline, aes(x = fold_change)) +
  geom_histogram(bins = 30, fill = "skyblue", color = "white") +
  labs(title = "Distribution of Fold Decline", x = "Fold Decline", y = "Count")
```

<img src="data_preparation_imputation_files/figure-gfm/folddecline_dist, options-1.png"  style="display: block; margin: auto;" />

``` r
# Plot log-transformed histogram
ggplot(df_decline, aes(x = log10(fold_change))) +
  geom_histogram(bins = 30, fill = "tomato", color = "white") +
  labs(title = "Distribution of log10-transformed Fold Decline", x = "log10(Fold Decline)", y = "Count")
```

<img src="data_preparation_imputation_files/figure-gfm/folddecline_dist, options-2.png"  style="display: block; margin: auto;" />

``` r
# Q-Q plot
qqnorm(df_decline$fold_change, main = "Q-Q Plot: Fold Decline (Raw)")
qqline(df_decline$fold_change)
```

<img src="data_preparation_imputation_files/figure-gfm/folddecline_dist, options-3.png"  style="display: block; margin: auto;" />

# Principal Component Analysis (PCA)

``` r
# Add log10-transformed AUC
df_imputed <- df_imputed %>%
  mutate(log_AUC = log10(SAS_AUC_22KT))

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

# Uniform Manifold Approximation and Projection (UMAP)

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
\# K-means clustering for peak-immunity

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

# K-means clustering for pre-challenge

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
