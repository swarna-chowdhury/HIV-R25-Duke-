Missing Value Imputation
================
Swarna Chowdhury

``` r
# General info 
#
# Created: 2025-06-03
#
# Author: Swarna Chowdhury
#
# Program: Missing Value Imputation.rmd
# 
# Description: Impute the missing data for peak immunity and pre-challenge time points, and do preliminary PCA and UMAP # analysis. 
#     
# Modified 20250604: added PCA and UMAP
# Modified 20250610: added imputed column, log10 transformed AUC 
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
```

# Introduction

Reading in the NHP 13-19 data and impute the missing data for peak
immunity and pre-challenge time points using the MICE package
(predictive mean matching). Also, we project the 34 immunogenicity
measurements into 2 (latent) dimensions for visualization using two
different dimension reduction methods: principal component analysis
(PCA), and uniform manifold approximation and projection (UMAP). Lastly,
performed K-means clustering for both PCA and UMAP.

# Load the data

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
  filter(dilution == 80, visitid %in% c(56, 72))

df_complete_wk56 <- df_filtered %>%
  filter(visitid == 56) %>%
  complete(participantid, analyte) %>%
  mutate(visitid = 56)

df_complete_wk72 <- df_filtered %>%
  filter(visitid == 72) %>%
  complete(participantid, analyte) %>%
  mutate(visitid = 72)

df_complete_all <- bind_rows(df_complete_wk56, df_complete_wk72)
```

# Using mice for looking at missing data pattern

``` r
md.pattern(df_complete_all)
```

<img src="Missing-Value-Imputation_files/figure-gfm/missingpattern, options-1.png"  style="display: block; margin: auto;" />

    ##      participantid analyte visitid data_run_notebookno data_acquisitiondate
    ## 3877             1       1       1                   1                    1
    ## 203              1       1       1                   0                    0
    ##                  0       0       0                 203                  203
    ##      data_run_isotype well description fibackground fibackgroundnegative  cv
    ## 3877                1    1           1            1                    1   1
    ## 203                 0    0           0            0                    0   0
    ##                   203  203         203          203                  203 203
    ##      dilution FI_Bkgd_Neg_c FI_Bkgd_c Positivity_cutoff positivity_1
    ## 3877        1             1         1                 1            1
    ## 203         0             0         0                 0            0
    ##           203           203       203               203          203
    ##      SAS_AUC_22KT     
    ## 3877            1    0
    ## 203             0   14
    ##               203 2842

``` r
aggr_plot <- aggr(df_complete_all, col=c('navyblue','red'), numbers=TRUE, sortVars=TRUE, labels=names(df_complete_all), cex.axis=.7, gap=3, ylab=c("Histogram of missing data","Pattern"))
```

<img src="Missing-Value-Imputation_files/figure-gfm/missingpattern, options-2.png"  style="display: block; margin: auto;" />

    ## 
    ##  Variables sorted by number of missings: 
    ##              Variable     Count
    ##   data_run_notebookno 0.0497549
    ##  data_acquisitiondate 0.0497549
    ##      data_run_isotype 0.0497549
    ##                  well 0.0497549
    ##           description 0.0497549
    ##          fibackground 0.0497549
    ##  fibackgroundnegative 0.0497549
    ##                    cv 0.0497549
    ##              dilution 0.0497549
    ##         FI_Bkgd_Neg_c 0.0497549
    ##             FI_Bkgd_c 0.0497549
    ##     Positivity_cutoff 0.0497549
    ##          positivity_1 0.0497549
    ##          SAS_AUC_22KT 0.0497549
    ##         participantid 0.0000000
    ##               analyte 0.0000000
    ##               visitid 0.0000000

# Implementing Mice to impute the missing data

``` r
# Use predictive mean matching
temp <- mice(df_complete_all %>%
              select(SAS_AUC_22KT, participantid, analyte, visitid, well), 
             # keeping a few relevant variables 
            method = "pmm",
            m = 5,
            seed = 603)

saveRDS(temp, "temp.rds")
```

``` r
# Load the RDS data
temp <- readRDS("temp.rds")

# An indicator of imputation (0 = observed, 1 = imputed)
imputed <- rep(0, nrow(df_complete_all))

# Identify the row indices imputed for SAS_AUC_22KT
imputed_rows <- as.numeric(rownames(temp$imp$SAS_AUC_22KT))  # returns row indices in original data

# Mark those rows as imputed
imputed[imputed_rows] <- 1

# Extract imputed dataset (1st of 5 completed sets)
df_imputed <- complete(temp, 1)
df_imputed$imputed <- imputed

# Summary of the imputed dataframe
summary(df_imputed)
```

    ##   SAS_AUC_22KT      participantid        analyte             visitid  
    ##  Min.   :    3.49   Length:4080        Length:4080        Min.   :56  
    ##  1st Qu.:  563.85   Class :character   Class :character   1st Qu.:56  
    ##  Median : 3995.44   Mode  :character   Mode  :character   Median :64  
    ##  Mean   : 8878.76                                         Mean   :64  
    ##  3rd Qu.:14606.88                                         3rd Qu.:72  
    ##  Max.   :58850.04                                         Max.   :72  
    ##      well              imputed       
    ##  Length:4080        Min.   :0.00000  
    ##  Class :character   1st Qu.:0.00000  
    ##  Mode  :character   Median :0.00000  
    ##                     Mean   :0.04975  
    ##                     3rd Qu.:0.00000  
    ##                     Max.   :1.00000

# Principal Component Analysis (PCA)

``` r
# Update older data
df_complete_all$SAS_AUC_22KT <- df_imputed$SAS_AUC_22KT
df_complete_all$imputed <- df_imputed$imputed
saveRDS(df_complete_all, "df_imputed.rds")

# Add log10-transformed AUC to df_complete_all
df_complete_all <- df_complete_all %>%
  mutate(log_AUC = log10(SAS_AUC_22KT))

# Peak immunity: Week 56
df_wide_56 <- df_complete_all %>%
  filter(visitid == 56) %>%
  pivot_wider(
    id_cols = participantid,
    names_from = analyte,
    values_from = log_AUC
  )

# Pre-challenge: Week 72
df_wide_72 <- df_complete_all %>%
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

<img src="Missing-Value-Imputation_files/figure-gfm/pca, options-1.png"  style="display: block; margin: auto;" />

``` r
# PCA plot for Week 72
pca_72_df <- data.frame(participantid = df_wide_72$participantid,
                        PC1 = pca_72$x[,1],
                        PC2 = pca_72$x[,2])

ggplot(pca_72_df, aes(x = PC1, y = PC2)) +
  geom_point() +
  labs(title = "PCA: Week 72 (Pre-challenge)")
```

<img src="Missing-Value-Imputation_files/figure-gfm/pca, options-2.png"  style="display: block; margin: auto;" />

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

<img src="Missing-Value-Imputation_files/figure-gfm/unnamed-chunk-1-1.png"  style="display: block; margin: auto;" />

``` r
# UMAP plot for Week 72
umap_72_df <- data.frame(participantid = df_wide_72$participantid,
                         UMAP1 = umap_72$layout[,1],
                         UMAP2 = umap_72$layout[,2])

ggplot(umap_72_df, aes(x = UMAP1, y = UMAP2)) +
  geom_point() +
  labs(title = "UMAP: Week 72 (Pre-challenge)")
```

<img src="Missing-Value-Imputation_files/figure-gfm/unnamed-chunk-1-2.png"  style="display: block; margin: auto;" />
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

<img src="Missing-Value-Imputation_files/figure-gfm/unnamed-chunk-2-1.png"  style="display: block; margin: auto;" />

``` r
# UMAP cluster plot
ggplot(umap_56_df, aes(x = UMAP1, y = UMAP2, color = cluster)) +
  geom_point(size = 2) +
  labs(title = "UMAP with K-means Clusters (k=2) for week 56 (Peak Immunity)") +
  theme_minimal()
```

<img src="Missing-Value-Imputation_files/figure-gfm/unnamed-chunk-2-2.png"  style="display: block; margin: auto;" />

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

<img src="Missing-Value-Imputation_files/figure-gfm/unnamed-chunk-3-1.png"  style="display: block; margin: auto;" />

``` r
# UMAP cluster plot
ggplot(umap_72_df, aes(x = UMAP1, y = UMAP2, color = cluster)) +
  geom_point(size = 2) +
  labs(title = "UMAP with K-means Clusters (k=2) for week 72 (Pre-challenge)") +
  theme_minimal()
```

<img src="Missing-Value-Imputation_files/figure-gfm/unnamed-chunk-3-2.png"  style="display: block; margin: auto;" />
