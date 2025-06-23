Aim 2 - Fitting GeM-LR Model
================
Swarna Chowdhury
2025-06-20

# Introduction

## Study Objective

To identify immune-based subgroups predictive of protection using GeMLR
(machine learning clustering).

## Analysis Approach

We will implement the Generative Mixture of Logistic Regression (GeM-LR)
framework using the binary outcome variable Uninfected (1 = uninfected,
0 = infected). The model will be fit separately at week 56 and week 72
using the log10-transformed variables as inputs. Immunogenicity markers
for GeM-LR will be selected based on Aim 1 results. Top features will be
selected for Aim 2 based on a threshold of raw p-value\<0.2 (union of
biomarkers that satisfy this rule across all 4 exposures).

Before fitting the model, we will perform exploratory data analysis
using Principal Component Analysis (PCA) and uniform manifold
approximation and projection (UMAP) along with k-means clustering to
understand overall data structure and variance across animals. We will
also plot correlation matrix heatmaps for those markers across the four
exposures.

GeM-LR will be fit using a Gaussian Mixture Model (GMM) to define latent
clusters. We will apply covariance shrinkage for GMM components using a
shrinkage level of 0.9, and vary the number of components C from 2 to 4.
To improve robustness, only the top few most variable biomarkers (by
variance) will be used to define clusters, while the full feature set
will be used in the logistic regressions within each cluster.

First, we read in the original data and the imputed data (imputation of
missing log10(AUC) and log10(fold change)).

## Principal Component Analysis (PCA)

<img src="fitting_GeMLR_files/figure-gfm/pca_regi, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/pca_regi, options-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/pca_regi, options-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/pca_regi, options-4.png"  style="display: block; margin: auto;" />

### K-means Clustering on PCA

<img src="fitting_GeMLR_files/figure-gfm/kmeans_pca, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_pca, options-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_pca, options-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_pca, options-4.png"  style="display: block; margin: auto;" />

# Uniform Manifold Approximation and Projection (UMAP)

<img src="fitting_GeMLR_files/figure-gfm/umap_regi, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/umap_regi, options-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/umap_regi, options-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/umap_regi, options-4.png"  style="display: block; margin: auto;" />

### K-means Clustering on UMAP

<img src="fitting_GeMLR_files/figure-gfm/kmeans_umap, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_umap, options-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_umap, options-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_umap, options-4.png"  style="display: block; margin: auto;" />

## Correlation Matrix Heatmaps

<img src="fitting_GeMLR_files/figure-gfm/heatmap-1.png" width="120%"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/heatmap-2.png" width="120%"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/heatmap-3.png" width="120%"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/heatmap-4.png" width="120%"  style="display: block; margin: auto;" />

### Heatmaps for selected biomarkers

We will use the Cox-PH results from aim 1 to filter biomarkers for which
raw p-value\<0.2 across all exposures and plot the heatmaps for these
selected biomarkers here.

    ## Selected biomarkers:

    ##  [1] "1012_11.TC21D11gp120.avi"    "1428_D11gp120.avi/293F"     
    ##  [3] "14281FD6"                    "gp70-62357.14 V1V2"         
    ##  [5] "gp70-700010058 V1V2"         "gp70-9004SS_A3_4 V1V2"      
    ##  [7] "gp70-A244/PP V1V2"           "AE.A244 V1V2 Tags/293F"     
    ##  [9] "gp41"                        "gp70-Ce1086_B2 V1V2"        
    ## [11] "SF162.LS.D11gp120C.avi/293F" "SHIV-SF162P3 gp70 V1V2"

<img src="fitting_GeMLR_files/figure-gfm/heatmap_fil, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/heatmap_fil, options-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/heatmap_fil, options-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/heatmap_fil, options-4.png"  style="display: block; margin: auto;" />
