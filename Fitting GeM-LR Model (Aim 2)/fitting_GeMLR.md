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
using the log10-transformed variables as inputs. Variables for GeM-LR
will be selected based on Aim 1 results. Top features will be selected
for Aim 2 based on a threshold of p-value\< 0.2.

Before fitting the model, we will perform exploratory data analysis
using Principal Component Analysis (PCA) and uniform manifold
approximation and projection (UMAP) to understand overall data structure
and variance across animals. Lastly, we will do K-means clustering for
both PCA and UMAP.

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
