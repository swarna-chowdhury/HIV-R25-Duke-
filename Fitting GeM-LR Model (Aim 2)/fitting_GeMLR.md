Aim 2 - Fitting GeM-LR Model
================
Swarna Chowdhury
2025-07-16

# Introduction

## Study Objective

To identify immune-based subgroups predictive of protection using GeMLR
(machine learning clustering).

## Analysis Approach

We will implement the Generative Mixture of Logistic Regression (GeM-LR)
framework using the binary outcome variable Uninfected (1 = uninfected,
0 = infected). Since the vaccine group that matches the human efficacy
trial (Ad prime/Ad+gp140 boost) is the primary interest of this
analysis, we will include it as a binary indicator (vaccine_prim =1 for
Ad prime/Ad+gp140 boost, and vaccine_prim =0 for all other regimens ).
The model will be fit separately at week 56 and week 72 using the
log10-transformed variables as inputs. Immunogenicity markers for GeM-LR
will be selected based on Aim 1 results. Top features will be selected
for Aim 2 based on a threshold of raw p-value\<0.2 (union of biomarkers
that satisfy this rule across all 4 exposures).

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

#### **1. PCA: log10 AUC at Visit 56 (Peak Immunity)**

**Axes variance explained:** PC1 = 48.6%, PC2 = 11.7%.

**Interpretation:**

- **High separation along PC1:** Suggests that nearly half of the
  variance in peak AUC values is captured by this first component.
- **Clustering by Regimen:** Moderate visual overlap, but some potential
  differences among groups (e.g., Ad26/Ad26 appears more scattered or
  isolated).
- **Conclusion:** Biomarker profiles at peak immunity show substantial
  variability, with some influence of vaccine regimen, though clusters
  are not fully distinct.

#### **2. PCA: log10 AUC at Visit 72 (Pre-challenge)**

**Axes variance explained:** PC1 = 49.8%, PC2 = 12.4%.

**Interpretation:**

- **Similar variance pattern to Visit 56:** Most variation is still
  explained by PC1, though the overall spread is somewhat tighter.
- **Group overlap:** Even more overlap across regimens, indicating
  convergence of immune profiles before challenge.
- **Conclusion:** While peak responses are more variable, pre-challenge
  AUC responses are more homogeneous, reducing regimen separation.

#### **3. PCA: log10 Fold Rise (Peak to Baseline)**

**Axes variance explained:** PC1 = 36.6%, PC2 = 13.7%.

**Interpretation:**

- **Lower explained variance by PC1:** Indicates more complex structure
  in fold-rise data, suggesting individual-level heterogeneity in immune
  boost from baseline.
- **Conclusion:** Fold rise from baseline captures more nuanced
  variation than raw AUC, but still does not strongly segregate
  regimens.

#### **4. PCA: log10 Fold Decline (Peak to Pre-challenge)**

**Axes variance explained:** PC1 = 33.0%, PC2 = 11.3%.

**Interpretation:**

- **Even lower variance explained by PC1:** Indicates a highly
  individual pattern of immune waning.
- **Most overlap across regimens:** Fold decline profiles are fairly
  uniform across regimens in PCA space.
- **Conclusion:** Decline patterns are less driven by regimen and more
  by within-subject or other individual-level factors.

#### **Overall Summary**

- **Strongest signal** (most variation and mild regimen separation):
  **log10 AUC at Visit 56**.
- **Most homogeneous responses:** **log10 AUC at Visit 72** and **Fold
  Decline**.
- **Highest complexity (lowest PC1 variance):** **Fold Rise** and **Fold
  Decline**, which may still capture biologically meaningful response
  patterns.

These plots suggest that for GeMLR or clustering, the **log10 AUC at
Visit 56** may provide the clearest separation signal, while fold
changes may require more sophisticated modeling to extract latent
structure.

### K-means Clustering on PCA by Regimen

<img src="fitting_GeMLR_files/figure-gfm/kmeans_pca, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_pca, options-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_pca, options-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_pca, options-4.png"  style="display: block; margin: auto;" />

The PCA + K-means clustering results across all four exposures (log10
AUC at weeks 56 and 72, log10 fold rise, and log10 fold decline) reveal
three distinct clusters that are not strictly aligned with the vaccine
regimens. While some overlap exists between regimen and cluster
membership, the clusters often contain animals from multiple regimens,
indicating that immune response profiles (captured by these exposures)
vary within regimens and are better grouped by underlying patterns in
the biomarker data. Notably, the clusters appear more clearly separated
in the fold change exposures, especially for fold rise, suggesting that
dynamic changes in antibody levels may capture more informative
variation for grouping animals than static AUC measures. These clusters
can now be explored further using GeMLR to assess their predictive
relevance for infection risk.

### K-means Clustering on PCA by Protection Status

<img src="fitting_GeMLR_files/figure-gfm/kmeans_pca_protection, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_pca_protection, options-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_pca_protection, options-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_pca_protection, options-4.png"  style="display: block; margin: auto;" />

### K-means Clustering on PCA by vaccine regime Ad prime/Ad+gp140 boost or not

<img src="fitting_GeMLR_files/figure-gfm/kmeans_pca_vaccine, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_pca_vaccine, options-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_pca_vaccine, options-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_pca_vaccine, options-4.png"  style="display: block; margin: auto;" />

# Uniform Manifold Approximation and Projection (UMAP)

<img src="fitting_GeMLR_files/figure-gfm/umap_regi, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/umap_regi, options-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/umap_regi, options-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/umap_regi, options-4.png"  style="display: block; margin: auto;" />

The UMAP plots show that there is modest separation of samples by
vaccine regimen, especially for log10 AUC at Visit 56 (peak) where we
observe some curved structure with partial grouping (e.g., Ad26/Env and
Ad26/MVA+Env appearing more to the left/top while Ad26/Ad26 leans toward
the bottom right). However, for Visit 72 AUC and both fold change
exposures (rise and decline), the samples appear more intermixed across
regimens, indicating less discrimination in the reduced 2D UMAP space.
This suggests that while some immunological signatures at peak may be
somewhat regimen-informative, the fold change variables show weaker
structure. Overall, the UMAP results are consistent with what PCA
suggested—peak responses (Visit 56 AUC) offer the clearest structure,
while the other exposures have no strong separation.

### K-means Clustering on UMAP by Regimen

<img src="fitting_GeMLR_files/figure-gfm/kmeans_umap, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_umap, options-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_umap, options-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_umap, options-4.png"  style="display: block; margin: auto;" />

The K-means clustering on UMAP projections reveals moderately
well-separated clusters across the four exposures, with some degree of
overlap between regimens. At Visit 56 (log10 AUC), clusters show spatial
stratification, particularly along UMAP2, with some alignment to regimen
groups. Visit 72 (log10 AUC) displays more diffuse clustering with
increased mixing across regimens. For log10 Fold Rise, clusters appear
more distinct along both UMAP dimensions, indicating stronger separation
of immune response profiles post-vaccination. In contrast, log10 Fold
Decline exhibits relatively weaker clustering structure and greater
intermixing, suggesting that differences in waning responses are less
pronounced across groups.

### K-means Clustering on UMAP by Protection Status

<img src="fitting_GeMLR_files/figure-gfm/kmeans_umap_protection, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_umap_protection, options-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_umap_protection, options-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_umap_protection, options-4.png"  style="display: block; margin: auto;" />

### K-means Clustering on UMAP by vaccine regime Ad prime/Ad+gp140 boost or not

<img src="fitting_GeMLR_files/figure-gfm/kmeans_umap_vaccine, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_umap_vaccine, options-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_umap_vaccine, options-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/kmeans_umap_vaccine, options-4.png"  style="display: block; margin: auto;" />

## Correlation Matrix Heatmaps

<img src="fitting_GeMLR_files/figure-gfm/heatmap-1.png" width="120%"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/heatmap-2.png" width="120%"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/heatmap-3.png" width="120%"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/heatmap-4.png" width="120%"  style="display: block; margin: auto;" />

The four heatmaps display pairwise Pearson correlations among the
selected biomarkers across different exposures. At Week 56 and Week 72
for log10 AUC, many biomarkers exhibit strong positive correlations
(deep red), indicating high redundancy or shared response patterns
across markers. The fold-rise heatmap also shows clusters of correlated
markers, though with slightly more variability and a few weak or
negative correlations. In contrast, the fold-decline heatmap displays
the greatest heterogeneity, with several weak or even negative
correlations, suggesting that this measure captures more diverse or
independent immune response patterns.

### Heatmaps for selected biomarkers

We will use the Cox-PH results from aim 1 to filter biomarkers for which
raw p-value\<0.2 across all exposures and plot the heatmaps for these
selected biomarkers here.

<table class=" lightable-classic table" style="font-family: Helvetica; width: auto !important; margin-left: auto; margin-right: auto; font-size: 12px; margin-left: auto; margin-right: auto;">

<thead>

<tr>

<th style="padding-bottom:0; padding-left:3px;padding-right:3px;text-align: center; font-weight: bold; " colspan="3">

<div style="border-bottom: 1px solid #111111; margin-bottom: -1px; ">

Table: Selected biomarkers for Aim 2

</div>

</th>

</tr>

<tr>

<th style="text-align:left;">

</th>

<th style="text-align:left;">

</th>

<th style="text-align:left;">

</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi
</td>

<td style="text-align:left;">

gp70-700010058 V1V2
</td>

<td style="text-align:left;">

gp41
</td>

</tr>

<tr>

<td style="text-align:left;">

1428_D11gp120.avi/293F
</td>

<td style="text-align:left;">

gp70-9004SS_A3_4 V1V2
</td>

<td style="text-align:left;">

gp70-Ce1086_B2 V1V2
</td>

</tr>

<tr>

<td style="text-align:left;">

14281FD6
</td>

<td style="text-align:left;">

gp70-A244/PP V1V2
</td>

<td style="text-align:left;">

SF162.LS.D11gp120C.avi/293F
</td>

</tr>

<tr>

<td style="text-align:left;">

gp70-62357.14 V1V2
</td>

<td style="text-align:left;">

AE.A244 V1V2 Tags/293F
</td>

<td style="text-align:left;">

SHIV-SF162P3 gp70 V1V2
</td>

</tr>

</tbody>

</table>

<img src="fitting_GeMLR_files/figure-gfm/heatmap_fil, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/heatmap_fil, options-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/heatmap_fil, options-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/heatmap_fil, options-4.png"  style="display: block; margin: auto;" />

The heatmaps for the selected biomarkers across the four exposures
(log10 AUC at Visit 56 and 72, and log10 fold rise and decline) reveal
moderate to strong positive correlations among most pairs, suggesting a
degree of shared immunogenic response patterns. At both Visit 56 and 72,
AUC biomarkers generally show tighter correlation structure compared to
fold metrics. For the fold rise and decline measures, while many
correlations remain moderate, there are some weaker and even negative
associations indicating greater heterogeneity in how biomarkers respond
over time. Overall, the selected biomarkers exhibit sufficient
correlation diversity to suggest exploration in predictive clustering
while avoiding severe redundancy.

## Fitting GeM-LR

### Week 56 AUC — all 12 variables (markers) used in GMM

    ## AUC per fold

    ##        cluster=2 cluster=3 cluster=4        LR
    ## 1 fold 0.5714286 0.6285714 0.6285714 0.5925926
    ## 2 fold 0.6296296 0.4444444 0.5925926 0.7187500
    ## 3 fold 0.8000000 0.4000000 0.7500000 0.7500000
    ## 4 fold 0.6296296 0.6296296 0.5185185 0.5857143
    ## 5 fold 0.5925926 0.5555556 0.4444444 0.6000000

    ## Mean AUC

    ## cluster=2 cluster=3 cluster=4        LR 
    ## 0.6446561 0.5316402 0.5868254 0.6494114

<img src="fitting_GeMLR_files/figure-gfm/wk56_gemlr_plot, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/wk56_gemlr_plot, options-2.png"  style="display: block; margin: auto;" />

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-1-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-1-2.png"  style="display: block; margin: auto;" />

### Week 72 AUC — all 12 variables (markers) used in GMM

    ## AUC per fold

    ##        cluster=2 cluster=3 cluster=4        LR
    ## 1 fold 0.8285714 0.6000000 0.5714286 0.4444444
    ## 2 fold 0.4814815 0.5555556 0.5185185 0.7812500
    ## 3 fold 0.7000000 0.8500000 0.8000000 0.4687500
    ## 4 fold 0.4814815 0.5555556 0.6666667 0.5142857
    ## 5 fold 0.5555556 0.5555556 0.5555556 0.8500000

    ## Mean AUC

    ## cluster=2 cluster=3 cluster=4        LR 
    ## 0.6094180 0.6233333 0.6224339 0.6117460

<img src="fitting_GeMLR_files/figure-gfm/wk72_gemlr_plot, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/wk72_gemlr_plot, options-2.png"  style="display: block; margin: auto;" />

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-2-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-2-2.png"  style="display: block; margin: auto;" />

### Week 56 AUC — top 5 variables (markers) used in GMM

    ## AUC per fold

    ##        cluster=2 cluster=3 cluster=4        LR
    ## 1 fold 0.5428571 0.7714286 0.8285714 0.5925926
    ## 2 fold 0.9259259 0.8518519 0.4444444 0.7187500
    ## 3 fold 0.9000000 0.6000000 0.7000000 0.7500000
    ## 4 fold 0.6296296 0.6296296 0.5555556 0.5857143
    ## 5 fold 0.7407407 0.7407407 0.6666667 0.6000000

    ## Mean AUC

    ## cluster=2 cluster=3 cluster=4        LR 
    ## 0.7478307 0.7187302 0.6390476 0.6494114

<img src="fitting_GeMLR_files/figure-gfm/wk56_gemlr_gmm5_plot, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/wk56_gemlr_gmm5_plot, options-2.png"  style="display: block; margin: auto;" />

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-3-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-3-2.png"  style="display: block; margin: auto;" />

### Week 72 AUC — top 5 variables (markers) used in GMM

    ## AUC per fold

    ##        cluster=2 cluster=3 cluster=4        LR
    ## 1 fold 0.9142857 0.8000000 0.6857143 0.4444444
    ## 2 fold 0.7037037 0.5925926 0.7037037 0.7812500
    ## 3 fold 0.6000000 0.8500000 0.9000000 0.4687500
    ## 4 fold 0.5185185 0.4444444 0.7407407 0.5142857
    ## 5 fold 0.5555556 0.5925926 0.4444444 0.8500000

    ## Mean AUC

    ## cluster=2 cluster=3 cluster=4        LR 
    ## 0.6584127 0.6559259 0.6949206 0.6117460

<img src="fitting_GeMLR_files/figure-gfm/wk72_gemlr_gmm5_plot, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/wk72_gemlr_gmm5_plot, options-2.png"  style="display: block; margin: auto;" />

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-4-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-4-2.png"  style="display: block; margin: auto;" />

### Week 56 AUC — Multiple vaccine indicators

    ## AUC per fold

    ##        cluster=2 cluster=3 cluster=4        LR
    ## 1 fold 0.8000000 0.8285714 0.8285714 0.7777778
    ## 2 fold 0.8148148 0.7407407 0.6296296 0.6875000
    ## 3 fold 0.5000000 0.5500000 0.6000000 0.8437500
    ## 4 fold 0.6296296 0.6666667 0.4444444 0.7000000
    ## 5 fold 0.8148148 0.8148148 0.6296296 0.5500000

    ## Mean AUC

    ## cluster=2 cluster=3 cluster=4        LR 
    ## 0.7118519 0.7201587 0.6264550 0.7118056

<img src="fitting_GeMLR_files/figure-gfm/wk56_gemlr_multiIndi_plot, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/wk56_gemlr_multiIndi_plot, options-2.png"  style="display: block; margin: auto;" />

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-5-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-5-2.png"  style="display: block; margin: auto;" />

### Week 72 AUC — Multiple vaccine indicators

    ## AUC per fold

    ##        cluster=2 cluster=3 cluster=4        LR
    ## 1 fold 0.4285714 0.8285714 0.6000000 0.6481481
    ## 2 fold 0.7777778 0.5185185 0.5185185 0.8437500
    ## 3 fold 0.5500000 0.6000000 0.7500000 0.5000000
    ## 4 fold 0.8148148 0.6296296 0.5925926 0.4000000
    ## 5 fold 0.7037037 0.5925926 0.6296296 0.7500000

    ## Mean AUC

    ## cluster=2 cluster=3 cluster=4        LR 
    ## 0.6549735 0.6338624 0.6181481 0.6283796

<img src="fitting_GeMLR_files/figure-gfm/wk72_gemlr_multiIndi_plot, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/wk72_gemlr_multiIndi_plot, options-2.png"  style="display: block; margin: auto;" />

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-6-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-6-2.png"  style="display: block; margin: auto;" />

### Exposure-specific biomarkers based on raw Cox PH p-values per exposure

    ## AUC per fold

    ##        cluster=2 cluster=3 cluster=4        LR
    ## 1 fold 0.7714286 0.6857143 0.5428571 0.6111111
    ## 2 fold 0.7777778 0.7407407 0.6296296 0.6562500
    ## 3 fold 0.6500000 0.6000000 0.5000000 0.7500000
    ## 4 fold 0.6666667 0.6666667 0.5925926 0.5857143
    ## 5 fold 0.7407407 0.8148148 0.8148148 0.5500000

    ## Mean AUC

    ## cluster=2 cluster=3 cluster=4        LR 
    ## 0.7213228 0.7015873 0.6159788 0.6306151

<img src="fitting_GeMLR_files/figure-gfm/gemlr_expobased_plot, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/gemlr_expobased_plot, options-2.png"  style="display: block; margin: auto;" />

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-7-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-7-2.png"  style="display: block; margin: auto;" />

### Exposure-specific biomarkers based on raw Cox PH p-values per exposure — Multiple vaccine indicators

    ## AUC per fold

    ##        cluster=2 cluster=3 cluster=4        LR
    ## 1 fold 0.7714286 0.6857143 0.5428571 0.6851852
    ## 2 fold 0.7777778 0.7407407 0.6296296 0.6250000
    ## 3 fold 0.6500000 0.6000000 0.5000000 0.7187500
    ## 4 fold 0.6666667 0.6666667 0.5925926 0.6000000
    ## 5 fold 0.7407407 0.8148148 0.8148148 0.6000000

    ## Mean AUC

    ## cluster=2 cluster=3 cluster=4        LR 
    ## 0.7213228 0.7015873 0.6159788 0.6457870

<img src="fitting_GeMLR_files/figure-gfm/gemlr_expobased_multiIndi_plot, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/gemlr_expobased_multiIndi_plot, options-2.png"  style="display: block; margin: auto;" />

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-8-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-8-2.png"  style="display: block; margin: auto;" />
