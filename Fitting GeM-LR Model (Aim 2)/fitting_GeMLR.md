Aim 2 - Fitting GeM-LR Model
================
Swarna Chowdhury
2025-07-29

# Introduction

## Study Objective

To identify immune-based subgroups predictive of protection using GeMLR
(machine learning clustering).

## Analysis Approach

We will implement the Generative Mixture of Logistic Regression (GeMLR)
framework using the binary infection outcome (1 = uninfected, 0 =
infected). The model will be fit separately for Week 56 and Week 72
timepoints. Our goal is to uncover subgroups of animals (latent
clusters) for which specific immune markers predict protection.

#### Vaccine Indicator Variables:

To adjust for vaccination regimen, we will include either:

1.  A single binary indicator (vaccine_prim) representing the
    Ad26/Ad26+Env regimen (1 = Ad26/Ad26+Env, 0 = all others), or
2.  A set of five dummy variables for all vaccine groups:
    vaccine_Ad26Ad26, vaccine_Ad26Ad26Env, vaccine_Ad26Env,
    vaccine_Ad26MVA, and vaccine_Ad26MVAEnv. These indicators will be
    included as covariates in the logistic regression portion of the
    GeMLR model. The framework allows multiple binary indicators
    simultaneously.

#### Biomarker Feature Selection:

We will include immune biomarkers (log10-transformed) selected based on
Cox proportional hazards models from Aim 1. Two approaches will be
implemented:

1.  Pooled Variable Selection: Use the union of biomarkers with raw
    p-value \< 0.2 across any of the four exposures (log AUC at Week 56,
    log AUC at Week 72, fold rise, fold decline). These will serve as
    the full set of candidate features and GeMLR will be implemented for
    log AUC at time point week 56 and 72.
2.  Exposure-Specific Feature Creation: We will extract and construct
    exposure-specific variables such as gp41_auc56, gp70_foldrise, etc.,
    by appending suffixes (\_auc56, \_auc72, \_foldrise, \_folddecline)
    to each biomarker name, based on its timepoint and exposure context.
    Markers will be selected separately for each exposure based on raw p
    \< 0.2, and then combined.

Before modeling, we will perform exploratory data analysis using
Principal Component Analysis (PCA) and Uniform Manifold Approximation
and Projection (UMAP) along with k-means clustering to understand the
structure of the immune data and visualize animal-level variation. We
will also generate correlation heatmaps across the four exposures to
examine redundancy among markers.

GeMLR will be fit using a Gaussian Mixture Model (GMM) to define latent
clusters, using a covariance shrinkage level of 0.9. The number of
clusters (C) will range from 2 to 4. We will start by using full
selected feature set to define the GMM clusters. To improve robustness,
we will use only the top most variable biomarkers (based on variance) to
define the GMM clusters (e.g., top 5), while the full selected feature
set will be used in the logistic regressions within each cluster. To
better understand and obtain a clear interpretation for the GeMLR
identified clusters, we will apply forward variable selection to
identify immune features (among the 5 features modeled by GMM) that are
most informative for the partition of the data into the clusters.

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

This table summarizes the performance of various GeMLR model
configurations, evaluated by cross-validated AUC (higher is better).
Each row represents a modeling setup defined by timepoint (Week 56 or
72), variables for GMM (all 12, top 5, or top 3 markers), and whether
multiple vaccine indicators were included. The best-performing GeMLR
model within each case is reported, along with the corresponding AUC
from a standard logistic regression model for comparison.

For example, GeMLR with top 5 variables used in GMM has better
performance compared to top 3 or all 12. If you want to look at all
vaccine groups at once, the case of “top 5 variables in GMM and multiple
vaccine indicators” is the one.

| Case | Best CV-AUC within GeMLR models | CV-AUC of Logistic Regression |
|:--:|:--:|:--:|
| Week 56 AUC — all 12 variables used in GMM | 0.645 (2 clusters) | 0.649 |
| Week 72 AUC — all 12 variables used in GMM | 0.623 (3 clusters) | 0.612 |
| Week 56 AUC — top 5 variables used in GMM | 0.748 (2 clusters) | 0.649 |
| Week 72 AUC — top 5 variables used in GMM | 0.695 (4 clusters) | 0.612 |
| Week 56 AUC — top 5 variables in GMM and multiple vaccine indicators | 0.720 (3 clusters) | 0.712 |
| Week 72 AUC — top 5 variables in GMM and multiple vaccine indicators | 0.655 (2 clusters) | 0.628 |
| Week 56 AUC — top 3 variables in GMM and multiple vaccine indicators | 0.700 (2 clusters) | 0.712 |
| Week 72 AUC — top 3 variables in GMM and multiple vaccine indicators | 0.744 (2 clusters) | 0.628 |
| Exposure-specific biomarkers — top 5 variables in GMM and multiple vaccine indicators | 0.721 (2 clusters) | 0.646 |

### Week 56 AUC — all 12 variables (markers) used in GMM, single binary indicator for Ad26/Ad26+Env regimen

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

In this analysis, logistic regression yielded the highest average
cross-validated AUC (0.65), suggesting the best overall discriminatory
power for predicting infection status. However, GeMLR with two clusters
produced a comparable AUC (0.64), indicating that accounting for latent
subgroups still captures meaningful structure in the data.

The coefficient heatmap reveals cluster-specific relationships between
immune markers and protection. Notably, the gp41 marker exhibits a
moderate protective association in Cluster 1 (negative coefficient),
while this effect is much weaker in Cluster 2, suggesting heterogeneity
in gp41’s relevance across subgroups. Similarly, the Ad26/Ad26+Env
vaccine group (represented by the indicator variable) is associated with
reduced odds of infection in both clusters, but the protective effect
appears slightly stronger in Cluster 2 based on the more negative
coefficient.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-1-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-1-2.png"  style="display: block; margin: auto;" />

These plots evaluates whether the GeMLR-defined clusters correspond to
meaningful differences in infection status or vaccine assignment.
However, no clear patterns emerge. Both clusters contain a mix of
infected and uninfected animals, and the distribution of vaccine
regimens across clusters is relatively balanced. In particular, the
Ad26/Ad26+Env group—the primary regimen of interest—is represented in
both clusters without dominance in either. This suggests that while
clusters are defined based on immune features, they do not strongly
stratify animals by outcome or treatment group in this case.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-2-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-2-2.png"  style="display: block; margin: auto;" />

The PCA and UMAP visualizations provide a spatial perspective of the
GeMLR-defined clusters. While UMAP shows slightly more separation than
PCA, neither method reveals well-defined, non-overlapping clusters. The
GeMLR-defined clusters appear to partially overlap in both projections,
indicating that the latent subgroups identified by the model may be
embedded in more subtle, higher-dimensional structures not fully
captured by these two-dimensional reductions.

#### Discriminative features for the clusters

To better understand and obtain a clear interpretation for the GeMLR
identified clusters, we applied forward variable selection to identify
immune features that are most informative for the partition of the data
into the clusters along with the corresponding Accuracy $A_c(h)$.

<table class=" lightable-classic" style="font-family: &quot;Arial Narrow&quot;, &quot;Source Sans Pro&quot;, sans-serif; width: auto !important; margin-left: auto; margin-right: auto;">

<caption>

Table: Discriminative features identified by DIME for each cluster,
along with the associated accuracy $A_c(H)$.
</caption>

<thead>

<tr>

<th style="text-align:center;">

Cluster
</th>

<th style="text-align:left;">

Discriminative_Features
</th>

<th style="text-align:center;">

Ac_H
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:center;">

Cluster 1
</td>

<td style="text-align:left;">

AE.A244 V1V2 Tags/293F; gp41; gp70-9004SS_A3_4 V1V2
</td>

<td style="text-align:center;">

0.94
</td>

</tr>

<tr>

<td style="text-align:center;">

Cluster 2
</td>

<td style="text-align:left;">

AE.A244 V1V2 Tags/293F; gp41; gp70-9004SS_A3_4 V1V2
</td>

<td style="text-align:center;">

0.94
</td>

</tr>

</tbody>

</table>

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-4-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-4-2.png"  style="display: block; margin: auto;" />

Forward variable selection (DIME) identified the same set of three
discriminative biomarkers—`AE.A244 V1V2 Tags/293F`, `gp41`, and
`gp70-9004SS_A3_4 V1V2`—for both clusters with high classification
accuracy (0.94), indicating that these features effectively
differentiate the two subgroups.

In the scatter plots, Cluster 1 animals (circles) exhibit higher levels
of `AE.A244 V1V2 Tags/293F` and `gp41` than Cluster 2 animals
(triangles), suggesting that this subgroup is characterized by stronger
responses to these antigens.

Notably, infected animals are more prevalent in Cluster 2, despite their
higher antibody responses to these markers, indicating that elevated
binding to `AE.A244` and `gp41` may not correlate with protection in
this subgroup. In contrast, Cluster 1 includes more uninfected animals,
suggesting that lower responses to these markers may be associated with
protection in that cluster.

### UMAP intensity plot with clusters

We generate UMAP plots where the color intensity of each point reflects
the log-transformed AUC value of a discriminative biomarker identified
by the GeMLR model. Additionally, we encode cluster identity using
shapes, as determined by the fitted GeMLR clustering.

This visualization helps to spatially interpret the biomarker’s role in
separating subgroups. High or low expression patterns (shown by
intensity gradients) can reveal whether a particular marker aligns with
specific cluster structures or protection patterns.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-5-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-5-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-5-3.png"  style="display: block; margin: auto;" />

The UMAP intensity plots reveal that **Cluster 1** exhibits **higher log
AUC values** for all three identified discriminative markers:
`AE.A244 V1V2 Tags/293F`, `gp41`, and `gp70-9004SS\_A3\_4 V1V2`,
indicating stronger antibody responses. In contrast, Cluster 2
(triangles) tends to show lower AUC values across the same markers,
suggesting weaker immune responses. This pattern supports the role of
these biomarkers in distinguishing subgroups and potentially linking
higher responses to protection status.

### Week 72 AUC — all 12 variables (markers) used in GMM, single binary indicator for Ad26/Ad26+Env regimen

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

In terms of predictive performance, all three GeMLR models with
different cluster numbers (2–4) showed similar cross-validated AUCs,
ranging from 0.609 to 0.623. Logistic regression (LR) achieved a
comparable AUC of 0.611, slightly trailing behind the GeMLR models. This
suggests that both the cluster-based and standard approaches are
performing similarly at week 72, with no clear winner.

In the coefficient heatmap from the GeMLR final model, several features
stand out. The gp41 marker shows a moderate protective effect in Cluster
2, as indicated by its moderately negative coefficient, implying reduced
odds of SHIV infection within this subgroup. The vaccine indicator for
Ad26 / Ad26+Env is strongly protective in Cluster 1, where it exhibits a
distinctly negative coefficient, and shows moderate protection in
Cluster 2. These results suggest that the effect of biomarkers and
vaccine status on infection risk may be cluster-specific.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-6-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-6-2.png"  style="display: block; margin: auto;" />

The stacked bar plots showing cluster composition by infection status
and vaccine regimen do not reveal any strong patterns. Infection status
is relatively balanced across clusters, and the distribution of Ad26 /
Ad26+Env recipients versus other regimens does not strongly
differentiate any single cluster. For example, Cluster 2 contains both
infected and uninfected animals, as well as a mix of vaccine regimens,
although it includes a slightly higher number of animals vaccinated with
Ad26 / Ad26+Env. Overall, no clear biological or regimen-based
stratification emerges from the cluster membership.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-7-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-7-2.png"  style="display: block; margin: auto;" />

The clusters are somewhat separable in both projection spaces,
particularly Clusters 2 and 3 in UMAP, though there is still a degree of
overlap among clusters. No clear separation is observed between infected
and uninfected animals, indicating that while the clustering algorithm
identifies distinct subgroups based on antibody profiles, these
subgroups do not correspond perfectly with infection outcome.

#### Discriminative features for the clusters

<table class=" lightable-classic" style="font-family: &quot;Arial Narrow&quot;, &quot;Source Sans Pro&quot;, sans-serif; width: auto !important; margin-left: auto; margin-right: auto;">

<caption>

Table: Discriminative features identified by DIME for each cluster,
along with the associated accuracy $A_c(H)$.
</caption>

<thead>

<tr>

<th style="text-align:center;">

Cluster
</th>

<th style="text-align:left;">

Discriminative_Features
</th>

<th style="text-align:center;">

Accuracy
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:center;">

Cluster 1
</td>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi; gp70-Ce1086_B2 V1V2; 14281FD6
</td>

<td style="text-align:center;">

0.88
</td>

</tr>

<tr>

<td style="text-align:center;">

Cluster 2
</td>

<td style="text-align:left;">

gp70-Ce1086_B2 V1V2; SHIV-SF162P3 gp70 V1V2; gp41
</td>

<td style="text-align:center;">

0.99
</td>

</tr>

<tr>

<td style="text-align:center;">

Cluster 3
</td>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi; 14281FD6; gp70-62357.14 V1V2
</td>

<td style="text-align:center;">

0.95
</td>

</tr>

</tbody>

</table>

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-9-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-9-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-9-3.png"  style="display: block; margin: auto;" />

Each cluster was characterized by a distinct combination of biomarkers
with high discriminative accuracy. Cluster 1 animals (circles) tend to
exhibit moderate levels of `gp70-Ce1086_B2 V1V2` and
`1012\_11.TC21D11gp120.avi` binding, with some spread across a wide
range of values. No clear enrichment of protection status is observed in
this cluster. This suggests that while the features distinguish Cluster
1 structurally, they are not strongly associated with infection outcome.

Cluster 2 (triangles) is clearly separable due to its higher levels of
`gp70-Ce1086_B2 V1V2` and moderate-to-high `SHIV-SF162P3 gp70 V1V2`.
Notably, Cluster 2 animals are more frequently infected (orange),
suggesting these marker patterns are less associated with protection,
despite having strong discriminative power (accuracy = 0.99).

Cluster 3 animals (squares) are characterized by lower to moderate
levels of `14281FD6` and intermediate `1012\_11.TC21D11gp120.avi`
binding. There is a slight trend toward protection (green) in this
group, though less pronounced than cluster 2’s infection signal.

### UMAP intensity plot with clusters

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-10-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-10-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-10-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-10-4.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-10-5.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-10-6.png"  style="display: block; margin: auto;" />

The UMAP intensity plots illustrate the spatial distribution of
log10-transformed AUC values for GeMLR-identified biomarkers, overlaid
with cluster assignments encoded by shape. Several consistent patterns
emerge across the markers:

- **Cluster 3** (square) generally exhibits the **lowest intensity**
  (darker shades) for most markers with the exception of `gp41`,
  indicating **lower log AUC responses** across the board. This suggests
  that Cluster 3 may represent a subgroup with weaker or less diverse
  immune responses.

- **Cluster 2** (triangle) consistently shows the **highest intensity**
  (lighter shades), particularly evident in markers such as
  `1012_11.TC21D11gp120.avi`, `gp70-Ce1086_B2 V1V2`, and
  `gp70-62357.14 V1V2` with the exception of `14281FD6`. This implies
  stronger immune responses for this cluster.

- **Cluster 1** (circle) falls between the other two clusters in
  intensity, showing moderate AUC values.

### Week 56 AUC — top 5 variables (markers) used in GMM, single binary indicator for Ad26/Ad26+Env regimen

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

In this analysis, GeMLR with 2 clusters achieved the highest mean
cross-validated AUC (0.75), outperforming both logistic regression (AUC
= 0.65) and other GeMLR configurations with 3 and 4 clusters. This
suggests that, even when using a smaller subset of 5 biomarkers, the
2-cluster GeMLR model captured meaningful heterogeneity in the immune
response associated with SHIV infection risk.

In the coefficient heatmap, several biomarkers in Cluster 2 show
associations. Specifically, `gp70-A244/PP V1V2` and
`gp70-Ce1086_B2 V1V2` exhibit moderately negative coefficients,
indicating a protective effect (reduced odds of infection). In contrast,
`SHIV-SF162P3 gp70 V1V2` has a moderately positive coefficient,
suggesting increased risk of infection in this subgroup. The vaccine
indicator (Ad26/Ad26+Env) shows a negative coefficient in both clusters,
but the magnitude is higher in Cluster 1, implying a stronger protective
association in that subgroup.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-11-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-11-2.png"  style="display: block; margin: auto;" />

The cluster-wise distribution of infection status and vaccine regimens
does not reveal a strong or consistent pattern. Both clusters contain a
mix of infected and uninfected animals, as well as a mix of
Ad26/Ad26+Env and other vaccine regimens. While Cluster 1 has a slightly
larger number of uninfected animals and vaccinated animals overall, the
differences are not pronounced.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-12-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-12-2.png"  style="display: block; margin: auto;" />

Although some separation between clusters is visible, particularly along
the UMAP1 axis, there is still substantial overlap in the distribution
of infected and uninfected animals.

#### Discriminative features for the clusters

<table class=" lightable-classic" style="font-family: &quot;Arial Narrow&quot;, &quot;Source Sans Pro&quot;, sans-serif; width: auto !important; margin-left: auto; margin-right: auto;">

<caption>

Table: Discriminative features identified by DIME for each cluster,
along with the associated accuracy $A_c(H)$.
</caption>

<thead>

<tr>

<th style="text-align:center;">

Cluster
</th>

<th style="text-align:left;">

Discriminative_Features
</th>

<th style="text-align:center;">

Accuracy
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:center;">

Cluster 1
</td>

<td style="text-align:left;">

gp70-700010058 V1V2; 1428_D11gp120.avi/293F; 14281FD6
</td>

<td style="text-align:center;">

0.91
</td>

</tr>

<tr>

<td style="text-align:center;">

Cluster 2
</td>

<td style="text-align:left;">

gp70-700010058 V1V2; 1428_D11gp120.avi/293F; 14281FD6
</td>

<td style="text-align:center;">

0.91
</td>

</tr>

</tbody>

</table>

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-14-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-14-2.png"  style="display: block; margin: auto;" />

Forward variable selection identified a common set of three
discriminative features for both clusters: `gp70-700010058 V1V2`,
`1428_D11gp120.avi/293F`, and `14281FD6`, each achieving an accuracy of
0.91. In the scatter plots, Cluster 2 animals (triangles) consistently
exhibit higher levels of these biomarkers compared to Cluster 1 animals
(circles), suggesting that this subgroup is characterized by stronger
antibody responses to these antigens. Despite this distinction,
infection status is intermixed within each cluster, indicating that
higher responses to these markers do not clearly correspond to
protection. This implies that while these features effectively separate
clusters, they may not be strongly predictive of infection outcome on
their own.

### UMAP intensity plot with clusters

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-15-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-15-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-15-3.png"  style="display: block; margin: auto;" />

**Cluster 2** (triangle) consistently exhibits the **highest intensity**
(lighter shades) across all three markers — `gp70-700010058 V1V2`,
`1428_D11gp120.avi/293F`, and `14281FD6` — suggesting this cluster has
**stronger antibody responses** to these antigens. **Cluster 1**
(circle) generally shows **lower intensity** (darker shades) than
Cluster 2, especially for `14281FD6`, indicating **weaker responses**
overall.

### Week 72 AUC — top 5 variables (markers) used in GMM, single binary indicator for Ad26/Ad26+Env regimen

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

Among the models, GeMLR with 4 clusters achieved the highest mean
cross-validated AUC (0.69), followed by cluster=2 and cluster=3
solutions. All GeMLR configurations outperformed standard logistic
regression (AUC = 0.61), suggesting that the clustering structure
captured by GeMLR enhances predictive accuracy when limited to the top 5
biomarkers.

In the coefficient heatmap, `gp70-62357.14 V1V2` shows a moderate
positive coefficient in Cluster 4, indicating it may be associated with
increased risk of SHIV infection in that subgroup. In contrast, the
marker `14281FD6` exhibits a strong negative coefficient in Cluster 2,
suggesting a protective effect against infection in that latent group.
Additionally, the vaccine indicator Ad26/Ad26+Env displays consistently
negative coefficients across all clusters, with the strongest protection
evident in Cluster 3, suggesting a cluster-specific benefit of the
vaccine in reducing infection risk.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-16-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-16-2.png"  style="display: block; margin: auto;" />

The protection and vaccine distributions across the four clusters show
no clear cluster-level patterns. Each cluster contains both infected and
uninfected animals, and the proportion of Ad26/Ad26+Env recipients is
relatively balanced across groups. While Cluster 1 has a slightly higher
number of protected animals, this trend is not markedly distinct.
Similarly, no cluster shows dominance by a particular vaccine group.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-17-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-17-2.png"  style="display: block; margin: auto;" />

The PCA and UMAP plots show moderate separation between clusters based
on the top 5 AUC markers at week 72. While Clusters 2 and 4 appear
slightly more localized in UMAP space, the overlap across clusters
remains substantial in both visualizations. Furthermore, infection
status is fairly intermixed within clusters, indicating that the
clusters capture subtle immunological heterogeneity that is not linearly
separable in reduced dimensions.

#### Discriminative features for the clusters

<table class=" lightable-classic" style="font-family: &quot;Arial Narrow&quot;, &quot;Source Sans Pro&quot;, sans-serif; width: auto !important; margin-left: auto; margin-right: auto;">

<caption>

Table: Discriminative features identified by DIME for each cluster,
along with the associated accuracy $A_c(H)$.
</caption>

<thead>

<tr>

<th style="text-align:center;">

Cluster
</th>

<th style="text-align:left;">

Discriminative_Features
</th>

<th style="text-align:center;">

Accuracy
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:center;">

Cluster 1
</td>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi; gp70-62357.14 V1V2; 14281FD6
</td>

<td style="text-align:center;">

0.93
</td>

</tr>

<tr>

<td style="text-align:center;">

Cluster 2
</td>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi; gp70-700010058 V1V2; 14281FD6
</td>

<td style="text-align:center;">

0.88
</td>

</tr>

<tr>

<td style="text-align:center;">

Cluster 3
</td>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi; gp70-700010058 V1V2; 14281FD6
</td>

<td style="text-align:center;">

0.91
</td>

</tr>

<tr>

<td style="text-align:center;">

Cluster 4
</td>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi; gp70-700010058 V1V2; 14281FD6
</td>

<td style="text-align:center;">

0.99
</td>

</tr>

</tbody>

</table>

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-19-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-19-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-19-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-19-4.png"  style="display: block; margin: auto;" />

These results reflect the discriminative immune features driving the
separation of the four GeMLR-identified clusters based on
exposure-specific biomarkers. Cluster 1 is characterized by
moderate-to-high levels of `gp70-62357.14 V1V2` and `14281FD6`, in
combination with midrange levels of `1012\_11.TC21D11gp120.avi`. These
animals (circles) are clearly separated along the `gp70-62357.14 V1V2`
axis compared to other clusters, suggesting this feature is strongly
informative for cluster membership.

Cluster 2 shows elevated responses for `gp70-700010058 V1V2` and
`14281FD6`, but similar values of `1012\_11.TC21D11gp120.avi` as in
Cluster 1. However, Cluster 2 (triangles) tends to concentrate in the
higher range of `gp70-700010058 V1V2`, distinguishing it from other
groups.

Cluster 3 has a similar feature profile to Cluster 2 but occupies
slightly lower regions of the `gp70-700010058 V1V2` distribution,
indicating this biomarker also plays a key role in separating Cluster 3
(squares) from Cluster 2 despite overlapping features.

Cluster 4 achieves the highest cluster-specific accuracy (0.99) and
appears to represent a low-responder group. These animals (crosses)
cluster in the bottom-left region of the feature space with consistently
lower values across all three markers, including `gp70-700010058 V1V2`
and `1012\_11.TC21D11gp120.avi`.

Across all clusters, `14281FD6` and `1012\_11.TC21D11gp120.avi` appears
as a common discriminative marker, while the combination of
V1V2-specific responses further refines the partition.

### UMAP intensity plot with clusters

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-20-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-20-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-20-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-20-4.png"  style="display: block; margin: auto;" />

**Cluster 1** (circle) consistently exhibits the **highest intensity**
(lighter shades) across most biomarkers, with the exception of
`14281FD6`. This suggests that Cluster 1 represents a subgroup with
**stronger antibody responses** across a broad range of markers.
**Cluster 2** (triangle) and **Cluster 3** (square) show **moderate
intensity**, often slightly lower than Cluster 1 but still elevated for
several markers. Its intensity is more variable across individuals,
indicating **intermediate immune responses**. **Cluster 4** (plus)
generally shows the **lowest intensity**, with dark shades across nearly
all biomarkers, especially for `1012_11.TC21D11gp120.avi` and
`14281FD6`. This pattern indicates a **consistently poor response
profile**, potentially distinguishing this cluster as the least
immunologically active subgroup.

### Week 56 AUC — Top 5 variables (markers) used in GMM, Multiple vaccine indicators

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

In terms of cross-validated AUC, the GeMLR model with 3 clusters
performs slightly better than logistic regression (LR), with mean AUCs
of 0.72 and 0.71 respectively. Cluster 2 also performs comparably, while
cluster 4 shows the lowest AUC. This suggests that GeMLR with multiple
vaccine indicators captures relevant subgroup patterns at least as well
as LR.

The coefficient heatmap reveals several interpretable markers. In
Cluster 1, `SHIV-SF162P3 gp70 V1V2` shows a strongly positive
coefficient, indicating it may be associated with increased SHIV
infection risk in that subgroup. In Cluster 2, the marker
`gp70-A244/PP V1V2` shows a strongly negative coefficient, suggesting a
protective effect. Among vaccine regimens, Ad26/Ad26 shows increased
infection risk in Cluster 3, while Ad26/Ad26+Env shows decreased
infection risk in cluster 1 and 3. The other three vaccine regimes show
no predictive effect.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-21-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-21-2.png"  style="display: block; margin: auto;" />

The bar plots display protection status and vaccine assignment across
clusters. No distinct pattern of protection is observed between
clusters—each contains a mix of infected and uninfected animals.
However, Cluster 3 appears to have more animals overall and a slightly
higher count of infections. Similarly, vaccine assignment is relatively
dispersed, with each cluster including a range of vaccine regimens.
Cluster 3 has the largest number of animals, and it includes all five
vaccine types, which may explain its higher variance in outcome.
Overall, no clear association between vaccine type and cluster
membership is evident here.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-22-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-22-2.png"  style="display: block; margin: auto;" />

There is moderate clustering structure in both plots, with Cluster 1 and
Cluster 2 generally separated along the principal axes, while Cluster 3
overlaps more broadly with both. The UMAP visualization shows slightly
better spatial separation, suggesting some meaningful underlying
subgroup structure captured by GeMLR. Infection status (color-coded)
appears fairly mixed within clusters, indicating that additional
biological or immunological features may be necessary to further explain
protection patterns.

#### Discriminative features for the clusters

<table class=" lightable-classic" style="font-family: &quot;Arial Narrow&quot;, &quot;Source Sans Pro&quot;, sans-serif; width: auto !important; margin-left: auto; margin-right: auto;">

<caption>

Table: Discriminative features identified by DIME for each cluster,
along with the associated accuracy $A_c(H)$.
</caption>

<thead>

<tr>

<th style="text-align:center;">

Cluster
</th>

<th style="text-align:left;">

Discriminative_Features
</th>

<th style="text-align:center;">

Accuracy
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:center;">

Cluster 1
</td>

<td style="text-align:left;">

gp70-700010058 V1V2; 1428_D11gp120.avi/293F; gp70-62357.14 V1V2
</td>

<td style="text-align:center;">

0.97
</td>

</tr>

<tr>

<td style="text-align:center;">

Cluster 2
</td>

<td style="text-align:left;">

gp70-700010058 V1V2; 1428_D11gp120.avi/293F; 14281FD6
</td>

<td style="text-align:center;">

0.99
</td>

</tr>

<tr>

<td style="text-align:center;">

Cluster 3
</td>

<td style="text-align:left;">

gp70-700010058 V1V2; 1428_D11gp120.avi/293F; 14281FD6
</td>

<td style="text-align:center;">

0.91
</td>

</tr>

</tbody>

</table>

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-24-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-24-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-24-3.png"  style="display: block; margin: auto;" />

These results highlight the discriminative immune features that best
separate the three GeMLR-identified clusters using exposure-specific
biomarkers, with high within-cluster accuracy (Ac(H) ranging from 0.91
to 0.99). Cluster 1 is distinguished by elevated responses to
`gp70-700010058 V1V2` and `1428\_D11gp120.avi/293F`. These animals
(circles) show a clear concentration in the upper-right region of the
plot, suggesting strong binding responses to multiple antigens.

Cluster 2 achieves the highest discriminative accuracy (0.99) and is
defined by high values of `gp70-700010058 V1V2` and
`1428\_D11gp120.avi/293F`, along with strong `14281FD6` binding. Animals
in this cluster (triangles) are tightly grouped at the high end of both
marker axes, indicating consistent and elevated immune responses across
these targets.

Cluster 3 is similarly characterized by `gp70-700010058 V1V2` and
`1428\_D11gp120.avi/293F`. Cluster 3 animals (squares) tend to populate
slightly lower ranges of these features compared to Clusters 1 and 2,
suggesting this group represents a moderate-responder profile.

Overall, the combination of V1V2-binding responses (`gp70-700010058`,
`gp70-62357.14`) and gp120 titers (`1428\_D11gp120.avi/293F`)
effectively distinguishes the three clusters, with
`1428\_D11gp120.avi/293F` being shared across all.

### UMAP intensity plot with clusters

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-25-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-25-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-25-3.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-25-4.png"  style="display: block; margin: auto;" />

**Cluster 2** (triangle) consistently shows the **highest intensity**
(lighter shades), especially in `gp70-700010058 V1V2`,
`1428_D11gp120.avi/293F`, and `gp70-62357.14 V1V2`. This indicates
**stronger antibody responses** in this subgroup across most biomarkers,
with limited variation across individuals. **Cluster 1** (circle)
displays **moderately high intensity** across all markers, suggesting a
**robust but slightly lower immune profile** compared to Cluster 2.
**Cluster 3** (square) exhibits **moderate to low intensity**,
particularly evident in markers such as `14281FD6`, where this cluster
shows darker shades. This pattern suggests **weaker or inconsistent
responses**, potentially indicating a subgroup with **reduced
immunogenicity**.

### Week 72 AUC — Top 5 variables (markers) used in GMM, Multiple vaccine indicators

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

In terms of predictive performance, all GeMLR models (clusters 2–4) and
logistic regression (LR) achieve similar mean cross-validated AUCs
around 0.62–0.65, with cluster 2 achieving the highest (0.6549) and
cluster 4 the lowest (0.6181). This suggests comparable classification
ability across methods in this case, though none show a particularly
strong advantage.

In the coefficient heatmap, the Ad26/Ad26+Env vaccine regimen shows a
moderately negative coefficient in cluster 2 and in the overall LR
model, indicating a modest protective association with reduced SHIV
infection risk in these settings. In contrast, Ad26/Ad26 shows a
strongly positive coefficient in cluster 1, suggesting a potential
association with increased infection risk. The marker `14281FD6` shows a
moderately negative coefficient, suggesting a protective effect.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-26-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-26-2.png"  style="display: block; margin: auto;" />

The protection status bar plot reveals a slightly higher number of
uninfected animals in cluster 2, although the difference is not
substantial enough to indicate a strong pattern. In terms of vaccine
assignment, animals from all five vaccine regimens are distributed
across both clusters, with no single regimen dominating a specific
cluster. This suggests that the GeMLR clustering structure does not
clearly separate animals based on infection status or vaccine
assignment.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-27-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-27-2.png"  style="display: block; margin: auto;" />

The PCA and UMAP plots show a modest separation between clusters 1 and 2
in the lower-dimensional space. Cluster 2 (triangles) appears to form a
more compact grouping, particularly in the UMAP representation, while
cluster 1 (circles) is more dispersed. However, infection status does
not show a clear partitioning along either the PCA or UMAP axes,
indicating that the cluster separation may not be primarily driven by
infection outcome.

#### Discriminative features for the clusters

<table class=" lightable-classic" style="font-family: &quot;Arial Narrow&quot;, &quot;Source Sans Pro&quot;, sans-serif; width: auto !important; margin-left: auto; margin-right: auto;">

<caption>

Table: Discriminative features identified by DIME for each cluster,
along with the associated accuracy $A_c(H)$.
</caption>

<thead>

<tr>

<th style="text-align:center;">

Cluster
</th>

<th style="text-align:left;">

Discriminative_Features
</th>

<th style="text-align:center;">

Accuracy
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:center;">

Cluster 1
</td>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi; gp70-700010058 V1V2; 14281FD6
</td>

<td style="text-align:center;">

0.98
</td>

</tr>

<tr>

<td style="text-align:center;">

Cluster 2
</td>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi; gp70-700010058 V1V2; 14281FD6
</td>

<td style="text-align:center;">

0.98
</td>

</tr>

</tbody>

</table>

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-29-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-29-2.png"  style="display: block; margin: auto;" />

Clusters 1 and 2 were both accurately identified using the same set of
discriminative features—`1012_11.TC21D11gp120.avi`,
`gp70-700010058 V1V2`, and `14281FD6`—each achieving an accuracy of
0.98.

In the scatter plots, Cluster 2 animals (triangles) tend to show higher
levels of `gp70-700010058 V1V2` compared to Cluster 1 animals (circles),
suggesting stronger V1V2-directed antibody responses in that group. Both
clusters exhibit moderate-to-high values of `1012_11.TC21D11gp120.avi`,
but the slightly greater spread and elevation in Cluster 2 helps
distinguish it immunologically from Cluster 1.

### UMAP intensity plot with clusters

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-30-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-30-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-30-3.png"  style="display: block; margin: auto;" />

**Cluster 2** (triangle) consistently shows the **highest intensity**
(lighter shades) across the markers— with the exception of `14281FD6`.
This suggests that Cluster 2 represents a subgroup with **stronger
immune responses**, particularly for V1V2-targeting markers. **Cluster
1** (circle) exhibits **moderate intensity** for the first two markers,
implying a **less uniform antibody response**. This group may reflect
individuals with selective or partially effective immune activation.

### Week 56 AUC — Top 3 variables (markers) used in GMM, Multiple vaccine indicators

    ## AUC per fold

    ##        cluster=2 cluster=3 cluster=4        LR
    ## 1 fold 0.8000000 0.7428571 0.6571429 0.7777778
    ## 2 fold 0.6296296 0.5925926 0.5555556 0.6875000
    ## 3 fold 0.5500000 0.6000000 0.5000000 0.8437500
    ## 4 fold 0.6666667 0.6296296 0.6296296 0.7000000
    ## 5 fold 0.8518519 0.6666667 0.7037037 0.5500000

    ## Mean AUC

    ## cluster=2 cluster=3 cluster=4        LR 
    ## 0.6996296 0.6463492 0.6092063 0.7118056

<img src="fitting_GeMLR_files/figure-gfm/wk56_gemlr_gmm3_multiIndi_plot, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/wk56_gemlr_gmm3_multiIndi_plot, options-2.png"  style="display: block; margin: auto;" />

The GeMLR model performs slightly worse than logistic regression, with
mean AUCs of 0.70 (cluster 2), 0.65 (cluster 3), and 0.61 (cluster 4),
compared to 0.71 for LR. This suggests that while GeMLR captures some
subgroup structure, LR performs marginally better in this setting.

The coefficient heatmap highlights key differences in immune marker and
vaccine indicator associations across clusters. In Cluster 2, the
markers `gp70-700010058 V1V2` and `gp70-Ce1086_B2 V1V2` show moderate
negative coefficient, suggesting potential protective role against SHIV
infection in this subgroup. The vaccine regimen Ad26/Ad26+Env appears
moderately protective in Cluster 1 (negative coefficient), while other
vaccine indicators show minimal or inconsistent effects across clusters.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-31-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-31-2.png"  style="display: block; margin: auto;" />

The protection status bar plot shows that Cluster 1 has a greater number
of animals overall, including more infected individuals than Cluster 2.
However, both clusters contain a mix of infected and uninfected animals,
with no strong enrichment of protection.

In terms of vaccine assignment, all five regimens are represented in
both clusters. There is no clear dominance of any single vaccine regimen
within either cluster.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-32-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-32-2.png"  style="display: block; margin: auto;" />

Both PCA and UMAP plots display a modest separation between the two
clusters, with Cluster 2 (triangles) generally grouping toward the right
in both projections. The UMAP plot shows a slightly clearer separation
than PCA, suggesting GeMLR captured some latent subgroup structure.
However, infection status appears intermixed within clusters, indicating
that these features alone do not fully explain protection outcomes.

#### Discriminative features for the clusters

<table class=" lightable-classic" style="font-family: &quot;Arial Narrow&quot;, &quot;Source Sans Pro&quot;, sans-serif; width: auto !important; margin-left: auto; margin-right: auto;">

<caption>

Table: Discriminative features identified by DIME for each cluster,
along with the associated accuracy $A_c(H)$.
</caption>

<thead>

<tr>

<th style="text-align:center;">

Cluster
</th>

<th style="text-align:left;">

Discriminative_Features
</th>

<th style="text-align:center;">

Accuracy
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:center;">

Cluster 1
</td>

<td style="text-align:left;">

14281FD6; 1428_D11gp120.avi/293F; 1012_11.TC21D11gp120.avi
</td>

<td style="text-align:center;">

0.92
</td>

</tr>

<tr>

<td style="text-align:center;">

Cluster 2
</td>

<td style="text-align:left;">

14281FD6; 1428_D11gp120.avi/293F; 1012_11.TC21D11gp120.avi
</td>

<td style="text-align:center;">

0.92
</td>

</tr>

</tbody>

</table>

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-34-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-34-2.png"  style="display: block; margin: auto;" />

Clusters 1 and 2 were both distinguished using the same set of
features—`14281FD6`, `1428_D11gp120.avi/293F`, and
`1012_11.TC21D11gp120.avi`— achieving an accuracy of 0.92.

In the scatter plots, Cluster 2 animals (triangles) exhibit slightly
higher values for both `14281FD6` and `1428_D11gp120.avi/293F` than
Cluster 1 animals (circles), suggesting a moderately stronger antibody
response in that group. The overlap across clusters is notable but the
upward shift in Cluster 2 along both axes contributes to its
immunological separation.

### UMAP intensity plot with clusters

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-35-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-35-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-35-3.png"  style="display: block; margin: auto;" />

**Cluster 2** (triangle) consistently exhibits the **highest intensity**
(lighter shades) across all three markers. This indicates **stronger
antibody responses**, suggesting that Cluster 2 may represent a subgroup
with heightened immunogenicity. **Cluster 1** (circle) shows **moderate
intensity**, generally lower than Cluster 2, with somewhat varied
responses across markers. This suggests an **intermediate immune
profile**, possibly representing a more heterogeneous subgroup in terms
of response strength.

### Week 72 AUC — Top 3 variables (markers) used in GMM, Multiple vaccine indicators

    ## AUC per fold

    ##        cluster=2 cluster=3 cluster=4        LR
    ## 1 fold 0.8857143 0.8571429 0.7428571 0.6481481
    ## 2 fold 0.7407407 0.4444444 0.5925926 0.8437500
    ## 3 fold 0.6500000 0.6000000 0.6500000 0.5000000
    ## 4 fold 0.7037037 0.6296296 0.5185185 0.4000000
    ## 5 fold 0.7407407 0.4074074 0.4814815 0.7500000

    ## Mean AUC

    ## cluster=2 cluster=3 cluster=4        LR 
    ## 0.7441799 0.5877249 0.5970899 0.6283796

<img src="fitting_GeMLR_files/figure-gfm/wk72_gemlr_gmm3_multiIndi_plot, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/wk72_gemlr_gmm3_multiIndi_plot, options-2.png"  style="display: block; margin: auto;" />

Cluster 2 achieved the highest mean AUC (0.74), outperforming both the
logistic regression (0.63) and other clusters (Cluster 3: 0.59; Cluster
4: 0.60). This indicates that the subgroup represented by Cluster 2
captures informative immune variation not well modeled by standard LR.

The coefficient heatmap highlights distinct marker patterns. In Cluster
2, `SHIV-SF162P3 gp70 V1V2` and `gp70-A244/PP V1V2` show a strong
moderate positive coefficients, suggesting they may be associated with
increased risk. In contrast, Cluster 1 shows slightly negative
coefficients for `14281FD6`, hinting at weak protective signals. Among
vaccine indicators, Ad26/Ad26 is strongly positively associated with
infection risk in Cluster 2, while Ad26/MVA+Env is negatively
associated, suggesting a potential protective effect in that group.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-36-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-36-2.png"  style="display: block; margin: auto;" />

The protection status plot shows a slightly higher proportion of
uninfected animals in Cluster 1 compared to Cluster 2, though both
clusters contain a mix of outcomes. The vaccine assignment plot reveals
that all five vaccine regimens are represented in both clusters.
Overall, while some patterns emerge, cluster membership is not strongly
dictated by infection status or vaccine regimen.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-37-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-37-2.png"  style="display: block; margin: auto;" />

The PCA and UMAP plots show limited cluster separation. Cluster 2
(triangles) displays some directional spread along PC1 and UMAP1 axes,
but overall there is substantial overlap between Cluster 1 and Cluster
2. Infection status appears evenly distributed across both clusters with
no clear visual separation.

#### Discriminative features for the clusters

<table class=" lightable-classic" style="font-family: &quot;Arial Narrow&quot;, &quot;Source Sans Pro&quot;, sans-serif; width: auto !important; margin-left: auto; margin-right: auto;">

<caption>

Table: Discriminative features identified by DIME for each cluster,
along with the associated accuracy $A_c(H)$.
</caption>

<thead>

<tr>

<th style="text-align:center;">

Cluster
</th>

<th style="text-align:left;">

Discriminative_Features
</th>

<th style="text-align:center;">

Accuracy
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:center;">

Cluster 1
</td>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi; 14281FD6; 1428_D11gp120.avi/293F
</td>

<td style="text-align:center;">

0.99
</td>

</tr>

<tr>

<td style="text-align:center;">

Cluster 2
</td>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi; 14281FD6; 1428_D11gp120.avi/293F
</td>

<td style="text-align:center;">

0.99
</td>

</tr>

</tbody>

</table>

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-39-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-39-2.png"  style="display: block; margin: auto;" />

Clusters 1 and 2 were both identified using the same set of
discriminative features—`1012_11.TC21D11gp120.avi`, `14281FD6`, and
`1428_D11gp120.avi/293F`—with high accuracy (0.99 for both).

In the scatter plots, the two clusters show considerable overlap in
feature space. Cluster 2 animals (triangles) tend to cluster more
tightly around the central range of `14281FD6` and
`1012_11.TC21D11gp120.avi`, while Cluster 1 animals (circles) are more
broadly distributed. However, both clusters contain a mix of infected
and uninfected animals, suggesting that while these features effectively
distinguish the clusters, they do not fully separate infection outcomes.

### UMAP intensity plot with clusters

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-40-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-40-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-40-3.png"  style="display: block; margin: auto;" />

**Cluster 1** (circle) generally shows **moderate intensity** with the
exception of `14281FD6`. While not the highest, this cluster exhibits
consistent mid-range AUC values, suggesting a **moderate immune response
profile**. **Cluster 2** (triangle) exhibits **lower intensity** (darker
shades) across nearly all biomarkers.

### Exposure-specific biomarkers based on raw Cox PH p-values per exposure — Multiple vaccine indicators

We extracted and constructed exposure-specific variables such as
gp41_auc56, gp70_foldrise, etc., by appending suffixes (\_auc56,
\_auc72, \_foldrise, \_folddecline) to each biomarker name, based on its
timepoint and exposure context. Markers have been selected separately
for each exposure based on raw p \< 0.2, and then combined.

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

The GeMLR model using exposure-specific biomarkers and multiple vaccine
indicators achieved the highest cross-validated AUC in cluster 2
(0.721), followed by cluster 3 (0.702), and cluster 4 (0.616). While
logistic regression (LR) also performed well (AUC = 0.646), GeMLR
clustering provided slightly better discrimination in most cases.

The coefficient heatmap highlights several variables contributing to
cluster-specific risk. The biomarker 14281FD6_auc56 exhibited a moderate
negative coefficient in cluster 1, suggesting a protective association
against SHIV infection. Similarly, gp41_foldrise showed a slight
negative effect in cluster 2, also pointing to a protective signal. On
the other hand, the vaccine indicator Ad26/Ad26+Env had a clear negative
coefficient in cluster 2, indicating that this regimen may offer reduced
risk of infection in that subgroup. These findings reinforce the utility
of incorporating exposure-specific information and multiple vaccine
indicators when modeling immune correlates of protection.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-41-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-41-2.png"  style="display: block; margin: auto;" />

The distribution of protection status across clusters showed no strong
pattern suggestive of enrichment. Both clusters 1 and 2 contain a mix of
infected and uninfected animals, though cluster 2 had a slightly higher
number of infected animals. Regarding vaccine assignment, both clusters
contained a variety of regimens without a strong dominance of any one
regimen within either cluster. Notably, the Ad26/Ad26+Env group, which
showed protection in the coefficient plot, is present in both clusters
at similar levels. Overall, there is no evident cluster-specific
enrichment of protection or particular vaccine regimen.

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-42-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-42-2.png"  style="display: block; margin: auto;" />

The PCA and UMAP projections do not reveal any clear separation or
grouping of clusters based on the GeMLR results using exposure-specific
biomarkers. The points corresponding to different clusters (shapes) are
broadly intermixed, and there is substantial overlap in both PCA and
UMAP spaces. Similarly, the infection status is scattered without any
distinct cluster-specific trend. This suggests that the selected
biomarkers do not exhibit strong latent structure that can visually
distinguish protected from non-protected animals, at least in two
dimensions.

#### Discriminative features for the clusters

<table class=" lightable-classic" style="font-family: &quot;Arial Narrow&quot;, &quot;Source Sans Pro&quot;, sans-serif; width: auto !important; margin-left: auto; margin-right: auto;">

<caption>

Table: Discriminative features identified by DIME for each cluster,
along with the associated accuracy $A_c(H)$.
</caption>

<thead>

<tr>

<th style="text-align:center;">

Cluster
</th>

<th style="text-align:left;">

Discriminative_Features
</th>

<th style="text-align:center;">

Accuracy
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:center;">

Cluster 1
</td>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi_auc56; gp70-700010058 V1V2_auc56; gp70-62357.14
V1V2_auc56
</td>

<td style="text-align:center;">

0.82
</td>

</tr>

<tr>

<td style="text-align:center;">

Cluster 2
</td>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi_auc56; gp70-700010058 V1V2_auc56; gp70-62357.14
V1V2_auc56
</td>

<td style="text-align:center;">

0.82
</td>

</tr>

</tbody>

</table>

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-44-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-44-2.png"  style="display: block; margin: auto;" />

Both clusters were distinguished using the same set of exposure-specific
biomarkers from the AUC at week 56: `1012_11.TC21D11gp120.avi_auc56`,
`gp70-700010058 V1V2_auc56`, and `gp70-62357.14 V1V2_auc56`, each
achieving a modest classification accuracy of 0.82.

In the scatter plots, Cluster 1 animals (circles) show a higher spread
in V1V2 responses, particularly for `gp70-700010058 V1V2_auc56`,
compared to Cluster 2 animals (triangles), which appear more tightly
clustered around moderate values. Both clusters show overlap in the
distribution of `1012_11.TC21D11gp120.avi_auc56`, but slight elevation
in Cluster 1 may contribute to its separation. These patterns suggest
that although the selected biomarkers are common, cluster-specific
shifts in magnitude across AUC week 56 responses provide discriminative
signal, reinforcing the utility of exposure-specific markers in
revealing subtle heterogeneity.

### UMAP intensity plot with clusters

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-45-1.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-45-2.png"  style="display: block; margin: auto;" /><img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-45-3.png"  style="display: block; margin: auto;" />

**Cluster 1** (circle) consistently exhibits the **highest intensity**
(lighter shades) across all three markers. This suggests that Cluster 1
comprises individuals with **stronger antibody responses** at peak
immunity. **Cluster 2** (triangle) shows **lower overall intensity**,
marked by darker shades across all markers. While a few individuals have
mid-range AUC values, the cluster tends to lie in the **lower range of
immune activity** for these markers, suggesting a weaker response
profile.

# Session Info

    ## R version 4.5.1 (2025-06-13)
    ## Platform: aarch64-apple-darwin20
    ## Running under: macOS Sonoma 14.3
    ## 
    ## Matrix products: default
    ## BLAS:   /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRblas.0.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.5-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: America/New_York
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] grid      stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] factoextra_1.0.7      FactoMineR_2.11       uwot_0.2.3           
    ##  [4] nnet_7.3-20           circlize_0.4.16       ComplexHeatmap_2.24.0
    ##  [7] glmnet_4.1-9          Matrix_1.7-3          caret_7.0-1          
    ## [10] lattice_0.22-7        GeMLR_0.2.0           pROC_1.18.5          
    ## [13] kableExtra_1.4.0      reshape2_1.4.4        umap_0.2.10.0        
    ## [16] ggfortify_0.4.17      knitr_1.50            lubridate_1.9.4      
    ## [19] forcats_1.0.0         stringr_1.5.1         dplyr_1.1.4          
    ## [22] purrr_1.0.4           readr_2.1.5           tidyr_1.3.1          
    ## [25] tibble_3.3.0          ggplot2_3.5.2         tidyverse_2.0.0      
    ## [28] readxl_1.4.5         
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] gridExtra_2.3        rlang_1.1.6          magrittr_2.0.3      
    ##  [4] clue_0.3-66          GetoptLong_1.0.5     matrixStats_1.5.0   
    ##  [7] compiler_4.5.1       png_0.1-8            systemfonts_1.2.3   
    ## [10] vctrs_0.6.5          pkgconfig_2.0.3      shape_1.4.6.1       
    ## [13] crayon_1.5.3         fastmap_1.2.0        labeling_0.4.3      
    ## [16] rmarkdown_2.29       prodlim_2025.04.28   tzdb_0.5.0          
    ## [19] xfun_0.52            flashClust_1.01-2    jsonlite_2.0.0      
    ## [22] recipes_1.3.1        cluster_2.1.8.1      parallel_4.5.1      
    ## [25] R6_2.6.1             stringi_1.8.7        RColorBrewer_1.1-3  
    ## [28] reticulate_1.42.0    parallelly_1.45.0    rpart_4.1.24        
    ## [31] estimability_1.5.1   cellranger_1.1.0     Rcpp_1.0.14         
    ## [34] iterators_1.0.14     future.apply_1.20.0  FNN_1.1.4.1         
    ## [37] IRanges_2.42.0       splines_4.5.1        timechange_0.3.0    
    ## [40] tidyselect_1.2.1     rstudioapi_0.17.1    yaml_2.3.10         
    ## [43] timeDate_4041.110    doParallel_1.0.17    codetools_0.2-20    
    ## [46] listenv_0.9.1        plyr_1.8.9           withr_3.0.2         
    ## [49] askpass_1.2.1        evaluate_1.0.4       future_1.58.0       
    ## [52] survival_3.8-3       xml2_1.3.8           pillar_1.10.2       
    ## [55] DT_0.33              foreach_1.5.2        stats4_4.5.1        
    ## [58] generics_0.1.4       S4Vectors_0.46.0     hms_1.1.3           
    ## [61] scales_1.4.0         xtable_1.8-4         globals_0.18.0      
    ## [64] leaps_3.2            class_7.3-23         glue_1.8.0          
    ## [67] scatterplot3d_0.3-44 emmeans_1.11.2       tools_4.5.1         
    ## [70] data.table_1.17.6    RSpectra_0.16-2      ModelMetrics_1.2.2.2
    ## [73] gower_1.0.2          mvtnorm_1.3-3        ipred_0.9-15        
    ## [76] colorspace_2.1-1     nlme_3.1-168         cli_3.6.5           
    ## [79] textshaping_1.0.1    viridisLite_0.4.2    svglite_2.2.1       
    ## [82] lava_1.8.1           gtable_0.3.6         digest_0.6.37       
    ## [85] BiocGenerics_0.54.0  ggrepel_0.9.6        htmlwidgets_1.6.4   
    ## [88] rjson_0.2.23         farver_2.1.2         htmltools_0.5.8.1   
    ## [91] lifecycle_1.0.4      multcompView_0.1-10  hardhat_1.4.1       
    ## [94] GlobalOptions_0.1.2  openssl_2.3.3        MASS_7.3-65
