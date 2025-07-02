Aim 2 - Fitting GeM-LR Model
================
Swarna Chowdhury
2025-07-02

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

### Week 56 AUC

    ## Week 56 Results:

    ## $beta
    ##            Cluster 1   Cluster 2         LR
    ## Intercept  1.4147161  1.41066463  8.1343127
    ## V3         0.5815595  0.00000000  0.0000000
    ## V4         0.0000000  0.00000000  0.0000000
    ## V5        -0.9289868 -0.22150392 -0.6249650
    ## V6         0.0000000  0.00000000 -0.1167877
    ## V7         0.0000000  0.00000000  0.0000000
    ## V8         0.0000000 -0.23745969  0.0000000
    ## V9        -0.4329717  0.04297175  0.0000000
    ## V10        0.0000000  0.29953234  0.0000000
    ## V11       -1.0631528 -0.42364490 -1.1913453
    ## V12        0.0000000  0.00000000  0.0000000
    ## V13        0.0000000  0.00000000  0.0000000
    ## V14        0.7792890 -0.41134311  0.0000000
    ## Indi      -0.9332998 -1.24968365 -1.0448997
    ## 
    ## $clusterid
    ##  [1] 2 2 2 2 2 2 2 2 2 2 2 1 1 2 2 2 1 1 2 1 1 1 1 1 2 1 2 2 2 2 2 2 2 2 1 2 2 1
    ## [39] 2 1 2 1 1 1 1 1 1 2 2 2 1 2 2 2 2 2 1 2 2 1
    ## 
    ## $a2
    ## [1] 0.3788687 0.6211313
    ## 
    ## $mu2
    ##            [,1]       [,2]
    ##  [1,] 0.4860980 -0.2965030
    ##  [2,] 0.7246347 -0.4420022
    ##  [3,] 0.5600049 -0.3415837
    ##  [4,] 0.6775875 -0.4133050
    ##  [5,] 0.6415242 -0.3913076
    ##  [6,] 0.8339177 -0.5086610
    ##  [7,] 0.6378784 -0.3890838
    ##  [8,] 0.8658389 -0.5281318
    ##  [9,] 0.7727569 -0.4713550
    ## [10,] 0.7951335 -0.4850040
    ## [11,] 0.6711734 -0.4093926
    ## [12,] 0.6512312 -0.3972285
    ## 
    ## $sigma2
    ## , , 1
    ## 
    ##               [,1]         [,2]          [,3]          [,4]        [,5]
    ##  [1,]  0.643743679  0.011444575 -0.0075594108  0.0074722941 0.011390497
    ##  [2,]  0.011444575  0.177965031 -0.0026762380  0.0195416812 0.003763580
    ##  [3,] -0.007559411 -0.002676238  0.7237465992 -0.0008486003 0.041289701
    ##  [4,]  0.007472294  0.019541681 -0.0008486003  0.2903788571 0.006094553
    ##  [5,]  0.011390497  0.003763580  0.0412897012  0.0060945526 0.326480882
    ##  [6,]  0.025408020  0.018808574 -0.0016855966  0.0221587749 0.006692521
    ##  [7,]  0.008155257  0.015546680  0.0008991094  0.0160630782 0.003721928
    ##  [8,]  0.024143272  0.005250636  0.0097358237  0.0088912737 0.014268505
    ##  [9,]  0.007210660  0.001753633  0.0046416743  0.0011631379 0.005250466
    ## [10,]  0.010911188  0.003412430  0.0108904982  0.0028205761 0.011586910
    ## [11,]  0.002547780  0.004706505  0.0009938022  0.0055755849 0.003089250
    ## [12,]  0.015179690  0.004952530  0.0014810430  0.0033632829 0.005357703
    ##                [,6]         [,7]          [,8]          [,9]         [,10]
    ##  [1,]  0.0254080196 0.0081552568  0.0241432722  0.0072106603  0.0109111882
    ##  [2,]  0.0188085740 0.0155466795  0.0052506364  0.0017536328  0.0034124298
    ##  [3,] -0.0016855966 0.0008991094  0.0097358237  0.0046416743  0.0108904982
    ##  [4,]  0.0221587749 0.0160630782  0.0088912737  0.0011631379  0.0028205761
    ##  [5,]  0.0066925206 0.0037219280  0.0142685049  0.0052504660  0.0115869097
    ##  [6,]  0.4670136736 0.0156548612  0.0096892153 -0.0055398589  0.0006766593
    ##  [7,]  0.0156548612 0.1936401423  0.0021565629  0.0049614019  0.0052187900
    ##  [8,]  0.0096892153 0.0021565629  0.3185325355 -0.0003949645 -0.0042602593
    ##  [9,] -0.0055398589 0.0049614019 -0.0003949645  0.1509649833  0.0207485820
    ## [10,]  0.0006766593 0.0052187900 -0.0042602593  0.0207485820  0.4543465140
    ## [11,]  0.0012348860 0.0050321572  0.0019201704  0.0066196468  0.0068719102
    ## [12,]  0.0061617500 0.0057328106  0.0011121630  0.0119202462  0.0227489668
    ##              [,11]       [,12]
    ##  [1,] 0.0025477800 0.015179690
    ##  [2,] 0.0047065054 0.004952530
    ##  [3,] 0.0009938022 0.001481043
    ##  [4,] 0.0055755849 0.003363283
    ##  [5,] 0.0030892504 0.005357703
    ##  [6,] 0.0012348860 0.006161750
    ##  [7,] 0.0050321572 0.005732811
    ##  [8,] 0.0019201704 0.001112163
    ##  [9,] 0.0066196468 0.011920246
    ## [10,] 0.0068719102 0.022748967
    ## [11,] 0.0718691107 0.005556620
    ## [12,] 0.0055566201 0.217187830
    ## 
    ## , , 2
    ## 
    ##                [,1]        [,2]         [,3]          [,4]         [,5]
    ##  [1,]  0.9584277649  0.01869762  0.030342679  0.0285080523  0.058544423
    ##  [2,]  0.0186976232  0.95892415  0.020741895  0.0566588596  0.032241980
    ##  [3,]  0.0303426792  0.02074189  0.833704330  0.0081335487  0.045791794
    ##  [4,]  0.0285080523  0.05665886  0.008133549  0.9551403450  0.017969984
    ##  [5,]  0.0585444230  0.03224198  0.045791794  0.0179699838  0.979835686
    ##  [6,] -0.0139108658  0.02616159  0.002689360  0.0257886655 -0.009059318
    ##  [7,]  0.0504172170  0.02663619  0.033643993 -0.0146931481  0.061946448
    ##  [8,]  0.0040093777 -0.01685830  0.007444942 -0.0054303460  0.009597381
    ##  [9,] -0.0184247517 -0.01102281 -0.009632159 -0.0033878103 -0.010689131
    ## [10,]  0.0166509539 -0.01669727  0.026023281 -0.0008963913  0.027926666
    ## [11,] -0.0017754336 -0.02800875  0.004534165 -0.0073343715  0.001806291
    ## [12,]  0.0003126596 -0.01022556  0.003460668  0.0111707076  0.006830888
    ##               [,6]          [,7]         [,8]         [,9]         [,10]
    ##  [1,] -0.013910866  5.041722e-02  0.004009378 -0.018424752  1.665095e-02
    ##  [2,]  0.026161588  2.663619e-02 -0.016858296 -0.011022815 -1.669727e-02
    ##  [3,]  0.002689360  3.364399e-02  0.007444942 -0.009632159  2.602328e-02
    ##  [4,]  0.025788665 -1.469315e-02 -0.005430346 -0.003387810 -8.963913e-04
    ##  [5,] -0.009059318  6.194645e-02  0.009597381 -0.010689131  2.792667e-02
    ##  [6,]  0.615353001 -9.484766e-03  0.022054335 -0.009944446  5.996731e-03
    ##  [7,] -0.009484766  1.065445e+00 -0.006925776 -0.024797834 -5.640546e-05
    ##  [8,]  0.022054335 -6.925776e-03  0.652638589 -0.018979503  3.075181e-02
    ##  [9,] -0.009944446 -2.479783e-02 -0.018979503  0.904630911  1.884435e-02
    ## [10,]  0.005996731 -5.640546e-05  0.030751806  0.018844353  6.851252e-01
    ## [11,]  0.017425151 -1.246246e-02  0.047174641  0.019542557  5.146143e-02
    ## [12,]  0.001898951 -2.194768e-02  0.006243828  0.069626742  4.370243e-02
    ##              [,11]         [,12]
    ##  [1,] -0.001775434  0.0003126596
    ##  [2,] -0.028008750 -0.0102255631
    ##  [3,]  0.004534165  0.0034606676
    ##  [4,] -0.007334371  0.0111707076
    ##  [5,]  0.001806291  0.0068308876
    ##  [6,]  0.017425151  0.0018989514
    ##  [7,] -0.012462464 -0.0219476756
    ##  [8,]  0.047174641  0.0062438276
    ##  [9,]  0.019542557  0.0696267418
    ## [10,]  0.051461429  0.0437024264
    ## [11,]  1.096919364  0.0281056570
    ## [12,]  0.028105657  1.0341775519

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-1-1.png"  style="display: block; margin: auto;" />

### Week 72 AUC

    ## Week 72 Results:

    ## $beta
    ##            Cluster 1  Cluster 2   Cluster 3         LR
    ## Intercept  1.6630031  2.8221991  1.28770506  1.4335601
    ## V3         0.0000000  0.0000000  0.00000000  0.0000000
    ## V4         0.0000000  0.0000000 -0.03120590  0.0000000
    ## V5        -0.3863930  0.0000000  0.00000000 -0.2143411
    ## V6         0.0000000  0.0000000  0.00000000  0.0000000
    ## V7        -0.4357935  0.0000000  0.00000000  0.0000000
    ## V8         0.0000000 -0.4521968 -0.06457803  0.0000000
    ## V9         0.0000000 -0.9310178  0.11679980  0.0000000
    ## V10        0.0000000  0.0000000  0.19521002  0.0000000
    ## V11        0.0000000 -1.6605460  0.06192386  0.0000000
    ## V12        0.0000000  0.0000000  0.00000000  0.0000000
    ## V13       -0.3787271  0.9023049  0.00000000  0.0000000
    ## V14        0.0000000  0.0000000  0.44668665  0.0000000
    ## Indi      -2.5712519 -1.0259291  0.00000000 -0.9043939
    ## 
    ## $clusterid
    ##  [1] 1 3 1 3 3 1 3 3 1 3 1 2 1 1 1 3 1 2 3 2 1 2 2 1 1 2 2 3 3 1 1 3 1 1 2 1 1 1
    ## [39] 3 3 1 3 2 2 3 2 1 1 3 3 1 3 1 3 3 1 3 3 3 1
    ## 
    ## $a2
    ## [1] 0.4277650 0.1862177 0.3860173
    ## 
    ## $mu2
    ##               [,1]      [,2]       [,3]
    ##  [1,]  0.608454528 0.5958930 -0.9617221
    ##  [2,]  0.270274093 0.7435010 -0.6581747
    ##  [3,]  0.368921945 0.8720393 -0.8294992
    ##  [4,]  0.323501099 0.8930424 -0.7892981
    ##  [5,]  0.438234170 0.6658069 -0.8068194
    ##  [6,]  0.347414496 0.7867895 -0.7645406
    ##  [7,] -0.034714963 0.8738909 -0.3831022
    ##  [8,] -0.139774032 0.8582895 -0.2591548
    ##  [9,] -0.158826827 0.9123882 -0.2641390
    ## [10,] -0.281524556 1.4733170 -0.3987678
    ## [11,]  0.002345924 1.0323610 -0.5006184
    ## [12,] -0.148157556 1.4122243 -0.5170869
    ## 
    ## $sigma2
    ## , , 1
    ## 
    ##               [,1]          [,2]         [,3]         [,4]         [,5]
    ##  [1,]  0.507045221 -0.0056418539  0.001986901  0.029001355  0.020083919
    ##  [2,] -0.005641854  0.3677946785  0.015327790  0.007466995  0.014974317
    ##  [3,]  0.001986901  0.0153277900  0.506347829  0.016168968  0.017449962
    ##  [4,]  0.029001355  0.0074669946  0.016168968  0.578621642  0.027215684
    ##  [5,]  0.020083919  0.0149743166  0.017449962  0.027215684  0.378840923
    ##  [6,] -0.007467008 -0.0043124092  0.014472937  0.003943288 -0.001881869
    ##  [7,] -0.019562850  0.0204318971  0.017796355  0.001565738  0.006779771
    ##  [8,] -0.014065773 -0.0039723586  0.003479153  0.001697828 -0.001869109
    ##  [9,] -0.020703291  0.0018640569  0.023947058 -0.011382199 -0.011039540
    ## [10,] -0.005098653  0.0004060069 -0.008113597 -0.005527396 -0.003115637
    ## [11,]  0.003327196  0.0011723727  0.001645813  0.003894973  0.003487537
    ## [12,] -0.006002610 -0.0005067612 -0.006717258 -0.004421187  0.001934482
    ##               [,6]          [,7]         [,8]         [,9]         [,10]
    ##  [1,] -0.007467008 -0.0195628496 -0.014065773 -0.020703291 -0.0050986527
    ##  [2,] -0.004312409  0.0204318971 -0.003972359  0.001864057  0.0004060069
    ##  [3,]  0.014472937  0.0177963546  0.003479153  0.023947058 -0.0081135969
    ##  [4,]  0.003943288  0.0015657377  0.001697828 -0.011382199 -0.0055273963
    ##  [5,] -0.001881869  0.0067797714 -0.001869109 -0.011039540 -0.0031156374
    ##  [6,]  0.393101292  0.0124371140  0.023230505  0.030050267 -0.0043112172
    ##  [7,]  0.012437114  0.8466864196  0.029770094  0.040899635 -0.0045016643
    ##  [8,]  0.023230505  0.0297700939  0.646622419  0.040657280 -0.0054792770
    ##  [9,]  0.030050267  0.0408996347  0.040657280  0.769529720 -0.0042959400
    ## [10,] -0.004311217 -0.0045016643 -0.005479277 -0.004295940  0.2501378180
    ## [11,] -0.004543885 -0.0001771293 -0.012065290 -0.009691461  0.0130024878
    ## [12,] -0.009422012  0.0095422314 -0.014273859 -0.013292574  0.0086596522
    ##               [,11]         [,12]
    ##  [1,]  0.0033271962 -0.0060026103
    ##  [2,]  0.0011723727 -0.0005067612
    ##  [3,]  0.0016458128 -0.0067172580
    ##  [4,]  0.0038949727 -0.0044211865
    ##  [5,]  0.0034875372  0.0019344824
    ##  [6,] -0.0045438854 -0.0094220124
    ##  [7,] -0.0001771293  0.0095422314
    ##  [8,] -0.0120652904 -0.0142738586
    ##  [9,] -0.0096914613 -0.0132925736
    ## [10,]  0.0130024878  0.0086596522
    ## [11,]  0.3525124824  0.0121187283
    ## [12,]  0.0121187283  0.2651044700
    ## 
    ## , , 2
    ## 
    ##                [,1]         [,2]          [,3]          [,4]         [,5]
    ##  [1,]  0.3228082251 -0.013074087  0.0180252276  0.0047984492 -0.006693843
    ##  [2,] -0.0130740867  0.428631907  0.0040274009  0.0144102767 -0.006238397
    ##  [3,]  0.0180252276  0.004027401  0.2332209045  0.0136829863 -0.007112523
    ##  [4,]  0.0047984492  0.014410277  0.0136829863  0.1792385473 -0.017745058
    ##  [5,] -0.0066938430 -0.006238397 -0.0071125226 -0.0177450577  0.382049146
    ##  [6,] -0.0097003373 -0.005554197 -0.0062477402 -0.0130227493  0.032201249
    ##  [7,]  0.0240279487  0.025238061  0.0226682684  0.0297934797 -0.038643505
    ##  [8,]  0.0112923945  0.031821343  0.0260123606  0.0436866885 -0.071370438
    ##  [9,] -0.0021555843  0.002772116 -0.0002986791 -0.0032818625  0.004624372
    ## [10,] -0.0075229941  0.005821009 -0.0020495273 -0.0019033178  0.008786194
    ## [11,]  0.0019659959  0.003921230 -0.0028810045 -0.0089633628  0.022046067
    ## [12,] -0.0002709312  0.013339166 -0.0001661926 -0.0008457743  0.014112156
    ##               [,6]         [,7]          [,8]          [,9]        [,10]
    ##  [1,] -0.009700337  0.024027949  0.0112923945 -0.0021555843 -0.007522994
    ##  [2,] -0.005554197  0.025238061  0.0318213430  0.0027721158  0.005821009
    ##  [3,] -0.006247740  0.022668268  0.0260123606 -0.0002986791 -0.002049527
    ##  [4,] -0.013022749  0.029793480  0.0436866885 -0.0032818625 -0.001903318
    ##  [5,]  0.032201249 -0.038643505 -0.0713704381  0.0046243719  0.008786194
    ##  [6,]  0.368894230 -0.029468440 -0.0598243236  0.0060305014  0.006729217
    ##  [7,] -0.029468440  0.904815366  0.0934535591 -0.0010661441 -0.016547197
    ##  [8,] -0.059824324  0.093453559  1.6587977695 -0.0008772154 -0.017665402
    ##  [9,]  0.006030501 -0.001066144 -0.0008772154  0.0938417077  0.007006768
    ## [10,]  0.006729217 -0.016547197 -0.0176654019  0.0070067685  0.410572718
    ## [11,]  0.017272959 -0.008163320 -0.0445026641  0.0059326558  0.018345776
    ## [12,]  0.011138737  0.004504241 -0.0277426186  0.0057331214  0.034740160
    ##              [,11]         [,12]
    ##  [1,]  0.001965996 -0.0002709312
    ##  [2,]  0.003921230  0.0133391662
    ##  [3,] -0.002881005 -0.0001661926
    ##  [4,] -0.008963363 -0.0008457743
    ##  [5,]  0.022046067  0.0141121561
    ##  [6,]  0.017272959  0.0111387367
    ##  [7,] -0.008163320  0.0045042407
    ##  [8,] -0.044502664 -0.0277426186
    ##  [9,]  0.005932656  0.0057331214
    ## [10,]  0.018345776  0.0347401604
    ## [11,]  0.342441738  0.0371394476
    ## [12,]  0.037139448  0.5446034749
    ## 
    ## , , 3
    ## 
    ##               [,1]         [,2]         [,3]         [,4]         [,5]
    ##  [1,]  0.323311617  0.013339321  0.024009845  0.011590899  0.030150717
    ##  [2,]  0.013339321  1.152220557  0.012994951  0.025986905  0.051864454
    ##  [3,]  0.024009845  0.012994951  0.668024808  0.029516397  0.042424804
    ##  [4,]  0.011590899  0.025986905  0.029516397  0.696021320  0.042166018
    ##  [5,]  0.030150717  0.051864454  0.042424804  0.042166018  0.865638017
    ##  [6,]  0.022614581  0.045621944  0.041948386  0.039791306  0.045757089
    ##  [7,]  0.005436740  0.019676544  0.002311538 -0.010124984 -0.001541370
    ##  [8,]  0.006189732  0.010177464  0.011211523 -0.011723341 -0.006901569
    ##  [9,] -0.012905776 -0.033631704 -0.013107735 -0.004208546 -0.034521535
    ## [10,] -0.006726810 -0.002850949  0.010318289  0.008385441 -0.029324293
    ## [11,] -0.023665616 -0.016577292 -0.009966037 -0.011971800 -0.051243942
    ## [12,] -0.002649453  0.010476984  0.007270247  0.020698602 -0.022220488
    ##               [,6]         [,7]         [,8]         [,9]        [,10]
    ##  [1,]  0.022614581  0.005436740  0.006189732 -0.012905776 -0.006726810
    ##  [2,]  0.045621944  0.019676544  0.010177464 -0.033631704 -0.002850949
    ##  [3,]  0.041948386  0.002311538  0.011211523 -0.013107735  0.010318289
    ##  [4,]  0.039791306 -0.010124984 -0.011723341 -0.004208546  0.008385441
    ##  [5,]  0.045757089 -0.001541370 -0.006901569 -0.034521535 -0.029324293
    ##  [6,]  0.916908018  0.012066875  0.020435678 -0.012938237  0.019208389
    ##  [7,]  0.012066875  0.656126000  0.039054506 -0.003697574  0.014074870
    ##  [8,]  0.020435678  0.039054506  0.586428699 -0.022684627  0.025679479
    ##  [9,] -0.012938237 -0.003697574 -0.022684627  1.150052414  0.012233115
    ## [10,]  0.019208389  0.014074870  0.025679479  0.012233115  0.778140413
    ## [11,] -0.004705854  0.008768628  0.031923148  0.023947389  0.067076352
    ## [12,]  0.022641517  0.010714556  0.019426611  0.028875099  0.065434408
    ##              [,11]        [,12]
    ##  [1,] -0.023665616 -0.002649453
    ##  [2,] -0.016577292  0.010476984
    ##  [3,] -0.009966037  0.007270247
    ##  [4,] -0.011971800  0.020698602
    ##  [5,] -0.051243942 -0.022220488
    ##  [6,] -0.004705854  0.022641517
    ##  [7,]  0.008768628  0.010714556
    ##  [8,]  0.031923148  0.019426611
    ##  [9,]  0.023947389  0.028875099
    ## [10,]  0.067076352  0.065434408
    ## [11,]  1.226788427  0.066096439
    ## [12,]  0.066096439  0.737079050

<img src="fitting_GeMLR_files/figure-gfm/unnamed-chunk-2-1.png"  style="display: block; margin: auto;" />
