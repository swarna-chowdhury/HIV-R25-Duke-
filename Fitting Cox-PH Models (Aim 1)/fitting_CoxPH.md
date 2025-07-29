Aim 1 - Fitting Cox-PH Models
================
Swarna Chowdhury
2025-07-29

# Introduction

## Study Objective:

To evaluate whether individual IgG antibody responses are associated
with time to SHIV infection.

## Analysis Approach:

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

First, we read in the original data and the imputed data (imputation of
missing log10(AUC) and log10(fold change)).

### Survival plot (K-M plot) on the data matches the Barouch et al. paper

<img src="fitting_CoxPH_files/figure-gfm/survplot-1.png" width="80%"  style="display: block; margin: auto;" />

Next, we merge the phenotype data (df_nhp), and immunological data
(df_imputed).

### Visualizing data with boxplots

Here, we visualize the distribution of biomarkers (log AUC at week 56,
log AUC at week 72, log fold rise and log fold decline) by regimens
through boxplots.

#### Week 56 biomarkers (log10 AUC values) by regimen

<img src="fitting_CoxPH_files/figure-gfm/display_p1-1.png" width="200%"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/display_p1-2.png" width="200%"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/display_p1-3.png" width="200%"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/display_p1-4.png" width="200%"  style="display: block; margin: auto;" />

#### Week 72 biomarkers (log10 AUC values) by regimen

<img src="fitting_CoxPH_files/figure-gfm/display_p2-1.png" width="200%"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/display_p2-2.png" width="200%"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/display_p2-3.png" width="200%"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/display_p2-4.png" width="200%"  style="display: block; margin: auto;" />

#### Biomarkers (log10 fold rise values) by regimen

<img src="fitting_CoxPH_files/figure-gfm/display_p3-1.png" width="200%"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/display_p3-2.png" width="200%"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/display_p3-3.png" width="200%"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/display_p3-4.png" width="200%"  style="display: block; margin: auto;" />

#### Biomarkers (log10 fold decline values) by regimen

<img src="fitting_CoxPH_files/figure-gfm/display_p4-1.png" width="200%"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/display_p4-2.png" width="200%"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/display_p4-3.png" width="200%"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/display_p4-4.png" width="200%"  style="display: block; margin: auto;" />

## Fitting Cox-PH Models

### Table 1: Cox-PH Results for log10 AUC at week 56 (peak immunity)

<table style="caption-side: top; font-size:18px; font-size: 12px; width: auto !important; margin-left: auto; margin-right: auto;border-bottom: 0;" class="table table-striped table-hover">

<caption style="font-size: initial !important;">

Table: Cox-PH Results for log_AUC_wk56
</caption>

<thead>

<tr>

<th style="text-align:center;">

biomarker
</th>

<th style="text-align:center;">

log(HR)
</th>

<th style="text-align:center;">

CI
</th>

<th style="text-align:center;">

pvalue
</th>

<th style="text-align:center;">

p_adjusted
</th>

<th style="text-align:center;">

significant
</th>

<th style="text-align:center;">

ph_test
</th>

<th style="text-align:center;">

coxph_asssumption
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:center;">

gp70-9004SS_A3_4 V1V2
</td>

<td style="text-align:center;">

-0.394
</td>

<td style="text-align:center;width: 150px; ">

-0.830, 0.043
</td>

<td style="text-align:center;">

0.077
</td>

<td style="text-align:center;">

0.310
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.384
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-62357.14 V1V2
</td>

<td style="text-align:center;">

-0.282
</td>

<td style="text-align:center;width: 150px; ">

-0.596, 0.032
</td>

<td style="text-align:center;">

0.078
</td>

<td style="text-align:center;">

0.292
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.767
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1012_11.TC21D11gp120.avi
</td>

<td style="text-align:center;">

1.591
</td>

<td style="text-align:center;width: 150px; ">

-0.450, 3.632
</td>

<td style="text-align:center;">

0.126
</td>

<td style="text-align:center;">

0.342
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.646
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

14281FD6
</td>

<td style="text-align:center;">

-0.437
</td>

<td style="text-align:center;width: 150px; ">

-1.050, 0.175
</td>

<td style="text-align:center;">

0.162
</td>

<td style="text-align:center;">

0.636
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.634
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1428_D11gp120.avi/293F
</td>

<td style="text-align:center;">

0.941
</td>

<td style="text-align:center;width: 150px; ">

-0.406, 2.289
</td>

<td style="text-align:center;">

0.171
</td>

<td style="text-align:center;">

0.418
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.876
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-700010058 V1V2
</td>

<td style="text-align:center;">

-0.296
</td>

<td style="text-align:center;width: 150px; ">

-0.743, 0.151
</td>

<td style="text-align:center;">

0.195
</td>

<td style="text-align:center;">

0.389
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.212
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-001428.2.42 V1V2
</td>

<td style="text-align:center;">

-0.341
</td>

<td style="text-align:center;width: 150px; ">

-0.866, 0.184
</td>

<td style="text-align:center;">

0.203
</td>

<td style="text-align:center;">

0.720
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.142
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70_B.CaseA_V1_V2
</td>

<td style="text-align:center;">

-0.319
</td>

<td style="text-align:center;width: 150px; ">

-0.867, 0.228
</td>

<td style="text-align:center;">

0.253
</td>

<td style="text-align:center;">

0.772
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.334
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-Ce1086_B2 V1V2
</td>

<td style="text-align:center;">

-0.230
</td>

<td style="text-align:center;width: 150px; ">

-0.640, 0.180
</td>

<td style="text-align:center;">

0.271
</td>

<td style="text-align:center;">

0.542
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.386
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

SHIV-SF162P3 gp70 V1V2
</td>

<td style="text-align:center;">

0.218
</td>

<td style="text-align:center;width: 150px; ">

-0.180, 0.615
</td>

<td style="text-align:center;">

0.283
</td>

<td style="text-align:center;">

0.387
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.946
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1086C gp140C_avi
</td>

<td style="text-align:center;">

1.524
</td>

<td style="text-align:center;width: 150px; ">

-1.424, 4.473
</td>

<td style="text-align:center;">

0.311
</td>

<td style="text-align:center;">

0.652
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.937
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

SF162.LS.D11gp120C.avi/293F
</td>

<td style="text-align:center;">

0.941
</td>

<td style="text-align:center;width: 150px; ">

-1.159, 3.041
</td>

<td style="text-align:center;">

0.380
</td>

<td style="text-align:center;">

0.760
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.822
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-A244/PP V1V2
</td>

<td style="text-align:center;">

-0.185
</td>

<td style="text-align:center;width: 150px; ">

-0.606, 0.237
</td>

<td style="text-align:center;">

0.391
</td>

<td style="text-align:center;">

0.391
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.550
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

AE.A244 V1V2 Tags/293F
</td>

<td style="text-align:center;">

-0.161
</td>

<td style="text-align:center;width: 150px; ">

-0.605, 0.282
</td>

<td style="text-align:center;">

0.476
</td>

<td style="text-align:center;">

0.635
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.299
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1428_gp140C.avi/293F
</td>

<td style="text-align:center;">

0.643
</td>

<td style="text-align:center;width: 150px; ">

-1.367, 2.654
</td>

<td style="text-align:center;">

0.531
</td>

<td style="text-align:center;">

0.815
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.797
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

Con 6 gp120/B
</td>

<td style="text-align:center;">

0.552
</td>

<td style="text-align:center;width: 150px; ">

-1.203, 2.307
</td>

<td style="text-align:center;">

0.537
</td>

<td style="text-align:center;">

0.987
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.783
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-BF1266_431a_V1V2
</td>

<td style="text-align:center;">

-0.121
</td>

<td style="text-align:center;width: 150px; ">

-0.515, 0.272
</td>

<td style="text-align:center;">

0.546
</td>

<td style="text-align:center;">

0.804
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.523
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp140 C97ZA fibritin
</td>

<td style="text-align:center;">

0.662
</td>

<td style="text-align:center;width: 150px; ">

-1.654, 2.978
</td>

<td style="text-align:center;">

0.575
</td>

<td style="text-align:center;">

0.888
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.961
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

C.1086C_V1_V2 Tags
</td>

<td style="text-align:center;">

-0.109
</td>

<td style="text-align:center;width: 150px; ">

-0.540, 0.322
</td>

<td style="text-align:center;">

0.621
</td>

<td style="text-align:center;">

0.827
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.735
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1012_gp140C.avi/293F
</td>

<td style="text-align:center;">

0.793
</td>

<td style="text-align:center;width: 150px; ">

-2.382, 3.968
</td>

<td style="text-align:center;">

0.625
</td>

<td style="text-align:center;">

0.775
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.797
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp140 Mos1 fibritin
</td>

<td style="text-align:center;">

0.874
</td>

<td style="text-align:center;width: 150px; ">

-2.824, 4.572
</td>

<td style="text-align:center;">

0.643
</td>

<td style="text-align:center;">

0.677
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.919
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-RHPA4259.7 V1V2
</td>

<td style="text-align:center;">

-0.079
</td>

<td style="text-align:center;width: 150px; ">

-0.447, 0.289
</td>

<td style="text-align:center;">

0.674
</td>

<td style="text-align:center;">

0.674
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.443
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

A2441FD6
</td>

<td style="text-align:center;">

-0.111
</td>

<td style="text-align:center;width: 150px; ">

-0.678, 0.456
</td>

<td style="text-align:center;">

0.700
</td>

<td style="text-align:center;">

0.700
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.568
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-1394C9G1 V1V2
</td>

<td style="text-align:center;">

0.043
</td>

<td style="text-align:center;width: 150px; ">

-0.259, 0.344
</td>

<td style="text-align:center;">

0.781
</td>

<td style="text-align:center;">

0.781
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.516
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-1012.11.TC21.3257 V1V2
</td>

<td style="text-align:center;">

-0.059
</td>

<td style="text-align:center;width: 150px; ">

-0.501, 0.383
</td>

<td style="text-align:center;">

0.795
</td>

<td style="text-align:center;">

0.870
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.476
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

SHIVSF162P3.5gp140opt_avi/293F
</td>

<td style="text-align:center;">

-0.298
</td>

<td style="text-align:center;width: 150px; ">

-3.272, 2.676
</td>

<td style="text-align:center;">

0.844
</td>

<td style="text-align:center;">

0.952
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.745
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

Con S gp140 CFI
</td>

<td style="text-align:center;">

0.370
</td>

<td style="text-align:center;width: 150px; ">

-3.493, 4.233
</td>

<td style="text-align:center;">

0.851
</td>

<td style="text-align:center;">

0.851
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.822
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

BF1266_gp140C.avi/293F
</td>

<td style="text-align:center;">

0.146
</td>

<td style="text-align:center;width: 150px; ">

-2.394, 2.687
</td>

<td style="text-align:center;">

0.910
</td>

<td style="text-align:center;">

0.915
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.891
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1086C_D7gp120.avi/293F
</td>

<td style="text-align:center;">

0.081
</td>

<td style="text-align:center;width: 150px; ">

-2.246, 2.409
</td>

<td style="text-align:center;">

0.945
</td>

<td style="text-align:center;">

0.945
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.477
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1394C9_G1.D11gp120.avi
</td>

<td style="text-align:center;">

-0.056
</td>

<td style="text-align:center;width: 150px; ">

-1.880, 1.768
</td>

<td style="text-align:center;">

0.952
</td>

<td style="text-align:center;">

0.952
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.374
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp41
</td>

<td style="text-align:center;">

0.047
</td>

<td style="text-align:center;width: 150px; ">

-1.582, 1.676
</td>

<td style="text-align:center;">

0.955
</td>

<td style="text-align:center;">

0.955
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.599
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

SF162.LS.gp140C
</td>

<td style="text-align:center;">

0.057
</td>

<td style="text-align:center;width: 150px; ">

-3.448, 3.561
</td>

<td style="text-align:center;">

0.975
</td>

<td style="text-align:center;">

0.995
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.589
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

9004S.gp140C.avi
</td>

<td style="text-align:center;">

-0.010
</td>

<td style="text-align:center;width: 150px; ">

-1.552, 1.533
</td>

<td style="text-align:center;">

0.990
</td>

<td style="text-align:center;">

0.990
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.689
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1394C9_gp140C.avi/293F
</td>

<td style="text-align:center;">

-0.010
</td>

<td style="text-align:center;width: 150px; ">

-2.289, 2.268
</td>

<td style="text-align:center;">

0.993
</td>

<td style="text-align:center;">

0.993
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.581
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

</tbody>

<tfoot>

<tr>

<td style="padding: 0; " colspan="100%">

<span style="font-style: italic;">Note: </span> <sup></sup> Results from
Cox-PH models adjusted for Regimen. <sup></sup> PH test p-value should
be \> 0.05; significant indicates FDR \< 0.2.
</td>

</tr>

</tfoot>

</table>

<div style="margin-bottom: 20px;">

</div>

### Table 2: Cox-PH Results for log10 AUC at week 72 (pre-challenge)

<table style="caption-side: top; font-size:18px; font-size: 12px; width: auto !important; margin-left: auto; margin-right: auto;border-bottom: 0;" class="table table-striped table-hover">

<caption style="font-size: initial !important;">

Table: Cox-PH Results for log_AUC_wk72
</caption>

<thead>

<tr>

<th style="text-align:center;">

biomarker
</th>

<th style="text-align:center;">

log(HR)
</th>

<th style="text-align:center;">

CI
</th>

<th style="text-align:center;">

pvalue
</th>

<th style="text-align:center;">

p_adjusted
</th>

<th style="text-align:center;">

significant
</th>

<th style="text-align:center;">

ph_test
</th>

<th style="text-align:center;">

coxph_asssumption
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:center;">

gp70-A244/PP V1V2
</td>

<td style="text-align:center;">

0.268
</td>

<td style="text-align:center;width: 150px; ">

-0.069, 0.606
</td>

<td style="text-align:center;">

0.119
</td>

<td style="text-align:center;">

0.373
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.751
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1012_11.TC21D11gp120.avi
</td>

<td style="text-align:center;">

0.835
</td>

<td style="text-align:center;width: 150px; ">

-0.361, 2.030
</td>

<td style="text-align:center;">

0.171
</td>

<td style="text-align:center;">

0.342
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.084
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp41
</td>

<td style="text-align:center;">

0.495
</td>

<td style="text-align:center;width: 150px; ">

-0.384, 1.374
</td>

<td style="text-align:center;">

0.270
</td>

<td style="text-align:center;">

0.540
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.648
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1428_D11gp120.avi/293F
</td>

<td style="text-align:center;">

0.572
</td>

<td style="text-align:center;width: 150px; ">

-0.485, 1.629
</td>

<td style="text-align:center;">

0.289
</td>

<td style="text-align:center;">

0.418
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.569
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

SHIV-SF162P3 gp70 V1V2
</td>

<td style="text-align:center;">

0.200
</td>

<td style="text-align:center;width: 150px; ">

-0.171, 0.570
</td>

<td style="text-align:center;">

0.291
</td>

<td style="text-align:center;">

0.387
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.622
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-1394C9G1 V1V2
</td>

<td style="text-align:center;">

0.135
</td>

<td style="text-align:center;width: 150px; ">

-0.123, 0.393
</td>

<td style="text-align:center;">

0.304
</td>

<td style="text-align:center;">

0.781
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.621
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70_B.CaseA_V1_V2
</td>

<td style="text-align:center;">

-0.162
</td>

<td style="text-align:center;width: 150px; ">

-0.538, 0.215
</td>

<td style="text-align:center;">

0.400
</td>

<td style="text-align:center;">

0.772
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.199
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

14281FD6
</td>

<td style="text-align:center;">

-0.255
</td>

<td style="text-align:center;width: 150px; ">

-0.882, 0.372
</td>

<td style="text-align:center;">

0.425
</td>

<td style="text-align:center;">

0.636
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.803
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-700010058 V1V2
</td>

<td style="text-align:center;">

0.166
</td>

<td style="text-align:center;width: 150px; ">

-0.267, 0.599
</td>

<td style="text-align:center;">

0.452
</td>

<td style="text-align:center;">

0.602
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.742
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1086C gp140C_avi
</td>

<td style="text-align:center;">

0.477
</td>

<td style="text-align:center;width: 150px; ">

-0.833, 1.787
</td>

<td style="text-align:center;">

0.475
</td>

<td style="text-align:center;">

0.652
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.188
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-Ce1086_B2 V1V2
</td>

<td style="text-align:center;">

0.136
</td>

<td style="text-align:center;width: 150px; ">

-0.246, 0.519
</td>

<td style="text-align:center;">

0.485
</td>

<td style="text-align:center;">

0.590
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.139
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1428_gp140C.avi/293F
</td>

<td style="text-align:center;">

0.283
</td>

<td style="text-align:center;width: 150px; ">

-0.808, 1.375
</td>

<td style="text-align:center;">

0.611
</td>

<td style="text-align:center;">

0.815
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.438
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-RHPA4259.7 V1V2
</td>

<td style="text-align:center;">

-0.077
</td>

<td style="text-align:center;width: 150px; ">

-0.377, 0.222
</td>

<td style="text-align:center;">

0.614
</td>

<td style="text-align:center;">

0.674
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.243
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-62357.14 V1V2
</td>

<td style="text-align:center;">

0.080
</td>

<td style="text-align:center;width: 150px; ">

-0.243, 0.403
</td>

<td style="text-align:center;">

0.628
</td>

<td style="text-align:center;">

0.628
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.248
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

A2441FD6
</td>

<td style="text-align:center;">

-0.160
</td>

<td style="text-align:center;width: 150px; ">

-0.856, 0.535
</td>

<td style="text-align:center;">

0.651
</td>

<td style="text-align:center;">

0.700
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.971
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-001428.2.42 V1V2
</td>

<td style="text-align:center;">

0.088
</td>

<td style="text-align:center;width: 150px; ">

-0.323, 0.500
</td>

<td style="text-align:center;">

0.674
</td>

<td style="text-align:center;">

0.741
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.732
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp140 Mos1 fibritin
</td>

<td style="text-align:center;">

0.294
</td>

<td style="text-align:center;width: 150px; ">

-1.089, 1.676
</td>

<td style="text-align:center;">

0.677
</td>

<td style="text-align:center;">

0.677
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.184
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1086C_D7gp120.avi/293F
</td>

<td style="text-align:center;">

0.250
</td>

<td style="text-align:center;width: 150px; ">

-0.941, 1.440
</td>

<td style="text-align:center;">

0.681
</td>

<td style="text-align:center;">

0.945
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.049
</td>

<td style="text-align:center;">

Doesn’t hold
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-9004SS_A3_4 V1V2
</td>

<td style="text-align:center;">

0.074
</td>

<td style="text-align:center;width: 150px; ">

-0.295, 0.444
</td>

<td style="text-align:center;">

0.693
</td>

<td style="text-align:center;">

0.924
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.984
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

Con 6 gp120/B
</td>

<td style="text-align:center;">

0.192
</td>

<td style="text-align:center;width: 150px; ">

-0.817, 1.202
</td>

<td style="text-align:center;">

0.709
</td>

<td style="text-align:center;">

0.987
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.235
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-BF1266_431a_V1V2
</td>

<td style="text-align:center;">

-0.051
</td>

<td style="text-align:center;width: 150px; ">

-0.347, 0.245
</td>

<td style="text-align:center;">

0.734
</td>

<td style="text-align:center;">

0.804
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.498
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp140 C97ZA fibritin
</td>

<td style="text-align:center;">

0.162
</td>

<td style="text-align:center;width: 150px; ">

-0.901, 1.225
</td>

<td style="text-align:center;">

0.765
</td>

<td style="text-align:center;">

0.888
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.304
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1012_gp140C.avi/293F
</td>

<td style="text-align:center;">

0.191
</td>

<td style="text-align:center;width: 150px; ">

-1.117, 1.499
</td>

<td style="text-align:center;">

0.775
</td>

<td style="text-align:center;">

0.775
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.123
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1394C9_G1.D11gp120.avi
</td>

<td style="text-align:center;">

0.167
</td>

<td style="text-align:center;width: 150px; ">

-1.029, 1.363
</td>

<td style="text-align:center;">

0.784
</td>

<td style="text-align:center;">

0.952
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.014
</td>

<td style="text-align:center;">

Doesn’t hold
</td>

</tr>

<tr>

<td style="text-align:center;">

Con S gp140 CFI
</td>

<td style="text-align:center;">

0.162
</td>

<td style="text-align:center;width: 150px; ">

-1.386, 1.710
</td>

<td style="text-align:center;">

0.837
</td>

<td style="text-align:center;">

0.851
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.156
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

SF162.LS.D11gp120C.avi/293F
</td>

<td style="text-align:center;">

-0.110
</td>

<td style="text-align:center;width: 150px; ">

-1.277, 1.057
</td>

<td style="text-align:center;">

0.854
</td>

<td style="text-align:center;">

0.854
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.013
</td>

<td style="text-align:center;">

Doesn’t hold
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-1012.11.TC21.3257 V1V2
</td>

<td style="text-align:center;">

0.036
</td>

<td style="text-align:center;width: 150px; ">

-0.396, 0.468
</td>

<td style="text-align:center;">

0.870
</td>

<td style="text-align:center;">

0.870
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.569
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

BF1266_gp140C.avi/293F
</td>

<td style="text-align:center;">

0.067
</td>

<td style="text-align:center;width: 150px; ">

-1.171, 1.306
</td>

<td style="text-align:center;">

0.915
</td>

<td style="text-align:center;">

0.915
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.120
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

C.1086C_V1_V2 Tags
</td>

<td style="text-align:center;">

-0.016
</td>

<td style="text-align:center;width: 150px; ">

-0.474, 0.442
</td>

<td style="text-align:center;">

0.946
</td>

<td style="text-align:center;">

0.946
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.191
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

9004S.gp140C.avi
</td>

<td style="text-align:center;">

0.020
</td>

<td style="text-align:center;width: 150px; ">

-0.629, 0.669
</td>

<td style="text-align:center;">

0.952
</td>

<td style="text-align:center;">

0.990
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.987
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

SHIVSF162P3.5gp140opt_avi/293F
</td>

<td style="text-align:center;">

0.040
</td>

<td style="text-align:center;width: 150px; ">

-1.280, 1.360
</td>

<td style="text-align:center;">

0.952
</td>

<td style="text-align:center;">

0.952
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.117
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1394C9_gp140C.avi/293F
</td>

<td style="text-align:center;">

-0.025
</td>

<td style="text-align:center;width: 150px; ">

-1.156, 1.106
</td>

<td style="text-align:center;">

0.966
</td>

<td style="text-align:center;">

0.993
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.047
</td>

<td style="text-align:center;">

Doesn’t hold
</td>

</tr>

<tr>

<td style="text-align:center;">

SF162.LS.gp140C
</td>

<td style="text-align:center;">

0.005
</td>

<td style="text-align:center;width: 150px; ">

-1.504, 1.513
</td>

<td style="text-align:center;">

0.995
</td>

<td style="text-align:center;">

0.995
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.126
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

AE.A244 V1V2 Tags/293F
</td>

<td style="text-align:center;">

0.000
</td>

<td style="text-align:center;width: 150px; ">

-0.466, 0.467
</td>

<td style="text-align:center;">

0.998
</td>

<td style="text-align:center;">

0.998
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.310
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

</tbody>

<tfoot>

<tr>

<td style="padding: 0; " colspan="100%">

<span style="font-style: italic;">Note: </span> <sup></sup> Results from
Cox-PH models adjusted for Regimen. <sup></sup> PH test p-value should
be \> 0.05; significant indicates FDR \< 0.2.
</td>

</tr>

</tfoot>

</table>

<div style="margin-bottom: 20px;">

</div>

### Table 3: Cox-PH Results for log10 Fold Rise (peak to baseline)

<table style="caption-side: top; font-size:18px; font-size: 12px; width: auto !important; margin-left: auto; margin-right: auto;border-bottom: 0;" class="table table-striped table-hover">

<caption style="font-size: initial !important;">

Table: Cox-PH Results for log_fold_rise
</caption>

<thead>

<tr>

<th style="text-align:center;">

biomarker
</th>

<th style="text-align:center;">

log(HR)
</th>

<th style="text-align:center;">

CI
</th>

<th style="text-align:center;">

pvalue
</th>

<th style="text-align:center;">

p_adjusted
</th>

<th style="text-align:center;">

significant
</th>

<th style="text-align:center;">

ph_test
</th>

<th style="text-align:center;">

coxph_asssumption
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:center;">

SF162.LS.D11gp120C.avi/293F
</td>

<td style="text-align:center;">

0.419
</td>

<td style="text-align:center;width: 150px; ">

0.013, 0.826
</td>

<td style="text-align:center;">

0.043
</td>

<td style="text-align:center;">

0.173
</td>

<td style="text-align:center;">

Yes
</td>

<td style="text-align:center;">

0.872
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-Ce1086_B2 V1V2
</td>

<td style="text-align:center;">

-0.352
</td>

<td style="text-align:center;width: 150px; ">

-0.696, -0.008
</td>

<td style="text-align:center;">

0.045
</td>

<td style="text-align:center;">

0.181
</td>

<td style="text-align:center;">

Yes
</td>

<td style="text-align:center;">

0.295
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp41
</td>

<td style="text-align:center;">

-0.469
</td>

<td style="text-align:center;width: 150px; ">

-1.029, 0.090
</td>

<td style="text-align:center;">

0.100
</td>

<td style="text-align:center;">

0.401
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.966
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

AE.A244 V1V2 Tags/293F
</td>

<td style="text-align:center;">

-0.228
</td>

<td style="text-align:center;width: 150px; ">

-0.529, 0.073
</td>

<td style="text-align:center;">

0.137
</td>

<td style="text-align:center;">

0.470
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.612
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-62357.14 V1V2
</td>

<td style="text-align:center;">

-0.190
</td>

<td style="text-align:center;width: 150px; ">

-0.447, 0.066
</td>

<td style="text-align:center;">

0.146
</td>

<td style="text-align:center;">

0.292
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.495
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1012_11.TC21D11gp120.avi
</td>

<td style="text-align:center;">

0.234
</td>

<td style="text-align:center;width: 150px; ">

-0.170, 0.637
</td>

<td style="text-align:center;">

0.256
</td>

<td style="text-align:center;">

0.342
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.317
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

C.1086C_V1_V2 Tags
</td>

<td style="text-align:center;">

-0.168
</td>

<td style="text-align:center;width: 150px; ">

-0.481, 0.146
</td>

<td style="text-align:center;">

0.294
</td>

<td style="text-align:center;">

0.608
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.542
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

A2441FD6
</td>

<td style="text-align:center;">

0.166
</td>

<td style="text-align:center;width: 150px; ">

-0.154, 0.485
</td>

<td style="text-align:center;">

0.309
</td>

<td style="text-align:center;">

0.700
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.358
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1428_D11gp120.avi/293F
</td>

<td style="text-align:center;">

0.203
</td>

<td style="text-align:center;width: 150px; ">

-0.192, 0.599
</td>

<td style="text-align:center;">

0.314
</td>

<td style="text-align:center;">

0.418
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.416
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-A244/PP V1V2
</td>

<td style="text-align:center;">

-0.124
</td>

<td style="text-align:center;width: 150px; ">

-0.381, 0.133
</td>

<td style="text-align:center;">

0.344
</td>

<td style="text-align:center;">

0.391
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.298
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-1012.11.TC21.3257 V1V2
</td>

<td style="text-align:center;">

0.119
</td>

<td style="text-align:center;width: 150px; ">

-0.146, 0.385
</td>

<td style="text-align:center;">

0.379
</td>

<td style="text-align:center;">

0.757
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.830
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-9004SS_A3_4 V1V2
</td>

<td style="text-align:center;">

-0.142
</td>

<td style="text-align:center;width: 150px; ">

-0.507, 0.223
</td>

<td style="text-align:center;">

0.446
</td>

<td style="text-align:center;">

0.892
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.476
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp140 Mos1 fibritin
</td>

<td style="text-align:center;">

0.170
</td>

<td style="text-align:center;width: 150px; ">

-0.272, 0.612
</td>

<td style="text-align:center;">

0.450
</td>

<td style="text-align:center;">

0.677
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.863
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-RHPA4259.7 V1V2
</td>

<td style="text-align:center;">

-0.082
</td>

<td style="text-align:center;width: 150px; ">

-0.337, 0.173
</td>

<td style="text-align:center;">

0.528
</td>

<td style="text-align:center;">

0.674
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.981
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

Con S gp140 CFI
</td>

<td style="text-align:center;">

0.139
</td>

<td style="text-align:center;width: 150px; ">

-0.309, 0.587
</td>

<td style="text-align:center;">

0.543
</td>

<td style="text-align:center;">

0.851
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.427
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

SHIV-SF162P3 gp70 V1V2
</td>

<td style="text-align:center;">

0.079
</td>

<td style="text-align:center;width: 150px; ">

-0.193, 0.351
</td>

<td style="text-align:center;">

0.568
</td>

<td style="text-align:center;">

0.568
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.596
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

SF162.LS.gp140C
</td>

<td style="text-align:center;">

0.086
</td>

<td style="text-align:center;width: 150px; ">

-0.266, 0.437
</td>

<td style="text-align:center;">

0.633
</td>

<td style="text-align:center;">

0.995
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.757
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-1394C9G1 V1V2
</td>

<td style="text-align:center;">

0.051
</td>

<td style="text-align:center;width: 150px; ">

-0.160, 0.261
</td>

<td style="text-align:center;">

0.636
</td>

<td style="text-align:center;">

0.781
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.441
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

14281FD6
</td>

<td style="text-align:center;">

0.090
</td>

<td style="text-align:center;width: 150px; ">

-0.284, 0.464
</td>

<td style="text-align:center;">

0.636
</td>

<td style="text-align:center;">

0.636
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.539
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70_B.CaseA_V1_V2
</td>

<td style="text-align:center;">

-0.062
</td>

<td style="text-align:center;width: 150px; ">

-0.329, 0.205
</td>

<td style="text-align:center;">

0.647
</td>

<td style="text-align:center;">

0.772
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.513
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1086C gp140C_avi
</td>

<td style="text-align:center;">

0.096
</td>

<td style="text-align:center;width: 150px; ">

-0.320, 0.511
</td>

<td style="text-align:center;">

0.652
</td>

<td style="text-align:center;">

0.652
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.765
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1012_gp140C.avi/293F
</td>

<td style="text-align:center;">

-0.100
</td>

<td style="text-align:center;width: 150px; ">

-0.541, 0.341
</td>

<td style="text-align:center;">

0.657
</td>

<td style="text-align:center;">

0.775
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.766
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

SHIVSF162P3.5gp140opt_avi/293F
</td>

<td style="text-align:center;">

-0.075
</td>

<td style="text-align:center;width: 150px; ">

-0.427, 0.277
</td>

<td style="text-align:center;">

0.676
</td>

<td style="text-align:center;">

0.952
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.557
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1394C9_gp140C.avi/293F
</td>

<td style="text-align:center;">

-0.085
</td>

<td style="text-align:center;width: 150px; ">

-0.533, 0.363
</td>

<td style="text-align:center;">

0.710
</td>

<td style="text-align:center;">

0.993
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.502
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-700010058 V1V2
</td>

<td style="text-align:center;">

-0.047
</td>

<td style="text-align:center;width: 150px; ">

-0.315, 0.221
</td>

<td style="text-align:center;">

0.731
</td>

<td style="text-align:center;">

0.731
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.725
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1394C9_G1.D11gp120.avi
</td>

<td style="text-align:center;">

0.065
</td>

<td style="text-align:center;width: 150px; ">

-0.310, 0.441
</td>

<td style="text-align:center;">

0.732
</td>

<td style="text-align:center;">

0.952
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.415
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-001428.2.42 V1V2
</td>

<td style="text-align:center;">

0.050
</td>

<td style="text-align:center;width: 150px; ">

-0.249, 0.350
</td>

<td style="text-align:center;">

0.741
</td>

<td style="text-align:center;">

0.741
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.533
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

BF1266_gp140C.avi/293F
</td>

<td style="text-align:center;">

-0.060
</td>

<td style="text-align:center;width: 150px; ">

-0.495, 0.376
</td>

<td style="text-align:center;">

0.788
</td>

<td style="text-align:center;">

0.915
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.791
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-BF1266_431a_V1V2
</td>

<td style="text-align:center;">

-0.036
</td>

<td style="text-align:center;width: 150px; ">

-0.321, 0.249
</td>

<td style="text-align:center;">

0.804
</td>

<td style="text-align:center;">

0.804
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.149
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

Con 6 gp120/B
</td>

<td style="text-align:center;">

0.038
</td>

<td style="text-align:center;width: 150px; ">

-0.389, 0.465
</td>

<td style="text-align:center;">

0.860
</td>

<td style="text-align:center;">

0.987
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.510
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1086C_D7gp120.avi/293F
</td>

<td style="text-align:center;">

0.038
</td>

<td style="text-align:center;width: 150px; ">

-0.431, 0.507
</td>

<td style="text-align:center;">

0.873
</td>

<td style="text-align:center;">

0.945
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.422
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

9004S.gp140C.avi
</td>

<td style="text-align:center;">

-0.049
</td>

<td style="text-align:center;width: 150px; ">

-0.672, 0.573
</td>

<td style="text-align:center;">

0.877
</td>

<td style="text-align:center;">

0.990
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.692
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp140 C97ZA fibritin
</td>

<td style="text-align:center;">

0.028
</td>

<td style="text-align:center;width: 150px; ">

-0.362, 0.418
</td>

<td style="text-align:center;">

0.888
</td>

<td style="text-align:center;">

0.888
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.594
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1428_gp140C.avi/293F
</td>

<td style="text-align:center;">

-0.012
</td>

<td style="text-align:center;width: 150px; ">

-0.372, 0.348
</td>

<td style="text-align:center;">

0.947
</td>

<td style="text-align:center;">

0.947
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.723
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

</tbody>

<tfoot>

<tr>

<td style="padding: 0; " colspan="100%">

<span style="font-style: italic;">Note: </span> <sup></sup> Results from
Cox-PH models adjusted for Regimen. <sup></sup> PH test p-value should
be \> 0.05; significant indicates FDR \< 0.2.
</td>

</tr>

</tfoot>

</table>

<div style="margin-bottom: 20px;">

</div>

### Table 4: Cox-PH Results for log10 Fold Decline (peak to pre-challenge)

<table style="caption-side: top; font-size:18px; font-size: 12px; width: auto !important; margin-left: auto; margin-right: auto;border-bottom: 0;" class="table table-striped table-hover">

<caption style="font-size: initial !important;">

Table: Cox-PH Results for log_fold_decline
</caption>

<thead>

<tr>

<th style="text-align:center;">

biomarker
</th>

<th style="text-align:center;">

log(HR)
</th>

<th style="text-align:center;">

CI
</th>

<th style="text-align:center;">

pvalue
</th>

<th style="text-align:center;">

p_adjusted
</th>

<th style="text-align:center;">

significant
</th>

<th style="text-align:center;">

ph_test
</th>

<th style="text-align:center;">

coxph_asssumption
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:center;">

SHIV-SF162P3 gp70 V1V2
</td>

<td style="text-align:center;">

-0.658
</td>

<td style="text-align:center;width: 150px; ">

-1.359, 0.043
</td>

<td style="text-align:center;">

0.066
</td>

<td style="text-align:center;">

0.263
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.615
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-700010058 V1V2
</td>

<td style="text-align:center;">

-0.375
</td>

<td style="text-align:center;width: 150px; ">

-0.926, 0.175
</td>

<td style="text-align:center;">

0.181
</td>

<td style="text-align:center;">

0.389
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.799
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-A244/PP V1V2
</td>

<td style="text-align:center;">

-0.287
</td>

<td style="text-align:center;width: 150px; ">

-0.714, 0.139
</td>

<td style="text-align:center;">

0.187
</td>

<td style="text-align:center;">

0.373
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.464
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

AE.A244 V1V2 Tags/293F
</td>

<td style="text-align:center;">

-0.365
</td>

<td style="text-align:center;width: 150px; ">

-0.968, 0.238
</td>

<td style="text-align:center;">

0.235
</td>

<td style="text-align:center;">

0.470
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.791
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-1012.11.TC21.3257 V1V2
</td>

<td style="text-align:center;">

-0.322
</td>

<td style="text-align:center;width: 150px; ">

-0.892, 0.248
</td>

<td style="text-align:center;">

0.268
</td>

<td style="text-align:center;">

0.757
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.415
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

C.1086C_V1_V2 Tags
</td>

<td style="text-align:center;">

-0.386
</td>

<td style="text-align:center;width: 150px; ">

-1.122, 0.350
</td>

<td style="text-align:center;">

0.304
</td>

<td style="text-align:center;">

0.608
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.147
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-62357.14 V1V2
</td>

<td style="text-align:center;">

-0.203
</td>

<td style="text-align:center;width: 150px; ">

-0.592, 0.187
</td>

<td style="text-align:center;">

0.308
</td>

<td style="text-align:center;">

0.410
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.300
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-001428.2.42 V1V2
</td>

<td style="text-align:center;">

-0.280
</td>

<td style="text-align:center;width: 150px; ">

-0.880, 0.320
</td>

<td style="text-align:center;">

0.360
</td>

<td style="text-align:center;">

0.720
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.449
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

A2441FD6
</td>

<td style="text-align:center;">

0.322
</td>

<td style="text-align:center;width: 150px; ">

-0.409, 1.053
</td>

<td style="text-align:center;">

0.387
</td>

<td style="text-align:center;">

0.700
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.404
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1086C_D7gp120.avi/293F
</td>

<td style="text-align:center;">

-0.624
</td>

<td style="text-align:center;width: 150px; ">

-2.070, 0.822
</td>

<td style="text-align:center;">

0.398
</td>

<td style="text-align:center;">

0.945
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.040
</td>

<td style="text-align:center;">

Doesn’t hold
</td>

</tr>

<tr>

<td style="text-align:center;">

1012_11.TC21D11gp120.avi
</td>

<td style="text-align:center;">

-0.673
</td>

<td style="text-align:center;width: 150px; ">

-2.272, 0.926
</td>

<td style="text-align:center;">

0.409
</td>

<td style="text-align:center;">

0.409
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.080
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp41
</td>

<td style="text-align:center;">

-0.550
</td>

<td style="text-align:center;width: 150px; ">

-2.002, 0.902
</td>

<td style="text-align:center;">

0.458
</td>

<td style="text-align:center;">

0.611
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.902
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1086C gp140C_avi
</td>

<td style="text-align:center;">

-0.493
</td>

<td style="text-align:center;width: 150px; ">

-2.070, 1.083
</td>

<td style="text-align:center;">

0.540
</td>

<td style="text-align:center;">

0.652
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.136
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

14281FD6
</td>

<td style="text-align:center;">

-0.271
</td>

<td style="text-align:center;width: 150px; ">

-1.137, 0.596
</td>

<td style="text-align:center;">

0.540
</td>

<td style="text-align:center;">

0.636
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.596
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1394C9_G1.D11gp120.avi
</td>

<td style="text-align:center;">

-0.537
</td>

<td style="text-align:center;width: 150px; ">

-2.294, 1.220
</td>

<td style="text-align:center;">

0.549
</td>

<td style="text-align:center;">

0.952
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.040
</td>

<td style="text-align:center;">

Doesn’t hold
</td>

</tr>

<tr>

<td style="text-align:center;">

gp140 Mos1 fibritin
</td>

<td style="text-align:center;">

-0.513
</td>

<td style="text-align:center;width: 150px; ">

-2.194, 1.167
</td>

<td style="text-align:center;">

0.549
</td>

<td style="text-align:center;">

0.677
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.209
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-BF1266_431a_V1V2
</td>

<td style="text-align:center;">

-0.127
</td>

<td style="text-align:center;width: 150px; ">

-0.561, 0.307
</td>

<td style="text-align:center;">

0.568
</td>

<td style="text-align:center;">

0.804
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.527
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

SHIVSF162P3.5gp140opt_avi/293F
</td>

<td style="text-align:center;">

-0.447
</td>

<td style="text-align:center;width: 150px; ">

-2.058, 1.163
</td>

<td style="text-align:center;">

0.586
</td>

<td style="text-align:center;">

0.952
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.073
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-Ce1086_B2 V1V2
</td>

<td style="text-align:center;">

-0.156
</td>

<td style="text-align:center;width: 150px; ">

-0.725, 0.413
</td>

<td style="text-align:center;">

0.590
</td>

<td style="text-align:center;">

0.590
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.484
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1012_gp140C.avi/293F
</td>

<td style="text-align:center;">

-0.427
</td>

<td style="text-align:center;width: 150px; ">

-1.984, 1.130
</td>

<td style="text-align:center;">

0.591
</td>

<td style="text-align:center;">

0.775
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.070
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

Con S gp140 CFI
</td>

<td style="text-align:center;">

-0.578
</td>

<td style="text-align:center;width: 150px; ">

-2.722, 1.565
</td>

<td style="text-align:center;">

0.597
</td>

<td style="text-align:center;">

0.851
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.232
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1428_gp140C.avi/293F
</td>

<td style="text-align:center;">

-0.378
</td>

<td style="text-align:center;width: 150px; ">

-1.836, 1.080
</td>

<td style="text-align:center;">

0.611
</td>

<td style="text-align:center;">

0.815
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.149
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-RHPA4259.7 V1V2
</td>

<td style="text-align:center;">

0.115
</td>

<td style="text-align:center;width: 150px; ">

-0.355, 0.584
</td>

<td style="text-align:center;">

0.632
</td>

<td style="text-align:center;">

0.674
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.439
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1428_D11gp120.avi/293F
</td>

<td style="text-align:center;">

-0.268
</td>

<td style="text-align:center;width: 150px; ">

-1.824, 1.287
</td>

<td style="text-align:center;">

0.735
</td>

<td style="text-align:center;">

0.735
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.488
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

BF1266_gp140C.avi/293F
</td>

<td style="text-align:center;">

-0.268
</td>

<td style="text-align:center;width: 150px; ">

-1.851, 1.314
</td>

<td style="text-align:center;">

0.740
</td>

<td style="text-align:center;">

0.915
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.033
</td>

<td style="text-align:center;">

Doesn’t hold
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-1394C9G1 V1V2
</td>

<td style="text-align:center;">

0.053
</td>

<td style="text-align:center;width: 150px; ">

-0.262, 0.367
</td>

<td style="text-align:center;">

0.743
</td>

<td style="text-align:center;">

0.781
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.831
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70_B.CaseA_V1_V2
</td>

<td style="text-align:center;">

0.091
</td>

<td style="text-align:center;width: 150px; ">

-0.525, 0.707
</td>

<td style="text-align:center;">

0.772
</td>

<td style="text-align:center;">

0.772
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.438
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

SF162.LS.D11gp120C.avi/293F
</td>

<td style="text-align:center;">

-0.188
</td>

<td style="text-align:center;width: 150px; ">

-1.571, 1.195
</td>

<td style="text-align:center;">

0.790
</td>

<td style="text-align:center;">

0.854
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.011
</td>

<td style="text-align:center;">

Doesn’t hold
</td>

</tr>

<tr>

<td style="text-align:center;">

gp140 C97ZA fibritin
</td>

<td style="text-align:center;">

-0.193
</td>

<td style="text-align:center;width: 150px; ">

-1.623, 1.236
</td>

<td style="text-align:center;">

0.791
</td>

<td style="text-align:center;">

0.888
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.159
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

1394C9_gp140C.avi/293F
</td>

<td style="text-align:center;">

-0.186
</td>

<td style="text-align:center;width: 150px; ">

-1.615, 1.243
</td>

<td style="text-align:center;">

0.798
</td>

<td style="text-align:center;">

0.993
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.018
</td>

<td style="text-align:center;">

Doesn’t hold
</td>

</tr>

<tr>

<td style="text-align:center;">

SF162.LS.gp140C
</td>

<td style="text-align:center;">

-0.152
</td>

<td style="text-align:center;width: 150px; ">

-2.081, 1.777
</td>

<td style="text-align:center;">

0.877
</td>

<td style="text-align:center;">

0.995
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.150
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

9004S.gp140C.avi
</td>

<td style="text-align:center;">

-0.055
</td>

<td style="text-align:center;width: 150px; ">

-0.796, 0.687
</td>

<td style="text-align:center;">

0.885
</td>

<td style="text-align:center;">

0.990
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.999
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

gp70-9004SS_A3_4 V1V2
</td>

<td style="text-align:center;">

0.006
</td>

<td style="text-align:center;width: 150px; ">

-0.411, 0.422
</td>

<td style="text-align:center;">

0.979
</td>

<td style="text-align:center;">

0.979
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.705
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

<tr>

<td style="text-align:center;">

Con 6 gp120/B
</td>

<td style="text-align:center;">

-0.006
</td>

<td style="text-align:center;width: 150px; ">

-0.738, 0.726
</td>

<td style="text-align:center;">

0.987
</td>

<td style="text-align:center;">

0.987
</td>

<td style="text-align:center;">

No
</td>

<td style="text-align:center;">

0.993
</td>

<td style="text-align:center;">

Holds
</td>

</tr>

</tbody>

<tfoot>

<tr>

<td style="padding: 0; " colspan="100%">

<span style="font-style: italic;">Note: </span> <sup></sup> Results from
Cox-PH models adjusted for Regimen. <sup></sup> PH test p-value should
be \> 0.05; significant indicates FDR \< 0.2.
</td>

</tr>

</tfoot>

</table>

<div style="margin-bottom: 20px;">

</div>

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

6.  We decided to select the immunogenicity markers for aim 2 from these
    results based on a threshold of raw p-value \< 0.2 (union of
    biomarkers that satisfy this rule across all 4 exposures).

## Results for presentation

### Visualizing AUC and Fold Change

<img src="fitting_CoxPH_files/figure-gfm/example1, options-1.png"  style="display: block; margin: auto;" />

This plot shows how we calculate AUC from antibody binding data. For
each animal, we measure how strongly antibodies bind across a range of
dilutions—like a dose-response curve. The y-axis shows fluorescence
intensity after background subtraction, called FIbackgroundnegative—this
reflects how much antibody is binding at each dilution. The shaded area
under the curve is the AUC, which gives us a single summary value. A
higher AUC means stronger or more sustained antibody binding to that
antigen.

<img src="fitting_CoxPH_files/figure-gfm/example2, options-1.png"  style="display: block; margin: auto;" />

This plot shows an example of how antibody levels change over time for
one animal. After vaccination, the antibody response increases—peaking
around Week 56—and then declines slightly by Week 72, before challenge.
That’s the typical immune response: a boost followed by some waning over
time. We measure this change using FI_bkgd_new, which is the
fluorescence intensity after background and bead subtraction—it gives us
a cleaner signal of true antibody binding.

To quantify these changes, we compute two fold change metrics.

- Log fold rise: log response at peak (Week 56) minus log response at
  baseline (Week 3).
- Log fold decline: log response at peak minus log response at
  pre-challenge (Week 72).

By the traditional definition—fold change is typically calculated as a
ratio of two values. But since we’re working on the log scale, these
ratios translate to subtractions.

We included fold rise since is an important indicator of a successful
vaccine response, as it suggests a significant increase in antibody
production after vaccination. As shown in Gilbert et al. (2014), fold
rise was a strong correlate of protection in a herpes zoster vaccine
trial. Additionally, fold decline is considered since it assesses
durability of the response. A slower decline suggests longer-lasting
immunity. And it’s important for vaccines to elicit a durable response.

### Cox-PH Results

<table class="table table-striped table-hover" style="width: auto !important; margin-left: auto; margin-right: auto;border-bottom: 0;">

<caption>

Cox-PH raw p-values by Biomarker and Exposure
</caption>

<thead>

<tr>

<th style="text-align:left;">

biomarker
</th>

<th style="text-align:left;">

log_AUC_wk56
</th>

<th style="text-align:left;">

log_AUC_wk72
</th>

<th style="text-align:left;">

log_fold_rise
</th>

<th style="text-align:left;">

log_fold_decline
</th>

</tr>

</thead>

<tbody>

<tr>

<td style="text-align:left;">

1012_11.TC21D11gp120.avi
</td>

<td style="text-align:left;">

0.126
</td>

<td style="text-align:left;">

0.171
</td>

<td style="text-align:left;">

0.256
</td>

<td style="text-align:left;">

0.409
</td>

</tr>

<tr>

<td style="text-align:left;">

1012_gp140C.avi/293F
</td>

<td style="text-align:left;">

0.625
</td>

<td style="text-align:left;">

0.775
</td>

<td style="text-align:left;">

0.657
</td>

<td style="text-align:left;">

0.591
</td>

</tr>

<tr>

<td style="text-align:left;">

1086C gp140C_avi
</td>

<td style="text-align:left;">

0.311
</td>

<td style="text-align:left;">

0.475
</td>

<td style="text-align:left;">

0.652
</td>

<td style="text-align:left;">

0.540
</td>

</tr>

<tr>

<td style="text-align:left;">

1086C_D7gp120.avi/293F
</td>

<td style="text-align:left;">

0.945
</td>

<td style="text-align:left;">

0.681
</td>

<td style="text-align:left;">

0.873
</td>

<td style="text-align:left;">

0.398
</td>

</tr>

<tr>

<td style="text-align:left;">

1394C9_G1.D11gp120.avi
</td>

<td style="text-align:left;">

0.952
</td>

<td style="text-align:left;">

0.784
</td>

<td style="text-align:left;">

0.732
</td>

<td style="text-align:left;">

0.549
</td>

</tr>

<tr>

<td style="text-align:left;">

1394C9_gp140C.avi/293F
</td>

<td style="text-align:left;">

0.993
</td>

<td style="text-align:left;">

0.966
</td>

<td style="text-align:left;">

0.710
</td>

<td style="text-align:left;">

0.798
</td>

</tr>

<tr>

<td style="text-align:left;">

1428_D11gp120.avi/293F
</td>

<td style="text-align:left;">

0.171
</td>

<td style="text-align:left;">

0.289
</td>

<td style="text-align:left;">

0.314
</td>

<td style="text-align:left;">

0.735
</td>

</tr>

<tr>

<td style="text-align:left;">

1428_gp140C.avi/293F
</td>

<td style="text-align:left;">

0.531
</td>

<td style="text-align:left;">

0.611
</td>

<td style="text-align:left;">

0.947
</td>

<td style="text-align:left;">

0.611
</td>

</tr>

<tr>

<td style="text-align:left;">

14281FD6
</td>

<td style="text-align:left;">

0.162
</td>

<td style="text-align:left;">

0.425
</td>

<td style="text-align:left;">

0.636
</td>

<td style="text-align:left;">

0.540
</td>

</tr>

<tr>

<td style="text-align:left;">

9004S.gp140C.avi
</td>

<td style="text-align:left;">

0.990
</td>

<td style="text-align:left;">

0.952
</td>

<td style="text-align:left;">

0.877
</td>

<td style="text-align:left;">

0.885
</td>

</tr>

<tr>

<td style="text-align:left;">

A2441FD6
</td>

<td style="text-align:left;">

0.700
</td>

<td style="text-align:left;">

0.651
</td>

<td style="text-align:left;">

0.309
</td>

<td style="text-align:left;">

0.387
</td>

</tr>

<tr>

<td style="text-align:left;">

AE.A244 V1V2 Tags/293F
</td>

<td style="text-align:left;">

0.476
</td>

<td style="text-align:left;">

0.998
</td>

<td style="text-align:left;">

0.137
</td>

<td style="text-align:left;">

0.235
</td>

</tr>

<tr>

<td style="text-align:left;">

BF1266_gp140C.avi/293F
</td>

<td style="text-align:left;">

0.910
</td>

<td style="text-align:left;">

0.915
</td>

<td style="text-align:left;">

0.788
</td>

<td style="text-align:left;">

0.740
</td>

</tr>

<tr>

<td style="text-align:left;">

C.1086C_V1_V2 Tags
</td>

<td style="text-align:left;">

0.621
</td>

<td style="text-align:left;">

0.946
</td>

<td style="text-align:left;">

0.294
</td>

<td style="text-align:left;">

0.304
</td>

</tr>

<tr>

<td style="text-align:left;">

Con 6 gp120/B
</td>

<td style="text-align:left;">

0.537
</td>

<td style="text-align:left;">

0.709
</td>

<td style="text-align:left;">

0.860
</td>

<td style="text-align:left;">

0.987
</td>

</tr>

<tr>

<td style="text-align:left;">

Con S gp140 CFI
</td>

<td style="text-align:left;">

0.851
</td>

<td style="text-align:left;">

0.837
</td>

<td style="text-align:left;">

0.543
</td>

<td style="text-align:left;">

0.597
</td>

</tr>

<tr>

<td style="text-align:left;">

gp140 C97ZA fibritin
</td>

<td style="text-align:left;">

0.575
</td>

<td style="text-align:left;">

0.765
</td>

<td style="text-align:left;">

0.888
</td>

<td style="text-align:left;">

0.791
</td>

</tr>

<tr>

<td style="text-align:left;">

gp140 Mos1 fibritin
</td>

<td style="text-align:left;">

0.643
</td>

<td style="text-align:left;">

0.677
</td>

<td style="text-align:left;">

0.450
</td>

<td style="text-align:left;">

0.549
</td>

</tr>

<tr>

<td style="text-align:left;">

gp41
</td>

<td style="text-align:left;">

0.955
</td>

<td style="text-align:left;">

0.270
</td>

<td style="text-align:left;">

0.100
</td>

<td style="text-align:left;">

0.458
</td>

</tr>

<tr>

<td style="text-align:left;">

gp70_B.CaseA_V1_V2
</td>

<td style="text-align:left;">

0.253
</td>

<td style="text-align:left;">

0.400
</td>

<td style="text-align:left;">

0.647
</td>

<td style="text-align:left;">

0.772
</td>

</tr>

<tr>

<td style="text-align:left;">

gp70-001428.2.42 V1V2
</td>

<td style="text-align:left;">

0.203
</td>

<td style="text-align:left;">

0.674
</td>

<td style="text-align:left;">

0.741
</td>

<td style="text-align:left;">

0.360
</td>

</tr>

<tr>

<td style="text-align:left;">

gp70-1012.11.TC21.3257 V1V2
</td>

<td style="text-align:left;">

0.795
</td>

<td style="text-align:left;">

0.870
</td>

<td style="text-align:left;">

0.379
</td>

<td style="text-align:left;">

0.268
</td>

</tr>

<tr>

<td style="text-align:left;">

gp70-1394C9G1 V1V2
</td>

<td style="text-align:left;">

0.781
</td>

<td style="text-align:left;">

0.304
</td>

<td style="text-align:left;">

0.636
</td>

<td style="text-align:left;">

0.743
</td>

</tr>

<tr>

<td style="text-align:left;">

gp70-62357.14 V1V2
</td>

<td style="text-align:left;">

0.078
</td>

<td style="text-align:left;">

0.628
</td>

<td style="text-align:left;">

0.146
</td>

<td style="text-align:left;">

0.308
</td>

</tr>

<tr>

<td style="text-align:left;">

gp70-700010058 V1V2
</td>

<td style="text-align:left;">

0.195
</td>

<td style="text-align:left;">

0.452
</td>

<td style="text-align:left;">

0.731
</td>

<td style="text-align:left;">

0.181
</td>

</tr>

<tr>

<td style="text-align:left;">

gp70-9004SS_A3_4 V1V2
</td>

<td style="text-align:left;">

0.077
</td>

<td style="text-align:left;">

0.693
</td>

<td style="text-align:left;">

0.446
</td>

<td style="text-align:left;">

0.979
</td>

</tr>

<tr>

<td style="text-align:left;">

gp70-A244/PP V1V2
</td>

<td style="text-align:left;">

0.391
</td>

<td style="text-align:left;">

0.119
</td>

<td style="text-align:left;">

0.344
</td>

<td style="text-align:left;">

0.187
</td>

</tr>

<tr>

<td style="text-align:left;">

gp70-BF1266_431a_V1V2
</td>

<td style="text-align:left;">

0.546
</td>

<td style="text-align:left;">

0.734
</td>

<td style="text-align:left;">

0.804
</td>

<td style="text-align:left;">

0.568
</td>

</tr>

<tr>

<td style="text-align:left;">

gp70-Ce1086_B2 V1V2
</td>

<td style="text-align:left;">

0.271
</td>

<td style="text-align:left;">

0.485
</td>

<td style="text-align:left;">

0.045\*
</td>

<td style="text-align:left;">

0.590
</td>

</tr>

<tr>

<td style="text-align:left;">

gp70-RHPA4259.7 V1V2
</td>

<td style="text-align:left;">

0.674
</td>

<td style="text-align:left;">

0.614
</td>

<td style="text-align:left;">

0.528
</td>

<td style="text-align:left;">

0.632
</td>

</tr>

<tr>

<td style="text-align:left;">

SF162.LS.D11gp120C.avi/293F
</td>

<td style="text-align:left;">

0.380
</td>

<td style="text-align:left;">

0.854
</td>

<td style="text-align:left;">

0.043\*
</td>

<td style="text-align:left;">

0.790
</td>

</tr>

<tr>

<td style="text-align:left;">

SF162.LS.gp140C
</td>

<td style="text-align:left;">

0.975
</td>

<td style="text-align:left;">

0.995
</td>

<td style="text-align:left;">

0.633
</td>

<td style="text-align:left;">

0.877
</td>

</tr>

<tr>

<td style="text-align:left;">

SHIV-SF162P3 gp70 V1V2
</td>

<td style="text-align:left;">

0.283
</td>

<td style="text-align:left;">

0.291
</td>

<td style="text-align:left;">

0.568
</td>

<td style="text-align:left;">

0.066
</td>

</tr>

<tr>

<td style="text-align:left;">

SHIVSF162P3.5gp140opt_avi/293F
</td>

<td style="text-align:left;">

0.844
</td>

<td style="text-align:left;">

0.952
</td>

<td style="text-align:left;">

0.676
</td>

<td style="text-align:left;">

0.586
</td>

</tr>

</tbody>

<tfoot>

<tr>

<td style="padding: 0; " colspan="100%">

<span style="font-style: italic;">Note: </span> <sup></sup> Astericks
mean significance— FDR adjusted p-value\<0.2
</td>

</tr>

</tfoot>

</table>

Most markers were not significant. Only two biomarkers: gp70 V1V2 and
SF162 gp120—were significant for log fold rise, suggesting possible
associations with time to infection.

### Forestplot for the two significant biomarkers

<img src="fitting_CoxPH_files/figure-gfm/forestplot, options-1.png"  style="display: block; margin: auto;" />

This forest plot shows log hazard ratio and confidence intervals for the
two biomarkers that were significant for log fold rise in our Cox-PH
analysis . For gp70 V1V2, a 10-fold increase in IgG response from
baseline to peak was associated with a reduced risk of SHIV infection—
as you can see a log(HR) of around –0.3 —suggesting a protective effect
(30% decrease in the hazard of SHIV infection). In contrast, SF162 gp120
showed a log(HR) of around 0.4, meaning higher responses were associated
with increased infection risk, possibly reflecting a non-protective or
even risk-enhancing antibody profile. These findings highlight that not
all IgG responses are protective—some may be neutral or even detrimental
depending on the antigen.

Both confidence intervals marginally doesn’t contain 0.

### Median-split and Quartile-based K-M Plot for the two significant biomarkers

    ## 
    ## Biomarker: gp70-Ce1086_B2 V1V2 
    ## Quartile Cutpoints (log10 fold rise):
    ##   25%   50%   75% 
    ## 2.345 3.558 4.103 
    ## 
    ## Biomarker: SF162.LS.D11gp120C.avi/293F 
    ## Quartile Cutpoints (log10 fold rise):
    ##   25%   50%   75% 
    ## 2.066 2.370 2.727

<img src="fitting_CoxPH_files/figure-gfm/km_example, options-1.png"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/km_example, options-2.png"  style="display: block; margin: auto;" />

These plots shows Kaplan–Meier curves stratified by fold rise levels for
the gp70–Ce1086_B2 V1V2 biomarker.

On the first plot, we’ve grouped animals into two categories—above and
below the median fold rise. We can see that those with higher responses
(in blue) tended to remain uninfected longer, suggesting a protective
trend. On the second plot, we show finer stratification by quartiles.
The highest quartile of fold rise (purple line) had the slowest
infection rate, while the lowest quartile (red) had the fastest,
reinforcing the pattern we saw on the left. The survival curves suggest
that stronger V1V2 responses may be associated with delayed SHIV
acquisition.

<img src="fitting_CoxPH_files/figure-gfm/unnamed-chunk-1-1.png"  style="display: block; margin: auto;" /><img src="fitting_CoxPH_files/figure-gfm/unnamed-chunk-1-2.png"  style="display: block; margin: auto;" />

Now looking at SF162.LS.D11gp120C.avi/293F, we don’t see as clear of a
trend as we did for gp70–Ce1086_B2 V1V2.

The Cox model suggested that higher fold rise in this marker was
associated with increased infection risk, but that pattern isn’t obvious
in these Kaplan–Meier curves. In the median split (top), the survival
curves for high and low groups are fairly close. In the quartile split
(bottom), the lower values (quartile 2) appears to drop off slightly
faster, but no clear pattern like gp70.

Possibly driven by subtle continuous trends, not sharp differences at
the median which is why we maybe don’t observe as strong as a pattern as
gp70. So, in the K-M plot, you might not see clear separation unless the
effect is strong, or because the biological signal doesn’t align well
with the specific cut-points we used.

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
    ##  [1] ggforce_0.5.0    ggbeeswarm_0.7.2 kableExtra_1.4.0 survminer_0.5.0 
    ##  [5] ggpubr_0.6.0     survival_3.8-3   umap_0.2.10.0    VIM_6.2.2       
    ##  [9] colorspace_2.1-1 mice_3.18.0      knitr_1.50       lubridate_1.9.4 
    ## [13] forcats_1.0.0    stringr_1.5.1    dplyr_1.1.4      purrr_1.0.4     
    ## [17] readr_2.1.5      tidyr_1.3.1      tibble_3.3.0     ggplot2_3.5.2   
    ## [21] tidyverse_2.0.0  readxl_1.4.5    
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] Rdpack_2.6.4        gridExtra_2.3       rlang_1.1.6        
    ##   [4] magrittr_2.0.3      e1071_1.7-16        compiler_4.5.1     
    ##   [7] systemfonts_1.2.3   png_0.1-8           vctrs_0.6.5        
    ##  [10] pkgconfig_2.0.3     shape_1.4.6.1       fastmap_1.2.0      
    ##  [13] backports_1.5.0     labeling_0.4.3      KMsurv_0.1-6       
    ##  [16] rmarkdown_2.29      markdown_2.0        tzdb_0.5.0         
    ##  [19] nloptr_2.2.1        xfun_0.52           glmnet_4.1-9       
    ##  [22] jomo_2.7-6          litedown_0.7        jsonlite_2.0.0     
    ##  [25] tweenr_2.0.3        pan_1.9             broom_1.0.8        
    ##  [28] R6_2.6.1            stringi_1.8.7       vcd_1.4-13         
    ##  [31] RColorBrewer_1.1-3  ranger_0.17.0       reticulate_1.42.0  
    ##  [34] car_3.1-3           boot_1.3-31         rpart_4.1.24       
    ##  [37] lmtest_0.9-40       cellranger_1.1.0    Rcpp_1.0.14        
    ##  [40] iterators_1.0.14    zoo_1.8-14          Matrix_1.7-3       
    ##  [43] splines_4.5.1       nnet_7.3-20         timechange_0.3.0   
    ##  [46] tidyselect_1.2.1    rstudioapi_0.17.1   abind_1.4-8        
    ##  [49] yaml_2.3.10         ggtext_0.1.2        codetools_0.2-20   
    ##  [52] lattice_0.22-7      withr_3.0.2         askpass_1.2.1      
    ##  [55] evaluate_1.0.4      polyclip_1.10-7     proxy_0.4-27       
    ##  [58] xml2_1.3.8          survMisc_0.5.6      pillar_1.10.2      
    ##  [61] carData_3.0-5       foreach_1.5.2       reformulas_0.4.1   
    ##  [64] generics_0.1.4      sp_2.2-0            hms_1.1.3          
    ##  [67] commonmark_1.9.5    scales_1.4.0        laeken_0.5.3       
    ##  [70] minqa_1.2.8         xtable_1.8-4        class_7.3-23       
    ##  [73] glue_1.8.0          tools_4.5.1         robustbase_0.99-4-1
    ##  [76] data.table_1.17.6   lme4_1.1-37         RSpectra_0.16-2    
    ##  [79] ggsignif_0.6.4      rbibutils_2.3       nlme_3.1-168       
    ##  [82] beeswarm_0.4.0      vipor_0.4.7         Formula_1.2-5      
    ##  [85] cli_3.6.5           km.ci_0.5-6         textshaping_1.0.1  
    ##  [88] viridisLite_0.4.2   svglite_2.2.1       gtable_0.3.6       
    ##  [91] DEoptimR_1.1-3-1    rstatix_0.7.2       digest_0.6.37      
    ##  [94] farver_2.1.2        htmltools_0.5.8.1   lifecycle_1.0.4    
    ##  [97] mitml_0.4-5         gridtext_0.1.5      openssl_2.3.3      
    ## [100] MASS_7.3-65
