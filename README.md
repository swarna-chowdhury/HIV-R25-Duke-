# Swarna Chowdhury HIV R25 2025 


## Project Name: Association of pre-challenge IgG and transmission of SHIV in Non-Human Primates (NHP)

The NHP 13-19 study showed increased protection of those animals vaccinated with Ad26. This served as the basis of the human Imbokodo vaccine study which was recently published in The Lancet. Investigators are now interested in returning to the NHP 13-19 study and assessing if newly measured biomarkers from banked samples are associated with acquisition of SHIV (Simian-Human Immunodeficiency Virus). This will be in the entire study including animals that were vaccinated with MVA. This may help to identify future correlates to target in vaccine studies.  

## Data Exploration

Contains the RMarkdown and Markdown files for data exploration, preparation and missing value imputation.

### Exploration

We explored the counts of missing data by antigens. We also visualized the distribution and longitudinal trends of AUC values.

### Data Preparation and Imputation

We prepared the data by filtering according to SAP and creating fold change variable. We utilized the MICE package to do missing value imputation. 

## Fitting Cox-PH Models (Aim 1)

We fit the Cox-PH models as per the aim 1 in SAP.

## Fitting GeM-LR Model (Aim 2)

We fit the GeM-LR models as per the aim 2 in SAP. For exploratory purpose, we performed dimension reduction methods, such as PCA and UMAP along with K-means clustering for PCA and UMAP to reveal any pattern if exists.