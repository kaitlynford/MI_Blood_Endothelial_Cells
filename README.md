# Single-cell RNA-sequencing analysis of blood endothelial cells following MI in adult male mice

This repository contains code necessary to reproduce our scRNA-seq analysis pipeline.

## Authors
- Katie Ford (Katie.Ford@SeattleChildrens.org)
- Nick Chavkin (Nicholas.Chavkin@SeattleChildrens.org)

## Data

The data used in this analysis was integrated from three independent studies (Farbehi et al. 2019, Forte et al. 2020 and Tombor et al. 2021). All studies employed a ligation model, where the left anterior descending (LAD) coronary artery was constricted via surgery. Cells were collected at d0 (homeostasis), d1 and d3 (inflammation), d5 and d7 (proliferation), d14 and d28 (maturation). 

Data was downloaded from [].

## Analysis

### Subset to retain only endothelial cells

After integrating all of the data, we only wanted to continue with endothelial cells as we are interested in understanding the mechanisms regarding endothelial regeneration following injury. Following which, we ran a standardized Seurat pipeline, using the 'integrated' assay. We identified outliers with 'FindVariableFeatures," then rescaled the data with 'ScaleData' which is recommended by the developers following subsetting. We ran a principal component analysis dimensionality reduction with 'RunPCA,' computed the k.param nearest neighbors with 'FindNeighbors,' identified clustesr of cells by a shared nearest neighbor (SNN) with 'FindClusters' then we used 'RunUMAP.'

### Then subset to retain only blood endothelial cells

Endothelial cells line blood vessels, but also lymphatic vessels. We are specifically interested in understanding how blood endothelial cells regenerate following MI. To identify which markers were lympatic, we used the following genes: Prox1 and Lyve1. We visualized these genes on a 'FeaturePlot' within the RNA assay. As cluster 10 appeared to be composed of lymphatic endothelial cells, it was excluded from analysis. 

### Blood endothelial cell pipeline

#### Annotation with SingleR and clustering analysis with Seurat

For blood endotheilal cell analysis, we retained cells that had more than 600 features to ensure we were not included dead or damaged cells in our analysis pipeline. Following which, we extracted the raw counts and annotated cells using a previously published reference from EndoDB and the 'SingleR' function of the SingleR package. After visualizing the data, it appeared that we have lab batch effects. To facilitate accurate comparative analyses, we adapted an integration method used by the Seurat developers. Specifically, we split the object by each cell's original identity (Farbehi, Forte or Tombor), then employed 'SCTransform,' selected 3,000 integration features with 'SelectIntegrationFeatures,' ran 'PrepSCTIntegration' with the features selected in the prior step, ran a PCA dimensionality reduction with 'RunPCA,' found the integration anchors with 'FindIntegrationAnchors.' Note k.anchor = 20 was used to improve alignment as recommended by developers and rpca reduction was used. Lastly, the 'SCT' integration method was used to integrate data before continuing with the standard Seurat pipeline ('RunPCA', 'RunUMAP', 'FindNeighbors' and 'FindClusters' with a resolution = 1.2. 

As cells (as compared to clusters) were previously annotated with SingleR, we wanted to assign each cluster a cell-type. To do so, we viewed the proportions of blood endothelial cell-types within each cluster: Arterial, Capillary Arterial, Capillary, Capillary Venous, Venous, Interferon and Angiogenic. First, clusters were assigned to the cell-type where that cell-type had the largest amount of cells. After each cell-type was assigned to 1 cluster, the remaining clusters were assigned to cell-type which assumed the largest proportion.

One caviat to our SingleR annotation was the limited number of cells in our reference. To confirm our annotations, we verified them using an independent list of genes. Feature plots were visualized for each cell-type to confirm accurate identification of each cell-type.

#### Pseudotime analysis with Monocle




