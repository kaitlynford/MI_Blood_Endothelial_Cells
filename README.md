# Single-cell RNA-sequencing analysis of blood endothelial cells following MI in adult male mice

This repository contains code necessary to reproduce our scRNA-seq analysis pipeline.

## Authors
- Katie Ford (Katie.Ford@SeattleChildrens.org)
- Nick Chavkin (Nicholas.Chavkin@SeattleChildrens.org)

## Data

The data used in this analysis was integrated from three independent studies (Farbehi et al. 2019, Forte et al. 2020 and Tombor et al. 2021). All studies employed a ligation model, where the left anterior descending (LAD) coronary artery was constricted via surgery. Cells were collected at d0 (homeostasis), d1 and d3 (inflammation), d5 and d7 (proliferation), d14 and d28 (maturation). 

Data was downloaded from Array Express and quantified using cell-ranger. Data was merged using Seurat, and qc metrics employed in each paper were applied to each respective study.

## Analysis

### Doublet detection

`scDblFinder` was used to detect doublets, and a `dbr` threshold of 0.10 was implemented.

### Standard Seurat Workflow and Integration

After removing doublets, we proceeded with a standard Seurat workflow, as follows: `Normalize Data`, `FindVariableFeatures`, `ScaleData`, `RunPCA`, `FindNeighbors`, `FindClusters` and `RunUMAP` with `dims = 1:30`. After visualizing all cells, we used `FeaturePlot` to visualize known endothelial cell markers (both blood and lymphatic): Cdh5, Pecam1, Prox1 and Lyve1. We proceeded with Seurat Clusters where expression in these cell-types was prominent. 

We then ran through the standard Seurat workflow again to visualize the distribution of blood and lymphatic endothelial cells: `RunPCA`, `FindNeighbors`, `FindClusters` and `RunUMAP` with `dims = 1:30`. We visualized the same markers above (Cdh5, Pecam1, Prox1 and Lyve1), but also realized at this junction that we had a very clear lab effect. In other words, cells collected from the same lab were clustering together. To remove this unwanted effect, we performed integration using sctransform-normalized data.

### Annotation with SingleR

Cells were annotated using a reference dataset obtained from [Endotheliomics](https://endotheliomics.shinyapps.io/ec_atlas/). Annotations included the following subtypes: Arterial, Capillary Arterial, Capillary, Capillary Venous, Venous, Interferon, Angiogenic and Lymphatic. After visualizing the annotations, Lymphatic sub-types were removed, as we are interested in better understanding the dynamic resilience of blood endothelial cells. 

### Pseudotime Analysis with Monocle

### Differential Expression Analysis

### Functional Enrichment Analysis


