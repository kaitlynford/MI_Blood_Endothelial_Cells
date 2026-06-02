# Single-cell RNA-sequencing analysis of blood endothelial cells following MI in adult male mice

## Authors
- Katie Ford (Katie.Ford@SeattleChildrens.org)
- Amy Leondardson (aleonardson@hotmail.com)
- Nick Chavkin (Nicholas.Chavkin@SeattleChildrens.org)

## Data

The murine data used in this analysis was integrated from three independent studies (Farbehi et al. 2019, Forte et al. 2020 and Tombor et al. 2021). All studies employed a ligation model, where the left anterior descending (LAD) coronary artery was constricted via surgery. Cells were collected at d0 (homeostasis), d1, d3, d5, d7, d14 and d28. Data was downloaded from Array Express and quantified using CellRanger. QC metrics employed in each paper were applied to each respective study.

These findings were validated with human scRNA-seq data from three independent studies (Koenig et al. 2022, Rao et al. 2021, Chaffin et al. 2022). Spatial transcriptomics data from human studies was obtained from Kuppe et al. 2022.

## Analysis

Please see details pertaining to murine scRNA-seq analysis below:

### Doublet detection

`scDblFinder` was used to detect doublets, and a `dbr` threshold of 0.10 was implemented.

### Standard Seurat Workflow and Integration

After removing doublets, we proceeded with a standard Seurat workflow, as follows: `Normalize Data`, `FindVariableFeatures`, `ScaleData`, `RunPCA`, `FindNeighbors`, `FindClusters` and `RunUMAP` with `dims = 1:30`. After visualizing all cells, we used `FeaturePlot` to visualize known endothelial cell markers (both blood and lymphatic): Cdh5, Pecam1, Prox1 and Lyve1. We proceeded with Seurat Clusters where expression in these cell-types was prominent. 

We then ran through the standard Seurat workflow again to visualize the distribution of blood and lymphatic endothelial cells: `RunPCA`, `FindNeighbors`, `FindClusters` and `RunUMAP` with `dims = 1:30`. We visualized the same markers above (Cdh5, Pecam1, Prox1 and Lyve1), but also realized at this junction that we had a very clear lab effect. In other words, cells collected from the same lab were clustering together. To remove this unwanted effect, we performed integration using sctransform-normalized data.

### Annotation with SingleR

Cells were annotated using a reference dataset obtained from [Endotheliomics](https://endotheliomics.shinyapps.io/ec_atlas/). Annotations included the following subtypes: Arterial, Capillary Arterial, Capillary, Capillary Venous, Venous, Interferon, Angiogenic and Lymphatic. After visualizing the annotations, Lymphatic sub-types were removed, as we are interested in better understanding the dynamic resilience of blood endothelial cells. 

### Differential Expression Analysis

Differential expression analysis was perfomed using `FindMarkers` from Seurat using the Wilcoxin Rank Sum test. For differential expression analysis, a min.pct of 25% was implemented. Differential expression analysis was performed at the pseudobulk level where all subtypes were combined, and within each unique subtype. All testing compared inflammatory, proliferative and mature timepoints to homeostasis (d0). EnhancedVolcano was used to visualize differentially expressed genes. Relevant intersections were identified by generating a 4-way VennDiagram, as well as PieChart to visualize the dyanmic behavior within each subtype.

### Gene Ontology Analysis

`enrichGO` from clusterProfiler was implemented for functional enrichment analysis. Given most genes could be grouped into two categories: those that are differentially expresed at "early" (Days 3 and/or 7 only) or "late" (Days 14 and/or 28 only) timepoints, we performed functional enrichment on these two subsets. The background was set to the expressed genes within each of these sets.

### Pseudotime Analysis with Monocle

Pseudotime analysis was performed using [Monocle 3](https://cole-trapnell-lab.github.io/monocle3/). After establishing trajectories, cells were ordered. To assess maturity, angiogenic cells were selected as the root principal points using a helper function detailed in the Monocle3 tutorial. To assess the arteriovenous continuum, venous cells were selected as the root principal points using a helper function detailed in the Monocle3 tutorial. This analysis was repeated after removing clusters with high percentages of angiogenic cells to better explore the arterial-venous continuum.

### Correlating Pseudotime Values with Expression

Pearson correlation values were calculated for pseudotime values and expression, specifically, the maturation pseudotime with normalized expression and and arteriovenous pseudotime with normalized expression. Moran’s I values were visualized against these correlation continuums using geom_point from ggplot2 (v. 3.5.2) to identify genes associated with the pseudotime continuum and associated with angiogenic, mature, venous and arterial fates. To further identify patterns associated with these fates, maturation and arteriovenous continuums were plotted against each other. 

### Intercellular Communication Analysis with CellChat

CellChat was used to explore cell-cell communication between blood endothelial cells, fibroblasts, lymphatic endothelial cells, mural cells, lymphoid cells and myeloid cells across three timepoints: d0 (homeostasis), d3 and d7 (early) and d14 and d28 (late). This is a [helpful tutorial](https://htmlpreview.github.io/?https://github.com/jinworks/CellChat/blob/master/tutorial/Comparison_analysis_of_multiple_datasets.html) for implementing CellChat.




