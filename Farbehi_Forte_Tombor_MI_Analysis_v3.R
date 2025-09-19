#### Meta-analysis of single-cell RNA-seq tissue ####
# Katie Ford
# October 7, 2024

#### Preliminary Steps ####
##### Establish the working directory #####
setwd("/data/hps/assoc/private/chavkin_lab/user/kford")

##### Load packages #####
library(Seurat)
library(readxl)
# library(SingleR)
library(tidyverse)
library(SummarizedExperiment)
library(reshape2)
library(batchelor)
library(SeuratWrappers)
library(RColorBrewer)
# library(scDblFinder)
library(glmGamPoi)
library(scales)
library(here)

##### Read and merge files #####
Fa_so <- readRDS(file = here("git", "blood_endothelial_project", "heart_failure_RDS_files", "Fa_so.rds"))
Fa_so
# An object of class Seurat 
# 19964 features across 20959 samples within 1 assay 
# Active assay: RNA (19964 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 2 dimensional reductions calculated: pca, umap

Fo_so <- readRDS(file = here("git", "blood_endothelial_project", "heart_failure_RDS_files", "Fo_so.rds"))
Fo_so
# An object of class Seurat 
# 32285 features across 40963 samples within 1 assay 
# Active assay: RNA (32285 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 2 dimensional reductions calculated: pca, umap

To_so <- readRDS(file = here("git", "blood_endothelial_project", "heart_failure_RDS_files", "To_so.rds"))
To_so
# An object of class Seurat 
# 32285 features across 10842 samples within 1 assay 
# Active assay: RNA (32285 features, 2000 variable features)
# 3 layers present: counts, data, scale.data
# 2 dimensional reductions calculated: pca, umap

MI_so <- merge(Fa_so, y = c(Fo_so, To_so), add.cell.ids = c("Farbehi", "Forte", "Tombor"))
MI_so
# An object of class Seurat 
# 33614 features across 72764 samples within 1 assay 
# Active assay: RNA (33614 features, 2000 variable features)
# 9 layers present: counts.Farbehi, counts.Forte, counts.Tombor, data.Farbehi, scale.data.Farbehi, data.Forte, scale.data.Forte, data.Tombor, scale.data.Tombor

head(MI_so[[]])
# orig.ident nCount_RNA nFeature_RNA samples percent.mt RNA_snn_res.0.5 seurat_clusters
# Farbehi_AAACCTGAGAACAATC-1    Farbehi       7603         2944      d0   2.643693               1               1
# Farbehi_AAACCTGAGCCTCGTG-1    Farbehi       1398          937      d0   1.072961               2               2
# Farbehi_AAACCTGCAAGGACTG-1    Farbehi       9708         3433      d0   2.698805               1               1
# Farbehi_AAACCTGCAGCCACCA-1    Farbehi       3117         1760      d0   1.187039              11              11
# Farbehi_AAACCTGGTCAAAGAT-1    Farbehi       4983         1680      d0   1.946619               8               8
# Farbehi_AAACCTGTCAACACTG-1    Farbehi       1234          842      d0   1.053485               2               2

table(MI_so[[]]$orig.ident, MI_so[[]]$samples)
#           d0   d1  d14  d28   d3   d5   d7
# Farbehi 8102    0    0    0 7513    0 5344
# Forte   6899 4225 6414 4979 5010 6705 6731
# Tombor  1799 1069 2236 3070 1637    0 1031

##### Save MI_so files #####
# saveRDS(MI_so, here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so.rds"))

MI_so <- readRDS(file = here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so.rds"))
MI_so
# An object of class Seurat 
# 33614 features across 72764 samples within 1 assay 
# Active assay: RNA (33614 features, 2000 variable features)
# 9 layers present: counts.Farbehi, counts.Forte, counts.Tombor, data.Farbehi, scale.data.Farbehi, data.Forte, scale.data.Forte, data.Tombor, scale.data.Tombor

#### Establish Color Palette ####
##### Subtypes #####
label_colors <- c("Arterial", "Capillary_Arterial", "Capillary", "Capillary_Venous", "Venous", "Angiogenic", "Interferon")
# class_colors <- hue_pal()(35)[c(3, 33, 26, 15, 21, 9, 6)]
class_colors <- c("#c80000", "#c86464", "#cc66cc", "#6464c8", "#0000c8", "#008000", "#d4d4d4")
names(class_colors) <- label_colors

###### With Lymphatic #######
label_colors_w_lymphatic <- c("Arterial", "Capillary_Arterial", "Capillary", "Capillary_Venous", "Venous", "Angiogenic", "Interferon", "Lymphatic")
class_colors_w_lymphatic <- hue_pal()(35)[c(3, 33, 26, 15, 21, 9, 6, 12)]
names(class_colors_w_lymphatic) <- label_colors_w_lymphatic

##### Original Identities #####
label_source_colors <- c("Farbehi", "Forte", "Tombor")
source_colors <- hue_pal()(25)[c(7, 11, 16)]
names(source_colors) <- label_source_colors

#### Quality Control Metrics ####
# Nick applied the same quality control metrics that were listed in each respective paper
##### Percentage of Mitochondria #####
pdf(here("git", "blood_endothelial_project", "figures", "100824", "ViolinPlot_MitochondrialPercentage.pdf"), height = 8, width = 10)
VlnPlot(MI_so, features = "percent.mt", group.by = "orig.ident", cols = source_colors)
dev.off()

##### Features of RNA #####
pdf(here("git", "blood_endothelial_project", "figures", "100824", "ViolinPlot_nFeatureRNA.pdf"), height = 8, width = 10)
VlnPlot(MI_so, features = "nFeature_RNA", group.by = "orig.ident", cols = source_colors)
dev.off()

##### Doublet Detection #####
# Verify the default assay is "RNA"
DefaultAssay(MI_so)
# [1] "RNA"

# Verify layers
Layers(MI_so)
# [1] "counts.Farbehi"     "counts.Forte"       "counts.Tombor"      "data.Farbehi"       "scale.data.Farbehi"
# [6] "data.Forte"         "scale.data.Forte"   "data.Tombor"        "scale.data.Tombor" 

# As we have several layers, we need to join them before continuing with the analysis, do that here.
MI_so <- JoinLayers(MI_so)

# Convert to single cell experiment object for doublet estimation
MI_so_SCE <- as.SingleCellExperiment(MI_so)
MI_so_SCE
# class: SingleCellExperiment 
# dim: 33614 72764 
# metadata(0):
#   assays(3): counts logcounts scaledata
# rownames(33614): Xkr4 Gm1992 ... AC234645.1 AC149090.1
# rowData names(0):
#   colnames(72764): Farbehi_AAACCTGAGAACAATC-1 Farbehi_AAACCTGAGCCTCGTG-1 ... Tombor_TTTGTCATCGCCAGCA-6
# Tombor_TTTGTCATCGTCGTTC-6
# colData names(8): orig.ident nCount_RNA ... seurat_clusters ident
# reducedDimNames(0):
#   mainExpName: RNA
# altExpNames(0):
  
# Use "set.seed" as a random number generator is used during doublet detection
set.seed(1)

MI_so_SCE_dbl <- scDblFinder(MI_so_SCE, samples = "orig.ident", dbr = 0.10)
MI_so_SCE_dbl
# class: SingleCellExperiment 
# dim: 33614 72764 
# metadata(1): scDblFinder.threshold
# assays(3): counts logcounts scaledata
# rownames(33614): Xkr4 Gm1992 ... AC234645.1 AC149090.1
# rowData names(0):
#   colnames(72764): Farbehi_AAACCTGAGAACAATC-1 Farbehi_AAACCTGAGCCTCGTG-1 ... Tombor_TTTGTCATCGCCAGCA-6
# Tombor_TTTGTCATCGTCGTTC-6
# colData names(13): orig.ident nCount_RNA ... scDblFinder.weighted scDblFinder.cxds_score
# reducedDimNames(0):
#   mainExpName: RNA
# altExpNames(0):

metadata(MI_so_SCE_dbl)
# $scDblFinder.threshold
# Farbehi     Forte    Tombor 
# 0.4453213 0.3902409 0.4421033 

table(colData(MI_so_SCE_dbl)$scDblFinder.class)
# singlet doublet 
# 66307    6457 

###### Add scores and classes back to Seurat object ######
# Class (e.g. Doublet or Singlet)
MI_so <- AddMetaData(MI_so, colData(MI_so_SCE_dbl)$scDblFinder.class, col.name = "scDblFinder.class")
# Score (Higher = more likely to be a doublet)
MI_so <- AddMetaData(MI_so, colData(MI_so_SCE_dbl)$scDblFinder.score, col.name = "scDblFinder.score")

###### Visualize Doublet Distribution ######
pdf(here("git", "blood_endothelial_project", "figures", "100824", "ViolinPlot_DoubletScores_by_Origin.pdf"), height = 8, width = 10)
VlnPlot(MI_so, features = "scDblFinder.score", group.by = "orig.ident", cols = source_colors)
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "ViolinPlot_DoubletScores_by_Class.pdf"), height = 8, width = 10)
VlnPlot(MI_so, features = "scDblFinder.score", group.by = "scDblFinder.class")
dev.off()

###### Remove Doublets ######

MI_so <- subset(MI_so, scDblFinder.class == "singlet")
MI_so
# An object of class Seurat 
# 33614 features across 66307 samples within 1 assay 
# Active assay: RNA (33614 features, 2000 variable features)
# 3 layers present: scale.data, data, counts

###### Save new rds file ######
# Save here in case we need to start over, we don't have to go back to the start.
# saveRDS(MI_so, here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_Doublets_Removed.rds"))
MI_so <- readRDS(file = here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_Doublets_Removed.rds"))


#### Review Quality Control Metrics Post Doublet ####
# Nick applied the same quality control metrics that were listed in each respective paper
##### Percentage of Mitochondria #####
pdf(here("git", "blood_endothelial_project", "figures", "100824", "ViolinPlot_MitochondrialPercentage_After_Doublet_Removal.pdf"), height = 8, width = 10)
VlnPlot(MI_so, features = "percent.mt", group.by = "orig.ident", cols = source_colors) + NoLegend()
dev.off()

##### Features of RNA #####
pdf(here("git", "blood_endothelial_project", "figures", "100824", "ViolinPlot_nFeatureRNA_After_Doublet_Removal.pdf"), height = 8, width = 10)
VlnPlot(MI_so, features = "nFeature_RNA", group.by = "orig.ident", cols = source_colors) + NoLegend()
dev.off()


#### Standard Seurat Workflow ####
DefaultAssay(MI_so)
# [1] "RNA"

MI_so <- NormalizeData(object = MI_so)
# Normalizing layer: counts
# Performing log-normalization
# 0%   10   20   30   40   50   60   70   80   90   100%
#   [----|----|----|----|----|----|----|----|----|----|
#      **************************************************|
MI_so <- FindVariableFeatures(object = MI_so)
# Finding variable features for layer counts
# Calculating gene variances
# 0%   10   20   30   40   50   60   70   80   90   100%
#   [----|----|----|----|----|----|----|----|----|----|
#      **************************************************|
#      Calculating feature variances of standardized and clipped values
#    0%   10   20   30   40   50   60   70   80   90   100%
#      [----|----|----|----|----|----|----|----|----|----|
#         **************************************************|
MI_so <- ScaleData(MI_so)
# Centering and scaling data matrix
# |=============================================================================================================| 100%
# Warning: Different features in new layer data than already exists for scale.data
MI_so <- RunPCA(MI_so) # Run a principal component analysis dimensionality reduction'PC_ 1 
# Positive:  Fcer1g, Tyrobp, Cd52, Ctss, Alox5ap, Lyz2, Coro1a, Srgn, Ctsc, Lgals3 
# Wfdc17, Cotl1, Fcgr3, Lcp1, Spi1, Ms4a6c, Lst1, Cd68, Ccl6, Tpd52 
# C5ar1, Lilrb4a, Ms4a6d, Plek, Cd14, Ccl9, Fyb, Cd300c2, Csf1r, Aif1 
# Negative:  Igfbp7, Sparc, Dcn, Bgn, Serpinh1, Serping1, Mgp, Col1a2, Ccdc80, Lum 
# Fstl1, Pcolce, Col3a1, Dpt, Htra3, Mfap5, Gsn, Gpx3, Col1a1, Rbp1 
# Serpinf1, Mmp2, Rarres2, Igfbp4, Ogn, Fbln1, Fbln2, Smoc2, Meg3, Cfh 
# PC_ 2 
# Positive:  Fabp4, Cav1, Cd36, Gpihbp1, Egfl7, Cdh5, Flt1, Mgll, Emcn, Esam 
# Ly6c1, Cavin2, Pecam1, Cyyr1, Tspan13, Adgrl4, Cd300lg, Icam2, Kdr, Ushbp1 
# Cdh13, Tcf15, Tspan7, Etl4, Kitl, Lims2, Gimap6, Ptprm, Ptprb, C1qtnf9 
# Negative:  Lgals1, Ftl1, Fth1, Col1a2, Ifi27l2a, Col3a1, Bgn, Col1a1, Gsn, Mt1 
# Lum, Serping1, Gpx3, Dcn, Serpinf1, Dpt, Mfap5, Htra3, Pcolce, Mmp2 
# Ogn, Fbln1, Cfh, Nupr1, Ccdc80, Fstl1, Apoe, Meg3, Igfbp4, Rbp1 
# PC_ 3 
# Positive:  Cd79a, Igkc, Cd79b, Ly6d, Ptprcap, Bank1, Iglc2, H2-DMb2, Iglc3, Ms4a1 
# Ighm, Ighd, Ccr7, Fcmr, Ltb, Gm31243, Satb1, Gm8369, H2-Ob, Ripor2 
# Ikzf3, Ralgps2, Pax5, Cd2, Mzb1, Cd37, Siglecg, Blk, Fcer2a, BE692007 
# Negative:  Ctsb, Psap, Cst3, Grn, Ctsd, Ftl1, Fabp5, Lyz2, Selenop, Plin2 
# Cd68, Prdx1, Ms4a6d, Lgmn, Cd36, Fcgr3, Dab2, Trem2, Lgals3, Cstb 
# C3ar1, Apoe, Ccl9, C5ar1, C1qb, Pf4, Ms4a7, Spp1, Fcgr1, Aif1 
# PC_ 4 
# Positive:  Plac9, Ndufb1, Septin7, Gab2, Atp5pb, H2az1, Zfpm2, Airn, Septin11, Slc8a1 
# Sox5, Glp2r, Eda, Maml2, Gm36535, Kcnt2, H2az2, Septin8, Stmp1, H2aj 
# Ext1, Arhgap24, Gpc6, Arl15, Rora, Macroh2a1, Niban1, Tenm3, Etv6, Ldlrad4 
# Negative:  H2afz, Gm42418, Hist1h2bc, Slc9a3r2, Hist1h1c, Cthrc1, H2afx, Gm26917, Acta2, Postn 
# Stmn1, Timp1, Tagln, Tmem176b, Ecrg4, Mfap4, Comp, Birc5, Lox, Csrp2 
# Clu, Cpe, Pclaf, Lilr4b, Fmod, Sfrp2, Cdca3, Dkk3, Cdca8, Crlf1 
# PC_ 5 
# Positive:  C1qc, C1qa, C1qb, Ms4a7, Fcrls, Trem2, Ly86, Aif1, Lgmn, Cxcl16 
# C3ar1, Apoe, Cd72, Adgre1, Cd74, Ctsh, Hpgds, H2-Aa, Selenop, H2-Ab1 
# H2-Eb1, Grn, Rgs10, Ctss, Ctsc, Cd83, Slamf9, Ctsb, Pld4, Cd48 
# Negative:  S100a8, S100a9, Il1r2, Cxcr2, Slpi, Hdc, Retnlg, Mmp9, Wfdc21, Slc7a11 
# Trem1, Csf3r, Ifitm1, Cstdc4, Hp, Stfa2l1, Pglyrp1, Gsr, Clec4e, Mxd1 
# Il1b, H2-Q10, Arg2, Hcar2, Lcn2, Acod1, Clec4d, Lrg1, Slfn1, Mcemp1 
MI_so <- FindNeighbors(object = MI_so) # Compute k.param nearest neighbors
# Computing nearest neighbor graph
# Computing SNN
MI_so <- FindClusters(object = MI_so) # Identify clusters of cells by a shared nearest neighbor (SNN)
# Modularity Optimizer version 1.3.0 by Ludo Waltman and Nees Jan van Eck
# 
# Number of nodes: 66307
# Number of edges: 2114987
# 
# Running Louvain algorithm...
# 0%   10   20   30   40   50   60   70   80   90   100%
#   [----|----|----|----|----|----|----|----|----|----|
#      **************************************************|
#      Maximum modularity in 10 random starts: 0.9065
#    Number of communities: 35
#    Elapsed time: 17 seconds
MI_so <- RunUMAP(object = MI_so, dims = 1:30) # Run another dimensional reduction technique
# 14:08:59 UMAP embedding parameters a = 0.9922 b = 1.112
# 14:08:59 Read 66307 rows and found 30 numeric columns
# 14:08:59 Using Annoy for neighbor search, n_neighbors = 30
# 14:08:59 Building Annoy index with metric = cosine, n_trees = 50
# 0%   10   20   30   40   50   60   70   80   90   100%
#   [----|----|----|----|----|----|----|----|----|----|
#      **************************************************|
#      14:09:07 Writing NN index file to temp file /tmp/RtmpHQ9Wy9/file2299ea45a423a9
#    14:09:07 Searching Annoy index using 1 thread, search_k = 3000
#    14:09:31 Annoy recall = 100%
#    14:09:32 Commencing smooth kNN distance calibration using 1 thread with target n_neighbors = 30
#    14:09:35 Initializing from normalized Laplacian + noise (using RSpectra)
#    14:09:46 Commencing optimization for 200 epochs, with 2886590 positive edges
#    Using method 'umap'
#    0%   10   20   30   40   50   60   70   80   90   100%
#      [----|----|----|----|----|----|----|----|----|----|
#         **************************************************|
#         14:10:11 Optimization finished

pdf(here("git", "blood_endothelial_project", "figures", "100824", "UMAP_OriginalIdentity.pdf"), height = 5, width = 6)
DimPlot(MI_so, reduction = "umap", group.by = "orig.ident", label = TRUE, cols = source_colors)
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "UMAP_Seurat_Clusters.pdf"), height = 5, width = 6)
DimPlot(MI_so, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
dev.off()

##### Identify Endothelial and Lymphatic Markers #####
DefaultAssay(MI_so)
# [1] "RNA"

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Cdh5_Feature_Plot_All_Cell_Types_Split.pdf"), height = 4, width = 12)
Cdh5_All_Cell_Types <- FeaturePlot(object = MI_so, features = 'Cdh5', split.by = "orig.ident")
Cdh5_All_Cell_Types
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Pecam1_Feature_Plot_All_Cell_Types.pdf"), height = 5, width = 6)
Pecam1_All_Cell_Types <- FeaturePlot(object = MI_so, features = 'Pecam1')
Pecam1_All_Cell_Types
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Prox1_Feature_Plot_All_Cell_Types_Split.pdf"), height = 4, width = 12)
Prox1_All_Cell_Types <- FeaturePlot(object = MI_so, features = 'Prox1', split.by = "orig.ident")
Prox1_All_Cell_Types
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Lyve1_Feature_Plot_All_Cell_Types.pdf"), height = 5, width = 6)
Lyve1_All_Cell_Types <- FeaturePlot(object = MI_so, features = 'Lyve1')
Lyve1_All_Cell_Types
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Feature_Plots_All_Cell_Types.pdf"), height = 8, width = 8)
Cdh5_All_Cell_Types + Pecam1_All_Cell_Types + Prox1_All_Cell_Types + Lyve1_All_Cell_Types + patchwork::plot_layout(ncol = 2)
dev.off()

#### Subset to retain all endothelial clusters after reviewing above feature plots ####
MI_so <- subset(MI_so, seurat_clusters == "1" | seurat_clusters == "7" | 
seurat_clusters == "13" | seurat_clusters =="23")

#### Run through standard Seurat workflow ####
MI_so <- RunPCA(MI_so)
MI_so <- FindNeighbors(object = MI_so)
MI_so <- FindClusters(object = MI_so)
MI_so <- RunUMAP(object = MI_so, dims = 1:30)

##### View plots after subsetting to retain endothelial cells Cell#####
pdf(here("git", "blood_endothelial_project", "figures", "100824", "UMAP_OriginalIdentity_Endothelial.pdf"), height = 5, width = 6)
DimPlot(MI_so, reduction = "umap", group.by = "orig.ident", label = TRUE, cols = source_colors)
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Cdh5_Feature_Plot_Endothelial.pdf"), height = 5, width = 6)
Cdh5_Endothelial <- FeaturePlot(object = MI_so, features = 'Cdh5')
Cdh5_Endothelial
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Pecam1_Feature_Plot_Endothelial.pdf"), height = 5, width = 6)
Pecam1_Endothelial <- FeaturePlot(object = MI_so, features = 'Pecam1')
Pecam1_Endothelial
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Prox1_Feature_Plot_Endothelial.pdf"), height = 5, width = 6)
Prox1_Endothelial <- FeaturePlot(object = MI_so, features = 'Prox1')
Prox1_Endothelial
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Lyve1_Feature_Plot_Endothelial.pdf"), height = 5, width = 6)
Lyve1_Endothelial <- FeaturePlot(object = MI_so, features = 'Lyve1')
Lyve1_Endothelial
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Feature_Plots_Endothelial.pdf"), height = 8, width = 8)
Cdh5_Endothelial + Pecam1_Endothelial + Prox1_Endothelial + Lyve1_Endothelial + patchwork::plot_layout(ncol = 2)
dev.off()

# After viewing plots, it is clear that cells are separating by the lab that they were collected in
# To try and remove any lab effects, we will perform SCTransfrom/integration

#### Integrate Datasets with SCTransform ####
options(future.globals.maxSize = 3e+09)

##### Split object #####
MI_so <- SplitObject(MI_so, split.by = "orig.ident")

##### SCTransform data #####
MI_so <- lapply(X = MI_so, FUN = SCTransform)

###### See output below ######
# Running SCTransform on assay: RNA
# Running SCTransform on layer: counts
# vst.flavor='v2' set. Using model with fixed slope and excluding poisson genes.
# Variance stabilizing transformation of count matrix of size 19925 by 19010
# Model formula is y ~ log_umi
# Get Negative Binomial regression parameters per gene
# Using 2000 genes, 5000 cells
# Found 244 outliers - those will be ignored in fitting/regularization step
# 
# Second step: Get residuals using fitted parameters for 19925 genes
# Computing corrected count matrix for 19925 genes
# Calculating gene attributes
# Wall clock passed: Time difference of 42.45739 secs
# Determine variable features
# Centering data matrix
# |==============================================================================================================| 100%
# Getting residuals for block 1(of 4) for counts dataset
# Getting residuals for block 2(of 4) for counts dataset
# Getting residuals for block 3(of 4) for counts dataset
# Getting residuals for block 4(of 4) for counts dataset
# Centering data matrix
# |==============================================================================================================| 100%
# Finished calculating residuals for counts
# Set default assay to SCT
# Running SCTransform on assay: RNA
# Running SCTransform on layer: counts
# vst.flavor='v2' set. Using model with fixed slope and excluding poisson genes.
# Variance stabilizing transformation of count matrix of size 18387 by 37114
# Model formula is y ~ log_umi
# Get Negative Binomial regression parameters per gene
# Using 2000 genes, 5000 cells
# Found 609 outliers - those will be ignored in fitting/regularization step
# 
# Second step: Get residuals using fitted parameters for 18387 genes
# Computing corrected count matrix for 18387 genes
# Calculating gene attributes
# Wall clock passed: Time difference of 1.10077 mins
# Determine variable features
# Centering data matrix
# |==============================================================================================================| 100%
# Getting residuals for block 1(of 8) for counts dataset
# Getting residuals for block 2(of 8) for counts dataset
# Getting residuals for block 3(of 8) for counts dataset
# Getting residuals for block 4(of 8) for counts dataset
# Getting residuals for block 5(of 8) for counts dataset
# Getting residuals for block 6(of 8) for counts dataset
# Getting residuals for block 7(of 8) for counts dataset
# Getting residuals for block 8(of 8) for counts dataset
# Centering data matrix
# |==============================================================================================================| 100%
# Finished calculating residuals for counts
# Set default assay to SCT
# Running SCTransform on assay: RNA
# Running SCTransform on layer: counts
# vst.flavor='v2' set. Using model with fixed slope and excluding poisson genes.
# Variance stabilizing transformation of count matrix of size 16902 by 10183
# Model formula is y ~ log_umi
# Get Negative Binomial regression parameters per gene
# Using 2000 genes, 5000 cells
# Found 257 outliers - those will be ignored in fitting/regularization step
# 
# Second step: Get residuals using fitted parameters for 16902 genes
# Computing corrected count matrix for 16902 genes
# Calculating gene attributes
# Wall clock passed: Time difference of 22.15292 secs
# Determine variable features
# Centering data matrix
# |==============================================================================================================| 100%
# Getting residuals for block 1(of 3) for counts dataset
# Getting residuals for block 2(of 3) for counts dataset
# Getting residuals for block 3(of 3) for counts dataset
# Centering data matrix
# |==============================================================================================================| 100%
# Finished calculating residuals for counts
# Set default assay to SCT
# Warning messages:
#   1: In size + sum(size_args, na.rm = FALSE) :
#   NAs produced by integer overflow
# 2: In size + sum(size_args, na.rm = FALSE) :
#   NAs produced by integer overflow
# 3: In size + sum(size_args, na.rm = FALSE) :
#   NAs produced by integer overflow
# 4: In size + sum(size_args, na.rm = FALSE) :
#   NAs produced by integer overflow

MI_so
##### Integrate Data #####

###### Select the integration features and prep integration #######
# We have chosen to return 3000.
features <- SelectIntegrationFeatures(object.list = MI_so, nfeatures = 3000)

# Take the above list of features and outputs a list of Seurat objects with the scale.data slots only 
# containing the required anchor features.
MI_so <- PrepSCTIntegration(object.list = MI_so, anchor.features = features)

# Find a set of anchors between Seurat objects. These are later used in IntegrateData.
# I would recommend adjusting k.anchor by your data. The default is "5," which seems low IMO.
# k.anchors is how many neighbors to use when picking anchors-- increasing it will increase the
# strength of the alignment. In the attached tutorial, the developers recommend setting it to 20.
# Additionally, we have selected the reciprocal PCA (rpca) dimensional reduction when finding anchors. 
# Before using IntegrateData this way, we were using IntegrateLayers, and found that it was the most
# conservative of the options vs harmony/cca. 
MI_so <- FindIntegrationAnchors(object.list = MI_so, normalization.method = "SCT",
                                anchor.features = features, dims = 1:30, reduction = "rpca", k.anchor = 20)

MI_so_Integrated <- IntegrateData(anchorset = MI_so, normalization.method = "SCT", dims = 1:30)
MI_so_Integrated
# An object of class Seurat 
# 52982 features across 11807 samples within 3 assays 
# Active assay: integrated (3000 features, 3000 variable features)
# 2 layers present: data, scale.data
# 2 other assays present: RNA, SCT

# Run PCA
MI_so_Integrated <- RunPCA(MI_so_Integrated, verbose = FALSE)

MI_so_Integrated <- FindNeighbors(object = MI_so_Integrated) # Compute k.param nearest neighbors
# Computing nearest neighbor graph
# Computing SNN
MI_so_Integrated <- FindClusters(object = MI_so_Integrated)

# Run UMAP
MI_so_Integrated <- RunUMAP(MI_so_Integrated, reduction = "pca", dims = 1:30)

pdf(here("git", "blood_endothelial_project", "figures", "100824", "UMAP_OriginalIdentity_Endothelial_After_Integration.pdf"), height = 5, width = 6)
DimPlot(MI_so_Integrated, reduction = "umap", group.by = "orig.ident", label = TRUE, cols = source_colors)
dev.off()

DefaultAssay(MI_so_Integrated) <- "RNA"
pdf(here("git", "blood_endothelial_project", "figures", "100824", "Cdh5_Feature_Plot_Endothelial_After_Integration.pdf"), height = 5, width = 6)
Cdh5_Endothelial_After_Integration <- FeaturePlot(object = MI_so_Integrated, features = 'Cdh5')
Cdh5_Endothelial_After_Integration
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Pecam1_Feature_Plot_Endothelial_After_Integration.pdf"), height = 5, width = 6)
Pecam1_Endothelial_After_Integration <- FeaturePlot(object = MI_so_Integrated, features = 'Pecam1')
Pecam1_Endothelial_After_Integration
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Prox1_Feature_Plot_Endothelial_After_Integration.pdf"), height = 5, width = 6)
Prox1_Endothelial_After_Integration <- FeaturePlot(object = MI_so_Integrated, features = 'Prox1')
Prox1_Endothelial_After_Integration
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Lyve1_Feature_Plot_Endothelial_After_Integration.pdf"), height = 5, width = 6)
Lyve1_Endothelial_After_Integration <- FeaturePlot(object = MI_so_Integrated, features = 'Lyve1')
Lyve1_Endothelial_After_Integration
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Feature_Plots_Endothelial_After_Integration.pdf"), height = 8, width = 8)
Cdh5_Endothelial_After_Integration + Pecam1_Endothelial_After_Integration + Prox1_Endothelial_After_Integration + Lyve1_Endothelial_After_Integration + patchwork::plot_layout(ncol = 2)
dev.off()

MI_so_Integrated[[]]
MI_so_Integrated

# Below I have included the code for how I assembled the reference, however, I have saved it
# to skip the following steps. I have added ###'s to skip over this portion, however, you
# can expand and view them in RStudio.
# The key information regarding the reference is where it is from, and I have copied the link below:
# https://endotheliomics.shinyapps.io/ec_atlas/ 

Heart_Data <- readxl::read_excel(here("git", "blood_endothelial_project", "annotation_files", "Data_Heart.xlsx"), col_names = TRUE)
dim(Heart_Data)
# [1] 11174  3220
Heart_Metadata <- readxl::read_excel(here("git", "blood_endothelial_project", "annotation_files", "Metadata_Heart.xlsx"), col_names = TRUE)
dim(Heart_Metadata)
# [1] 3219    2

# We will need to remove duplicate features
Heart_Data <- Heart_Data[!Heart_Data$Feature %in% names(which(table(Heart_Data$Feature)>1)),]
Heart_Data_2 <- Heart_Data[, -1]
Heart_Data_2 <- as.data.frame(Heart_Data_2)
rownames(Heart_Data_2) <- Heart_Data$Feature
# [1] 11172  3219

Heart_Metadata_2 <- dplyr::filter(Heart_Metadata, Observation == colnames(Heart_Data_2))
# Heart_Metadata_3 <- dplyr::filter(Heart_Metadata_2, !Cluster == "lymphatic")
dim(Heart_Metadata_2)
# [1] 3219    2

# unique(Heart_Metadata_2$Cluster)
Heart_Data_2 <- subset(Heart_Data_2, select= Heart_Metadata_2$Observation)
dim(Heart_Data_2)
# [1] 11172  3219

HeartSE <- SummarizedExperiment(assays = list(logcounts = Heart_Data_2), colData = Heart_Metadata_2)
# class: SummarizedExperiment
# dim: 11172 3100
# metadata(0):
#   assays(1): logcounts
# rownames(11172): Sox17 Mrpl15 ... Col17a1 Plekhs1
# rowData names(0):
#   colnames(3100): AAACCTGAGCCGATTT_heart AAACCTGCAGGATCGA_heart ...
# TTTGTCACACCTCGGA_heart TTTGTCAGTTTAGCTG_heart
# colData names(2): Observation Cluster

#### Annotation with SingleR ####
# SingleR Annotation can be performed with either the normalized or raw counts.
# I will use the Raw Counts here, but normalized counts can be extracted with the following.
# Norm_Counts <- LayerData(MI_Blood_Endothelial, assay = "RNA", layer = 'data')
DefaultAssay(MI_so_Integrated) <- "RNA"
MI_so_Integrated <- JoinLayers(MI_so_Integrated)
Raw_Counts <- MI_so_Integrated[["RNA"]]$counts
# Raw_Counts <- LayerData(MI_so_Integrated, assay = "RNA")

dim(Raw_Counts)
# 33614 11807
Annotation <- SingleR(test = Raw_Counts, ref = HeartSE, labels = HeartSE$Cluster, de.method = 'wilcox')

# Note regarding pruned labels from the PDF:  a character vector containing the pruned labels where “low-quality” labels
# are replaced with NAs. Only added if prune=TRUE.
MI_so_Integrated <- AddMetaData(MI_so_Integrated, Annotation$pruned.labels, col.name = 'SingleR_Labels')
MI_so_Integrated <- AddMetaData(MI_so_Integrated, Annotation$scores, col.name = c('SingleR_Scores_Angiogenic',
                                                                                          'SingleR_Scores_Arterial',
                                                                                          'SingleR_Scores_Capillary',
                                                                                          'SingleR_Scores_Capillary_Arterial',
                                                                                          'SingleR_Scores_Capillary_Venous',
                                                                                          'SingleR_Scores_Interferon',
                                                                                          'SingleR_Scores_Venous',
                                                                                          'SingleR_Scores_Lymphatic'))


MI_so_Integrated[[]]$SingleR_Labels <- gsub("large vein", "Venous", MI_so_Integrated[[]]$SingleR_Labels)
MI_so_Integrated[[]]$SingleR_Labels <- gsub("capillary venous", "Capillary_Venous", MI_so_Integrated[[]]$SingleR_Labels)
MI_so_Integrated[[]]$SingleR_Labels <- gsub("angiogenic", "Angiogenic", MI_so_Integrated[[]]$SingleR_Labels)
MI_so_Integrated[[]]$SingleR_Labels <- gsub("capillary arterial", "Capillary_Arterial", MI_so_Integrated[[]]$SingleR_Labels)
MI_so_Integrated[[]]$SingleR_Labels <- gsub("interferon", "Interferon", MI_so_Integrated[[]]$SingleR_Labels)
MI_so_Integrated[[]]$SingleR_Labels <- gsub("artery", "Arterial", MI_so_Integrated[[]]$SingleR_Labels)
MI_so_Integrated[[]]$SingleR_Labels <- gsub("capillary", "Capillary", MI_so_Integrated[[]]$SingleR_Labels)
MI_so_Integrated[[]]$SingleR_Labels <- gsub("lymphatic", "Lymphatic", MI_so_Integrated[[]]$SingleR_Labels)

table(MI_so_Integrated$SingleR_Labels)
# Angiogenic           Arterial          Capillary Capillary_Arterial   Capillary_Venous         Interferon 
# 1081                546               3657               3211                673               1003 
# Lymphatic             Venous 
# 544               1068 

pdf(here("git", "blood_endothelial_project", "figures", "100824", "UMAP_Endothelial_SingleR.pdf"), height = 5, width = 7)
DimPlot(MI_so_Integrated, reduction = "umap", group.by = "SingleR_Labels", cols = class_colors_w_lymphatic)
dev.off()

##### Remove Lymphatic Cells #####
MI_so_Integrated_rm_Lymphatic <- subset(MI_so_Integrated, SingleR_Labels == "Angiogenic" | SingleR_Labels == "Arterial" | 
                  SingleR_Labels == "Capillary" | SingleR_Labels =="Capillary_Arterial" |
                  SingleR_Labels == "Capillary_Venous" | SingleR_Labels =="Interferon" |
                  SingleR_Labels == "Venous")


pdf(here("git", "blood_endothelial_project", "figures", "100824", "UMAP_Blood_Endothelial_SingleR.pdf"), height = 5, width = 7)
DimPlot(MI_so_Integrated_rm_Lymphatic, reduction = "umap", group.by = "SingleR_Labels", cols = class_colors)
dev.off()

##### Save RDS File After Seurat Analysis is Complete #####
# saveRDS(MI_so_Integrated_rm_Lymphatic, here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_Integrated_rm_Lymphatic.rds"))

MI_so_Blood_Endothelial <- readRDS(file = here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_Integrated_rm_Lymphatic.rds"))

##### Factors #####
MI_so_Blood_Endothelial$samples <- factor(x = MI_so_Blood_Endothelial$samples, levels = c("d0", "d1", "d3", "d5", "d7", "d14", "d28"))

MI_so_Blood_Endothelial$SingleR_Labels <- factor(x = MI_so_Blood_Endothelial$SingleR_Labels, levels = c("Angiogenic", "Venous", "Capillary_Venous", "Capillary", "Capillary_Arterial", "Arterial", "Interferon"))

table(MI_so_Blood_Endothelial$samples, MI_so_Blood_Endothelial$orig.ident)

DefaultAssay(MI_so_Blood_Endothelial)
# [1] "RNA"

pdf(here("git", "blood_endothelial_project", "figures", "100824", "120624_UMAP_Blood_Endothelial_SingleR_Updated_Color.pdf"), height = 5, width = 7)
DimPlot(MI_so_Blood_Endothelial, reduction = "umap", group.by = "SingleR_Labels", cols = class_colors)
dev.off()

#### Verification of Annotation with Dot and Feature Plots ####


# Read in a file containing genes that we would expect to see in each of the subtypes
# This is the "Marker Set" from the database
Heart_Marker_Set_Table <- readxl::read_excel(here("git", "blood_endothelial_project", "annotation_files", "HeartMarkerSetTable.xlsx"), col_names = TRUE)

Arterial_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$artery
CapArt_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$`capillary arterial`
Capillary_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$capillary
CapVen_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$`capillary venous`
Venous_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$`large vein`
Angio_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$angiogenic
Interferon_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$interferon

Blood_Endothelial_Integrated_MS <- AddModuleScore(object = MI_so_Blood_Endothelial, 
                                            features = c(list(Arterial_Heart_Marker_Set_Table), 
                                                         list(CapArt_Heart_Marker_Set_Table), 
                                                         list(Capillary_Heart_Marker_Set_Table),
                                                         list(CapVen_Heart_Marker_Set_Table),
                                                         list(Venous_Heart_Marker_Set_Table),
                                                         list(Angio_Heart_Marker_Set_Table),
                                                         list(Interferon_Heart_Marker_Set_Table)), 
                                            assay = "RNA", search = T, name = c("Art","CapArt","Cap", "CapVen", "Ven", "Ang", "Int"))


Blood_Endothelial_Integrated_MS <- SetIdent(Blood_Endothelial_Integrated_MS, value = "samples")


DotPlot_Labels_By_Day <-DotPlot(Blood_Endothelial_Integrated_MS, features = c("Int7",
                                                                              "Art1",
                                                                              "CapArt2",
                                                                              "Cap3",
                                                                              "CapVen4",
                                                                              "Ven5",
                                                                              "Ang6"), group.by = "samples", idents = c("d0", "d3", "d7", "d14", "d28")) + coord_flip()

pdf(here("git", "blood_endothelial_project", "figures", "100824","DotPlots_ModuleScores_SubType.pdf"), height = 8, width = 10)
DotPlot_Labels_By_Day
dev.off()

# saveRDS(Blood_Endothelial_Integrated_MS, here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_Integrated_rm_Lymphatic_with_ModuleScores.rds"))


# Note that not all genes were present in the list FYI
Arterial_Features <- FeaturePlot(Blood_Endothelial_Integrated_MS, features = "Art1") +
  scale_color_gradientn( colours = c('lightgrey', 'blue'),  limits = c(-0.2, 0.2)) +
  labs(x = "UMAP1", y = "UMAP2") + ggtitle(label = "", subtitle = "Arterial")

Arterial_Capillary_Features <- FeaturePlot(Blood_Endothelial_Integrated_MS, features = "CapArt2") +
  scale_color_gradientn( colours = c('lightgrey', 'blue'),  limits = c(-0.2, 0.2)) +
  labs(x = "UMAP1", y = "UMAP2") + ggtitle(label = "", subtitle = "Capillary Arterial")

Capillary_Features <- FeaturePlot(Blood_Endothelial_Integrated_MS, features = "Cap3") +
  scale_color_gradientn( colours = c('lightgrey', 'blue'),  limits = c(-0.2, 0.2)) +
  labs(x = "UMAP1", y = "UMAP2") + ggtitle(label = "", subtitle = "Capillary")

Capillary_Venous_Features <- FeaturePlot(Blood_Endothelial_Integrated_MS, features = "CapVen4") +
  scale_color_gradientn( colours = c('lightgrey', 'blue'),  limits = c(-0.2, 0.2)) +
  labs(x = "UMAP1", y = "UMAP2") + ggtitle(label = "", subtitle = "Capillary Venous")

Venous_Features <- FeaturePlot(Blood_Endothelial_Integrated_MS, features = "Ven5") +
  scale_color_gradientn( colours = c('lightgrey', 'blue'),  limits = c(-0.2, 0.2)) +
  labs(x = "UMAP1", y = "UMAP2") + ggtitle(label = "", subtitle = "Venous")

Angiogenic_Features <- FeaturePlot(Blood_Endothelial_Integrated_MS, features = "Ang6") +
  scale_color_gradientn( colours = c('lightgrey', 'blue'),  limits = c(-0.2, 0.2)) +
  labs(x = "UMAP1", y = "UMAP2") + ggtitle(label = "", subtitle = "Angiogenic")

Interferon_Features <- FeaturePlot(Blood_Endothelial_Integrated_MS, features = "Int7") +
  scale_color_gradientn( colours = c('lightgrey', 'blue'),  limits = c(-0.2, 0.2)) +
  labs(x = "UMAP1", y = "UMAP2") + ggtitle(label = "", subtitle = "Interferon")

pdf(here("git", "blood_endothelial_project", "figures", "100824", "FeaturePlots_ModuleScores_SubType.pdf"), height = 3, width = 20)
Angiogenic_Features + Venous_Features + Capillary_Venous_Features + Capillary_Features + 
  Arterial_Capillary_Features + Arterial_Features + Interferon_Features + patchwork::plot_layout(nrow = 1, ncol = 7)
dev.off()

# write.csv(Blood_Endothelial_Integrated_MS[[]], file = "Endothelial_Integrated_ModuleScores.csv")

#### SingleR Scores Over Time ####
Arterial_Table <- dplyr::filter(Blood_Endothelial_Integrated_MS[[]], SingleR_Labels == "Arterial")
Arterial_Table <- Arterial_Table[, c("samples", "SingleR_Labels", "SingleR_Scores_Arterial")]
colnames(Arterial_Table) <- c("samples", "SingleR_Labels", "Score")

Capillary_Arterial_Table <- dplyr::filter(Blood_Endothelial_Integrated_MS[[]], SingleR_Labels == "Capillary_Arterial")
Capillary_Arterial_Table <- Capillary_Arterial_Table[, c("samples", "SingleR_Labels", "SingleR_Scores_Capillary_Arterial")]
colnames(Capillary_Arterial_Table) <- c("samples", "SingleR_Labels", "Score")

Capillary_Table <- dplyr::filter(Blood_Endothelial_Integrated_MS[[]], SingleR_Labels == "Capillary")
Capillary_Table <- Capillary_Table[, c("samples", "SingleR_Labels", "SingleR_Scores_Capillary")]
colnames(Capillary_Table) <- c("samples", "SingleR_Labels", "Score")

Capillary_Venous_Table <- dplyr::filter(Blood_Endothelial_Integrated_MS[[]], SingleR_Labels == "Capillary_Venous")
Capillary_Venous_Table <- Capillary_Venous_Table[, c("samples", "SingleR_Labels", "SingleR_Scores_Capillary_Venous")]
colnames(Capillary_Venous_Table) <- c("samples", "SingleR_Labels", "Score")

Venous_Table <- dplyr::filter(Blood_Endothelial_Integrated_MS[[]], SingleR_Labels == "Venous")
Venous_Table <- Venous_Table[, c("samples", "SingleR_Labels", "SingleR_Scores_Venous")]
colnames(Venous_Table) <- c("samples", "SingleR_Labels", "Score")

Angiogenic_Table <- dplyr::filter(Blood_Endothelial_Integrated_MS[[]], SingleR_Labels == "Angiogenic")
Angiogenic_Table <- Angiogenic_Table[, c("samples", "SingleR_Labels", "SingleR_Scores_Angiogenic")]
colnames(Angiogenic_Table) <- c("samples", "SingleR_Labels", "Score")

Interferon_Table <- dplyr::filter(Blood_Endothelial_Integrated_MS[[]], SingleR_Labels == "Interferon")
Interferon_Table <- Interferon_Table[, c("samples", "SingleR_Labels", "SingleR_Scores_Interferon")]
colnames(Interferon_Table) <- c("samples", "SingleR_Labels", "Score")

All_Types <- rbind(Angiogenic_Table, Arterial_Table, Capillary_Table, Capillary_Arterial_Table,
                   Capillary_Venous_Table, Interferon_Table, Venous_Table)

All_Types$SingleR_Labels <- factor(x = All_Types$SingleR_Labels, levels = c("Arterial",  "Capillary_Arterial", "Capillary", "Capillary_Venous", "Venous", "Angiogenic", "Interferon"))


BoxPlots_for_Scoring <- All_Types %>%
  ggplot(aes(x = samples, y = Score, fill = SingleR_Labels, color = SingleR_Labels)) +
  geom_boxplot(aes(alpha = 0.8)) +
  scale_color_manual(values = class_colors) +
  scale_fill_manual(values = class_colors) +
  # geom_text(colour = "black", size = 2, position = position_stack(vjust = 0.5)) +
  scale_y_continuous(limits = c(0, 1)) +
  ylab("SingleR Scores by Assigned Cell Type") +
  facet_grid(SingleR_Labels ~ ., scales = "free", space = "free") + 
  xlab("Sample Day") +
  theme_light() +
  theme_classic()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "SingleR_Scoring_by_Day.pdf"), height = 8, width = 10)
BoxPlots_for_Scoring
dev.off()

All_Types_Subset <- dplyr::filter(All_Types, samples == "d0" | samples == "d3" | samples == "d7" | samples == "d14" | samples == "d28")

BoxPlots_for_Scoring_Subset <- All_Types_Subset %>%
  ggplot(aes(x = samples, y = Score, fill = SingleR_Labels, color = SingleR_Labels)) +
  geom_boxplot(aes(alpha = 0.8)) +
  scale_color_manual(values = class_colors) +
  scale_fill_manual(values = class_colors) +
  # geom_text(colour = "black", size = 2, position = position_stack(vjust = 0.5)) +
  scale_y_continuous(limits = c(0, 1)) +
  ylab("SingleR Scores by Assigned Cell Type") +
  facet_grid(SingleR_Labels ~ ., scales = "free", space = "free") + 
  xlab("Sample Day") +
  theme_light() +
  theme_classic()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "SingleR_Scoring_by_Day_Subset.pdf"), height = 8, width = 10)
BoxPlots_for_Scoring_Subset
dev.off()

#### SingleR_Labels by Day (Sample) ####
Labels_by_Sample <- table(Blood_Endothelial_Integrated_MS[[]]$SingleR_Labels, Blood_Endothelial_Integrated_MS[[]]$samples)
Labels_by_Sample
#                      d0   d1   d3   d5   d7  d14  d28
# Arterial            206    8   87   12  100   56   77
# Capillary_Arterial 1483   33  438   64  626  273  294
# Capillary          1691   32  402   62  618  404  448
# Capillary_Venous    313   15   77   26  108   70   64
# Venous              262   70  189   40  105  217  185
# Angiogenic          231   19  105   91  378  182   75
# Interferon          465    4   94   39  191   93  117

Labels_by_Sample_df <- data.frame(Blood_Endothelial_Integrated_MS[[]]$SingleR_Labels, Blood_Endothelial_Integrated_MS[[]]$samples)

Labels_by_Sample_df <- data.frame(Labels_by_Sample_df)
dim(Labels_by_Sample_df)
# [1] 11239     2
colnames(Labels_by_Sample_df) <- c("SingleR_Labels", "samples")


Labels_by_Sample_Plotting <- Labels_by_Sample_df %>% 
  group_by(samples, SingleR_Labels) %>% 
  summarise(count = n()) %>% 
  mutate(perc = count/sum(count))


Labels_by_Sample_Plot <- Labels_by_Sample_Plotting %>%
  ggplot(aes(x = samples, y = perc, fill = SingleR_Labels, color = SingleR_Labels, label = signif(perc, digits = 3))) +
  geom_col(aes(alpha = 0.8)) +
  scale_color_manual(values = class_colors) +
  scale_fill_manual(values = class_colors) +
  geom_text(colour = "black", size = 2, position = position_stack(vjust = 0.5)) +
  ylab("Frequency of SingleR Labels") +
  xlab("Day post MI") +
  # facet_grid(SingleR_Labels ~ ., scales = "fixed", space = "free") + # Add this to split
  theme_light() +
  theme_classic()


pdf(here("git", "blood_endothelial_project", "figures", "100824", "Labels_by_Sample_Plot_Stacked.pdf"), height = 8, width = 10)
Labels_by_Sample_Plot
dev.off()


#### Now remove days 1 and 5 for low cells ####

Subset_Labels_by_Sample_df <- dplyr::filter(Labels_by_Sample_df, samples == "d0" | samples == "d3" | samples == "d7" | samples == "d14" | samples == "d28")

Subset_Labels_by_Sample_Plotting <- Subset_Labels_by_Sample_df %>% 
  group_by(samples, SingleR_Labels) %>% 
  summarise(count = n()) %>% 
  mutate(perc = count/sum(count))

Subset_Labels_by_Sample_Plotting$samples <- factor(x = Subset_Labels_by_Sample_Plotting$samples, levels = c("d0", "d3", "d7", "d14", "d28"))

Subset_Labels_by_Sample_Plot <- Subset_Labels_by_Sample_Plotting %>%
  ggplot(aes(x = samples, y = perc, fill = SingleR_Labels, color = SingleR_Labels, label = signif(perc, digits = 3))) +
  geom_col(aes(alpha = 0.8)) +
  scale_color_manual(values = class_colors) +
  scale_fill_manual(values = class_colors) +
  geom_text(colour = "black", size = 2, position = position_stack(vjust = 0.5)) +
  ylab("Frequency of SingleR Labels") +
  xlab("Time") +
  # facet_grid(SingleR_Labels ~ ., scales = "fixed", space = "free") + 
  theme_light() +
  theme_classic()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Labels_by_Sample_Plot_Subset_Stacked.pdf"), height = 8, width = 10)
Subset_Labels_by_Sample_Plot
dev.off()

#### Now just showing homomestasis, day 7 and day 28 for presentations ####
Subset_Labels_by_Sample_df_2 <- dplyr::filter(Labels_by_Sample_df, samples == "d0" | samples == "d7" | samples == "d28")

Subset_Labels_by_Sample_Plotting_2 <- Subset_Labels_by_Sample_df_2 %>% 
  group_by(samples, SingleR_Labels) %>% 
  summarise(count = n()) %>% 
  mutate(perc = count/sum(count))

Subset_Labels_by_Sample_Plotting_2$samples <- factor(x = Subset_Labels_by_Sample_Plotting_2$samples, levels = c("d0", "d3", "d7", "d14", "d28"))

Subset_Labels_by_Sample_Plot_2 <- Subset_Labels_by_Sample_Plotting_2 %>%
  ggplot(aes(x = samples, y = perc, fill = SingleR_Labels, color = SingleR_Labels, label = signif(perc, digits = 3))) +
  geom_col(aes(alpha = 0.8)) +
  scale_color_manual(values = class_colors, guide = 'none') +
  scale_fill_manual(values = class_colors) +
  # geom_text(colour = "black", size = 2, position = position_stack(vjust = 0.5)) +
  ylab("Frequency of SingleR Labels") +
  xlab("Time") +
  guides(alpha = 'none') + 
  # facet_grid(SingleR_Labels ~ ., scales = "fixed", space = "free") + 
  theme_light() +
  theme_classic() +
  theme(axis.text = element_text(size = 16), axis.title = element_text(size = 20), legend.text = element_text(size = 14), legend.title = element_text(size = 16))

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Labels_by_Sample_Plot_Subset_Stacked_For_Presentation.pdf"), height = 8, width = 10)
Subset_Labels_by_Sample_Plot_2
dev.off()


Subset_Labels_by_Sample_Plot_Area <- Subset_Labels_by_Sample_Plotting %>%
  ggplot(aes(x = samples, y = perc, fill = SingleR_Labels, group = SingleR_Labels, color = SingleR_Labels)) +
  geom_area(position = "stack") +
  scale_color_manual(values = class_colors) +
  scale_fill_manual(values = class_colors) +
  ylab("Cells in SubType (Percentage)") +
  xlab("Time") +
  theme_minimal()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Labels_by_Sample_Plot_Subset_Area.pdf"), height = 8, width = 10)
Subset_Labels_by_Sample_Plot_Area
dev.off()

##### Plot fold changes relative to d0 #####
Angiogenic_Plotting <- dplyr::filter(Subset_Labels_by_Sample_Plotting, SingleR_Labels == "Angiogenic")
Venous_Plotting <- dplyr::filter(Subset_Labels_by_Sample_Plotting, SingleR_Labels == "Venous")
Capillary_Venous_Plotting <- dplyr::filter(Subset_Labels_by_Sample_Plotting, SingleR_Labels == "Capillary_Venous")
Capillary_Plotting <- dplyr::filter(Subset_Labels_by_Sample_Plotting, SingleR_Labels == "Capillary")
Capillary_Arterial_Plotting <- dplyr::filter(Subset_Labels_by_Sample_Plotting, SingleR_Labels == "Capillary_Arterial")
Arterial_Plotting <- dplyr::filter(Subset_Labels_by_Sample_Plotting, SingleR_Labels == "Arterial")
Interferon_Plotting <- dplyr::filter(Subset_Labels_by_Sample_Plotting, SingleR_Labels == "Interferon")

Angiogenic_Fold_Changes <- Angiogenic_Plotting$perc / Angiogenic_Plotting[1, ]$perc
Venous_Fold_Changes <- Venous_Plotting$perc / Venous_Plotting[1, ]$perc
Capillary_Venous_Fold_Changes <- Capillary_Venous_Plotting$perc / Capillary_Venous_Plotting[1, ]$perc
Capillary_Fold_Changes <- Capillary_Plotting$perc / Capillary_Plotting[1, ]$perc
Capillary_Arterial_Fold_Changes <- Capillary_Arterial_Plotting$perc / Capillary_Arterial_Plotting[1, ]$perc
Arterial_Fold_Changes <- Arterial_Plotting$perc / Arterial_Plotting[1, ]$perc
Interferon_Fold_Changes <- Interferon_Plotting$perc / Interferon_Plotting[1, ]$perc

Subset_Labels_by_Sample_Plotting <- dplyr::arrange(Subset_Labels_by_Sample_Plotting, SingleR_Labels)
Subset_Labels_by_Sample_Plotting$fold_changes <- c(Angiogenic_Fold_Changes, Venous_Fold_Changes,
                                                   Capillary_Venous_Fold_Changes, Capillary_Fold_Changes,
                                                   Capillary_Arterial_Fold_Changes, Arterial_Fold_Changes,
                                                   Interferon_Fold_Changes)

Fold_Changes_by_Day_Subset_Line_Plot <- Subset_Labels_by_Sample_Plotting %>%
  ggplot(aes(x = samples, y = fold_changes, fill = SingleR_Labels, group = SingleR_Labels, color = SingleR_Labels)) +
  geom_line() +
  geom_point() + 
  scale_color_manual(values = class_colors) +
  scale_fill_manual(values = class_colors) +
  ylab("Fold Change of Percentages Relative to d0") +
  xlab("Time") +
  theme_light()

pdf(here("git", "blood_endothelial_project", "figures", "100824", "Fold_Changes_by_Day_Subset_Line_Plot.pdf"), height = 8, width = 10)
Fold_Changes_by_Day_Subset_Line_Plot
dev.off()


##### Can also view SingleR Labels by Original identity #####
table(Blood_Endothelial_Integrated_MS[[]]$SingleR_Labels, Blood_Endothelial_Integrated_MS[[]]$orig.ident)
#                    Farbehi Forte Tombor
# Arterial               286   208     52
# Capillary_Arterial    2058  1153      0
# Capillary             2137  1520      0
# Capillary_Venous       350   295     28
# Venous                  29   290    749
# Angiogenic             442   637      2
# Interferon             574   429      0


table(Blood_Endothelial_Integrated_MS[[]]$orig.ident)
# Farbehi   Forte  Tombor 
# 5876    4532     831 

table(Blood_Endothelial_Integrated_MS[[]]$samples)
#   d0   d1   d3   d5   d7  d14  d28 
# 4651  181 1392  334 2126 1295 1260 


##### Calculate Cell Cycle Data #####
earlyG1 <- read_excel(path = "git/blood_endothelial_project/controls/cardiac_earlyG1.xlsx")
lateG1 <- read_excel(path = "git/blood_endothelial_project/controls/cardiac_lateG1.xlsx")

Blood_Endothelial_Integrated_MS <- AddModuleScore(object = Blood_Endothelial_Integrated_MS, 
                                                            features = c(list(earlyG1), 
                                                                         list(lateG1)), 
                                                            assay = "RNA", search = T, name = c("earlyG1", "lateG1"))

Blood_Endothelial_Integrated_MS[[]]

DefaultAssay(Blood_Endothelial_Integrated_MS)
# [1] "RNA"

EarlyG1_Features <- FeaturePlot(Blood_Endothelial_Integrated_MS, features = "earlyG11") +
  scale_color_gradientn( colours = c('lightgrey', 'blue'),  limits = c(-0.2, 0.2)) +
  labs(x = "UMAP1", y = "UMAP2") + ggtitle(label = "", subtitle = "EarlyG1")

LateG1_Features <- FeaturePlot(Blood_Endothelial_Integrated_MS, features = "lateG12") +
  scale_color_gradientn( colours = c('lightgrey', 'blue'),  limits = c(-0.2, 0.2)) +
  labs(x = "UMAP1", y = "UMAP2") + ggtitle(label = "", subtitle = "LateG1")

pdf(here("git", "blood_endothelial_project", "figures", "010825", "Early_Late_G1_FeaturePlots.pdf"), height = 4, width = 8)
EarlyG1_Features + LateG1_Features + patchwork::plot_layout(ncol = 2)
dev.off()

saveRDS(Blood_Endothelial_Integrated_MS, here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_Integrated_rm_Lymphatic_with_ModuleScores_Cell_Cycle.rds"))
write.csv(Blood_Endothelial_Integrated_MS[[]], here("git", "blood_endothelial_project", "MI_Blood_Endothelial_Metadata_SingleR_ModuleScores_Cell_Cycle.csv"))

