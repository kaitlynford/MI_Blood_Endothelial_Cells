#### Cell Chat ####
## Katie Ford
## 4 February 2025

#### Summary ####
# Per the developers, "CellChat requires gene expression data from cells as the 
# user input and models the probability of cell–cell communication by integrating 
# gene expression with prior knowledge of the interactions between signaling 
# ligands, receptors and their cofactors" (Jin et al. 2021).
#
# What database does CellChat use?
# The developers manually curated a literature-supported signaling molecule 
# interaction database, called CellChatDB. CellChatDB does include 
# signaling pathway data from KEGG, too.
# 
# How does CellChat find significance?
# CellChat identifies differentially over-expressed ligands and receptors 
# for each cell group by associating each interaction with a probability value.
#
# To obtain cell-cell communication results, I am going to take my merged
# Seurat object (unintegrated) with doublets removed and assign cell-types manually
# based on expression using FeaturePlot and known cell type markers.
# 
# From here, I will look and see how large populations are changing over time.
# By that I mean, fibroblasts, endothelial cells, etc. As a day 28 endothelial
# cell can not theoretically communicate with a day 0 fibroblast, it is important
# to split by day. I am going to start with day 0, days 3/7 and days 14/28.
#
# After this, I will look at endothelial cell subtypes-- I am going to merge my
# metadata with SingleR annotations to the other annotated metadata.
# 
# I am still unsure if I am going to do integration, but it is an option.
# I definitely now think integration is necessary as CellChat will require 
# annotations. I am skeptical about integrating at two different parts of the analysis.
# One just on the endothelial cells and then another time on all of the cell types.
# What if something we initially chose as an endothelial cell pre-integration is not
# an endothelial cell when we integrate the entire seurat object?

# To test this, I am going to integrate before selecting endothelial cells. After "reselecting"
# endothelial cells, I am going to compare the overlap between the two. If there is a 
# large difference, I am going to need to find an alternative approach.

# Update from v5: remove unspecified cells

#### Preliminaries ####
##### Set working directory #####
setwd("/data/hps/assoc/private/chavkin_lab/user/kford")

# Note 3/25/25: After having to move my package directory, I had to reload a lot of
# packages. The version of Seurat did not change.

##### Load packages #####
library(Seurat)
# library(SeuratData)
library(CellChat) # I did have to restart R to load CellChat (issues with igraph package)
library(ggplot2)
library(here)
library(scales)
library(future)
library(presto)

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

##### All Subtypes UMAP ######
label_colors_broad <- c("Fibroblasts", "Blood_Endothelial", "Myeloid_Cells", "Lymphoid_Cells", "Mural_Cells", "Lymphatic_Endothelial", "Unspecified")
broad_colors <- hue_pal()(7)
names(broad_colors) <- label_colors_broad

broad_colors_subset <- broad_colors[c(1:6)]

##### Original Identities #####
label_source_colors <- c("Farbehi", "Forte", "Tombor")
source_colors <- hue_pal()(25)[c(7, 11, 16)]
names(source_colors) <- label_source_colors


##### Read files #####
MI_so <- readRDS(file = here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_Doublets_Removed.rds"))
MI_so
# An object of class Seurat 
# 33614 features across 66307 samples within 1 assay 
# Active assay: RNA (33614 features, 2000 variable features)
# 3 layers present: scale.data, data, counts

head(MI_so[[]])
# orig.ident nCount_RNA nFeature_RNA samples percent.mt RNA_snn_res.0.5 seurat_clusters
# Farbehi_AAACCTGAGAACAATC-1    Farbehi       7603         2944      d0   2.643693               1               1
# Farbehi_AAACCTGAGCCTCGTG-1    Farbehi       1398          937      d0   1.072961               2               2
# Farbehi_AAACCTGCAAGGACTG-1    Farbehi       9708         3433      d0   2.698805               1               1
# Farbehi_AAACCTGCAGCCACCA-1    Farbehi       3117         1760      d0   1.187039              11              11
# Farbehi_AAACCTGGTCAAAGAT-1    Farbehi       4983         1680      d0   1.946619               8               8
# Farbehi_AAACCTGTCAACACTG-1    Farbehi       1234          842      d0   1.053485               2               2
# scDblFinder.class scDblFinder.score
# Farbehi_AAACCTGAGAACAATC-1           singlet      0.0003692340
# Farbehi_AAACCTGAGCCTCGTG-1           singlet      0.0003247190
# Farbehi_AAACCTGCAAGGACTG-1           singlet      0.0001710369
# Farbehi_AAACCTGCAGCCACCA-1           singlet      0.0001689409
# Farbehi_AAACCTGGTCAAAGAT-1           singlet      0.0003059297
# Farbehi_AAACCTGTCAACACTG-1           singlet      0.0001164752

# Go through standard Seurat workflow (see the original R file for more details)
MI_so <- NormalizeData(object = MI_so)
MI_so <- FindVariableFeatures(object = MI_so)
MI_so <- ScaleData(MI_so)
MI_so <- RunPCA(MI_so) 
MI_so <- FindNeighbors(object = MI_so) 
MI_so <- FindClusters(object = MI_so) 
MI_so <- RunUMAP(object = MI_so, dims = 1:30)

# View plots
# Very clear "lab effect"
DimPlot(MI_so, reduction = "umap", group.by = "orig.ident", cols = source_colors)
# Identify Endothelial and Lymphatic Markers
Cdh5_All_Cell_Types <- FeaturePlot(object = MI_so, features = 'Cdh5')
Pecam1_All_Cell_Types <- FeaturePlot(object = MI_so, features = 'Pecam1')
Prox1_All_Cell_Types <- FeaturePlot(object = MI_so, features = 'Prox1')
Lyve1_All_Cell_Types <- FeaturePlot(object = MI_so, features = 'Lyve1')
Cdh5_All_Cell_Types + Pecam1_All_Cell_Types + Prox1_All_Cell_Types + Lyve1_All_Cell_Types + patchwork::plot_layout(ncol = 2)

# Note: I looked at the expression of the genes listed below. Given how drastic the lab effect is, it makes the most sense
# to split and integrate before annotation.

# We are going to integrate here and check endothelial overlap
options(future.globals.maxSize = 3e+09)

MI_so <- SplitObject(MI_so, split.by = "orig.ident")
MI_so <- lapply(X = MI_so, FUN = SCTransform)
features <- SelectIntegrationFeatures(object.list = MI_so, nfeatures = 3000)
MI_so <- PrepSCTIntegration(object.list = MI_so, anchor.features = features)
MI_so <- FindIntegrationAnchors(object.list = MI_so, normalization.method = "SCT",
                                anchor.features = features, dims = 1:30, reduction = "rpca", k.anchor = 20)
MI_so_Integrated <- IntegrateData(anchorset = MI_so, normalization.method = "SCT", dims = 1:30)
# I did get some warning messages with 'IntegrateData' regarding 'Layer counts'
# I can see the 'counts' layer as an assay so unsure where this warning is coming from
MI_so_Integrated
# An object of class Seurat 
# 58178 features across 66307 samples within 3 assays 
# Active assay: integrated (3000 features, 3000 variable features)
# 2 layers present: data, scale.data
# 2 other assays present: RNA, SCT
MI_so_Integrated <- RunPCA(MI_so_Integrated, verbose = FALSE)
MI_so_Integrated <- FindNeighbors(object = MI_so_Integrated) 

MI_so_Integrated_0.9 <- FindClusters(object = MI_so_Integrated, resolution = 0.9)
MI_so_Integrated_0.9 <- RunUMAP(MI_so_Integrated_0.9, reduction = "pca", dims = 1:30)
DefaultAssay(MI_so_Integrated_0.9) <- "RNA"
MI_so_Integrated_0.9 <- JoinLayers(MI_so_Integrated_0.9)

pdf(here("git", "blood_endothelial_project", "figures", "031225", "UMAP_Annotated_Seurat_Clusters_Resolution_0.9.pdf"), height = , width = 10)
DimPlot(MI_so_Integrated_0.9, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
dev.off()

# Move forward with a resolution of 0.9, as we can isolate the lymphatic population this way.
# Default is 0.8, so this is only adding a few more clusters. I tried 1 and 1.1 as well, which added
# more clusters, but did not isolate this population.

pdf(here("git", "blood_endothelial_project", "figures", "031225", "UMAP_Integrated_All_v2_Resoultion_0.9_orig.ident.pdf"), height = 8, width = 10)
DimPlot(MI_so_Integrated_0.9, reduction = "umap", group.by = "orig.ident", label = TRUE, cols = source_colors)
dev.off()

# Before going any further, save RDS file so these steps do not need to be removed
saveRDS(MI_so_Integrated_0.9, here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_All_Integrated_LayersJoined_Resolution_0.9.rds"))
MI_so_Integrated <- readRDS(file = here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_All_Integrated_LayersJoined_Resolution_0.9.rds"))
DefaultAssay(MI_so_Integrated) <- "RNA"
#### Identifying cell populations after integration ####
##### Endothelial cells #####
Pecam1_Feature <- FeaturePlot(object = MI_so_Integrated, features = 'Pecam1', max.cutoff = "q95")
# Lymphatic Endothelial
Lyve1_Feature <- FeaturePlot(object = MI_so_Integrated, features = 'Lyve1', max.cutoff = "q95")

##### Fibroblasts #####
Pdgfra_Feature <- FeaturePlot(object = MI_so_Integrated, features = 'Pdgfra', max.cutoff = "q95")

##### Immune (below we ID subsets) #####
Ptprc_Feature <- FeaturePlot(object = MI_so_Integrated, features = 'Ptprc', max.cutoff = "q95")
# Mural
Pdgfrb_Feature <- FeaturePlot(object = MI_so_Integrated, features = 'Pdgfrb', max.cutoff = "q95")
# Proliferative
Mki67_Feature <- FeaturePlot(object = MI_so_Integrated, features = 'Mki67', max.cutoff = "q95")

###### Lymphoid ######
# T cells
# FeaturePlot(object = MI_so_Integrated, features = 'Cd3e', max.cutoff = "q95") # Change to match paper
Cd3d_Feature <- FeaturePlot(object = MI_so_Integrated, features = 'Cd3d', max.cutoff = "q95")
# NK Cells
Klrk1_Feature <- FeaturePlot(object = MI_so_Integrated, features = 'Klrk1', max.cutoff = "q95")
# B Cells
Cd79a_Feature <- FeaturePlot(object = MI_so_Integrated, features = 'Cd79a', max.cutoff = "q95")

###### Myeloid ######
# Myeloid
Itgam_Feature <- FeaturePlot(object = MI_so_Integrated, features = 'Itgam', max.cutoff = "q95")
# Macrophages
Cd68_Feature <- FeaturePlot(object = MI_so_Integrated, features = 'Cd68', max.cutoff = "q95")
# Neutrophils
Ly6c2_Feature <- FeaturePlot(object = MI_so_Integrated, features = 'Ly6c2', max.cutoff = "q95")

# Also check for cardiomyocytes (does not appear to be any specific expression)
Tnnt2_Feature <- FeaturePlot(object = MI_so_Integrated, features = 'Tnnt2', max.cutoff = "q95")

# Anything not IDd unspecified

#### Assemble one plot with patchwork ####
pdf(here("git", "blood_endothelial_project", "figures", "031225", "FeaturePlots_ID_Subtypes_Resolution_0.9.pdf"), height = , width = 10)
Pecam1_Feature + Lyve1_Feature + Pdgfra_Feature + Ptprc_Feature + Pdgfrb_Feature +
  Mki67_Feature + Cd3d_Feature + Klrk1_Feature + Cd79a_Feature + Itgam_Feature +
  Cd68_Feature + Ly6c2_Feature + patchwork::plot_layout(ncol = 3)
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "031225", "UMAP_Annotated_Seurat_Clusters_for_CellChat.pdf"), height = , width = 10)
DimPlot(MI_so_Integrated, reduction = "umap", group.by = "seurat_clusters", label = TRUE)
dev.off()

# Using the information from above, we will broadly annotate the clusters. 

# Add new identities based upon feature plots
MI_so_Integrated_Idents <- RenameIdents(MI_so_Integrated, 
                                        '0' = "Fibroblasts",
                                        '1' = "Fibroblasts",
                                        '2' = "Blood_Endothelial",
                                        '3' = "Fibroblasts",
                                        '4' = "Myeloid_Cells",
                                        '5' = "Blood_Endothelial",
                                        '6' = "Fibroblasts",
                                        '7' = "Myeloid_Cells",
                                        '8' = "Myeloid_Cells",
                                        '9' = "Myeloid_Cells",
                                        '10' = "Myeloid_Cells",
                                        '11' = "Fibroblasts",
                                        '12' = "Fibroblasts",
                                        '13' = "Lymphoid_Cells",
                                        '14' = "Blood_Endothelial",
                                        '15' = "Fibroblasts",
                                        '16' = "Lymphoid_Cells",
                                        '17' = "Myeloid_Cells",
                                        '18' = "Fibroblasts",
                                        '19' = "Lymphoid_Cells",
                                        '20' = "Mural_Cells",
                                        '21' = "Lymphoid_Cells",
                                        '22' = "Lymphatic_Endothelial",
                                        '23' = "Unspecified",
                                        '24' = "Fibroblasts")

MI_so_Integrated_Idents[["Cell_Type"]] <- Idents(MI_so_Integrated_Idents)
head(MI_so_Integrated_Idents[[]])

# View the cell type labels as a sanity check that none were mistyped
pdf(here("git", "blood_endothelial_project", "figures", "031225", "UMAP_Annotated_Seurat_Clusters_for_CellChat_Resolution_0.9_Cols_Included.pdf"), height = , width = 10)
DimPlot(MI_so_Integrated_Idents, reduction = "umap", group.by = "Cell_Type", label = TRUE, cols = broad_colors) + theme(legend.position = "none")
dev.off()

# Compare Blood Endothelial Overlap
MI_so_Blood_Endothelial <- readRDS(file = here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_Integrated_rm_Lymphatic.rds"))
rownames(MI_so_Blood_Endothelial[[]])
dim(MI_so_Blood_Endothelial[[]])
# [1] 11239    22

MI_so_Integrated_Idents_Meta <- MI_so_Integrated_Idents[[]]
Endothelial_Meta <- dplyr::filter(MI_so_Integrated_Idents_Meta, Cell_Type == "Blood_Endothelial")
dim(Endothelial_Meta)
# [1] 11312    14

rownames(MI_so_Blood_Endothelial[[]]) %in% rownames(Endothelial_Meta)
Filtered_Endothelial_Meta <- dplyr::filter(MI_so_Blood_Endothelial[[]], rownames(MI_so_Blood_Endothelial[[]]) %in% rownames(Endothelial_Meta))
dim(Filtered_Endothelial_Meta)
# [1] 11114     22 (We have ~98% overlap, which is good overlap!)

# Save RDS file so it is easily loadable later
# saveRDS(MI_so_Integrated_Idents, here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_All_Integrated_Annotated_for_CellChat_v2.rds"))
MI_so_Integrated <- readRDS(file = here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_All_Integrated_Annotated_for_CellChat_v2.rds"))

#### Change from v5 to v6 version of code: remove unspecified cell populations ####
MI_so_Integrated <- subset(MI_so_Integrated, Cell_Type != "Unspecified")

#### Cell Chat ####
# See tutorial here: https://github.com/jinworks/CellChat/blob/main/tutorial/CellChat-vignette.Rmd

##### Split into 3 groups #####
# Note: It does not make biological sense to compare a day 28 fibroblast with a day 0 myeloid cell, etc.
# Day 0 Only "Homeostasis"
Homeostasis <- subset(MI_so_Integrated, samples == "d0")
# Days 3 and 7 "Early"
Early <- subset(MI_so_Integrated, samples == "d3" | samples == "d7")
# Days 14 and 28 "Late"
Late <- subset(MI_so_Integrated, samples == "d14" | samples == "d28")

##### Extract relevant data structures from Seurat object #####
# Homeostasis
homeostasis_data_input <- Homeostasis[["RNA"]]$data
homeostasis_labels <- Idents(Homeostasis)
homeostasis_meta <- data.frame(labels = homeostasis_labels, row.names = names(homeostasis_labels))
# Early
early_data_input <- Early[["RNA"]]$data
early_labels <- Idents(Early)
early_meta <- data.frame(labels = early_labels, row.names = names(early_labels))
# Late
late_data_input <- Late[["RNA"]]$data
late_labels <- Idents(Late)
late_meta <- data.frame(labels = late_labels, row.names = names(late_labels))

##### Create a CellChat object #####
# Homeostasis
Homeostasis_CellChat <- createCellChat(object = homeostasis_data_input, group.by = homeostasis_labels, assay = "RNA")
Homeostasis_CellChat
# An object of class CellChat created from a single dataset 
# 33614 genes.
# 15408 cells. 
# CellChat analysis of single cell RNA-seq data! 
 
# Early
Early_CellChat <- createCellChat(object = early_data_input, group.by = early_labels, assay = "RNA")
Early_CellChat
# An object of class CellChat created from a single dataset 
# 33614 genes.
# 24761 cells. 
# CellChat analysis of single cell RNA-seq data!

# Late
Late_CellChat <- createCellChat(object = late_data_input, group.by = late_labels, assay = "RNA")
Late_CellChat
# An object of class CellChat created from a single dataset 
# 33614 genes.
# 14822 cells. 
# CellChat analysis of single cell RNA-seq data! 

##### Add metadata and set the identity (labels) #####
# Homeostasis
Homeostasis_CellChat <- addMeta(Homeostasis_CellChat, meta = homeostasis_meta)
Homeostasis_CellChat <- setIdent(Homeostasis_CellChat, ident.use = "labels")
levels(Homeostasis_CellChat@idents)
# [1] "Fibroblasts"           "Blood_Endothelial"     "Myeloid_Cells"         "Lymphoid_Cells"        "Mural_Cells"          
# [6] "Lymphatic_Endothelial"

# Early
Early_CellChat <- addMeta(Early_CellChat, meta = early_meta)
Early_CellChat <- setIdent(Early_CellChat, ident.use = "labels")
levels(Early_CellChat@idents)
# [1] "Fibroblasts"           "Blood_Endothelial"     "Myeloid_Cells"         "Lymphoid_Cells"        "Mural_Cells"          
# [6] "Lymphatic_Endothelial"

# Late
Late_CellChat <- addMeta(Late_CellChat, meta = late_meta)
Late_CellChat <- setIdent(Late_CellChat, ident.use = "labels")
levels(Late_CellChat@idents)
# [1] "Fibroblasts"           "Blood_Endothelial"     "Myeloid_Cells"         "Lymphoid_Cells"        "Mural_Cells"          
# [6] "Lymphatic_Endothelial"


# Determine the number of cells in each group
Homeostasis_Group_Size <- as.numeric(table(Homeostasis_CellChat@idents))
# [1] 7387 4683  905 1975  358  100
Early_Group_Size <- as.numeric(table(Early_CellChat@idents))
# [1]  6809  3520 11950  2143   228   111
Late_Group_Size <- as.numeric(table(Late_CellChat@idents))
# [1] 8831 2621 1241 1385  444  300

##### Establish DB #####
# Use the mouse database
CellChatDB <- CellChatDB.mouse
showDatabaseCategory(CellChatDB)
dplyr::glimpse(CellChatDB$interaction)

# We are going to use a subset of CellChatDB for cell-cell communication analysis
# The developers do not recommend using everything in the database as it includes non-protein signaling
# I'm not entirely sure why that would be a bad thing, unless we do not expect to see these signals in our data?
CellChatDB.use <- CellChatDB
Homeostasis_CellChat@DB <- CellChatDB.use
Early_CellChat@DB <- CellChatDB.use
Late_CellChat@DB <- CellChatDB.use

##### Subset Data #####
# This step is necessary even if using the whole database
Homeostasis_CellChat <- subsetData(Homeostasis_CellChat) 
Early_CellChat <- subsetData(Early_CellChat) 
Late_CellChat <- subsetData(Late_CellChat) 

##### Identify Over Expressed Genes and Interactions #####
# Homeostasis
future::plan("multisession", workers = 4) # do parallel 
Homeostasis_CellChat <- identifyOverExpressedGenes(Homeostasis_CellChat)
Homeostasis_CellChat <- identifyOverExpressedInteractions(Homeostasis_CellChat)

# Early
future::plan("multisession", workers = 4) # do parallel 
Early_CellChat <- identifyOverExpressedGenes(Early_CellChat)
Early_CellChat <- identifyOverExpressedInteractions(Early_CellChat)

# Late
future::plan("multisession", workers = 4) # do parallel 
Late_CellChat <- identifyOverExpressedGenes(Late_CellChat)
Late_CellChat <- identifyOverExpressedInteractions(Late_CellChat)

# We could also project data here onto protein-protein interaction networks. 
# Developers say that this is particularly helpful when analyzing single-cell data
# with low sequencing depth. I am going to bypass this step for now

##### Infer cell-cell communication networks #####
# Note, I have had to set the max size with options repeatedly. If an error pops up, do the following
# options(future.globals.maxSize = 3e+09)

# Homeostasis
# Compute the communication probability and infer cellular communication networks
# triMean is the default
Homeostasis_CellChat <- computeCommunProb(Homeostasis_CellChat, type = "triMean")
# triMean is used for calculating the average gene expression per cell group. 
# [1] ">>> Run CellChat on sc/snRNA-seq data <<< [2025-06-04 18:03:10.092814]"
# |=======================================================================================================================================| 100%
# [1] ">>> CellChat inference is done. Parameter values are stored in `object@options$parameter` <<< [2025-06-04 18:20:21.960346]"

# Filter the cell-cell communication if there are only a few cells in certain cell groups. Default is 10.
Homeostasis_CellChat <- filterCommunication(Homeostasis_CellChat, min.cells = 10)

# Early
Early_CellChat <- computeCommunProb(Early_CellChat, type = "triMean")
# triMean is used for calculating the average gene expression per cell group. 
# [1] ">>> Run CellChat on sc/snRNA-seq data <<< [2025-06-04 18:54:17.424675]"
# |=======================================================================================================================================| 100%
# [1] ">>> CellChat inference is done. Parameter values are stored in `object@options$parameter` <<< [2025-06-04 19:05:58.392621]"
Early_CellChat <- filterCommunication(Early_CellChat, min.cells = 10)

# Late
Late_CellChat <- computeCommunProb(Late_CellChat, type = "triMean")
# triMean is used for calculating the average gene expression per cell group. 
# [1] ">>> Run CellChat on sc/snRNA-seq data <<< [2025-06-04 19:06:48.798968]"
# |=======================================================================================================================================| 100%
# [1] ">>> CellChat inference is done. Parameter values are stored in `object@options$parameter` <<< [2025-06-04 19:16:46.027819]"
Late_CellChat <- filterCommunication(Late_CellChat, min.cells = 10)


# All inferred cell-cell communications
All_Homeostasis <- subsetCommunication(Homeostasis_CellChat)
All_Early <- subsetCommunication(Early_CellChat)
All_Late <- subsetCommunication(Late_CellChat)

##### Save all inferred cell-cell communications and objects #####
write.csv(All_Homeostasis, file = here("git", "blood_endothelial_project", "cell_chat", "All_Homeostasis_Cell_Cell_Communications_v2.csv"))
write.csv(All_Early, file = here("git", "blood_endothelial_project", "cell_chat", "All_Early_Cell_Cell_Communications_v2.csv"))
write.csv(All_Late, file = here("git", "blood_endothelial_project", "cell_chat", "All_Late_Cell_Cell_Communications_v2.csv"))

# Infer the cell-cell communication at a signaling pathway level-- this did not work???
Homeostasis_CellChat <- computeCommunProbPathway(Homeostasis_CellChat)
Early_CellChat <- computeCommunProbPathway(Early_CellChat)
Late_CellChat <- computeCommunProbPathway(Late_CellChat)

# Calculate number of links
Homeostasis_CellChat <- aggregateNet(Homeostasis_CellChat)
Early_CellChat <- aggregateNet(Early_CellChat)
Late_CellChat <- aggregateNet(Late_CellChat)

# After running the "aggregateNet" function, save the CellChat objects
# saveRDS(Homeostasis_CellChat, file = here("git", "blood_endothelial_project", "cell_chat", "Homeostasis_CellChat_No_Unspecified.rds"))
# saveRDS(Early_CellChat, file = here("git", "blood_endothelial_project", "cell_chat", "Early_CellChat_No_Unspecified.rds"))
# saveRDS(Late_CellChat, file = here("git", "blood_endothelial_project", "cell_chat", "Late_CellChat_No_Unspecified.rds"))

Homeostasis_CellChat <- readRDS(file = here("git", "blood_endothelial_project", "cell_chat", "Homeostasis_CellChat_No_Unspecified.rds"))
Early_CellChat <- readRDS(file = here("git", "blood_endothelial_project", "cell_chat", "Early_CellChat_No_Unspecified.rds"))
Late_CellChat <- readRDS(file = here("git", "blood_endothelial_project", "cell_chat", "Late_CellChat_No_Unspecified.rds"))

# gives the inferred cell-cell communications sending from cell groups
# Here I will want to use Endothelial targets
Homeostasis_Endothelial <- subsetCommunication(Homeostasis_CellChat, targets.use = "Blood_Endothelial")
Early_Endothelial <- subsetCommunication(Early_CellChat, targets.use = "Blood_Endothelial")
Late_Endothelial <- subsetCommunication(Late_CellChat, targets.use = "Blood_Endothelial")

# The below will report the inferred cell-cell communications mediated by signaling WNT.
# Note that it does not appear as though there is significant Wnt signaling here:
# Error in subsetCommunication_internal(net, LR, cells.level, slot.name = slot.name,  : 
# No significant signaling interactions are inferred based on the input!
                                        
Homeostasis_Wnt <- subsetCommunication(Homeostasis_CellChat, signaling = "WNT")
Early_Wnt <- subsetCommunication(Early_CellChat, signaling = "WNT")
Late_Wnt <- subsetCommunication(Late_CellChat, signaling = "WNT")

#### Compare different timepoints ####
##### Establish color palette #####
time_palette <- RColorBrewer::brewer.pal(9, "Greens")[c(4,6,8)]

##### Merge: One with all three and three sets of 2 comparisons #####
Homeostasis_CellChat@meta$Group <- 'Homeostasis'
Early_CellChat@meta$Group <- 'Early'
Late_CellChat@meta$Group <- 'Late'

# From what I understand so far, we can merge > 2 groups but can only plot 2 and perform de analysis on 2
# I can merge all three and call 2 for some plots, but will need separate groups for de analysis

###### Homeostasis and Early Merge ######
object_list_homeostasis_early <- list(Homeostasis = Homeostasis_CellChat, Early = Early_CellChat)
Merged_Homeostasis_Early_CellChat <- mergeCellChat(object_list_homeostasis_early, add.names = names(object_list_homeostasis_early))

# Bar plot showing number of interactions
compareInteractions(Merged_Homeostasis_Early_CellChat)
# Bar plot showing the weight of interactions
compareInteractions(Merged_Homeostasis_Early_CellChat, measure = "weight")

# Between homeostasis and early, how do the number of interactions differ with blood endothelial targets
netVisual_diffInteraction(Merged_Homeostasis_Early_CellChat, weight.scale = T,
                          targets.use = "Blood_Endothelial")
# All cell types
netVisual_diffInteraction(Merged_Homeostasis_Early_CellChat, weight.scale = T)

# As above for blood endothelial and all, but weight not number
netVisual_diffInteraction(Merged_Homeostasis_Early_CellChat, weight.scale = T, measure = "weight",
                          targets.use = "Blood_Endothelial")
netVisual_diffInteraction(Merged_Homeostasis_Early_CellChat, weight.scale = T, measure = "weight")

###### Homeostasis and Late Merge ######
object_list_homeostasis_late <- list(Homeostasis = Homeostasis_CellChat, Late = Late_CellChat)
Merged_Homeostasis_Late_CellChat <- mergeCellChat(object_list_homeostasis_late, add.names = names(object_list_homeostasis_late))

compareInteractions(Merged_Homeostasis_Late_CellChat)
compareInteractions(Merged_Homeostasis_Late_CellChat, measure = "weight")

###### Early and Late Merge ######
object_list_early_late <- list(Early = Early_CellChat, Late = Late_CellChat)
Merged_Early_Late_CellChat <- mergeCellChat(object_list_early_late, add.names = names(object_list_early_late))

compareInteractions(Merged_Early_Late_CellChat)
compareInteractions(Merged_Early_Late_CellChat, measure = "weight")

###### Homeostasis, Early and Late Merge ######
object_list_all <- list(Homeostasis = Homeostasis_CellChat, Early = Early_CellChat, Late = Late_CellChat)
Merged_All_CellChat <- mergeCellChat(object_list_all, add.names = names(object_list_all))

Number_All <- compareInteractions(Merged_All_CellChat, show.legend = F, group = c(1,2,3), color.use = time_palette) 
Weight_All <- compareInteractions(Merged_All_CellChat, measure = "weight", show.legend = F, group = c(1,2,3), color.use = time_palette)

pdf(here("git", "blood_endothelial_project", "figures", "060425", "Merged_Number_Weight_CellChat_All.pdf"), height = 5, width = 10)
Number_All + Weight_All + patchwork::plot_layout(ncol = 2)
dev.off()

##### Save net signaling for output #####
LR_Table <- subsetCommunication(Merged_All_CellChat, slot.name = "net")
LR_Table$Homeostasis$Condition <- "Homeostasis"
LR_Table$Early$Condition <- "Early"
LR_Table$Late$Condition <- "Late"
LR_Table_Export <- rbind(LR_Table$Homeostasis, LR_Table$Early, LR_Table$Late)
# write.csv(LR_Table_Export, file = here("git", "blood_endothelial_project", "cell_chat", "LR_Table_Export.csv"))

##### For Heatmap Export #####
# Select the netP slot, then add a column "Condition" to specify what timepoint this is from
# netP represents cell-cell communication on signaling pathway level
Probability_Table <- subsetCommunication(Merged_All_CellChat, slot.name = "netP") #Note separated in list of dataframes based on time
Probability_Table$Homeostasis$Condition <- "Homeostasis"
Probability_Table$Early$Condition <- "Early"
Probability_Table$Late$Condition <- "Late"
# consolidate to one table
Probability_Table_Export <- rbind(Probability_Table$Homeostasis, Probability_Table$Early, Probability_Table$Late)
# Filter so there are two dataframes, one with source from blood endothelial and the other with target
Probability_Table_Export_Source_Blood_Endothelial <- dplyr::filter(Probability_Table_Export, source == "Blood_Endothelial")
Probability_Table_Export_Target_Blood_Endothelial <- dplyr::filter(Probability_Table_Export, target == "Blood_Endothelial")

# Save as text files in case they need to be referenced later
# write.csv(Probability_Table_Export, file = here("git", "blood_endothelial_project", "cell_chat", "Probability_Table_for_Heatmap.csv"))
# write.csv(Probability_Table_Export_Source_Blood_Endothelial, file = here("git", "blood_endothelial_project", "cell_chat", "Probability_Table_for_Heatmap_Source.csv"))
# write.csv(Probability_Table_Export_Target_Blood_Endothelial, file = here("git", "blood_endothelial_project", "cell_chat", "Probability_Table_for_Heatmap_Target.csv"))

# Now that these files are saved, filter back out by timepoint to generate the plots that we need
Homeostasis_Probability_Source_Table <- dplyr::filter(Probability_Table_Export_Source_Blood_Endothelial, Condition == "Homeostasis")
Early_Probability_Source_Table <- dplyr::filter(Probability_Table_Export_Source_Blood_Endothelial, Condition == "Early")
Late_Probability_Source_Table <- dplyr::filter(Probability_Table_Export_Source_Blood_Endothelial, Condition == "Late")

Homeostasis_Probability_Target_Table <- dplyr::filter(Probability_Table_Export_Target_Blood_Endothelial, Condition == "Homeostasis")
Early_Probability_Target_Table <- dplyr::filter(Probability_Table_Export_Target_Blood_Endothelial, Condition == "Early")
Late_Probability_Target_Table <- dplyr::filter(Probability_Table_Export_Target_Blood_Endothelial, Condition == "Late")


# Use dcast to restructure the data to a dataframe with the cell types as the columns, the pathways in their own column and the probabilities filled in when applicable
Reduced_Homeostasis_Source <- reshape2::dcast(Homeostasis_Probability_Source_Table[, c(2:4)], pathway_name ~ target)
colnames(Reduced_Homeostasis_Source) <- c("pathway_name", "Blood_Endothelial_Homeostasis", "Fibroblasts_Homeostasis",
                                   "Lymphatic_Endothelial_Homeostasis", "Lymphoid_Cells_Homeostasis",
                                   "Mural_Cells_Homeostasis", "Myeloid_Cells_Homeostasis")


rownames(Reduced_Homeostasis_Source) <- Reduced_Homeostasis_Source$pathway_name
Reduced_Homeostasis_Source_Subset <- Reduced_Homeostasis_Source[, (2:7)]
Reduced_Homeostasis_Source_Subset <- Reduced_Homeostasis_Source_Subset %>% replace(is.na(.), 0)

# Can save these values for verification later if needed
Plot_Homeostasis_Source <- rowSums(Reduced_Homeostasis_Source_Subset)                               
#        ApoE         APP        CDH5    COLLAGEN        CXCL        CypA        ESAM    GALECTIN 
# 0.017422318 0.384772646 0.120552566 0.233461404 0.019436712 0.414152369 0.177171781 0.104199168 
# GAS        HSPG        ICAM         JAM     LAMININ         MIF        PDGF      PECAM1 
# 0.028740570 0.005118806 0.019171900 0.114726793 0.073314745 0.019227065 0.017048748 0.195389425 
# PTPRM 
# 0.105860118 

Reduced_Early_Source <- reshape2::dcast(Early_Probability_Source_Table[, c(2:4)], pathway_name ~ target)
colnames(Reduced_Early_Source) <- c("pathway_name", "Blood_Endothelial_Early", "Fibroblasts_Early",
                             "Lymphatic_Endothelial_Early", "Lymphoid_Cells_Early", 
                             "Mural_Cells_Early_Early", "Myeloid_Cells_Early")


rownames(Reduced_Early_Source) <- Reduced_Early_Source$pathway_name
Reduced_Early_Source_Subset <- Reduced_Early_Source[, (2:7)]
Reduced_Early_Source_Subset <- Reduced_Early_Source_Subset %>% replace(is.na(.), 0)

Plot_Early_Source <- rowSums(Reduced_Early_Source_Subset)     
#        ApoE         APP        CDH5    COLLAGEN        CXCL        CypA        ESAM    GALECTIN 
# 0.049926912 0.263470035 0.122975518 0.282869024 0.011658879 0.353996307 0.135728396 0.091984513 
# GAP         GAS        HSPG        ICAM         JAM     LAMININ         MIF        PDGF 
# 0.005087289 0.018001805 0.005602627 0.024440639 0.040272759 0.058393707 0.015267365 0.010592234 
# PECAM1      PECAM2       PTPRM       SEMA6 
# 0.161236768 0.012147117 0.087797943 0.003551613 

Reduced_Late_Source <- reshape2::dcast(Late_Probability_Source_Table[, c(2:4)], pathway_name ~ target)
colnames(Reduced_Late_Source) <- c("pathway_name", "Blood_Endothelial_Late", "Fibroblasts_Late",
                            "Lymphatic_Endothelial_Late", "Lymphoid_Cells_Late", 
                            "Mural_Cells_Late", "Myeloid_Cells_Late")

rownames(Reduced_Late_Source) <- Reduced_Late_Source$pathway_name
Reduced_Late_Source_Subset <- Reduced_Late_Source[, (2:7)]
Reduced_Late_Source_Subset <- Reduced_Late_Source_Subset %>% replace(is.na(.), 0)

Plot_Late_Source <- rowSums(Reduced_Late_Source_Subset)    
#        ApoE         APP        CDH5    COLLAGEN        CXCL        CypA        ESAM    GALECTIN 
# 0.021695366 0.387393959 0.202465580 0.284780418 0.020402639 0.453883617 0.190953521 0.065904185 
# GAP         GAS        HSPG       IGFBP         JAM         MIF      PECAM1      PECAM2 
# 0.004955818 0.018251748 0.019221388 0.001665136 0.062755201 0.019755835 0.198655691 0.022365920 



## Target
Reduced_Homeostasis_Target <- reshape2::dcast(Homeostasis_Probability_Target_Table[, c(1, 3:4)], pathway_name ~ source)
colnames(Reduced_Homeostasis_Target) <- c("pathway_name", "Blood_Endothelial_Homeostasis", "Fibroblasts_Homeostasis",
                                          "Lymphatic_Endothelial_Homeostasis", "Lymphoid_Cells_Homeostasis",
                                          "Mural_Cells_Homeostasis", "Myeloid_Cells_Homeostasis")

rownames(Reduced_Homeostasis_Target) <- Reduced_Homeostasis_Target$pathway_name
Reduced_Homeostasis_Target_Subset <- Reduced_Homeostasis_Target[, (2:7)]
Reduced_Homeostasis_Target_Subset <- Reduced_Homeostasis_Target_Subset %>% replace(is.na(.), 0)

# Can save these values for verification later if needed
Plot_Homeostasis_Target <- rowSums(Reduced_Homeostasis_Target_Subset)                               
# ADGRL        CDH5    COLLAGEN        CypA        ESAM         JAM     LAMININ      PECAM1         PTN       PTPRM 
# 0.003072312 0.120552566 0.416088638 0.249110049 0.177171781 0.081924828 0.397656916 0.195389425 0.003912903 0.105860118 
# SELL        SIRP        THBS        VEGF 
# 0.029520815 0.005229253 0.034353654 0.017827034 

Reduced_Early_Target <- reshape2::dcast(Early_Probability_Target_Table[, c(1, 3:4)], pathway_name ~ source)
colnames(Reduced_Early_Target) <- c("pathway_name", "Blood_Endothelial_Early", "Fibroblasts_Early",
                                    "Lymphatic_Endothelial_Early", "Lymphoid_Cells_Early", 
                                    "Mural_Cells_Early_Early", "Myeloid_Cells_Early")

rownames(Reduced_Early_Target) <- Reduced_Early_Target$pathway_name
Reduced_Early_Target_Subset <- Reduced_Early_Target[, (2:7)]
Reduced_Early_Target_Subset <- Reduced_Early_Target_Subset %>% replace(is.na(.), 0)

Plot_Early_Target <- rowSums(Reduced_Early_Target_Subset)     
# CDH5    COLLAGEN        CypA        ESAM         GAP         JAM     LAMININ      PECAM1      PECAM2         PTN 
# 0.122975518 0.382664342 0.095433691 0.135728396 0.008526580 0.024148407 0.192103186 0.161236768 0.023746213 0.002679040 
# PTPRM        SELL       SEMA6        SIRP        THBS 
# 0.087797943 0.024488214 0.006107056 0.004775249 0.058531314 

Reduced_Late_Target <- reshape2::dcast(Late_Probability_Target_Table[, c(1, 3:4)], pathway_name ~ source)
colnames(Reduced_Late_Target) <- c("pathway_name", "Blood_Endothelial_Late", "Fibroblasts_Late",
                                   "Lymphatic_Endothelial_Late", "Lymphoid_Cells_Late", 
                                   "Mural_Cells_Late", "Myeloid_Cells_Late")

rownames(Reduced_Late_Target) <- Reduced_Late_Target$pathway_name
Reduced_Late_Target_Subset <- Reduced_Late_Target[, (2:7)]
Reduced_Late_Target_Subset <- Reduced_Late_Target_Subset %>% replace(is.na(.), 0)

Plot_Late_Target <- rowSums(Reduced_Late_Target_Subset)    
# CDH5    COLLAGEN        CypA        ESAM         GAP         JAM     LAMININ      PECAM1      PECAM2         PTN 
# 0.122975518 0.382664342 0.095433691 0.135728396 0.008526580 0.024148407 0.192103186 0.161236768 0.023746213 0.002679040 
# PTPRM        SELL       SEMA6        SIRP        THBS 
# 0.087797943 0.024488214 0.006107056 0.004775249 0.058531314 

# If we were going to use Prism, I think this is what we would need
For_Heatmap_Source <- full_join(Reduced_Homeostasis_Source, full_join(Reduced_Early_Source, Reduced_Late_Source, by = "pathway_name"), by = "pathway_name")
write.csv(For_Heatmap_Source, file = here("git", "blood_endothelial_project", "cell_chat", "Reduced_Probability_Table_for_Heatmap_Source.csv"))

For_Heatmap_Target <- full_join(Reduced_Homeostasis_Target, full_join(Reduced_Early_Target, Reduced_Late_Target, by = "pathway_name"), by = "pathway_name")
write.csv(For_Heatmap_Target, file = here("git", "blood_endothelial_project", "cell_chat", "Reduced_Probability_Table_for_Heatmap_Target.csv"))

# Source
rownames(For_Heatmap_Source) <- For_Heatmap_Source$pathway_name
For_Heatmap_Source <- For_Heatmap_Source[, (2:19)]
For_Heatmap_Source <- For_Heatmap_Source %>% replace(is.na(.), 0)

Homeostasis_Source <- rowSums(For_Heatmap_Source[, c(1:6)])
Homeostasis_Source <- reshape2::melt(Homeostasis_Source)
Early_Source <- rowSums(For_Heatmap_Source[, c(7:12)])
Early_Source <- reshape2::melt(Early_Source)
Late_Source <- rowSums(For_Heatmap_Source[, c(13:18)])
Late_Source <- reshape2::melt(Late_Source)

# Target
rownames(For_Heatmap_Target) <- For_Heatmap_Target$pathway_name
For_Heatmap_Target <- For_Heatmap_Target[, (2:19)]
For_Heatmap_Target <- For_Heatmap_Target %>% replace(is.na(.), 0)

Homeostasis_Target <- rowSums(For_Heatmap_Target[, c(1:6)])
Homeostasis_Target <- reshape2::melt(Homeostasis_Target)
Early_Target <- rowSums(For_Heatmap_Target[, c(7:12)])
Early_Target <- reshape2::melt(Early_Target)
Late_Target <- rowSums(For_Heatmap_Target[, c(13:18)])
Late_Target <- reshape2::melt(Late_Target)

Condensed_Heatmap_Data_Source <- data.frame("Homeostasis" = Homeostasis_Source,
                                  "Early" = Early_Source, "Late" = Late_Source)
colnames(Condensed_Heatmap_Data_Source) <- c("Homeostasis", "Early", "Late")
Condensed_Heatmap_Data_Source$Pathway <- rownames(Condensed_Heatmap_Data_Source)
Condensed_Heatmap_Data_Source <- reshape2::melt(Condensed_Heatmap_Data_Source)
colnames(Condensed_Heatmap_Data_Source) <- c("Pathway", "Condition", "Weight")

Condensed_Heatmap_Data_Target <- data.frame("Homeostasis" = Homeostasis_Target,
                                            "Early" = Early_Target, "Late" = Late_Target)
colnames(Condensed_Heatmap_Data_Target) <- c("Homeostasis", "Early", "Late")
Condensed_Heatmap_Data_Target$Pathway <- rownames(Condensed_Heatmap_Data_Target)
Condensed_Heatmap_Data_Target <- reshape2::melt(Condensed_Heatmap_Data_Target)
colnames(Condensed_Heatmap_Data_Target) <- c("Pathway", "Condition", "Weight")


Order_Rows_Source <- rownames(sort(Late_Source-Homeostasis_Source, decreasing = TRUE))
# [1] "CDH5"     "COLLAGEN" "CypA"     "PECAM2"   "HSPG"     "ESAM"     "GAP"      "ApoE"     "PECAM1"   "APP"      "IGFBP"   
# [12] "CXCL"     "MIF"      "SEMA6"    "GAS"      "PDGF"     "ICAM"     "GALECTIN" "JAM"      "LAMININ"  "PTPRM"   
Condensed_Heatmap_Data_Source$Pathway <- factor(Condensed_Heatmap_Data_Source$Pathway, levels = Order_Rows_Source)
Condensed_Heatmap_Data_Source$Condition <- factor(Condensed_Heatmap_Data_Source$Condition, levels = c("Late", "Early", "Homeostasis"))

Order_Rows_Target <- rownames(sort(Late_Target-Homeostasis_Target, decreasing = TRUE))
# [1] "CypA"     "CDH5"     "THBS"     "PECAM2"   "COLLAGEN" "ESAM"     "MK"       "GAP"      "PECAM1"   "SELL"     "SEMA6"   
# [12] "PTN"      "ADGRL"    "SIRP"     "VEGF"     "JAM"      "PTPRM"    "LAMININ" 
Condensed_Heatmap_Data_Target$Pathway <- factor(Condensed_Heatmap_Data_Target$Pathway, levels = Order_Rows_Target)
Condensed_Heatmap_Data_Target$Condition <- factor(Condensed_Heatmap_Data_Target$Condition, levels = c("Late", "Early", "Homeostasis"))

pdf(here("git", "blood_endothelial_project", "figures", "060425", "Heatmap_Weight_Split_by_Day_Endothelial_Source_v2.pdf"), height = 2, width = 7.5)
Source_Heatmap <- ggplot2::ggplot(Condensed_Heatmap_Data_Source, aes(x = Pathway, y = Condition, fill = Weight)) +
  geom_tile() +
  scale_fill_gradient2(low = "#f6fbf6", high = "#265b2b", limits = c(0, 0.65)) +
  theme_minimal() +
  ggtitle(label = "Source: Endothelial Cells") +
  theme(line = element_blank(), axis.text.x = element_text(angle=90, vjust=.5, hjust=1))
Source_Heatmap
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "060425", "Heatmap_Weight_Split_by_Day_Endothelial_Target_v2.pdf"), height = 2, width = 7.5)
Target_Heatmap <- ggplot2::ggplot(Condensed_Heatmap_Data_Target, aes(x = Pathway, y = Condition, fill = Weight)) +
  geom_tile() +
  scale_fill_gradient2(low = "#f6fbf6", high = "#265b2b", limits = c(0, 0.65)) +
  theme_minimal() +
  ggtitle(label = "Target: Endothelial Cells") +
  theme(line = element_blank(), axis.text.x = element_text(angle=90, vjust=.5, hjust=1))
Target_Heatmap
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "060425", "Heatmap_Weight_Split_by_Day_Endothelial_Source_Target.pdf"), height = 3, width = 17)
Source_Heatmap + Target_Heatmap + patchwork::plot_layout(nrow = 1)
dev.off()

##### Visualization #####
# Circle plots can show each timepoint
# Note: I am using two tutorials from the developers of CellChat
# For these circle plots, I am using this tutorial:
# https://htmlpreview.github.io/?https://github.com/jinworks/CellChat/blob/master/tutorial/CellChat-vignette.html

# Calculate the number of cells per subtype per timepoint
groupSize_Homeostasis <- as.numeric(table(Homeostasis_CellChat@idents))
groupSize_Early <- as.numeric(table(Early_CellChat@idents))
groupSize_Late <- as.numeric(table(Late_CellChat@idents))

par(mfrow = c(2,3), mai = c(0.23, 0.23, 0.23, 0.23), xpd=TRUE)
netVisual_circle(Homeostasis_CellChat@net$count, vertex.weight = groupSize_Homeostasis,
                 weight.scale = T, label.edge = F, idents.use = 2, 
                 color.use = broad_colors_subset, vertex.label.color = "black", 
                 vertex.label.cex = 0.7, title.name = "Homeostasis- Number")

netVisual_circle(Early_CellChat@net$count, vertex.weight = groupSize_Early,
                 weight.scale = T, label.edge = F, idents.use = 2, 
                 color.use = broad_colors_subset, vertex.label.color = "black", 
                 vertex.label.cex = 0.7, title.name = "Early- Number")

netVisual_circle(Late_CellChat@net$count, vertex.weight = groupSize_Late,
                 weight.scale = T, label.edge = F, idents.use = 2,
                 color.use = broad_colors_subset, vertex.label.color = "black", 
                 vertex.label.cex = 0.7, title.name = "Late- Number")

netVisual_circle(Homeostasis_CellChat@net$weight, vertex.weight = groupSize_Homeostasis,
                 weight.scale = T, label.edge = F, idents.use = 2,
                 color.use = broad_colors_subset, vertex.label.color = "black", 
                 vertex.label.cex = 0.7, title.name = "Homeostasis- Weight")

netVisual_circle(Early_CellChat@net$weight, vertex.weight = groupSize_Early,
                 weight.scale = T, label.edge = F, idents.use = 2,
                 color.use = broad_colors_subset, vertex.label.color = "black", 
                 vertex.label.cex = 0.7, title.name = "Early- Weight")

netVisual_circle(Late_CellChat@net$weight, vertex.weight = groupSize_Late,
                 weight.scale = T, label.edge = F, idents.use = 2,
                 color.use = broad_colors_subset, vertex.label.color = "black", 
                 vertex.label.cex = 0.7, title.name = "Late- Weight")


# We can use this adaptation of circle plots to show differential interactions across two datasets
# In the tutorial, they say the plots show changes in the second group listed compared to the first
par(mfrow = c(2,3), xpd=TRUE)
netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(1, 2), title.name = "Early vs Homeostasis Number")
netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(1, 3), title.name = "Late vs Homeostasis Number")
netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(2, 3), title.name = "Late vs Early Number")
netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, measure = "weight", comparison = c(1, 2), title.name = "Early vs Homeostasis Weight")
netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, measure = "weight", comparison = c(1, 3), title.name = "Late vs Homeostasis Weight")
netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, measure = "weight", comparison = c(2, 3), title.name = "Late vs Early Weight")
# Need to manually save can't use pdf. As for right now, we are not using, so will come back and save if needed

# Number
par(mfrow = c(2,3), xpd=TRUE)
netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(1, 2), 
                          sources.use = "Blood_Endothelial",
                          title.name = "Early vs Homeostasis Number- Endothelial Source")

netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(1, 3), 
                          sources.use = "Blood_Endothelial", 
                          title.name = "Late vs Homeostasis Number- Endothelial Source")

netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(2, 3), 
                          sources.use = "Blood_Endothelial", 
                          title.name = "Late vs Early Number- Endothelial Source")

netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(1, 2), 
                          targets.use = "Blood_Endothelial", 
                          title.name = "Early vs Homeostasis Number- Endothelial Target")

netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(1, 3), 
                          targets.use = "Blood_Endothelial", 
                          title.name = "Late vs Homeostasis Number- Endothelial Target")

netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(2, 3), 
                          targets.use = "Blood_Endothelial", 
                          title.name = "Late vs Early Number- Endothelial Target")

# Weight
par(mfrow = c(2,3), xpd=TRUE)
netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(1, 2), 
                          sources.use = "Blood_Endothelial", measure = "weight", 
                          title.name = "Early vs Homeostasis Weight- Endothelial Source")

netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(1, 3), 
                          sources.use = "Blood_Endothelial", measure = "weight", 
                          title.name = "Late vs Homeostasis Weight- Endothelial Source")

netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(2, 3), 
                          sources.use = "Blood_Endothelial", measure = "weight", 
                          title.name = "Late vs Early Weight- Endothelial Source")

netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(1, 2), 
                          targets.use = "Blood_Endothelial", measure = "weight", 
                          title.name = "Early vs Homeostasis Weight- Endothelial Target")

netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(1, 3), 
                          targets.use = "Blood_Endothelial", measure = "weight", 
                          title.name = "Late vs Homeostasis Weight- Endothelial Target")

netVisual_diffInteraction(Merged_All_CellChat, weight.scale = T, comparison = c(2, 3), 
                          targets.use = "Blood_Endothelial", measure = "weight", 
                          title.name = "Early vs Late Weight- Endothelial Target")


###### Heatmaps are a different way to visualize differential number of interactions #######

Heatmap_2vs1_Number <- netVisual_heatmap(Merged_All_CellChat, comparison = c(1, 2), title.name = "Early vs Homeostasis Number", color.use = broad_colors_subset)
Heatmap_2vs1_Weight <- netVisual_heatmap(Merged_All_CellChat, measure = "weight", comparison = c(1, 2), title.name = "Early vs Homeostasis Weight", color.use = broad_colors_subset)

Heatmap_3vs1_Number <- netVisual_heatmap(Merged_All_CellChat, comparison = c(1, 3), title.name = "Late vs Homeostasis Number", color.use = broad_colors_subset)
Heatmap_3vs1_Weight <- netVisual_heatmap(Merged_All_CellChat, measure = "weight", comparison = c(1, 3), title.name = "Late vs Homeostasis Weight", color.use = broad_colors_subset)

Heatmap_3vs2_Number <- netVisual_heatmap(Merged_All_CellChat, comparison = c(2, 3), title.name = "Late vs Early Number", color.use = broad_colors_subset)
Heatmap_3vs2_Weight <- netVisual_heatmap(Merged_All_CellChat, measure = "weight", comparison = c(2, 3), title.name = "Late vs Early Weight", color.use = broad_colors_subset)

pdf(here("git", "blood_endothelial_project", "figures", "060425", "Heatmap_Strength_Weight_CellChat_Subset.pdf"), height = 5, width = 15)
Heatmap_2vs1_Number + Heatmap_2vs1_Weight + Heatmap_3vs1_Number + Heatmap_3vs1_Weight 
dev.off()



Endothelial_Source_Merged_CellChat <- subsetCommunication(Merged_All_CellChat, sources.use = 2, slot.name = "netP")
colnames(Endothelial_Source_Merged_CellChat)

Rank_2vs1 <- rankNet(Merged_All_CellChat, mode = "comparison", measure = "weight", comparison = c(1, 2), title = "Early vs Homeostasis", sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE, color.use = time_palette[c(1,2)])
Rank_3vs1 <- rankNet(Merged_All_CellChat, mode = "comparison", measure = "weight", comparison = c(1, 3), title = "Late vs Homeostasis",  sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE, color.use = time_palette[c(1,3)])
Rank_3vs2 <- rankNet(Merged_All_CellChat, mode = "comparison", measure = "weight", comparison = c(2, 3), title = "Late vs Early",  sources.use = NULL, targets.use = NULL, stacked = T, do.stat = TRUE, color.use = time_palette[c(2,3)])
pdf(here("git", "blood_endothelial_project", "figures", "060425", "RankPlots_Weight_Interactions_CellChat_All.pdf"), height = 5, width = 10)
Rank_2vs1 + Rank_3vs1 + Rank_3vs2
dev.off()



# Net visual bubble plots
# Early vs Homeostasis
# Upregulated
netVisual_bubble_Up_Early_vs_Homeostasis_from_Endothelial <- netVisual_bubble(Merged_All_CellChat, sources.use = 2, comparison = c(1, 2), max.dataset = 2, 
                                                             title.name = "Increased signaling (upregulated) during early timepoints vs homeostasis", 
                                                             angle.x = 45, remove.isolate = T, color.text = time_palette[c(1,2)])

netVisual_bubble_Up_Early_vs_Homeostasis_to_Endothelial <- netVisual_bubble(Merged_All_CellChat, targets.use = 2, comparison = c(1, 2), max.dataset = 2, 
                                                             title.name = "Increased signaling (upregulated) during early timepoints vs homeostasis", 
                                                             angle.x = 45, remove.isolate = T, color.text = time_palette[c(1,2)])

# Downregulated
netVisual_bubble_Down_Early_vs_Homeostasis_from_Endothelial <- netVisual_bubble(Merged_All_CellChat, sources.use = 2, comparison = c(1, 2), max.dataset = 1, 
                                                               title.name = "Decreased signaling (downregulated) at early timepoints vs homeostasis", 
                                                               angle.x = 45, remove.isolate = T, color.text = time_palette[c(1,2)])

netVisual_bubble_Down_Early_vs_Homeostasis_to_Endothelial <- netVisual_bubble(Merged_All_CellChat, targets.use = 2, comparison = c(1, 2), max.dataset = 1, 
                                                                                title.name = "Decreased signaling (downregulated) at early timepoints vs homeostasis", 
                                                                                angle.x = 45, remove.isolate = T, color.text = time_palette[c(1,2)])

netVisual_bubble_Up_Early_vs_Homeostasis_from_Endothelial + netVisual_bubble_Up_Early_vs_Homeostasis_to_Endothelial +
  netVisual_bubble_Down_Early_vs_Homeostasis_from_Endothelial + netVisual_bubble_Down_Early_vs_Homeostasis_to_Endothelial


# Late vs Homeostasis
# Upregulated
netVisual_bubble_Up_Late_vs_Homeostasis_from_Endothelial <- netVisual_bubble(Merged_All_CellChat, sources.use = 2, comparison = c(1, 3), max.dataset = 3, 
                                                              title.name = "Decreased signaling (downregulated) at late timepoints vs homeostasis", 
                                                              angle.x = 45, remove.isolate = T, color.text = time_palette[c(1,3)])

netVisual_bubble_Up_Late_vs_Homeostasis_to_Endothelial <- netVisual_bubble(Merged_All_CellChat, targets.use = 2, comparison = c(1, 3), max.dataset = 3, 
                                                                             title.name = "Decreased signaling (downregulated) at late timepoints vs homeostasis", 
                                                                             angle.x = 45, remove.isolate = T, color.text = time_palette[c(1,3)])

# Downregulated
netVisual_bubble_Down_Late_vs_Homeostasis_from_Endothelial <- netVisual_bubble(Merged_All_CellChat, sources.use = 2, comparison = c(1, 3), max.dataset = 1, 
                                                                             title.name = "Decreased signaling (downregulated) at late timepoints vs homeostasis", 
                                                                             angle.x = 45, remove.isolate = T, color.text = time_palette[c(1,3)])

netVisual_bubble_Down_Late_vs_Homeostasis_to_Endothelial <- netVisual_bubble(Merged_All_CellChat, targets.use = 2, comparison = c(1, 3), max.dataset = 1, 
                                                               title.name = "Decreased signaling (downregulated) at late timepoints vs homeostasis", 
                                                               angle.x = 45, remove.isolate = T, color.text = time_palette[c(1,3)])

netVisual_bubble_Up_Late_vs_Homeostasis_from_Endothelial + netVisual_bubble_Up_Late_vs_Homeostasis_to_Endothelial +
  netVisual_bubble_Down_Late_vs_Homeostasis_from_Endothelial + netVisual_bubble_Down_Late_vs_Homeostasis_to_Endothelial

Ligand_Receptor_BubblePlot_Data <- rbind(netVisual_bubble_Up_Early_vs_Homeostasis_from_Endothelial$data,
                                         netVisual_bubble_Up_Early_vs_Homeostasis_to_Endothelial$data,
                                         netVisual_bubble_Down_Early_vs_Homeostasis_from_Endothelial$data,
                                         netVisual_bubble_Down_Early_vs_Homeostasis_to_Endothelial$data,
                                         netVisual_bubble_Up_Late_vs_Homeostasis_from_Endothelial$data,
                                         netVisual_bubble_Up_Late_vs_Homeostasis_to_Endothelial$data,
                                         netVisual_bubble_Down_Late_vs_Homeostasis_from_Endothelial$data,
                                         netVisual_bubble_Down_Late_vs_Homeostasis_to_Endothelial$data)

write.table(Ligand_Receptor_BubblePlot_Data, file = here("git", "blood_endothelial_project", "cell_chat", "Ligand_Receptor_BubblePlot_Data_v2.csv"))

##### We can also go back and identify incoming and outgoing signaling patterns within each population #####
# Homeostasis 
Homeostasis_CellChat_Centrality <- netAnalysis_computeCentrality(Homeostasis_CellChat, slot.name = "netP")
Homeostasis_Outgoing <- netAnalysis_signalingRole_heatmap(Homeostasis_CellChat_Centrality, pattern = "outgoing", title = "Homeostasis")
Homeostasis_Incoming <- netAnalysis_signalingRole_heatmap(Homeostasis_CellChat_Centrality, pattern = "incoming", title = "Homeostasis")

# Early
Early_CellChat_Centrality <- netAnalysis_computeCentrality(Early_CellChat, slot.name = "netP")
Early_Outgoing <- netAnalysis_signalingRole_heatmap(Early_CellChat_Centrality, pattern = "outgoing", title = "Early")
Early_Incoming <- netAnalysis_signalingRole_heatmap(Early_CellChat_Centrality, pattern = "incoming", title = "Early")

# Late
Late_CellChat_Centrality <- netAnalysis_computeCentrality(Late_CellChat, slot.name = "netP")
Late_Outgoing <- netAnalysis_signalingRole_heatmap(Late_CellChat_Centrality, pattern = "outgoing", title = "Late")
Late_Incoming <- netAnalysis_signalingRole_heatmap(Late_CellChat_Centrality, pattern = "incoming", title = "Late")

Homeostasis_Outgoing + Homeostasis_Incoming
Early_Outgoing + Early_Incoming
Late_Outgoing + Late_Incoming

#### Identify populations with significant changes in sending/receiving signals ####
object_post_compute_centrality <- c("Homeostasis" = Homeostasis_CellChat_Centrality, "Early" = Early_CellChat_Centrality, "Late" = Late_CellChat_Centrality)
num.link <- sapply(object_post_compute_centrality, function(x) {rowSums(x@net$count) + colSums(x@net$count)-diag(x@net$count)})
weight.MinMax <- c(min(num.link), max(num.link)) # control the dot size in the different datasets
gg <- list()
for (i in 1:length(object_post_compute_centrality)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object_post_compute_centrality[[i]], title = names(object_post_compute_centrality)[i], weight.MinMax = weight.MinMax, color.use = broad_colors_subset) + coord_cartesian(xlim = c(0.3, 3.3), ylim = c(0.8, 2.5)) 
}
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
#> Signaling role analysis on the aggregated cell-cell communication network from all signaling pathways
pdf(here("git", "blood_endothelial_project", "figures", "060425", "ScatterPlot_Homeostasis_Early_Late.pdf"), height = 5, width = 17)
patchwork::wrap_plots(plots = gg)
dev.off()


##### Identify dysfunctional signaling via differential expression analysis #####
# CellChat performs an ultra-fast Wilcoxon test using the presto package

# My "positive dataset" is what will be compared against the other dataset
# Early for Early vs Homeostasis
# Late for Late vs Homeostasis and Late vs Early

pos_dataset_early = "Early"
features_name_early = paste0(pos_dataset_early, ".merged")

pos_dataset_late = "Late"
features_name_late = paste0(pos_dataset_late, ".merged")

###### We will first compare the early timepoints to homeostasis #######
Merged_Homeostasis_Early_CellChat <- identifyOverExpressedGenes(Merged_Homeostasis_Early_CellChat, group.dataset = "datasets", 
                                                                pos.dataset = pos_dataset_early, features.name = features_name_early, 
                                                                only.pos = FALSE, thresh.pc = 0.1, thresh.fc = 0.05,thresh.p = 0.05, 
                                                                group.DE.combined = FALSE)


net_Early_vs_Homeostasis <- netMappingDEG(Merged_Homeostasis_Early_CellChat, features.name = features_name_early, variable.all = TRUE)

net_Early_vs_Homeostasis_up <- subsetCommunication(Merged_Homeostasis_Early_CellChat, net = net_Early_vs_Homeostasis, datasets = "Early", 
                                                   ligand.logFC = 0.1, receptor.logFC = 0.1)
# Upregulated in control is downregulated in treatment
net_Early_vs_Homeostasis_down <- subsetCommunication(Merged_Homeostasis_Early_CellChat, net = net_Early_vs_Homeostasis, datasets = "Homeostasis", 
                                                     ligand.logFC = -0.1, receptor.logFC = -0.1)

Early_vs_Homeostasis_up <- extractGeneSubsetFromPair(net_Early_vs_Homeostasis_up, Merged_Homeostasis_Early_CellChat)
Early_vs_Homeostasis_down <- extractGeneSubsetFromPair(net_Early_vs_Homeostasis_down, Merged_Homeostasis_Early_CellChat)

###### Next, compare late timepoints to homeostasis ######
Merged_Homeostasis_Late_CellChat <- identifyOverExpressedGenes(Merged_Homeostasis_Late_CellChat, group.dataset = "datasets", 
                                                                pos.dataset = pos_dataset_late, features.name = features_name_late, 
                                                                only.pos = FALSE, thresh.pc = 0.1, thresh.fc = 0.05,thresh.p = 0.05, 
                                                                group.DE.combined = FALSE)


net_Late_vs_Homeostasis <- netMappingDEG(Merged_Homeostasis_Late_CellChat, features.name = features_name_late, variable.all = TRUE)

net_Late_vs_Homeostasis_up <- subsetCommunication(Merged_Homeostasis_Late_CellChat, net = net_Late_vs_Homeostasis, datasets = "Late", 
                                                   ligand.logFC = 0.1, receptor.logFC = 0.1)
# Upregulated in control is downregulated in treatment
net_Late_vs_Homeostasis_down <- subsetCommunication(Merged_Homeostasis_Late_CellChat, net = net_Late_vs_Homeostasis, datasets = "Homeostasis", 
                                                     ligand.logFC = -0.1, receptor.logFC = -0.1)

Late_vs_Homeostasis_up <- extractGeneSubsetFromPair(net_Late_vs_Homeostasis_up, Merged_Homeostasis_Late_CellChat)
Late_vs_Homeostasis_down <- extractGeneSubsetFromPair(net_Late_vs_Homeostasis_down, Merged_Homeostasis_Late_CellChat)

# ###### Lastly, compare late timepoints to early #####
# Merged_Early_Late_CellChat <- identifyOverExpressedGenes(Merged_Early_Late_CellChat, group.dataset = "datasets", 
#                                                                pos.dataset = pos_dataset_late, features.name = features_name_late, 
#                                                                only.pos = FALSE, thresh.pc = 0.1, thresh.fc = 0.05,thresh.p = 0.05, 
#                                                                group.DE.combined = FALSE)
# 
# 
# net_Late_vs_Early <- netMappingDEG(Merged_Early_Late_CellChat, features.name = features_name_late, variable.all = TRUE)
# 
# net_Late_vs_Early_up <- subsetCommunication(Merged_Early_Late_CellChat, net = net_Late_vs_Early, datasets = "Late", 
#                                                   ligand.logFC = 0.1, receptor.logFC = 0.1)
# # Upregulated in control is downregulated in treatment
# net_Late_vs_Early_down <- subsetCommunication(Merged_Early_Late_CellChat, net = net_Late_vs_Early, datasets = "Early", 
#                                                     ligand.logFC = -0.1, receptor.logFC = -0.1)
# 
# Late_vs_Early_up <- extractGeneSubsetFromPair(net_Late_vs_Early_up, Merged_Early_Late_CellChat)
# Late_vs_Early_down <- extractGeneSubsetFromPair(net_Late_vs_Early_down, Merged_Early_Late_CellChat)

###### Save data frames as csv files ######
write.csv(net_Early_vs_Homeostasis_up, file = here("git", "blood_endothelial_project", "cell_chat", "Early_vs_Homeostasis_Up_v3.csv"))
write.csv(net_Early_vs_Homeostasis_down, file = here("git", "blood_endothelial_project", "cell_chat", "Early_vs_Homeostasis_Down_v3.csv"))

write.csv(Early_vs_Homeostasis_up, file = here("git", "blood_endothelial_project", "cell_chat", "Early_vs_Homeostasis_Up_Genes_v3.csv"))
write.csv(Early_vs_Homeostasis_down, file = here("git", "blood_endothelial_project", "cell_chat", "Early_vs_Homeostasis_Down_Genes_v3.csv"))

write.csv(net_Late_vs_Homeostasis_up, file = here("git", "blood_endothelial_project", "cell_chat", "Late_vs_Homeostasis_Up_v3.csv"))
write.csv(net_Late_vs_Homeostasis_down, file = here("git", "blood_endothelial_project", "cell_chat", "Late_vs_Homeostasis_Down_v3.csv"))

write.csv(Late_vs_Homeostasis_up, file = here("git", "blood_endothelial_project", "cell_chat", "Late_vs_Homeostasis_Up_Genes_v3.csv"))
write.csv(Late_vs_Homeostasis_down, file = here("git", "blood_endothelial_project", "cell_chat", "Late_vs_Homeostasis_Down_Genes_v3.csv"))

##### Comparisons of Dysfunctional Signaling #####
# Read tables (for now I am using the list.files code, but they can be read in individually like this)
net_Early_vs_Homeostasis_up <- read.csv(file = here("git", "blood_endothelial_project", "cell_chat", "Early_vs_Homeostasis_Up.csv"))
net_Early_vs_Homeostasis_down <- read.csv(file = here("git", "blood_endothelial_project", "cell_chat", "Early_vs_Homeostasis_Down.csv"))
net_Late_vs_Homeostasis_up <- read.csv(file = here("git", "blood_endothelial_project", "cell_chat", "Late_vs_Homeostasis_Up.csv"))
net_Late_vs_Homeostasis_down <- read.csv(file = here("git", "blood_endothelial_project", "cell_chat", "Late_vs_Homeostasis_Down.csv"))
net_Late_vs_Early_up <- read.csv(file = here("git", "blood_endothelial_project", "cell_chat", "Late_vs_Early_Up.csv"))
net_Late_vs_Early_down <- read.csv(file = here("git", "blood_endothelial_project", "cell_chat", "Late_vs_Early_Down.csv"))



Dysregulated_lists <- list.files(path="git/blood_endothelial_project/cell_chat", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(5, 7, 9, 11, 13, 15)]
# [1] "git/blood_endothelial_project/cell_chat/Early_vs_Homeostasis_Down_v2.csv"
# [2] "git/blood_endothelial_project/cell_chat/Early_vs_Homeostasis_Up_v2.csv"  
# [3] "git/blood_endothelial_project/cell_chat/Late_vs_Early_Down_v2.csv"       
# [4] "git/blood_endothelial_project/cell_chat/Late_vs_Early_Up_v2.csv"         
# [5] "git/blood_endothelial_project/cell_chat/Late_vs_Homeostasis_Down_v2.csv" 
# [6] "git/blood_endothelial_project/cell_chat/Late_vs_Homeostasis_Up_v2.csv"    

EC_Source <- lapply(Dysregulated_lists, function(x) {
  table <- read.csv(x, header=TRUE) # load file
  EC_Source <- dplyr::filter(table, source == "Blood_Endothelial")
  Subset_EC_Source <- EC_Source[, c(4, 9:10)]
})

names(EC_Source) <- c("Early_vs_Homeostasis_Down", "Early_vs_Homeostasis_Up",
                      "Late_vs_Early_Down", "Late_vs_Early_Up",
                      "Late_vs_Homeostasis_Down", "Late_vs_Homeostasis_Up")

Early_vs_Homeostasis_Down_Source <- EC_Source[1]
unique(Early_vs_Homeostasis_Down_Source$Early_vs_Homeostasis_Down$ligand)
# [1] "Cxcl12" "Gas6"   "Jam2"  

Early_vs_Homeostasis_Up_Source <- EC_Source[2]
unique(Early_vs_Homeostasis_Up_Source$Early_vs_Homeostasis_Up$ligand)
# [1] "Lgals9" "Lama4"  "Col4a1" "Col4a2" "Gja1"   "Apoe"  

Late_vs_Early_Down_Source <- EC_Source[3]
unique(Late_vs_Early_Down_Source$Late_vs_Early_Down$ligand)
# [1] "Lgals9" "Lama4"  "Ptprm"  "Sema6a" "Apoe"  

Late_vs_Early_Up_Source <- EC_Source[4]
unique(Late_vs_Early_Up_Source$Late_vs_Early_Up$ligand)
# [1] "Cdh5" "Esam" "F11r"

Late_vs_Homeostasis_Down_Source <- EC_Source[5]
unique(Late_vs_Homeostasis_Down_Source$Late_vs_Homeostasis_Down$ligand)
# [1] "Pdgfd" "Lama4" "Jam2"  "Ptprm"

Late_vs_Homeostasis_Up_Source <- EC_Source[6]
unique(Late_vs_Homeostasis_Up_Source$Late_vs_Homeostasis_Up$ligand)
# [1] "Mif"    "Col4a1" "Col4a2" "Ppia"   "Cdh5"   "Esam"   "F11r" 


intersect(Early_vs_Homeostasis_Down_Source$Early_vs_Homeostasis_Down$ligand,
          Late_vs_Homeostasis_Down_Source$Late_vs_Homeostasis_Down$ligand)
# [1] "Jam2"

intersect(Early_vs_Homeostasis_Up_Source$Early_vs_Homeostasis_Up$ligand,
          Late_vs_Homeostasis_Up_Source$Late_vs_Homeostasis_Up$ligand)
# [1] "Col4a1" "Col4a2"

Early_vs_Homeostasis_Up_Source$Early_vs_Homeostasis_Up$Timepoint <- "Early"
Early_vs_Homeostasis_Down_Source$Early_vs_Homeostasis_Down$Timepoint <- "Early"
Late_vs_Homeostasis_Up_Source$Late_vs_Homeostasis_Up$Timepoint <- "Late"
Late_vs_Homeostasis_Down_Source$Late_vs_Homeostasis_Down$Timepoint <- "Late"

Early_vs_Homeostasis_Up_Source$Early_vs_Homeostasis_Up$Regulation <- "Up"
Early_vs_Homeostasis_Down_Source$Early_vs_Homeostasis_Down$Regulation <- "Down"
Late_vs_Homeostasis_Up_Source$Late_vs_Homeostasis_Up$Regulation <- "Up"
Late_vs_Homeostasis_Down_Source$Late_vs_Homeostasis_Down$Regulation <- "Down"

Early_vs_Homeostasis_Up_Source_Blood_EC_Subset <- unique(Early_vs_Homeostasis_Up_Source$Early_vs_Homeostasis_Up)
Early_vs_Homeostasis_Down_Source_Blood_EC_Subset <- unique(Early_vs_Homeostasis_Down_Source$Early_vs_Homeostasis_Down)
Late_vs_Homeostasis_Up_Source_Blood_EC_Subset <- unique(Late_vs_Homeostasis_Up_Source$Late_vs_Homeostasis_Up)
Late_vs_Homeostasis_Down_Source_Blood_EC_Subset <- unique(Late_vs_Homeostasis_Down_Source$Late_vs_Homeostasis_Down)

Blood_EC_Subset_Source <- rbind(Early_vs_Homeostasis_Up_Source_Blood_EC_Subset,
      Early_vs_Homeostasis_Down_Source_Blood_EC_Subset,
      Late_vs_Homeostasis_Up_Source_Blood_EC_Subset,
      Late_vs_Homeostasis_Down_Source_Blood_EC_Subset)

write.csv(Blood_EC_Subset_Source, file = here("git", "blood_endothelial_project", "cell_chat", "Blood_EC_Subset_Source.csv"))

EC_Target <- lapply(Dysregulated_lists, function(x) {
  table <- read.csv(x, header=TRUE) # load file
  EC_Target <- dplyr::filter(table, target == "Blood_Endothelial")
  Subset_EC_Target <- EC_Target[, c(4:5, 9:10)]
})

names(EC_Target) <- c("Early_vs_Homeostasis_Down", "Early_vs_Homeostasis_Up",
                      "Late_vs_Early_Down", "Late_vs_Early_Up",
                      "Late_vs_Homeostasis_Down", "Late_vs_Homeostasis_Up")

# Ligands
Early_vs_Homeostasis_Down_Target <- EC_Target[1]
unique(Early_vs_Homeostasis_Down_Target$Early_vs_Homeostasis_Down$ligand)
# [1] "Ppia" "Jam2"

Early_vs_Homeostasis_Up_Target <- EC_Target[2]
unique(Early_vs_Homeostasis_Up_Target$Early_vs_Homeostasis_Up$ligand)
# [1] "Ptn"   "Lama4" "Gja1" 

intersect(Early_vs_Homeostasis_Down_Target$Early_vs_Homeostasis_Down$ligand,
          Early_vs_Homeostasis_Up_Target$Early_vs_Homeostasis_Up$ligand)
# character(0)

Early_vs_Homeostasis_Target_Ligand_Venn <- list(Early_vs_Homeostasis_Down_Target$Early_vs_Homeostasis_Down$ligand,
                                  Early_vs_Homeostasis_Up_Target$Early_vs_Homeostasis_Up$ligand)
names(Early_vs_Homeostasis_Target_Ligand_Venn) <- c("Early_Down_Target_Ligand", "Early_Up_Target_Ligand")
colors <- c("lightskyblue3", "darkorange2")
Early_vs_Homeostasis_Target_Ligand_Venn_Plot <- ggvenn(Early_vs_Homeostasis_Target_Ligand_Venn,
                      stroke_size = 0.25,
                      fill_color = colors,
                      set_name_size = 5,
                      text_size =5,
                      show_percentage = FALSE) + coord_cartesian(clip="off")

Late_vs_Early_Down_Target <- EC_Target[3]
unique(Late_vs_Early_Down_Target$Late_vs_Early_Down$ligand)
# [1] "Ptprm"  "Sema6a"

Late_vs_Early_Up_Target <- EC_Target[4]
unique(Late_vs_Early_Up_Target$Late_vs_Early_Up$ligand)
# [1] "Thbs1" "Comp"  "Cdh5"  "Esam"  "F11r" 

intersect(Late_vs_Early_Down_Target$Late_vs_Early_Down$ligand,
          Late_vs_Early_Up_Target$Late_vs_Early_Up$ligand)
# character(0)

Late_vs_Homeostasis_Down_Target <- EC_Target[5]
unique(Late_vs_Homeostasis_Down_Target$Late_vs_Homeostasis_Down$ligand)
# [1] "Pgf"   "Lama2" "Lama4" "Lamb1" "Lamc1" "Jam2"  "Ptprm" "Tenm3"

Late_vs_Homeostasis_Up_Target <- EC_Target[6]
unique(Late_vs_Homeostasis_Up_Target$Late_vs_Homeostasis_Up$ligand)
# [1] "Ppia" "Cdh5" "Esam" "F11r"

intersect(Late_vs_Homeostasis_Down_Target$Late_vs_Homeostasis_Down$ligand,
          Late_vs_Homeostasis_Up_Target$Late_vs_Homeostasis_Up$ligand)
# character(0)

Late_vs_Homeostasis_Target_Ligand_Venn <- list(Late_vs_Homeostasis_Down_Target$Late_vs_Homeostasis_Down$ligand,
                                                Late_vs_Homeostasis_Up_Target$Late_vs_Homeostasis_Up$ligand)
names(Late_vs_Homeostasis_Target_Ligand_Venn) <- c("Late_Down_Target_Ligand", "Late_Up_Target_Ligand")
Late_vs_Homeostasis_Target_Ligand_Venn_Plot <- ggvenn(Late_vs_Homeostasis_Target_Ligand_Venn,
                                                       stroke_size = 0.25,
                                                       fill_color = colors,
                                                       set_name_size = 5,
                                                       text_size =5,
                                                       show_percentage = FALSE) + coord_cartesian(clip="off")


Early_vs_Homeostasis_Up_Target$Early_vs_Homeostasis_Up$Timepoint <- "Early"
Early_vs_Homeostasis_Down_Target$Early_vs_Homeostasis_Down$Timepoint <- "Early"
Late_vs_Homeostasis_Up_Target$Late_vs_Homeostasis_Up$Timepoint <- "Late"
Late_vs_Homeostasis_Down_Target$Late_vs_Homeostasis_Down$Timepoint <- "Late"

Early_vs_Homeostasis_Up_Target$Early_vs_Homeostasis_Up$Regulation <- "Up"
Early_vs_Homeostasis_Down_Target$Early_vs_Homeostasis_Down$Regulation <- "Down"
Late_vs_Homeostasis_Up_Target$Late_vs_Homeostasis_Up$Regulation <- "Up"
Late_vs_Homeostasis_Down_Target$Late_vs_Homeostasis_Down$Regulation <- "Down"

Early_vs_Homeostasis_Up_Target_Blood_EC_Subset <- unique(Early_vs_Homeostasis_Up_Target$Early_vs_Homeostasis_Up)
Early_vs_Homeostasis_Down_Target_Blood_EC_Subset <- unique(Early_vs_Homeostasis_Down_Target$Early_vs_Homeostasis_Down)
Late_vs_Homeostasis_Up_Target_Blood_EC_Subset <- unique(Late_vs_Homeostasis_Up_Target$Late_vs_Homeostasis_Up)
Late_vs_Homeostasis_Down_Target_Blood_EC_Subset <- unique(Late_vs_Homeostasis_Down_Target$Late_vs_Homeostasis_Down)

Blood_EC_Subset_Target <- rbind(Early_vs_Homeostasis_Up_Target_Blood_EC_Subset,
                                Early_vs_Homeostasis_Down_Target_Blood_EC_Subset,
                                Late_vs_Homeostasis_Up_Target_Blood_EC_Subset,
                                Late_vs_Homeostasis_Down_Target_Blood_EC_Subset)

write.csv(Blood_EC_Subset_Target, file = here("git", "blood_endothelial_project", "cell_chat", "Blood_EC_Subset_Target.csv"))





# Receptors
unique(Early_vs_Homeostasis_Down_Target$Early_vs_Homeostasis_Down$receptor)
# [1] "Bsg"  "Jam2"

unique(Early_vs_Homeostasis_Up_Target$Early_vs_Homeostasis_Up$receptor)
# [1] "Ncl"         "ITGA6_ITGB1" "Gja1"  

intersect(Early_vs_Homeostasis_Down_Target$Early_vs_Homeostasis_Down$receptor,
          Early_vs_Homeostasis_Up_Target$Early_vs_Homeostasis_Up$receptor)
# character(0)

Early_vs_Homeostasis_Target_Receptor_Venn <- list(Early_vs_Homeostasis_Down_Target$Early_vs_Homeostasis_Down$receptor,
                                               Early_vs_Homeostasis_Up_Target$Early_vs_Homeostasis_Up$receptor)
names(Early_vs_Homeostasis_Target_Receptor_Venn) <- c("Early_Down_Target_Receptor", "Early_Up_Target_Receptor")
Early_vs_Homeostasis_Target_Receptor_Venn_Plot <- ggvenn(Early_vs_Homeostasis_Target_Receptor_Venn,
                                                      stroke_size = 0.25,
                                                      fill_color = colors,
                                                      set_name_size = 5,
                                                      text_size =5,
                                                      show_percentage = FALSE) + coord_cartesian(clip="off")

unique(Late_vs_Early_Down_Target$Late_vs_Early_Down$receptor)
# [1] "Ptprm"  "Plxna2"     

unique(Late_vs_Early_Up_Target$Late_vs_Early_Up$receptor)
# [1] "Cd47" "Cdh5" "Esam" "F11r"

intersect(Late_vs_Early_Down_Target$Late_vs_Early_Down$receptor,
          Late_vs_Early_Up_Target$Late_vs_Early_Up$receptor)
# character(0)


unique(Late_vs_Homeostasis_Down_Target$Late_vs_Homeostasis_Down$receptor)
# [1] "Flt1"        "ITGA6_ITGB1" "Jam2"        "Ptprm"       "Adgrl2"    

unique(Late_vs_Homeostasis_Up_Target$Late_vs_Homeostasis_Up$receptor)
# [1] "Bsg"  "Cdh5" "Esam" "F11r"   

intersect(Late_vs_Homeostasis_Down_Target$Late_vs_Homeostasis_Down$receptor,
          Late_vs_Homeostasis_Up_Target$Late_vs_Homeostasis_Up$receptor)
# character(0)

Late_vs_Homeostasis_Target_Receptor_Venn <- list(Late_vs_Homeostasis_Down_Target$Late_vs_Homeostasis_Down$receptor,
                                               Late_vs_Homeostasis_Up_Target$Late_vs_Homeostasis_Up$receptor)
names(Late_vs_Homeostasis_Target_Receptor_Venn) <- c("Late_Down_Target_Receptor", "Late_Up_Target_Receptor")
Late_vs_Homeostasis_Target_Receptor_Venn_Plot <- ggvenn(Late_vs_Homeostasis_Target_Receptor_Venn,
                                                      stroke_size = 0.25,
                                                      fill_color = colors,
                                                      set_name_size = 5,
                                                      text_size =5,
                                                      show_percentage = FALSE) + coord_cartesian(clip="off")

# View all upregulated and downregulated early and late target ligands and receptor venn diagram plots
Early_vs_Homeostasis_Target_Ligand_Venn_Plot + Late_vs_Homeostasis_Target_Ligand_Venn_Plot +
  Early_vs_Homeostasis_Target_Receptor_Venn_Plot + Late_vs_Homeostasis_Target_Receptor_Venn_Plot






