#### Meta-analysis of single-cell RNA-seq tissue: Differential expression analysis ####
# Katie Ford
# October 22, 2024

#### Preliminary Steps ####
##### Establish the working directory #####
setwd("/data/hps/assoc/private/chavkin_lab/user/kford")

##### Load packages #####
library(Seurat)
library(MAST)
library(EDASeq)
library(RUVSeq)
library(edgeR)
library(here)

##### Read Files #####
MI_so_Blood_Endothelial <- readRDS(file = here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_Integrated_rm_Lymphatic.rds"))
MI_so_Blood_Endothelial
# An object of class Seurat 
# 52982 features across 11239 samples within 3 assays 
# Active assay: RNA (33614 features, 2000 variable features)
# 3 layers present: scale.data, data, counts
# 2 other assays present: SCT, integrated
# 2 dimensional reductions calculated: pca, umap

# The default assay is listed above, but can also confirm with the below code
DefaultAssay(MI_so_Blood_Endothelial)
# [1] "RNA"

head(MI_so_Blood_Endothelial[[]])
#                            orig.ident nCount_RNA nFeature_RNA samples percent.mt RNA_snn_res.0.5 seurat_clusters
# Farbehi_AAACCTGAGCCTCGTG-1    Farbehi       1398          937      d0   1.072961               2               9
# Farbehi_AAACCTGTCAACACTG-1    Farbehi       1234          842      d0   1.053485               2               0
# Farbehi_AAACCTGTCACATAGC-1    Farbehi        776          595      d0   1.030928               2               3
# Farbehi_AAACGGGAGAACTCGG-1    Farbehi       2393         1433      d0   2.089427               6               3
# Farbehi_AAACGGGCAATCAGAA-1    Farbehi       2085         1225      d0   1.774580               2               0
# Farbehi_AAACGGGCACGCATCG-1    Farbehi        822          551      d0   4.866180               2               9
#                            scDblFinder.class scDblFinder.score RNA_snn_res.0.8 nCount_SCT nFeature_SCT
# Farbehi_AAACCTGAGCCTCGTG-1           singlet      3.247190e-04               2       1536          937
# Farbehi_AAACCTGTCAACACTG-1           singlet      1.164752e-04               1       1486          842
# Farbehi_AAACCTGTCACATAGC-1           singlet      1.003078e-04               3       1575          633
# Farbehi_AAACGGGAGAACTCGG-1           singlet      1.051347e-04               4       2156         1431
# Farbehi_AAACGGGCAATCAGAA-1           singlet      3.623544e-04               1       2013         1225
# Farbehi_AAACGGGCACGCATCG-1           singlet      5.924463e-05               3       1605          571
#                            integrated_snn_res.0.8     SingleR_Labels SingleR_Scores_Angiogenic SingleR_Scores_Arterial
# Farbehi_AAACCTGAGCCTCGTG-1                      9 Capillary_Arterial                 0.5326488               0.6084838
# Farbehi_AAACCTGTCAACACTG-1                      0          Capillary                 0.5190025               0.4739774
# Farbehi_AAACCTGTCACATAGC-1                      3 Capillary_Arterial                 0.4994326               0.5142509
# Farbehi_AAACGGGAGAACTCGG-1                      3 Capillary_Arterial                 0.6195700               0.6363398
# Farbehi_AAACGGGCAATCAGAA-1                      0          Capillary                 0.5981086               0.5789354
# Farbehi_AAACGGGCACGCATCG-1                      9 Capillary_Arterial                 0.4123062               0.5230524
#                            SingleR_Scores_Capillary SingleR_Scores_Capillary_Arterial SingleR_Scores_Capillary_Venous
# Farbehi_AAACCTGAGCCTCGTG-1                0.6068928                         0.6608536                       0.5125914
# Farbehi_AAACCTGTCAACACTG-1                0.5626968                         0.5536302                       0.4675757
# Farbehi_AAACCTGTCACATAGC-1                0.5399279                         0.5835655                       0.4689589
# Farbehi_AAACGGGAGAACTCGG-1                0.6640005                         0.7063505                       0.5383699
# Farbehi_AAACGGGCAATCAGAA-1                0.6346039                         0.6364149                       0.5382476
# Farbehi_AAACGGGCACGCATCG-1                0.4990272                         0.5677439                       0.4267153
#                            SingleR_Scores_Interferon SingleR_Scores_Venous SingleR_Scores_Lymphatic
# Farbehi_AAACCTGAGCCTCGTG-1                 0.6327667             0.3483652                0.2715265
# Farbehi_AAACCTGTCAACACTG-1                 0.5618373             0.3168706                0.2342437
# Farbehi_AAACCTGTCACATAGC-1                 0.5618657             0.3887406                0.2691311
# Farbehi_AAACGGGAGAACTCGG-1                 0.6738648             0.3694336                0.2819593
# Farbehi_AAACGGGCAATCAGAA-1                 0.6434880             0.3883709                0.2842484
# Farbehi_AAACGGGCACGCATCG-1                 0.5473893             0.2755943                0.2410873


MI_so_Blood_Endothelial <- SetIdent(MI_so_Blood_Endothelial, value = "SingleR_Labels")
MI_so_Blood_Endothelial <- SetIdent(MI_so_Blood_Endothelial, value = "samples")

# Test for genes differentially expressed between d28 and d0 in the angiogenic subtype
# ident.2 is the control-- when not specified it will compare against all other cells
# We will use the "data" slot which is the normalized expression matrix
# We will include the original identity of the data as a latent variable
# We will use MAST for differential expression for now.  We are limited to "negbinom", "LR", "poisson" and "MAST" when
# we use a latent variable:
### When using "LR": glm.fit: fitted probabilities numerically 0 or 1 occurred
### When using "poisson": In FUN(X[[i]], ...) : Skipping gene --- 77. Fewer than 3 cells in both clusters.
### When using "negbinom": In theta.ml(Y, mu, sum(w), w, limit = control$maxit, trace = control$trace >  ... : iteration limit reached
# So that left us with "MAST" however I'm not sure that is the correct approach. 
# Below, I will use for loops to find markers for each population


Split_Seurat <- SplitObject(MI_so_Blood_Endothelial, "SingleR_Labels")

# Reorder list of Dataframe
Split_Seurat <- Split_Seurat[c("Angiogenic", "Venous", "Capillary_Venous", "Capillary", "Capillary_Arterial", "Arterial", "Interferon")]
Titles <- c("Angiogenic", "Venous", "Capillary_Venous", "Capillary", "Capillary_Arterial", "Arterial", "Interferon")

# Read in lists of positive controls for later
Positive_Controls <- readxl::read_excel(here("git", "blood_endothelial_project", "controls", "Positive_Control_Lists.xlsx"), sheet = 1)
Positive_Controls <- c(Positive_Controls$Gene, "Nrg1")
Cell_Cycle_Controls <- readxl::read_excel(here("git", "blood_endothelial_project", "controls", "Positive_Control_Lists.xlsx"), sheet = 2, col_names = FALSE)
Signaling_Controls <- readxl::read_excel(here("git", "blood_endothelial_project", "controls", "Positive_Control_Lists.xlsx"), sheet = 3)


#### Compare Day 3 to Day 0 ####
##### Wilcox #####
for (i in 1:length(Split_Seurat)){
  
  Wilcox_Markers <- FindMarkers(object = Split_Seurat[[i]], slot = "data", test.use = "wilcox", min.pct = 0.30,
                            ident.1 = "d3", ident.2 = "d0", group.by = "samples")
  assign(paste0("Wilcox", i, ".markers"), Wilcox_Markers) # can save variable in environment with assign
  write.csv(Wilcox_Markers, file = here("git", "blood_endothelial_project", "DE_lists", "Day3_vs_Day0", "No_Latent_Variable", paste0("Wilcox_", Titles[i], "_Markers_no_LV_0.30min.csv")))
}

Wilcox_Markers_All_Subtypes <- FindMarkers(object = MI_so_Blood_Endothelial, slot = "data", test.use = "wilcox", min.pct = 0.20,
                                       ident.1 = "d3", ident.2 = "d0")
write.csv(Wilcox_Markers_All_Subtypes, file = here("git", "blood_endothelial_project", "DE_lists", "Day3_vs_Day0", "No_Latent_Variable", paste0("Wilcox_All_Subtypes_Markers_no_LV_0.20min.csv")))

##### Report the number of differentially expressed Genes #####
files <- list.files(path="git/blood_endothelial_project/DE_lists/Day3_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[13]

lapply(files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  upregulated <- nrow(dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC > 0))
  downregulated <- nrow(dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC < 0))
  data.frame(upregulated, downregulated)
})

# 1% 
# [[1]]
# upregulated downregulated
# 1         345           532

# 5%
# [[1]]
# upregulated downregulated
# 1         226           508

# 10%
# [[1]]
# upregulated downregulated
# 1         164           444

# 15% 
# [[1]]
# upregulated downregulated
# 1         131           392

# 20%
# [[1]]
# upregulated downregulated
# 1          99           329

# 25%
# [[1]]
# upregulated downregulated
# 1          76           270

# 30%
# [[1]]
# upregulated downregulated
# 1          61           230


lapply(files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  filtered <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC > 0)
  intersect(filtered$X, c(Positive_Controls, Cell_Cycle_Controls$...1, Signaling_Controls$Genes))
})

# 1% 
# [[1]]
# [1] "Klf2"   "Cdkn1a"

# 5%
# [[1]]
# [1] "Klf2"   "Cdkn1a"

# 10%
# [[1]]
# [1] "Klf2"   "Cdkn1a"

# 15%
# [[1]]
# [1] "Klf2"   "Cdkn1a"

# 20% 
# [[1]]
# [1] "Klf2"   "Cdkn1a"

# 25%
# [[1]]
# [1] "Klf2"   "Cdkn1a"

# 30%
# [[1]]
# [1] "Klf2"


lapply(files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  filtered <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC < 0)
  intersect(filtered$X, c(Positive_Controls, Cell_Cycle_Controls$...1, Signaling_Controls$Genes))
})
# 1% 
# [[1]]
# [1] "Nrp1"   "Kdr"    "Cdkn1c"

# 5% 
# [[1]]
# [1] "Nrp1"   "Kdr"    "Cdkn1c"

# 10% 
# [[1]]
# [1] "Nrp1"   "Kdr"    "Cdkn1c"

# 15% 
# [[1]]
# [1] "Nrp1"   "Kdr"    "Cdkn1c"

# 20%
# [[1]]
# [1] "Nrp1"   "Kdr"    "Cdkn1c"

# 25%
# [[1]]
# [1] "Nrp1"   "Kdr"    "Cdkn1c"

# 30%
# [[1]]
# [1] "Nrp1"   "Kdr"    "Cdkn1c"


#### Compare Day 7 to Day 0 ####
##### Wilcox #####
for (i in 1:length(Split_Seurat)){
  
  Wilcox_Markers <- FindMarkers(object = Split_Seurat[[i]], slot = "data", test.use = "wilcox", min.pct = 0.30,
                                ident.1 = "d7", ident.2 = "d0", group.by = "samples")
  assign(paste0("Wilcox", i, ".markers"), Wilcox_Markers) # can save variable in environment with assign
  write.csv(Wilcox_Markers, file = here("git", "blood_endothelial_project", "DE_lists", "Day7_vs_Day0", "No_Latent_Variable", paste0("Wilcox_", Titles[i], "_Markers_no_LV_0.30min.csv")))
}

Wilcox_Markers_All_Subtypes <- FindMarkers(object = MI_so_Blood_Endothelial, slot = "data", test.use = "wilcox", min.pct = 0.20,
                                           ident.1 = "d7", ident.2 = "d0")
write.csv(Wilcox_Markers_All_Subtypes, file = here("git", "blood_endothelial_project", "DE_lists", "Day7_vs_Day0", "No_Latent_Variable", paste0("Wilcox_All_Subtypes_Markers_no_LV_0.20min.csv")))

##### Report the number of differentially expressed Genes #####
files <- list.files(path="git/blood_endothelial_project/DE_lists/Day7_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[13]

lapply(files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  upregulated <- nrow(dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC > 0))
  downregulated <- nrow(dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC < 0))
  data.frame(upregulated, downregulated)
})
# 1%
# [[1]]
# upregulated downregulated
# 1        1682           105

# 5% 
# [[1]]
# upregulated downregulated
# 1        1432            90

# 10%
# [[1]]
# upregulated downregulated
# 1        1178            75

# 15%
# [[1]]
# upregulated downregulated
# 1         937            71

# 20%
# [[1]]
# upregulated downregulated
# 1         725            68

# 25%
# [[1]]
# upregulated downregulated
# 1         549            61

# 30% 
# [[1]]
# upregulated downregulated
# 1         399            56


lapply(files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  filtered <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC > 0)
  intersect(filtered$X, c(Positive_Controls, Cell_Cycle_Controls$...1, Signaling_Controls$Genes))
})
# 1%
# [[1]]
# [1] "Sparc"  "Cdk1"   "Mki67"  "Apln"   "Ccna2"  "Ccnd1"  "Pcna"   "Ccnb1"  "Nrp2"   "Mapk1"  "Cdk4"   "Ccne2"  "Cdkn2c" "Cdkn2a" "Tgfbr2"
# [16] "Ccnd3" 

# 5%
# [[1]]
# [1] "Sparc"  "Cdk1"   "Apln"   "Ccnd1"  "Pcna"   "Nrp2"   "Mapk1"  "Cdk4"   "Cdkn2c" "Tgfbr2" "Ccnd3" 

# 10%
# [[1]]
# [1] "Sparc"  "Apln"   "Ccnd1"  "Pcna"   "Nrp2"   "Mapk1"  "Cdk4"   "Tgfbr2" "Ccnd3" 

# 15% 
# [[1]]
# [1] "Sparc"  "Ccnd1"  "Pcna"   "Nrp2"   "Mapk1"  "Cdk4"   "Tgfbr2" "Ccnd3" 

# 20%
# [[1]]
# [1] "Sparc"  "Ccnd1"  "Nrp2"   "Mapk1"  "Cdk4"   "Tgfbr2" "Ccnd3" 

# 25%
# [[1]]
# [1] "Sparc" "Ccnd1" "Nrp2"  "Mapk1" "Cdk4"  "Ccnd3"

# 30% 
# [[1]]
# [1] "Sparc" "Ccnd1" "Nrp2"  "Ccnd3"

lapply(files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  filtered <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC < 0)
  intersect(filtered$X, c(Positive_Controls, Cell_Cycle_Controls$...1, Signaling_Controls$Genes))
})
# 5%
# [[1]]
# [1] "Cdkn1c"

# 1%
# [[1]]
# [1] "Cdkn1c"

# 10%
# [[1]]
# [1] "Cdkn1c"

# 15% 
# [[1]]
# [1] "Cdkn1c"

# 20%
# [[1]]
# [1] "Cdkn1c"

# 25% 
# [[1]]
# [1] "Cdkn1c"

# 30%
# [[1]]
# [1] "Cdkn1c"

#### Compare Day 14 to Day 0 ####
##### Wilcox #####
for (i in 1:length(Split_Seurat)){
  
  Wilcox_Markers <- FindMarkers(object = Split_Seurat[[i]], slot = "data", test.use = "wilcox", min.pct = 0.30,
                                ident.1 = "d14", ident.2 = "d0", group.by = "samples")
  assign(paste0("Wilcox", i, ".markers"), Wilcox_Markers) # can save variable in environment with assign
  write.csv(Wilcox_Markers, file = here("git", "blood_endothelial_project", "DE_lists", "Day14_vs_Day0", "No_Latent_Variable", paste0("Wilcox_", Titles[i], "_Markers_no_LV_0.30min.csv")))
}

Wilcox_Markers_All_Subtypes <- FindMarkers(object = MI_so_Blood_Endothelial, slot = "data", test.use = "wilcox", min.pct = 0.20,
                                           ident.1 = "d14", ident.2 = "d0")
write.csv(Wilcox_Markers_All_Subtypes, file = here("git", "blood_endothelial_project", "DE_lists", "Day14_vs_Day0", "No_Latent_Variable", paste0("Wilcox_All_Subtypes_Markers_no_LV_0.20min.csv")))


##### Report the number of differentially expressed Genes #####
files <- list.files(path="git/blood_endothelial_project/DE_lists/Day14_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[13]

lapply(files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  upregulated <- nrow(dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC > 0))
  downregulated <- nrow(dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC < 0))
  data.frame(upregulated, downregulated)
})
# 1%
# [[1]]
# upregulated downregulated
# 1        1157          1035

# 5% 
# [[1]]
# upregulated downregulated
# 1        1022           804

# 10%
# [[1]]
# upregulated downregulated
# 1         876           548

# 15% 
# [[1]]
# upregulated downregulated
# 1         747           390

# 20%
# [[1]]
# upregulated downregulated
# 1         635           285

# 25%
# [[1]]
# upregulated downregulated
# 1         537           207

# 30%
# [[1]]
# upregulated downregulated
# 1         454           161

lapply(files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  filtered <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC > 0)
  intersect(filtered$X, c(Positive_Controls, Cell_Cycle_Controls$...1, Signaling_Controls$Genes))
})

# 1% 
# [[1]]
# [1] "Sparc" "Apln"  "Cdk1"  "Mapk3" "Akt1"  "Cdk4"  "Gja4" 

# 5% 
# [[1]]
# [1] "Sparc" "Apln"  "Mapk3" "Akt1"  "Cdk4"  "Gja4" 

# 10% 
# [[1]]
# [1] "Sparc" "Mapk3" "Akt1"  "Cdk4"  "Gja4" 

# 15% 
# [[1]]
# [1] "Sparc" "Mapk3" "Akt1"  "Cdk4" 

# 20%
# [[1]]
# [1] "Sparc" "Mapk3" "Cdk4" 

# 25%
# [[1]]
# [1] "Sparc" "Mapk3" "Cdk4" 

# 30%
# [[1]]
# [1] "Sparc" "Mapk3"


lapply(files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  filtered <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC < 0)
  intersect(filtered$X, c(Positive_Controls, Cell_Cycle_Controls$...1, Signaling_Controls$Genes))
})
# 5%
# [[1]]
# [1] "Nrp1"  "Rptor" "Eng"  

# 1%
# [[1]]
# [1] "Nrp1"  "Rptor" "Eng"  

# 10% 
# [[1]]
# [1] "Nrp1" "Eng" 

# 15%
# [[1]]
# [1] "Nrp1" "Eng" 

# 20%
# [[1]]
# [1] "Nrp1" "Eng" 

# 25%
# [[1]]
# [1] "Nrp1" "Eng" 

# 30%
# [[1]]
# [1] "Nrp1" "Eng" 

#### Compare Day 28 to Day 0 ####
##### Wilcox #####
for (i in 1:length(Split_Seurat)){
  
  Wilcox_Markers <- FindMarkers(object = Split_Seurat[[i]], slot = "data", test.use = "wilcox", min.pct = 0.30,
                                ident.1 = "d28", ident.2 = "d0", group.by = "samples")
  assign(paste0("Wilcox", i, ".markers"), Wilcox_Markers) # can save variable in environment with assign
  write.csv(Wilcox_Markers, file = here("git", "blood_endothelial_project", "DE_lists", "Day28_vs_Day0", "No_Latent_Variable", paste0("Wilcox_", Titles[i], "_Markers_no_LV_0.30min.csv")))
}

Wilcox_Markers_All_Subtypes <- FindMarkers(object = MI_so_Blood_Endothelial, slot = "data", test.use = "wilcox", min.pct = 0.20,
                                           ident.1 = "d28", ident.2 = "d0")
write.csv(Wilcox_Markers_All_Subtypes, file = here("git", "blood_endothelial_project", "DE_lists", "Day28_vs_Day0", "No_Latent_Variable", paste0("Wilcox_All_Subtypes_Markers_no_LV_0.20min.csv")))


##### Report the number of differentially expressed Genes #####
files <- list.files(path="git/blood_endothelial_project/DE_lists/Day28_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[13]


lapply(files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  upregulated <- nrow(dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC > 0))
  downregulated <- nrow(dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC < 0))
  data.frame(upregulated, downregulated)
})
# 1%
# [[1]]
# upregulated downregulated
# 1         939          1015

# 5%
# [[1]]
# upregulated downregulated
# 1         816           796


# 10%
# [[1]]
# upregulated downregulated
# 1         717           535

# 15%
# [[1]]
# upregulated downregulated
# 1         646           375

# 20%
# [[1]]
# upregulated downregulated
# 1         558           268

# 25% 
# [[1]]
# upregulated downregulated
# 1         491           189

# 30% 
# [[1]]
# upregulated downregulated
# 1         414           139


lapply(files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  filtered <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC > 0)
  intersect(filtered$X, c(Positive_Controls, Cell_Cycle_Controls$...1, Signaling_Controls$Genes))
})
# [[1]]
# [1] "Klf2"   "Klf4"   "Mapk3"  "Cdkn1a" "Ccnd1"  "Pcna"  

# 5%
# [[1]]
# [1] "Klf2"   "Klf4"   "Mapk3"  "Cdkn1a" "Ccnd1"  "Pcna"  

# 10%
# [[1]]
# [1] "Klf2"   "Klf4"   "Mapk3"  "Cdkn1a" "Ccnd1"  "Pcna"  

# 15%
# [[1]]
# [1] "Klf2"   "Klf4"   "Mapk3"  "Cdkn1a" "Ccnd1"  "Pcna"  

# 20%
# [[1]]
# [1] "Klf2"   "Klf4"   "Mapk3"  "Cdkn1a" "Ccnd1" 

# 25%
# [[1]]
# [1] "Klf2"   "Klf4"   "Mapk3"  "Cdkn1a" "Ccnd1" 

# 30% 
# [[1]]
# [1] "Klf2"   "Klf4"   "Mapk3"  "Cdkn1a" "Ccnd1" 

lapply(files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  filtered <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC < 0)
  intersect(filtered$X, c(Positive_Controls, Cell_Cycle_Controls$...1, Signaling_Controls$Genes))
})
# 1%
# [[1]]
# [1] "Nrp1"  "Nrp2"  "Rptor" "Eng" 

# 5%
# [[1]]
# [1] "Nrp1"  "Nrp2"  "Rptor" "Eng" 

# 10% 
# [[1]]
# [1] "Nrp1" "Nrp2" "Eng" 

# 15%
# [[1]]
# [1] "Nrp1" "Nrp2" "Eng" 

# 20%
# [[1]]
# [1] "Nrp1" "Nrp2" "Eng" 

# 25%
# [[1]]
# [1] "Nrp1" "Nrp2" "Eng" 

# 30%
# [[1]]
# [1] "Nrp1" "Nrp2" "Eng" 

#### Knit to Excel File
##### Day 3 #####
Day3_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day3_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]

# Subset to keep only the file name, and remove the path
Day3_names <- sub("git/blood_endothelial_project/DE_lists/Day3_vs_Day0/No_Latent_Variable/", "", Day3_files)
Day3_names <- sub("Markers_no_LV_0.25min.csv", "DEG", Day3_names)
Day3_names <- sub("Downregulated", "Down", Day3_names)
Day3_names <- sub("Upregulated", "Up", Day3_names)
Day3_names <- sub("Capillary_Arterial", "CapArt", Day3_names)
Day3_names <- sub("Capillary_Venous", "CapVen", Day3_names)

Day_3_Lists <- lapply(Day3_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
})

names(Day_3_Lists) <- Day3_names

write.xlsx(Day_3_Lists, file = here("git",
                                    "blood_endothelial_project",
                                    "DE_lists",
                                    "DEG_Wilcox_0.25_Day3.xlsx"))

##### Day 7 #####
Day7_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day7_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]


# Subset to keep only the file name, and remove the path
Day7_names <- sub("git/blood_endothelial_project/DE_lists/Day7_vs_Day0/No_Latent_Variable/", "", Day7_files)
Day7_names <- sub("Markers_no_LV_0.25min.csv", "DEG", Day7_names)
Day7_names <- sub("Downregulated", "Down", Day7_names)
Day7_names <- sub("Upregulated", "Up", Day7_names)
Day7_names <- sub("Capillary_Arterial", "CapArt", Day7_names)
Day7_names <- sub("Capillary_Venous", "CapVen", Day7_names)

Day_7_Lists <- lapply(Day7_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
})

names(Day_7_Lists) <- Day7_names

write.xlsx(Day_7_Lists, file = here("git",
                                    "blood_endothelial_project",
                                    "DE_lists",
                                    "DEG_Wilcox_0.25_Day7.xlsx"))

##### Day 14 #####
Day14_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day14_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]

# Subset to keep only the file name, and remove the path
Day14_names <- sub("git/blood_endothelial_project/DE_lists/Day14_vs_Day0/No_Latent_Variable/", "", Day14_files)
Day14_names <- sub("Markers_no_LV_0.25min.csv", "DEG", Day14_names)
Day14_names <- sub("Downregulated", "Down", Day14_names)
Day14_names <- sub("Upregulated", "Up", Day14_names)
Day14_names <- sub("Capillary_Arterial", "CapArt", Day14_names)
Day14_names <- sub("Capillary_Venous", "CapVen", Day14_names)

Day_14_Lists <- lapply(Day14_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
})

names(Day_14_Lists) <- Day14_names

write.xlsx(Day_14_Lists, file = here("git",
                                     "blood_endothelial_project",
                                     "DE_lists",
                                     "DEG_Wilcox_0.25_Day14.xlsx"))


##### Day 28 #####
Day28_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day28_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]


# Subset to keep only the file name, and remove the path
Day28_names <- sub("git/blood_endothelial_project/DE_lists/Day28_vs_Day0/No_Latent_Variable/", "", Day28_files)
Day28_names <- sub("Markers_no_LV_0.25min.csv", "DEG", Day28_names)
Day28_names <- sub("Downregulated", "Down", Day28_names)
Day28_names <- sub("Upregulated", "Up", Day28_names)
Day28_names <- sub("Capillary_Arterial", "CapArt", Day28_names)
Day28_names <- sub("Capillary_Venous", "CapVen", Day28_names)

Day_28_Lists <- lapply(Day28_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
})

names(Day_28_Lists) <- Day28_names

write.xlsx(Day_28_Lists, file = here("git",
                                     "blood_endothelial_project",
                                     "DE_lists",
                                     "DEG_Wilcox_0.25_Day28.xlsx"))

#### Assemble table of differentially expressed genes ####
##### Day 3 #####
Day_3_Up <- lapply(Day_3_Lists, function(x) {
  DEGs <- dplyr::filter(x, p_val_adj < 0.05 & avg_log2FC > 0)
  length(DEGs$X)
})

names(Day_3_Up) <- c("All_3_Up", "Angiogenic_3_Up", "Art_3_Up", "CapArt_3_Up", "Cap_3_Up", 
                      "CapVen_3_Up", "Interferon_3_Up", "Venous_3_Up")

Day_3_Down <- lapply(Day_3_Lists, function(x) {
  DEGs <- dplyr::filter(x, p_val_adj < 0.05 & avg_log2FC < 0)
  length(DEGs$X)
})

names(Day_3_Down) <- c("All_3_Down", "Angiogenic_3_Down", "Art_3_Down", "CapArt_3_Down", "Cap_3_Down", 
                        "CapVen_3_Down", "Interferon_3_Down", "Venous_3_Down")

##### Day 7 #####
Day_7_Up <- lapply(Day_7_Lists, function(x) {
  DEGs <- dplyr::filter(x, p_val_adj < 0.05 & avg_log2FC > 0)
  length(DEGs$X)
})

names(Day_7_Up) <- c("All_7_Up", "Angiogenic_7_Up", "Art_7_Up", "CapArt_7_Up", "Cap_7_Up", 
                     "CapVen_7_Up", "Interferon_7_Up", "Venous_7_Up")

Day_7_Down <- lapply(Day_7_Lists, function(x) {
  DEGs <- dplyr::filter(x, p_val_adj < 0.05 & avg_log2FC < 0)
  length(DEGs$X)
})

names(Day_7_Down) <- c("All_7_Down", "Angiogenic_7_Down", "Art_7_Down", "CapArt_7_Down", "Cap_7_Down", 
                       "CapVen_7_Down", "Interferon_7_Down", "Venous_7_Down")

##### Day 14 #####
Day_14_Up <- lapply(Day_14_Lists, function(x) {
  DEGs <- dplyr::filter(x, p_val_adj < 0.05 & avg_log2FC > 0)
  length(DEGs$X)
})

names(Day_14_Up) <- c("All_14_Up", "Angiogenic_14_Up", "Art_14_Up", "CapArt_14_Up", "Cap_14_Up", 
                      "CapVen_14_Up", "Interferon_14_Up", "Venous_14_Up")

Day_14_Down <- lapply(Day_14_Lists, function(x) {
  DEGs <- dplyr::filter(x, p_val_adj < 0.05 & avg_log2FC < 0)
  length(DEGs$X)
})

names(Day_14_Down) <- c("All_14_Down", "Angiogenic_14_Down", "Art_14_Down", "CapArt_14_Down", "Cap_14_Down", 
                        "CapVen_14_Down", "Interferon_14_Down", "Venous_14_Down")

##### Day 28 #####
Day_28_Up <- lapply(Day_28_Lists, function(x) {
  DEGs <- dplyr::filter(x, p_val_adj < 0.05 & avg_log2FC > 0)
  length(DEGs$X)
})

names(Day_28_Up) <- c("All_28_Up", "Angiogenic_28_Up", "Art_28_Up", "CapArt_28_Up", "Cap_28_Up", 
                      "CapVen_28_Up", "Interferon_28_Up", "Venous_28_Up")

Day_28_Down <- lapply(Day_28_Lists, function(x) {
  DEGs <- dplyr::filter(x, p_val_adj < 0.05 & avg_log2FC < 0)
  length(DEGs$X)
})

names(Day_28_Down) <- c("All_28_Down", "Angiogenic_28_Down", "Art_28_Down", "CapArt_28_Down", "Cap_28_Down", 
                      "CapVen_28_Down", "Interferon_28_Down", "Venous_28_Down")

cbind(Day_3_Up, Day_3_Down, Day_7_Up, Day_7_Down, 
      Day_14_Up, Day_14_Down, Day_28_Up, Day_28_Down)
 
# Day_3_Up Day_3_Down Day_7_Up Day_7_Down Day_14_Up Day_14_Down Day_28_Up Day_28_Down
# All_3_Up        76       270        549      61         537       207         491       189        
# Angiogenic_3_Up 15       24         33       16         36        116         16        55         
# Art_3_Up        5        21         0        5          15        14          20        28         
# CapArt_3_Up     52       139        49       20         121       122         144       127        
# Cap_3_Up        54       134        114      24         343       127         267       135        
# CapVen_3_Up     10       13         12       3          42        43          23        45         
# Interferon_3_Up 12       15         9        5          34        38          67        52         
# Venous_3_Up     7        11         3        10         39        52          27        82  
