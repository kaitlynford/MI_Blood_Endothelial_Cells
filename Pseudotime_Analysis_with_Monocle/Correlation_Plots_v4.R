#### Correlation Plots ####
# Katie Ford
# 8  August 2025

#### Summary ####
# Code for Figure 5:
# A) Module score markers for subtypes 
# B) Genes that are significantly differentially expressed at early timepoints
# C) Genes that are significantly differentially expressed at late timepoints.

# Workflow: We will read lists of differentially expressed genes (will filter for significance later),
# assemble correlation values-- 1) correlate maturation pseudotime values of each gene with expression of that gene,
# 2) correlate arteriovenous pseudotime values with expression of that gene-- then we will plot them on a graph
# together and overlay module score subtype markers (A), early DEGs (B), late DEGs (c).

#### Preliminaries ####
##### Set working directory #####
setwd("/data/hps/assoc/private/chavkin_lab/user/kford")

##### Load packages #####
library(here)
library(dplyr)
library(Seurat)
library(ggplot2)
library(SeuratObject)

#### DE Lists ####
# Unique to early/late
Up_Early_All <- read.csv(file = here("git", "blood_endothelial_project", "DE_lists", "Early_Late_DEG_Lists", "EnrichmentLists_Early_All_Up.csv"))
Up_Late_All <- read.csv(file = here("git", "blood_endothelial_project", "DE_lists", "Early_Late_DEG_Lists", "EnrichmentLists_Late_All_Up.csv"))
Down_Early_All <- read.csv(file = here("git", "blood_endothelial_project", "DE_lists", "Early_Late_DEG_Lists", "EnrichmentLists_Early_All_Down.csv"))
Down_Late_All <- read.csv(file = here("git", "blood_endothelial_project", "DE_lists", "Early_Late_DEG_Lists", "EnrichmentLists_Late_All_Down.csv"))

#### Pseudotime Lists ####
##### Genes from our Monocle Analysis #####
###### All subtypes are included in the maturation category ######
Maturation_Pseudotime <- read.csv(file = here("git", "blood_endothelial_project", "DE_lists", "MI_Blood_Endothelial_Integrated_Pseudotime_DGE.csv"))
##### Interferons and angiogenic cells are removed to better understand the arteriovenous continuum #####
Arteriovenous_Specification_Pseudotime <- read.csv(file = here("git", "blood_endothelial_project", "DE_lists", "Arteriovenous_Subset_Pseudotime_DGE.csv"))

##### Read in Seurat Objects with Pseudotime Values #####
Arteriovenous_Seurat <- readRDS("git/blood_endothelial_project/heart_failure_RDS_files/MI_Blood_Endothelial_Integrated_Subset_Seurat_Arteriovenous_Pseudotime.rds")
Pseudotime_Subset <- FetchData(object = Arteriovenous_Seurat, vars = c('monocle_pseudotime_subset'))

Maturation_Seurat <- readRDS("git/blood_endothelial_project/heart_failure_RDS_files/MI_so_Integrated_rm_Lymphatic_with_ModuleScores_Pseudotime.rds")
Pseudotime_Maturation <- FetchData(object = Maturation_Seurat, vars = c('monocle_pseudotime'))

Normalized_Counts_AV <- t(GetAssayData(object = Arteriovenous_Seurat, layer = 'data'))
Normalized_Counts_M <- t(GetAssayData(object = Maturation_Seurat, layer = 'data'))

head(colnames(Normalized_Counts_AV))
# [1] "Xkr4"    "Gm1992"  "Gm19938" "Rp1"     "Sox17"   "Gm37587"

head(rownames(Normalized_Counts_AV))
# [1] "Farbehi_AAACCTGAGCCTCGTG-1" "Farbehi_AAACCTGTCAACACTG-1" "Farbehi_AAACCTGTCACATAGC-1" "Farbehi_AAACGGGAGAACTCGG-1"
# [5] "Farbehi_AAACGGGCAATCAGAA-1" "Farbehi_AAACGGGCACGCATCG-1"

Pseudotime_Arteriovenous <- FetchData(object = Arteriovenous_Seurat, vars = c('monocle_pseudotime_subset'))
head(Pseudotime_Arteriovenous)
#                            monocle_pseudotime_subset
# Farbehi_AAACCTGAGCCTCGTG-1                17.7961175
# Farbehi_AAACCTGTCAACACTG-1                13.6701192
# Farbehi_AAACCTGTCACATAGC-1                 0.3803191
# Farbehi_AAACGGGAGAACTCGG-1                16.4909021
# Farbehi_AAACGGGCAATCAGAA-1                15.5239289
# Farbehi_AAACGGGCACGCATCG-1                12.3218172
dim(Pseudotime_Arteriovenous)
# [1] 8094    1

Pseudotime_Maturation <- FetchData(object = Maturation_Seurat, vars = c('monocle_pseudotime'))
head(Pseudotime_Maturation)
#                            monocle_pseudotime
# Farbehi_AAACCTGAGCCTCGTG-1          12.706172
# Farbehi_AAACCTGTCAACACTG-1           7.741280
# Farbehi_AAACCTGTCACATAGC-1          13.395134
# Farbehi_AAACGGGAGAACTCGG-1          11.988977
# Farbehi_AAACGGGCAATCAGAA-1           8.696877
# Farbehi_AAACGGGCACGCATCG-1          10.555554
dim(Pseudotime_Maturation)
# [1] 11162     1

# The cells are the row names-- verify that they match
identical(row.names(Pseudotime_Arteriovenous), row.names(Normalized_Counts_AV))
# [1] TRUE

# The cells are the row names-- verify that they match
identical(row.names(Pseudotime_Maturation), row.names(Normalized_Counts_M))
# [1] TRUE

# I will subset the dataframe to retain a smaller number of cells to test the code
# Here, I select ~1000 cells and 50 genes to test
Subset_Normalized_Counts_AV <- Normalized_Counts_AV[1:1000, 1:50]
Subset_Normalized_Counts_AV <- as.data.frame(as.matrix(Subset_Normalized_Counts_AV))

Subset_Pseudotime_Arteriovenous <- Pseudotime_Arteriovenous[1:1000, 1]
length(Pseudotime_Arteriovenous[,1])
# [1] 8094    1
Normalized_Counts_AV <- as.data.frame(as.matrix(Normalized_Counts_AV))
Normalized_Counts_M <- as.data.frame(as.matrix(Normalized_Counts_M))

Test <- sapply(Subset_Normalized_Counts_AV, function(x) {
  cor(x, Subset_Pseudotime_Arteriovenous)
})


# We use 'sapply' here to correlate counts for each gene with pseudotime values on a 
# cell-by-cell basis

# "x" input will be normalized counts
# function is to correlate expression with pseudotime
AV_Cor <- sapply(Normalized_Counts_AV, function(x) {
  cor(x, Pseudotime_Arteriovenous[, 1])
})

# if you want to verify values for a given gene, you can run the following code
cor(Normalized_Counts_AV$Xkr4, Pseudotime_Arteriovenous[,1])
# [1] -0.0112891

M_Cor <- sapply(Normalized_Counts_M, function(x) {
  cor(x, Pseudotime_Maturation)
})

# How many genes?
length(AV_Cor)
# [1] 33614

length(M_Cor)
# [1] 33614

Correlations <- merge(AV_Cor, M_Cor, by=0)
colnames(Correlations) <- c("Genes", "Arteriovenous", "Maturation")
# Made sure these values matched
# Removed NA values

dim(Correlations)
# [1] 33614     3

# write.csv(Correlations, here("git", "blood_endothelial_project", "DE_lists", "correlations", "Arteriovenous_and_Maturation_Pearson_Correlations_v2.csv"))
Correlations <- read.csv(here("git", "blood_endothelial_project", "DE_lists", "correlations", "Arteriovenous_and_Maturation_Pearson_Correlations_v2.csv"))
Correlations_v2 <- Correlations[complete.cases(Correlations), ]
dim(Correlations_v2)
# [1] 19932     3

#### Late ####
Late_Upregulated_All <- dplyr::filter(Correlations_v2, Genes %in% Up_Late_All$...1)
Late_Downregulated_All <- dplyr::filter(Correlations_v2, Genes %in% Down_Late_All$...1)

pdf(file = here("git", "blood_endothelial_project", "figures", "042125", "Correlation_Comparisons_DEGs_Late_Only_v4.pdf"), height = 2, width = 2)
ggplot2::ggplot(Correlations_v2, aes(x = Maturation, y = Arteriovenous)) + 
  geom_hline(yintercept= 0, linetype= 2, color = "black", linewidth = 0.25) +
  geom_vline(xintercept = 0, linetype= 2, color = "black", linewidth = 0.25) +
  geom_point(alpha = 0.2, size = 0.2, color = "grey") +
  geom_point(data = Late_Upregulated_All, aes(Maturation, Arteriovenous), size = 0.2, color = "#ff7f50", alpha = 0.2) +
  geom_point(data = Late_Downregulated_All, aes(Maturation, Arteriovenous), size = 0.2, color = "#008080", alpha = 0.2) +
  xlab("Maturation Continuum") +
  ylab("Arteriovenous Continuum") +
  # ggtitle("Differentially Regulated Signaling at Late Timepoints (Occur at Day 14 and/or 28)") +
  theme_light() +
  theme_classic() +
  coord_cartesian(xlim = c(-.32, 0.32), ylim = c(-.5, .5)) +
  theme(axis.text.y = element_text(size = 8, color = "black"), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"))
dev.off()

#### Early ####
Early_Upregulated_All <- dplyr::filter(Correlations_v2, Genes %in% Up_Early_All$...1)
Early_Downregulated_All <- dplyr::filter(Correlations_v2, Genes %in% Down_Early_All$...1)


pdf(file = here("git", "blood_endothelial_project", "figures", "042125", "Correlation_Comparisons_DEGs_Early_Only_v4.pdf"), height = 2, width = 2)
ggplot2::ggplot(Correlations_v2, aes(x = Maturation, y = Arteriovenous)) + 
  geom_hline(yintercept= 0, linetype= 2, color = "black", linewidth = 0.25) +
  geom_vline(xintercept = 0, linetype= 2, color = "black", linewidth = 0.25) +
  geom_point(alpha = 0.2, size = 0.2, color = "grey") +
  geom_point(data = Early_Upregulated_All, aes(Maturation, Arteriovenous), size = 0.2, color = "#ff7f50", alpha = 0.2) +
  geom_point(data = Early_Downregulated_All, aes(Maturation, Arteriovenous), size = 0.2, color = "#008080", alpha = 0.2) +
  xlab("Maturation Continuum") +
  ylab("Arteriovenous Continuum") +
  # ggtitle("Differentially Regulated Signaling at Early Timepoints (Occur at Day 3 or 7)") +
  theme_light() +
  theme_classic() +
  theme(axis.text.y = element_text(size = 8, color = "black"), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black")) +
  coord_cartesian(xlim = c(-.32, 0.32), ylim = c(-.5, .5))
dev.off()

pdf(file = here("git", "blood_endothelial_project", "figures", "042125", "Correlation_Comparisons_v3.pdf"), height = 2, width = 2)
ggplot2::ggplot(Correlations_v2, aes(x = Maturation, y = Arteriovenous)) + 
  geom_hline(yintercept= 0, linetype= 2, color = "black") +
  geom_vline(xintercept = 0, linetype= 2, color = "black") +
  geom_point(alpha = 0.2, size = 0.2, color = "grey") +
  xlab("Maturation Continuum") +
  ylab("Arteriovenous Continuum") +
  theme_light() +
  theme_classic() +
  theme(axis.text.y = element_text(size = 8, color = "black"), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black")) +
  coord_cartesian(xlim = c(-.32, 0.32), ylim = c(-.5, .5))
dev.off()


### Positive Controls #
Heart_Marker_Set_Table <- readxl::read_excel(here("git", "blood_endothelial_project", "annotation_files", "HeartMarkerSetTable.xlsx"), col_names = TRUE)

Arterial_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$artery
CapArt_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$`capillary arterial`
Capillary_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$capillary
CapVen_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$`capillary venous`
Venous_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$`large vein`
Angio_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$angiogenic
Interferon_Heart_Marker_Set_Table <- Heart_Marker_Set_Table$interferon

Arterial_Markers <- dplyr::filter(Correlations_v2, Genes %in% Arterial_Heart_Marker_Set_Table)
CapArt_Markers <- dplyr::filter(Correlations_v2, Genes %in% CapArt_Heart_Marker_Set_Table)
Capillary_Markers <- dplyr::filter(Correlations_v2, Genes %in% Capillary_Heart_Marker_Set_Table)
CapVen_Markers <- dplyr::filter(Correlations_v2, Genes %in% CapVen_Heart_Marker_Set_Table)
Venous_Markers <- dplyr::filter(Correlations_v2, Genes %in% Venous_Heart_Marker_Set_Table)
Angio_Markers <- dplyr::filter(Correlations_v2, Genes %in% Angio_Heart_Marker_Set_Table)
Interferon_Markers <- dplyr::filter(Correlations_v2, Genes %in% Interferon_Heart_Marker_Set_Table)


pdf(file = here("git", "blood_endothelial_project", "figures", "042125", "Correlation_Comparisons_ModuleScore_Markers_v4.pdf"), height = 2, width = 2)
ggplot2::ggplot(Correlations_v2, aes(x = Maturation, y = Arteriovenous)) + 
  geom_hline(yintercept= 0, linetype= 2, color = "black", linewidth = 0.25) +
  geom_vline(xintercept = 0, linetype= 2, color = "black", linewidth = 0.25) +
  geom_point(alpha = 0.2, size = 0.2, color = "grey") +
  geom_point(data = Arterial_Markers, aes(Maturation, Arteriovenous), size = 0.2, color = "#c80000", alpha = 0.2) +
  geom_point(data = CapArt_Markers, aes(Maturation, Arteriovenous), size = 0.2, color = "#c86464", alpha = 0.2) +
  geom_point(data = Capillary_Markers, aes(Maturation, Arteriovenous), size = 0.2, color = "#cc66cc", alpha = 0.2) +
  geom_point(data = CapVen_Markers, aes(Maturation, Arteriovenous), size = 0.2, color = "#6464c8", alpha = 0.2) +
  geom_point(data = Venous_Markers, aes(Maturation, Arteriovenous), size = 0.2, color = "#0000c8", alpha = 0.2) +
  geom_point(data = Angio_Markers, aes(Maturation, Arteriovenous), size = 0.2, color = "#008000", alpha = 0.2) +
  xlab("Maturation Continuum") +
  ylab("Arteriovenous Continuum") +
  theme_light() +
  theme_classic() +
  theme(axis.text.y = element_text(size = 8, color = "black"), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black")) +
  coord_cartesian(xlim = c(-.32, 0.32), ylim = c(-.5, .5))
dev.off()





