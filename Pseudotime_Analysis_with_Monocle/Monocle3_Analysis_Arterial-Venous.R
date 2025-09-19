#### Monocle Analysis on Arteriovenous Continuum ####
## Katie Ford
## 5 February 2025

## Summary: To better understand the arteriovenous continuum, I am going to 
## remove angiogenic and interferon populations from my Seurat object
## before proceeding with the pseudotime analysis.

#### Preliminaries ####
##### Set working directory #####
setwd("/data/hps/assoc/private/chavkin_lab/user/kford")

##### Load packages #####
library(Seurat)
library(SeuratWrappers)
library(monocle3)
library(readxl)
library(here)
library(tidyverse)
library(SummarizedExperiment)
library(reshape2)
library(readxl)
library(RColorBrewer)
library(scales)
library(Rmisc)
library(gplots)
library(ComplexHeatmap)
library(zoo)
library(ggplot2)
library(grid)

#### Establish color palette ####
label_colors <- c("Arterial", "Capillary_Arterial", "Capillary", "Capillary_Venous", "Venous", "Angiogenic", "Interferon")
# class_colors <- hue_pal()(35)[c(3, 33, 26, 15, 21, 9, 6)]
class_colors <- c("#c80000", "#c86464", "#cc66cc", "#6464c8", "#0000c8", "#008000", "#d4d4d4")
names(class_colors) <- label_colors

label_source_colors <- c("Farbehi", "Forte", "Tombor")
source_colors <- hue_pal()(25)[c(7, 11, 16)]
names(source_colors) <- label_source_colors

##### Load Files #####
# Here package has not been working... will need to load some code without it
MI_Blood_Endothelial_Integrated <- readRDS(here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_Integrated_rm_Lymphatic_with_ModuleScores.rds"))
MI_Blood_Endothelial_Integrated <- readRDS("git/blood_endothelial_project/heart_failure_RDS_files/MI_so_Integrated_rm_Lymphatic_with_ModuleScores.rds")

# An object of class Seurat 
# 52982 features across 11239 samples within 3 assays 
# Active assay: RNA (33614 features, 2000 variable features)
# 3 layers present: scale.data, data, counts
# 2 other assays present: SCT, integrated
# 2 dimensional reductions calculated: pca, umap

#### Set up cell_data_set object ####
MI_Blood_Endothelial_Integrated <- as.cell_data_set(MI_Blood_Endothelial_Integrated)

# Verify data class
data.class(MI_Blood_Endothelial_Integrated)
# [1] "cell_data_set"

#### Cluster cells ####
MI_Blood_Endothelial_Integrated <- cluster_cells(MI_Blood_Endothelial_Integrated, resolution = 1e-4)

##### Cluster cell plots #####
ClusterPlot1 <- plot_cells(MI_Blood_Endothelial_Integrated, color_cells_by = "cluster", show_trajectory_graph = FALSE, group_label_size = 6) + scale_color_manual(values = c("grey", "grey", "grey", "blue", "grey", "blue", "grey", "grey"))
ClusterPlot2 <- plot_cells(MI_Blood_Endothelial_Integrated, color_cells_by = "partition", show_trajectory_graph = FALSE, group_label_size = 6)
ClusterPlot1 + ClusterPlot2 + patchwork::plot_layout(ncol = 2)

##### Remove clusters with high angiogenic percentages #####
# Convert to a Seurat object
MI_Blood_Endothelial_Integrated_SO <- as.Seurat(MI_Blood_Endothelial_Integrated, assay = NULL)
SingleR_Labels_Cluster_Table <- table(MI_Blood_Endothelial_Integrated_SO$SingleR_Labels, MI_Blood_Endothelial_Integrated_SO$monocle3_clusters)
Cluster_Total <- table(MI_Blood_Endothelial_Integrated_SO$monocle3_clusters)

Cluster_Table <- rbind(SingleR_Labels_Cluster_Table, Cluster_Total)
Angiogenic_Percentages <- Cluster_Table[1, ]/Cluster_Table[8, ]
# 1           2           3           4           5           6           7 
# 0.037897649 0.005304102 0.023021583 0.431148527 0.000000000 0.478134111 0.000000000 
# 8 
# 0.000000000 

Interferon_Percentages <- Cluster_Table[7, ]/Cluster_Table[8, ]
# 1           2           3           4           5           6           7 
# 0.133886584 0.077793494 0.075299760 0.060733614 0.001592357 0.090379009 0.204545455 
# 8 
# 0.000000000 

# Remove clusters with an angiogenic or interferon percentage > 30%
# There are no interferons > 40% so we will not remove it
Angiogenic_Percentages > 0.4
# 1     2     3     4     5     6     7     8 
# FALSE FALSE FALSE  TRUE FALSE  TRUE FALSE FALSE 

# Clusters 4, 6
MI_Blood_Endothelial_Integrated_SO_Subset <- subset(MI_Blood_Endothelial_Integrated_SO, monocle3_partitions == 1)
MI_Blood_Endothelial_Integrated_SO_Subset <- subset(MI_Blood_Endothelial_Integrated_SO_Subset, 
                                                    monocle3_clusters == 1 | monocle3_clusters == 2 |
                                                      monocle3_clusters == 3 | monocle3_clusters == 5 |
                                                      monocle3_clusters == 7 | monocle3_clusters == 8)

MI_Blood_Endothelial_Integrated_SO_Subset <- subset(MI_Blood_Endothelial_Integrated_SO_Subset, 
                                                    SingleR_Labels == "Venous" | SingleR_Labels == "Capillary_Venous" | SingleR_Labels == "Capillary"
                                                    | SingleR_Labels == "Capillary_Arterial" | SingleR_Labels == "Arterial")
                                                      
# An object of class Seurat 
# 33614 features across 8094 samples within 1 assay 
# Active assay: RNA (33614 features, 0 variable features)
# 2 layers present: counts, data
# 1 dimensional reduction calculated: UMAP

table(MI_Blood_Endothelial_Integrated_SO_Subset$monocle3_clusters)
# 1    2    3    4    5    6    7    8 
# 2994 2593 1880    0  627    0    0    0
MI_Blood_Endothelial_Integrated_Subset <- as.cell_data_set(MI_Blood_Endothelial_Integrated_SO_Subset)

#### Trajectory Analysis ####
MI_Blood_Endothelial_Integrated_Subset <- learn_graph(MI_Blood_Endothelial_Integrated_Subset)

get_earliest_principal_node <- function(MI_Blood_Endothelial_Integrated_Subset, time_bin="Venous"){
  cell_ids <- which(colData(MI_Blood_Endothelial_Integrated_Subset)[, "SingleR_Labels"] == time_bin)
  
  closest_vertex <- MI_Blood_Endothelial_Integrated_Subset@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(MI_Blood_Endothelial_Integrated_Subset), ])
  
  root_pr_nodes <- igraph::V(principal_graph(MI_Blood_Endothelial_Integrated_Subset)[["UMAP"]])$name[as.numeric(names
                                                                                                         (which.max(table(closest_vertex[cell_ids,]))))]
  
  root_pr_nodes
}

MI_Blood_Endothelial_Integrated_Subset <- order_cells(MI_Blood_Endothelial_Integrated_Subset, root_pr_nodes=get_earliest_principal_node(MI_Blood_Endothelial_Integrated_Subset))

pdf(here("git", "blood_endothelial_project", "figures", "021025", "Arteriovenous_Continuum", "1e-4_v2", "MI_Blood_Endothelial_Pseudotime_Arteriovenous_1e-4_v2.pdf"), height = 5, width = 6)
plot_cells(MI_Blood_Endothelial_Integrated_Subset,
           color_cells_by = "pseudotime",
           label_cell_groups=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           graph_label_size=1.5)
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "021025", "Arteriovenous_Continuum", "1e-4_v2", "MI_Blood_Endothelial_Pseudotime_Arteriovenous_1e-4_v2_By_Subtype_Updated_Colors.pdf"), height = 5, width = 6.5)
plot_cells(MI_Blood_Endothelial_Integrated_Subset,
           color_cells_by = "SingleR_Labels",
           label_cell_groups=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           graph_label_size=1.5) + scale_color_manual(values = class_colors)
dev.off()

MI_Blood_Endothelial_Integrated_Subset_Seurat <- as.Seurat(MI_Blood_Endothelial_Integrated_Subset, assay = NULL)

MI_Blood_Endothelial_Integrated_Subset_Seurat <- AddMetaData(
  object = MI_Blood_Endothelial_Integrated_Subset_Seurat,
  metadata = MI_Blood_Endothelial_Integrated_Subset@principal_graph_aux@listData$UMAP$pseudotime,
  col.name = "monocle_pseudotime_subset"
)

write.csv(MI_Blood_Endothelial_Integrated_Subset_Seurat[[]], file = "git/blood_endothelial_project/DE_lists/MI_Blood_Endothelial_Integrated_Arteriovenous_Continuum_Pseudotime_Metadata.csv")
# I realized I never saved the Seurat object with all cells, doing that now (8/5/25)
saveRDS(MI_Blood_Endothelial_Integrated_Subset_Seurat, "git/blood_endothelial_project/heart_failure_RDS_files/MI_Blood_Endothelial_Integrated_Subset_Seurat_Arteriovenous_Pseudotime.rds")
MI_Blood_Endothelial_Integrated_Subset_Seurat <- readRDS("git/blood_endothelial_project/heart_failure_RDS_files/MI_Blood_Endothelial_Integrated_Subset_Seurat_Arteriovenous_Pseudotime.rds")

MI_Blood_Endothelial_Integrated_Subset_Seurat$samples <- factor(x = MI_Blood_Endothelial_Integrated_Subset_Seurat$samples, levels = c("d0", "d1", "d3", "d5", "d7", "d14", "d28"))
MI_Blood_Endothelial_Integrated_Subset_Seurat$SingleR_Labels <- factor(x = MI_Blood_Endothelial_Integrated_Subset_Seurat$SingleR_Labels, levels = c("Venous", "Capillary_Venous", "Capillary", "Capillary_Arterial", "Arterial"))
MI_Blood_Endothelial_Integrated_Subset_Seurat <- SetIdent(MI_Blood_Endothelial_Integrated_Subset_Seurat, value = "samples")
MI_Blood_Endothelial_Integrated_Subset_Seurat_Limit_Days <- subset(MI_Blood_Endothelial_Integrated_Subset_Seurat,
                                                        samples == "d0" |
                                                          samples == "d3" |
                                                          samples == "d7" |
                                                          samples == "d14" |
                                                          samples == "d28")

pdf(here("git", "blood_endothelial_project", "figures", "021025", "Arteriovenous_Continuum", "1e-4_v2", "MI_Blood_Endothelial_Pseudotime_Arteriovenous_1e-4_v2_Feature_by_Day.pdf"), height = 3, width = 10)
FeaturePlot(MI_Blood_Endothelial_Integrated_Subset_Seurat_Limit_Days, "monocle_pseudotime_subset", split.by = "samples")
dev.off()

saveRDS(MI_Blood_Endothelial_Integrated_Subset_Seurat_Limit_Days, "git/blood_endothelial_project/heart_failure_RDS_files/Arteriovenous_Pseudotime_so.rds")
MI_Blood_Endothelial_Integrated_Subset_Seurat_Limit_Days <- readRDS("git/blood_endothelial_project/heart_failure_RDS_files/Arteriovenous_Pseudotime_so.rds")


#### Dot plots-- how does relative expression change across all cells over pseudotime? ####
All_Ven_Plot <- ggplot2::ggplot(MI_Blood_Endothelial_Integrated_Subset_Seurat[[]], aes(x = monocle_pseudotime_subset, y = Ven5)) + 
  geom_point(color = "#0000c8", size = 0.5, alpha = 0.2) +
  geom_smooth(method = "lm", se = FALSE, color = "#000") +
  theme_light() +
  coord_cartesian(xlim = c(0, 25), ylim = c(-0.20, 0.30)) + 
  theme_classic() +
  theme(axis.text.y = element_text(size = 8, color = "black"), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"), plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm")) +
  labs(y = element_blank(), x = element_blank())

All_CapVen_Plot <- ggplot2::ggplot(MI_Blood_Endothelial_Integrated_Subset_Seurat[[]], aes(x = monocle_pseudotime_subset, y = CapVen4)) + 
  geom_point(color = "#6464c8", size = 0.5, alpha = 0.2) +
  geom_smooth(method = "lm", se = FALSE, color = "#000") +
  theme_light() +
  coord_cartesian(xlim = c(0, 25), ylim = c(-0.20, 0.30)) + 
  theme_classic() +
  theme(axis.text.y = element_blank(), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"), axis.ticks.y = element_blank(), axis.line.y = element_blank(), 
        plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm")) +
  labs(y = element_blank(), x = element_blank())

All_Cap_Plot <- ggplot2::ggplot(MI_Blood_Endothelial_Integrated_Subset_Seurat[[]], aes(x = monocle_pseudotime_subset, y = Cap3)) + 
  geom_point(color = "#cc66cc", size = 0.5, alpha = 0.2) +
  geom_smooth(method = "lm", se = FALSE, color = "#000") +
  theme_light() +
  coord_cartesian(xlim = c(0, 25), ylim = c(-0.20, 0.30)) + 
  theme_classic() +
  theme(axis.text.y = element_blank(), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"), axis.ticks.y = element_blank(), axis.line.y = element_blank(), 
        plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm")) +
  labs(y = element_blank(), x = element_blank())

All_CapArt_Plot <- ggplot2::ggplot(MI_Blood_Endothelial_Integrated_Subset_Seurat[[]], aes(x = monocle_pseudotime_subset, y = CapArt2)) + 
  geom_point(color = "#c86464", size = 0.5, alpha = 0.2) +
  geom_smooth(method = "lm", se = FALSE, color = "#000") +
  theme_light() +
  coord_cartesian(xlim = c(0, 25), ylim = c(-0.20, 0.30)) + 
  theme_classic() +
  theme(axis.text.y = element_blank(), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"), axis.ticks.y = element_blank(), axis.line.y = element_blank(), 
        plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm")) +
  labs(y = element_blank(), x = element_blank())

All_Art_Plot <- ggplot2::ggplot(MI_Blood_Endothelial_Integrated_Subset_Seurat[[]], aes(x = monocle_pseudotime_subset, y = Art1)) + 
  geom_point(color = "#c80000", size = 0.5, alpha = 0.2) +
  geom_smooth(method = "lm", se = FALSE, color = "#000") +
  theme_light() +
  coord_cartesian(xlim = c(0, 25), ylim = c(-0.20, 0.30)) + 
  theme_classic() +
  theme(axis.text.y = element_blank(), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"), axis.ticks.y = element_blank(), axis.line.y = element_blank(), 
        plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm")) +
  labs(y = element_blank(), x = element_blank())

pdf(here("git", "blood_endothelial_project", "figures", "080525", "Dotplots_for_Monocle_Arteriovenous_v2.pdf"), height = 2, width = 5.5)
grid.draw(cbind(ggplotGrob(All_Ven_Plot), 
                ggplotGrob(All_CapVen_Plot),
                ggplotGrob(All_Cap_Plot), 
                ggplotGrob(All_CapArt_Plot), 
                ggplotGrob(All_Art_Plot),
                size = "first"))
dev.off()

#### Identify genes that change as a function of pseudotime ####
# Set seed is specified in the graph test functionat default
MI_Blood_Endothelial_Test_Results <- graph_test(MI_Blood_Endothelial_Integrated_Subset,
                                                neighbor_graph = "principal_graph",
                                                cores = 8)

head(MI_Blood_Endothelial_Test_Results)
#         status      p_value morans_test_statistic      morans_I      q_value
# Xkr4        OK 0.6656808463           -0.42801760 -0.0013934194 0.7705654882
# Gm1992      OK 0.5269166374           -0.06752128 -0.0002501913 0.7549724120
# Gm19938     OK          NaN                   NaN -0.0001240086          NaN
# Rp1         OK 0.5342171084           -0.08587500 -0.0002886522 0.7549724120
# Sox17       OK 0.0000000000           47.62087897  0.1546689283 0.0000000000
# Gm37587     OK 0.0000830081            3.76580068  0.0119738891 0.0005818881

MI_Blood_Endothelial_Test_Results_DE <- dplyr::filter(MI_Blood_Endothelial_Test_Results, p_value < 0.05)

dim(MI_Blood_Endothelial_Test_Results_DE)
# [1] 5151    5

write.csv(MI_Blood_Endothelial_Test_Results, "git/blood_endothelial_project/DE_lists/Arteriovenous_Subset_Pseudotime_Full.csv")
write.csv(MI_Blood_Endothelial_Test_Results_DE, here("git", "blood_endothelial_project", "DE_lists", "Arteriovenous_Subset_Pseudotime_DGE.csv"))

