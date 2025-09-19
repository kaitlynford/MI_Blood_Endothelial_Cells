#### Monocle3 Analysis Maturation ####
# Katie Ford
# 5 August 2025

#### Summary ####
# Our main goal with incorporating Monocle into our Seurat pipeline is to better
# understand single-cell trajectories. In other words, cells in our myocardial
# infarction dataset may transition from one cell state to another and Monocle will
# help us to better understand this.

# I have been troubleshooting several aspects of Monocle3 analysis.
# I am going to write out all of the steps below to "start over," just to make
# sure I am incorporating all of the necessary steps as my script has gotten quite long.

# Helpful Resources
# I am still very new to using Monocle. The Trapnell lab has a website that 
# details each version. It can be accessed here: https://cole-trapnell-lab.github.io/monocle3/docs/introduction/

# UC Davis Bioinformatics Core incorporates Monocle 3 into a Seurat workflow in a
# tutorial linked here: https://ucdavis-bioinformatics-training.github.io/2021-August-Advanced-Topics-in-Single-Cell-RNA-Seq-Trajectory-and-Velocity/data_analysis/monocle_fixed

# See v4 for anything pertaining to cell cycle changes, moved to "old" folder

#### Preliminaries ####
##### Load Packages #####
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

##### Set color palette #####
label_colors <- c("Arterial", "Capillary_Arterial", "Capillary", "Capillary_Venous", "Venous", "Angiogenic", "Interferon")
# class_colors <- hue_pal()(35)[c(3, 33, 26, 15, 21, 9, 6)]
class_colors <- c("#c80000", "#c86464", "#cc66cc", "#6464c8", "#0000c8", "#008000", "#d4d4d4")
names(class_colors) <- label_colors

#### Read Files #####
# Updated 12/3/24 to include module scores as those were previuosly saved in a text file and needed to be added to the metadata
MI_Blood_Endothelial_Integrated <- readRDS(here("git","blood_endothelial_project", "heart_failure_RDS_files", "MI_so_Integrated_rm_Lymphatic_with_ModuleScores.rds"))


head(MI_Blood_Endothelial_Integrated[[]])
# orig.ident nCount_RNA nFeature_RNA samples percent.mt RNA_snn_res.0.5 seurat_clusters
# Farbehi_AAACCTGAGCCTCGTG-1    Farbehi       1398          937      d0   1.072961               2               9
# Farbehi_AAACCTGTCAACACTG-1    Farbehi       1234          842      d0   1.053485               2               0
# Farbehi_AAACCTGTCACATAGC-1    Farbehi        776          595      d0   1.030928               2               3
# Farbehi_AAACGGGAGAACTCGG-1    Farbehi       2393         1433      d0   2.089427               6               3
# Farbehi_AAACGGGCAATCAGAA-1    Farbehi       2085         1225      d0   1.774580               2               0
# Farbehi_AAACGGGCACGCATCG-1    Farbehi        822          551      d0   4.866180               2               9
# scDblFinder.class scDblFinder.score RNA_snn_res.0.8 nCount_SCT nFeature_SCT
# Farbehi_AAACCTGAGCCTCGTG-1           singlet     0.00032471900               2       1536          937
# Farbehi_AAACCTGTCAACACTG-1           singlet     0.00011647522               1       1486          842
# Farbehi_AAACCTGTCACATAGC-1           singlet     0.00010030781               3       1575          633
# Farbehi_AAACGGGAGAACTCGG-1           singlet     0.00010513471               4       2156         1431
# Farbehi_AAACGGGCAATCAGAA-1           singlet     0.00036235439               1       2013         1225
# Farbehi_AAACGGGCACGCATCG-1           singlet     0.00005924463               3       1605          571
# integrated_snn_res.0.8     SingleR_Labels SingleR_Scores_Angiogenic SingleR_Scores_Arterial
# Farbehi_AAACCTGAGCCTCGTG-1                      9 Capillary_Arterial                 0.5326488               0.6084838
# Farbehi_AAACCTGTCAACACTG-1                      0          Capillary                 0.5190025               0.4739774
# Farbehi_AAACCTGTCACATAGC-1                      3 Capillary_Arterial                 0.4994326               0.5142509
# Farbehi_AAACGGGAGAACTCGG-1                      3 Capillary_Arterial                 0.6195700               0.6363398
# Farbehi_AAACGGGCAATCAGAA-1                      0          Capillary                 0.5981086               0.5789354
# Farbehi_AAACGGGCACGCATCG-1                      9 Capillary_Arterial                 0.4123062               0.5230524
# SingleR_Scores_Capillary SingleR_Scores_Capillary_Arterial SingleR_Scores_Capillary_Venous
# Farbehi_AAACCTGAGCCTCGTG-1                0.6068928                         0.6608536                       0.5125914
# Farbehi_AAACCTGTCAACACTG-1                0.5626968                         0.5536302                       0.4675757
# Farbehi_AAACCTGTCACATAGC-1                0.5399279                         0.5835655                       0.4689589
# Farbehi_AAACGGGAGAACTCGG-1                0.6640005                         0.7063505                       0.5383699
# Farbehi_AAACGGGCAATCAGAA-1                0.6346039                         0.6364149                       0.5382476
# Farbehi_AAACGGGCACGCATCG-1                0.4990272                         0.5677439                       0.4267153
# SingleR_Scores_Interferon SingleR_Scores_Venous SingleR_Scores_Lymphatic         Art1
# Farbehi_AAACCTGAGCCTCGTG-1                 0.6327667             0.3483652                0.2715265 -0.008336513
# Farbehi_AAACCTGTCAACACTG-1                 0.5618373             0.3168706                0.2342437 -0.068817323
# Farbehi_AAACCTGTCACATAGC-1                 0.5618657             0.3887406                0.2691311 -0.040601272
# Farbehi_AAACGGGAGAACTCGG-1                 0.6738648             0.3694336                0.2819593 -0.009115746
# Farbehi_AAACGGGCAATCAGAA-1                 0.6434880             0.3883709                0.2842484 -0.055991808
# Farbehi_AAACGGGCACGCATCG-1                 0.5473893             0.2755943                0.2410873  0.005610290
# CapArt2         Cap3     CapVen4        Ven5        Ang6         Int7
# Farbehi_AAACCTGAGCCTCGTG-1  0.03223076  0.009698622 -0.04229172 -0.08145288 -0.05131976  0.030887013
# Farbehi_AAACCTGTCAACACTG-1  0.02042538  0.026969542 -0.06338476 -0.04683856 -0.04793686 -0.023937929
# Farbehi_AAACCTGTCACATAGC-1 -0.03173772 -0.016278018 -0.02727491 -0.05096499 -0.05918326  0.006723995
# Farbehi_AAACGGGAGAACTCGG-1  0.04941458  0.007462001 -0.07134332 -0.09727013 -0.08171268 -0.073221552
# Farbehi_AAACGGGCAATCAGAA-1 -0.01455917  0.003505409 -0.06911526 -0.06099636 -0.07786830 -0.023267742
# Farbehi_AAACGGGCACGCATCG-1  0.02087672  0.004323516 -0.07889686 -0.04324883 -0.07309891  0.088195674

#### Set up cell_data_set object ####
MI_Blood_Endothelial_Integrated <- as.cell_data_set(MI_Blood_Endothelial_Integrated)

data.class(MI_Blood_Endothelial_Integrated)
# [1] "cell_data_set"

#### Cluster cells ####
MI_Blood_Endothelial_Integrated <- cluster_cells(MI_Blood_Endothelial_Integrated)

##### Cluster cell plots #####
ClusterPlot1 <- plot_cells(MI_Blood_Endothelial_Integrated, color_cells_by = "cluster", show_trajectory_graph = FALSE)
ClusterPlot2 <- plot_cells(MI_Blood_Endothelial_Integrated, color_cells_by = "partition", show_trajectory_graph = FALSE)

pdf(here("git", "blood_endothelial_project", "figures", "101624", "MI_Blood_Endothelial_ClusterPlots_Default.pdf"), height = 5, width = 10)
ClusterPlot1 + ClusterPlot2 + patchwork::plot_layout(ncol= 2)
dev.off()

##### Subset partition 1 ######
MI_Blood_Endothelial_Integrated <- subset(as.Seurat(MI_Blood_Endothelial_Integrated, assay = NULL), monocle3_partitions == 1)
MI_Blood_Endothelial_Integrated <- as.cell_data_set(MI_Blood_Endothelial_Integrated)

#### Trajectory Analysis ####
MI_Blood_Endothelial_Integrated <- learn_graph(MI_Blood_Endothelial_Integrated)

#### Pseudotime UMAP ####
#### Use a helper function to identify the root principal points (e.g. pseudotime 0) ####
get_earliest_principal_node <- function(MI_Blood_Endothelial_Integrated, time_bin="Angiogenic"){
  cell_ids <- which(colData(MI_Blood_Endothelial_Integrated)[, "SingleR_Labels"] == time_bin)
  
  closest_vertex <- MI_Blood_Endothelial_Integrated@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(MI_Blood_Endothelial_Integrated), ])
  
  root_pr_nodes <- igraph::V(principal_graph(MI_Blood_Endothelial_Integrated)[["UMAP"]])$name[as.numeric(names
                                                                                                         (which.max(table(closest_vertex[cell_ids,]))))]
  
  root_pr_nodes
}

MI_Blood_Endothelial_Integrated <- order_cells(MI_Blood_Endothelial_Integrated, root_pr_nodes=get_earliest_principal_node(MI_Blood_Endothelial_Integrated))

pdf(here("git", "blood_endothelial_project", "figures", "101624", "MI_Blood_Endothelial_Pseudotime_Default.pdf"), height = 5, width = 6)
plot_cells(MI_Blood_Endothelial_Integrated,
           color_cells_by = "pseudotime",
           label_cell_groups=FALSE,
           label_leaves=FALSE,
           label_branch_points=FALSE,
           graph_label_size=1.5)
dev.off()




##### Export the graph for visualization with Seurat ####
MI_Blood_Endothelial_Integrated_Seurat <- as.Seurat(MI_Blood_Endothelial_Integrated, assay = NULL)

MI_Blood_Endothelial_Integrated_Seurat <- AddMetaData(
  object = MI_Blood_Endothelial_Integrated_Seurat,
  metadata = MI_Blood_Endothelial_Integrated@principal_graph_aux@listData$UMAP$pseudotime,
  col.name = "monocle_pseudotime"
)

MI_Blood_Endothelial_Integrated_Seurat[[]]

#### Start here for visualization ####
# saveRDS(MI_Blood_Endothelial_Integrated_Seurat, here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_Integrated_rm_Lymphatic_with_ModuleScores_Pseudotime.rds"))
MI_Blood_Endothelial_Integrated_Seurat <- readRDS(here("git", "blood_endothelial_project", "heart_failure_RDS_files", "MI_so_Integrated_rm_Lymphatic_with_ModuleScores_Pseudotime.rds"))

MI_Blood_Endothelial_Integrated_Seurat$samples <- factor(x = MI_Blood_Endothelial_Integrated_Seurat$samples, levels = c("d0", "d1", "d3", "d5", "d7", "d14", "d28"))
MI_Blood_Endothelial_Integrated_Seurat$SingleR_Labels <- factor(x = MI_Blood_Endothelial_Integrated_Seurat$SingleR_Labels, levels = c("Angiogenic", "Venous", "Capillary_Venous", "Capillary", "Capillary_Arterial", "Arterial", "Interferon"))
MI_Blood_Endothelial_Integrated_Seurat <- SetIdent(MI_Blood_Endothelial_Integrated_Seurat, value = "samples")
MI_Blood_Endothelial_Integrated_Seurat_Subset <- subset(MI_Blood_Endothelial_Integrated_Seurat,
                                                        samples == "d0" |
                                                        samples == "d3" |
                                                        samples == "d7" |
                                                        samples == "d14" |
                                                        samples == "d28")



pdf(here("git", "blood_endothelial_project", "figures", "101624", "MI_Blood_Endothelial_Pseudotime_Seurat_Feature_Split_by_Day.pdf"), height = 4, width = 20)
FeaturePlot(MI_Blood_Endothelial_Integrated_Seurat_Subset, "monocle_pseudotime", split.by = "samples")
dev.off()


#### Dot plots-- how does relative expression change across all cells over pseudotime? ####
All_Angiogenic_Plot <- ggplot2::ggplot(MI_Blood_Endothelial_Integrated_Seurat[[]], aes(x = monocle_pseudotime, y = Ang6)) + 
  geom_point(color = "#008000", size = 0.5, alpha = 0.2) +
  geom_smooth(method = "lm", se = FALSE, color = "#000") +
  theme_light() +
  coord_cartesian(xlim = c(0, 20), ylim = c(-0.20, 0.30)) + 
  theme_classic() +
  theme(axis.text.y = element_text(size = 8, color = "black"), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"), plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm")) +
  labs(y = element_blank(), x = element_blank())

All_Ven_Plot <- ggplot2::ggplot(MI_Blood_Endothelial_Integrated_Seurat[[]], aes(x = monocle_pseudotime, y = Ven5)) + 
  geom_point(color = "#0000c8", size = 0.5, alpha = 0.2) +
  geom_smooth(method = "lm", se = FALSE, color = "#000") +
  theme_light() +
  coord_cartesian(xlim = c(0, 20), ylim = c(-0.20, 0.30)) + 
  theme_classic()  +
  theme(axis.text.y = element_blank(), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"), axis.ticks.y = element_blank(), axis.line.y = element_blank(), 
        plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm")) +
  labs(y = element_blank(), x = element_blank())

All_CapVen_Plot <- ggplot2::ggplot(MI_Blood_Endothelial_Integrated_Seurat[[]], aes(x = monocle_pseudotime, y = CapVen4)) + 
  geom_point(color = "#6464c8", size = 0.5, alpha = 0.2) +
  geom_smooth(method = "lm", se = FALSE, color = "#000") +
  theme_light() +
  coord_cartesian(xlim = c(0, 20), ylim = c(-0.20, 0.30)) + 
  theme_classic()  +
  theme(axis.text.y = element_blank(), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"), axis.ticks.y = element_blank(), axis.line.y = element_blank(), 
        plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm")) +
  labs(y = element_blank(), x = element_blank())

All_Cap_Plot <- ggplot2::ggplot(MI_Blood_Endothelial_Integrated_Seurat[[]], aes(x = monocle_pseudotime, y = Cap3)) + 
  geom_point(color = "#cc66cc", size = 0.5, alpha = 0.2) +
  geom_smooth(method = "lm", se = FALSE, color = "#000") +
  theme_light() +
  coord_cartesian(xlim = c(0, 20), ylim = c(-0.20, 0.30)) + 
  theme_classic()  +
  theme(axis.text.y = element_blank(), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"), axis.ticks.y = element_blank(), axis.line.y = element_blank(), 
        plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm")) +
  labs(y = element_blank(), x = element_blank())

All_CapArt_Plot <- ggplot2::ggplot(MI_Blood_Endothelial_Integrated_Seurat[[]], aes(x = monocle_pseudotime, y = CapArt2)) + 
  geom_point(color = "#c86464", size = 0.5, alpha = 0.2) +
  geom_smooth(method = "lm", se = FALSE, color = "#000") +
  theme_light() +
  coord_cartesian(xlim = c(0, 20), ylim = c(-0.20, 0.30)) + 
  theme_classic()  +
  theme(axis.text.y = element_blank(), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"), axis.ticks.y = element_blank(), axis.line.y = element_blank(), 
        plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm")) +
  labs(y = element_blank(), x = element_blank())

All_Art_Plot <- ggplot2::ggplot(MI_Blood_Endothelial_Integrated_Seurat[[]], aes(x = monocle_pseudotime, y = Art1)) + 
  geom_point(color = "#c80000", size = 0.5, alpha = 0.2) +
  geom_smooth(method = "lm", se = FALSE, color = "#000") +
  theme_light() +
  coord_cartesian(xlim = c(0, 20), ylim = c(-0.20, 0.30)) + 
  theme_classic()  +
  theme(axis.text.y = element_blank(), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"), axis.ticks.y = element_blank(), axis.line.y = element_blank(), 
        plot.margin = unit(c(0.1,0.1,0.1,0.1),"cm")) +
  labs(y = element_blank(), x = element_blank())

pdf(here("git", "blood_endothelial_project", "figures", "080525", "Dotplots_for_Monocle_Maturation_v2.pdf"), height = 2, width = 5.5)
grid.draw(cbind(ggplotGrob(All_Angiogenic_Plot),
                ggplotGrob(All_Ven_Plot), 
                ggplotGrob(All_CapVen_Plot),
                ggplotGrob(All_Cap_Plot), 
                ggplotGrob(All_CapArt_Plot), 
                ggplotGrob(All_Art_Plot),
                size = "first"))
dev.off()

#### Box and Whisker Plot of Regular Time vs Pseudotime ####
Pseudo_Vs_Regular_All_Types <- ggplot2::ggplot(MI_Blood_Endothelial_Integrated_Seurat_Subset[[]], aes(x = samples, y = monocle_pseudotime, fill = SingleR_Labels, color = SingleR_Labels)) + 
  geom_boxplot() + 
  scale_color_manual(values = class_colors) +
  scale_fill_manual(values = class_colors) +
  # facet_grid(samples ~ ., scales = "fixed", space = "fixed") + 
  xlab("Days post MI") +
  ylab("Pseudotime") +
  ggtitle("Pseudotime vs Regular Time")  +
  theme_light() +
  theme_classic()

pdf(here("git", "blood_endothelial_project", "figures", "101624", "Pseudotime_vs_Regular_Sample_Collection_Day.pdf"), height = 8, width = 10)
Pseudo_Vs_Regular_All_Types
dev.off()

#### Identify genes that change as a function of pseudotime ####
MI_Blood_Endothelial_Test_Results <- graph_test(MI_Blood_Endothelial_Integrated,
                                     neighbor_graph = "principal_graph",
                                     cores = 8)

# Save as CSV
MI_Blood_Endothelial_Significant_Test_Results <- dplyr::filter(MI_Blood_Endothelial_Test_Results, q_value < 0.05)
dim(MI_Blood_Endothelial_Significant_Test_Results)
# [1] 5204    5

# write.csv(MI_Blood_Endothelial_Significant_Test_Results, file = here("git", "blood_endothelial_project", "DE_lists", "MI_Blood_Endothelial_Integrated_Pseudotime_DGE.csv"))
# write.csv(MI_Blood_Endothelial_Test_Results, file = here("git", "blood_endothelial_project", "DE_lists", "MI_Blood_Endothelial_Integrated_Pseudotime.csv"))
DEG_Ids <- rownames(subset(MI_Blood_Endothelial_Test_Results[order(MI_Blood_Endothelial_Test_Results$morans_I, decreasing = TRUE),], q_value < 0.05))

dim(MI_Blood_Endothelial_Significant_Test_Results)

#### Plot pseudotime x expression graphs ####
# Subset to exclude Interferon for now
MI_Blood_Endothelial_Integrated_Seurat <- subset(MI_Blood_Endothelial_Integrated_Seurat, SingleR_Labels == "Angiogenic" |
                                                   SingleR_Labels == "Venous" |
                                                   SingleR_Labels == "Capillary_Venous" |
                                                   SingleR_Labels == "Capillary" |
                                                   SingleR_Labels == "Capillary_Arterial" |
                                                   SingleR_Labels == "Arterial")

# Lump Cap Ven and Ven together and Cap Art and Art Together
MI_Blood_Endothelial_Integrated_Seurat[[]] <- MI_Blood_Endothelial_Integrated_Seurat[[]] %>% mutate(Plotting_Labels = case_when(SingleR_Labels == "Angiogenic" ~ "Angiogenic",
                                                                                  SingleR_Labels == "Venous" ~ "Venous",
                                                                                  SingleR_Labels == "Capillary_Venous" ~ "Venous",
                                                                                  SingleR_Labels == "Capillary" ~ "Capillary",
                                                                                  SingleR_Labels == "Capillary_Arterial" ~ "Arterial",
                                                                                  SingleR_Labels == "Arterial" ~ "Arterial",
                                                                                  SingleR_Labels == "Interferon" ~ "Interferon"))




head(MI_Blood_Endothelial_Integrated_Seurat[[]])
#                            orig.ident nCount_RNA nFeature_RNA samples percent.mt
# Farbehi_AAAGATGAGACAATAC-1    Farbehi       1781         1104      d0  3.8742280
# Farbehi_AAAGATGTCTACGAGT-1    Farbehi       2648         1423      d0  3.7764350
# Farbehi_AAAGCAAGTTATCGGT-1    Farbehi        729          599      d0  2.8806584
# Farbehi_AAAGCAATCAGTTAGC-1    Farbehi       1114          797      d0  1.6157989
# Farbehi_AAAGTAGGTACGCACC-1    Farbehi       2616         1475      d0  3.4021407
# Farbehi_AAATGCCCATACAGCT-1    Farbehi       1572         1010      d0  0.9541985
# RNA_snn_res.0.5 seurat_clusters scDblFinder.class
# Farbehi_AAAGATGAGACAATAC-1               3               1           singlet
# Farbehi_AAAGATGTCTACGAGT-1               3               1           singlet
# Farbehi_AAAGCAAGTTATCGGT-1               2               1           singlet
# Farbehi_AAAGCAATCAGTTAGC-1               2               3           singlet
# Farbehi_AAAGTAGGTACGCACC-1               3               0           singlet
# Farbehi_AAATGCCCATACAGCT-1               2               3           singlet
# scDblFinder.score RNA_snn_res.0.8 nCount_SCT nFeature_SCT
# Farbehi_AAAGATGAGACAATAC-1      1.181813e-04               1       1783         1103
# Farbehi_AAAGATGTCTACGAGT-1      3.295156e-04               1       2235         1415
# Farbehi_AAAGCAAGTTATCGGT-1      5.924463e-05               3       1518          676
# Farbehi_AAAGCAATCAGTTAGC-1      2.161682e-04               3       1432          799
# Farbehi_AAAGTAGGTACGCACC-1      8.447128e-03               1       2237         1465
# Farbehi_AAATGCCCATACAGCT-1      1.008691e-04               2       1635         1007
# integrated_snn_res.0.8     SingleR_Labels
# Farbehi_AAAGATGAGACAATAC-1                      1         Angiogenic
# Farbehi_AAAGATGTCTACGAGT-1                      1         Angiogenic
# Farbehi_AAAGCAAGTTATCGGT-1                      1          Capillary
# Farbehi_AAAGCAATCAGTTAGC-1                      3 Capillary_Arterial
# Farbehi_AAAGTAGGTACGCACC-1                      0          Capillary
# Farbehi_AAATGCCCATACAGCT-1                      3 Capillary_Arterial
# SingleR_Scores_Angiogenic SingleR_Scores_Arterial
# Farbehi_AAAGATGAGACAATAC-1                 0.6022873               0.4527541
# Farbehi_AAAGATGTCTACGAGT-1                 0.6330445               0.4844553
# Farbehi_AAAGCAAGTTATCGGT-1                 0.3349365               0.3463520
# Farbehi_AAAGCAATCAGTTAGC-1                 0.5043294               0.5629676
# Farbehi_AAAGTAGGTACGCACC-1                 0.5928477               0.5745552
# Farbehi_AAATGCCCATACAGCT-1                 0.5119893               0.6140189
# SingleR_Scores_Capillary SingleR_Scores_Capillary_Arterial
# Farbehi_AAAGATGAGACAATAC-1                0.5428290                         0.5188888
# Farbehi_AAAGATGTCTACGAGT-1                0.5860275                         0.5460065
# Farbehi_AAAGCAAGTTATCGGT-1                0.3748407                         0.3763052
# Farbehi_AAAGCAATCAGTTAGC-1                0.5988362                         0.6126341
# Farbehi_AAAGTAGGTACGCACC-1                0.6836861                         0.6655532
# Farbehi_AAATGCCCATACAGCT-1                0.6228444                         0.6576167
# SingleR_Scores_Capillary_Venous SingleR_Scores_Interferon
# Farbehi_AAAGATGAGACAATAC-1                       0.4600563                 0.5276575
# Farbehi_AAAGATGTCTACGAGT-1                       0.5070938                 0.5706286
# Farbehi_AAAGCAAGTTATCGGT-1                       0.3246646                 0.3764496
# Farbehi_AAAGCAATCAGTTAGC-1                       0.5143322                 0.6043723
# Farbehi_AAAGTAGGTACGCACC-1                       0.5752512                 0.6979762
# Farbehi_AAATGCCCATACAGCT-1                       0.5197104                 0.6387306
# SingleR_Scores_Venous SingleR_Scores_Lymphatic ident Size_Factor
# Farbehi_AAAGATGAGACAATAC-1             0.3562967                0.3312864     4        1781
# Farbehi_AAAGATGTCTACGAGT-1             0.3668041                0.2967984     4        2648
# Farbehi_AAAGCAAGTTATCGGT-1             0.2537018                0.1369883     1         729
# Farbehi_AAAGCAATCAGTTAGC-1             0.3852542                0.3264618     1        1114
# Farbehi_AAAGTAGGTACGCACC-1             0.3737133                0.2637173     1        2616
# Farbehi_AAATGCCCATACAGCT-1             0.3508632                0.2312661     1        1572
# monocle3_clusters monocle3_partitions monocle_pseudotime
# Farbehi_AAAGATGAGACAATAC-1                 4                   1           1.416891
# Farbehi_AAAGATGTCTACGAGT-1                 4                   1           2.229215
# Farbehi_AAAGCAAGTTATCGGT-1                 1                   1           5.214283
# Farbehi_AAAGCAATCAGTTAGC-1                 1                   1           9.844897
# Farbehi_AAAGTAGGTACGCACC-1                 1                   1           7.394182
# Farbehi_AAATGCCCATACAGCT-1                 1                   1          14.253787
# Plotting_Labels
# Farbehi_AAAGATGAGACAATAC-1      Angiogenic
# Farbehi_AAAGATGTCTACGAGT-1      Angiogenic
# Farbehi_AAAGCAAGTTATCGGT-1       Capillary
# Farbehi_AAAGCAATCAGTTAGC-1        Arterial
# Farbehi_AAAGTAGGTACGCACC-1       Capillary
# Farbehi_AAATGCCCATACAGCT-1        Arterial

label_colors <- c("Arterial", "Capillary", "Venous", "Angiogenic")
class_colors <- hue_pal()(35)[c(3, 26, 21, 9)]
names(class_colors) <- label_colors

MI_Blood_Endothelial_Integrated_Seurat$Plotting_Labels <- factor(x = MI_Blood_Endothelial_Integrated_Seurat$Plotting_Labels, levels = c("Angiogenic", "Venous", "Capillary",  "Arterial"))

MI_Blood_Endothelial_Integrated_Seurat_Subset_2 <- subset(MI_Blood_Endothelial_Integrated_Seurat,
                                                        samples == "d0" |
                                                          samples == "d3" |
                                                          samples == "d7" |
                                                          samples == "d14" |
                                                          samples == "d28")

#### Box and Whisker Plot of Regular Time vs Pseudotime (Condensed) ####
Pseudo_Vs_Regular_Subset <- ggplot2::ggplot(MI_Blood_Endothelial_Integrated_Seurat_Subset_2[[]], aes(x = samples, y = monocle_pseudotime, fill = Plotting_Labels, color = Plotting_Labels)) + 
  geom_boxplot() + 
  scale_color_manual(values = class_colors) +
  scale_fill_manual(values = class_colors) +
  # facet_grid(samples ~ ., scales = "fixed", space = "fixed") + 
  xlab("Days post MI") +
  ylab("Pseudotime") +
  ggtitle("Pseudotime vs Regular Time")  +
  theme_light() +
  theme_classic()

pdf(here("git", "blood_endothelial_project", "figures", "101624", "Pseudotime_vs_Regular_Sample_Collection_Day_Condensed.pdf"), height = 8, width = 10)
Pseudo_Vs_Regular_Subset
dev.off()

