#### Volcano Plots of DE Lists ####
# Katie Ford
# November 6, 2024

##### Preliminaries #####

###### Establish the working directory ######
setwd("/data/hps/assoc/private/chavkin_lab/user/kford")

#### Load Packages ####
library(clusterProfiler)
library(ggplot2)
library(dplyr)
library(org.Mm.eg.db)

#### Read Lists ####
Day3_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day3_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]
Day7_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day7_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]
Day14_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day14_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]
Day28_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day28_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]

#### Adjust Naming Convention ####
Day3_names <- sub("git/blood_endothelial_project/DE_lists/Day3_vs_Day0/No_Latent_Variable/", "", Day3_files)
Day3_names <- sub(".csv", "_Day3", Day3_names)

# Obtain just the list of gene names ("X")
DE_Lists_Day_3 <- lapply(Day3_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
})

# Replace the names of the lists with the names of the files
names(DE_Lists_Day_3) <- Day3_names


# Subset to keep only the file name, and remove the path
Day7_names <- sub("git/blood_endothelial_project/DE_lists/Day7_vs_Day0/No_Latent_Variable/", "", Day7_files)
Day7_names <- sub(".csv", "_Day7", Day7_names)

# Obtain just the list of gene names ("X")
DE_Lists_Day_7 <- lapply(Day7_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
})

# Replace the names of the lists with the names of the files
names(DE_Lists_Day_7) <- Day7_names


# Subset to keep only the file name, and remove the path
Day14_names <- sub("git/blood_endothelial_project/DE_lists/Day14_vs_Day0/No_Latent_Variable/", "", Day14_files)
Day14_names <- sub(".csv", "_Day14", Day14_names)

# Obtain just the list of gene names ("X")
DE_Lists_Day_14 <- lapply(Day14_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
})

# Replace the names of the lists with the names of the files
names(DE_Lists_Day_14) <- Day14_names

#### Day 28 vs Day 0 ####
# Subset to keep only the file name, and remove the path
Day28_names <- sub("git/blood_endothelial_project/DE_lists/Day28_vs_Day0/No_Latent_Variable/", "", Day28_files)
Day28_names <- sub(".csv", "_Day28", Day28_names)

# Obtain just the list of gene names ("X")
DE_Lists_Day_28 <- lapply(Day28_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
})

# Replace the names of the lists with the names of the files
names(DE_Lists_Day_28) <- Day28_names


#### Establish colors ####
Day3_Colors <- lapply(DE_Lists_Day_3, function(x) {
  ifelse(x$avg_log2FC < 0 & x$p_val_adj < 0.05, "#008080",
  ifelse(x$avg_log2FC > 0 & x$p_val_adj < 0.05, "#ff7f50",
  "#63666A"))
})

Day3_Names <- lapply(DE_Lists_Day_3, function(x) {
  ifelse(x$avg_log2FC < 0 & x$p_val_adj < 0.05, "Downregulated",
         ifelse(x$avg_log2FC > 0 & x$p_val_adj < 0.05, "Upregulated",
                "Not Significant"))
})

Day7_Colors <- lapply(DE_Lists_Day_7, function(x) {
  ifelse(x$avg_log2FC < 0 & x$p_val_adj < 0.05, "#008080",
         ifelse(x$avg_log2FC > 0 & x$p_val_adj < 0.05, "#ff7f50",
                "#63666A"))
})

Day7_Names <- lapply(DE_Lists_Day_7, function(x) {
  ifelse(x$avg_log2FC < 0 & x$p_val_adj < 0.05, "Downregulated",
         ifelse(x$avg_log2FC > 0 & x$p_val_adj < 0.05, "Upregulated",
                "Not Significant"))
})

Day14_Colors <- lapply(DE_Lists_Day_14, function(x) {
  ifelse(x$avg_log2FC < 0 & x$p_val_adj < 0.05, "#008080",
         ifelse(x$avg_log2FC > 0 & x$p_val_adj < 0.05, "#ff7f50",
                "#63666A"))
})

Day14_Names <- lapply(DE_Lists_Day_14, function(x) {
  ifelse(x$avg_log2FC < 0 & x$p_val_adj < 0.05, "Downregulated",
         ifelse(x$avg_log2FC > 0 & x$p_val_adj < 0.05, "Upregulated",
                "Not Significant"))
})

Day28_Colors <- lapply(DE_Lists_Day_28, function(x) {
  ifelse(x$avg_log2FC < 0 & x$p_val_adj < 0.05, "#008080",
         ifelse(x$avg_log2FC > 0 & x$p_val_adj < 0.05, "#ff7f50",
                "#63666A"))
})

Day28_Names <- lapply(DE_Lists_Day_28, function(x) {
  ifelse(x$avg_log2FC < 0 & x$p_val_adj < 0.05, "Downregulated",
         ifelse(x$avg_log2FC > 0 & x$p_val_adj < 0.05, "Upregulated",
                "Not Significant"))
})

names(Day3_Colors$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day3) <- Day3_Names$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day3
names(Day3_Colors$Wilcox_Angiogenic_Markers_no_LV_0.25min_Day3) <- Day3_Names$Wilcox_Angiogenic_Markers_no_LV_0.25min_Day3
names(Day3_Colors$Wilcox_Arterial_Markers_no_LV_0.25min_Day3) <- Day3_Names$Wilcox_Arterial_Markers_no_LV_0.25min_Day3
names(Day3_Colors$Wilcox_Capillary_Arterial_Markers_no_LV_0.25min_Day3) <- Day3_Names$Wilcox_Capillary_Arterial_Markers_no_LV_0.25min_Day3
names(Day3_Colors$Wilcox_Capillary_Markers_no_LV_0.25min_Day3) <- Day3_Names$Wilcox_Capillary_Markers_no_LV_0.25min_Day3
names(Day3_Colors$Wilcox_Capillary_Venous_Markers_no_LV_0.25min_Day3) <- Day3_Names$Wilcox_Capillary_Venous_Markers_no_LV_0.25min_Day3
names(Day3_Colors$Wilcox_Venous_Markers_no_LV_0.25min_Day3) <- Day3_Names$Wilcox_Venous_Markers_no_LV_0.25min_Day3
names(Day3_Colors$Wilcox_Interferon_Markers_no_LV_0.25min_Day3) <- Day3_Names$Wilcox_Interferon_Markers_no_LV_0.25min_Day3

names(Day7_Colors$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day7) <- Day7_Names$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day7
names(Day7_Colors$Wilcox_Angiogenic_Markers_no_LV_0.25min_Day7) <- Day7_Names$Wilcox_Angiogenic_Markers_no_LV_0.25min_Day7
names(Day7_Colors$Wilcox_Arterial_Markers_no_LV_0.25min_Day7) <- Day7_Names$Wilcox_Arterial_Markers_no_LV_0.25min_Day7
names(Day7_Colors$Wilcox_Capillary_Arterial_Markers_no_LV_0.25min_Day7) <- Day7_Names$Wilcox_Capillary_Arterial_Markers_no_LV_0.25min_Day7
names(Day7_Colors$Wilcox_Capillary_Markers_no_LV_0.25min_Day7) <- Day7_Names$Wilcox_Capillary_Markers_no_LV_0.25min_Day7
names(Day7_Colors$Wilcox_Capillary_Venous_Markers_no_LV_0.25min_Day7) <- Day7_Names$Wilcox_Capillary_Venous_Markers_no_LV_0.25min_Day7
names(Day7_Colors$Wilcox_Venous_Markers_no_LV_0.25min_Day7) <- Day7_Names$Wilcox_Venous_Markers_no_LV_0.25min_Day7
names(Day7_Colors$Wilcox_Interferon_Markers_no_LV_0.25min_Day7) <- Day7_Names$Wilcox_Interferon_Markers_no_LV_0.25min_Day7

names(Day14_Colors$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day14) <- Day14_Names$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day14
names(Day14_Colors$Wilcox_Angiogenic_Markers_no_LV_0.25min_Day14) <- Day14_Names$Wilcox_Angiogenic_Markers_no_LV_0.25min_Day14
names(Day14_Colors$Wilcox_Arterial_Markers_no_LV_0.25min_Day14) <- Day14_Names$Wilcox_Arterial_Markers_no_LV_0.25min_Day14
names(Day14_Colors$Wilcox_Capillary_Arterial_Markers_no_LV_0.25min_Day14) <- Day14_Names$Wilcox_Capillary_Arterial_Markers_no_LV_0.25min_Day14
names(Day14_Colors$Wilcox_Capillary_Markers_no_LV_0.25min_Day14) <- Day14_Names$Wilcox_Capillary_Markers_no_LV_0.25min_Day14
names(Day14_Colors$Wilcox_Capillary_Venous_Markers_no_LV_0.25min_Day14) <- Day14_Names$Wilcox_Capillary_Venous_Markers_no_LV_0.25min_Day14
names(Day14_Colors$Wilcox_Venous_Markers_no_LV_0.25min_Day14) <- Day14_Names$Wilcox_Venous_Markers_no_LV_0.25min_Day14
names(Day14_Colors$Wilcox_Interferon_Markers_no_LV_0.25min_Day14) <- Day14_Names$Wilcox_Interferon_Markers_no_LV_0.25min_Day14

names(Day28_Colors$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day28) <- Day28_Names$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day28
names(Day28_Colors$Wilcox_Angiogenic_Markers_no_LV_0.25min_Day28) <- Day28_Names$Wilcox_Angiogenic_Markers_no_LV_0.25min_Day28
names(Day28_Colors$Wilcox_Arterial_Markers_no_LV_0.25min_Day28) <- Day28_Names$Wilcox_Arterial_Markers_no_LV_0.25min_Day28
names(Day28_Colors$Wilcox_Capillary_Arterial_Markers_no_LV_0.25min_Day28) <- Day28_Names$Wilcox_Capillary_Arterial_Markers_no_LV_0.25min_Day28
names(Day28_Colors$Wilcox_Capillary_Markers_no_LV_0.25min_Day28) <- Day28_Names$Wilcox_Capillary_Markers_no_LV_0.25min_Day28
names(Day28_Colors$Wilcox_Capillary_Venous_Markers_no_LV_0.25min_Day28) <- Day28_Names$Wilcox_Capillary_Venous_Markers_no_LV_0.25min_Day28
names(Day28_Colors$Wilcox_Venous_Markers_no_LV_0.25min_Day28) <- Day28_Names$Wilcox_Venous_Markers_no_LV_0.25min_Day28
names(Day28_Colors$Wilcox_Interferon_Markers_no_LV_0.25min_Day28) <- Day28_Names$Wilcox_Interferon_Markers_no_LV_0.25min_Day28

#### All Subtypes Volcano Plots ####
Day3_All_Subtypes_Volcano_Plot <- EnhancedVolcano(DE_Lists_Day_3$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day3,
                          lab = DE_Lists_Day_3$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day3$X,
                          title = "Day 3",
                          subtitle = NULL,
                          x = 'avg_log2FC',
                          y = 'p_val_adj',
                          xlim = c(-10, 10),
                          ylim = c(0, 300),
                          legendPosition = "none",
                          caption = NULL,
                          # selectLab = DE_Lists_Day_3[[i]]$X[which(names(Day3_Colors) %in% c("Downregulated", "Upregulated", "Not Significant"))],
                          pCutoff = 0.05,
                          FCcutoff = 0,
                          pointSize = 1,
                          labSize = 0,
                          colCustom = Day3_Colors$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day3,
                          cutoffLineType = 0,
                          # legend= c("Downregulated", "Upregulated", "Not Significant"),
                          colAlpha = 0.5)

Day7_All_Subtypes_Volcano_Plot <- EnhancedVolcano(DE_Lists_Day_7$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day7,
                                                  lab = DE_Lists_Day_7$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day7$X,
                                                  title = "Day 7",
                                                  subtitle = NULL,
                                                  x = 'avg_log2FC',
                                                  y = 'p_val_adj',
                                                  xlim = c(-10, 10),
                                                  ylim = c(0, 300),
                                                  legendPosition = "none",
                                                  caption = NULL,
                                                  # selectLab = DE_Lists_Day_7[[i]]$X[which(names(Day7_Colors) %in% c("Downregulated", "Upregulated", "Not Significant"))],
                                                  pCutoff = 0.05,
                                                  FCcutoff = 0,
                                                  pointSize = 1,
                                                  labSize = 0,
                                                  colCustom = Day7_Colors$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day7,
                                                  cutoffLineType = 0,
                                                  # legend= c("Downregulated", "Upregulated", "Not Significant"),
                                                  colAlpha = 0.5)

Day14_All_Subtypes_Volcano_Plot <- EnhancedVolcano(DE_Lists_Day_14$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day14,
                                                  lab = DE_Lists_Day_14$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day14$X,
                                                  title = "Day 14",
                                                  subtitle = NULL,
                                                  x = 'avg_log2FC',
                                                  y = 'p_val_adj',
                                                  xlim = c(-10, 10),
                                                  ylim = c(0, 300),
                                                  legendPosition = "none",
                                                  caption = NULL,
                                                  # selectLab = DE_Lists_Day_14[[i]]$X[which(names(Day14_Colors) %in% c("Downregulated", "Upregulated", "Not Significant"))],
                                                  pCutoff = 0.05,
                                                  FCcutoff = 0,
                                                  pointSize = 1,
                                                  labSize = 0,
                                                  colCustom = Day14_Colors$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day14,
                                                  cutoffLineType = 0,
                                                  # legend= c("Downregulated", "Upregulated", "Not Significant"),
                                                  colAlpha = 0.5)

Day28_All_Subtypes_Volcano_Plot <- EnhancedVolcano(DE_Lists_Day_28$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day28,
                                                  lab = DE_Lists_Day_28$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day28$X,
                                                  title = "Day28",
                                                  subtitle = NULL,
                                                  x = 'avg_log2FC',
                                                  y = 'p_val_adj',
                                                  xlim = c(-10, 10),
                                                  ylim = c(0, 300),
                                                  legendPosition = "right",
                                                  caption = NULL,
                                                  # selectLab = DE_Lists_Day_28[[i]]$X[which(names(Day28_Colors) %in% c("Downregulated", "Upregulated", "Not Significant"))],
                                                  pCutoff = 0.05,
                                                  FCcutoff = 0,
                                                  pointSize = 1,
                                                  labSize = 0,
                                                  colCustom = Day28_Colors$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day28,
                                                  cutoffLineType = 0,
                                                  # legend= c("Downregulated", "Upregulated", "Not Significant"),
                                                  colAlpha = 0.5)

dim(dplyr::filter(DE_Lists_Day_3$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day3, p_val_adj > 0.05))
# [1] 434   6

dim(dplyr::filter(DE_Lists_Day_7$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day7, p_val_adj > 0.05))
# [1] 408   6

dim(dplyr::filter(DE_Lists_Day_14$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day14, p_val_adj > 0.05))
# [1] 393   6

dim(dplyr::filter(DE_Lists_Day_28$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day28, p_val_adj > 0.05))
# [1] 424   6




All_Subtypes <- Day3_All_Subtypes_Volcano_Plot + Day7_All_Subtypes_Volcano_Plot + Day14_All_Subtypes_Volcano_Plot +
  Day28_All_Subtypes_Volcano_Plot + patchwork::plot_layout(nrow = 1)

pdf(here("git", "blood_endothelial_project", "figures", "121624", "All_Days_VolcanoPlots_Wilcox_All_Subtypes.pdf"), height = 5, width = 15)
All_Subtypes
dev.off()

for (i in 1:length(DE_Lists_Day_7)){
  plot <- EnhancedVolcano(DE_Lists_Day_7[[i]],
                          lab = DE_Lists_Day_7[[i]]$X,
                          title = names(DE_Lists_Day_7)[i],
                          x = 'avg_log2FC',
                          y = 'p_val',
                          pCutoff = 0.05,
                          FCcutoff = 0,
                          pointSize = 3.0,
                          labSize = 6.0,
                          col=c('black', 'black', 'black', 'red3'),
                          colAlpha = 0.5)
  assign(paste0("Day7_", names(DE_Lists_Day_7)[i], "_VolcanoPlots"), plot)
}

Day7_VolcanoPlots <- Day7_Wilcox_All_Subtypes_Markers_no_LV_0.01min_Day7_VolcanoPlots + Day7_Wilcox_All_Subtypes_Markers_no_LV_0.05min_Day7_VolcanoPlots + 
  Day7_Wilcox_All_Subtypes_Markers_no_LV_0.10min_Day7_VolcanoPlots + Day7_Wilcox_All_Subtypes_Markers_no_LV_0.15min_Day7_VolcanoPlots +
  Day7_Wilcox_All_Subtypes_Markers_no_LV_0.20min_Day7_VolcanoPlots + Day7_Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day7_VolcanoPlots + Day7_Wilcox_All_Subtypes_Markers_no_LV_0.30min_Day7_VolcanoPlots +
  patchwork::plot_layout(ncol = 2)

Day7_VolcanoPlots <- Day7_Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day7_VolcanoPlots + Day7_Wilcox_Angiogenic_Markers_no_LV_0.25min_Day7_VolcanoPlots + Day7_Wilcox_Venous_Markers_no_LV_0.25min_Day7_VolcanoPlots + 
  Day7_Wilcox_Capillary_Venous_Markers_no_LV_0.25min_Day7_VolcanoPlots + Day7_Wilcox_Capillary_Markers_no_LV_0.25min_Day7_VolcanoPlots +
  Day7_Wilcox_Capillary_Arterial_Markers_no_LV_0.25min_Day7_VolcanoPlots + Day7_Wilcox_Arterial_Markers_no_LV_0.25min_Day7_VolcanoPlots +
  Day7_Wilcox_Interferon_Markers_no_LV_0.25min_Day7_VolcanoPlots + patchwork::plot_layout(ncol = 2)


pdf(here("git", "blood_endothelial_project", "figures", "121624", "Day7_VolcanoPlots_Wilcox_MinPct25.pdf"), height = 30, width = 15)
Day7_VolcanoPlots
dev.off()

for (i in 1:length(DE_Lists_Day_14)){
  plot <- EnhancedVolcano(DE_Lists_Day_14[[i]],
                          lab = DE_Lists_Day_14[[i]]$X,
                          title = names(DE_Lists_Day_14)[i],
                          x = 'avg_log2FC',
                          y = 'p_val',
                          pCutoff = 0.05,
                          FCcutoff = 0,
                          pointSize = 3.0,
                          labSize = 6.0,
                          col=c('black', 'black', 'black', 'red3'),
                          colAlpha = 0.5)
  assign(paste0("Day14_", names(DE_Lists_Day_14)[i], "_VolcanoPlots"), plot)
}

Day14_VolcanoPlots <- Day14_Wilcox_All_Subtypes_Markers_no_LV_0.01min_Day14_VolcanoPlots + Day14_Wilcox_All_Subtypes_Markers_no_LV_0.05min_Day14_VolcanoPlots + 
  Day14_Wilcox_All_Subtypes_Markers_no_LV_0.10min_Day14_VolcanoPlots + Day14_Wilcox_All_Subtypes_Markers_no_LV_0.15min_Day14_VolcanoPlots +
  Day14_Wilcox_All_Subtypes_Markers_no_LV_0.20min_Day14_VolcanoPlots + Day14_Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day14_VolcanoPlots + Day14_Wilcox_All_Subtypes_Markers_no_LV_0.30min_Day14_VolcanoPlots +
  patchwork::plot_layout(ncol = 2)

Day14_VolcanoPlots <- Day14_Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day14_VolcanoPlots + Day14_Wilcox_Angiogenic_Markers_no_LV_0.25min_Day14_VolcanoPlots + Day14_Wilcox_Venous_Markers_no_LV_0.25min_Day14_VolcanoPlots + 
  Day14_Wilcox_Capillary_Venous_Markers_no_LV_0.25min_Day14_VolcanoPlots + Day14_Wilcox_Capillary_Markers_no_LV_0.25min_Day14_VolcanoPlots +
  Day14_Wilcox_Capillary_Arterial_Markers_no_LV_0.25min_Day14_VolcanoPlots + Day14_Wilcox_Arterial_Markers_no_LV_0.25min_Day14_VolcanoPlots +
  Day14_Wilcox_Interferon_Markers_no_LV_0.25min_Day14_VolcanoPlots + patchwork::plot_layout(ncol = 2)

pdf(here("git", "blood_endothelial_project", "figures", "121624", "Day14_VolcanoPlots_Wilcox_MinPct25.pdf"), height = 30, width = 15)
Day14_VolcanoPlots
dev.off()

for (i in 1:length(DE_Lists_Day_28)){
  plot <- EnhancedVolcano(DE_Lists_Day_28[[i]],
                  lab = DE_Lists_Day_28[[i]]$X,
                  title = names(DE_Lists_Day_28)[i],
                  x = 'avg_log2FC',
                  y = 'p_val',
                  pCutoff = 0.05,
                  FCcutoff = 0,
                  pointSize = 3.0,
                  labSize = 6.0,
                  col=c('black', 'black', 'black', 'red3'),
                  colAlpha = 0.5)
  assign(paste0("Day28_", names(DE_Lists_Day_28)[i], "_VolcanoPlots"), plot)
 }

Day28_VolcanoPlots <- Day28_Wilcox_All_Subtypes_Markers_no_LV_0.01min_Day28_VolcanoPlots + Day28_Wilcox_All_Subtypes_Markers_no_LV_0.05min_Day28_VolcanoPlots + 
  Day28_Wilcox_All_Subtypes_Markers_no_LV_0.10min_Day28_VolcanoPlots + Day28_Wilcox_All_Subtypes_Markers_no_LV_0.15min_Day28_VolcanoPlots +
  Day28_Wilcox_All_Subtypes_Markers_no_LV_0.20min_Day28_VolcanoPlots + Day28_Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day28_VolcanoPlots + Day28_Wilcox_All_Subtypes_Markers_no_LV_0.30min_Day28_VolcanoPlots +
  patchwork::plot_layout(ncol = 2)

Day28_VolcanoPlots <- Day28_Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day28_VolcanoPlots + Day28_Wilcox_Angiogenic_Markers_no_LV_0.25min_Day28_VolcanoPlots + Day28_Wilcox_Venous_Markers_no_LV_0.25min_Day28_VolcanoPlots + 
  Day28_Wilcox_Capillary_Venous_Markers_no_LV_0.25min_Day28_VolcanoPlots + Day28_Wilcox_Capillary_Markers_no_LV_0.25min_Day28_VolcanoPlots +
  Day28_Wilcox_Capillary_Arterial_Markers_no_LV_0.25min_Day28_VolcanoPlots + Day28_Wilcox_Arterial_Markers_no_LV_0.25min_Day28_VolcanoPlots +
  Day28_Wilcox_Interferon_Markers_no_LV_0.25min_Day28_VolcanoPlots + patchwork::plot_layout(ncol = 2)


pdf(here("git", "blood_endothelial_project", "figures", "121624", "Day28_VolcanoPlots_Wilcox_MinPct25.pdf"), height = 30, width = 15)
Day28_VolcanoPlots
dev.off()











