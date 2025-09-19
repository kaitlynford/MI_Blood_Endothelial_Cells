#### Understanding the role of developmental signaling pathways during myocardial remodeling ####
## Katie Ford
## 13 May 2025

#### Summary ####
# We have lists of differentially expressed expressed genes during myocardial remodeling (see 
# DifferentialExpressionAnalysis_v8.R). Note that these lists include all blood endothelial 
# subtypes and may not capture subtype-specific responses. To see how notch signaling, 
# canonical Wnt B-catenin signaling, TGF-beta signaling and BMP signaling behaviors 
# may change during the recovery period, I am going to take the lists of genes associated
# with these pathways and then view the distributions of fold changes (rotated geom_boxplot).

# 6/10 Update: I will include all genes, not just the significant ones

#### Obtaining files ####
# I downloaded the GO lists from:
# Notch signaling: https://www.informatics.jax.org/go/term/GO:0007219
# Canonical Wnt B-catenin signaling: https://www.informatics.jax.org/go/term/GO:0060070
# TGF-beta signaling: https://www.informatics.jax.org/go/term/GO:0007179
# BMP signaling: https://www.informatics.jax.org/go/term/GO:0030509 

# I also downloaded PI3K and SHH lists after Nick and I met on 8/1/25:
# PI3K: https://www.informatics.jax.org/vocab/gene_ontology/GO:0043491 
# SHH: https://www.informatics.jax.org/vocab/gene_ontology/GO:0007224
# mTOR: https://www.informatics.jax.org/vocab/gene_ontology/GO:0031929

# I downloaded all of the files on 5/13/25 (and 8/4/25 for the last two) to my computer and copied them to Sasquatch.
# Path on my computer: Z:\MI_so\Files\Signaling_Pathways\Lists
# Path on Sasquatch: kford/git/blood_endothelial_project/controls/Lists

#### Preliminaries ####
##### Set Working Directory #####
setwd("/data/hps/assoc/private/chavkin_lab/user/kford")

##### Load Packages #####
library(here)
library(ggplot2)
library(dplyr)
library(reshape2)
library(gridExtra)
library(purrr)
library(Rmisc)
 
#### Establish color palettes ####
label_colors <- c("Arterial", "Capillary_Arterial", "Capillary", "Capillary_Venous", "Venous", "Angiogenic", "Interferon")
# class_colors <- hue_pal()(35)[c(3, 33, 26, 15, 21, 9, 6)]
class_colors <- c("#c80000", "#c86464", "#cc66cc", "#6464c8", "#0000c8", "#008000", "#d4d4d4")
names(class_colors) <- label_colors


#### Read Files ####
##### Signaling PWs #####
Notch_signaling <- read.table(file = here("git", "blood_endothelial_project", "controls", "Lists", "GO_0007219.txt"), sep = "\t", header = TRUE, row.names = NULL)
Wnt_signaling <- read.table(file = here("git", "blood_endothelial_project", "controls", "Lists", "GO_0060070.txt"), sep = "\t", header = TRUE, row.names = NULL)
TGF_beta_signaling <- read.table(file = here("git", "blood_endothelial_project", "controls", "Lists", "GO_0007179.txt"), sep = "\t", header = TRUE, row.names = NULL)
BMP_signaling <- read.table(file = here("git", "blood_endothelial_project", "controls", "Lists", "GO_0030509.txt"), sep = "\t", header = TRUE, row.names = NULL)
PI3K_signaling <- read.table(file = here("git", "blood_endothelial_project", "controls", "Lists", "GO_0043491.txt"), sep = "\t", header = TRUE, row.names = NULL)
SHH_signaling <- read.table(file = here("git", "blood_endothelial_project", "controls", "Lists", "GO_0007224.txt"), sep = "\t", header = TRUE, row.names = NULL)
mTOR_signaling <- read.table(file = here("git", "blood_endothelial_project", "controls", "Lists", "GO_0031929.txt"), sep = "\t", header = TRUE, row.names = NULL)

# There is redundancy with the genes in these lists, so we only select the unique ones
length(unique(Notch_signaling$MGI.Gene.Marker.ID))
# [1] 168 
length(unique(Wnt_signaling$MGI.Gene.Marker.ID))
# [1] 281
length(unique(TGF_beta_signaling$MGI.Gene.Marker.ID))
# [1] 174
length(unique(BMP_signaling$MGI.Gene.Marker.ID))
# [1] 136 
length(unique(PI3K_signaling$MGI.Gene.Marker.ID))
# [1] 373
length(unique(SHH_signaling$MGI.Gene.Marker.ID))
# [1] 174
length(unique(mTOR_signaling$MGI.Gene.Marker.ID))
# [1] 195

Notch_signaling_genes <- unique(Notch_signaling$MGI.Gene.Marker.ID)
Wnt_signaling_genes <- unique(Wnt_signaling$MGI.Gene.Marker.ID)
TGF_beta_signaling_genes <- unique(TGF_beta_signaling$MGI.Gene.Marker.ID)
BMP_signaling_genes <- unique(BMP_signaling$MGI.Gene.Marker.ID)
PI3K_signaling_genes <- unique(PI3K_signaling$MGI.Gene.Marker.ID)
SHH_signaling_genes <- unique(SHH_signaling$MGI.Gene.Marker.ID)
mTOR_signaling_genes <- unique(mTOR_signaling$MGI.Gene.Marker.ID)

##### Differentially Expressed Gene Lists #####
Day3_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day3_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]
Day7_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day7_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]
Day14_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day14_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]
Day28_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day28_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]

###### Day 3 ######
# Read in all of the expressed genes-- now back to just including significantly DE
Day_3 <- lapply(Day3_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  DEGs <- dplyr::filter(table, p_val_adj < 0.05)
})

# Replace the names of the lists with the names of the files
names(Day_3) <- c("All", "Angiogenic", "Arterial", "Capillary_Arterial", "Capillary", "Capillary_Venous", "Interferon", "Venous")

###### Day 7 ######
Day_7 <- lapply(Day7_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  DEGs <- dplyr::filter(table, p_val_adj < 0.05)
})

# Replace the names of the lists with the names of the files
names(Day_7) <- c("All", "Angiogenic", "Arterial", "Capillary_Arterial", "Capillary", "Capillary_Venous", "Interferon", "Venous")

###### Day 14 ######
Day_14 <- lapply(Day14_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  DEGs <- dplyr::filter(table, p_val_adj < 0.05)
})

# Replace the names of the lists with the names of the files
names(Day_14) <- c("All", "Angiogenic", "Arterial", "Capillary_Arterial", "Capillary", "Capillary_Venous", "Interferon", "Venous")

###### Day 28 ######
Day_28 <- lapply(Day28_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  DEGs <- dplyr::filter(table, p_val_adj < 0.05)
})

# Replace the names of the lists with the names of the files
names(Day_28) <- c("All", "Angiogenic", "Arterial", "Capillary_Arterial", "Capillary", "Capillary_Venous", "Interferon", "Venous")

#### Intersect Lists ####
##### Notch signaling #####
Day_3_Notch_signaling <- lapply(Day_3, function(x) {
  Data_Frame <- dplyr::filter(x, X %in% Notch_signaling_genes)
})

# As we are including all genes regardless of pvalue, there is likely nothing to discard
# Retaining these steps in case we revert back to all genes, not just significant
Day_3_Notch_signaling_Subset <- purrr::discard(Day_3_Notch_signaling, ~any(nrow(.x) < 1))
Day_3_Notch_signaling_Subset <- melt(Day_3_Notch_signaling_Subset)
Day_3_Notch_signaling_Subset$Day <- "Day_03"
Day_3_Notch_signaling_Filtered <- dplyr::filter(Day_3_Notch_signaling_Subset, variable == "avg_log2FC")

Day_7_Notch_signaling <- lapply(Day_7, function(x) {
  DataFrame <- dplyr::filter(x, X %in% Notch_signaling_genes)
})

Day_7_Notch_signaling_Subset <- purrr::discard(Day_7_Notch_signaling, ~any(nrow(.x) < 1))
Day_7_Notch_signaling_Subset <- melt(Day_7_Notch_signaling_Subset)
Day_7_Notch_signaling_Subset
Day_7_Notch_signaling_Subset$Day <- "Day_07"
Day_7_Notch_signaling_Filtered <- dplyr::filter(Day_7_Notch_signaling_Subset, variable == "avg_log2FC")


Day_14_Notch_signaling <- lapply(Day_14, function(x) {
  DataFrame <- dplyr::filter(x, X %in% Notch_signaling_genes)
})

Day_14_Notch_signaling_Subset <- purrr::discard(Day_14_Notch_signaling, ~any(nrow(.x) < 1))
Day_14_Notch_signaling_Subset <- melt(Day_14_Notch_signaling_Subset)
Day_14_Notch_signaling_Subset
Day_14_Notch_signaling_Subset$Day <- "Day_14"
Day_14_Notch_signaling_Filtered <- dplyr::filter(Day_14_Notch_signaling_Subset, variable == "avg_log2FC")


Day_28_Notch_signaling <- lapply(Day_28, function(x) {
  DataFrame <- dplyr::filter(x, X %in% Notch_signaling_genes)
})

Day_28_Notch_signaling_Subset <- purrr::discard(Day_28_Notch_signaling, ~any(nrow(.x) < 1))
Day_28_Notch_signaling_Subset <- melt(Day_28_Notch_signaling_Subset)
Day_28_Notch_signaling_Subset
Day_28_Notch_signaling_Subset$Day <- "Day_28"
Day_28_Notch_signaling_Filtered <- dplyr::filter(Day_28_Notch_signaling_Subset, variable == "avg_log2FC")

All_Days_Notch_Signaling <- rbind(Day_3_Notch_signaling_Filtered, Day_7_Notch_signaling_Filtered,
                                  Day_14_Notch_signaling_Filtered, Day_28_Notch_signaling_Filtered)

colnames(All_Days_Notch_Signaling) <- c("Genes", "Measure", "Log2FC", "Subtype", "Day")

Notch_signaling_boxplot <- ggplot2::ggplot(All_Days_Notch_Signaling, aes(x = Day, y = Log2FC, fill = Subtype)) + 
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(position = position_dodge(0.2)) +
  theme_light() +
  theme_classic() +
  # scale_y_continuous(limits = c(-4, 2)) +
  ggtitle("Notch Signaling") + 
  facet_wrap(~Subtype, axes = "all") + 
  scale_fill_manual(values = class_colors) +
  coord_flip()

##### Wnt signaling #####
Day_3_Wnt_signaling <- lapply(Day_3, function(x) {
  Data_Frame <- dplyr::filter(x, X %in% Wnt_signaling_genes)
})

Day_3_Wnt_signaling_Subset <- purrr::discard(Day_3_Wnt_signaling, ~any(nrow(.x) < 1))
Day_3_Wnt_signaling_Subset <- melt(Day_3_Wnt_signaling_Subset)
Day_3_Wnt_signaling_Subset$Day <- "Day_03"
Day_3_Wnt_signaling_Filtered <- dplyr::filter(Day_3_Wnt_signaling_Subset, variable == "avg_log2FC")

Day_7_Wnt_signaling <- lapply(Day_7, function(x) {
  DataFrame <- dplyr::filter(x, X %in% Wnt_signaling_genes)
})

Day_7_Wnt_signaling_Subset <- purrr::discard(Day_7_Wnt_signaling, ~any(nrow(.x) < 1))
Day_7_Wnt_signaling_Subset <- melt(Day_7_Wnt_signaling_Subset)
Day_7_Wnt_signaling_Subset
Day_7_Wnt_signaling_Subset$Day <- "Day_07"
Day_7_Wnt_signaling_Filtered <- dplyr::filter(Day_7_Wnt_signaling_Subset, variable == "avg_log2FC")


Day_14_Wnt_signaling <- lapply(Day_14, function(x) {
  DataFrame <- dplyr::filter(x, X %in% Wnt_signaling_genes)
})

Day_14_Wnt_signaling_Subset <- purrr::discard(Day_14_Wnt_signaling, ~any(nrow(.x) < 1))
Day_14_Wnt_signaling_Subset <- melt(Day_14_Wnt_signaling_Subset)
Day_14_Wnt_signaling_Subset
Day_14_Wnt_signaling_Subset$Day <- "Day_14"
Day_14_Wnt_signaling_Filtered <- dplyr::filter(Day_14_Wnt_signaling_Subset, variable == "avg_log2FC")


Day_28_Wnt_signaling <- lapply(Day_28, function(x) {
  DataFrame <- dplyr::filter(x, X %in% Wnt_signaling_genes)
})

Day_28_Wnt_signaling_Subset <- purrr::discard(Day_28_Wnt_signaling, ~any(nrow(.x) < 1))
Day_28_Wnt_signaling_Subset <- melt(Day_28_Wnt_signaling_Subset)
Day_28_Wnt_signaling_Subset
Day_28_Wnt_signaling_Subset$Day <- "Day_28"
Day_28_Wnt_signaling_Filtered <- dplyr::filter(Day_28_Wnt_signaling_Subset, variable == "avg_log2FC")

All_Days_Wnt_Signaling <- rbind(Day_3_Wnt_signaling_Filtered, Day_7_Wnt_signaling_Filtered,
                                  Day_14_Wnt_signaling_Filtered, Day_28_Wnt_signaling_Filtered)

colnames(All_Days_Wnt_Signaling) <- c("Genes", "Measure", "Log2FC", "Subtype", "Day")

Wnt_signaling_boxplot <- ggplot2::ggplot(All_Days_Wnt_Signaling, aes(x = Day, y = Log2FC, fill = Subtype)) + 
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(position = position_dodge(0.2)) +
  theme_light() +
  theme_classic() +
  # scale_y_continuous(limits = c(-4, 2)) +
  ggtitle("Wnt Signaling") + 
  facet_wrap(~Subtype, axes = "all") + 
  scale_fill_manual(values = class_colors) +
  coord_flip()

##### TGF_beta signaling #####
Day_3_TGF_beta_signaling <- lapply(Day_3, function(x) {
  Data_Frame <- dplyr::filter(x, X %in% TGF_beta_signaling_genes)
})

Day_3_TGF_beta_signaling_Subset <- purrr::discard(Day_3_TGF_beta_signaling, ~any(nrow(.x) < 1))
Day_3_TGF_beta_signaling_Subset <- melt(Day_3_TGF_beta_signaling_Subset)
Day_3_TGF_beta_signaling_Subset$Day <- "Day_03"
Day_3_TGF_beta_signaling_Filtered <- dplyr::filter(Day_3_TGF_beta_signaling_Subset, variable == "avg_log2FC")

Day_7_TGF_beta_signaling <- lapply(Day_7, function(x) {
  DataFrame <- dplyr::filter(x, X %in% TGF_beta_signaling_genes)
})

Day_7_TGF_beta_signaling_Subset <- purrr::discard(Day_7_TGF_beta_signaling, ~any(nrow(.x) < 1))
Day_7_TGF_beta_signaling_Subset <- melt(Day_7_TGF_beta_signaling_Subset)
Day_7_TGF_beta_signaling_Subset
Day_7_TGF_beta_signaling_Subset$Day <- "Day_07"
Day_7_TGF_beta_signaling_Filtered <- dplyr::filter(Day_7_TGF_beta_signaling_Subset, variable == "avg_log2FC")


Day_14_TGF_beta_signaling <- lapply(Day_14, function(x) {
  DataFrame <- dplyr::filter(x, X %in% TGF_beta_signaling_genes)
})

Day_14_TGF_beta_signaling_Subset <- purrr::discard(Day_14_TGF_beta_signaling, ~any(nrow(.x) < 1))
Day_14_TGF_beta_signaling_Subset <- melt(Day_14_TGF_beta_signaling_Subset)
Day_14_TGF_beta_signaling_Subset
Day_14_TGF_beta_signaling_Subset$Day <- "Day_14"
Day_14_TGF_beta_signaling_Filtered <- dplyr::filter(Day_14_TGF_beta_signaling_Subset, variable == "avg_log2FC")


Day_28_TGF_beta_signaling <- lapply(Day_28, function(x) {
  DataFrame <- dplyr::filter(x, X %in% TGF_beta_signaling_genes)
})

Day_28_TGF_beta_signaling_Subset <- purrr::discard(Day_28_TGF_beta_signaling, ~any(nrow(.x) < 1))
Day_28_TGF_beta_signaling_Subset <- melt(Day_28_TGF_beta_signaling_Subset)
Day_28_TGF_beta_signaling_Subset
Day_28_TGF_beta_signaling_Subset$Day <- "Day_28"
Day_28_TGF_beta_signaling_Filtered <- dplyr::filter(Day_28_TGF_beta_signaling_Subset, variable == "avg_log2FC")

All_Days_TGF_beta_Signaling <- rbind(Day_3_TGF_beta_signaling_Filtered, Day_7_TGF_beta_signaling_Filtered,
                                  Day_14_TGF_beta_signaling_Filtered, Day_28_TGF_beta_signaling_Filtered)

colnames(All_Days_TGF_beta_Signaling) <- c("Genes", "Measure", "Log2FC", "Subtype", "Day")

TGF_beta_signaling_boxplot <- ggplot2::ggplot(All_Days_TGF_beta_Signaling, aes(x = Day, y = Log2FC, fill = Subtype)) + 
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(position = position_dodge(0.2)) +
  theme_light() +
  theme_classic() +
  # scale_y_continuous(limits = c(-4, 2)) +
  ggtitle("TGF-beta Signaling") + 
  facet_wrap(~Subtype, axes = "all") + 
  scale_fill_manual(values = class_colors) +
  coord_flip()

##### BMP signaling #####
Day_3_BMP_signaling <- lapply(Day_3, function(x) {
  Data_Frame <- dplyr::filter(x, X %in% BMP_signaling_genes)
})

Day_3_BMP_signaling_Subset <- purrr::discard(Day_3_BMP_signaling, ~any(nrow(.x) < 1))
Day_3_BMP_signaling_Subset <- melt(Day_3_BMP_signaling_Subset)
Day_3_BMP_signaling_Subset$Day <- "Day_03"
Day_3_BMP_signaling_Filtered <- dplyr::filter(Day_3_BMP_signaling_Subset, variable == "avg_log2FC")

Day_7_BMP_signaling <- lapply(Day_7, function(x) {
  DataFrame <- dplyr::filter(x, X %in% BMP_signaling_genes)
})

Day_7_BMP_signaling_Subset <- purrr::discard(Day_7_BMP_signaling, ~any(nrow(.x) < 1))
Day_7_BMP_signaling_Subset <- melt(Day_7_BMP_signaling_Subset)
Day_7_BMP_signaling_Subset
Day_7_BMP_signaling_Subset$Day <- "Day_07"
Day_7_BMP_signaling_Filtered <- dplyr::filter(Day_7_BMP_signaling_Subset, variable == "avg_log2FC")


Day_14_BMP_signaling <- lapply(Day_14, function(x) {
  DataFrame <- dplyr::filter(x, X %in% BMP_signaling_genes)
})

Day_14_BMP_signaling_Subset <- purrr::discard(Day_14_BMP_signaling, ~any(nrow(.x) < 1))
Day_14_BMP_signaling_Subset <- melt(Day_14_BMP_signaling_Subset)
Day_14_BMP_signaling_Subset
Day_14_BMP_signaling_Subset$Day <- "Day_14"
Day_14_BMP_signaling_Filtered <- dplyr::filter(Day_14_BMP_signaling_Subset, variable == "avg_log2FC")


Day_28_BMP_signaling <- lapply(Day_28, function(x) {
  DataFrame <- dplyr::filter(x, X %in% BMP_signaling_genes)
})

Day_28_BMP_signaling_Subset <- purrr::discard(Day_28_BMP_signaling, ~any(nrow(.x) < 1))
Day_28_BMP_signaling_Subset <- melt(Day_28_BMP_signaling_Subset)
Day_28_BMP_signaling_Subset
Day_28_BMP_signaling_Subset$Day <- "Day_28"
Day_28_BMP_signaling_Filtered <- dplyr::filter(Day_28_BMP_signaling_Subset, variable == "avg_log2FC")

All_Days_BMP_Signaling <- rbind(Day_3_BMP_signaling_Filtered, Day_7_BMP_signaling_Filtered,
                                  Day_14_BMP_signaling_Filtered, Day_28_BMP_signaling_Filtered)

colnames(All_Days_BMP_Signaling) <- c("Genes", "Measure", "Log2FC", "Subtype", "Day")

BMP_signaling_boxplot <- ggplot2::ggplot(All_Days_BMP_Signaling, aes(x = Day, y = Log2FC, fill = Subtype)) + 
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(position = position_dodge(0.2)) +
  theme_light() +
  theme_classic() +
  # scale_y_continuous(limits = c(-4, 2)) +
  ggtitle("BMP Signaling") + 
  facet_wrap(~Subtype, axes = "all") + 
  scale_fill_manual(values = class_colors) +
  coord_flip()

###### PI3K Signaling ######
Day_3_PI3K_signaling <- lapply(Day_3, function(x) {
  Data_Frame <- dplyr::filter(x, X %in% PI3K_signaling_genes)
})

Day_3_PI3K_signaling_Subset <- purrr::discard(Day_3_PI3K_signaling, ~any(nrow(.x) < 1))
Day_3_PI3K_signaling_Subset <- melt(Day_3_PI3K_signaling_Subset)
Day_3_PI3K_signaling_Subset$Day <- "Day_03"
Day_3_PI3K_signaling_Filtered <- dplyr::filter(Day_3_PI3K_signaling_Subset, variable == "avg_log2FC")

Day_7_PI3K_signaling <- lapply(Day_7, function(x) {
  DataFrame <- dplyr::filter(x, X %in% PI3K_signaling_genes)
})

Day_7_PI3K_signaling_Subset <- purrr::discard(Day_7_PI3K_signaling, ~any(nrow(.x) < 1))
Day_7_PI3K_signaling_Subset <- melt(Day_7_PI3K_signaling_Subset)
Day_7_PI3K_signaling_Subset
Day_7_PI3K_signaling_Subset$Day <- "Day_07"
Day_7_PI3K_signaling_Filtered <- dplyr::filter(Day_7_PI3K_signaling_Subset, variable == "avg_log2FC")


Day_14_PI3K_signaling <- lapply(Day_14, function(x) {
  DataFrame <- dplyr::filter(x, X %in% PI3K_signaling_genes)
})

Day_14_PI3K_signaling_Subset <- purrr::discard(Day_14_PI3K_signaling, ~any(nrow(.x) < 1))
Day_14_PI3K_signaling_Subset <- melt(Day_14_PI3K_signaling_Subset)
Day_14_PI3K_signaling_Subset
Day_14_PI3K_signaling_Subset$Day <- "Day_14"
Day_14_PI3K_signaling_Filtered <- dplyr::filter(Day_14_PI3K_signaling_Subset, variable == "avg_log2FC")


Day_28_PI3K_signaling <- lapply(Day_28, function(x) {
  DataFrame <- dplyr::filter(x, X %in% PI3K_signaling_genes)
})

Day_28_PI3K_signaling_Subset <- purrr::discard(Day_28_PI3K_signaling, ~any(nrow(.x) < 1))
Day_28_PI3K_signaling_Subset <- melt(Day_28_PI3K_signaling_Subset)
Day_28_PI3K_signaling_Subset
Day_28_PI3K_signaling_Subset$Day <- "Day_28"
Day_28_PI3K_signaling_Filtered <- dplyr::filter(Day_28_PI3K_signaling_Subset, variable == "avg_log2FC")

All_Days_PI3K_Signaling <- rbind(Day_3_PI3K_signaling_Filtered, Day_7_PI3K_signaling_Filtered,
                                Day_14_PI3K_signaling_Filtered, Day_28_PI3K_signaling_Filtered)

colnames(All_Days_PI3K_Signaling) <- c("Genes", "Measure", "Log2FC", "Subtype", "Day")

PI3K_signaling_boxplot <- ggplot2::ggplot(All_Days_PI3K_Signaling, aes(x = Day, y = Log2FC, fill = Subtype)) + 
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(position = position_dodge(0.2)) +
  theme_light() +
  theme_classic() +
  # scale_y_continuous(limits = c(-4, 2)) +
  ggtitle("PI3K Signaling") + 
  facet_wrap(~Subtype, axes = "all") + 
  scale_fill_manual(values = class_colors) +
  coord_flip()

###### SHH Signaling ######
Day_3_SHH_signaling <- lapply(Day_3, function(x) {
  Data_Frame <- dplyr::filter(x, X %in% SHH_signaling_genes)
})

Day_3_SHH_signaling_Subset <- purrr::discard(Day_3_SHH_signaling, ~any(nrow(.x) < 1))
Day_3_SHH_signaling_Subset <- melt(Day_3_SHH_signaling_Subset)
Day_3_SHH_signaling_Subset$Day <- "Day_03"
Day_3_SHH_signaling_Filtered <- dplyr::filter(Day_3_SHH_signaling_Subset, variable == "avg_log2FC")

Day_7_SHH_signaling <- lapply(Day_7, function(x) {
  DataFrame <- dplyr::filter(x, X %in% SHH_signaling_genes)
})

Day_7_SHH_signaling_Subset <- purrr::discard(Day_7_SHH_signaling, ~any(nrow(.x) < 1))
Day_7_SHH_signaling_Subset <- melt(Day_7_SHH_signaling_Subset)
Day_7_SHH_signaling_Subset
Day_7_SHH_signaling_Subset$Day <- "Day_07"
Day_7_SHH_signaling_Filtered <- dplyr::filter(Day_7_SHH_signaling_Subset, variable == "avg_log2FC")


Day_14_SHH_signaling <- lapply(Day_14, function(x) {
  DataFrame <- dplyr::filter(x, X %in% SHH_signaling_genes)
})

Day_14_SHH_signaling_Subset <- purrr::discard(Day_14_SHH_signaling, ~any(nrow(.x) < 1))
Day_14_SHH_signaling_Subset <- melt(Day_14_SHH_signaling_Subset)
Day_14_SHH_signaling_Subset
Day_14_SHH_signaling_Subset$Day <- "Day_14"
Day_14_SHH_signaling_Filtered <- dplyr::filter(Day_14_SHH_signaling_Subset, variable == "avg_log2FC")


Day_28_SHH_signaling <- lapply(Day_28, function(x) {
  DataFrame <- dplyr::filter(x, X %in% SHH_signaling_genes)
})

Day_28_SHH_signaling_Subset <- purrr::discard(Day_28_SHH_signaling, ~any(nrow(.x) < 1))
Day_28_SHH_signaling_Subset <- melt(Day_28_SHH_signaling_Subset)
Day_28_SHH_signaling_Subset
Day_28_SHH_signaling_Subset$Day <- "Day_28"
Day_28_SHH_signaling_Filtered <- dplyr::filter(Day_28_SHH_signaling_Subset, variable == "avg_log2FC")

All_Days_SHH_Signaling <- rbind(Day_3_SHH_signaling_Filtered, Day_7_SHH_signaling_Filtered,
                                Day_14_SHH_signaling_Filtered, Day_28_SHH_signaling_Filtered)

colnames(All_Days_SHH_Signaling) <- c("Genes", "Measure", "Log2FC", "Subtype", "Day")

SHH_signaling_boxplot <- ggplot2::ggplot(All_Days_SHH_Signaling, aes(x = Day, y = Log2FC, fill = Subtype)) + 
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(position = position_dodge(0.2)) +
  theme_light() +
  theme_classic() +
  # scale_y_continuous(limits = c(-4, 2)) +
  ggtitle("SHH Signaling") + 
  facet_wrap(~Subtype, axes = "all") + 
  scale_fill_manual(values = class_colors) +
  coord_flip()

###### mTOR Signaling ######
Day_3_mTOR_signaling <- lapply(Day_3, function(x) {
  Data_Frame <- dplyr::filter(x, X %in% mTOR_signaling_genes)
})

Day_3_mTOR_signaling_Subset <- purrr::discard(Day_3_mTOR_signaling, ~any(nrow(.x) < 1))
Day_3_mTOR_signaling_Subset <- melt(Day_3_mTOR_signaling_Subset)
Day_3_mTOR_signaling_Subset$Day <- "Day_03"
Day_3_mTOR_signaling_Filtered <- dplyr::filter(Day_3_mTOR_signaling_Subset, variable == "avg_log2FC")

Day_7_mTOR_signaling <- lapply(Day_7, function(x) {
  DataFrame <- dplyr::filter(x, X %in% mTOR_signaling_genes)
})

Day_7_mTOR_signaling_Subset <- purrr::discard(Day_7_mTOR_signaling, ~any(nrow(.x) < 1))
Day_7_mTOR_signaling_Subset <- melt(Day_7_mTOR_signaling_Subset)
Day_7_mTOR_signaling_Subset
Day_7_mTOR_signaling_Subset$Day <- "Day_07"
Day_7_mTOR_signaling_Filtered <- dplyr::filter(Day_7_mTOR_signaling_Subset, variable == "avg_log2FC")


Day_14_mTOR_signaling <- lapply(Day_14, function(x) {
  DataFrame <- dplyr::filter(x, X %in% mTOR_signaling_genes)
})

Day_14_mTOR_signaling_Subset <- purrr::discard(Day_14_mTOR_signaling, ~any(nrow(.x) < 1))
Day_14_mTOR_signaling_Subset <- melt(Day_14_mTOR_signaling_Subset)
Day_14_mTOR_signaling_Subset
Day_14_mTOR_signaling_Subset$Day <- "Day_14"
Day_14_mTOR_signaling_Filtered <- dplyr::filter(Day_14_mTOR_signaling_Subset, variable == "avg_log2FC")


Day_28_mTOR_signaling <- lapply(Day_28, function(x) {
  DataFrame <- dplyr::filter(x, X %in% mTOR_signaling_genes)
})

Day_28_mTOR_signaling_Subset <- purrr::discard(Day_28_mTOR_signaling, ~any(nrow(.x) < 1))
Day_28_mTOR_signaling_Subset <- melt(Day_28_mTOR_signaling_Subset)
Day_28_mTOR_signaling_Subset
Day_28_mTOR_signaling_Subset$Day <- "Day_28"
Day_28_mTOR_signaling_Filtered <- dplyr::filter(Day_28_mTOR_signaling_Subset, variable == "avg_log2FC")

All_Days_mTOR_Signaling <- rbind(Day_3_mTOR_signaling_Filtered, Day_7_mTOR_signaling_Filtered,
                                Day_14_mTOR_signaling_Filtered, Day_28_mTOR_signaling_Filtered)

colnames(All_Days_mTOR_Signaling) <- c("Genes", "Measure", "Log2FC", "Subtype", "Day")

mTOR_signaling_boxplot <- ggplot2::ggplot(All_Days_mTOR_Signaling, aes(x = Day, y = Log2FC, fill = Subtype)) + 
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(position = position_dodge(0.2)) +
  theme_light() +
  theme_classic() +
  # scale_y_continuous(limits = c(-4, 2)) +
  ggtitle("mTOR Signaling") + 
  facet_wrap(~Subtype, axes = "all") + 
  scale_fill_manual(values = class_colors) +
  coord_flip()

#### All Days #####
All_Days_Notch_Signaling_All_Only <- dplyr::filter(All_Days_Notch_Signaling, Subtype == "All")
All_Days_Wnt_Signaling_All_Only <- dplyr::filter(All_Days_Wnt_Signaling, Subtype == "All")
All_Days_TGF_beta_Signaling_All_Only <- dplyr::filter(All_Days_TGF_beta_Signaling, Subtype == "All")
All_Days_BMP_Signaling_All_Only <- dplyr::filter(All_Days_BMP_Signaling, Subtype == "All")
All_Days_PI3K_Signaling_All_Only <- dplyr::filter(All_Days_PI3K_Signaling, Subtype == "All")
All_Days_SHH_Signaling_All_Only <- dplyr::filter(All_Days_SHH_Signaling, Subtype == "All")
All_Days_mTOR_Signaling_All_Only <- dplyr::filter(All_Days_mTOR_Signaling, Subtype == "All")

write.csv(All_Days_Notch_Signaling_All_Only, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "All_Days_Notch_Signaling_All_Only_Significant.csv"))
write.csv(All_Days_Wnt_Signaling_All_Only, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "All_Days_Wnt_Signaling_All_Only_Significant.csv"))
write.csv(All_Days_TGF_beta_Signaling_All_Only, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "All_Days_TGF_beta_Signaling_All_Only_Significant.csv"))
write.csv(All_Days_BMP_Signaling_All_Only, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "All_Days_BMP_Signaling_All_Only_Significant.csv"))
write.csv(All_Days_PI3K_Signaling_All_Only, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "All_Days_PI3K_Signaling_All_Only_Significant.csv"))
write.csv(All_Days_SHH_Signaling_All_Only, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "All_Days_SHH_Signaling_All_Only_Significant.csv"))
write.csv(All_Days_mTOR_Signaling_All_Only, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "All_Days_mTOR_Signaling_All_Only_Significant.csv"))

#### Mean +- CI Over Time ####
Notch_Stats_Table <- Rmisc::summarySE(All_Days_Notch_Signaling_All_Only,
                                measurevar = "Log2FC",
                                groupvars = "Day")

Wnt_Stats_Table <- Rmisc::summarySE(All_Days_Wnt_Signaling_All_Only,
                                      measurevar = "Log2FC",
                                      groupvars = "Day")

TGF_beta_Stats_Table <- Rmisc::summarySE(All_Days_TGF_beta_Signaling_All_Only,
                                      measurevar = "Log2FC",
                                      groupvars = "Day")

BMP_Stats_Table <- Rmisc::summarySE(All_Days_BMP_Signaling_All_Only,
                                      measurevar = "Log2FC",
                                      groupvars = "Day")

PI3K_Stats_Table <- Rmisc::summarySE(All_Days_PI3K_Signaling_All_Only,
                                    measurevar = "Log2FC",
                                    groupvars = "Day")

SHH_Stats_Table <- Rmisc::summarySE(All_Days_SHH_Signaling_All_Only,
                                    measurevar = "Log2FC",
                                    groupvars = "Day")

mTOR_Stats_Table <- Rmisc::summarySE(All_Days_mTOR_Signaling_All_Only,
                                    measurevar = "Log2FC",
                                    groupvars = "Day")


write.csv(Notch_Stats_Table, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "Notch_Stats_Table_Significant.csv"))
write.csv(Wnt_Stats_Table, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "Wnt_Stats_Table_Significant.csv"))
write.csv(TGF_beta_Stats_Table, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "TGF_beta_Stats_Table_Significant.csv"))
write.csv(BMP_Stats_Table, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "BMP_Stats_Table_Significant.csv"))
write.csv(PI3K_Stats_Table, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "PI3K_Stats_Table_Significant.csv"))
write.csv(SHH_Stats_Table, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "SHH_Stats_Table_Significant.csv"))
write.csv(mTOR_Stats_Table, file = here("git", "blood_endothelial_project", "DE_lists", "Developmental_Pathway_DE_Subsets", "mTOR_Stats_Table_Significant.csv"))

