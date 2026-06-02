# Additional plots for Visium Analysis
# We are going to take the saved CDS object that we generated in 'Visium Workflow Human.R'

# Pipeline Overview:
# 1. Load packages and set project directory 
# 2. Read CDS and log normalize counts
# 3. Laod gene lists of interest and take the mean of counts
# 4. Save an updated colData
# 5. Make scatter plots

# --------------------------------------------------------------
# 1. Load packages and set working directory
# --------------------------------------------------------------

library(monocle3)
library(ggplot2)
library(dplyr)
library(nichenetr)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(scater)
library(patchwork)
library(readxl)
library(ggpubr)

# Set project directory
project_dir <- "/data/hps/assoc/private/chavkin_lab"
setwd(project_dir)

# --------------------------------------------------------------
# 2. Read CDS and log normalize counts
# --------------------------------------------------------------

cds <- load_monocle_objects(
  directory_path = "data/MI_Spatial/cds_objects/CDS_Kuppe_MI_Spatial_030426",
 )

# Log normalize the counts for visualization and store within the data assay of the cds
cds@assays@data$log_normalized <- normalized_counts(cds = cds)

# --------------------------------------------------------------
# 3. Load gene lists so we can take the mean of counts
# --------------------------------------------------------------

# I will read in the lists the same as the 'Visium Workflow Human.R' code,
# But I will then combine them into one object to convert to Ensembl IDs
Venous_Pseudotime_Genes <- read.csv("user/kford/git/blood_endothelial_project/DE_lists/MoransI_Top10/Venous_Pseudotime_Genes_v2.csv")
Arterial_Pseudotime_Genes <- read.csv("user/kford/git/blood_endothelial_project/DE_lists/MoransI_Top10/Arterial_Pseudotime_Genes_v2.csv")
Angiogenic_Pseudotime_Genes <- read.csv("user/kford/git/blood_endothelial_project/DE_lists/MoransI_Top10/Angiogenic_Pseudotime_Genes_v2.csv")
Mature_Pseudotime_Genes <- read.csv("user/kford/git/blood_endothelial_project/DE_lists/MoransI_Top10/Mature_Pseudotime_Genes_v2.csv")
Early_Down <- readxl::read_excel("user/kford/git/MI_Spatial/Supplementary_Files_for_Submission/Supplementary_File_2.xlsx", col_names = FALSE, sheet = "Unique Early Downregulated")
Early_Up <- readxl::read_excel("user/kford/git/MI_Spatial/Supplementary_Files_for_Submission/Supplementary_File_2.xlsx", col_names = FALSE, sheet = "Unique Early Upregulated")
Late_Down <- readxl::read_excel("user/kford/git/MI_Spatial/Supplementary_Files_for_Submission/Supplementary_File_2.xlsx", col_names = FALSE, sheet = "Unique Late Downregulated")
Late_Up <- readxl::read_excel("user/kford/git/MI_Spatial/Supplementary_Files_for_Submission/Supplementary_File_2.xlsx", col_names = FALSE, sheet = "Unique Late Upregulated")

Venous_Pseudotime_Genes$Human_Gene_Name <- Venous_Pseudotime_Genes$x %>% convert_mouse_to_human_symbols()
Venous_Pseudotime_Genes$Category <- "Venous"
Arterial_Pseudotime_Genes$Human_Gene_Name <- Arterial_Pseudotime_Genes$x %>% convert_mouse_to_human_symbols()
Arterial_Pseudotime_Genes$Category <- "Arterial"
Angiogenic_Pseudotime_Genes$Human_Gene_Name <- Angiogenic_Pseudotime_Genes$x %>% convert_mouse_to_human_symbols()
Angiogenic_Pseudotime_Genes$Category <- "Angiogenic"
Mature_Pseudotime_Genes$Human_Gene_Name <- Mature_Pseudotime_Genes$x %>% convert_mouse_to_human_symbols()
Mature_Pseudotime_Genes$Category <- "Mature"
Early_Down$Human_Gene_Name <- Early_Down$...1 %>% convert_mouse_to_human_symbols()
Early_Down$Category <- "Early_Down"
Early_Up$Human_Gene_Name <- Early_Up$...1 %>% convert_mouse_to_human_symbols()
Early_Up$Category <- "Early_Up"
Late_Down$Human_Gene_Name <- Late_Down$...1 %>% convert_mouse_to_human_symbols()
Late_Down$Category <- "Late_Down"
Late_Up$Human_Gene_Name <- Late_Up$...1 %>% convert_mouse_to_human_symbols()
Late_Up$Category <- "Late_Up"

Venous_Pseudotime_Genes <- Venous_Pseudotime_Genes[, 2:4]
Arterial_Pseudotime_Genes <- Arterial_Pseudotime_Genes[, 2:4]
Angiogenic_Pseudotime_Genes <- Angiogenic_Pseudotime_Genes[, 2:4]
Mature_Pseudotime_Genes <- Mature_Pseudotime_Genes[, 2:4]

colnames(Venous_Pseudotime_Genes) <- c("Mouse_Gene_Name", "Human_Gene_Name", "Category")
colnames(Arterial_Pseudotime_Genes) <- c("Mouse_Gene_Name", "Human_Gene_Name", "Category")
colnames(Angiogenic_Pseudotime_Genes) <- c("Mouse_Gene_Name", "Human_Gene_Name", "Category")
colnames(Mature_Pseudotime_Genes) <- c("Mouse_Gene_Name", "Human_Gene_Name", "Category")

colnames(Early_Down) <- c("Mouse_Gene_Name", "Human_Gene_Name", "Category")
colnames(Early_Up) <- c("Mouse_Gene_Name", "Human_Gene_Name", "Category")
colnames(Late_Down) <- c("Mouse_Gene_Name", "Human_Gene_Name", "Category")
colnames(Late_Up) <- c("Mouse_Gene_Name", "Human_Gene_Name", "Category")


my_list <- rbind(Venous_Pseudotime_Genes, Arterial_Pseudotime_Genes,
                 Angiogenic_Pseudotime_Genes, Mature_Pseudotime_Genes,
                 Early_Down, Early_Up, Late_Down, Late_Up)

my_list_2 <- na.omit(my_list)



Ensembl_IDs <- mapIds(org.Hs.eg.db, keys = my_list_2$Human_Gene_Name, keytype = "SYMBOL", column = "ENSEMBL")
my_list_2$Ensembl_IDs <- unname(unlist(Ensembl_IDs))

my_list_split <- split(my_list_2$Ensembl_IDs, my_list_2$Category)

# How to subset if needed. See this helpful forum! https://github.com/cole-trapnell-lab/monocle3/issues/636
cds_venous <- cds[rowData(cds) %>% subset(id %in% my_list_split$Venous) %>% row.names, ]
cds_arterial <- cds[rowData(cds) %>% subset(id %in% my_list_split$Arterial) %>% row.names, ]
cds_angiogenic <- cds[rowData(cds) %>% subset(id %in% my_list_split$Angiogenic) %>% row.names, ]
cds_mature <- cds[rowData(cds) %>% subset(id %in% my_list_split$Mature) %>% row.names, ]
cds_early_down <- cds[rowData(cds) %>% subset(id %in% my_list_split$Early_Down) %>% row.names, ]
cds_early_up <- cds[rowData(cds) %>% subset(id %in% my_list_split$Early_Up) %>% row.names, ]
cds_late_down <- cds[rowData(cds) %>% subset(id %in% my_list_split$Late_Down) %>% row.names, ]
cds_late_up <- cds[rowData(cds) %>% subset(id %in% my_list_split$Late_Up) %>% row.names, ]


# Save these lists as columns in the colData
colData(cds)$mean_counts_venous <- colMeans(cds_venous@assays@data$log_normalized)
colData(cds)$mean_counts_arterial <- colMeans(cds_arterial@assays@data$log_normalized)
colData(cds)$mean_counts_angiogenic <- colMeans(cds_angiogenic@assays@data$log_normalized)
colData(cds)$mean_counts_mature <- colMeans(cds_mature@assays@data$log_normalized)
colData(cds)$mean_counts_early_down <- colMeans(cds_early_down@assays@data$log_normalized)
colData(cds)$mean_counts_early_up <- colMeans(cds_early_up@assays@data$log_normalized)
colData(cds)$mean_counts_late_down <- colMeans(cds_late_down@assays@data$log_normalized)
colData(cds)$mean_counts_late_up <- colMeans(cds_late_up@assays@data$log_normalized)

# EC Markers: CDH5, PECAM1
cds_ec_markers <- cds[rowData(cds) %>% subset(id %in% c("ENSG00000179776", "ENSG00000261371")) %>% row.names, ]
colData(cds)$mean_counts_ec_markers <- colMeans(cds_ec_markers@assays@data$log_normalized)
colData(cds)$mean_counts_ec_markers[colData(cds)$mean_counts_ec_markers == 0] <- NA

cds_cdh5 <- cds[rowData(cds) %>% subset(id %in% "ENSG00000179776") %>% row.names, ]
colData(cds)$counts_cdh5 <- as.numeric(cds_cdh5@assays@data$log_normalized)
colData(cds)$counts_cdh5[colData(cds)$counts_cdh5 == 0] <- NA

cds_pecam1 <- cds[rowData(cds) %>% subset(id %in% "ENSG00000261371") %>% row.names, ]
colData(cds)$counts_pecam1 <- as.numeric(cds_pecam1@assays@data$log_normalized)
colData(cds)$counts_pecam1[colData(cds)$counts_pecam1 == 0] <- NA

# Fibrotic Markers: COL1A1 (ENSG00000108821), COL3A1 (ENSG00000168542), ACTA2 (ENSG00000107796), POSTN (ENSG00000133110)
cds_fibrotic_markers <- cds[rowData(cds) %>% subset(id %in% c("ENSG00000108821", "ENSG00000168542", "ENSG00000107796", "ENSG00000133110")) %>% row.names, ]
colData(cds)$mean_counts_fibrotic_markers <- colMeans(cds_fibrotic_markers@assays@data$log_normalized)
colData(cds)$mean_counts_fibrotic_markers[colData(cds)$mean_counts_fibrotic_markers == 0] <- NA

cds_col1a1 <- cds[rowData(cds) %>% subset(id %in% "ENSG00000108821") %>% row.names, ]
colData(cds)$counts_col1a1 <- as.numeric(cds_col1a1@assays@data$log_normalized)
colData(cds)$counts_col1a1[colData(cds)$counts_col1a1 == 0] <- NA

cds_col3a1 <- cds[rowData(cds) %>% subset(id %in% "ENSG00000168542") %>% row.names, ]
colData(cds)$counts_col3a1 <- as.numeric(cds_col3a1@assays@data$log_normalized)
colData(cds)$counts_col3a1[colData(cds)$counts_col3a1 == 0] <- NA

cds_acta2 <- cds[rowData(cds) %>% subset(id %in% "ENSG00000107796") %>% row.names, ]
colData(cds)$counts_acta2 <- as.numeric(cds_acta2@assays@data$log_normalized)
colData(cds)$counts_acta2[colData(cds)$counts_acta2 == 0] <- NA

cds_postn <- cds[rowData(cds) %>% subset(id %in% "ENSG00000133110") %>% row.names, ]
colData(cds)$counts_postn <- as.numeric(cds_postn@assays@data$log_normalized)
colData(cds)$counts_postn[colData(cds)$counts_postn == 0] <- NA

# Disease specific cardiomyocyte markers (ANKRD1, NPPD, MYH7)
cds_cm_disease_markers <- cds[rowData(cds) %>% subset(id %in% c("ENSG00000148677", "ENSG00000120937", "ENSG00000092054")) %>% row.names, ]
colData(cds)$mean_counts_cm_disease_markers <- colMeans(cds_cm_disease_markers@assays@data$log_normalized)
colData(cds)$mean_counts_cm_disease_markers[colData(cds)$mean_counts_cm_disease_markers == 0] <- NA

cds_ankrd1 <- cds[rowData(cds) %>% subset(id %in% "ENSG00000148677") %>% row.names, ]
colData(cds)$counts_ankrd1 <- as.numeric(cds_ankrd1@assays@data$log_normalized)
colData(cds)$counts_ankrd1[colData(cds)$counts_ankrd1 == 0] <- NA

cds_nppd <- cds[rowData(cds) %>% subset(id %in% "ENSG00000120937") %>% row.names, ]
colData(cds)$counts_nppd <- as.numeric(cds_nppd@assays@data$log_normalized)
colData(cds)$counts_nppd[colData(cds)$counts_nppd == 0] <- NA

cds_myh7 <- cds[rowData(cds) %>% subset(id %in% "ENSG00000092054") %>% row.names, ]
colData(cds)$counts_myh7 <- as.numeric(cds_myh7@assays@data$log_normalized)
colData(cds)$counts_myh7[colData(cds)$counts_myh7 == 0] <- NA

# Apoptotic Markers (CASP3, CASP9)
cds_apoptotic_markers <- cds[rowData(cds) %>% subset(id %in% c("ENSG00000164305", "ENSG00000132906")) %>% row.names, ]
colData(cds)$mean_counts_apoptotic_markers <- colMeans(cds_apoptotic_markers@assays@data$log_normalized)
colData(cds)$mean_counts_apoptotic_markers[colData(cds)$mean_counts_apoptotic_markers == 0] <- NA

cds_casp3 <- cds[rowData(cds) %>% subset(id %in% "ENSG00000164305") %>% row.names, ]
colData(cds)$counts_casp3 <- as.numeric(cds_casp3@assays@data$log_normalized)
colData(cds)$counts_casp3[colData(cds)$counts_casp3 == 0] <- NA

cds_casp9 <- cds[rowData(cds) %>% subset(id %in% "ENSG00000132906") %>% row.names, ]
colData(cds)$counts_casp9 <- as.numeric(cds_casp9@assays@data$log_normalized)
colData(cds)$counts_casp9[colData(cds)$counts_casp9 == 0] <- NA

# Tgfb1
cds_tgfb1 <- cds[rowData(cds) %>% subset(id %in% "ENSG00000105329") %>% row.names, ]
colData(cds)$counts_tgfb1 <- as.numeric(cds_tgfb1@assays@data$log_normalized)
colData(cds)$counts_tgfb1[colData(cds)$counts_tgfb1 == 0] <- NA

# --------------------------------------------------------------
# 4. Save the colData for additional plotting
# --------------------------------------------------------------

# Not updated with Tgfb1, did not run this line on 4/28
# write.csv(colData(cds), file = "data/MI_Spatial/colData/Kuppe_colData_cds_v4.csv")

# The scater package was critical for plotting. This tutorial was very helpful: https://www.singlecellcourse.org/scrna-seq-analysis-with-bioconductor.html
Venous_Scatter_EC <- ggcells(cds, aes(x = mean_counts_ec_markers, y = mean_counts_venous, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Venous (EC)") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw()

Arterial_Scatter_EC <- ggcells(cds, aes(x = mean_counts_ec_markers, y = mean_counts_arterial, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Arterial (EC)") +
  theme_bw()

Angiogenic_Scatter_EC <- ggcells(cds, aes(x = mean_counts_ec_markers, y = mean_counts_angiogenic, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Angiogenic (EC)") +
  theme_bw()

Mature_Scatter_EC <- ggcells(cds, aes(x = mean_counts_ec_markers, y = mean_counts_mature, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Mature (EC)") +
  theme_bw()

Early_Down_Scatter_EC <- ggcells(cds, aes(x = mean_counts_ec_markers, y = mean_counts_early_down, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Early Downregulated (EC)") +
  theme_bw()

Early_Up_Scatter_EC <- ggcells(cds, aes(x = mean_counts_ec_markers, y = mean_counts_early_up, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Early Upregulated (EC)") +
  theme_bw()

Late_Down_Scatter_EC <- ggcells(cds, aes(x = mean_counts_ec_markers, y = mean_counts_late_down, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Late Downregulated (EC)") +
  theme_bw()

Late_Up_Scatter_EC <- ggcells(cds, aes(x = mean_counts_ec_markers, y = mean_counts_late_up, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Late Upregulated (EC)") +
  theme_bw()

pdf(file = "user/kford/git/MI_Spatial/plots/Scater_Cell_Type_Dot_Plots.pdf", width = 10, height = 8)
Venous_Scatter_EC + Arterial_Scatter_EC + Angiogenic_Scatter_EC + Mature_Scatter_EC +
  patchwork::plot_layout(ncol = 2)
dev.off()

pdf(file = "user/kford/git/MI_Spatial/plots/Scater_Time_Dot_Plots.pdf", width = 10, height = 8)
Early_Down_Scatter_EC + Early_Up_Scatter_EC + Late_Down_Scatter_EC + Late_Up_Scatter_EC +
  patchwork::plot_layout(ncol = 2)
dev.off()

# --------------------------------------------------------------
# 5. Import file that was generated using code from Nick
# --------------------------------------------------------------

# Goal: Plot residuals
res_ecSFGE <- read.csv("data/MI_Spatial/Residuals/Kuppe/res_ecSFGE.csv")
dim(res_ecSFGE)
# [1] 61771    12

# Prepare colData for merging
colData <- colData(cds)
colData$X <- rownames(colData)

# Merge residuals with colData
colData_merged <- merge(colData, res_ecSFGE, by = "X", all = TRUE)

# Subtract 1) arterial residuals from venous and 2) late upregulated from downregulated 3) late upregulated residuals only
colData_merged$Arterial_Venous_Residuals <- colData_merged$arterial_res - colData_merged$venous_res
colData_merged$Late_Up_Down_Residuals <- colData_merged$late_up_res - colData_merged$late_down_res
colData_merged$Late_Up_Residuals <- colData_merged$late_up_res

# Add back to colData
colData(cds)$Arterial_Venous_Residuals <- colData_merged$Arterial_Venous_Residuals
colData(cds)$Late_Up_Down_Residuals <- colData_merged$Late_Up_Down_Residuals
colData(cds)$Late_Up_Residuals <- colData_merged$Late_Up_Residuals

# Also calculate Arterial-Venous Mean Counts here
colData_merged$Arterial_Venous_Enrichment <- colData_merged$mean_counts_arterial - colData_merged$mean_counts_venous
colData(cds)$Arterial_Venous_Enrichment <- colData_merged$Arterial_Venous_Enrichment



COL1A1_Scatter <- ggcells(cds, aes(x = counts_col1a1, y = Arterial_Venous_Residuals, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("COL1A1") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized COL1A1 Counts", y = "Arterial-Venous Residuals")

COL3A1_Scatter <- ggcells(cds, aes(x = counts_col3a1, y = Arterial_Venous_Residuals, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("COL3A1") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized COL3A1 Counts", y = "Arterial-Venous Residuals")

ACTA2_Scatter <- ggcells(cds, aes(x = counts_acta2, y = Arterial_Venous_Residuals, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("ACTA2") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized ACTA2 Counts", y = "Arterial-Venous Residuals")

# Try cutting off the top and bottom quartile (keep IQR) -- will visualize both
cds_COL1A1_subset <- cds[, colData(cds) %>% subset(counts_col1a1 >= quantile(counts_col1a1, 0.25, na.rm = TRUE) & counts_col1a1 <= quantile(counts_col1a1, 0.75, na.rm = TRUE)) %>% row.names]
cds_COL3A1_subset <- cds[, colData(cds) %>% subset(counts_col3a1 >= quantile(counts_col3a1, 0.25, na.rm = TRUE) & counts_col3a1 <= quantile(counts_col3a1, 0.75, na.rm = TRUE)) %>% row.names]
cds_ACTA2_subset <- cds[, colData(cds) %>% subset(counts_acta2 >= quantile(counts_acta2, 0.25, na.rm = TRUE) & counts_acta2 <= quantile(counts_acta2, 0.75, na.rm = TRUE)) %>% row.names]
cds_POSTN_subset <- cds[, colData(cds) %>% subset(counts_postn >= quantile(counts_postn, 0.25, na.rm = TRUE) & counts_postn <= quantile(counts_postn, 0.75, na.rm = TRUE)) %>% row.names]

cds_ANKRD1_subset <- cds[, colData(cds) %>% subset(counts_ankrd1 >= quantile(counts_ankrd1, 0.25, na.rm = TRUE) & counts_ankrd1 <= quantile(counts_ankrd1, 0.75, na.rm = TRUE)) %>% row.names]
cds_NPPD_subset <- cds[, colData(cds) %>% subset(counts_nppd >= quantile(counts_nppd, 0.25, na.rm = TRUE) & counts_nppd <= quantile(counts_nppd, 0.75, na.rm = TRUE)) %>% row.names]
cds_MYH7_subset <- cds[, colData(cds) %>% subset(counts_myh7 >= quantile(counts_myh7, 0.25, na.rm = TRUE) & counts_myh7 <= quantile(counts_myh7, 0.75, na.rm = TRUE)) %>% row.names]

cds_CASP3_subset <- cds[, colData(cds) %>% subset(counts_casp3 >= quantile(counts_casp3, 0.25, na.rm = TRUE) & counts_casp3 <= quantile(counts_casp3, 0.75, na.rm = TRUE)) %>% row.names]
cds_CASP9_subset <- cds[, colData(cds) %>% subset(counts_casp9 >= quantile(counts_casp9, 0.25, na.rm = TRUE) & counts_casp9 <= quantile(counts_casp9, 0.75, na.rm = TRUE)) %>% row.names]


POSTN_Scatter <- ggcells(cds, aes(x = counts_postn, y = Arterial_Venous_Residuals, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  # geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm", alpha = 0.2) + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("POSTN") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.title = element_text(size = 14, colour = "black", face = "plain"),
        plot.title = element_text(size = 16, colour = "black", face = "italic"), legend.position = "bottom", 
        legend.text = element_text(size = 14)) +
  labs(x = "Log Normalized Counts", y = "Arterial-Venous Residuals")

POSTN_Scatter_Subset <- ggcells(cds_POSTN_subset, aes(x = counts_postn, y = Arterial_Venous_Residuals, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  # geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm", alpha = 0.2) + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("POSTN") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text = element_text(size = 14, colour = "black"),
        title = element_text(size = 16, colour = "black")) +
  guides(colour = "none") + 
  labs(x = "Log Normalized POSTN Counts (IQR)", y = "Arterial-Venous Residuals")

pdf(file = "user/kford/git/MI_Spatial/plots/Scater_POSTN_Dot_Plots_Arterial-Venous_Residuals.pdf", width = 10, height = 8)
POSTN_Scatter + POSTN_Scatter_Subset + patchwork::plot_layout(ncol = 2)
dev.off()

pdf(file = "user/kford/git/MI_Spatial/plots/Scater_POSTN_Dot_Plots_Arterial-Venous_Residuals_Main_Figure_All.pdf", width = 5.5, height = 7)
POSTN_Scatter
dev.off()

pdf(file = "user/kford/git/MI_Spatial/plots/Scater_POSTN_Dot_Plots_Arterial-Venous_Residuals_Main_Figure.pdf", width = 5, height = 7)
POSTN_Scatter_Subset 
dev.off()
  
pdf(file = "user/kford/git/MI_Spatial/plots/Scater_Fibrosis_Dot_Plots.pdf", width = 10, height = 8)
COL1A1_Scatter + COL3A1_Scatter + ACTA2_Scatter + POSTN_Scatter +
  patchwork::plot_layout(ncol = 2)
dev.off()

CASP3_Scatter <- ggcells(cds, aes(x = counts_casp3, y = Arterial_Venous_Residuals, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  # geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm", alpha = 0.2) + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("CASP3") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.title = element_text(size = 14, colour = "black", face = "plain"),
        plot.title = element_text(size = 16, colour = "black", face = "italic"), legend.position = "bottom", 
        legend.text = element_text(size = 14)) +
  labs(x = "Log Normalized Counts", y = "Arterial-Venous Residuals")

TGFB1_Scatter <- ggcells(cds, aes(x = counts_tgfb1, y = Arterial_Venous_Residuals, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  # geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm", alpha = 0.2) + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("TGFB1") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.title = element_text(size = 14, colour = "black", face = "plain"),
        plot.title = element_text(size = 16, colour = "black", face = "italic"), legend.position = "bottom", 
        legend.text = element_text(size = 14)) +
  labs(x = "Log Normalized Counts", y = "Arterial-Venous Residuals")

# Also do late up/down
POSTN_Scatter_Late_Up_Down <- ggcells(cds, aes(x = counts_postn, y = Late_Up_Down_Residuals, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("POSTN") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none") + 
  labs(x = "Log Normalized POSTN Counts", y = "Late Up-Down Residuals")

POSTN_Scatter_Subset_Late_Up_Down <- ggcells(cds_POSTN_subset, aes(x = counts_postn, y = Late_Up_Down_Residuals, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("POSTN") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized POSTN Counts (25th to 75th Percentile)", y = "Late Up-Down Residuals")

pdf(file = "user/kford/git/MI_Spatial/plots/Scater_POSTN_Dot_Plots_Late_Up_Down_Residuals.pdf", width = 10, height = 8)
POSTN_Scatter_Late_Up_Down + POSTN_Scatter_Subset_Late_Up_Down + patchwork::plot_layout(ncol = 2)
dev.off()

# Also do just upregulated residuals 
POSTN_Scatter_Late_Up_Residuals <- ggcells(cds, aes(x = counts_postn, y = Late_Up_Residuals, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("POSTN") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none") + 
  labs(x = "Log Normalized POSTN Counts", y = "Late Upregulated Residuals")

POSTN_Scatter_Late_Up_Residuals_Subset <- ggcells(cds_POSTN_subset, aes(x = counts_postn, y = Late_Up_Residuals, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("POSTN") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized POSTN Counts (25th to 75th Percentile)", y = "Late Upregulated Residuals")

pdf(file = "user/kford/git/MI_Spatial/plots/Scater_POSTN_Dot_Plots_Late_Up_Residuals.pdf", width = 10, height = 8)
POSTN_Scatter_Late_Up_Residuals + POSTN_Scatter_Late_Up_Residuals_Subset + patchwork::plot_layout(ncol = 2)
dev.off()

# Also do arterial-venous counts
POSTN_Scatter_Arterial_Venous_Enrichment <- ggcells(cds, aes(x = counts_postn, y = Arterial_Venous_Enrichment, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("POSTN") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank(), legend.position = "none") + 
  labs(x = "Log Normalized POSTN Counts", y = "Arterial-Venous Mean Counts")

POSTN_Scatter_Arterial_Venous_Enrichment_Subset <- ggcells(cds_POSTN_subset, aes(x = counts_postn, y = Arterial_Venous_Enrichment, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("POSTN") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized POSTN Counts (25th to 75th Percentile)", y = "Arterial-Venous Mean Counts")

POSTN_Scatter_Arterial_Venous_Enrichment + POSTN_Scatter_Arterial_Venous_Enrichment_Subset + patchwork::plot_layout(ncol = 2)


# Disease related CM genes
Disease_CM_Scatter <- ggcells(cds, aes(x = mean_counts_cm_disease_markers, y = Arterial_Venous_Residuals, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Disease-Specific Cardiomyocyte Genes") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized Counts from Disease-Specific Cardiomyocyte Genes", y = "Arterial-Venous Residuals")

# Apoptotic genes
Apoptotic_Scatter <- ggcells(cds, aes(x = mean_counts_apoptotic_markers, y = Arterial_Venous_Residuals, colour = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")))) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Apoptotic Markers") +
  # stat_regline_equation(label.x = 1.0, label.y = 0.1, position = position_dodge2(width = 0.2, padding = 0.2)) +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized CASP3 and CASP9 Counts", y = "Arterial-Venous Residuals")


Late_Up_Down_Residuals_Scatter_EC <- ggcells(cds, aes(x = mean_counts_ec_markers, y = Late_Up_Down_Residuals, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Late Up-Down Residuals") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized EC Markers", y = "Late Up-Down Residuals")

Late_Up_Residuals_Scatter_EC <- ggcells(cds, aes(x = mean_counts_ec_markers, y = Late_Up_Residuals, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Late Up Residuals") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized EC Markers", y = "Late Upregulated Residuals")

Arterial_Venous_Expression_Scatter_EC <- ggcells(cds, aes(x = mean_counts_ec_markers, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized EC Markers") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized EC Markers", y = "Arterial-Venous Mean Counts")

Arterial_Venous_Expression_Scatter_Fibrosis <- ggcells(cds, aes(x = mean_counts_fibrotic_markers, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized Fibrotic Markers") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized Fibrotic Markers", y = "Arterial-Venous Mean Counts")

Arterial_Venous_Expression_Scatter_POSTN <- ggcells(cds, aes(x = counts_postn, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  # geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized POSTN Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized POSTN Expression", y = "Arterial-Venous Mean Counts")

Arterial_Venous_Expression_Scatter_POSTN_Subset <- ggcells(cds_POSTN_subset, aes(x = counts_postn, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized POSTN Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  # stat_regline_equation() + had this in here to confirm equations below
  labs(x = "Log Normalized POSTN Expression (25th to 75th Percentile)", y = "Arterial-Venous Mean Counts")



pdf(file = "user/kford/git/MI_Spatial/plots/Scater_POSTN_Dot_Plots_Arterial_Venous_Expression.pdf", width = 10, height = 8)
Arterial_Venous_Expression_Scatter_POSTN + Arterial_Venous_Expression_Scatter_POSTN_Subset + patchwork::plot_layout(ncol = 2)
dev.off()

Arterial_Venous_Expression_Scatter_COL3A1 <- ggcells(cds, aes(x = counts_col3a1, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized COL3A1 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized COL3A1 Expression", y = "Arterial-Venous Mean Counts")

Arterial_Venous_Expression_Scatter_COL3A1_Subset <- ggcells(cds_COL3A1_subset, aes(x = counts_col3a1, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized COL3A1 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized COL3A1 Expression (25th to 75th Percentile)", y = "Arterial-Venous Mean Counts")

Arterial_Venous_Expression_Scatter_COL3A1 + Arterial_Venous_Expression_Scatter_COL3A1_Subset + patchwork::plot_layout(ncol = 2)

Arterial_Venous_Expression_Scatter_COL1A1 <- ggcells(cds, aes(x = counts_col1a1, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized COL1A1 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized COL1A1 Expression", y = "Arterial-Venous Mean Counts")

Arterial_Venous_Expression_Scatter_COL1A1_Subset <- ggcells(cds_COL1A1_subset, aes(x = counts_col1a1, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized COL1A1 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized COL1A1 Expression (25th to 75th Percentile)", y = "Arterial-Venous Mean Counts")

Arterial_Venous_Expression_Scatter_COL1A1 + Arterial_Venous_Expression_Scatter_COL1A1_Subset + patchwork::plot_layout(ncol = 2)

Arterial_Venous_Expression_Scatter_ACTA2 <- ggcells(cds, aes(x = counts_acta2, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized ACTA2 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized ACTA2 Expression", y = "Arterial-Venous Mean Counts")

Arterial_Venous_Expression_Scatter_ACTA2_Subset <- ggcells(cds_ACTA2_subset, aes(x = counts_acta2, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized ACTA2 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized ACTA2 Expression (25th to 75th Percentile)", y = "Arterial-Venous Mean Counts")

Arterial_Venous_Expression_Scatter_ACTA2 + Arterial_Venous_Expression_Scatter_ACTA2_Subset + patchwork::plot_layout(ncol = 2)

pdf(file = "user/kford/git/MI_Spatial/plots/Fibrotic_Genes_Dot_Plots_Arterial_Venous_Expression.pdf", width = 10, height = 8)
Arterial_Venous_Expression_Scatter_COL1A1_Subset + Arterial_Venous_Expression_Scatter_COL3A1_Subset + 
  Arterial_Venous_Expression_Scatter_ACTA2_Subset + Arterial_Venous_Expression_Scatter_POSTN_Subset +
  patchwork::plot_layout(ncol = 2)
dev.off()



Arterial_Venous_Expression_Scatter_CM_Disease <- ggcells(cds, aes(x = mean_counts_cm_disease_markers, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized CM Disease Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized CM Disease Expression", y = "Arterial-Venous Mean Counts")

colData(cds)


Arterial_Venous_Expression_Scatter_ANKRD1_Subset <- ggcells(cds_ANKRD1_subset, aes(x = counts_ankrd1, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized ANKRD1 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized ANKRD1 Expression (25th to 75th Percentile)", y = "Arterial-Venous Mean Counts")


Arterial_Venous_Expression_Scatter_NPPD_Subset <- ggcells(cds_NPPD_subset, aes(x = counts_nppd, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized NPPD Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized NPPD Expression (25th to 75th Percentile)", y = "Arterial-Venous Mean Counts")


Arterial_Venous_Expression_Scatter_MYH7_Subset <- ggcells(cds_MYH7_subset, aes(x = counts_myh7, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized MYH7 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized MYH7 Expression (25th to 75th Percentile)", y = "Arterial-Venous Mean Counts")


pdf(file = "user/kford/git/MI_Spatial/plots/Cardiomyocyte_Disease_Genes_Dot_Plots_Arterial_Venous_Expression.pdf", width = 10, height = 8)
Arterial_Venous_Expression_Scatter_ANKRD1_Subset + Arterial_Venous_Expression_Scatter_NPPD_Subset + 
  Arterial_Venous_Expression_Scatter_MYH7_Subset + patchwork::plot_layout(ncol = 2)
dev.off()


Arterial_Venous_Residuals_Scatter_ANKRD1_Subset <- ggcells(cds_ANKRD1_subset, aes(x = counts_ankrd1, y = Arterial_Venous_Residuals, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial-Venous Residuals by Normalized ANKRD1 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized ANKRD1 Expression (25th to 75th Percentile)", y = "Arterial-Venous Residuals")


Arterial_Venous_Residuals_Scatter_NPPD_Subset <- ggcells(cds_NPPD_subset, aes(x = counts_nppd, y = Arterial_Venous_Residuals, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial Venous Residuals by Normalized NPPD Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized NPPD Expression (25th to 75th Percentile)", y = "Arterial-Venous Residuals")


Arterial_Venous_Residuals_Scatter_MYH7_Subset <- ggcells(cds_MYH7_subset, aes(x = counts_myh7, y = Arterial_Venous_Residuals, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial Venous Residuals by Normalized MYH7 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized MYH7 Expression (25th to 75th Percentile)", y = "Arterial-Venous Residuals")

pdf(file = "user/kford/git/MI_Spatial/plots/Cardiomyocyte_Disease_Genes_Dot_Plots_Arterial_Venous_Residuals.pdf", width = 10, height = 8)
Arterial_Venous_Residuals_Scatter_ANKRD1_Subset + Arterial_Venous_Residuals_Scatter_NPPD_Subset +
  Arterial_Venous_Residuals_Scatter_MYH7_Subset + patchwork::plot_layout(ncol = 2)
dev.off()

Arterial_Venous_Expression_Scatter_CASP3_Subset <- ggcells(cds_CASP3_subset, aes(x = counts_casp3, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized CASP3 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized CASP3 Expression (25th to 75th Percentile)", y = "Arterial-Venous Mean Counts")

Arterial_Venous_Expression_Scatter_CASP9_Subset <- ggcells(cds_CASP9_subset, aes(x = counts_casp9, y = Arterial_Venous_Enrichment, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial Mean Counts - Venous Mean Counts by Normalized CASP9 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized CASP9 Expression (25th to 75th Percentile)", y = "Arterial-Venous Mean Counts")

pdf(file = "user/kford/git/MI_Spatial/plots/Apoptotic_Genes_Dot_Plots_Arterial_Venous_Expression.pdf", width = 10, height = 8)
Arterial_Venous_Expression_Scatter_CASP3_Subset + Arterial_Venous_Expression_Scatter_CASP9_Subset + patchwork::plot_layout(ncol = 2)
dev.off()

Arterial_Venous_Residuals_Scatter_CASP3_Subset <- ggcells(cds_CASP3_subset, aes(x = counts_casp3, y = Arterial_Venous_Residuals, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial-Venous Residuals by Normalized CASP3 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized CASP3 Expression (25th to 75th Percentile)", y = "Arterial-Venous Residuals")

Arterial_Venous_Residuals_Scatter_CASP9_Subset <- ggcells(cds_CASP9_subset, aes(x = counts_casp9, y = Arterial_Venous_Residuals, colour = sample_label)) + 
  geom_point(alpha = 0.01) + 
  geom_smooth(method = "lm") + 
  # coord_cartesian(xlim = c(0, 1.3), ylim = c(0, 0.5)) +
  # ggtitle("Arterial Venous Residuals by Normalized CASP9 Expression") +
  theme_bw() +
  theme(legend.title = element_blank()) + 
  labs(x = "Log Normalized CASP9 Expression (25th to 75th Percentile)", y = "Arterial-Venous Residuals")

pdf(file = "user/kford/git/MI_Spatial/plots/Apoptotic_Genes_Dot_Plots_Arterial_Venous_Residuals.pdf", width = 10, height = 8)
Arterial_Venous_Residuals_Scatter_CASP3_Subset + Arterial_Venous_Residuals_Scatter_CASP9_Subset + patchwork::plot_layout(ncol = 2)
dev.off()


#### Stats ####
##### All (Not IQR) #####
cds_ctrl <- cds[, colData(cds) %>% subset(sample_label == "CTRL") %>% row.names]
cds_rz <- cds[, colData(cds) %>% subset(sample_label == "RZ") %>% row.names]
cds_bz <- cds[, colData(cds) %>% subset(sample_label == "BZ") %>% row.names]
cds_iz <- cds[, colData(cds) %>% subset(sample_label == "IZ") %>% row.names]
cds_fz <- cds[, colData(cds) %>% subset(sample_label == "FZ") %>% row.names]

###### Enrichment ######
summary(lm(colData(cds_ctrl)$Arterial_Venous_Enrichment ~ colData(cds_ctrl)$counts_postn))
# Call:
#   lm(formula = colData(cds_ctrl)$Arterial_Venous_Enrichment ~ colData(cds_ctrl)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.145680 -0.035444  0.004282  0.035422  0.176161 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)    
# (Intercept)                    -0.200316   0.003615 -55.415   <2e-16 ***
#   colData(cds_ctrl)$counts_postn -0.001924   0.009969  -0.193    0.847    
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 0.05283 on 1409 degrees of freedom
# (10305 observations deleted due to missingness)
# Multiple R-squared:  2.644e-05,	Adjusted R-squared:  -0.0006833 
# F-statistic: 0.03725 on 1 and 1409 DF,  p-value: 0.847

summary(lm(colData(cds_rz)$Arterial_Venous_Enrichment ~ colData(cds_rz)$counts_postn))
# Call:
#   lm(formula = colData(cds_rz)$Arterial_Venous_Enrichment ~ colData(cds_rz)$counts_postn)
# 
# Residuals:
#   Min       1Q   Median       3Q      Max 
# -0.14993 -0.03530  0.00358  0.03462  0.17866 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)    
# (Intercept)                  -0.201995   0.002167 -93.204   <2e-16 ***
#   colData(cds_rz)$counts_postn  0.005134   0.003811   1.347    0.178    
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 0.05322 on 2485 degrees of freedom
# (16012 observations deleted due to missingness)
# Multiple R-squared:  0.0007297,	Adjusted R-squared:  0.0003276 
# F-statistic: 1.815 on 1 and 2485 DF,  p-value: 0.1781

summary(lm(colData(cds_bz)$Arterial_Venous_Enrichment ~ colData(cds_bz)$counts_postn))
# Call:
#   lm(formula = colData(cds_bz)$Arterial_Venous_Enrichment ~ colData(cds_bz)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.159533 -0.035482  0.003682  0.033963  0.175858 
# 
# Coefficients:
#   Estimate Std. Error  t value Pr(>|t|)    
# (Intercept)                  -0.200979   0.001713 -117.342   <2e-16 ***
#   colData(cds_bz)$counts_postn -0.002604   0.004713   -0.553    0.581    
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 0.0531 on 3816 degrees of freedom
# (7628 observations deleted due to missingness)
# Multiple R-squared:  7.999e-05,	Adjusted R-squared:  -0.000182 
# F-statistic: 0.3053 on 1 and 3816 DF,  p-value: 0.5806

summary(lm(colData(cds_iz)$Arterial_Venous_Enrichment ~ colData(cds_iz)$counts_postn))
# Call:
#   lm(formula = colData(cds_iz)$Arterial_Venous_Enrichment ~ colData(cds_iz)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.166711 -0.034805  0.003436  0.034627  0.189227 
# 
# Coefficients:
#   Estimate Std. Error  t value Pr(>|t|)    
# (Intercept)                  -0.2018545  0.0008193 -246.375   <2e-16 ***
#   colData(cds_iz)$counts_postn  0.0002008  0.0008982    0.224    0.823    
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 0.05321 on 22946 degrees of freedom
# (8885 observations deleted due to missingness)
# Multiple R-squared:  2.179e-06,	Adjusted R-squared:  -4.14e-05 
# F-statistic: 0.04999 on 1 and 22946 DF,  p-value: 0.8231

summary(lm(colData(cds_fz)$Arterial_Venous_Enrichment ~ colData(cds_fz)$counts_postn))
# Call:
#   lm(formula = colData(cds_fz)$Arterial_Venous_Enrichment ~ colData(cds_fz)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.169170 -0.034500  0.003313  0.034461  0.195484 
# 
# Coefficients:
#   Estimate Std. Error  t value Pr(>|t|)    
# (Intercept)                  -0.201995   0.001335 -151.256   <2e-16 ***
#   colData(cds_fz)$counts_postn  0.001237   0.001895    0.652    0.514    
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 0.05343 on 10603 degrees of freedom
# (8720 observations deleted due to missingness)
# Multiple R-squared:  4.015e-05,	Adjusted R-squared:  -5.416e-05 
# F-statistic: 0.4257 on 1 and 10603 DF,  p-value: 0.5141

###### Residuals ######
summary(lm(colData(cds_ctrl)$Arterial_Venous_Residuals ~ colData(cds_ctrl)$counts_postn))
# Call:
#   lm(formula = colData(cds_ctrl)$Arterial_Venous_Residuals ~ colData(cds_ctrl)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.122658 -0.019914  0.001979  0.022907  0.102738 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)
# (Intercept)                    -0.002183   0.002766  -0.789     0.43
# colData(cds_ctrl)$counts_postn  0.001608   0.007483   0.215     0.83
# 
# Residual standard error: 0.0336 on 905 degrees of freedom
# (10809 observations deleted due to missingness)
# Multiple R-squared:  5.102e-05,	Adjusted R-squared:  -0.001054 
# F-statistic: 0.04617 on 1 and 905 DF,  p-value: 0.8299

summary(lm(colData(cds_rz)$Arterial_Venous_Residuals ~ colData(cds_rz)$counts_postn))
# Call:
#   lm(formula = colData(cds_rz)$Arterial_Venous_Residuals ~ colData(cds_rz)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.175630 -0.020446  0.002509  0.023581  0.113176 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)
# (Intercept)                   0.0006241  0.0017389   0.359    0.720
# colData(cds_rz)$counts_postn -0.0025033  0.0030478  -0.821    0.412
# 
# Residual standard error: 0.0346 on 1633 degrees of freedom
# (16864 observations deleted due to missingness)
# Multiple R-squared:  0.000413,	Adjusted R-squared:  -0.0001992 
# F-statistic: 0.6746 on 1 and 1633 DF,  p-value: 0.4116

summary(lm(colData(cds_bz)$Arterial_Venous_Residuals ~ colData(cds_bz)$counts_postn))
# Call:
#   lm(formula = colData(cds_bz)$Arterial_Venous_Residuals ~ colData(cds_bz)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.148606 -0.021889  0.002913  0.023962  0.117230 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)   
# (Intercept)                   0.004107   0.001433   2.867  0.00418 **
#   colData(cds_bz)$counts_postn -0.011721   0.003923  -2.988  0.00284 **
#   ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 0.0362 on 2543 degrees of freedom
# (8901 observations deleted due to missingness)
# Multiple R-squared:  0.003498,	Adjusted R-squared:  0.003106 
# F-statistic: 8.927 on 1 and 2543 DF,  p-value: 0.002836

summary(lm(colData(cds_iz)$Arterial_Venous_Residuals ~ colData(cds_iz)$counts_postn))
# Call:
#   lm(formula = colData(cds_iz)$Arterial_Venous_Residuals ~ colData(cds_iz)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.246217 -0.021057  0.002258  0.023364  0.132337 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)
# (Intercept)                   0.0001005  0.0006528   0.154    0.878
# colData(cds_iz)$counts_postn -0.0001424  0.0007151  -0.199    0.842
# 
# Residual standard error: 0.03461 on 15314 degrees of freedom
# (16517 observations deleted due to missingness)
# Multiple R-squared:  2.589e-06,	Adjusted R-squared:  -6.271e-05 
# F-statistic: 0.03965 on 1 and 15314 DF,  p-value: 0.8422

summary(lm(colData(cds_fz)$Arterial_Venous_Residuals ~ colData(cds_fz)$counts_postn))
# Call:
#   lm(formula = colData(cds_fz)$Arterial_Venous_Residuals ~ colData(cds_fz)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.155899 -0.021402  0.002344  0.023354  0.141004 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)
# (Intercept)                   0.0008803  0.0010489   0.839    0.401
# colData(cds_fz)$counts_postn -0.0012486  0.0014902  -0.838    0.402
# 
# Residual standard error: 0.03462 on 7122 degrees of freedom
# (12201 observations deleted due to missingness)
# Multiple R-squared:  9.856e-05,	Adjusted R-squared:  -4.184e-05 
# F-statistic: 0.702 on 1 and 7122 DF,  p-value: 0.4021

##### IQR #####
cds_POSTN_subset_ctrl <- cds_POSTN_subset[, colData(cds_POSTN_subset) %>% subset(sample_label == "CTRL") %>% row.names]
cds_POSTN_subset_rz <- cds_POSTN_subset[, colData(cds_POSTN_subset) %>% subset(sample_label == "RZ") %>% row.names]
cds_POSTN_subset_bz <- cds_POSTN_subset[, colData(cds_POSTN_subset) %>% subset(sample_label == "BZ") %>% row.names]
cds_POSTN_subset_iz <- cds_POSTN_subset[, colData(cds_POSTN_subset) %>% subset(sample_label == "IZ") %>% row.names]
cds_POSTN_subset_fz <- cds_POSTN_subset[, colData(cds_POSTN_subset) %>% subset(sample_label == "FZ") %>% row.names]

###### Enrichment ######
summary(lm(colData(cds_POSTN_subset_ctrl)$Arterial_Venous_Enrichment ~ colData(cds_POSTN_subset_ctrl)$counts_postn))
# Call:
#   lm(formula = colData(cds_POSTN_subset_ctrl)$Arterial_Venous_Enrichment ~ 
#        colData(cds_POSTN_subset_ctrl)$counts_postn)
# 
# Residuals:
#       Min        1Q    Median        3Q       Max 
# -0.147365 -0.033173  0.003597  0.037136  0.153454 
# 
# Coefficients:
#                                             Estimate Std. Error t value Pr(>|t|)    
# (Intercept)                                 -0.22348    0.01246 -17.938   <2e-16 ***
#   colData(cds_POSTN_subset_ctrl)$counts_postn  0.03711    0.02336   1.589    0.113    
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 0.05411 on 319 degrees of freedom
# Multiple R-squared:  0.007849,	Adjusted R-squared:  0.004739 
# F-statistic: 2.524 on 1 and 319 DF,  p-value: 0.1131



summary(lm(colData(cds_POSTN_subset_rz)$Arterial_Venous_Enrichment ~ colData(cds_POSTN_subset_rz)$counts_postn))
# Call:
#   lm(formula = colData(cds_POSTN_subset_rz)$Arterial_Venous_Enrichment ~ 
#        colData(cds_POSTN_subset_rz)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.140607 -0.034699  0.003263  0.033586  0.178796 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)    
# (Intercept)                               -0.203831   0.005653 -36.059   <2e-16 ***
#   colData(cds_POSTN_subset_rz)$counts_postn  0.008443   0.009158   0.922    0.357    
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 0.05249 on 1253 degrees of freedom
# Multiple R-squared:  0.0006778,	Adjusted R-squared:  -0.0001197 
# F-statistic: 0.8499 on 1 and 1253 DF,  p-value: 0.3568

summary(lm(colData(cds_POSTN_subset_bz)$Arterial_Venous_Enrichment ~ colData(cds_POSTN_subset_bz)$counts_postn))
# 
# Call:
#   lm(formula = colData(cds_POSTN_subset_bz)$Arterial_Venous_Enrichment ~ 
#        colData(cds_POSTN_subset_bz)$counts_postn)
# 
# Residuals:
#   Min       1Q   Median       3Q      Max 
# -0.14734 -0.03488  0.00562  0.03563  0.17216 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)    
# (Intercept)                               -0.199263   0.007006 -28.442   <2e-16 ***
#   colData(cds_POSTN_subset_bz)$counts_postn -0.008611   0.012375  -0.696    0.487    
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 0.05471 on 1019 degrees of freedom
# Multiple R-squared:  0.0004749,	Adjusted R-squared:  -0.0005059 
# F-statistic: 0.4842 on 1 and 1019 DF,  p-value: 0.4867

summary(lm(colData(cds_POSTN_subset_iz)$Arterial_Venous_Enrichment ~ colData(cds_POSTN_subset_iz)$counts_postn))
# Call:
#   lm(formula = colData(cds_POSTN_subset_iz)$Arterial_Venous_Enrichment ~ 
#        colData(cds_POSTN_subset_iz)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.162045 -0.034894  0.003601  0.035107  0.183544 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)    
# (Intercept)                               -2.016e-01  2.148e-03 -93.854   <2e-16 ***
#   colData(cds_POSTN_subset_iz)$counts_postn -7.467e-05  3.089e-03  -0.024    0.981    
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 0.05341 on 10799 degrees of freedom
# Multiple R-squared:  5.413e-08,	Adjusted R-squared:  -9.255e-05 
# F-statistic: 0.0005846 on 1 and 10799 DF,  p-value: 0.9807

summary(lm(colData(cds_POSTN_subset_fz)$Arterial_Venous_Enrichment ~ colData(cds_POSTN_subset_fz)$counts_postn))

# Call:
#   lm(formula = colData(cds_POSTN_subset_fz)$Arterial_Venous_Enrichment ~ 
#        colData(cds_POSTN_subset_fz)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.168919 -0.035207  0.003297  0.034881  0.195159 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)    
# (Intercept)                               -0.2006413  0.0026137 -76.766   <2e-16 ***
#   colData(cds_POSTN_subset_fz)$counts_postn -0.0008076  0.0038896  -0.208    0.836    
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 0.05379 on 7235 degrees of freedom
# Multiple R-squared:  5.959e-06,	Adjusted R-squared:  -0.0001323 
# F-statistic: 0.04311 on 1 and 7235 DF,  p-value: 0.8355

###### Residuals ######
summary(lm(colData(cds_POSTN_subset_ctrl)$Arterial_Venous_Residuals ~ colData(cds_POSTN_subset_ctrl)$counts_postn))
# Call:
#   lm(formula = colData(cds_POSTN_subset_ctrl)$Arterial_Venous_Residuals ~ 
#        colData(cds_POSTN_subset_ctrl)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.116296 -0.021110  0.005988  0.023911  0.104594 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)  
# (Intercept)                                 -0.017782   0.009672  -1.839   0.0674 .
# colData(cds_POSTN_subset_ctrl)$counts_postn  0.024684   0.017997   1.372   0.1717  
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Residual standard error: 0.03498 on 210 degrees of freedom
# (109 observations deleted due to missingness)
# Multiple R-squared:  0.008879,	Adjusted R-squared:  0.004159 
# F-statistic: 1.881 on 1 and 210 DF,  p-value: 0.1717

summary(lm(colData(cds_POSTN_subset_rz)$Arterial_Venous_Residuals ~ colData(cds_POSTN_subset_rz)$counts_postn))
# Call:
#   lm(formula = colData(cds_POSTN_subset_rz)$Arterial_Venous_Residuals ~ 
#        colData(cds_POSTN_subset_rz)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.117637 -0.021382  0.002038  0.023993  0.111552 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)
# (Intercept)                               -0.001693   0.004490  -0.377    0.706
# colData(cds_POSTN_subset_rz)$counts_postn  0.002763   0.007249   0.381    0.703
# 
# Residual standard error: 0.0339 on 825 degrees of freedom
# (428 observations deleted due to missingness)
# Multiple R-squared:  0.0001761,	Adjusted R-squared:  -0.001036 
# F-statistic: 0.1453 on 1 and 825 DF,  p-value: 0.7032

summary(lm(colData(cds_POSTN_subset_bz)$Arterial_Venous_Residuals ~ colData(cds_POSTN_subset_bz)$counts_postn))
# Call:
#   lm(formula = colData(cds_POSTN_subset_bz)$Arterial_Venous_Residuals ~ 
#        colData(cds_POSTN_subset_bz)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.139168 -0.020959  0.003467  0.025321  0.111237 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)
# (Intercept)                                0.001417   0.005906   0.240    0.810
# colData(cds_POSTN_subset_bz)$counts_postn -0.009308   0.010351  -0.899    0.369
# 
# Residual standard error: 0.03861 on 690 degrees of freedom
# (329 observations deleted due to missingness)
# Multiple R-squared:  0.001171,	Adjusted R-squared:  -0.0002769 
# F-statistic: 0.8087 on 1 and 690 DF,  p-value: 0.3688

summary(lm(colData(cds_POSTN_subset_iz)$Arterial_Venous_Residuals ~ colData(cds_POSTN_subset_iz)$counts_postn))
# Call:
#   lm(formula = colData(cds_POSTN_subset_iz)$Arterial_Venous_Residuals ~ 
#        colData(cds_POSTN_subset_iz)$counts_postn)
# 
# Residuals:
#   Min        1Q    Median        3Q       Max 
# -0.245942 -0.020689  0.002361  0.023372  0.120616 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)
# (Intercept)                                0.001624   0.001710   0.950    0.342
# colData(cds_POSTN_subset_iz)$counts_postn -0.002425   0.002463  -0.984    0.325
# 
# Residual standard error: 0.03464 on 7196 degrees of freedom
# (3603 observations deleted due to missingness)
# Multiple R-squared:  0.0001347,	Adjusted R-squared:  -4.287e-06 
# F-statistic: 0.9691 on 1 and 7196 DF,  p-value: 0.3249

summary(lm(colData(cds_POSTN_subset_fz)$Arterial_Venous_Residuals ~ colData(cds_POSTN_subset_fz)$counts_postn))
# Call:
#   lm(formula = colData(cds_POSTN_subset_fz)$Arterial_Venous_Residuals ~ 
#        colData(cds_POSTN_subset_fz)$counts_postn)
# 
# Residuals:
#   Min       1Q   Median       3Q      Max 
# -0.15584 -0.02152  0.00193  0.02336  0.14097 
# 
# Coefficients:
#   Estimate Std. Error t value Pr(>|t|)
# (Intercept)                                0.001492   0.002030   0.735    0.462
# colData(cds_POSTN_subset_fz)$counts_postn -0.002201   0.003030  -0.726    0.468
# 
# Residual standard error: 0.03455 on 4829 degrees of freedom
# (2406 observations deleted due to missingness)
# Multiple R-squared:  0.0001092,	Adjusted R-squared:  -9.783e-05 
# F-statistic: 0.5275 on 1 and 4829 DF,  p-value: 0.4677

