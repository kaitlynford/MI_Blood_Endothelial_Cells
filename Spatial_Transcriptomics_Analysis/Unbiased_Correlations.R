#### Correlation Exploration ####
# Katie Ford
# Written/Updated: 16 March 2026

# Null hypothesis: There are no genes that have signficantly different arterial
# venous residual signatures between the border and control genes.

#### Read packages and set working directory ####
project_dir <- "/data/hps/assoc/private/chavkin_lab"
setwd(project_dir)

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
library(openxlsx)
library(ggrepel)


#### Read CDS and Log Normalize Counts ####
cds <- load_monocle_objects(
  directory_path = "data/MI_Spatial/cds_objects/CDS_Kuppe_MI_Spatial_030426",
)

# Log normalize the counts for visualization and store within the data assay of the cds
cds@assays@data$log_normalized <- normalized_counts(cds = cds)

#### Read Residuals from code that Nick generated ####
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
colData_merged$Late_Upregulated_Downregulated_Residuals <- colData_merged$late_up_res - colData_merged$late_down_res
colData_merged$Late_Upregulated_Residuals <- colData_merged$late_up_res

# Add back to colData
colData(cds)$Arterial_Venous_Residuals <- colData_merged$Arterial_Venous_Residuals
colData(cds)$Late_Upregulated_Downregulated_Residuals <- colData_merged$Late_Upregulated_Downregulated_Residuals
colData(cds)$Late_Upregulated_Residuals <- colData_merged$Late_Upregulated_Residuals

# Subset by zone
cds_ctrl <- cds[, colData(cds) %>% subset(sample_label == "CTRL") %>% row.names]
cds_ctrl
# class: cell_data_set 
# dim: 36601 11716 
# metadata(2): cds_version citations
# assays(2): counts log_normalized
# rownames(36601): ENSG00000243485 ENSG00000237613 ... ENSG00000278817
# ENSG00000277196
# rowData names(4): id gene_short_name feature_type num_cells_expressed
# colnames(11716): AAACAAGTATCTCCCA-1_8 AAACAATCTACTAGCA-1_8 ...
# TTGTTTCATTAGTCTA-1_23 TTGTTTCCATACAACT-1_23
# colData names(19): Size_Factor sample ...
# Late_Upregulated_Downregulated_Residuals Late_Upregulated_Residuals
# reducedDimNames(4): PCA Aligned UMAP tSNE
# mainExpName: NULL
# altExpNames(0):
  
cds_rz <- cds[, colData(cds) %>% subset(sample_label == "RZ") %>% row.names]
cds_bz <- cds[, colData(cds) %>% subset(sample_label == "BZ") %>% row.names]
cds_iz <- cds[, colData(cds) %>% subset(sample_label == "IZ") %>% row.names]
cds_fz <- cds[, colData(cds) %>% subset(sample_label == "FZ") %>% row.names]

# Select the genes we will use for our linear regressions (they are the same, but for completeness we will do this)
ctrl_genes <- rownames(cds_ctrl@assays@data$log_normalized)
rz_genes <- rownames(cds_rz@assays@data$log_normalized)
bz_genes <- rownames(cds_bz@assays@data$log_normalized)
iz_genes <- rownames(cds_iz@assays@data$log_normalized)
fz_genes <- rownames(cds_fz@assays@data$log_normalized)

# This is how we can verify the genes are the same in case of a different example:
unique(ctrl_genes == bz_genes)
unique(fz_genes == bz_genes)
unique(rz_genes == fz_genes)
# All true


# Now we are going to take our assay, transpose it, and convert it to a matrix:
# Before transposing, row names are genes and column names are samples
# After transposing, samples are in the rows and genes are in the columns
# This is what we need to merge with colData in a later step
df_ctrl <- as.data.frame(t(cds_ctrl@assays@data$log_normalized))
df_rz <- as.data.frame(t(cds_rz@assays@data$log_normalized))
df_bz <- as.data.frame(t(cds_bz@assays@data$log_normalized))
df_iz <- as.data.frame(t(cds_iz@assays@data$log_normalized))
df_fz <- as.data.frame(t(cds_fz@assays@data$log_normalized))

ctrl_colData <- as.data.frame(colData(cds_ctrl))
rz_colData <- as.data.frame(colData(cds_rz))
bz_colData <- as.data.frame(colData(cds_bz))
iz_colData <- as.data.frame(colData(cds_iz))
fz_colData <- as.data.frame(colData(cds_fz))

dim(df_ctrl)
# [1] 11716 36601

dim(df_rz)
# [1] 18499 36601

dim(df_bz)
# [1] 11446 36601

dim(df_iz)
# [1] 31833 36601

dim(df_fz)
# [1] 19325 36601

# Remove zeros, replace with NA values
df_ctrl[df_ctrl == 0] <- NA
df_rz[df_rz == 0] <- NA
df_bz[df_bz == 0] <- NA
df_iz[df_iz == 0] <- NA
df_fz[df_fz == 0] <- NA

ctrl_miss <- apply(df_ctrl, 2, function(x) all(is.na(x)))
ctrl_genes_missing <- names(ctrl_miss[ctrl_miss > 0])   
length(ctrl_genes_missing)
# [1] 12102

rz_miss <- apply(df_rz, 2, function(x) all(is.na(x)))
rz_genes_missing <- names(rz_miss[rz_miss > 0])   
length(rz_genes_missing)
# [1] 10673

bz_miss <- apply(df_bz, 2, function(x) all(is.na(x)))
bz_genes_missing <- names(bz_miss[bz_miss > 0])   
length(bz_genes_missing)
# [1] 11613

iz_miss <- apply(df_iz, 2, function(x) all(is.na(x)))
iz_genes_missing <- names(iz_miss[iz_miss > 0])   
length(iz_genes_missing)
# [1] 8822

fz_miss <- apply(df_fz, 2, function(x) all(is.na(x)))
fz_genes_missing <- names(fz_miss[fz_miss > 0])   
length(fz_genes_missing)
# [1] 11185

# Remove these from our data frame:
df_ctrl <- dplyr::select(df_ctrl, -all_of(unlist(ctrl_genes_missing)))
dim(df_ctrl)
# [1] 11716 24499

df_rz <- dplyr::select(df_rz, -all_of(unlist(rz_genes_missing)))
dim(df_rz)
# [1] 18499 25928

df_bz <- dplyr::select(df_bz, -all_of(unlist(bz_genes_missing)))
dim(df_bz)
# [1] 11446 24988

df_iz <- dplyr::select(df_iz, -all_of(unlist(iz_genes_missing)))
dim(df_iz)
# [1] 31833 27779

df_fz <- dplyr::select(df_fz, -all_of(unlist(fz_genes_missing)))
dim(df_fz)
# [1] 19325 25416

df_ctrl <- tibble::rownames_to_column(df_ctrl, "barcodes")
ctrl_colData <- tibble::rownames_to_column(ctrl_colData, "barcodes")
merged_ctrl <- merge(ctrl_colData, df_ctrl, by = "barcodes", all = TRUE)
dim(merged_ctrl)
# [1] 11716 24519
merged_ctrl_2 <- merged_ctrl[!is.na(merged_ctrl$Arterial_Venous_Residuals), ]
dim(merged_ctrl_2)
# [1]  7725 24519
merged_ctrl_3 <- merged_ctrl_2 %>%
  dplyr::select(where(~n_distinct(na.omit(.)) > 3)) # need 3 for cor test
dim(merged_ctrl_3)
# [1]  7725 19346
ctrl_genes3 <- ctrl_genes[ctrl_genes %in% colnames(merged_ctrl_3)]
length(ctrl_genes3)
# [1] 19329
ctrl_genes3 <- as.factor(ctrl_genes3)


cor_results_ctrl <- lapply(ctrl_genes3, function(x){
  formula <- as.formula(paste0("~Arterial_Venous_Residuals + ", x))
  result <- cor.test(formula, data = merged_ctrl_3, type = "pearson")
  data.frame(gene = x, tidy(result))
})

# Note that cor.test and cor both produce Pearson's product-moment correlations
# If you used cor and sapply in this instance which works as well, you will only get "cor" as the output
# We need the estimates so we will use cor.test here

control_cor_results <- as.data.frame(do.call(rbind, cor_results_ctrl))
head(control_cor_results)
# gene    estimate   statistic   p.value parameter    conf.low conf.high
# 1 ENSG00000238009  0.12561326  0.28312233 0.7884307         5 -0.69299840 0.8027372
# 2 ENSG00000241860  0.07594904  0.45062211 0.6550412        35 -0.25432871 0.3903616
# 3 ENSG00000237491 -0.04393353 -0.58008312 0.5626090       174 -0.19061485 0.1046667
# 4 ENSG00000228794 -0.04856742 -1.43009835 0.1530499       865 -0.11477695 0.0180717
# 5 ENSG00000225880  0.01236569  0.04946653 0.9611598        16 -0.45714355 0.4764849
# 6 ENSG00000230368  0.26753294  1.59499953 0.1202463        33 -0.07214571 0.5516017
# method alternative
# 1 Pearson's product-moment correlation   two.sided
# 2 Pearson's product-moment correlation   two.sided
# 3 Pearson's product-moment correlation   two.sided
# 4 Pearson's product-moment correlation   two.sided
# 5 Pearson's product-moment correlation   two.sided
# 6 Pearson's product-moment correlation   two.sided
dim(control_cor_results)
# [1] 19329     9
dplyr::arrange(control_cor_results, -estimate)

df_rz <- tibble::rownames_to_column(df_rz, "barcodes")
rz_colData <- tibble::rownames_to_column(rz_colData, "barcodes")
merged_rz <- merge(rz_colData, df_rz, by = "barcodes", all = TRUE)
dim(merged_rz)
# [1] 18499 25948
merged_rz_2 <- merged_rz[!is.na(merged_rz$Arterial_Venous_Residuals), ]
dim(merged_rz_2)
# [1] 12282 25948
merged_rz_3 <- merged_rz_2 %>%
  dplyr::select(where(~n_distinct(na.omit(.)) > 3)) # also changed from 1 to 3
dim(merged_rz_3)
# [1] 12282 20942
rz_genes3 <- rz_genes[rz_genes %in% colnames(merged_rz_3)]
length(rz_genes3)
# [1] 20925
rz_genes3 <- as.factor(rz_genes3)
cor_results_rz <- lapply(rz_genes3, function(x){
  formula <- as.formula(paste0("~Arterial_Venous_Residuals + ", x))
  result <- cor.test(formula, data = merged_rz_3, type = "pearson")
  data.frame(gene = x, tidy(result))
})
remote_zone_cor_results <- as.data.frame(do.call(rbind, cor_results_rz))
head(remote_zone_cor_results)
#              gene    estimate  statistic    p.value parameter    conf.low   conf.high
# 1 ENSG00000238009  0.24552494  1.1606643 0.25880331        21 -0.18544541  0.59727896
# 2 ENSG00000241860 -0.31261473 -2.6533673 0.01000633        65 -0.51420991 -0.07828472
# 3 ENSG00000237491  0.06683439  1.0759249 0.28296594       258 -0.05526865  0.18696788
# 4 ENSG00000177757  0.53553456  1.0983522 0.35229880         3 -0.65729186  0.96286332
# 5 ENSG00000228794  0.02246016  0.8531101 0.39373994      1442 -0.02915945  0.07396030
# 6 ENSG00000225880 -0.06673285 -0.3064915 0.76224858        21 -0.46611345  0.35524109
# method alternative
# 1 Pearson's product-moment correlation   two.sided
# 2 Pearson's product-moment correlation   two.sided
# 3 Pearson's product-moment correlation   two.sided
# 4 Pearson's product-moment correlation   two.sided
# 5 Pearson's product-moment correlation   two.sided
# 6 Pearson's product-moment correlation   two.sided

df_bz <- tibble::rownames_to_column(df_bz, "barcodes")
bz_colData <- tibble::rownames_to_column(bz_colData, "barcodes")
merged_bz <- merge(bz_colData, df_bz, by = "barcodes", all = TRUE)
dim(merged_bz)
# [1] 11446 25008
merged_bz_2 <- merged_bz[!is.na(merged_bz$Arterial_Venous_Residuals), ]
dim(merged_bz_2)
# [1]  7646 25008
merged_bz_3 <- merged_bz_2 %>%
  dplyr::select(where(~n_distinct(na.omit(.)) > 3)) # also changed from 1 to 3
dim(merged_bz_3)
bz_genes3 <- bz_genes[bz_genes %in% colnames(merged_bz_3)]
length(bz_genes3)
# [1] 20130
bz_genes3 <- as.factor(bz_genes3)
cor_results_bz <- lapply(bz_genes3, function(x){
  formula <- as.formula(paste0("~Arterial_Venous_Residuals + ", x))
  result <- cor.test(formula, data = merged_bz_3, type = "pearson")
  data.frame(gene = x, tidy(result))
})
border_zone_cor_results <- as.data.frame(do.call(rbind, cor_results_bz))
head(border_zone_cor_results)
# gene    estimate  statistic    p.value parameter    conf.low  conf.high
# 1 ENSG00000238009  0.59214389  2.3237137 0.04250303        10  0.02763280 0.87029211
# 2 ENSG00000241860  0.16838347  1.0390730 0.30551364        37 -0.15538907 0.45948886
# 3 ENSG00000237491 -0.09966668 -1.4687132 0.14337217       215 -0.22980070 0.03396864
# 4 ENSG00000177757  0.86681914  3.0110439 0.05716427         3 -0.06566757 0.99111505
# 5 ENSG00000228794  0.02790672  1.0711044 0.28429807      1472 -0.02318434 0.07885238
# 6 ENSG00000225880 -0.07943570 -0.3821679 0.70584531        23 -0.46012444 0.32592518
# method alternative
# 1 Pearson's product-moment correlation   two.sided
# 2 Pearson's product-moment correlation   two.sided
# 3 Pearson's product-moment correlation   two.sided
# 4 Pearson's product-moment correlation   two.sided
# 5 Pearson's product-moment correlation   two.sided
# 6 Pearson's product-moment correlation   two.sided

head(dplyr::arrange(border_zone_cor_results, -estimate))
# gene  estimate statistic     p.value parameter  conf.low conf.high
# 1 ENSG00000233610 0.9975499 20.165553 0.002450086         2 0.8835691 0.9999513
# 2 ENSG00000256204 0.9938011 12.641988 0.006198925         2 0.7290737 0.9998766
# 3 ENSG00000223834 0.9917855 10.965300 0.008214515         2 0.6558397 0.9998363
# 4 ENSG00000287706 0.9878672  8.995799 0.012132779         2 0.5295283 0.9997578
# 5 ENSG00000287342 0.9845393  7.948828 0.015460736         2 0.4361409 0.9996909
# 6 ENSG00000287979 0.9804951  7.055067 0.019504946         2 0.3365999 0.9996092
# method alternative
# 1 Pearson's product-moment correlation   two.sided
# 2 Pearson's product-moment correlation   two.sided
# 3 Pearson's product-moment correlation   two.sided
# 4 Pearson's product-moment correlation   two.sided
# 5 Pearson's product-moment correlation   two.sided
# 6 Pearson's product-moment correlation   two.sided

df_iz <- tibble::rownames_to_column(df_iz, "barcodes")
iz_colData <- tibble::rownames_to_column(iz_colData, "barcodes")
merged_iz <- merge(iz_colData, df_iz, by = "barcodes", all = TRUE)
dim(merged_iz)
# [1] 31833 27799
merged_iz_2 <- merged_iz[!is.na(merged_iz$Arterial_Venous_Residuals), ]
dim(merged_iz_2)
# [1] 21185 27799
merged_iz_3 <- merged_iz_2 %>%
  dplyr::select(where(~n_distinct(na.omit(.)) > 3)) # also changed from 1 to 3
dim(merged_iz_3)
# [1] 21185 23266
iz_genes3 <- iz_genes[iz_genes %in% colnames(merged_iz_3)]
length(iz_genes3)
# [1] 23249
iz_genes3 <- as.factor(iz_genes3)
cor_results_iz <- lapply(iz_genes3, function(x){
  formula <- as.formula(paste0("~Arterial_Venous_Residuals + ", x))
  result <- cor.test(formula, data = merged_iz_3, type = "pearson")
  data.frame(gene = x, tidy(result))
})
ischemic_zone_cor_results <- as.data.frame(do.call(rbind, cor_results_iz))
head(ischemic_zone_cor_results)
# gene    estimate  statistic    p.value parameter    conf.low   conf.high
# 1 ENSG00000238009 -0.09021472 -0.6594621 0.51245449        53 -0.34720206  0.17937558
# 2 ENSG00000241860 -0.03338881 -0.3838222 0.70172776       132 -0.20183436  0.13697520
# 3 ENSG00000237491 -0.05522609 -1.3274520 0.18488507       576 -0.13616741  0.02644764
# 4 ENSG00000177757 -0.49802642 -2.3679726 0.03000497        17 -0.77656933 -0.05662651
# 5 ENSG00000228794  0.01282672  0.6143957 0.53901477      2294 -0.02809558  0.05370611
# 6 ENSG00000225880 -0.04741057 -0.6188542 0.53684081       170 -0.19565695  0.10295423
# method alternative
# 1 Pearson's product-moment correlation   two.sided
# 2 Pearson's product-moment correlation   two.sided
# 3 Pearson's product-moment correlation   two.sided
# 4 Pearson's product-moment correlation   two.sided
# 5 Pearson's product-moment correlation   two.sided
# 6 Pearson's product-moment correlation   two.sided

df_fz <- tibble::rownames_to_column(df_fz, "barcodes")
fz_colData <- tibble::rownames_to_column(fz_colData, "barcodes")
merged_fz <- merge(fz_colData, df_fz, by = "barcodes", all = TRUE)
dim(merged_fz)
# [1] 12933 25436
merged_fz_2 <- merged_fz[!is.na(merged_fz$Arterial_Venous_Residuals), ]
dim(merged_fz_2)
# [1] 12933 25436
merged_fz_3 <- merged_fz_2 %>%
  dplyr::select(where(~n_distinct(na.omit(.)) > 3)) # also changed from 1 to 3
dim(merged_fz_3)
# [1] 12933 20390
fz_genes3 <- fz_genes[fz_genes %in% colnames(merged_fz_3)]
length(fz_genes3)
# [1] 20373
fz_genes3 <- as.factor(fz_genes3)
cor_results_fz <- lapply(fz_genes3, function(x){
  formula <- as.formula(paste0("~Arterial_Venous_Residuals + ", x))
  result <- cor.test(formula, data = merged_fz_3, type = "pearson")
  data.frame(gene = x, tidy(result))
})
fibrotic_zone_cor_results <- as.data.frame(do.call(rbind, cor_results_fz))
head(fibrotic_zone_cor_results)
# gene     estimate  statistic   p.value parameter    conf.low  conf.high
# 1 ENSG00000238009  0.114014639  0.4731800 0.6421037        17 -0.35877432 0.54024645
# 2 ENSG00000241860 -0.046441384 -0.2670736 0.7910745        33 -0.37390127 0.29131366
# 3 ENSG00000237491  0.008473743  0.1299047 0.8967530       235 -0.11908514 0.13575745
# 4 ENSG00000228794  0.008333462  0.2762736 0.7823899      1099 -0.05077159 0.06738034
# 5 ENSG00000225880 -0.238595689 -1.2766505 0.2125972        27 -0.55644234 0.14016714
# 6 ENSG00000230368  0.091188674  0.5260307 0.6023845        33 -0.24964413 0.41191773
# method alternative
# 1 Pearson's product-moment correlation   two.sided
# 2 Pearson's product-moment correlation   two.sided
# 3 Pearson's product-moment correlation   two.sided
# 4 Pearson's product-moment correlation   two.sided
# 5 Pearson's product-moment correlation   two.sided
# 6 Pearson's product-moment correlation   two.sided

# Save at this point for quick plotting later:
# write.csv(x = control_cor_results, file = "data/MI_Spatial/Unbiased/control_cor_results_no_zeros.csv")
# write.csv(x = remote_zone_cor_results, file = "data/MI_Spatial/Unbiased/remote_zone_cor_results_no_zeros.csv")
# write.csv(x = border_zone_cor_results, file = "data/MI_Spatial/Unbiased/border_zone_cor_results_no_zeros.csv")
# write.csv(x = ischemic_zone_cor_results, file = "data/MI_Spatial/Unbiased/ischemic_zone_cor_results_no_zeros.csv")
# write.csv(x = fibrotic_zone_cor_results, file = "data/MI_Spatial/Unbiased/fibrotic_zone_cor_results_no_zeros.csv")

control_cor_results <- read.csv("data/MI_Spatial/Unbiased/control_cor_results_no_zeros.csv")
remote_zone_cor_results <- read.csv("data/MI_Spatial/Unbiased/remote_zone_cor_results_no_zeros.csv")
border_zone_cor_results <- read.csv("data/MI_Spatial/Unbiased/border_zone_cor_results_no_zeros.csv")
ischemic_zone_cor_results <- read.csv("data/MI_Spatial/Unbiased/ischemic_zone_cor_results_no_zeros.csv")
fibrotic_zone_cor_results <- read.csv("data/MI_Spatial/Unbiased/fibrotic_zone_cor_results_no_zeros.csv")

# Map using AnnotationDbi
control_cor_results_mapped <- mapIds(org.Hs.eg.db, keys = control_cor_results$gene, keytype = "ENSEMBL", column = "SYMBOL")
remote_zone_cor_results_mapped <- mapIds(org.Hs.eg.db, keys = remote_zone_cor_results$gene, keytype = "ENSEMBL", column = "SYMBOL")
border_zone_cor_results_mapped <- mapIds(org.Hs.eg.db, keys = border_zone_cor_results$gene, keytype = "ENSEMBL", column = "SYMBOL")
ischemic_zone_cor_results_mapped <- mapIds(org.Hs.eg.db, keys = ischemic_zone_cor_results$gene, keytype = "ENSEMBL", column = "SYMBOL")
fibrotic_zone_cor_results_mapped <- mapIds(org.Hs.eg.db, keys = fibrotic_zone_cor_results$gene, keytype = "ENSEMBL", column = "SYMBOL")

control_cor_results$gene_name <- control_cor_results_mapped
remote_zone_cor_results$gene_name <- remote_zone_cor_results_mapped
border_zone_cor_results$gene_name <- border_zone_cor_results_mapped
ischemic_zone_cor_results$gene_name <- ischemic_zone_cor_results_mapped
fibrotic_zone_cor_results$gene_name <- fibrotic_zone_cor_results_mapped

# Subset POSTN, IL1B, IL6, MRC1, TGFB1, etc
Subset_control_cor_results <- subset(control_cor_results, gene_name == "POSTN" | gene_name == "IL1B" | 
                                       gene_name == "IL6" | gene_name == "MRC1" | gene_name == "TGFB1" |
                                       gene_name == "ANKRD1" | gene_name == "NPPB" | gene_name == "MYH7" |
                                       gene_name == "CASP3" | gene_name == "CASP9")

Subset_remote_zone_cor_results <- subset(remote_zone_cor_results, gene_name == "POSTN" | gene_name == "IL1B" | 
                                           gene_name == "IL6" | gene_name == "MRC1" | gene_name == "TGFB1" |
                                           gene_name == "ANKRD1" | gene_name == "NPPB" | gene_name == "MYH7" |
                                           gene_name == "CASP3" | gene_name == "CASP9")

Subset_border_zone_cor_results <- subset(border_zone_cor_results, gene_name == "POSTN" | gene_name == "IL1B" | 
                                           gene_name == "IL6" | gene_name == "MRC1" | gene_name == "TGFB1" |
                                           gene_name == "ANKRD1" | gene_name == "NPPB" | gene_name == "MYH7" |
                                           gene_name == "CASP3" | gene_name == "CASP9")

Subset_ischemic_zone_cor_results <- subset(ischemic_zone_cor_results, gene_name == "POSTN" | gene_name == "IL1B" | 
                                           gene_name == "IL6" | gene_name == "MRC1" | gene_name == "TGFB1" |
                                           gene_name == "ANKRD1" | gene_name == "NPPB" | gene_name == "MYH7" |
                                           gene_name == "CASP3" | gene_name == "CASP9")

Subset_fibrotic_zone_cor_results <- subset(fibrotic_zone_cor_results, gene_name == "POSTN" | gene_name == "IL1B" | 
                                           gene_name == "IL6" | gene_name == "MRC1" | gene_name == "TGFB1" |
                                           gene_name == "ANKRD1" | gene_name == "NPPB" | gene_name == "MYH7" |
                                           gene_name == "CASP3" | gene_name == "CASP9")



control_colors <- ifelse(control_cor_results$estimate < 0 & control_cor_results$p.value < 0.05, "#0000c8", ifelse(control_cor_results$estimate > 0 & control_cor_results$p.value < 0.05, "#c80000", "darkgrey"))
rz_colors <- ifelse(remote_zone_cor_results$estimate < 0 & remote_zone_cor_results$p.value < 0.05, "#0000c8", ifelse(remote_zone_cor_results$estimate > 0 & remote_zone_cor_results$p.value < 0.05, "#c80000", "darkgrey"))
bz_colors <- ifelse(border_zone_cor_results$estimate < 0 & border_zone_cor_results$p.value < 0.05, "#0000c8", ifelse(border_zone_cor_results$estimate > 0 & border_zone_cor_results$p.value < 0.05, "#c80000", "darkgrey"))
iz_colors <- ifelse(ischemic_zone_cor_results$estimate < 0 & ischemic_zone_cor_results$p.value < 0.05, "#0000c8", ifelse(ischemic_zone_cor_results$estimate > 0 & ischemic_zone_cor_results$p.value < 0.05, "#c80000", "darkgrey"))
fz_colors <- ifelse(fibrotic_zone_cor_results$estimate < 0 & fibrotic_zone_cor_results$p.value < 0.05, "#0000c8", ifelse(fibrotic_zone_cor_results$estimate > 0 & fibrotic_zone_cor_results$p.value < 0.05, "#c80000", "darkgrey"))


Control_Correlation_Plot <- ggplot() + 
  geom_point(data = control_cor_results, aes(x=estimate, y=-log10(p.value), color = control_colors), alpha = 0.2) + 
  scale_color_manual(values = c("#0000c8" = "#0000c8",
                                "#c80000" = "#c80000",
                                "darkgrey" = "darkgrey")) +
  geom_point(data = Subset_control_cor_results, aes(x=estimate, y=-log10(p.value)), colour = "black", pch = 1) + 
  theme_bw() +
  geom_text_repel(data = Subset_control_cor_results, aes(x=estimate, y=-log10(p.value), label = gene_name, fontface = "italic"), color = "black", size = 4) +
  theme(legend.position = "NONE", panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text = element_text(size = 14, colour = "black"), axis.title = element_text(size = 14, colour = "black")) + 
  coord_cartesian(xlim = c(-1, 1), ylim = c(0, 5)) +
  ggtitle("CTRL") +
  labs(x = " ", y = "-log10(p-value)")


RZ_Correlation_Plot <- ggplot() + 
  geom_point(data = remote_zone_cor_results, aes(x=estimate, y=-log10(p.value), color = rz_colors), alpha = 0.2) + 
  scale_color_manual(values = c("#0000c8" = "#0000c8",
                                "#c80000" = "#c80000",
                                "darkgrey" = "darkgrey")) +
  geom_point(data = Subset_remote_zone_cor_results, aes(x=estimate, y=-log10(p.value)), colour = "black", pch = 1) + 
  theme_bw() +
  geom_text_repel(data = Subset_remote_zone_cor_results, aes(x=estimate, y=-log10(p.value), label = gene_name, fontface = "italic"), color = "black", size = 4) +
  theme(legend.position = "NONE", panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text = element_text(size = 14, colour = "black"), axis.title = element_text(size = 14, colour = "black")) + 
  coord_cartesian(xlim = c(-1, 1), ylim = c(0, 5)) +
  ggtitle("RZ") +
  labs(x = " ", y = " ")

BZ_Correlation_Plot <- ggplot() + 
  geom_point(data = border_zone_cor_results, aes(x=estimate, y=-log10(p.value), color = bz_colors), alpha = 0.2) + 
  scale_color_manual(values = c("#0000c8" = "#0000c8",
                                "#c80000" = "#c80000",
                                "darkgrey" = "darkgrey")) +
  geom_point(data = Subset_border_zone_cor_results, aes(x=estimate, y=-log10(p.value)), colour = "black", pch = 1) + 
  theme_bw() +
  geom_text_repel(data = Subset_border_zone_cor_results, aes(x=estimate, y=-log10(p.value), label = gene_name, fontface = "italic"), color = "black", size = 4) +
  theme(legend.position = "NONE", panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text = element_text(size = 14, colour = "black"), axis.title = element_text(size = 14, colour = "black")) + 
  coord_cartesian(xlim = c(-1, 1), ylim = c(0, 5)) +
  ggtitle("BZ") +
  labs(x = "Correlation Values", y = " ")
  
IZ_Correlation_Plot <- ggplot() + 
  geom_point(data = ischemic_zone_cor_results, aes(x=estimate, y=-log10(p.value), color = iz_colors), alpha = 0.2) + 
  scale_color_manual(values = c("#0000c8" = "#0000c8",
                                "#c80000" = "#c80000",
                                "darkgrey" = "darkgrey")) +
  geom_point(data = Subset_ischemic_zone_cor_results, aes(x=estimate, y=-log10(p.value)), colour = "black", pch = 1) + 
  theme_bw() +
  geom_text_repel(data = Subset_ischemic_zone_cor_results, aes(x=estimate, y=-log10(p.value), label = gene_name, fontface = "italic"), color = "black", size = 4) +
  theme(legend.position = "NONE", panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text = element_text(size = 14, colour = "black"), axis.title = element_text(size = 14, colour = "black")) + 
  coord_cartesian(xlim = c(-1, 1), ylim = c(0, 5)) +
  ggtitle("IZ") +
  labs(x = " ", y = " ")

FZ_Correlation_Plot <- ggplot() + 
  geom_point(data = fibrotic_zone_cor_results, aes(x=estimate, y=-log10(p.value), color = fz_colors), alpha = 0.2) + 
  scale_color_manual(values = c("#0000c8" = "#0000c8",
                                "#c80000" = "#c80000",
                                "darkgrey" = "darkgrey")) +
  geom_point(data = Subset_fibrotic_zone_cor_results, aes(x=estimate, y=-log10(p.value)), colour = "black", pch = 1) + 
  theme_bw() +
  geom_text_repel(data = Subset_fibrotic_zone_cor_results, aes(x=estimate, y=-log10(p.value), label = gene_name, fontface = "italic"), color = "black", size = 4) +
  theme(legend.position = "NONE", panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text = element_text(size = 14, colour = "black"), axis.title = element_text(size = 14, colour = "black")) + 
  coord_cartesian(xlim = c(-1, 1), ylim = c(0, 5)) +
  ggtitle("FZ") +
  labs(x = " ", y = " ")

pdf("user/kford/git/MI_Spatial/plots/correlations/Control_Zone_Adapted_Volcano_Plot.pdf", height = 7, width = 3)
Control_Correlation_Plot
dev.off()

pdf("user/kford/git/MI_Spatial/plots/correlations/Remote_Zone_Adapted_Volcano_Plot.pdf", height = 7, width = 3)
RZ_Correlation_Plot
dev.off()

pdf("user/kford/git/MI_Spatial/plots/correlations/Border_Zone_Adapted_Volcano_Plot.pdf", height = 7, width = 3)
BZ_Correlation_Plot
dev.off()

pdf("user/kford/git/MI_Spatial/plots/correlations/Ischemic_Zone_Adapted_Volcano_Plot.pdf", height = 7, width = 3)
IZ_Correlation_Plot
dev.off()

pdf("user/kford/git/MI_Spatial/plots/correlations/Fibrotic_Zone_Adapted_Volcano_Plot.pdf", height = 7, width = 3)
FZ_Correlation_Plot
dev.off()

pdf("user/kford/git/MI_Spatial/plots/correlations/All_Zones_Adapted_Volcano_Plot.pdf", height = 4, width = 10)
Control_Correlation_Plot + RZ_Correlation_Plot + BZ_Correlation_Plot + IZ_Correlation_Plot + FZ_Correlation_Plot +
  patchwork::plot_layout(ncol = 5)
dev.off()

Correlation_Datasets <- list("Control" = control_cor_results, "Remote_Zone" = remote_zone_cor_results, 
                             "Border_Zone" = border_zone_cor_results, "Ischemic_Zone" = ischemic_zone_cor_results, "Fibrotic_Zone" = fibrotic_zone_cor_results)
write.xlsx(Correlation_Datasets, file = "user/kford/git/MI_Spatial/All_Zones_Correlation_Results.xlsx")


