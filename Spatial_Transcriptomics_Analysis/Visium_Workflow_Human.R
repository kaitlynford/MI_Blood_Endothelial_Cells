# This below code was created and shared by Dr. Franks. I have adapted
# it for the revisions for the MI paper.

# Katie Ford last updated: April 6, 2026

# --------------------------------------------------------------
# Build Visium monocle3 cds
#
# Pipeline overview:
#   1. Discover Visium samples and paths on disk
#   2. Build and preprocess a combined monocle3 cds
#   3. Attach spatial coordinates and a "spatial tSNE" embedding
#   4. Build H&E image data frames (highres and lowres)
#   5. Run a small set of QC plots
#   6. Run image based spatial plots
#   7. Save cds for downstream analyses
#   8. Manual ggplot overlay
#   9. Gene set signatures overlay
#  10. Plot gene set signatures over images
#
# Note:
#   All reusable logic lives in visium_monocle_helpers.R
#   This script is intended to be a readable outline of the workflow.
# --------------------------------------------------------------

## Subset and run one sample and then run all on Sasquatch with a huge session.

# Currently the data is not in the project directory
# I am going to reference "chavkin_lab" so I can find the data
project_dir <- "/data/hps/assoc/private/chavkin_lab"
setwd(project_dir)

# There are differences in position versions based upon the date. 
# I have hopefully fixed this in the visium_monocle_helpers.R file but wanted to have an unedited version in the
# event that I change important functions by accident:
source(file.path(project_dir, "user/kford/git/MI_Spatial/visium_monocle_helpers.R"))

# --------------------------------------------------------------
# 1. Discover Visium samples and build sample_table
# --------------------------------------------------------------
# Convention:
#   sample_id    = full sequencing sample name (for example: "P5_FZ")
#   sample_label = short colloquial label (for example: "FZ", "IZ")
#   sample_group = grouping variable (for example: "group_1", "group_2", "group_3")

sample_table <- discover_visium_sample_table(
  root_dir      = file.path(project_dir, "data/MI_Spatial/Zenodo"),
  sample_dirs   = c("10X0027", "10X0017", "10X0026", "10X0020", "10X0018",
                    "10X0025", "10X009", "10X001", "ACH002", "ACH0024",
                    "ACH0010", "ACH005", "ACH006", "ACH008", "ACH0016", 
                    "ACH007", "ACH0022", "ACH0011", "ACH0013", "ACH0021",
                    "ACH0015", "ACH003", "ACH004", "ACH0028", "ACH0023", 
                    "ACH0014", "ACH0019", "ACH0012"),
  sample_ids    = c("P5_FZ", "P3_IZ", "P3_BZ", "P3_RZ", "P2_IZ", "P2_BZ", "P4_FZ", "P1_CTRL", "P17_CTRL", "P12_BZ",  
                     "P13_IZ", "P14_FZ", "P18_FZ", "P19_FZ", "P16_IZ", "P20_FZ", "P6_RZ_1", "P15_IZ_1", "P9_IZ_1", "P6_RZ_2",   
                     "P15_IZ_2", "P7_CTRL", "P8_CTRL", "P2_RZ", "P9_RZ", "P10_IZ", "P11_RZ", "P9_IZ_2"),
  sample_labels = c("FZ", "IZ", "BZ", "RZ", "IZ", "BZ", "FZ", "CTRL", "CTRL",
                    "BZ", "IZ", "FZ", "FZ", "FZ", "IZ", "FZ", "RZ", "IZ", "IZ",
                    "RZ", "IZ", "CTRL", "CTRL", "RZ", "RZ", "IZ", "RZ", "IZ"),
  sample_groups = c("group_1", "group_2", "group_1", "group_1", "group_2",
                    "group_1", "group_3", "group_1", "group_1", "group_1",
                    "group_2", "group_3", "group_3", "group_3", "group_2",
                    "group_3", "group_1", "group_2", "group_2", "group_1",
                    "group_2", "group_1", "group_1", "group_1", "group_1",
                    "group_2", "group_1", "group_2")
)

head(sample_table)
# sample_id sample_label sample_group h5_file  positions_csv scalefactors_json hires_image lowres_image barcode_suffix
# <chr>     <chr>        <chr>        <chr>    <chr>         <chr>             <chr>       <chr>        <chr>         
#   1 P5_FZ     FZ           group_1      /data/h… /data/hps/as… /data/hps/assoc/… /data/hps/… /data/hps/a… _1            
# 2 P3_IZ     IZ           group_2      /data/h… /data/hps/as… /data/hps/assoc/… /data/hps/… /data/hps/a… _2            
# 3 P3_BZ     BZ           group_1      /data/h… /data/hps/as… /data/hps/assoc/… /data/hps/… /data/hps/a… _3            
# 4 P3_RZ     RZ           group_1      /data/h… /data/hps/as… /data/hps/assoc/… /data/hps/… /data/hps/a… _4            
# 5 P2_IZ     IZ           group_2      /data/h… /data/hps/as… /data/hps/assoc/… /data/hps/… /data/hps/a… _5            
# 6 P2_BZ     BZ           group_1      /data/h… /data/hps/as… /data/hps/assoc/… /data/hps/… /data/hps/a… _6 

# --------------------------------------------------------------
# 2. Build and preprocess monocle3 cds
# --------------------------------------------------------------
# Steps inside build_visium_cds:
#   * Read each filtered_feature_bc_matrix.h5 into a cell_data_set
#   * combine_cds to merge per sample cds
#   * Map numeric sample IDs to sample_id / sample_label / sample_group
#   * Basic QC:
#       - Filter on UMI (min_umi)
#       - detect_genes and estimate_size_factors
#       - Filter on num_genes_expressed (min_genes)
#   * preprocess_cds, align_cds by "sample_group", reduce_dimension (UMAP), cluster_cells

# I have aligned by group below to minimize batch effects due to timepoint collection.
# I reviewed the original manuscript and adoped their QC approaches:
# Minimum UMI: 500
# Minimum genes: 300

cds <- build_visium_cds(
  sample_table = sample_table,
  min_umi      = 500,
  min_genes    = 300,
  num_dim      = 12, 
  cluster_res  = 1e-3
)
cds

# class: cell_data_set 
# dim: 36601 92819 
# metadata(2): cds_version citations
# assays(1): counts
# rownames(36601): ENSG00000243485 ENSG00000237613 ... ENSG00000278817 ENSG00000277196
# rowData names(4): id gene_short_name feature_type num_cells_expressed
# colnames(92819): AAACAAGTATCTCCCA-1_1 AAACAGAGCGACTCCT-1_1 ... TTGTTTGTATTACACG-1_28
# TTGTTTGTGTAAATTC-1_28
# colData names(8): barcode Size_Factor ... num_genes_expressed clusters
# reducedDimNames(3): PCA Aligned UMAP
# mainExpName: NULL
# altExpNames(0):

plot_pc_variance_explained(cds)
# Past 12 there isn't much change in variance explanation --> I previously looked at this 
# with 25 dims

# Specify levels based upon the severity of the regions (labels)
colData(cds)$sample_label <- factor(colData(cds)$sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ"))

# View a UMAP
plot_cells(cds)

# View a UMAP by sample
plot_cells(cds, color_cells_by="sample")

# Ensure that groups integrate well together
plot_cells(cds, color_cells_by="sample_group", label_cell_groups = FALSE)

# Save the UMAP with regions
pdf(file = "user/kford/git/MI_Spatial/plots/UMAP_Sample_Label.pdf", width = 6, height = 5)
plot_cells(cds, color_cells_by="sample_label", label_cell_groups = FALSE)
dev.off()


# One quick note: for the .json and other files I had to go into each folder on the 
# command line and unzip "unzip -j spatial_ACH0028_spatial.zip" as -j did not 
# preserve the desired file paths when in a for loop

# --------------------------------------------------------------
# 3. Attach spatial coordinates and "spatial tSNE"
# --------------------------------------------------------------
# attach_spatial_to_cds:
#   * Reads tissue_positions*.csv and scalefactors_json.json
#   * Computes x/y_highres and x/y_lowres coordinates
#   * Joins spatial metadata into colData(cds) by barcode
#
# add_spatial_tsne:
#   * Writes full resolution pixel coordinates into the "tSNE" slot
#     so that plot_cells(..., reduction_method = "tSNE") shows the
#     physical spatial layout of spots on the slide

cds <- attach_spatial_to_cds(cds, sample_table)
cds <- add_spatial_tsne(cds)

# Quick sanity check: spatial columns should exist now
colnames(colData(cds))[grepl("pxl_|_lowres$|_highres$", colnames(colData(cds)))]
# [1] "y_highres"          "x_highres"          "y_lowres"           "x_lowres"           "pxl_row_in_fullres"
# [6] "pxl_col_in_fullres"

# --------------------------------------------------------------
# 4. Build H&E image data frames
# --------------------------------------------------------------
# build_visium_images:
#   * Loads tissue_hires_image.png and tissue_lowres_image.png
#   * Converts them to per pixel data frames with columns:
#       x, y, rgb.val, sample, sample_label, sample_group,
#       resolution (highres or lowres), contains_spots
#   * contains_spots is TRUE inside a buffered bounding box around
#     the spot coordinates

imgs <- build_visium_images(cds, sample_table, img_buffer = 5)
images_highres <- imgs$highres
images_lowres  <- imgs$lowres

# --------------------------------------------------------------
# 5. Quick QC plots
# --------------------------------------------------------------
# These do not use images, they just sanity check cluster and gene
# level signals in lowres and highres coordinate systems.

# Clusters on lowres coordinates
plot_visium_clusters_lowres(cds)

# Clusters on highres coordinates
plot_visium_clusters_highres(cds)

# Example gene, lowres scatter, no H&E overlay
plot_visium_gene_lowres(cds, gene.name = "PLVAP")
plot_visium_gene_lowres(cds, gene.name = "CASP3")

# Highres H&E + single gene for one sample
plot_visium_gene_spatial_sample(
  cds       = cds,
  images    = imgs,
  gene.name = "CASP9",
  sample_id = "P2_IZ",
  resolution = "highres"
) # + ggtitle("tester") you can also amend ggplot properties like this

# Optional: use "spatial tSNE" embedding (fullres pixels) with monocle
# I have not run Monocle yet, but this could be a good option. 
plot_cells(
  cds,
  reduction_method  = "tSNE",
  color_cells_by    = "clusters",
  label_cell_groups = FALSE,
  cell_size         = 1
) + facet_wrap(~sample_label)

# --------------------------------------------------------------
# 6. Image based spatial plots (H&E plus spots)
# --------------------------------------------------------------
# The helper plot_all_samples_spatial wraps:
#   * plot_visium_spatial_sample for each sample
#   * Optionally saves one file per sample
#
# resolution can be "highres" or "lowres"
# color_by can be any column in colData(cds)

# 6a. Clusters over highres H&E, one plot per sample, also save to disk
plots_clusters_highres <- plot_all_samples_spatial(
  cds        = cds,
  images     = imgs,
  resolution = "highres",
  color_by   = "clusters",
  output_dir = "user/kford/git/MI_Spatial/plots/spatial_clusters_highres",  # set to NULL to skip saving
  file_prefix = "clusters_highres_"
)

# Inspect first sample
plots_clusters_highres[[1]]
# Or by sample_id
plots_clusters_highres[["P6_RZ_1"]]

# 6b. Example: sample_group over highres images
plots_group_highres <- plot_all_samples_spatial(
  cds        = cds,
  images     = imgs,
  resolution = "highres",
  color_by   = "sample_group",
  output_dir = "user/kford/git/MI_Spatial/plots/spatial_samplegroup_highres",
  file_prefix = "samplegroup_highres_"
)

# 6c. Example: SLC40A1 levels over lowres H&E
# First attach the gene as a column in colData if desired, otherwise color_by can be "SLC40A1" directly
# Here we demonstrate using color_by with an existing metadata column:
#   For custom genes, better to build a separate helper or reuse plot_visium_gene_lowres.

# --------------------------------------------------------------
# 7. Save cds object for downstream analyses
# --------------------------------------------------------------
# Note:
#   writes cds plus metadata to a directory.

save_monocle_objects(
  cds,
  directory_path = "data/MI_Spatial/cds_objects/CDS_Kuppe_MI_Spatial_030426",
  comment        = "Data read in from filtered h5 files, preprocessed and aligned by sample using Monocle3."
)

# --------------------------------------------------------------
# 8. Optional: manual ggplot overlay example
# --------------------------------------------------------------
# Keeping a version here as a reference for custom tweaks.

ggplot() + 
  geom_raster(
    data = images_highres[images_highres$contains_spots == "yes", ],
    aes(x = x, y = y, fill = rgb.val)
  ) +
  scale_fill_identity() + 
  scale_y_reverse() +
  geom_point(
    data  = as.data.frame(colData(cds)),
    aes(x = x_highres, y = y_highres, colour = clusters),
    size  = 0.7,
    alpha = 0.8
  ) + 
  facet_wrap(~sample_label, scales = "free") + 
  theme_void() + 
  theme(
    text         = element_text(size = 24, color = "black"), 
    legend.text  = element_text(size = 12, color = "black"),
    legend.title = element_text(size = 12, color = "black"),
    aspect.ratio = 1
  ) +
  guides(colour = guide_legend(override.aes = list(size = 5)))

# --------------------------------------------------------------
# 9. Gene Set Signatures Analysis
# --------------------------------------------------------------

# We have custom lists of genes that we want to visualize spatially

# Load files using read.csv and read_excel
Venous_Pseudotime_Genes <- read.csv("user/kford/git/blood_endothelial_project/DE_lists/MoransI_Top10/Venous_Pseudotime_Genes_v2.csv")
Arterial_Pseudotime_Genes <- read.csv("user/kford/git/blood_endothelial_project/DE_lists/MoransI_Top10/Arterial_Pseudotime_Genes_v2.csv")
Angiogenic_Pseudotime_Genes <- read.csv("user/kford/git/blood_endothelial_project/DE_lists/MoransI_Top10/Angiogenic_Pseudotime_Genes_v2.csv")
Mature_Pseudotime_Genes <- read.csv("user/kford/git/blood_endothelial_project/DE_lists/MoransI_Top10/Mature_Pseudotime_Genes_v2.csv")
Early_Down <- readxl::read_excel("user/kford/git/MI_Spatial/Supplementary_Files_for_Submission/Supplementary_File_2.xlsx", col_names = FALSE, sheet = "Unique Early Downregulated")
Early_Up <- readxl::read_excel("user/kford/git/MI_Spatial/Supplementary_Files_for_Submission/Supplementary_File_2.xlsx", col_names = FALSE, sheet = "Unique Early Upregulated")
Late_Down <- readxl::read_excel("user/kford/git/MI_Spatial/Supplementary_Files_for_Submission/Supplementary_File_2.xlsx", col_names = FALSE, sheet = "Unique Late Downregulated")
Late_Up <- readxl::read_excel("user/kford/git/MI_Spatial/Supplementary_Files_for_Submission/Supplementary_File_2.xlsx", col_names = FALSE, sheet = "Unique Late Upregulated")

library(nichenetr)
Venous_Pseudotime_Genes$Human_Gene_Name <- Venous_Pseudotime_Genes$x %>% convert_mouse_to_human_symbols()
Arterial_Pseudotime_Genes$Human_Gene_Name <- Arterial_Pseudotime_Genes$x %>% convert_mouse_to_human_symbols()
Angiogenic_Pseudotime_Genes$Human_Gene_Name <- Angiogenic_Pseudotime_Genes$x %>% convert_mouse_to_human_symbols()
Mature_Pseudotime_Genes$Human_Gene_Name <- Mature_Pseudotime_Genes$x %>% convert_mouse_to_human_symbols()
Early_Down$Human_Gene_Name <- Early_Down$...1 %>% convert_mouse_to_human_symbols()
Early_Up$Human_Gene_Name <- Early_Up$...1 %>% convert_mouse_to_human_symbols()
Late_Down$Human_Gene_Name <- Late_Down$...1 %>% convert_mouse_to_human_symbols()
Late_Up$Human_Gene_Name <- Late_Up$...1 %>% convert_mouse_to_human_symbols()

EC_Markers <- c("CDH5", "PECAM1")
Fibrosis_Markers <- c("COL3A1", "COL1A1", "ACTA2", "POSTN")

lists_df <- list(
  Venous_Pseudotime_Genes$Human_Gene_Name,
  Arterial_Pseudotime_Genes$Human_Gene_Name,
  Angiogenic_Pseudotime_Genes$Human_Gene_Name,
  Mature_Pseudotime_Genes$Human_Gene_Name,
  Early_Down$Human_Gene_Name,
  Early_Up$Human_Gene_Name,
  Late_Down$Human_Gene_Name,
  Late_Up$Human_Gene_Name,
  EC_Markers,
  Fibrosis_Markers
)


# Append to the list of gene sets
names(lists_df) <- c("Venous", "Arterial", "Angiogenic", "Mature", "Early_Down",
                     "Early_Up", "Late_Down", "Late_Up", "EC_Markers", "Fibrosis_Markers")

names(lists_df)
data.class(lists_df)

# Initialize results with per-spot metadata
results <- pData(cds)  # or as.data.frame(colData(cds)) if you are fully in monocle3

# 3) Compute signature scores per spot and store in colData(cds)
#    aggregate_gene_expression expects a "gene.group" matrix with:
#      rownames = gene ids
#      column 1 = gene_short_name
#      column 2 = group label (0 or 1 for "in set")
#
#    We then pull the row "1" (genes in set) and attach scores
#    as new columns in colData(cds).

# For convenience, also keep a plain data.frame copy for fast inspection
# results <- as.data.frame(colData(cds))

for (name in names(lists_df)) {
  message("Computing signature: ", name)
  
  gene_set_gene_list <- lists_df[[name]]
  
  # membership matrix
  gene.group <- matrix(
    nrow = nrow(cds),
    ncol = 2
  )
  gene.group[, 1] <- as.matrix(rowData(cds)$gene_short_name)
  gene.group[, 2] <- as.numeric(gene.group[, 1] %in% gene_set_gene_list)
  rownames(gene.group) <- rownames(rowData(cds))
  
  # aggregate expression
  agg_expr <- aggregate_gene_expression(
    cds,
    gene.group,
    scale_agg_values = TRUE,
    norm_method      = "log",
    gene_agg_fun     = "sum"
  )
  
  # "1" row = genes in set
  sig_vec <- as.numeric(agg_expr["1", colnames(cds)])
  
  # attach to colData(cds) and results data.frame
  colData(cds)[, name] <- sig_vec
  results[[name]]      <- sig_vec
  
  rm(gene.group, agg_expr, sig_vec)
}

# Quick check
colnames(results)[grepl("Venous|Arterial|Angiogenic|Mature|Early_Down|Early_Up|Late_Down|Late_Up|EC_Markers|Fibrosis_Markers", colnames(results))]
head(results[, grepl("Venous|Arterial|Angiogenic|Mature|Early_Down|Early_Up|Late_Down|Late_Up|EC_Markers|Fibrosis_Markers", colnames(results)), drop = FALSE])

# we can view these scores on a UMAP 
pdf(file = "user/kford/git/MI_Spatial/plots/UMAP_EC_Markers.pdf", width = 6, height = 5)
plot_cells(cds, color_cells_by="EC_Markers", label_cell_groups = FALSE)
dev.off()

pdf(file = "user/kford/git/MI_Spatial/plots/UMAP_Fibrosis_Markers.pdf", width = 6, height = 5)
plot_cells(cds, color_cells_by="Fibrosis_Markers", label_cell_groups = FALSE)
dev.off()


# --------------------------------------------------------------
# 10. Plot spatial signature scores over high-res images
# --------------------------------------------------------------
#one sample only-
Venous_Plot <- plot_signature_spatial_sample(
  cds           = cds,
  images        = imgs,
  signature_col = "Venous",
  sample_id     = "P6_RZ_2",
  resolution    = "highres",
  palette       = "viridis",
  diverging_midpoint = 0
) 

Arterial_Plot <- plot_signature_spatial_sample(
  cds           = cds,
  images        = imgs,
  signature_col = "Arterial",
  sample_id     = "P1_CTRL",
  resolution    = "highres",
  palette       = "viridis",
  diverging_midpoint = 0
) 

Angiogenic_Plot <- plot_signature_spatial_sample(
  cds           = cds,
  images        = imgs,
  signature_col = "Angiogenic",
  sample_id     = "P1_CTRL",
  resolution    = "highres",
  palette       = "viridis",
  diverging_midpoint = 0
) 

Mature_Plot <- plot_signature_spatial_sample(
  cds           = cds,
  images        = imgs,
  signature_col = "Mature",
  sample_id     = "P1_CTRL",
  resolution    = "highres",
  palette       = "viridis",
  diverging_midpoint = 0
) 

Early_Down_Plot <- plot_signature_spatial_sample(
  cds           = cds,
  images        = imgs,
  signature_col = "Early_Down",
  sample_id     = "P1_CTRL",
  resolution    = "highres",
  palette       = "viridis",
  diverging_midpoint = 0
) 

Early_Up_Plot <- plot_signature_spatial_sample(
  cds           = cds,
  images        = imgs,
  signature_col = "Early_Up",
  sample_id     = "P1_CTRL",
  resolution    = "highres",
  palette       = "viridis",
  diverging_midpoint = 0
) 

Late_Down_Plot <- plot_signature_spatial_sample(
  cds           = cds,
  images        = imgs,
  signature_col = "Late_Down",
  sample_id     = "P1_CTRL",
  resolution    = "highres",
  palette       = "viridis",
  diverging_midpoint = 0
) 

Late_Up_Plot <- plot_signature_spatial_sample(
  cds           = cds,
  images        = imgs,
  signature_col = "Late_Up",
  sample_id     = "P1_CTRL",
  resolution    = "highres",
  palette       = "viridis",
  diverging_midpoint = 0
)

Gene_Number_Plots <- plot_signature_spatial_sample(
  cds           = cds,
  images        = imgs,
  signature_col = "num_genes_expressed",
  sample_id     = "P1_CTRL",
  resolution    = "highres",
  palette       = "sequential",
  diverging_midpoint = 0
) 

Arterial_Venous_Plot <- plot_signature_spatial_sample(
  cds           = cds,
  images        = imgs,
  signature_col = "Arterial_Venous_Enrichment",
  sample_id     = "P5_FZ",
  resolution    = "highres",
  palette       = "diverging",
  diverging_midpoint = 0
) 


EC_Markers_Plot <- plot_signature_spatial_sample(
  cds           = cds,
  images        = imgs,
  signature_col = "EC_Markers",
  sample_id     = "P1_CTRL",
  resolution    = "highres",
  palette       = "viridis",
  diverging_midpoint = 0
) 

Fibrosis_Markers_Plot <- plot_signature_spatial_sample(
  cds           = cds,
  images        = imgs,
  signature_col = "Fibrosis_Markers",
  sample_id     = "P1_CTRL",
  resolution    = "highres",
  palette       = "viridis",
  diverging_midpoint = 0
) 

Venous_Plot + Arterial_Plot + Angiogenic_Plot + Mature_Plot + patchwork::plot_layout(ncol = 2)
Early_Down_Plot + Early_Up_Plot + Late_Down_Plot + Late_Up_Plot + patchwork::plot_layout(ncol = 2)
Gene_Number_Plots + EC_Markers_Plot + patchwork::plot_layout(ncol = 2)


#iterate over all samples-
plots_venous_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Venous",
  resolution    = "highres",
  output_dir    = "user/kford/git/MI_Spatial/plots/venous_highres",
  file_prefix   = "venous_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_arterial_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Arterial",
  resolution    = "highres",
  output_dir    = "user/kford/git/MI_Spatial/plots/arterial_highres",
  file_prefix   = "arterial_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_angiogenic_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Angiogenic",
  resolution    = "highres",
  output_dir    = "user/kford/git/MI_Spatial/plots/angiogenic_highres",
  file_prefix   = "angiogenic_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_mature_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Mature",
  resolution    = "highres",
  output_dir    = "user/kford/git/MI_Spatial/plots/mature_highres",
  file_prefix   = "mature_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_early_down_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Early_Down",
  resolution    = "highres",
  output_dir    = "user/kford/git/MI_Spatial/plots/early_down_highres",
  file_prefix   = "early_down_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_early_up_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Early_Up",
  resolution    = "highres",
  output_dir    = "user/kford/git/MI_Spatial/plots/early_up_highres",
  file_prefix   = "early_up_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_late_down_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Late_Down",
  resolution    = "highres",
  output_dir    = "user/kford/git/MI_Spatial/plots/late_down_highres",
  file_prefix   = "late_down_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_late_up_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Late_Up",
  resolution    = "highres",
  output_dir    = "user/kford/git/MI_Spatial/plots/late_up_highres",
  file_prefix   = "late_up_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_ec_markers_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "EC_Markers",
  resolution    = "highres",
  output_dir    = "user/kford/git/MI_Spatial/plots/ec_markers_highres",
  file_prefix   = "ec_markers_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_fibrosis_markers_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Fibrosis_Markers",
  resolution    = "highres",
  output_dir    = "user/kford/git/MI_Spatial/plots/fibrosis_markers_highres",
  file_prefix   = "fibrosis_markers_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_gene_numbers_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "num_genes_expressed",
  resolution    = "highres",
  output_dir    = "user/kford/git/MI_Spatial/plots/num_genes_highres",
  file_prefix   = "late_up_",
  palette       = "sequential",
  diverging_midpoint = 0
)

# Changed point size from 0.5 to 1 in helpers for lowres
plots_venous_lowres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Venous",
  resolution    = "lowres",
  output_dir    = "user/kford/git/MI_Spatial/plots/venous_lowres",
  file_prefix   = "venous_lowres_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_arterial_lowres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Arterial",
  resolution    = "lowres",
  output_dir    = "user/kford/git/MI_Spatial/plots/arterial_lowres",
  file_prefix   = "arterial_lowres_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_late_up_lowres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Late_Up",
  resolution    = "lowres",
  output_dir    = "user/kford/git/MI_Spatial/plots/late_up_lowres",
  file_prefix   = "late_up_lowres_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_ec_markers_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "EC_Markers",
  resolution    = "lowres",
  output_dir    = "user/kford/git/MI_Spatial/plots/ec_markers_lowres",
  file_prefix   = "ec_markers_",
  palette       = "diverging",
  diverging_midpoint = 0
)

plots_ec_markers_lowres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "EC_Markers",
  resolution    = "lowres",
  output_dir    = "user/kford/git/MI_Spatial/plots/ec_markers_lowres",
  file_prefix   = "ec_markers_",
  palette       = "viridis",
  diverging_midpoint = 0
)

# For main figure 
Ctrl_Plot_EC <- plots_ec_markers_lowres[["P1_CTRL"]] + ggtitle("CTRL") + theme(legend.position = "NONE", title = element_text(size = 16, colour = "black"))
RZ_Plot_EC <- plots_ec_markers_lowres[["P6_RZ_2"]] + ggtitle("RZ") + theme(legend.position = "NONE", title = element_text(size = 16, colour = "black"))
BZ_Plot_EC <- plots_ec_markers_lowres[["P2_BZ"]] + ggtitle("BZ") + theme(legend.position = "NONE", title = element_text(size = 16, colour = "black"))
IZ_Plot_EC <- plots_ec_markers_lowres[["P2_IZ"]] + ggtitle("IZ") + theme(legend.position = "NONE", title = element_text(size = 16, colour = "black"))
FZ_Plot_EC <- plots_ec_markers_lowres[["P4_FZ"]] + ggtitle("FZ") + theme(legend.key.size = unit(1, 'cm'), 
                                                                         legend.key.height = unit(1, 'cm'), 
                                                                         legend.key.width = unit(1, 'cm'),
                                                                         legend.title = element_text(size=14, colour = "black"), 
                                                                         legend.text = element_text(size=12, colour = "black"),
                                                                         title = element_text(size = 16, colour = "black")) + labs(color = "EC Markers")

pdf("user/kford/git/MI_Spatial/plots/ec_markers_lowres_main_2.pdf", height = 5, width = 20)
Ctrl_Plot_EC + RZ_Plot_EC + BZ_Plot_EC + IZ_Plot_EC + FZ_Plot_EC + patchwork::plot_layout(ncol = 5)
dev.off()

# For this step we will need to load in the Arterial-Venous Residuals
# For right now, this is very clunky
# You will need to run the "Additional Figures and Calculations Visium Analysis Human"
# code after reaching the imgs step in this file, then come back to plot this

# Alternatively, run the code here:
# Goal: Plot residuals
res_ecSFGE <- read.csv("data/MI_Spatial/Residuals/Kuppe/res_ecSFGE.csv")
dim(res_ecSFGE)
# [1] 61771    12

colData <- colData(cds)
colData$X <- rownames(colData)

colData_merged <- merge(colData, res_ecSFGE, by = "X", all = TRUE)


colData_merged$Arterial_Venous_Residuals <- colData_merged$arterial_res - colData_merged$venous_res
colData_merged$Venous_Residuals <- colData_merged$venous_res

colData(cds)$Venous_Residuals <- colData_merged$Venous_Residuals

# I have this here because I need to know the bounds to set the limits for "viridis" in the helper code
summary(colData_merged$Arterial_Venous_Residuals)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
# -0.2462 -0.0210  0.0023  0.0000  0.0235  0.1873   31048 

plots_art_ven_residuals_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Arterial_Venous_Residuals",
  resolution    = "highres",
  output_dir    = "user/kford/git/MI_Spatial/plots/art_ven_highres",
  file_prefix   = "art_ven_residuals_",
  palette       = "viridis",
  diverging_midpoint = 0
)

plots_art_ven_residuals_highres[[3]]

# Need to fix the bounds below:
ven_residuals_highres <- plot_all_samples_signature_spatial(
  cds           = cds,
  images        = imgs,
  signature_col = "Venous_Residuals",
  resolution    = "highres",
  output_dir    = "user/kford/git/MI_Spatial/plots/ven_residuals_highres",
  file_prefix   = "art_ven_residuals_",
  palette       = "viridis",
  diverging_midpoint = 0
)

ven_residuals_highres[["P10_IZ"]]

ggplot() + 
  geom_raster(
    data = images_highres[images_highres$contains_spots == "yes", ],
    aes(x = x, y = y, fill = rgb.val)
  ) +
  scale_fill_identity() + 
  scale_y_reverse() +
  geom_point(
    data  = as.data.frame(colData(cds)),
    aes(x = x_highres, y = y_highres, colour = "Venous"),
    size  = 0.7,
    alpha = 0.8
  ) + 
  facet_wrap(~sample_label, scales = "free") + 
  theme_void() + 
  theme(
    text         = element_text(size = 24, color = "black"), 
    legend.text  = element_text(size = 12, color = "black"),
    legend.title = element_text(size = 12, color = "black"),
    aspect.ratio = 1
  ) +
  guides(colour = guide_legend(override.aes = list(size = 5)))



