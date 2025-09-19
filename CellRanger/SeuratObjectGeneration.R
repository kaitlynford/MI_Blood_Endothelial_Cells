
library(Seurat)
library(tidyverse)

# Farbehi et al. eLife 2019 
Fa_data <- Read10X_h5("Farbehi2019Elife/Farbehi2019_aggr/outs/count/filtered_feature_bc_matrix.h5")
samples <- read.csv("Farbehi2019Elife/Farbehi2019_aggr/outs/aggregation.csv")
cellcodes <- as.data.frame(Fa_data@Dimnames[[2]])
colnames(cellcodes) <- "barcodes"
rownames(cellcodes) <- cellcodes$barcodes
cellcodes$libcodes <- as.factor(gsub(pattern=".+-", replacement="", cellcodes$barcodes))
cellcodes$samples <- as.vector(samples$library_id[cellcodes$libcodes])
sampleidentity <- cellcodes["samples"]
Fa_so <- CreateSeuratObject(Fa_data, meta.data = sampleidentity, min.cells = 10, project = "Farbehi") # Filtering from manuscript methods section
rm(cellcodes, sampleidentity, samples)
Fa_so[["percent.mt"]] <- PercentageFeatureSet(Fa_so, pattern = "^mt-")
Fa_so <- subset(Fa_so, subset = nFeature_RNA > 200 & nFeature_RNA < 4000 & percent.mt < 5) # Filtering from manuscript methods section
Fa_so <- NormalizeData(Fa_so)
Fa_so <- FindVariableFeatures(Fa_so, selection.method = "vst", nfeatures = 2000)
Fa_so <- ScaleData(Fa_so, features = rownames(Fa_so)) # Scale all genes
Fa_so <- RunPCA(Fa_so)
Fa_so <- FindNeighbors(Fa_so, dims = 1:20)
Fa_so <- FindClusters(Fa_so, resolution = 0.5)
Fa_so <- RunUMAP(Fa_so, dims = 1:20)
saveRDS(Fa_so, "Fa_so.rds")

# Forte et al. Cell Reports 2020
Fo_data <- Read10X_h5("Forte2020CellReports/ForteMI_aggr/outs/count/filtered_feature_bc_matrix.h5")
samples <- read.csv("Forte2020CellReports/ForteMI_aggr/outs/aggregation.csv")
cellcodes <- as.data.frame(Fo_data@Dimnames[[2]])
colnames(cellcodes) <- "barcodes"
rownames(cellcodes) <- cellcodes$barcodes
cellcodes$libcodes <- as.factor(gsub(pattern=".+-", replacement="", cellcodes$barcodes))
cellcodes$samples <- as.vector(samples$library_id[cellcodes$libcodes])
sampleidentity <- cellcodes["samples"]
Fo_so <- CreateSeuratObject(Fo_data, meta.data = sampleidentity, project = "Forte") # Filtering from manuscript methods section
rm(samples, cellcodes, sampleidentity)
Fo_so[["percent.mt"]] <- PercentageFeatureSet(Fo_so, pattern = "^mt-")
Fo_so <- subset(Fo_so, subset = nFeature_RNA > 500 & nFeature_RNA < 5000 & percent.mt < 10 & nCount_RNA < 15000) # Filtering from manuscript methods section
Fo_so <- NormalizeData(Fo_so)
Fo_so <- FindVariableFeatures(Fo_so, selection.method = "vst", nfeatures = 2000)
Fo_so <- ScaleData(Fo_so, features = rownames(Fo_so))
Fo_so <- RunPCA(Fo_so)
Fo_so <- FindNeighbors(Fo_so, dims = 1:20)
Fo_so <- FindClusters(Fo_so, resolution = 0.5)
Fo_so <- RunUMAP(Fo_so, dims = 1:20)
saveRDS(Fo_so, "Fo_so.rds")

# Tombor et al. Nature Communications 2021
To_data <- Read10X_h5("Tombor2021NatComm/Tombor2021_aggr/outs/count/filtered_feature_bc_matrix.h5")
samples <- read.csv("Tombor2021NatComm/Tombor2021_aggr/outs/aggregation.csv")
cellcodes <- as.data.frame(To_data@Dimnames[[2]])
colnames(cellcodes) <- "barcodes"
rownames(cellcodes) <- cellcodes$barcodes
cellcodes$libcodes <- as.factor(gsub(pattern=".+-", replacement="", cellcodes$barcodes))
cellcodes$samples <- as.vector(samples$library_id[cellcodes$libcodes])
sampleidentity <- cellcodes["samples"]
To_so <- CreateSeuratObject(To_data, meta.data = sampleidentity, min.features = 200, project = "Tombor") # Filtering from manuscript methods section
rm(cellcodes, sampleidentity, samples)
To_so[["percent.mt"]] <- PercentageFeatureSet(To_so, pattern = "^mt-")
quantile(To_so$nCount_RNA, probs = c(0.01, 0.95))
quantile(To_so$nFeature_RNA, probs = c(0.01, 0.95))
To_so <- subset(To_so, subset = nFeature_RNA > 325 & nFeature_RNA < 2744 & percent.mt < 10 & nCount_RNA > 566 & nCount_RNA < 9933) # Filtering from manuscript methods section
To_so <- NormalizeData(To_so)
To_so <- FindVariableFeatures(To_so, selection.method = "vst", nfeatures = 2000)
To_so <- ScaleData(To_so, features = rownames(To_so))
To_so <- RunPCA(To_so)
To_so <- FindNeighbors(To_so, dims = 1:20)
To_so <- FindClusters(To_so, resolution = 0.5)
To_so <- RunUMAP(To_so, dims = 1:20)
saveRDS(To_so, "To_so.rds")
