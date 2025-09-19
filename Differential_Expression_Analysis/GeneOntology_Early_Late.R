#### Functional Enrichment Analysis for Early and Late Responders ####
## Katie Ford
## November 19, 2024

## Summary
# Over time, the functions implicated by MI may change in different populations.
# To understand whether early (Days 3, 3+7, 7) or late (Days 14, 14+28, 28) are
# implicated in different populations, we are going to pool these groups together
# within each subset and perform functional enrichment analysis on these terms and then 
# intersect with our terms of interest.

# This is with the Wilcox DE results, 0.25 filter, no latent variable

##### Establish the working directory #####
setwd("/data/hps/assoc/private/chavkin_lab/user/kford")

#### Load Packages ####
library(clusterProfiler)
library(ggplot2)
library(dplyr)
library(org.Mm.eg.db)
library(readxl)
library(writexl)

#### Day 3 vs Day 0 ####
##### Read in differentially expressed CSVs #####
Day3_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day3_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]

# Subset to keep only the file name, and remove the path
Day3_names <- sub("git/blood_endothelial_project/DE_lists/Day3_vs_Day0/No_Latent_Variable/", "", Day3_files)
Day3_names_up <- sub(".csv", "_Day3_UP", Day3_names)
Day3_names_down <- sub(".csv", "_Day3_DOWN", Day3_names)

# Obtain just the list of gene names ("X")
Upregulated_Lists_Day_3 <- lapply(Day3_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  DEGs <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC > 0)
  Final <- DEGs$X
})

# Replace the names of the lists with the names of the files
names(Upregulated_Lists_Day_3) <- Day3_names_up

# Repeat for downregulated
Downregulated_Lists_Day_3 <- lapply(Day3_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  DEGs <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC < 0)
  Final <- DEGs$X
})

# Replace the names of the lists with the names of the files
names(Downregulated_Lists_Day_3) <- Day3_names_down

Background_Day_3 <- lapply(Day3_files, function(x) {
  read.csv(x, header=TRUE, sep = ",")
})

names(Background_Day_3) <- c("All", "Angiogenic", "Arterial", "CapArt", "Capillary", "CapVen", "Interferon", "Venous")

#### Day 7 vs Day 0 ####
##### Read in differentially expressed CSVs #####
Day7_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day7_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]


# Subset to keep only the file name, and remove the path
Day7_names <- sub("git/blood_endothelial_project/DE_lists/Day7_vs_Day0/No_Latent_Variable/", "", Day7_files)
Day7_names_up <- sub(".csv", "_Day7_UP", Day7_names)
Day7_names_down <- sub(".csv", "_Day7_DOWN", Day7_names)

# Obtain just the list of gene names ("X")
Upregulated_Lists_Day_7 <- lapply(Day7_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  DEGs <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC > 0)
  Final <- DEGs$X
})

# Replace the names of the lists with the names of the files
names(Upregulated_Lists_Day_7) <- Day7_names_up

# Repeat for downregulated
Downregulated_Lists_Day_7 <- lapply(Day7_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  DEGs <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC < 0)
  Final <- DEGs$X
})

# Replace the names of the lists with the names of the files
names(Downregulated_Lists_Day_7) <- Day7_names_down

Background_Day_7 <- lapply(Day7_files, function(x) {
  read.csv(x, header=TRUE, sep = ",")
})

names(Background_Day_7) <- c("All", "Angiogenic", "Arterial", "CapArt", "Capillary", "CapVen", "Interferon", "Venous")

#### Day 14 vs Day 0 ####
##### Read in differentially expressed CSVs #####
Day14_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day14_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]

# Subset to keep only the file name, and remove the path
Day14_names <- sub("git/blood_endothelial_project/DE_lists/Day14_vs_Day0/No_Latent_Variable/", "", Day14_files)
Day14_names_up <- sub(".csv", "_Day14_UP", Day14_names)
Day14_names_down <- sub(".csv", "_Day14_DOWN", Day14_names)

# Obtain just the list of gene names ("X")
Upregulated_Lists_Day_14 <- lapply(Day14_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  DEGs <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC > 0)
  Final <- DEGs$X
})

# Replace the names of the lists with the names of the files
names(Upregulated_Lists_Day_14) <- Day14_names_up

# Repeat for downregulated
Downregulated_Lists_Day_14 <- lapply(Day14_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  DEGs <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC < 0)
  Final <- DEGs$X
})

# Replace the names of the lists with the names of the files
names(Downregulated_Lists_Day_14) <- Day14_names_down

Background_Day_14 <- lapply(Day14_files, function(x) {
  read.csv(x, header=TRUE, sep = ",")
})

names(Background_Day_14) <- c("All", "Angiogenic", "Arterial", "CapArt", "Capillary", "CapVen", "Interferon", "Venous")

#### Day 28 vs Day 0 ####
##### Read in differentially expressed CSVs #####
Day28_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day28_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)[c(14, 17, 20, 23, 26, 29, 32, 35)]

# Subset to keep only the file name, and remove the path
Day28_names <- sub("git/blood_endothelial_project/DE_lists/Day28_vs_Day0/No_Latent_Variable/", "", Day28_files)
Day28_names_up <- sub(".csv", "_Day28_UP", Day28_names)
Day28_names_down <- sub(".csv", "_Day28_DOWN", Day28_names)

# Obtain just the list of gene names ("X")
Upregulated_Lists_Day_28 <- lapply(Day28_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  DEGs <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC > 0)
  Final <- DEGs$X
})

# Replace the names of the lists with the names of the files
names(Upregulated_Lists_Day_28) <- Day28_names_up

# Repeat for downregulated
Downregulated_Lists_Day_28 <- lapply(Day28_files, function(x) {
  table <- read.csv(x, header=TRUE, sep = ",") # load file
  DEGs <- dplyr::filter(table, p_val_adj < 0.05 & avg_log2FC < 0)
  Final <- DEGs$X
})

# Replace the names of the lists with the names of the files
names(Downregulated_Lists_Day_28) <- Day28_names_down

Background_Day_28 <- lapply(Day28_files, function(x) {
  read.csv(x, header=TRUE, sep = ",")
})

names(Background_Day_28) <- c("All", "Angiogenic", "Arterial", "CapArt", "Capillary", "CapVen", "Interferon", "Venous")

List_of_DFs <- c(Upregulated_Lists_Day_3, 
                 Upregulated_Lists_Day_7, 
                 Upregulated_Lists_Day_14, 
                 Upregulated_Lists_Day_28, 
                 Downregulated_Lists_Day_3,
                 Downregulated_Lists_Day_7,
                 Downregulated_Lists_Day_14,
                 Downregulated_Lists_Day_28)

AllSubtypes_List_UP <- List_of_DFs[c(1, 9, 17, 25)]
AllSubtypes_List_DOWN <- List_of_DFs[c(33, 41, 49, 57)]
names(AllSubtypes_List_UP) <- c("Day3", "Day7", "Day14", "Day28")
names(AllSubtypes_List_DOWN) <- c("Day3", "Day7", "Day14", "Day28")

Early_AllSubtypes_UP <- setdiff(c(AllSubtypes_List_UP$Day3, AllSubtypes_List_UP$Day7), c(AllSubtypes_List_UP$Day14, AllSubtypes_List_UP$Day28))
Late_AllSubtypes_UP <- setdiff(c(AllSubtypes_List_UP$Day14, AllSubtypes_List_UP$Day28), c(AllSubtypes_List_UP$Day3, AllSubtypes_List_UP$Day7))
Early_AllSubtypes_DOWN <- setdiff(c(AllSubtypes_List_DOWN$Day3, AllSubtypes_List_DOWN$Day7), c(AllSubtypes_List_DOWN$Day14, AllSubtypes_List_DOWN$Day28))
Late_AllSubtypes_DOWN <- setdiff(c(AllSubtypes_List_DOWN$Day14, AllSubtypes_List_DOWN$Day28), c(AllSubtypes_List_DOWN$Day3, AllSubtypes_List_DOWN$Day7))


Angiogenic_List_UP <- List_of_DFs[c(2, 10, 18, 26)]
Angiogenic_List_DOWN <- List_of_DFs[c(34, 42, 50, 58)]
names(Angiogenic_List_UP) <- c("Day3", "Day7", "Day14", "Day28")
names(Angiogenic_List_DOWN) <- c("Day3", "Day7", "Day14", "Day28")

Early_Angiogenic_UP <- setdiff(c(Angiogenic_List_UP$Day3, Angiogenic_List_UP$Day7), c(Angiogenic_List_UP$Day14, Angiogenic_List_UP$Day28))
Late_Angiogenic_UP <- setdiff(c(Angiogenic_List_UP$Day14, Angiogenic_List_UP$Day28), c(Angiogenic_List_UP$Day3, Angiogenic_List_UP$Day7))
Early_Angiogenic_DOWN <- setdiff(c(Angiogenic_List_DOWN$Day3, Angiogenic_List_DOWN$Day7), c(Angiogenic_List_DOWN$Day14, Angiogenic_List_DOWN$Day28))
Late_Angiogenic_DOWN <- setdiff(c(Angiogenic_List_DOWN$Day14, Angiogenic_List_DOWN$Day28), c(Angiogenic_List_DOWN$Day3, Angiogenic_List_DOWN$Day7))

Arterial_List_UP <- List_of_DFs[c(3,  11, 19, 27)]
Arterial_List_DOWN <- List_of_DFs[c(35, 43, 51, 59)]
names(Arterial_List_UP) <- c("Day3", "Day7", "Day14", "Day28")
names(Arterial_List_DOWN) <- c("Day3", "Day7", "Day14", "Day28")

Early_Arterial_UP <- setdiff(c(Arterial_List_UP$Day3, Arterial_List_UP$Day7), c(Arterial_List_UP$Day14, Arterial_List_UP$Day28))
Late_Arterial_UP <- setdiff(c(Arterial_List_UP$Day14, Arterial_List_UP$Day28), c(Arterial_List_UP$Day3, Arterial_List_UP$Day7))
Early_Arterial_DOWN <- setdiff(c(Arterial_List_DOWN$Day3, Arterial_List_DOWN$Day7), c(Arterial_List_DOWN$Day14, Arterial_List_DOWN$Day28))
Late_Arterial_DOWN <- setdiff(c(Arterial_List_DOWN$Day14, Arterial_List_DOWN$Day28), c(Arterial_List_DOWN$Day3, Arterial_List_DOWN$Day7))

CapArt_List_UP <- List_of_DFs[c(4, 12, 20, 28)]
CapArt_List_DOWN <- List_of_DFs[c(36, 44, 52, 60)]
names(CapArt_List_UP) <- c("Day3", "Day7", "Day14", "Day28")
names(CapArt_List_DOWN) <- c("Day3", "Day7", "Day14", "Day28")

Early_CapArt_UP <- setdiff(c(CapArt_List_UP$Day3, CapArt_List_UP$Day7), c(CapArt_List_UP$Day14, CapArt_List_UP$Day28))
Late_CapArt_UP <- setdiff(c(CapArt_List_UP$Day14, CapArt_List_UP$Day28), c(CapArt_List_UP$Day3, CapArt_List_UP$Day7))
Early_CapArt_DOWN <- setdiff(c(CapArt_List_DOWN$Day3, CapArt_List_DOWN$Day7), c(CapArt_List_DOWN$Day14, CapArt_List_DOWN$Day28))
Late_CapArt_DOWN <- setdiff(c(CapArt_List_DOWN$Day14, CapArt_List_DOWN$Day28), c(CapArt_List_DOWN$Day3, CapArt_List_DOWN$Day7))

Capillary_List_UP <- List_of_DFs[c(5, 13, 21, 29)]
Capillary_List_DOWN <- List_of_DFs[c(37, 45, 53, 61)]
names(Capillary_List_UP) <- c("Day3", "Day7", "Day14", "Day28")
names(Capillary_List_DOWN) <- c("Day3", "Day7", "Day14", "Day28")

Early_Capillary_UP <- setdiff(c(Capillary_List_UP$Day3, Capillary_List_UP$Day7), c(Capillary_List_UP$Day14, Capillary_List_UP$Day28))
Late_Capillary_UP <- setdiff(c(Capillary_List_UP$Day14, Capillary_List_UP$Day28), c(Capillary_List_UP$Day3, Capillary_List_UP$Day7))
Early_Capillary_DOWN <- setdiff(c(Capillary_List_DOWN$Day3, Capillary_List_DOWN$Day7), c(Capillary_List_DOWN$Day14, Capillary_List_DOWN$Day28))
Late_Capillary_DOWN <- setdiff(c(Capillary_List_DOWN$Day14, Capillary_List_DOWN$Day28), c(Capillary_List_DOWN$Day3, Capillary_List_DOWN$Day7))

CapVen_List_UP <- List_of_DFs[c(6, 14, 22, 30)]
CapVen_List_DOWN <- List_of_DFs[c(38, 46, 54, 62)]
names(CapVen_List_UP) <- c("Day3", "Day7", "Day14", "Day28")
names(CapVen_List_DOWN) <- c("Day3", "Day7", "Day14", "Day28")

Early_CapVen_UP <- setdiff(c(CapVen_List_UP$Day3, CapVen_List_UP$Day7), c(CapVen_List_UP$Day14, CapVen_List_UP$Day28))
Late_CapVen_UP <- setdiff(c(CapVen_List_UP$Day14, CapVen_List_UP$Day28), c(CapVen_List_UP$Day3, CapVen_List_UP$Day7))
Early_CapVen_DOWN <- setdiff(c(CapVen_List_DOWN$Day3, CapVen_List_DOWN$Day7), c(CapVen_List_DOWN$Day14, CapVen_List_DOWN$Day28))
Late_CapVen_DOWN <- setdiff(c(CapVen_List_DOWN$Day14, CapVen_List_DOWN$Day28), c(CapVen_List_DOWN$Day3, CapVen_List_DOWN$Day7))

Interferon_List_UP <- List_of_DFs[c(7, 15, 23, 31)]
Interferon_List_DOWN <- List_of_DFs[c(39, 47, 55, 63)]
names(Interferon_List_UP) <- c("Day3", "Day7", "Day14", "Day28")
names(Interferon_List_DOWN) <- c("Day3", "Day7", "Day14", "Day28")

Early_Interferon_UP <- setdiff(c(Interferon_List_UP$Day3, Interferon_List_UP$Day7), c(Interferon_List_UP$Day14, Interferon_List_UP$Day28))
Late_Interferon_UP <- setdiff(c(Interferon_List_UP$Day14, Interferon_List_UP$Day28), c(Interferon_List_UP$Day3, Interferon_List_UP$Day7))
Early_Interferon_DOWN <- setdiff(c(Interferon_List_DOWN$Day3, Interferon_List_DOWN$Day7), c(Interferon_List_DOWN$Day14, Interferon_List_DOWN$Day28))
Late_Interferon_DOWN <- setdiff(c(Interferon_List_DOWN$Day14, Interferon_List_DOWN$Day28), c(Interferon_List_DOWN$Day3, Interferon_List_DOWN$Day7))

Venous_List_UP <- List_of_DFs[c(8, 16, 24, 32)]
Venous_List_DOWN <- List_of_DFs[c(40, 48, 56, 64)]
names(Venous_List_UP) <- c("Day3", "Day7", "Day14", "Day28")
names(Venous_List_DOWN) <- c("Day3", "Day7", "Day14", "Day28")

Early_Venous_UP <- setdiff(c(Venous_List_UP$Day3, Venous_List_UP$Day7), c(Venous_List_UP$Day14, Venous_List_UP$Day28))
Late_Venous_UP <- setdiff(c(Venous_List_UP$Day14, Venous_List_UP$Day28), c(Venous_List_UP$Day3, Venous_List_UP$Day7))
Early_Venous_DOWN <- setdiff(c(Venous_List_DOWN$Day3, Venous_List_DOWN$Day7), c(Venous_List_DOWN$Day14, Venous_List_DOWN$Day28))
Late_Venous_DOWN <- setdiff(c(Venous_List_DOWN$Day14, Venous_List_DOWN$Day28), c(Venous_List_DOWN$Day3, Venous_List_DOWN$Day7))

EnrichmentLists_UP <- list(Early_AllSubtypes_UP, Late_AllSubtypes_UP,
                           Early_Angiogenic_UP, Late_Angiogenic_UP,
                           Early_Arterial_UP, Late_Arterial_UP,
                           Early_CapArt_UP, Late_CapArt_UP,
                           Early_Capillary_UP, Late_Capillary_UP,
                           Early_CapVen_UP, Late_CapVen_UP,
                           Early_Interferon_UP, Late_Interferon_UP,
                           Early_Venous_UP, Late_Venous_UP)

EnrichmentLists_DOWN <- list(Early_AllSubtypes_DOWN, Late_AllSubtypes_DOWN,
                             Early_Angiogenic_DOWN, Late_Angiogenic_DOWN,
                           Early_Arterial_DOWN, Late_Arterial_DOWN,
                           Early_CapArt_DOWN, Late_CapArt_DOWN,
                           Early_Capillary_DOWN, Late_Capillary_DOWN,
                           Early_CapVen_DOWN, Late_CapVen_DOWN,
                           Early_Interferon_DOWN, Late_Interferon_DOWN,
                           Early_Venous_DOWN, Late_Venous_DOWN)

names(EnrichmentLists_UP) <- c("Early_All", "Late_All",
                               "Early_Angiogenic", "Late_Angiogenic",
                               "Early_Arterial", "Late_Arterial",
                               "Early_CapArt", "Late_CapArt",
                               "Early_Capillary", "Late_Capillary",
                               "Early_CapVen", "Late_CapVen",
                               "Early_Interferon", "Late_Interferon",
                               "Early_Venous","Late_Venous")

names(EnrichmentLists_DOWN) <- c("Early_All", "Late_All",
                                 "Early_Angiogenic", "Late_Angiogenic",
                               "Early_Arterial", "Late_Arterial",
                               "Early_CapArt", "Late_CapArt",
                               "Early_Capillary", "Late_Capillary",
                               "Early_CapVen", "Late_CapVen",
                               "Early_Interferon", "Late_Interferon",
                               "Early_Venous","Late_Venous")

## Save early/late responders in an excel file (notice reloaded to save to CSV for later analysis)
# write.xlsx(EnrichmentLists_UP, file = here("git", "blood_endothelial_project", "DE_lists", "Early_and_Late_Wilcox_0.25_Upregulated_Genes.xlsx"))
# write.xlsx(EnrichmentLists_DOWN, file = here("git", "blood_endothelial_project", "DE_lists", "Early_and_Late_Wilcox_0.25_Downregulated_Genes.xlsx"))
# EnrichmentLists_Early_All_Up <- read_excel(path = here("git", "blood_endothelial_project", "DE_lists", "Early_and_Late_Wilcox_0.25_Upregulated_Genes.xlsx"), sheet = 1, col_names = FALSE)
# EnrichmentLists_Late_All_Up <- read_excel(path = here("git", "blood_endothelial_project", "DE_lists", "Early_and_Late_Wilcox_0.25_Upregulated_Genes.xlsx"), sheet = 2, col_names = FALSE)
# EnrichmentLists_Early_All_Down <- read_excel(path = here("git", "blood_endothelial_project", "DE_lists", "Early_and_Late_Wilcox_0.25_Downregulated_Genes.xlsx"), sheet = 1, col_names = FALSE)
# EnrichmentLists_Late_All_Down <- read_excel(path = here("git", "blood_endothelial_project", "DE_lists", "Early_and_Late_Wilcox_0.25_Downregulated_Genes.xlsx"), sheet =2, col_names = FALSE)

# write.csv(EnrichmentLists_Early_All_Up, file = here("git", "blood_endothelial_project", "DE_lists", "Early_Late_DEG_Lists", "EnrichmentLists_Early_All_Up.csv"))
# write.csv(EnrichmentLists_Late_All_Up, file = here("git", "blood_endothelial_project", "DE_lists", "Early_Late_DEG_Lists", "EnrichmentLists_Late_All_Up.csv"))

# write.csv(EnrichmentLists_Early_All_Down, file = here("git", "blood_endothelial_project", "DE_lists", "Early_Late_DEG_Lists", "EnrichmentLists_Early_All_Down.csv"))
# write.csv(EnrichmentLists_Late_All_Down, file = here("git", "blood_endothelial_project", "DE_lists", "Early_Late_DEG_Lists", "EnrichmentLists_Late_All_Down.csv"))


Early_All_Background <- BiocGenerics::union(Background_Day_3$All$X, Background_Day_7$All$X)
Late_All_Background <- BiocGenerics::union(Background_Day_14$All$X, Background_Day_28$All$X)

Early_Angiogenic_Background <- BiocGenerics::union(Background_Day_3$Angiogenic$X, Background_Day_7$Angiogenic$X)
Late_Angiogenic_Background <- BiocGenerics::union(Background_Day_14$Angiogenic$X, Background_Day_28$Angiogenic$X)

Early_Arterial_Background <- BiocGenerics::union(Background_Day_3$Arterial$X, Background_Day_7$Arterial$X)
Late_Arterial_Background <- BiocGenerics::union(Background_Day_14$Arterial$X, Background_Day_28$Arterial$X)

Early_CapArt_Background <- BiocGenerics::union(Background_Day_3$CapArt$X, Background_Day_7$CapArt$X)
Late_CapArt_Background <- BiocGenerics::union(Background_Day_14$CapArt$X, Background_Day_28$CapArt$X)

Early_Capillary_Background <- BiocGenerics::union(Background_Day_3$Capillary$X, Background_Day_7$Capillary$X)
Late_Capillary_Background <- BiocGenerics::union(Background_Day_14$Capillary$X, Background_Day_28$Capillary$X)

Early_CapVen_Background <- BiocGenerics::union(Background_Day_3$CapVen$X, Background_Day_7$CapVen$X)
Late_CapVen_Background <- BiocGenerics::union(Background_Day_14$CapVen$X, Background_Day_28$CapVen$X)

Early_Interferon_Background <- BiocGenerics::union(Background_Day_3$Interferon$X, Background_Day_7$Interferon$X)
Late_Interferon_Background <- BiocGenerics::union(Background_Day_14$Interferon$X, Background_Day_28$Interferon$X)

Early_Venous_Background <- BiocGenerics::union(Background_Day_3$Venous$X, Background_Day_7$Venous$X)
Late_Venous_Background <- BiocGenerics::union(Background_Day_14$Venous$X, Background_Day_28$Venous$X)

All_Backgrounds <- list(Early_All_Background, Late_All_Background,
                        Early_Angiogenic_Background, Late_Angiogenic_Background,
                        Early_Arterial_Background, Late_Arterial_Background,
                        Early_CapArt_Background, Late_CapArt_Background,
                        Early_Capillary_Background, Late_Capillary_Background,
                        Early_CapVen_Background, Late_CapVen_Background,
                        Early_Interferon_Background, Late_Interferon_Background,
                        Early_Venous_Background, Late_Venous_Background)

names(All_Backgrounds) <- c("All_Early", "All_Late",
                            "Angiogenic_Early", "Angiogenic_Late",
                            "Arterial_Early", "Arterial_Late", 
                            "CapArt_Early", "CapArt_Late", 
                            "Capillary_Early", "Capillary_Late",
                            "CapVen_Early", "CapVen_Late",
                            "Interferon_Early", "Interferon_Late", 
                            "Venous_Early", "Venous_Late")

for (i in 1:length(EnrichmentLists_UP)){
  Enrich_UP <- clusterProfiler::enrichGO(gene = EnrichmentLists_UP[[i]], OrgDb = 'org.Mm.eg.db', keyType = "SYMBOL", ont = "ALL",
                                                    pvalueCutoff = 0.05, pAdjustMethod = "BH", universe = All_Backgrounds[[i]])
  assign(paste0("Upregulated.", names(EnrichmentLists_UP)[i], ".GoTerms"), Enrich_UP)
  write.csv(Enrich_UP, file = here("git", "blood_endothelial_project", "DE_lists", "Functional_Enrichment_Analysis", "Early_and_Late_Responders_Wilcox", paste0("082825_Upregulated_", names(EnrichmentLists_UP)[i], "_GO_Terms.csv")))
}



for (i in 1:length(EnrichmentLists_DOWN)){
  Enrich_DOWN <- clusterProfiler::enrichGO(gene = EnrichmentLists_DOWN[[i]], OrgDb = 'org.Mm.eg.db', keyType = "SYMBOL", ont = "ALL",
                                                      pvalueCutoff = 0.05, pAdjustMethod = "BH", universe = All_Backgrounds[[i]])
  assign(paste0("Downregulated.", names(EnrichmentLists_DOWN)[i], ".GoTerms"), Enrich_DOWN)
  write.csv(Enrich_DOWN, file = here("git", "blood_endothelial_project", "DE_lists", "Functional_Enrichment_Analysis", "Early_and_Late_Responders_Wilcox", paste0("082825_Downregulated_", names(EnrichmentLists_DOWN)[i], "_GO_Terms.csv")))
}

sink('082825_GO_Early_Late_SessionInfo.txt')
sessionInfo()
sink()
