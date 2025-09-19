#### Bar Plot for Early/Late Up/Down ####
## Katie Ford
## 16 September 2025

###### Establish the working directory ######
setwd("/data/hps/assoc/private/chavkin_lab/user/kford")

##### Load Packages #####
library(ggplot2)
library(dplyr)
library(here)
library(ggpubr)

#### Read Files ####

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


#### Bar Plots ####
Up_Early_All_GO_Number <- length(Early_AllSubtypes_UP)
Down_Early_All_GO_Number <- -length(Early_AllSubtypes_DOWN)
Up_Late_All_GO_Number <- length(Late_AllSubtypes_UP)
Down_Late_All_GO_Number <- -length(Late_AllSubtypes_DOWN)

BarPlot_DF <- data.frame("Category" = rep(c("Early", "Late"), each = 2),
                      "Category_Detailed" = c("Early_Up", "Early_Down", "Late_Up", "Late_Down"),
                      "Term_Number" = c(Up_Early_All_GO_Number, Down_Early_All_GO_Number,
                                        Up_Late_All_GO_Number, Down_Late_All_GO_Number),
                      "Order" = 1:4)

BarPlot <- ggplot2::ggplot(data = BarPlot_DF, mapping = aes(x = reorder(Category, Order),
                                                            y = Term_Number,
                                                            fill = Category_Detailed,
                                                            label = Term_Number)) + 
  geom_col() +
  scale_fill_manual(values = c("Early_Up" = "#FFB194",
                               "Early_Down" = "#64B2B2",
                               "Late_Up" = "#FF7F50",
                               "Late_Down" = "#008080"),
                    guide = "none") +
  geom_text(vjust = -0.5) +
  theme_bw() +
  theme(axis.text = element_text(size=12, color = "black"), axis.title = element_text(size=12, color = "black"),
        legend.position = "none", axis.line.y = element_line("black"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) + 
  geom_hline(yintercept = 0) +
  scale_y_continuous(limits = c(-230, 350), breaks = c(-200, -100, 0, 100, 200, 300)) +
  labs(x = NULL, y = "Number of DEGs")

pdf(here("git", "blood_endothelial_project", "figures", "091625", "BarPlot_Early_Late_DEGs.pdf"), height = 6, width = 4)
BarPlot
dev.off()
