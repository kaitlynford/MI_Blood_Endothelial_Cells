#### Venn Diagrams and Intersections Across Time ####
# Katie Ford
# November 6, 2024

##### Preliminaries #####

###### Establish the working directory ######
setwd("/data/hps/assoc/private/chavkin_lab/user/kford")

###### Load packages ######
library(ggvenn)
library(here)
library(RColorBrewer)

#### Choose colors for upregulated and downregulated genes ####
colorDOWN <- colorRampPalette(rev(c("#FFFFFF", "#008080")))(255)[c(150, 100, 50, 1)]
colorUP <- colorRampPalette(rev(c("#FFFFFF", "#ff7f50")))(255)[c(150, 100, 50, 1)]

#### Day 3 vs Day 0 ####
##### Read in differentially expressed CSVs #####
Day3_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day3_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)
Day3_files <- Day3_files[14] 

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

#### Day 7 vs Day 0 ####
##### Read in differentially expressed CSVs #####
Day7_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day7_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)
Day7_files <- Day7_files[14] 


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


#### Day 14 vs Day 0 ####
##### Read in differentially expressed CSVs #####
Day14_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day14_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)
Day14_files <- Day14_files[14] 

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

#### Day 28 vs Day 0 ####
##### Read in differentially expressed CSVs #####
Day28_files <- list.files(path="git/blood_endothelial_project/DE_lists/Day28_vs_Day0/No_Latent_Variable", pattern="*.csv", full.names=TRUE, recursive=FALSE)
Day28_files <- Day28_files[14] 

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


#### Venn Diagrams ####
##### Upregulated #####
All_Up <- list(Upregulated_Lists_Day_3$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day3_UP, Upregulated_Lists_Day_7$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day7_UP, 
               Upregulated_Lists_Day_14$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day14_UP, Upregulated_Lists_Day_28$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day28_UP)

names(All_Up) <- c("Day3", "Day7", "Day14", "Day28")


All_Up_Venn <- ggvenn(All_Up,
                      fill_color = colorUP,
                      stroke_size = 0.25,
                      set_name_size = 5,
                      text_size =5,
                      show_percentage = FALSE) + coord_cartesian(clip="off")

All_Down <- list(Downregulated_Lists_Day_3$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day3_DOWN, Downregulated_Lists_Day_7$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day7_DOWN, 
                 Downregulated_Lists_Day_14$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day14_DOWN, Downregulated_Lists_Day_28$Wilcox_All_Subtypes_Markers_no_LV_0.25min_Day28_DOWN)

names(All_Down) <- c("Day3", "Day7", "Day14", "Day28")


All_Down_Venn <- ggvenn(All_Down,
                        fill_color = colorDOWN,
                        stroke_size = 0.25,
                        set_name_size = 5,
                        text_size =5,
                        show_percentage = FALSE) + coord_cartesian(clip="off")

pdf(here("git", "blood_endothelial_project", "figures", "121924","VennDiagrams_All_Subtypes_Wilcox_0.25.pdf"), height = 6, width = 10)
All_Up_Venn + All_Down_Venn + patchwork::plot_layout(nrow = 1)
dev.off()



















