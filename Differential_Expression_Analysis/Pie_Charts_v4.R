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
colorUP_RAMP <- colorRampPalette(rev(c("#FFFFFF", "#ff7f50")))(255)
colorDOWN_RAMP <- colorRampPalette(rev(c("#FFFFFF", "#008080")))(255)

colorUP <- rep(c(colorUP_RAMP[101], brewer.pal(8,"Greys")[2], colorUP_RAMP[1], brewer.pal(8,"Greys")[2]), times = c(3,1,3,1))
colorDOWN <- rep(c(colorDOWN_RAMP[101], brewer.pal(8,"Greys")[2], colorDOWN_RAMP[1], brewer.pal(8,"Greys")[2]), times = c(3,1,3,1))

#### Choose colors for upregulated and downregulated genes ####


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

Lists_Up <- c(Upregulated_Lists_Day_3, 
              Upregulated_Lists_Day_7, 
              Upregulated_Lists_Day_14, 
              Upregulated_Lists_Day_28)

Lists_Down <- c(Downregulated_Lists_Day_3,
                Downregulated_Lists_Day_7,
                Downregulated_Lists_Day_14,
                Downregulated_Lists_Day_28)

names(Lists_Up) <- c("Day3", "Day7", "Day14", "Day28")
names(Lists_Down) <- c("Day3", "Day7", "Day14", "Day28")


Lists_Up_fromList <- fromList(Lists_Up)
Lists_Down_fromList <- fromList(Lists_Down)


Both_Lists <- list(Lists_Up_fromList, Lists_Down_fromList)

names(Both_Lists) <- c("Upregulated", "Downregulated")

Both_Lists_Pie <- lapply(Both_Lists, function(x) {
  x$Day3_Only <- ifelse(x$Day3 > 0 & x$Day7 == 0 & x$Day14 == 0 & x$Day28 == 0, "1", "0")
  x$Day3_Day7 <- ifelse(x$Day7 > 0 & x$Day3 > 0 & x$Day14 == 0 & x$Day28 == 0, "1", "0")
  x$Day7_Only <- ifelse(x$Day7 > 0 & x$Day3 == 0 & x$Day14 == 0 & x$Day28 == 0, "1", "0")
  x$Day7_Day14 <- ifelse(x$Day7 > 0 & x$Day14 > 0 & x$Day3 == 0 & x$Day28 == 0, "1", "0")
  x$Day14_Only <- ifelse(x$Day14 > 0 & x$Day3 == 0 & x$Day7 == 0 & x$Day28 == 0, "1", "0")
  x$Day14_Day28 <- ifelse(x$Day14 > 0 & x$Day28 > 0 & x$Day3 == 0 & x$Day7 == 0, "1", "0")
  x$Day28_Only <- ifelse(x$Day28 > 0 & x$Day3 == 0 & x$Day7 == 0 & x$Day14 == 0, "1", "0")
  All_Up_Intersections <- data.frame("Day3_Only" = x$Day3_Only,
                                     "Day3_Day7" =x$Day3_Day7,
                                     "Day7_Only" =x$Day7_Only,
                                     "Day7_Day14" =x$Day7_Day14,
                                     "Day14_Only" =x$Day14_Only,
                                     "Day14_Day28" =x$Day14_Day28,
                                     "Day28_Only" =x$Day28_Only)
  
})

Lengths <- lapply(Both_Lists_Pie, function(x) {
    length(which(x$Day3_Only == "1")) + length(which(x$Day7_Only == "1")) +
    length(which(x$Day3_Day7 == "1")) + length(which(x$Day14_Only == "1")) +
    length(which(x$Day7_Day14 == "1")) + length(which(x$Day28_Only == "1")) +
    length(which(x$Day14_Day28 == "1")) 
})

Total <- lapply(Both_Lists_Pie, function (x){
  nrow(x)
})

Other <- as.data.frame(cbind(Total, Lengths))
Other <- mutate_all(Other, function(x) as.numeric(x))
Other <- Other %>% mutate(Difference = Total - Lengths)
Other <- t(Other)[3,]

All_Table <- lapply(Both_Lists_Pie, function(x) {
  numeric <- mutate_all(x, function(y) as.numeric(as.character(y)))
  colSums(numeric)
})


All_Table <- data.frame(All_Table)
All_Table <- t(rbind(All_Table, Other))
colnames(All_Table)[8] <- "Other"

pdf(here("git", "blood_endothelial_project", "figures", "121924", "All_Pie_Up_Wilcox_0.25.pdf"), height = 12, width = 12)
pie(All_Table[1,], col = colorUP, labels = All_Table[1,], values = "count", main = "All Subtypes, Logistic Regression", clockwise = TRUE)
legend("topleft", legend = colnames(All_Table),
       fill =  colorUP)
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "121924", "All_Pie_Down_Wilcox_0.25.pdf"), height = 12, width = 12)
pie(All_Table[2,], col = colorDOWN, labels = All_Table[2,], values = "count", main = "All Subtypes, Logistic Regression", clockwise = TRUE)
legend("topleft", legend = colnames(All_Table),
       fill =  colorDOWN)
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "121924", "All_Pie_Up_Wilcox_0.25_Presentation.pdf"), height = 12, width = 12)
pie(All_Table[1,], col = colorUP, labels = colnames(All_Table), values = "count", clockwise = TRUE)
dev.off()

pdf(here("git", "blood_endothelial_project", "figures", "121924", "All_Pie_Down_Wilcox_0.25_Presentation.pdf"), height = 12, width = 12)
pie(All_Table[2,], col = colorDOWN, labels = colnames(All_Table), values = "count", clockwise = TRUE)
dev.off()




