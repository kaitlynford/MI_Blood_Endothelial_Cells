#### Bubble Plots ####
# Katie Ford
# 2 September 2025

#### Summary ####
# Currently running on my Mac due to Sasquatch outage.
# Important notes: Size of points corresponds to pvalue not the number of genes.
# Nick selected a subset of pathways he would like to highlight. Sent via email on 9/2.

#### Preliminaries ####
##### Establish the working directory #####
setwd("~/Desktop/Blood_Endothelial_Project")

##### Load Packages #####
library(ggplot2)
library(dplyr)
library(here)
library(grid)

#### Read Files ####
##### Gene Ontology #####
Bottom_Arteriovenous <- read.csv(here("Gene_Ontology", "Maturation_Arteriovenous",
                                   "Bottom_10_Arteriovenous_GO_Terms_Significant_Stringent_082825.csv"))

Top_Arteriovenous <- read.csv(here("Gene_Ontology", "Maturation_Arteriovenous",
                                  "Top_10_Arteriovenous_GO_Terms_Significant_Stringent_082825.csv"))

Bottom_Maturation <- read.csv(here("Gene_Ontology", "Maturation_Arteriovenous",
                                 "Bottom_10_Maturation_GO_Terms_Significant_Stringent_082825.csv"))

Top_Maturation <- read.csv(here("Gene_Ontology", "Maturation_Arteriovenous",
                                "Top_10_Maturation_GO_Terms_Significant_Stringent_082825.csv"))


#### Subset Terms of Interest ####
##### Bottom Arteriovenous (Venous) #####
Bottom_Arteriovenous_Subset <- dplyr::filter(Bottom_Arteriovenous, ID == "GO:1901342" | ID == "GO:0003018" | ID == "GO:0030198" |
                                            ID == "GO:0035296" | ID == "GO:0043534" | ID == "GO:0030509")

##### Top Arteriovenous (Arterial) #####
Top_Arteriovenous_Subset <- dplyr::filter(Top_Arteriovenous, ID == "GO:0003158" | ID == "GO:0043542" | ID == "GO:1901342" |
                                           ID == "GO:0003018" | ID == "GO:0035909" | ID == "GO:0008593" | ID == "GO:0141091")

##### Bottom Maturation (Angiogenic) #####
Bottom_Maturation_Subset <- dplyr::filter(Bottom_Maturation, ID ==  "GO:0140014" | ID == "GO:0090068" | ID == "GO:0006260" |
                                          ID == "GO:1901342" | ID == "GO:0001935" | ID == "GO:0045765")

##### Top Maturation (Venous/Arterial) #####
Top_Maturation_Subset <- dplyr::filter(Top_Maturation, ID == "GO:0141091" | ID == "GO:0007178" | ID == "GO:0003013" |
                                         ID == "GO:0043542" | ID == "GO:0008015" | ID == "GO:0003158" |
                                         ID == "GO:1901342" | ID == "GO:0045446" | ID == "GO:0097746" |
                                         ID == "GO:0034616" | ID == "GO:0016055")

##### Organize Functional Enrichment Results #####
Bottom_Arteriovenous_Subset$Regulation <- "Venous"
Bottom_Arteriovenous_Subset$Order <- 1:6

Top_Arteriovenous_Subset$Regulation <- "Arterial"
Top_Arteriovenous_Subset$Order <- 1:7

Arteriovenous_Plot <- rbind(Bottom_Arteriovenous_Subset, Top_Arteriovenous_Subset)

Arteriovenous_Plot$Regulation_Factor = factor(Arteriovenous_Plot$Regulation, levels=c("Venous", "Arterial"))

Bottom_Maturation_Subset$Regulation <- "Angiogenic"
Bottom_Maturation_Subset$Order <- 1:6

Top_Maturation_Subset$Regulation <- "Mature"
Top_Maturation_Subset$Order <- 1:11

Maturation_Plot <- rbind(Bottom_Maturation_Subset, Top_Maturation_Subset)
Maturation_Plot$Regulation_Factor = factor(Maturation_Plot$Regulation, levels=c("Angiogenic", "Mature"))


BubblePlot_Arteriovenous <- ggplot2::ggplot(data = Arteriovenous_Plot, mapping = aes(x=FoldEnrichment, 
                                                                     y= reorder(Description, -Order), 
                                                                     size = -log10(pvalue),
                                                                     color = Regulation)) + 
  geom_point(alpha = 0.8) + # alpha is the opacity of the bubbles
  scale_size_continuous(limits= c(1,12),breaks=c(3, 6, 9, 12),range = c(1,10)) + # limits sets the min and max count to be included, breaks defines the size of bubbles included on the legend, range sets the min and max size of bubbles after transformation
  coord_cartesian(xlim = c(1,11)) + # set min and max for x-axis
  theme_light() + # set the background color
  scale_color_manual(values = c("Venous" = "#0000c8", "Arterial" = "#c80000"), guide = "none") +
  theme(axis.text = element_text(size=12, color = "black"), axis.title = element_text(size=12, color = "black")) + 
  facet_grid(Regulation_Factor ~ ., scales = "free", space = "free") + 
  labs(x = "Fold Enrichment", y = NULL) # change the x label, leave y blank

BubblePlot_Mature <- ggplot2::ggplot(data = Maturation_Plot, mapping = aes(x=FoldEnrichment, 
                                                                   y= reorder(Description, -Order), 
                                                                   size = -log10(pvalue),
                                                                   color = Regulation)) + 
  geom_point(alpha = 0.8) + # alpha is the opacity of the bubbles
  scale_size_continuous(limits= c(1,20),breaks=c(5, 10, 15, 20),range = c(1,10)) + # limits sets the min and max count to be included, breaks defines the size of bubbles included on the legend, range sets the min and max size of bubbles after transformation
  coord_cartesian(xlim = c(1,24)) + # set min and max for x-axis
  theme_light() + # set the background color
  scale_color_manual(values = c("Angiogenic" = "#008000", "Mature" = "#4B0082"), guide = "none") +
  theme(axis.text = element_text(size=12, color = "black"), axis.title = element_text(size=12, color = "black")) + 
  facet_grid(Regulation_Factor ~ ., scales = "free", space = "free") + 
  labs(x = "Fold Enrichment", y = NULL) # change the x label, leave y blank

grid.newpage()
pdf(here("BubblePlots", "BubblePlot_Arteriovenous_v3.pdf"), height = 6, width = 9)
BubblePlot_Arteriovenous
dev.off()

grid.newpage()
pdf(here("BubblePlots", "BubblePlot_Mature_v2.pdf"), height = 6, width = 9)
BubblePlot_Mature
dev.off()
