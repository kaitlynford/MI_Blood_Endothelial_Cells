#### -log10(qvalue) vs correlation plot ####
## Katie Ford
## 12 May 2025

##### Establish the working directory #####
setwd("/data/hps/assoc/private/chavkin_lab/user/kford")

#### Load Packages ####
library(clusterProfiler)
library(here)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(org.Mm.eg.db)
library(AnnotationDbi)

# Read csv file that contains correlation values
# Note that these correlation values were obtained using "cor," with default settings: Pearson
Correlations  <- read.csv(here("git", "blood_endothelial_project", "DE_lists", "correlations", "Arteriovenous_and_Maturation_Pearson_Correlations_v2.csv"))
Correlations_v2 <- Correlations[complete.cases(Correlations), ]
dim(Correlations_v2)
# [1] 19932     4

head(Correlations_v2)
# X         Genes Arteriovenous   Maturation
# 1 1 0610005C13Rik  -0.004515964 -0.001074772
# 3 3 0610009B22Rik  -0.030097283 -0.004527872
# 4 4 0610009E02Rik  -0.019248655 -0.003272469
# 5 5 0610009L18Rik  -0.026884134 -0.008696045
# 6 6 0610010F05Rik  -0.037153597 -0.001364793
# 7 7 0610010K14Rik  -0.036303356 -0.043044648

# Read in Pseudotime Results for Maturation
Maturation_DEGs <- read.csv(here("git", "blood_endothelial_project", "DE_lists", "MI_Blood_Endothelial_Integrated_Pseudotime.csv"))
colnames(Maturation_DEGs) <- c("Genes", "status", "p_value", "morans_test_statistic", "morans_I", "q_value")
Correlation_Maturation_Plot <- dplyr::left_join(x = Correlations_v2, y = Maturation_DEGs, by = "Genes")
Correlation_Maturation_Plot_Significant <- dplyr::filter(Correlation_Maturation_Plot, q_value < 0.05)

# Also assess 10% and 90%:
quantile(Correlation_Maturation_Plot_Significant$Maturation, probs = c(0,0.1,0.5,0.90,1))
# 0%          10%          50%          90%         100% 
# -0.292793816 -0.079744014 -0.001281815  0.063260311  0.290600592 

Maturation_0.10 <- quantile(Correlation_Maturation_Plot_Significant$Maturation, probs = 0.10)
Bottom_10_Maturation <- dplyr::filter(Correlation_Maturation_Plot_Significant, Maturation < Maturation_0.10)

Maturation_0.90 <- quantile(Correlation_Maturation_Plot_Significant$Maturation, probs = 0.90)
Top_10_Maturation <- dplyr::filter(Correlation_Maturation_Plot_Significant, Maturation > Maturation_0.90)

write.csv(Bottom_10_Maturation$Genes, file = here("git", "blood_endothelial_project", "DE_lists", "MoransI_Top10", "Angiogenic_Pseudotime_Genes_v2.csv"))
write.csv(Top_10_Maturation$Genes, file = here("git", "blood_endothelial_project", "DE_lists", "MoransI_Top10", "Mature_Pseudotime_Genes_v2.csv"))

# Save Top 10 Genes in Either Direction 
Bottom_20_Maturation_Genes <- arrange(Bottom_10_Maturation, desc(morans_I))[1:20,]
Top_20_Maturation_Genes <- arrange(Top_10_Maturation, desc(morans_I))[1:20,]

pdf(here("git", "blood_endothelial_project", "figures", "052025", "Pseudotime_Continuum", "Correlation_Maturation_Adapted_Volcano_Plot_Updated_Boundaries_v4.pdf"), height = 2, width = 2.5)
ggplot2::ggplot(Correlation_Maturation_Plot, aes(x = Maturation, y = morans_I)) + 
  # geom_hline(yintercept= 0, linetype= 2, color = "black") +
  geom_vline(xintercept = Maturation_0.10, linetype= 2, color = "black") +
  geom_vline(xintercept = Maturation_0.90, linetype= 2, color = "black") +
  geom_point(alpha = 0.2, size = 0.2, color = "grey") +
  geom_point(data = Bottom_10_Maturation, aes(x = Maturation, y = morans_I), size = 0.2, color = "#008000", alpha = 0.2) +
  geom_point(data = Top_10_Maturation, aes(x = Maturation, y = morans_I), size = 0.2, color = "#4B0082", alpha = 0.2) +
  geom_point(data = Bottom_20_Maturation_Genes, aes(x = Maturation, y = morans_I), size = 0.2, color = "#008000") +
  geom_point(data = Top_20_Maturation_Genes, aes(x = Maturation, y = morans_I), size = 0.2, color = "#4B0082") +
  geom_text_repel(data = Bottom_20_Maturation_Genes, aes(label = Genes), color = "black", max.overlaps = 50, size = 1.5, fontface = "italic", 
                  xlim = c(NA, -0.08), ylim = c(0.1, -NA), segment.size = 0.2, box.padding = 0.2, min.segment.length = -0.1, segment.alpha = 0.3) +
  geom_text_repel(data = Top_20_Maturation_Genes, aes(label = Genes), color = "black", max.overlaps = 50, size = 1.5, fontface = "italic",
                  xlim = c(0.08, NA), ylim = c(0.1, -NA), segment.size = 0.2, box.padding = 0.2, min.segment.length = -0.1, segment.alpha = 0.3) +
  xlab("Maturation Continuum") +
  ylab("Moran's I") +
  theme_light() +
  theme_classic() +
  theme(axis.text.y = element_text(size = 8, color = "black"), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"))
  # coord_cartesian(xlim = c(-0.3, 0.3))
dev.off()

# Read in Ateriovenous DEG files
Arteriovenous_DEGs <- read.csv(here("git", "blood_endothelial_project", "DE_lists", "Arteriovenous_Subset_Pseudotime_Full.csv"))
colnames(Arteriovenous_DEGs) <- c("Genes", "status", "p_value", "morans_test_statistic", "morans_I", "q_value")
Correlation_Arteriovenous_Plot <- dplyr::left_join(x = Correlations_v2, y = Arteriovenous_DEGs, by = "Genes")
Correlation_Arteriovenous_Plot_Significant <- dplyr::filter(Correlation_Arteriovenous_Plot, q_value < 0.05)

quantile(Correlation_Arteriovenous_Plot_Significant$Arteriovenous, probs = c(0,0.10,0.5,0.90,1))
# 0%         10%         50%         90%        100% 
# -0.52279987 -0.17310354 -0.01956891  0.07646697  0.38881692 


Arteriovenous_0.10 <- quantile(Correlation_Arteriovenous_Plot_Significant$Arteriovenous, probs = 0.10)
Bottom_10_Arteriovenous <- dplyr::filter(Correlation_Arteriovenous_Plot_Significant, Arteriovenous < Arteriovenous_0.10)

Arteriovenous_0.90 <- quantile(Correlation_Arteriovenous_Plot_Significant$Arteriovenous, probs = 0.90)
Top_10_Arteriovenous <- dplyr::filter(Correlation_Arteriovenous_Plot_Significant, Arteriovenous > Arteriovenous_0.90)

write.csv(Bottom_10_Arteriovenous$Genes, file = here("git", "blood_endothelial_project", "DE_lists", "MoransI_Top10", "Venous_Pseudotime_Genes_v2.csv"))
write.csv(Top_10_Arteriovenous$Genes, file = here("git", "blood_endothelial_project", "DE_lists", "MoransI_Top10", "Arterial_Pseudotime_Genes_v2.csv"))

# Save Top 10 Genes in Either Direction 
Bottom_20_Arteriovenous_Genes <- arrange(Bottom_10_Arteriovenous, desc(morans_I))[1:20,]
Top_20_Arteriovenous_Genes <- arrange(Top_10_Arteriovenous, desc(morans_I))[1:20,]

pdf(here("git", "blood_endothelial_project", "figures", "052025", "Pseudotime_Continuum", "Correlation_Arteriovenous_Adapted_Volcano_Plot_Updated_Boundaries_v4.pdf"), height = 2, width = 2.5)
ggplot2::ggplot(Correlation_Arteriovenous_Plot, aes(x = Arteriovenous, y = morans_I)) + 
  # geom_hline(yintercept= 0, linetype= 2, color = "black") +
  geom_vline(xintercept = Arteriovenous_0.10, linetype= 2, size = 0.2, color = "black") +
  geom_vline(xintercept = Arteriovenous_0.90, linetype= 2, size = 0.2, color = "black") +
  geom_point(alpha = 0.2, size = 0.2, color = "grey") +
  geom_point(data = Bottom_10_Arteriovenous, aes(x = Arteriovenous, y = morans_I), size = 0.2, color = "#0000c8", alpha = 0.2) +
  geom_point(data = Top_10_Arteriovenous, aes(x = Arteriovenous, y = morans_I), size = 0.2, color = "#c80000", alpha = 0.2) +
  geom_point(data = Bottom_20_Arteriovenous_Genes, aes(x = Arteriovenous, y = morans_I), size = 0.2, color = "#0000c8") +
  geom_point(data = Top_20_Arteriovenous_Genes, aes(x = Arteriovenous, y = morans_I), size = 0.2, color = "#c80000") +
  geom_text_repel(data = Bottom_20_Arteriovenous_Genes, aes(label = Genes), color = "black", max.overlaps = 50, size = 1.5, fontface = "italic", 
                  xlim = c(NA, -0.08), ylim = c(0.1, -NA), segment.size = 0.2, box.padding = 0.2, min.segment.length = -0.1, segment.alpha = 0.3) +
  geom_text_repel(data = Top_20_Arteriovenous_Genes, aes(label = Genes), color = "black", max.overlaps = 50, size = 1.5, fontface = "italic",
                  xlim = c(0.08, NA), ylim = c(0.1, -NA), segment.size = 0.2, box.padding = 0.2, min.segment.length = -0.1, segment.alpha = 0.3) +
  xlab("Arteriovenous Continuum") +
  ylab("Moran's I") +
  theme_light() +
  theme_classic() +
  theme(axis.text.y = element_text(size = 8, color = "black"), axis.text.x = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8, color = "black"))
# coord_cartesian(xlim = c(-0.3, 0.3))
dev.off()




# Prepare for Export
Bottom_20_Maturation_Genes$Association <- "Angiogenic"
Top_20_Maturation_Genes$Association <- "Mature"
Bottom_20_Arteriovenous_Genes$Association <- "Venous"
Top_20_Arteriovenous_Genes$Association <- "Arterial"

All_Top_Genes <- rbind(Bottom_20_Maturation_Genes, rbind(Top_20_Maturation_Genes, 
                                                         rbind(Bottom_20_Arteriovenous_Genes,
                                                               Top_20_Arteriovenous_Genes)))

All_Top_Genes_Names <- mapIds(org.Mm.eg.db, keys = All_Top_Genes$Genes, keytype = "SYMBOL", column = "GENENAME")
All_Top_Genes$Names <- All_Top_Genes_Names
write.csv(All_Top_Genes, file = here("git", "blood_endothelial_project", "DE_lists", "MoransI_Top10", "Top_20_Genes_v2.csv"))


pdf(here("git", "blood_endothelial_project", "figures", "042125", "Correlation_Plot_with_Top_Genes_20_v4.pdf"), height = 6, width = 6)
ggplot2::ggplot(Correlations_v2, aes(x = Maturation, y = Arteriovenous)) + 
  geom_hline(yintercept= 0, linetype= 2, color = "black", linewidth = 0.25) +
  geom_vline(xintercept = 0, linetype= 2, color = "black", linewidth = 0.25) +
  geom_point(alpha = 0.2, color = "grey", size = 0.5) +
  geom_point(data = Bottom_20_Maturation_Genes, aes(Maturation, Arteriovenous), color = "#008000", size = 0.5, alpha = 1, shape = 4) +
  geom_point(data = Top_20_Maturation_Genes, aes(Maturation, Arteriovenous), color = "#4B0082", size = 0.5, alpha = 1, shape = 4) +
  geom_point(data = Bottom_20_Arteriovenous_Genes, aes(Maturation, Arteriovenous), color = "#0000c8", size = 0.5, alpha = 1, shape = 3) +
  geom_point(data = Top_20_Arteriovenous_Genes, aes(Maturation, Arteriovenous), color = "#c80000", size = 0.5, alpha = 1, shape = 3) +
  geom_text_repel(data = Bottom_20_Maturation_Genes, aes(label = Genes), color = "black", max.overlaps = 50, size = 3, fontface = "italic") +
  geom_text_repel(data = Top_20_Maturation_Genes, aes(label = Genes), color = "black", max.overlaps = 50, size = 3, fontface = "italic") +
  geom_text_repel(data = Bottom_20_Arteriovenous_Genes, aes(label = Genes), color = "black", max.overlaps = 50, size = 3, fontface = "italic") +
  geom_text_repel(data = Top_20_Arteriovenous_Genes, aes(label = Genes), color = "black", max.overlaps = 50, size = 3, fontface = "italic") +
  xlab("Maturation Continuum") +
  ylab("Arteriovenous Continuum") +
  # ggtitle("Differentially Regulated Signaling at Early Timepoints (Occur at Day 3 or 7)") +
  theme_light() +
  theme_classic() +
  theme(axis.text.y = element_text(size = 12, color = "black"), axis.text.x = element_text(size = 12, color = "black"),
        axis.title = element_text(size = 12, color = "black")) +
  coord_cartesian(xlim = c(-.32, 0.32), ylim = c(-.5, .5)) 
dev.off()

#### Functional Enrichment Analysis ####
# We will only perform enrichment analysis on the top and bottom 10% of significant genes
# Note the update from quartiles!!!!
Enrichment_Lists <- list("Bottom_10_Maturation" = Bottom_10_Maturation$Genes, 
                         "Top_10_Maturation" = Top_10_Maturation$Genes,
                         "Bottom_10_Arteriovenous" = Bottom_10_Arteriovenous$Genes,
                         "Top_10_Arteriovenous" = Top_10_Arteriovenous$Genes)

# Background includes all genes, not just significant ones
Background_Lists <- list("Bottom_10_Maturation_Background" = Correlation_Maturation_Plot$Genes,
                         "Top_10_Maturation_Background" = Correlation_Maturation_Plot$Genes,
                         "Bottom_10_Arteriovenous_Background" = Correlation_Arteriovenous_Plot$Genes,
                         "Top_10_Arteriovenous_Background" = Correlation_Arteriovenous_Plot$Genes)


for (i in 1:length(Enrichment_Lists)){
  Enrich <- clusterProfiler::enrichGO(gene =  Enrichment_Lists[[i]], OrgDb = 'org.Mm.eg.db', keyType = "SYMBOL", ont = "ALL",
                                           pvalueCutoff = 0.05, pAdjustMethod = "BH", universe = Background_Lists[[i]])
  assign(paste0("", names(Enrichment_Lists)[i], "_GoTerms"), Enrich)
  write.csv(Enrich, file = here("git", "blood_endothelial_project", "DE_lists", "Functional_Enrichment_Analysis", "Maturation_Arteriovenous_Correlations", paste0(names(Enrichment_Lists)[i], "_GO_Terms_Significant_Stringent_v2.csv")))
}

# Significant Overlap
length(intersect(Top_10_Arteriovenous$Genes, Top_10_Maturation$Genes))
# [1] 172


