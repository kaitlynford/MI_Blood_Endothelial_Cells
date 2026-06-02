#statistical regression comparison analyses

# Load packages
library(ggplot2)
library(dplyr)
library(patchwork)

# Set directory
project_dir <- "/data/hps/assoc/private/chavkin_lab"
setwd(project_dir)

# Read csv file (added in fibrotic markers in v2)
cds <- read.csv("data/MI_Spatial/colData/Kuppe_colData_cds_v4.csv")

# Plot variables from the colData (e.g. number of genes expressed, counts)
# against counts of interest
Venous_Expressed <- ggplot(cds, aes(num_genes_expressed, mean_counts_venous)) +
  geom_point(alpha = 0.1, size = 1, aes(color = sample_label)) + 
  geom_smooth(method = "lm")

Cdh5_Venous <- ggplot(cds, aes(counts_cdh5, mean_counts_venous)) +
  geom_point(alpha = 0.1, size = 1, aes(color = sample_label)) + 
  geom_smooth(method = "lm")

Pecam1_Venous <- ggplot(cds, aes(counts_pecam1, mean_counts_venous)) +
  geom_point(alpha = 0.1, size = 1, aes(color = sample_label)) + 
  geom_smooth(method = "lm")

EC_Markers_Venous <- ggplot(cds, aes(mean_counts_ec_markers, mean_counts_venous)) +
  geom_point(alpha = 0.1, size = 1, aes(color = sample_label)) + 
  geom_smooth(method = "lm")

Venous_Expressed + Cdh5_Venous + Pecam1_Venous + EC_Markers_Venous + patchwork::plot_layout(ncol = 2)

# Calculate residuals, by removing the effects of Cdh5
res_cdh5 <- data.frame(sample_label = cds$sample_label[!is.na(cds$counts_cdh5)],
                       venous_res = residuals(lm(mean_counts_venous ~ counts_cdh5, data = cds)),
                       arterial_res = residuals(lm(mean_counts_arterial ~ counts_cdh5, data = cds)),
                       angiogenic_res = residuals(lm(mean_counts_angiogenic ~ counts_cdh5, data = cds)),
                       mature_res = residuals(lm(mean_counts_mature ~ counts_cdh5, data = cds)),
                       early_down_res = residuals(lm(mean_counts_early_down ~ counts_cdh5, data = cds)),
                       early_up_res = residuals(lm(mean_counts_early_up ~ counts_cdh5, data = cds)),
                       late_down_res = residuals(lm(mean_counts_late_down ~ counts_cdh5, data = cds)),
                       late_up_res = residuals(lm(mean_counts_late_up ~ counts_cdh5, data = cds)))

# Run an anova to calculate residuals by group
cdh5_venous_anova <- aov(venous_res ~ sample_label, data = res_cdh5)

summary(cdh5_venous_anova)
# Df Sum Sq Mean Sq F value Pr(>F)    
# sample_label     4  61.40  15.351    5980 <2e-16 ***
#   Residuals    35072  90.03   0.003                   
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

TukeyHSD(cdh5_venous_anova)
# Tukey multiple comparisons of means
# 95% family-wise confidence level
# 
# Fit: aov(formula = venous_res ~ sample_label, data = res_cdh5)
# 
# $sample_label
# diff           lwr          upr     p adj
# CTRL-BZ -0.015260952 -0.0182765352 -0.012245368 0.0000000
# FZ-BZ   -0.008932892 -0.0118784627 -0.005987321 0.0000000
# IZ-BZ    0.079526794  0.0772765492  0.081777038 0.0000000
# RZ-BZ    0.001743571 -0.0008290464  0.004316188 0.3454951
# FZ-CTRL  0.006328060  0.0031522665  0.009503853 0.0000005
# IZ-CTRL  0.094787746  0.0922435606  0.097331931 0.0000000
# RZ-CTRL  0.017004522  0.0141712143  0.019837831 0.0000000
# IZ-FZ    0.088459686  0.0859988889  0.090920483 0.0000000
# RZ-FZ    0.010676463  0.0079177892  0.013435136 0.0000000
# RZ-IZ   -0.077783223 -0.0797825961 -0.075783850 0.0000000

cdh5_arterial_anova <- aov(arterial_res ~ sample_label, data = res_cdh5)
TukeyHSD(cdh5_arterial_anova)
# Tukey multiple comparisons of means
# 95% family-wise confidence level
# 
# Fit: aov(formula = arterial_res ~ sample_label, data = res_cdh5)
# 
# $sample_label
# diff          lwr          upr     p adj
# CTRL-BZ -0.0001478379 -0.001172445  0.000876769 0.9949404
# FZ-BZ    0.0091110712  0.008110253  0.010111890 0.0000000
# IZ-BZ    0.0226017865  0.021837219  0.023366354 0.0000000
# RZ-BZ    0.0064316683  0.005557568  0.007305768 0.0000000
# FZ-CTRL  0.0092589091  0.008179868  0.010337951 0.0000000
# IZ-CTRL  0.0227496244  0.021885185  0.023614064 0.0000000
# RZ-CTRL  0.0065795062  0.005616831  0.007542181 0.0000000
# IZ-FZ    0.0134907153  0.012654609  0.014326822 0.0000000
# RZ-FZ   -0.0026794028 -0.003616719 -0.001742086 0.0000000
# RZ-IZ   -0.0161701181 -0.016849447 -0.015490790 0.0000000

# Repeat with Pecam1
res_pecam1 <- data.frame(sample_label = cds$sample_label[!is.na(cds$counts_pecam1)],
                         venous_res = residuals(lm(mean_counts_venous ~ counts_pecam1, data = cds)),
                         arterial_res = residuals(lm(mean_counts_arterial ~ counts_pecam1, data = cds)),
                         angiogenic_res = residuals(lm(mean_counts_angiogenic ~ counts_pecam1, data = cds)),
                         mature_res = residuals(lm(mean_counts_mature ~ counts_pecam1, data = cds)),
                         early_down_res = residuals(lm(mean_counts_early_down ~ counts_pecam1, data = cds)),
                         early_up_res = residuals(lm(mean_counts_early_up ~ counts_pecam1, data = cds)),
                         late_down_res = residuals(lm(mean_counts_late_down ~ counts_pecam1, data = cds)),
                         late_up_res = residuals(lm(mean_counts_late_up ~ counts_pecam1, data = cds)))

# Repeat with Pecam1 and Cdh5
res_ec <- data.frame(sample_label = cds$sample_label[!is.na(cds$mean_counts_ec_markers)],
                     venous_res = residuals(lm(mean_counts_venous ~ mean_counts_ec_markers, data = cds)),
                     arterial_res = residuals(lm(mean_counts_arterial ~ mean_counts_ec_markers, data = cds)),
                     angiogenic_res = residuals(lm(mean_counts_angiogenic ~ mean_counts_ec_markers, data = cds)),
                     mature_res = residuals(lm(mean_counts_mature ~ mean_counts_ec_markers, data = cds)),
                     early_down_res = residuals(lm(mean_counts_early_down ~ mean_counts_ec_markers, data = cds)),
                     early_up_res = residuals(lm(mean_counts_early_up ~ mean_counts_ec_markers, data = cds)),
                     late_down_res = residuals(lm(mean_counts_late_down ~ mean_counts_ec_markers, data = cds)),
                     late_up_res = residuals(lm(mean_counts_late_up ~ mean_counts_ec_markers, data = cds)))

# Repeat with size factor
res_SF <- data.frame(sample_label = cds$sample_label[!is.na(cds$Size_Factor)],
                     venous_res = residuals(lm(mean_counts_venous ~ Size_Factor, data = cds)),
                     arterial_res = residuals(lm(mean_counts_arterial ~ Size_Factor, data = cds)),
                     angiogenic_res = residuals(lm(mean_counts_angiogenic ~ Size_Factor, data = cds)),
                     mature_res = residuals(lm(mean_counts_mature ~ Size_Factor, data = cds)),
                     early_down_res = residuals(lm(mean_counts_early_down ~ Size_Factor, data = cds)),
                     early_up_res = residuals(lm(mean_counts_early_up ~ Size_Factor, data = cds)),
                     late_down_res = residuals(lm(mean_counts_late_down ~ Size_Factor, data = cds)),
                     late_up_res = residuals(lm(mean_counts_late_up ~ Size_Factor, data = cds)))

# Combine EC markers and size factor
res_ecSF <- data.frame(sample_label = cds$sample_label[!is.na(cds$mean_counts_ec_markers)],
                       venous_res = residuals(lm(mean_counts_venous ~ mean_counts_ec_markers + Size_Factor, data = cds)),
                       arterial_res = residuals(lm(mean_counts_arterial ~ mean_counts_ec_markers + Size_Factor, data = cds)),
                       angiogenic_res = residuals(lm(mean_counts_angiogenic ~ mean_counts_ec_markers + Size_Factor, data = cds)),
                       mature_res = residuals(lm(mean_counts_mature ~ mean_counts_ec_markers + Size_Factor, data = cds)),
                       early_down_res = residuals(lm(mean_counts_early_down ~ mean_counts_ec_markers + Size_Factor, data = cds)),
                       early_up_res = residuals(lm(mean_counts_early_up ~ mean_counts_ec_markers + Size_Factor, data = cds)),
                       late_down_res = residuals(lm(mean_counts_late_down ~ mean_counts_ec_markers + Size_Factor, data = cds)),
                       late_up_res = residuals(lm(mean_counts_late_up ~ mean_counts_ec_markers + Size_Factor, data = cds)))

# Combine EC markers, size factor and number of genes expressed (note that I had to add in more information so that I could align
# it back with the original data frame)
res_ecSFGE <- data.frame(X = cds$X[!is.na(cds$mean_counts_ec_markers)],
                         sample = cds$sample[!is.na(cds$mean_counts_ec_markers)],
                         sample_label = cds$sample_label[!is.na(cds$mean_counts_ec_markers)],
                         venous_res = residuals(lm(mean_counts_venous ~ mean_counts_ec_markers + Size_Factor + num_genes_expressed, data = cds)),
                         arterial_res = residuals(lm(mean_counts_arterial ~ mean_counts_ec_markers + Size_Factor + num_genes_expressed, data = cds)),
                         angiogenic_res = residuals(lm(mean_counts_angiogenic ~ mean_counts_ec_markers + Size_Factor + num_genes_expressed, data = cds)),
                         mature_res = residuals(lm(mean_counts_mature ~ mean_counts_ec_markers + Size_Factor + num_genes_expressed, data = cds)),
                         early_down_res = residuals(lm(mean_counts_early_down ~ mean_counts_ec_markers + Size_Factor + num_genes_expressed, data = cds)),
                         early_up_res = residuals(lm(mean_counts_early_up ~ mean_counts_ec_markers + Size_Factor + num_genes_expressed, data = cds)),
                         late_down_res = residuals(lm(mean_counts_late_down ~ mean_counts_ec_markers + Size_Factor + num_genes_expressed, data = cds)),
                         late_up_res = residuals(lm(mean_counts_late_up ~ mean_counts_ec_markers + Size_Factor + num_genes_expressed, data = cds)))

ec_venous_anova <- aov(venous_res ~ sample_label, data = res_ec)
TukeyHSD(ec_venous_anova)
# Tukey multiple comparisons of means
# 95% family-wise confidence level
# 
# Fit: aov(formula = venous_res ~ sample_label, data = res_ec)
# 
# $sample_label
# diff          lwr           upr     p adj
# CTRL-BZ -0.0188573603 -0.021211257 -1.650346e-02 0.0000000
# FZ-BZ   -0.0184631247 -0.020624926 -1.630132e-02 0.0000000
# IZ-BZ    0.0610322078  0.059228065  6.283635e-02 0.0000000
# RZ-BZ   -0.0019117693 -0.003902877  7.933816e-05 0.0669153
# FZ-CTRL  0.0003942357 -0.001925296  2.713768e-03 0.9905241
# IZ-CTRL  0.0798895681  0.077899147  8.187999e-02 0.0000000
# RZ-CTRL  0.0169455910  0.014784259  1.910692e-02 0.0000000
# IZ-FZ    0.0794953325  0.077736261  8.125440e-02 0.0000000
# RZ-FZ    0.0165513553  0.014600994  1.850172e-02 0.0000000
# RZ-IZ   -0.0629439771 -0.064488470 -6.139948e-02 0.0000000

ggplot(res_ec, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = venous_res)) + 
  geom_boxplot()

ggplot(cds, aes(Size_Factor, mean_counts_venous)) +
  geom_point(alpha = 0.1, size = 1, aes(color = sample_label)) + 
  geom_smooth(method = "lm")

ggplot(cds, aes(num_genes_expressed, mean_counts_venous)) +
  geom_point(alpha = 0.1, size = 1, aes(color = sample_label)) + 
  geom_smooth(method = "lm")

ggplot(cds, aes(mean_counts_ec_markers, mean_counts_venous)) +
  geom_point(alpha = 0.1, size = 1, aes(color = sample_label)) + 
  geom_smooth(method = "lm")

ggplot(cds, aes(counts_col1a1, mean_counts_venous)) +
  geom_point(alpha = 0.1, size = 1, aes(color = sample_label)) + 
  geom_smooth(method = "lm")

ggplot(res_SF, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = venous_res)) + 
  geom_boxplot()
ggplot(res_SF, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = arterial_res)) + 
  geom_boxplot()
ggplot(res_SF, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = angiogenic_res)) + 
  geom_boxplot()

ggplot(res_ecSF, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = angiogenic_res)) + 
  geom_boxplot()

ggplot(res_ec, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = angiogenic_res)) + 
  geom_boxplot()

ggplot(res_ecSF, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = arterial_res)) + 
  geom_boxplot()

ggplot(res_ec, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = arterial_res)) + 
  geom_boxplot()

ggplot(res_ec, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = late_up_res)) + 
  geom_boxplot()

ggplot(res_ecSF, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = late_up_res)) + 
  geom_boxplot()

ggplot(res_ec, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = late_down_res)) + 
  geom_boxplot()

ggplot(res_ecSF, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = late_down_res)) + 
  geom_boxplot()

ggplot(res_ecSFGE, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = late_up_res)) + 
  geom_boxplot()

ggplot(res_ecSFGE, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = late_down_res)) + 
  geom_boxplot()

TukeyHSD(aov(venous_res ~ sample_label, data = res_ecSFGE))
TukeyHSD(aov(arterial_res ~ sample_label, data = res_ecSFGE))
TukeyHSD(aov(late_up_res ~ sample_label, data = res_ecSFGE))
TukeyHSD(aov(late_down_res ~ sample_label, data = res_ecSFGE))

write.csv(res_cdh5, "data/MI_Spatial/Residuals/Kuppe/res_cdh5.csv")
write.csv(res_pecam1, "data/MI_Spatial/Residuals/Kuppe/res_pecam1.csv")
write.csv(res_ec, "data/MI_Spatial/Residuals/Kuppe/res_ec.csv")
write.csv(res_ecSF, "data/MI_Spatial/Residuals/Kuppe/res_ecSF.csv")
write.csv(res_ecSFGE, "data/MI_Spatial/Residuals/Kuppe/res_ecSFGE.csv")

pdf(file = "user/kford/git/MI_Spatial/plots/residuals/res_ecSFGE_venous_violin.pdf", width = 4, height = 4)
ggplot(res_ecSFGE, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = venous_res)) + 
  geom_violin(aes(fill = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ"))),
              draw_quantiles = c(0.25, 0.5, 0.75)) + 
  scale_fill_manual(values = c("CTRL" = "#F8766D", "RZ" = "#CD9600", "BZ" = "#00BE67", "IZ" = "#00B8E7", "FZ" = "#C77CFF")) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text = element_text(size = 14, colour = "black"), axis.title = element_text(size = 14, colour = "black")) + 
  guides(fill = "none") + 
  labs(x = " ", y = "Venous Residuals") +
  coord_cartesian(ylim = c(-0.2, 0.4))
dev.off()

pdf(file = "user/kford/git/MI_Spatial/plots/residuals/res_ecSFGE_arterial_violin.pdf", width = 4, height = 4)
ggplot(res_ecSFGE, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = arterial_res)) + 
  geom_violin(aes(fill = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ"))),
              draw_quantiles = c(0.25, 0.5, 0.75)) + 
  scale_fill_manual(values = c("CTRL" = "#F8766D", "RZ" = "#CD9600", "BZ" = "#00BE67", "IZ" = "#00B8E7", "FZ" = "#C77CFF")) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text = element_text(size = 14, colour = "black"), axis.title = element_text(size = 14, colour = "black")) + 
  guides(fill = "none") + 
  labs(x = " ", y = "Arterial Residuals") +
  coord_cartesian(ylim = c(-0.05, 0.15))
dev.off()

pdf(file = "user/kford/git/MI_Spatial/plots/residuals/res_ecSFGE_late_up_violin.pdf", width = 4, height = 4)
ggplot(res_ecSFGE, aes(x = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ")), y = late_up_res)) + 
  geom_violin(aes(fill = factor(sample_label, levels = c("CTRL", "RZ", "BZ", "IZ", "FZ"))),
              draw_quantiles = c(0.25, 0.5, 0.75)) + 
  scale_fill_manual(values = c("CTRL" = "#F8766D", "RZ" = "#CD9600", "BZ" = "#00BE67", "IZ" = "#00B8E7", "FZ" = "#C77CFF")) + 
  theme_bw() + 
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text = element_text(size = 14, colour = "black"), axis.title = element_text(size = 14, colour = "black")) + 
  guides(fill = "none") + 
  labs(x = " ", y = "Late Upregulated Residuals")  +
  coord_cartesian(ylim = c(-0.2, 0.35))
dev.off()


#### Scatter Plots by Condition ####
ctrl_res_ecSFGE <- dplyr::filter(res_ecSFGE, sample_label == "CTRL")
rz_res_ecSFGE <- dplyr::filter(res_ecSFGE, sample_label == "RZ")
bz_res_ecSFGE <- dplyr::filter(res_ecSFGE, sample_label == "BZ")
iz_res_ecSFGE <- dplyr::filter(res_ecSFGE, sample_label == "IZ")
fz_res_ecSFGE <- dplyr::filter(res_ecSFGE, sample_label == "FZ")

ctrl_res_ecSFGE$arterial_venous_res <- ctrl_res_ecSFGE$arterial_res - ctrl_res_ecSFGE$venous_res
rz_res_ecSFGE$arterial_venous_res <- rz_res_ecSFGE$arterial_res - rz_res_ecSFGE$venous_res
bz_res_ecSFGE$arterial_venous_res <- bz_res_ecSFGE$arterial_res - bz_res_ecSFGE$venous_res
iz_res_ecSFGE$arterial_venous_res <- iz_res_ecSFGE$arterial_res - iz_res_ecSFGE$venous_res
fz_res_ecSFGE$arterial_venous_res <- fz_res_ecSFGE$arterial_res - fz_res_ecSFGE$venous_res
max(iz_res_ecSFGE$venous_res)

ctrl_plot <- ggplot(ctrl_res_ecSFGE, aes(x = arterial_res, y = venous_res, color = arterial_venous_res)) +
  geom_point() +
  scale_color_distiller(palette = "RdBu", guide = "none") +
  # geom_abline(intercept = 0, slope = 1) +
  theme_bw() +
  coord_cartesian(xlim = c(-0.15, 0.15), ylim = c(-0.4, 0.4)) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text = element_text(size = 14, colour = "black"),
        title = element_text(size = 16, colour = "black")) + 
  labs(x = " ", y = "Venous Residuals") +
  ggtitle("CTRL")

rz_plot <- ggplot(rz_res_ecSFGE, aes(x = arterial_res, y = venous_res, color = arterial_venous_res)) +
  geom_point() +
  scale_color_distiller(palette = "RdBu", guide = "none") +
  # geom_abline(intercept = 0, slope = 1) +
  theme_bw() +
  coord_cartesian(xlim = c(-0.15, 0.15), ylim = c(-0.4, 0.4)) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text = element_text(size = 14, colour = "black"),
        title = element_text(size = 16, colour = "black")) + 
  labs(x = " ", y = " ") +
  ggtitle("RZ")

bz_plot <- ggplot(bz_res_ecSFGE, aes(x = arterial_res, y = venous_res, color = arterial_venous_res)) +
  geom_point() +
  scale_color_distiller(palette = "RdBu", guide = "none") +
  # geom_abline(intercept = 0, slope = 1) +
  theme_bw() +
  coord_cartesian(xlim = c(-0.15, 0.15), ylim = c(-0.4, 0.4)) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text = element_text(size = 14, colour = "black"),
        title = element_text(size = 16, colour = "black")) + 
  labs(x = "Arterial Residuals", y = " ") +
  ggtitle("BZ")

iz_plot <- ggplot(iz_res_ecSFGE, aes(x = arterial_res, y = venous_res, color = arterial_venous_res)) +
  geom_point() +
  scale_color_distiller(palette = "RdBu", guide = "none") +
  # geom_abline(intercept = 0, slope = 1) +
  theme_bw() +
  coord_cartesian(xlim = c(-0.15, 0.15), ylim = c(-0.4, 0.4)) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text = element_text(size = 14, colour = "black"),
        title = element_text(size = 16, colour = "black")) + 
  labs(x = " ", y = " ") +
  ggtitle("IZ")

fz_plot <- ggplot(fz_res_ecSFGE, aes(x = arterial_res, y = venous_res, color = arterial_venous_res)) +
  geom_point() +
  scale_color_distiller(palette = "RdBu", name = "Arterial-Venous Residuals") +
  # geom_abline(intercept = 0, slope = 1) +
  theme_bw() +
  coord_cartesian(xlim = c(-0.15, 0.15), ylim = c(-0.4, 0.4)) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        legend.key.size = unit(1, 'cm'), 
        legend.key.height = unit(1, 'cm'), 
        legend.key.width = unit(1, 'cm'),
        legend.title = element_text(size=14, colour = "black"), 
        legend.text = element_text(size=12, colour = "black"),
        axis.text = element_text(size = 14, colour = "black"),
        title = element_text(size = 16, colour = "black")) +
  labs(x = " ", y = " ") +
  ggtitle("FZ")

pdf(file = "user/kford/git/MI_Spatial/plots/residuals/res_ecSFGE_venous_vs_arterial.pdf", width = 20, height = 4)
ctrl_plot + rz_plot + bz_plot + iz_plot + fz_plot + patchwork::plot_layout(ncol = 5)
dev.off()

