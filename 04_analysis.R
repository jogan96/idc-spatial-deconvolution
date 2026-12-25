# -----------------------------------------------------------------------------------------
# Spatial analysis: macrophage content against tumour proliferation
# Author: Jessica Ogan
# Date: 25/12/2026
# Input:  output/rctd_results_clusters.rds, output/visium_clustered.rds
# Output: plots/, output/rctd_weights.csv
# -----------------------------------------------------------------------------------------

library(Seurat)
library(spacexr)
library(ggplot2)
library(dplyr)

set.seed(1234)

myRCTD2 <- readRDS("output/rctd_results_clusters.rds")
vis     <- readRDS("output/visium_clustered.rds")

### Step 6: Cell type weights per spot
ws2 <- as.data.frame(as.matrix(myRCTD2@results$weights))
ws2 <- sweep(ws2, 1, rowSums(ws2), "/")

# Each epithelial cluster was given to RCTD separately, because an averaged
# profile across six heterogeneous clusters fits no real population and loses
# to any tighter competing profile. Clusters 0,1,2,3,5 are only weakly
# distinguishable from one another (32-46 discriminating genes each), so their
# individual weights are not interpretable. Summed they are.
epi_cols <- c("Epi_0", "Epi_1", "Epi_2", "Epi_3", "Epi_5", "Epi_6")
ws2$Epithelial_total <- rowSums(ws2[, epi_cols])

round(colMeans(ws2), 3)
write.csv(ws2, "output/rctd_weights.csv")

### Step 7: Does macrophage content track tumour proliferation?
# RCTD weights are compositional and sum to 1 per spot, so negative correlations
# are partly structural. With 11 components the null expectation is about -0.1.
round(cor(ws2$Macrophage_Monocyte, ws2$Epi_cycling), 3)      # -0.529
round(cor(ws2$Macrophage_Monocyte, ws2$Epithelial_total), 3) # -0.321

# Compositional control: restrict to epithelium-dominated spots and ask whether
# macrophage content tracks the cycling fraction *within* that epithelium.
epi_rich <- ws2[(ws2$Epithelial_total + ws2$Epi_cycling) > 0.5, ]
cf <- epi_rich$Epi_cycling / (epi_rich$Epithelial_total + epi_rich$Epi_cycling)
nrow(epi_rich)                                               # 3289
cor.test(epi_rich$Macrophage_Monocyte, cf)                   # r = -0.270, p < 2.2e-16

q    <- quantile(cf, c(0.25, 0.75))
low  <- epi_rich$Macrophage_Monocyte[cf <= q[1]]
high <- epi_rich$Macrophage_Monocyte[cf >= q[2]]
round(c(mean_low = mean(low), mean_high = mean(high)), 3)    # 0.113 vs 0.077
wilcox.test(low, high)$p.value                               # below double precision

### Step 8: Figures
vis <- AddMetaData(vis, metadata = ws2[colnames(vis), ])

p_decon <- SpatialFeaturePlot(vis,
                              features = c("Epithelial_total", "Epi_cycling", "Macrophage_Monocyte"),
                              ncol = 3)
ggsave("plots/rctd_celltype_maps.png", p_decon, width = 15, height = 5, dpi = 300)

df <- data.frame(macrophage = epi_rich$Macrophage_Monocyte, cycling_fraction = cf)
df$quartile <- cut(df$cycling_fraction, quantile(df$cycling_fraction, 0:4/4),
                   labels = c("Q1 least", "Q2", "Q3", "Q4 most"), include.lowest = TRUE)

p_box <- ggplot(df, aes(quartile, macrophage, fill = quartile)) +
  geom_boxplot(outlier.size = 0.3) +
  theme_minimal() + theme(legend.position = "none") +
  labs(title = "Macrophage content falls as tumour proliferation rises",
       subtitle = "Epithelium-dominated Visium spots, n = 3,289, invasive ductal carcinoma",
       x = "Cycling fraction of epithelium, quartile",
       y = "Macrophage and monocyte proportion per spot")
ggsave("plots/macrophage_vs_cycling.png", p_box, width = 7, height = 5, dpi = 300)

writeLines(capture.output(sessionInfo()), "session_info_spatial.txt")