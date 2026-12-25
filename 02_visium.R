# -----------------------------------------------------------------------------------------
# Spatial transcriptomics: 10x Visium, human invasive ductal carcinoma
# Author: Jessica Ogan
# Date: 24/12/2026
# Input:  raw_data/visium/ (Space Ranger 1.1.0 output, 10x Block A Section 1)
# Output: output/visium_clustered.rds, plots/
# -----------------------------------------------------------------------------------------

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

dir.create("plots", showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)

set.seed(1234)

### Step 1: Unpack and load
# Unpack the spatial folder if it is not already there, so a fresh clone works
if (!dir.exists("raw_data/visium/spatial")) {
  tarball <- list.files("raw_data/visium", pattern = "spatial.*tar", full.names = TRUE)
  untar(tarball, exdir = "raw_data/visium")
}

# Load10X_Spatial expects the matrix and the spatial/ folder side by side.
# The filename must be given explicitly because 10x prefixes it with the sample name.
vis <- Load10X_Spatial(
  data.dir = "raw_data/visium",
  filename = "V1_Breast_Cancer_Block_A_Section_1_filtered_feature_bc_matrix.h5",
  assay    = "Spatial",
  slice    = "IDC"
)

vis$sample <- "V1_BreastCancer_BlockA_Section1"
vis

### Step 2: Quality control
# A Visium spot is not a cell. Each 55 um spot captures roughly 1 to 10 cells,
# so counts per spot track tissue density as well as quality, and filtering is
# lighter than for dissociated single cells.

vis[["percent.mt"]] <- PercentageFeatureSet(vis, pattern = "^MT-", assay = "Spatial")

# 2a. Distributions
qc_vln <- VlnPlot(vis,
                  features = c("nCount_Spatial", "nFeature_Spatial", "percent.mt"),
                  pt.size = 0.1, ncol = 3) + NoLegend()
qc_vln
ggsave("plots/visium_qc_violin.png", qc_vln, width = 12, height = 5, dpi = 300)

# 2b. The same metrics in tissue space.
# Low counts clustered in one region usually mean tissue damage rather than biology.
qc_spatial <- SpatialFeaturePlot(vis,
                                 features = c("nCount_Spatial", "nFeature_Spatial", "percent.mt"),
                                 ncol = 3)
qc_spatial
ggsave("plots/visium_qc_spatial.png", qc_spatial, width = 15, height = 5, dpi = 300)

# 2c. Numbers to decide thresholds from
summary(vis$nCount_Spatial)
summary(vis$nFeature_Spatial)
summary(vis$percent.mt)
ncol(vis)   # number of spots under tissue

# 2d. Filtering decision
# Inspected rather than assumed. At thresholds commonly applied to Visium:
#   nFeature_Spatial < 500:  1 spot
#   nCount_Spatial  < 1000:  3 spots
#   percent.mt      > 10:   43 spots, concentrated along the top tissue margin
# The high-mitochondrial spots form an edge band rather than an internal patch,
# consistent with partial spot coverage and sectioning stress at the margin.
# Maximum mitochondrial content across the slide is 14.4%, below the 15% cutoff
# used on the matched single-cell data, so no spots show evidence of real damage.
# All 3,798 spots retained; the margin band is revisited if any conclusion
# depends on spots in that region.

### Step 3: Normalisation
# SCTransform rather than LogNormalize. On Visium the molecules captured per spot
# depend on how many cells fell under that 55 um spot, so total counts carry
# biological signal, tissue density and cell type, as well as technical variation.
# LogNormalize forces every spot to the same total and discards that.
vis <- SCTransform(vis, assay = "Spatial", verbose = FALSE)

### Step 4: Dimensionality reduction and clustering
vis <- RunPCA(vis, assay = "SCT", verbose = FALSE)

ElbowPlot(vis, ndims = 50)
pcs <- 20   # elbow flattens at ~PC20; beyond this each component adds little

vis <- FindNeighbors(vis, dims = 1:pcs)
vis <- FindClusters(vis, resolution = 0.8, verbose = FALSE)
vis <- RunUMAP(vis, dims = 1:pcs)

# Clusters in expression space and in tissue space, side by side
p_umap    <- DimPlot(vis, reduction = "umap", label = TRUE) + NoLegend() + ggtitle("UMAP")
p_spatial <- SpatialDimPlot(vis, label = TRUE, label.size = 3) + ggtitle("Tissue")
p_clusters <- p_umap + p_spatial
p_clusters
ggsave("plots/visium_clusters.png", p_clusters, width = 14, height = 6, dpi = 300)

table(vis$seurat_clusters)

saveRDS(vis, "output/visium_clustered.rds")