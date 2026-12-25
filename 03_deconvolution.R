# -----------------------------------------------------------------------------------------
# RCTD deconvolution: mapping IDC single-cell types onto Visium spots
# Author: Jessica Ogan
# Date: 24/12/2026
# Input:  output/idc_reference_annotated.rds, output/visium_clustered.rds
# Output: output/rctd_results.rds
# -----------------------------------------------------------------------------------------

library(Seurat)
library(spacexr)
library(dplyr)

set.seed(1234)

ref_obj <- readRDS("output/idc_reference_annotated.rds")
vis     <- readRDS("output/visium_clustered.rds")

### Step 5a: Build the reference
# Each epithelial cluster is given to RCTD as its own type rather than merged
# into one "Epithelial" class. RCTD fits expression profiles, so an average
# across six heterogeneous clusters resembles none of them and loses to any
# tighter competing profile. Merging them first gave the 120-cell cycling
# population 62.5% of the slide against 5.9% for the 2,497-cell class, which
# is not credible. Splitting by cluster fixes it.
# Slashes are removed because RCTD builds internal file paths from these names.
lab <- paste0("Epi_", as.character(ref_obj$seurat_clusters))
lab[ref_obj$seurat_clusters == "4"]  <- "Macrophage_Monocyte"
lab[ref_obj$seurat_clusters == "7"]  <- "Epi_cycling"
lab[ref_obj$seurat_clusters == "8"]  <- "Fibroblast"
lab[ref_obj$seurat_clusters == "9"]  <- "Endothelial"
lab[ref_obj$seurat_clusters == "10"] <- "Pericyte"

ref_obj$celltype_rctd <- lab
table(ref_obj$celltype_rctd)   # 11 types, all above RCTD's 25-cell minimum

counts_ref <- GetAssayData(ref_obj, assay = "RNA", layer = "counts")
celltypes  <- as.factor(ref_obj$celltype_rctd)
names(celltypes) <- colnames(ref_obj)
nUMI_ref   <- colSums(counts_ref)

reference <- Reference(counts_ref, celltypes, nUMI_ref)

### Step 5b: Build the spatial object
counts_sp <- GetAssayData(vis, assay = "Spatial", layer = "counts")
coords    <- GetTissueCoordinates(vis)[, c("x", "y")]
nUMI_sp   <- colSums(counts_sp)

puck <- SpatialRNA(coords, counts_sp, nUMI_sp)

### Step 5c: Run RCTD
# full mode allows any number of cell types per spot. doublet mode assumes at
# most two, which is wrong for 55 um spots capturing roughly 1 to 10 cells.
myRCTD <- create.RCTD(puck, reference, max_cores = 4)
myRCTD <- run.RCTD(myRCTD, doublet_mode = "full")

saveRDS(myRCTD, "output/rctd_results_clusters.rds")