# Getting the data

Neither dataset is committed. Both are public and free.

## Single-cell reference

10x Genomics, "7.5k Sorted Cells from Human Invasive Ductal Carcinoma, 3' v3.1".
Download the filtered feature-barcode matrix and place the archive at:

    raw_data/Breast_Cancer_3p_filtered_feature_bc_matrix.tar.gz

`01_reference.R` unpacks it.

## Spatial

10x Genomics, "Human Breast Cancer (Block A Section 1)", Visium, Space Ranger 1.1.0:
https://www.10xgenomics.com/datasets/human-breast-cancer-block-a-section-1-1-standard-1-1-0

Download two files into `raw_data/visium/`:

- Feature / barcode matrix HDF5 (filtered)
- Spatial imaging data

`02_visium.R` unpacks the spatial archive.