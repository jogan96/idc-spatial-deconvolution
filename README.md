# Spatial deconvolution of invasive ductal carcinoma

Mapping cell types from my own single-cell analysis of breast tumour onto a 10x Visium
section of invasive ductal carcinoma, to ask a question that dissociation destroys:
**where do tumour-associated macrophages sit relative to proliferating tumour?**

## Finding

In Visium spots dominated by tumour epithelium (n = 3,289), macrophage content falls
monotonically as the proliferating fraction of that epithelium rises, from **11.3% in the
least proliferative quartile to 7.7% in the most**, a 32% relative reduction.

Pearson r = −0.270, 95% CI −0.301 to −0.238, p < 2.2 × 10⁻¹⁶.

![Macrophage content against proliferation](plots/macrophage_vs_cycling.png)

The association is visible in the tissue as well as the statistics. Regions of high cycling
signal are depleted of macrophage signal in the same locations.

![Cell type maps](plots/rctd_celltype_maps.png)

## Data

| | Source |
|---|---|
| Single-cell reference | 10x Genomics, 7.5k sorted cells from human invasive ductal carcinoma, 3' v3.1 |
| Spatial | 10x Genomics, Human Breast Cancer Block A Section 1, Visium, Space Ranger 1.1.0 |

The spatial sample is fresh frozen invasive ductal carcinoma, AJCC/UICC Stage IIA,
ER positive, PR negative, HER2 positive, annotated with ductal carcinoma in situ,
lobular carcinoma in situ and invasive carcinoma. Matching the subtype to the reference
was deliberate, since deconvolution requires a reference whose cell states exist in the
target tissue.

Neither dataset is committed. Both are public and free; see `docs/get_data.md`.

## Scripts

Run in order.

| Script | Does |
|---|---|
| `01_reference.R` | Reproduces the single-cell analysis and saves the annotated reference |
| `02_visium.R` | Loads, QCs and clusters 3,798 Visium spots |
| `03_deconvolution.R` | RCTD deconvolution of spots against the reference |
| `04_analysis.R` | The proliferation question, statistics and figures |

## Method decisions

**SCTransform rather than LogNormalize on the spatial data.** On Visium the molecules
captured per spot depend on how many cells fell under that 55 µm spot, so total counts
carry biological signal as well as technical variation. LogNormalize forces every spot to
the same total and discards it.

**Twenty principal components.** The elbow flattens at about PC20. The single-cell data
uses 15; different data, different elbow.

**No spots filtered, and this was a decision rather than an oversight.** At thresholds
commonly applied to Visium, `nFeature < 500` removes 1 spot, `nCount < 1000` removes 3,
and `percent.mt > 10` removes 43. Maximum mitochondrial content across the whole slide is
14.4%, below the 15% cutoff used on the matched single-cell data. The high-mitochondrial
spots form a band along the top tissue margin rather than an internal patch, consistent
with partial spot coverage at the edge rather than damage. All 3,798 spots retained.

**RCTD in full mode rather than doublet mode.** Doublet mode assumes at most two cell types
per spot. A 55 µm Visium spot captures roughly one to ten cells, so mixtures are the norm.

**Epithelial clusters given to RCTD separately rather than merged.** This one came from a
failure. Merging six epithelial clusters into a single class first produced an implausible
result: the 120-cell cycling population was assigned 62.5% of the slide while the 2,497-cell
epithelial class got 5.9%. RCTD fits expression profiles, and an average across six
heterogeneous clusters resembles none of them, so it loses to any tighter competing profile.
Supplying the clusters separately gave 69% total epithelium, which is credible for this
tissue. The failed version is not in the repository but the reasoning is here because the
diagnosis matters more than the clean run.

**Compositional control on the main result.** RCTD weights sum to 1 per spot, so negative
correlations between components are partly structural. The headline analysis therefore
restricts to epithelium-dominated spots and correlates macrophage content against the
cycling fraction *within* the epithelium, which largely removes the constraint. The raw
correlation is −0.529; after the control it is −0.270 and still highly significant.

## Limitations

- One Visium section from one patient. No replication.
- The single-cell reference is also one patient, and a different one. Immune and stromal
  profiles transfer reasonably across donors; malignant epithelium does not, which is why
  the conclusion is framed around macrophages rather than tumour subpopulations.
- Epithelial clusters 0, 1, 2, 3 and 5 are only weakly distinguishable (32 to 46
  discriminating genes each). Their individual weights are not interpretable. Summed they are.
- Pericytes rest on 30 reference cells, just above RCTD's 25-cell minimum. Treat those
  weights as indicative.
- Macrophages are a single class here. No polarisation states are resolved.
- This is an association in one section. It does not establish that proliferation excludes
  macrophages, only that the two are spatially anticorrelated.

## Requirements

R, Seurat v5, spacexr 2.2.1. See `session_info_spatial.txt` for the exact environment.