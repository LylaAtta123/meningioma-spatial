# Validation analyses (revision)

Code for the analyses added during revision: the primary-cohort statistics and the external validation in the Maas et al. (2026) 10X Visium cohort (GEO GSE313694). The Maas et al. samples are processed with the same quality control, normalization, module scoring and angiogenic hotspot calling as the primary cohort.

Run every script from this folder (`R/validation`). Outputs are written to `output/`.

| Script | Produces |
|---|---|
| `scripts/01_primary_manuscript_method.R` | Primary cohort module averages and hotspot scales (Figures 2C and 3C) |
| `scripts/02_primary_stats.R` | Primary cohort pairwise tests and leave-one-out analysis (Supplementary Table 3C–D) |
| `scripts/03_maas_manuscript_method.R` | Maas et al. cohort processed with the same method |
| `scripts/04_maas_figures_stats.R` | Supplementary Figures 9–14, Supplementary Table 3A–B, Reviewer Figure 6 |
| `scripts/05_mng17_gnn_regions.py` | Methylation-class regions for MNG_Sample_17 from the Maas et al. GNN predictions |
| `scripts/06_mng17_supp_fig15.R` | Supplementary Figure 15 |
| `scripts/07_supplementary_table3.py` | Supplementary Table 3 (sheets A–D) |

## Inputs

Included in this folder:

- `data/maas_methylation_classes.csv`: Heidelberg methylation subclass for each Maas et al. sample
- `data/maas_positions/`: spot positions (`tissue_positions.csv`) for each Maas et al. sample, from the GEO `*_spatial.tar.gz` files
- `data/mng17_gnn_predictions.png`: GNN methylation-group prediction maps for MNG_Sample_17 from Maas et al.

From elsewhere in this repository:

- `../objects/module_genes.csv`
- `../objects/meningioma_methylation_clusters.csv`

Not included (download or build before running):

- `data/GSE313694_RAW/*_raw_feature_bc_matrix.h5`: raw feature-barcode matrices from GEO GSE313694
- `data/visium_all.rds`: primary cohort Visium object, built with `../visium_read_data.r`

## Software

R (Matrix, hdf5r, RANN, igraph, sp, dplyr, ggplot2, patchwork, openxlsx) and Python 3 (numpy, pandas, scipy, pillow, openpyxl).
