# meningioma-spatial

Code for **"Integrative Analysis of DNA Methylation Profiles and Spatial Transcriptomics Characterizes Spatial-Molecular Programs in Classes of Benign Meningiomas."**

We classify 19 meningiomas into previously described DNA methylation classes (Choudhury et al.) using bulk methylation profiling and measure spatially resolved gene expression using 10X Visium for each sample. We identify robust spatially variable genes and spatial gene expression modules representing immune and angiongenesis gene expression programs. We find that angiogenesis gene expression is localized to "hostspots" with variable sizes in different tissues. We identify angiogenesis hotspots and quantify their sizes across samples with each DNA methylation class. Generalization of these trends is explored in an independent cohort of 22 meningiomas profiled by 10X Visium (Maas et al., 2026; GEO GSE313694).

Code to replicate the paper's analysis and reproduce the figures is included in this repository as described below: 

#### cohort characteristics and survival analysis
> R/cohort_plots.ipynb
- Cohort characteristics figure (Figure 1B) > figures/clincial_characteristics.pdf
- Kaplan Meier figure (Figure 1D) > figures/survival.pdf

#### methylation classification
> R/methylation_classification_clean.ipynb
- Clusters table > R/objects/meningioma_methylation_clusters.csv
- methylation log fold change wrt Chodhury et al (Supp Fig 1A) > figures/methylation_classification/methylation_lfcComparsion_combined.pdf
- methylation profile heatmap (Figure 1C) > figures/methylation_classification/mehtylation_heatmap.pdf
- methylation profile PCA (Supp Fig 1B) > figures/methylation_classification/mehtylation_pca.pdf

#### 10X Visium data reading + filtering 
> R/visium_read_data.r

#### methylation class differential expresion from 10X Visium
> R/methylation_differences.ipynb
- Differentially expressed genes spatial gene expression (Figure 1E) > figures/DEgenes_viz_[meth class]_[gene]_scale.pdf
- Average gene expression heat map (Supp Fig 1C) > figures/methylation_DEGheatmap.pdf
- Differential gene expression log fold changes wrt Chodhury et al (Supp Fig 1D) > figures/methylation_DEGlfcComparison.pdf
- immune enriched class differential expression GSEA (Supp Fig 1E) > figures/methylation_gsea_immune.pdf

#### robust spatially variable gene (SVG) identification 
> R/nnsvg_robust.r 
generates spatial bootstraps and finds all SVGs within each spatial bootsrap
> R/svg_modules_clean.ipynb `CONSENSUS SVGS`
takes as input the spatial bootstraps and SVGs from nnsvg_robust.r and finds robust SVGs for each sample

#### spatial gene expression modules
> R/svg_modules_clean.ipynb `SPATIAL GENE MODULES`
finds correlated robust SVGs within each sample and shared spatial gene expression modules across each sample. Module gene set enrichement predicts immune and angiogenesis pathway enrichments. 
- Module GSEA figures (Figure 2B) > figures/modules/modules_gsea.pdf
- Module average expression figures (Figure 2C) > figures/modules/module_exp_levels.pdf

#### angiogenesis hotspot scales
> R/svg_modules_clean.ipynb `ANGIO MODULE SCALE`
identifies contiguous regions of angiogenesis expression ('hotspots'), computes areas of hotspot regions for each sample
- Average angiogenesis hostpot scale figure (Figure 3C) > figures/angio_hotspots/angio_scale.pdf

#### robustness analysis 
> R/angio_scale_robustness.ipynb
sensitivity analysis for parameters used to identify angiogenesis hostspots regions including percentile threshold used to identify high angiogenesis expression, minimum and maximum thresholds used for hotspot region detection. 
- Robustness to percentile threshold (Supp Fig 6) > figures/angio_hotspots/robustness_threshold_boxplots.pdf 
- Robustness to minimum and maximum component size thresholds (Sup Fig 7) > figures/angio_hotspots/robustness_threshold_meth_comparisons_W_WO_outliers_Wmin[0/3]_Wmax[0.1/1].pdf

#### validation on external cohort
> R/validation/scripts/03_maas_manuscript_method.R



## Figures and tables

### Main figures

| Figure | Content | Script |
|---|---|---|
| 1A–B | Study workflow, cohort characteristics | schematic / table |
| 1C | Methylation heatmap of 1876 CpG sites | `methylation_classification_clean.ipynb` (`methylation_heatmap.pdf`) |
| 1E | Spatial expression of class-specific genes (CXCR7, LYVE1, EDN3) | `svg_modules_clean.ipynb`, section "Visualize spatial expression of specific genes" |
| 2A | Module identification pipeline | schematic |
| 2B | Gene set enrichment of immune and angiogenesis modules | `svg_modules_clean.ipynb`, section "Module gene set enrichment" |
| 2C | Module average expression by class | `svg_modules_clean.ipynb` (`modules_exp_levels.pdf`); reproduced in `R/validation/scripts/01_primary_manuscript_method.R` |
| 2D | Spatial maps of immune and angiogenesis modules | `svg_modules_clean.ipynb`, section "Visualize module expression" |
| 3A–B | Angiogenesis module maps and hotspots | `svg_modules_clean.ipynb` (`angio_tissue_hotspots_zoom_scale1mm_right.pdf`) |
| 3C | Angiogenic hotspot scale by class | `svg_modules_clean.ipynb` (`angio_scale.pdf`); reproduced in `R/validation/scripts/01_primary_manuscript_method.R` |

### Supplementary figures

| Figure | Content | Script |
|---|---|---|
| S1A | Methylation fold change vs Choudhury et al. | `methylation_classification_clean.ipynb` (`methylation_lfcComparison.pdf`) |
| S1B | PCA of methylation profiles | `methylation_classification_clean.ipynb` (`methylation_pca.pdf`) |
| S1C–E | Differentially expressed genes, fold change vs Choudhury et al., GSEA | `methylation_differences.ipynb` (`methylation_DEGheatmap.pdf`, `methylation_DEGlfcComparison.pdf`, `methylation_gsea_immune.pdf`) |
| S3 | Robust SVG pipeline and Jaccard similarity between samples | `svg_modules_clean.ipynb` (`svg_jacsim_heatmap.pdf`, `svg_jacsim_boxplot_pvals.pdf`) |
| S4 | Spatial expression of representative SVGs | `svg_modules_clean.ipynb`, section "Visualize spatial expression of specific genes" |
| S5 | Spatial maps of the immune module | `svg_modules_clean.ipynb` (`immune_tissue_gexp_full.pdf`) |
| S6 | Hotspot sensitivity to percentile threshold | `angio_scale_robustness.ipynb` (`robustness_threshold*.pdf`) |
| S7 | Hotspot sensitivity to size thresholds; disaggregated hotspots | `angio_scale_robustness.ipynb` (`robustness_threshold_meth_comparisons_*.pdf`, `threshold_0.25_*.pdf`) |
| S8 | Number of hotspots vs tissue size | `angio_scale_robustness.ipynb` (`sample_exclusion_nHotspotsVsSampleSize.pdf`) |
| S9 | Immune module maps, Maas et al. cohort | `R/validation/scripts/04_maas_figures_stats.R` |
| S10 | Immune module by Heidelberg subclass | `R/validation/scripts/04_maas_figures_stats.R` |
| S11 | Angiogenesis module maps, Maas et al. cohort | `R/validation/scripts/04_maas_figures_stats.R` |
| S12 | Angiogenic hotspots, Maas et al. cohort | `R/validation/scripts/04_maas_figures_stats.R` |
| S13 | Angiogenesis module and hotspot scale by Heidelberg subclass | `R/validation/scripts/04_maas_figures_stats.R` |
| S14 | Modules and hotspot scale by approximate Choudhury et al. class | `R/validation/scripts/04_maas_figures_stats.R` |
| S15 | Example tumor with copy-number-defined subclones (MNG_Sample_17) | `R/validation/scripts/05_mng17_gnn_regions.py`, `06_mng17_supp_fig15.R` |

### Supplementary tables

| Table | Content | Script |
|---|---|---|
| S1 | Robust SVGs in each spatial module | `svg_modules_clean.ipynb` (`R/objects/module_genes.csv`) |
| S2 | GO terms for immune and angiogenesis modules | `svg_modules_clean.ipynb`, section "Module gene set enrichment" |
| S3 | Pairwise class comparisons with effect sizes (A–B Maas et al.; C–D primary cohort) | `R/validation/scripts/02_primary_stats.R`, `04_maas_figures_stats.R`, `07_supplementary_table3.py` |


## Data

Data are not stored in this repository (`data/` is listed in `.gitignore`).

- **Primary cohort** (10X Visium and bulk DNA methylation arrays for 19 meningiomas): available through Vivli, https://doi.org/10.25934/PR00012116. The notebooks expect Space Ranger outputs under `data/visium/` and methylation IDAT files under `data/methylation/`; `visium_read_data.r` writes `visium_all.rds` and `gene_info.rds` to `data/visium/`.
- **Choudhury et al. reference methylation data**, used to train the classifier: `data/methylation_choudhury_etal/` (see Choudhury et al., Nat Genet 2022).
- **Maas et al. validation cohort**: GEO GSE313694. See `R/validation/README.md`.


