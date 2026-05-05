# Inv16 scRNA-seq Analysis: Fli1 Regulon Activity in STHSC and MPP Populations

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)

## Overview

This repository contains all analysis code accompanying the manuscript:

> **[Cohesin haploinsufficiency and inv(16) cooperate to reinforce Fli1 gene transcriptional programs during acute myeloid leukemia initiation and maintenance]**
> [ Alison E Meyer, Katelyn E Heimbruch, Kirthi Pulakanti, Cary Stelloh, Nataly Cruz-Rodriguez, Josiah Murray, Dandan Wang, Lisa Latzko, Sebastian Vosberg, Philipp A Greif, Lucio H Castilla, John A Pulikkan, Subramaniam Malarkannan, and Sridhar Rao], *[Journal-Leukemia(In preparation]*, [2026]. DOI: [manuscript DOI]
We performed single-cell RNA sequencing (scRNA-seq) on bone marrow from Inv(16) heterozygous (HET) and wild-type (WT) mice to characterize transcriptional differences in LSK populations. Analysis focuses on *Fli1* expression and regulon activity across short-term HSC (STHSC) and multipotent progenitor (MPP) compartments,using both differential expression (DESeq2) and transcription factor network inference (pySCENIC).

---

## Repository Structure

```
Inv16-scRNAseq/
├── README.md
├── R/
│   ├── 01_Seurat_QC_Integration_Annotation.R    # QC, integration, SingleR annotation
│   ├── 02_DESeq2_Fli1_Analysis.R                # DESeq2 DE + Fli1 figures (Fig 4)
│   └── 03_SCENIC_PostProcessing_Figures.R        # AUC analysis + Fig 5
├── bash/
│   └── 01_pySCENIC_pipeline.sh                   # GRN → CisTarget → AUCell
└── int/                                           # Auto-generated; listed in .gitignore
    ├── exprMat_subset_filtered.Rds                # SCENIC expression input
    └── cellInfo_subset.Rds                        # Cell metadata for SCENIC
```

> **Note:** The `int/` directory is generated automatically by the scripts and
> should be added to `.gitignore`. Large intermediate files are not tracked in
> this repository.

---

## Data Availability

| Data | Repository | Accession |
|------|-----------|-----------|
| Raw scRNA-seq (10x Genomics) | NCBI GEO | [GSE286946] |
| Haemopedia mouse reference | haemosphere.org | `Haemopedia-Mouse-RNASeq_cpm.txt` |
| pySCENIC TF list (mm10) | resources.aertslab.org | `allTFs_mm.txt` |
| pySCENIC ranking databases | resources.aertslab.org | `mm10__refseq-r80__*.mc9nr.feather` |
| pySCENIC motif annotation | resources.aertslab.org | `motifs-v9-nr.mgi-m0.001-o0.0.tbl` |

Reference files for pySCENIC are downloaded automatically by
`bash/01_pySCENIC_pipeline.sh` (Step 1 of that script).

---

## Analysis Workflow

Scripts must be run in order. The output of each script is the input to the next.

```
01_Seurat_QC_Integration_Annotation.R
        |
        +--> integratedOBJECT.rds
        +--> int/exprMat_subset_filtered.Rds   (SCENIC input)
        |
        v
01_pySCENIC_pipeline.sh   (bash — run on HPC or local with conda)
        |
        +--> pyscenic/auc_matrix.csv
        |
        v
02_DESeq2_Fli1_Analysis.R
        |
        +--> Findmarkers_AllClusters_HetvsWT_DESeq2.xlsx
        +--> Findmarkers_MPP_STHSC_HetvsWT_DESeq2.xlsx
        +--> DESeq2OUT_SIGMergedClusters_HETvsWT.csv
        |
        v
03_SCENIC_PostProcessing_Figures.R
        |
        +--> Figure 5 PDFs
```

### Step-by-step description

| Script | Step | Description |
|--------|------|-------------|
| `01_Seurat...R` | 1 | Load 10x data; create Seurat objects (HET1, HET2, WT1, WT2) |
| `01_Seurat...R` | 2 | QC filtering by nFeature_RNA and mitochondrial read percentage |
| `01_Seurat...R` | 3 | Per-sample normalization, variable features, PCA, UMAP |
| `01_Seurat...R` | 4 | Cell type annotation with SingleR (Haemopedia bulk RNA-seq reference) |
| `01_Seurat...R` | 5 | Subset to STHSC and MPP cells only |
| `01_Seurat...R` | 6 | CCA integration across 4 samples |
| `01_Seurat...R` | 7 | Clustering at resolution 0.2 (9 clusters); export SCENIC input matrix |
| `01_pySCENIC...sh` | 8 | GRN inference with GRNBoost2 |
| `01_pySCENIC...sh` | 9 | CisTarget: prune GRN to motif-supported regulons |
| `01_pySCENIC...sh` | 10 | AUCell: score each cell per regulon; export `auc_matrix.csv` |
| `02_DESeq2...R` | 11 | DESeq2 HET vs WT per cluster and per cell type (MPP, STHSC) |
| `02_DESeq2...R` | 12 | Fli1 VlnPlots and barplots (Figure 4c, 4d) |
| `03_SCENIC...R` | 13 | Load AUC matrix; heatmaps of regulon activity (Figure 5a) |
| `03_SCENIC...R` | 14 | Fli1 expression boxplot by genotype (Figure 5c) |
| `03_SCENIC...R` | 15 | Fli1 expression vs AUC scatter + ANOVA interaction (Figure 5d) |

---

## Figures Generated

| Figure | Script | Output File | Description |
|--------|--------|-------------|-------------|
| Fig 4a | `02_DESeq2...R` | `Fig4a-1.pdf`, `Fig4a-2.pdf` | UMAP by genotype |
| Fig 4b | `02_DESeq2...R` | `Fig4b-1.pdf`, `Fig4b-2.pdf` | UMAP by predicted cell type |
| Fig 4c | `02_DESeq2...R` | `Fig4c_Fli1_vln_sigClusters.pdf` | Fli1 VlnPlot, sig. clusters (DESeq2) |
| Fig 4d | `02_DESeq2...R` | `Figure4d_Fli1_VlnPlot_byCelltype.pdf` | Fli1 by cell type |
| Fig 5a | `03_SCENIC...R` | `FinalFig5a_Heatmap_4regulons_Zscore.pdf` | Regulon activity heatmap (Z-score) |
| Fig 5c | `03_SCENIC...R` | `Fig5c_Fli1_Expression_Boxplot_byGenotype.pdf` | Fli1 expression boxplot |
| Fig 5d | `03_SCENIC...R` | `Fig5d_Fli1_Scatter_Q3_Annotated.pdf` | Fli1 expression vs AUC scatter |
| Supp Fig 6a | `02_DESeq2...R` | `SuppFig6a.pdf` | UMAP with cluster labels |
| Supp Fig 6b | `02_DESeq2...R` | `SuppFig6b.pdf` | Fli1 feature plot |

---

## Software Requirements

### R packages

| Package | Version tested | Source |
|---------|---------------|--------|
| R | >= 4.3.0 | cran.r-project.org |
| Seurat | >= 5.0.0 | CRAN |
| SingleR | >= 2.0.0 | Bioconductor |
| SingleCellExperiment | >= 1.20.0 | Bioconductor |
| biomaRt | >= 2.54.0 | Bioconductor |
| ggplot2 | >= 3.4.0 | CRAN |
| ggpubr | >= 0.6.0 | CRAN |
| dplyr | >= 1.1.0 | CRAN |
| gridExtra | >= 2.3 | CRAN |
| openxlsx | >= 4.2.5 | CRAN |
| pheatmap | >= 1.0.12 | CRAN |
| SCopeLoomR | >= 0.13.0 | GitHub (aertslab) |

Install R dependencies:

```r
# CRAN packages
install.packages(c("Seurat", "ggplot2", "ggpubr", "dplyr",
                   "gridExtra", "openxlsx", "pheatmap"))

# Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("SingleR", "SingleCellExperiment", "biomaRt"))

# SCopeLoomR (for building .loom file for pySCENIC)
if (!requireNamespace("devtools", quietly = TRUE))
    install.packages("devtools")
devtools::install_github("aertslab/SCopeLoomR")
```

### Python / pySCENIC

A conda environment is required for `bash/01_pySCENIC_pipeline.sh`.

```bash
# Create and activate environment
conda create -n pyscenic-env python=3.10
conda activate pyscenic-env

# Install pySCENIC and dependencies
pip install pyscenic
pip install dask[dataframe] distributed
```

Tested with: pySCENIC 0.12.1, Python 3.10, GRNBoost2 (arboreto).

---

## How to Run

### 1. Clone the repository

```bash
git clone https://github.com/[your-username]/Inv16-scRNAseq.git
cd Inv16-scRNAseq
```

### 2. Download raw data

Download the 10x Genomics output folders from GEO ([GSE XXXXXX]) and place
them in your working directory:

```
filtered_feature_bc_matrix_Inv16_981/   # HET replicate 2
filtered_feature_bc_matrix_Inv16_982/   # HET replicate 1
filtered_feature_bc_matrix_Inv16_983/   # WT replicate 2
filtered_feature_bc_matrix_Inv16_984/   # WT replicate 1
```

Download `Haemopedia-Mouse-RNASeq_cpm.txt` from http://haemosphere.org/ and
update its path at the top of `R/01_Seurat_QC_Integration_Annotation.R`.

### 3. Run R script 1 (Seurat)

```r
source("R/01_Seurat_QC_Integration_Annotation.R")
```

This produces `integratedOBJECT.rds` and `int/exprMat_subset_filtered.Rds`.

### 4. Build the .loom file for pySCENIC (in R)

```r
library(SCopeLoomR)
exprMat <- readRDS("int/exprMat_subset_filtered.Rds")
build_loom("pyscenic/exprMat_subset_filtered.loom", dgem = exprMat)
```

### 5. Run pySCENIC (bash)

```bash
conda activate pyscenic-env
bash bash/01_pySCENIC_pipeline.sh
```

This will download reference files, run GRNBoost2, CisTarget, and AUCell,
and output `pyscenic/auc_matrix.csv`.

### 6. Run R script 2 (DESeq2 + Figure 4)

```r
source("R/02_DESeq2_Fli1_Analysis.R")
```

### 7. Run R script 3 (SCENIC post-processing + Figure 5)

```r
source("R/03_SCENIC_PostProcessing_Figures.R")
```

---

## Key Analysis Parameters

| Parameter | Value | Rationale |
|-----------|-------|-----------|
| HET mt% cutoff | < 12% | Leukemic cells have elevated mitochondrial content |
| WT mt% cutoff | < 4% | Standard threshold for normal bone marrow |
| Integration method | CCA | Corrects batch effects across 4 samples |
| Clustering resolution | 0.2 | Yields 9 biologically interpretable clusters |
| PCA dims (integration) | 1–12 | Selected by ElbowPlot inspection |
| DE test | DESeq2 | Recommended for scRNA-seq pseudobulk comparison |
| SCENIC gene filter | >= 1% cells | Standard pySCENIC recommendation |
| GRN method | GRNBoost2 | Faster alternative to GENIE3; seed = 42 for reproducibility |
| AUC threshold | Top 10% mean AUC | pySCENIC AUC scores are lower than R SCENIC; quantile used |
| Regulons shown | Fli1, Fos, Spi1, Elf4 | ETS/AP-1 TFs relevant to HSPC identity and Inv16 |

---

## Reproducibility Notes

- GRNBoost2 `--seed 42` is set in the bash script for reproducible GRN inference.
- R `set.seed()` is not required for Seurat CCA integration but results may vary
  slightly across Seurat versions. All results were generated with Seurat 5.3.0.
- pySCENIC AUC scores are typically lower than those from the R SCENIC package
  due to differences in implementation. A top-10% quantile threshold is used
  instead of an absolute cutoff.

---

## Citation

If you use this code, please cite the manuscript and this repository:

> [Author list]. [Manuscript title]. *[Journal]*. [Year]; DOI: [DOI]

Code archived at: https://github.com/[your-username]/Inv16-scRNAseq
Zenodo DOI: 10.5281/zenodo.XXXXXXX

---

## Contact

[Your Name]
[your.email@institution.edu]
[Lab Name], [Institution]
