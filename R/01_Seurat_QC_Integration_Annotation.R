################################################################################
# Title:   Cohesin haploinsufficiency and inv(16) cooperate to reinforce Fli1
#          gene transcriptional programs during AML initiation and maintenance
#
# Authors: Dr Alison Meyer, Dr Katelyn Heimbruch, Ms Kirthi Pulakanti,
#          Cary Stelloh, Mr Josiah Murray, Dr Dandan Wang, Ms Lisa Latzko,
#          Dr Sebastian Vosberg, Philipp Greif, Professor Lucio Castilla,
#          John Pulikkan, Subramaniam Malarkannan, Dr Nataly Cruz-Rodriguez
#
# Date:    04/30/2026
# Script:  01 of 03 — QC, SingleR Annotation, CCA Integration, UMAP Figures
# Project: Inv16 Leukemia scRNA-seq -- Fli1 Expression in HSC Compartment
#
# Description:
#   - Loads 10x Genomics data for 4 samples (HET1, HET2, WT1, WT2)
#   - QC filtering by nFeature_RNA and mitochondrial read percentage
#   - Cell type annotation with SingleR using Haemopedia bulk RNA-seq reference
#   - Subsets to STHSC and MPP cells
#   - CCA integration across 4 samples
#   - Generates UMAP figures (Fig 4a, Fig 4b, Supp Fig 6a/b)
#   - Saves integrated Seurat object for use in Script 02
#
# Input:
#   - filtered_feature_bc_matrix_Inv16_981/ to 984/  (10x output directories)
#   - Haemopedia-Mouse-RNASeq_cpm.txt
#
# Output:
#   - integratedOBJECT.rds          <-- loaded by 02_DESeq2_Fli1_Analysis.R
#   - Step1toIntegratedOBJ.RData
#   - Fig4a-1.pdf, Fig4a-2.pdf
#   - Fig4b-1.pdf, Fig4b-2.pdf
#   - SuppFig6a.pdf, SuppFig6b.pdf
#
# Requirements:
#   R >= 4.3, Seurat >= 5.0, SingleR, SingleCellExperiment, biomaRt,
#   ggplot2, dplyr, gridExtra
################################################################################


# -----------------------------------------------------------------------------
# 0. Libraries & Working Directory
# -----------------------------------------------------------------------------

library(Seurat)
library(gridExtra)
library(dplyr)
library(SingleR)
library(SingleCellExperiment)
library(ggplot2)
library(biomaRt)

setwd("~/Desktop/Integrate_HET and WT only INV16SCRNASEQ/")


# -----------------------------------------------------------------------------
# 1. Load Raw 10x Data
# -----------------------------------------------------------------------------

HET1 <- Read10X(data.dir = "filtered_feature_bc_matrix_Inv16_982/")
HET2 <- Read10X(data.dir = "filtered_feature_bc_matrix_Inv16_981/")
WT1  <- Read10X(data.dir = "filtered_feature_bc_matrix_Inv16_984/")
WT2  <- Read10X(data.dir = "filtered_feature_bc_matrix_Inv16_983/")


# -----------------------------------------------------------------------------
# 2. Create Seurat Objects
# -----------------------------------------------------------------------------

HET1 <- CreateSeuratObject(counts = HET1, project = "Inv16SHet1", min.cells = 3, min.features = 200)
HET2 <- CreateSeuratObject(counts = HET2, project = "Inv16SHet2", min.cells = 3, min.features = 200)
WT1  <- CreateSeuratObject(counts = WT1,  project = "Inv16SWt1",  min.cells = 3, min.features = 200)
WT2  <- CreateSeuratObject(counts = WT2,  project = "Inv16SWt2",  min.cells = 3, min.features = 200)


# -----------------------------------------------------------------------------
# 3. QC: Mitochondrial Content & Cell Filtering
# -----------------------------------------------------------------------------

HET1[["percent.mt"]] <- PercentageFeatureSet(HET1, pattern = "^mt-")
HET2[["percent.mt"]] <- PercentageFeatureSet(HET2, pattern = "^mt-")
WT1[["percent.mt"]]  <- PercentageFeatureSet(WT1,  pattern = "^mt-")
WT2[["percent.mt"]]  <- PercentageFeatureSet(WT2,  pattern = "^mt-")

# HET: more permissive thresholds (leukemic cells have altered metabolism)
# WT:  stricter thresholds
HET1 <- subset(HET1, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 12)
HET2 <- subset(HET2, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 12)
WT1  <- subset(WT1,  subset = nFeature_RNA > 500 & nFeature_RNA < 6000 & percent.mt < 4)
WT2  <- subset(WT2,  subset = nFeature_RNA > 500 & nFeature_RNA < 6000 & percent.mt < 4)


# -----------------------------------------------------------------------------
# 4. Add Metadata: Replicate & Group Labels
# -----------------------------------------------------------------------------

sample_list <- list(HET1, HET2, WT1, WT2)
names(sample_list) <- c("HET1", "HET2", "WT1", "WT2")

sample_list[["HET1"]]@meta.data$replicate <- "HET1"
sample_list[["HET2"]]@meta.data$replicate <- "HET2"
sample_list[["WT1"]]@meta.data$replicate  <- "WT1"
sample_list[["WT2"]]@meta.data$replicate  <- "WT2"

sample_list[["HET1"]]@meta.data$group[sample_list[["HET1"]]@meta.data$orig.ident == "Inv16SHet1"] <- "HET"
sample_list[["HET2"]]@meta.data$group[sample_list[["HET2"]]@meta.data$orig.ident == "Inv16SHet2"] <- "HET"
sample_list[["WT1"]]@meta.data$group[sample_list[["WT1"]]@meta.data$orig.ident   == "Inv16SWt1"]  <- "WT"
sample_list[["WT2"]]@meta.data$group[sample_list[["WT2"]]@meta.data$orig.ident   == "Inv16SWt2"]  <- "WT"


# -----------------------------------------------------------------------------
# 5. Per-Sample Preprocessing (for SingleR Annotation)
# -----------------------------------------------------------------------------

sample_list <- lapply(sample_list, NormalizeData)
sample_list <- lapply(sample_list, FindVariableFeatures)
sample_list <- lapply(sample_list, ScaleData)
sample_list <- lapply(sample_list, function(x) FindNeighbors(x, dims = 1:15))
sample_list <- lapply(sample_list, function(x) FindClusters(x, resolution = 0.3))
sample_list <- lapply(sample_list, function(x) RunUMAP(x, dims = 1:15))


# -----------------------------------------------------------------------------
# 6. Build Haemopedia Reference for SingleR
# -----------------------------------------------------------------------------

raw_hemo <- read.table(
  "~/Desktop/Integrate_HET and WT only INV16SCRNASEQ/Haemopedia-Mouse-RNASeq_cpm.txt",
  sep = ",", header = TRUE
)

# Map Ensembl IDs to MGI gene symbols
mart     <- useMart(biomart = "ENSEMBL_MART_ENSEMBL", dataset = "mmusculus_gene_ensembl")
gene_IDs <- getBM(
  filters    = "ensembl_gene_id",
  attributes = c("ensembl_gene_id", "mgi_symbol"),
  values     = raw_hemo$geneId,
  mart       = mart
)

cpm_table <- left_join(raw_hemo, gene_IDs, by = c("geneId" = "ensembl_gene_id"))

# Drop non-expression columns; column 130 = mgi_symbol in this dataset
cpm <- cpm_table[, c(-1, -2, -3)]
ref <- cpm[, 130, drop = FALSE]

# Average CPM per cell type (column indices = Haemopedia replicate columns)
ref$NK_avg             <- rowMeans(cpm[, c(66, 67)],                                                                   na.rm = FALSE)
ref$Bcell_avg          <- rowMeans(cpm[, c(101:113, 29, 30)],                                                          na.rm = FALSE)
ref$Dendtriticcell_avg <- rowMeans(cpm[, c(76:79)],                                                                    na.rm = FALSE)
ref$Erythrocyte_avg    <- rowMeans(cpm[, c(4:7, 43:45, 57, 49, 52, 53, 55, 56, 33, 34)],                              na.rm = FALSE)
ref$RPP_avg            <- rowMeans(cpm[, c(27, 50, 35, 36, 22, 23, 114:129, 80, 84, 88, 96, 100)],                    na.rm = FALSE)
ref$Mastcells_avg      <- rowMeans(cpm[, c(24, 28)],                                                                   na.rm = FALSE)
ref$Neutrophil_avg     <- rowMeans(cpm[, c(71, 72, 51, 46, 9, 10)],                                                    na.rm = FALSE)
ref$Tcells_avg         <- rowMeans(cpm[, c(63, 64, 69, 70, 12:15, 61, 62, 73, 65, 68, 75, 74, 60)],                   na.rm = FALSE)
ref$Macrophage_avg     <- rowMeans(cpm[, c(31, 32, 25, 26, 16, 17, 37, 38, 93:95)],                                   na.rm = FALSE)
ref$Eosinophil_avg     <- rowMeans(cpm[, c(20, 21, 11, 47, 48, 82, 83, 86, 98, 99, 81, 85, 87, 89, 90, 97, 91, 92)], na.rm = FALSE)
ref$Basophil_avg       <- rowMeans(cpm[, c(58, 59, 54, 19, 3)],                                                        na.rm = FALSE)
ref$MPP_avg            <- rowMeans(cpm[, c(39, 40)],                                                                   na.rm = FALSE)
ref$STHSC_avg          <- rowMeans(cpm[, c(41, 42)],                                                                   na.rm = FALSE)
ref$LSK_avg            <- rowMeans(cpm[, c(8, 18)],                                                                    na.rm = FALSE)
ref$Megakaryocyte_avg  <- rowMeans(cpm[, c(1, 2)],                                                                     na.rm = FALSE)

# Remove duplicate gene symbols and log-transform
ref           <- ref[!duplicated(ref$mgi_symbol), ]
rownames(ref) <- make.names(ref$mgi_symbol, unique = TRUE)
ref           <- ref[, -1]       # drop symbol column now it is in rownames
log_ref       <- log(ref + 1)


# -----------------------------------------------------------------------------
# 7. Cell Type Annotation with SingleR (Haemopedia Reference)
# -----------------------------------------------------------------------------

cell_labels <- c("NK", "Bcell", "Dentritic", "Erythrocyte", "RPP", "Mastcell",
                 "Neutrophil", "Tcell", "Macrophage", "Eosinophil", "Basophil",
                 "MPP", "STHSC", "LSK", "Megakaryocyte")

list_sce  <- lapply(sample_list, as.SingleCellExperiment)
list_pred <- lapply(list_sce, function(x) {
  SingleR(x,
          ref             = as.matrix(log_ref),
          assay.type.test = "logcounts",
          labels          = cell_labels)
})

# Transfer predicted labels to Seurat metadata
for (sample in names(sample_list)) {
  sample_list[[sample]]@meta.data$predicted <- list_pred[[sample]]$pruned.labels
}

# QC: count unassigned cells per sample
sapply(sample_list, function(x) sum(is.na(x$predicted)))

# QC plots per sample
lapply(sample_list, function(x) {
  grid.arrange(
    UMAPPlot(x, label.size = 4, repel = TRUE, label = TRUE),
    UMAPPlot(x, group.by = "predicted"),
    FeaturePlot(x, features = "percent.mt")   & theme(plot.title = element_text(size = 10)),
    VlnPlot(x,   features = "percent.mt")     & theme(plot.title = element_text(size = 10)),
    FeaturePlot(x, features = "nFeature_RNA") & theme(plot.title = element_text(size = 10)),
    VlnPlot(x,   features = "nFeature_RNA")   & theme(plot.title = element_text(size = 10)),
    nrow = 3
  )
})


# -----------------------------------------------------------------------------
# 8. Re-cluster Each Sample Before Integration
# -----------------------------------------------------------------------------

sample_list <- lapply(sample_list, NormalizeData)
sample_list <- lapply(sample_list, FindVariableFeatures)
sample_list <- lapply(sample_list, ScaleData)
sample_list <- lapply(sample_list, RunPCA)
lapply(sample_list, ElbowPlot)   # inspect; dims = 1:15 used below

sample_list <- lapply(sample_list, function(x) FindNeighbors(x, dims = 1:15))
sample_list <- lapply(sample_list, function(x) FindClusters(x, resolution = 0.2))
sample_list <- lapply(sample_list, function(x) RunUMAP(x, dims = 1:15))


# -----------------------------------------------------------------------------
# 9. Subset to STHSC and MPP Cells Only
# -----------------------------------------------------------------------------

Idents(sample_list[["HET1"]]) <- "predicted"
Idents(sample_list[["HET2"]]) <- "predicted"
Idents(sample_list[["WT1"]])  <- "predicted"
Idents(sample_list[["WT2"]])  <- "predicted"

list_filtered <- lapply(sample_list, function(x) subset(x, idents = c("STHSC", "MPP")))


# -----------------------------------------------------------------------------
# 10. CCA Integration (STHSC + MPP Only)
# -----------------------------------------------------------------------------

list_filtered <- lapply(list_filtered, NormalizeData)
list_filtered <- lapply(list_filtered, FindVariableFeatures)
list_filtered <- lapply(list_filtered, ScaleData)
list_filtered <- lapply(list_filtered, RunPCA)
lapply(list_filtered, ElbowPlot)

list_filtered <- lapply(list_filtered, function(x) FindNeighbors(x, dims = 1:15))
list_filtered <- lapply(list_filtered, function(x) FindClusters(x, resolution = 0.2))
list_filtered <- lapply(list_filtered, function(x) RunUMAP(x, dims = 1:15))

features <- SelectIntegrationFeatures(object.list = list_filtered)
anchors  <- FindIntegrationAnchors(
  object.list          = list_filtered,
  anchor.features      = features,
  reduction            = "cca",
  normalization.method = "LogNormalize"
)
integrated.obj <- IntegrateData(anchorset = anchors)

# Post-integration: Scale -> PCA -> UMAP -> Clustering
integrated.obj <- ScaleData(integrated.obj,       verbose = FALSE)
integrated.obj <- RunPCA(integrated.obj, npcs = 15, verbose = FALSE)
ElbowPlot(integrated.obj)

integrated.obj <- RunUMAP(integrated.obj,       reduction = "pca", dims = 1:12)
integrated.obj <- FindNeighbors(integrated.obj, reduction = "pca", dims = 1:12)
integrated.obj <- FindClusters(integrated.obj,  resolution = 0.2)

# Cell type composition check
table(integrated.obj@meta.data$predicted, integrated.obj@meta.data$group)

# Save integrated object — loaded by 02_DESeq2_Fli1_Analysis.R
saveRDS(integrated.obj, file = "integratedOBJECT.rds")
save.image(file = "Step1toIntegratedOBJ.RData")


# -----------------------------------------------------------------------------
# 11. UMAP Figures (Figure 4a, Figure 4b, Supp Fig 6a/b)
# -----------------------------------------------------------------------------

integrated.obj@meta.data$group <- factor(integrated.obj@meta.data$group, levels = c("WT", "HET"))
Idents(integrated.obj) <- "seurat_clusters"

# Fig 4a-1: UMAP colored by genotype (no cluster labels)
pdf("~/Desktop/Fig4a-1.pdf", height = 5, width = 6)
p <- UMAPPlot(integrated.obj, group.by = "group", label = FALSE)
p
dev.off()

# Fig 4a-2: same UMAP with cluster labels overlaid
pdf("~/Desktop/Fig4a-2.pdf", height = 5, width = 6)
p$data$seurat_clusters <- integrated.obj$seurat_clusters
LabelClusters(plot = p, id = "seurat_clusters", size = 4, repel = TRUE)
dev.off()

# Fig 4b-1: UMAP colored by predicted cell type
pdf("~/Desktop/Fig4b-1.pdf", height = 5, width = 6)
UMAPPlot(integrated.obj, group.by = "predicted", label = FALSE)
dev.off()

# Fig 4b-2: same UMAP with cluster labels overlaid
pdf("~/Desktop/Fig4b-2.pdf", height = 5, width = 6)
q <- UMAPPlot(integrated.obj, group.by = "predicted", label = FALSE)
q$data$seurat_clusters <- integrated.obj$seurat_clusters
LabelClusters(plot = q, id = "seurat_clusters", size = 4, repel = TRUE)
dev.off()

# Supp Fig 6a: UMAP with cluster numbers
pdf("~/Desktop/Integrate_HET and WT only INV16SCRNASEQ/SuppFig6a.pdf", height = 5, width = 6)
UMAPPlot(integrated.obj, label = TRUE)
dev.off()

# Supp Fig 6b: Fli1 feature plot
pdf("~/Desktop/Integrate_HET and WT only INV16SCRNASEQ/SuppFig6b.pdf", height = 5, width = 6)
FeaturePlot(integrated.obj, features = "Fli1")
dev.off()

cat("\nScript 01 complete. integratedOBJECT.rds saved.\n")
cat("Next: run 02_DESeq2_Fli1_Analysis.R\n")
