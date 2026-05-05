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
# Script:  02 of 03 — DESeq2 Differential Expression, Fli1 Figures, SCENIC Export
# Project: Inv16 Leukemia scRNA-seq -- Fli1 Expression in HSC Compartment
#
# Description:
#   - DESeq2 HET vs WT per cluster (9 clusters)
#   - DESeq2 HET vs WT per cell type (MPP and STHSC separately)
#   - DESeq2 on merged significant clusters (0, 1, 3, 6)
#   - Fli1 VlnPlots per cluster and cell type (Fig 4c, Fig 4d)
#   - Fli1 log2FC barplot per cluster with significance labels
#   - Exports expression matrix for pySCENIC (significant clusters 0,1,3,6)
#
# Input:
#   - integratedOBJECT.rds  (output of 01_Seurat_QC_Integration_Annotation.R)
#
# Output:
#   - Findmarkers_AllClusters_HetvsWT_DESeq2.xlsx
#   - Findmarkers_MPP_STHSC_HetvsWT_DESeq2.xlsx
#   - DESeq2OUT_SIGMergedClusters_HETvsWT.csv
#   - Fig4c_Fli1_vln_sigClusters.pdf
#   - Fig4c_Fli1_vln_nonsigClusters.pdf
#   - Fig4c_Fli1_BarChart.pdf
#   - Figure4d_Fli1_VlnPlot_byCelltype.pdf
#   - int/exprMat_subset_filtered.Rds  <-- loaded by 03_SCENIC_PostProcessing.R
#   - int/cellInfo_subset.Rds
#
# Requirements:
#   R >= 4.3, Seurat >= 5.0, ggplot2, dplyr, gridExtra, openxlsx
################################################################################


# -----------------------------------------------------------------------------
# 0. Libraries & Working Directory
# -----------------------------------------------------------------------------

library(Seurat)
library(gridExtra)
library(dplyr)
library(ggplot2)
library(openxlsx)

setwd("~/Desktop/Integrate_HET and WT only INV16SCRNASEQ/")

# Load integrated Seurat object from Script 01
integrated.obj <- readRDS("integratedOBJECT.rds")


# -----------------------------------------------------------------------------
# 12. DESeq2 Differential Expression: HET vs WT Per Cluster
# -----------------------------------------------------------------------------

integrated.obj@meta.data$cluster_group <- paste(
  integrated.obj@meta.data$seurat_clusters,
  integrated.obj@meta.data$group, sep = "_"
)
Idents(integrated.obj) <- "cluster_group"

# Seurat v5: join layers before FindMarkers
joined <- JoinLayers(integrated.obj, assay = "RNA")
joined@meta.data$cluster_group <- paste(joined@meta.data$seurat_clusters,
                                         joined@meta.data$group, sep = "_")
DefaultAssay(joined) <- "RNA"

clusters <- 0:8
for (cl in clusters) {
  cat("Running DESeq2 for cluster", cl, "\n")
  tryCatch({
    result <- FindMarkers(
      joined,
      ident.1  = paste0(cl, "_HET"),
      ident.2  = paste0(cl, "_WT"),
      verbose  = FALSE,
      test.use = "DESeq2"
    )
    assign(paste0("Findmarkers_Cluster", cl, "_HetvsWT_DESeq2"), result)
    cat("  -> Done:", nrow(result), "genes tested\n")
  }, error = function(e) {
    cat("  -> Error in cluster", cl, ":", conditionMessage(e), "\n")
  })
}

# Export to Excel (one sheet per cluster)
wb <- createWorkbook()
for (cl in 0:8) {
  obj_name <- paste0("Findmarkers_Cluster", cl, "_HetvsWT_DESeq2")
  if (exists(obj_name)) {
    addWorksheet(wb, sheetName = paste0("Cluster", cl))
    writeData(wb, sheet = paste0("Cluster", cl), x = get(obj_name), rowNames = TRUE)
  }
}
saveWorkbook(wb, "Findmarkers_AllClusters_HetvsWT_DESeq2.xlsx", overwrite = TRUE)


# -----------------------------------------------------------------------------
# 13. Fli1 Expression Analysis by Cluster (Figure 4c)
# -----------------------------------------------------------------------------

# Extract Fli1 across all RNA layers (Seurat v5 stores one layer per sample)
data_layers <- c("data.Inv16SHet1", "data.Inv16SHet2", "data.Inv16SWt1", "data.Inv16SWt2")

fli1_list <- lapply(data_layers, function(layer) {
  mat <- LayerData(integrated.obj, assay = "RNA", layer = layer)
  data.frame(expression = as.numeric(mat["Fli1", ]), cell = colnames(mat), row.names = NULL)
})
fli1_combined <- do.call(rbind, fli1_list)

fli1_vln <- data.frame(
  expression = fli1_combined$expression,
  cluster    = as.character(Idents(integrated.obj)[fli1_combined$cell]),
  group      = as.character(integrated.obj$group[fli1_combined$cell]),
  row.names  = fli1_combined$cell
)

# Pull Fli1 DESeq2 stats for each cluster from saved Excel
sheets       <- getSheetNames("Findmarkers_AllClusters_HetvsWT_DESeq2.xlsx")
fli1_results <- do.call(rbind, lapply(sheets, function(sheet) {
  df <- read.xlsx("Findmarkers_AllClusters_HetvsWT_DESeq2.xlsx", sheet = sheet, rowNames = TRUE)
  if ("Fli1" %in% rownames(df)) {
    data.frame(
      cluster    = sheet,
      avg_log2FC = df["Fli1", "avg_log2FC"],
      p_val      = df["Fli1", "p_val"],
      p_val_adj  = df["Fli1", "p_val_adj"],
      pct.1      = df["Fli1", "pct.1"],
      pct.2      = df["Fli1", "pct.2"]
    )
  }
}))

fli1_results$neglog10p <- -log10(fli1_results$p_val_adj + 1e-300)
fli1_results$cluster   <- factor(fli1_results$cluster, levels = sheets)
fli1_results$sig_label <- ifelse(fli1_results$p_val_adj < 0.05,
                                  formatC(fli1_results$p_val_adj, format = "e", digits = 2), "ns")

fli1_vln$group   <- factor(fli1_vln$group,   levels = c("WT", "HET"))
fli1_vln$cluster <- factor(fli1_vln$cluster, levels = as.character(0:8))

# Fig 4c: VlnPlot for significant clusters (0, 1, 3, 6)
integrated.obj@meta.data$group <- factor(integrated.obj@meta.data$group, levels = c("WT", "HET"))

pdf("~/Desktop/Fig4c_Fli1_vln_sigClusters.pdf", width = 12, height = 5)
VlnPlot(integrated.obj,
        features = "Fli1", split.by = "group", group.by = "seurat_clusters",
        layer = "data", assay = "RNA", pt.size = 0.1, idents = c("0", "1", "3", "6"))
dev.off()

# Fig 4c: VlnPlot for non-significant clusters (2, 4, 5, 7, 8)
pdf("~/Desktop/Fig4c_Fli1_vln_nonsigClusters.pdf", width = 12, height = 5)
VlnPlot(integrated.obj,
        features = "Fli1", split.by = "group", group.by = "seurat_clusters",
        layer = "data", assay = "RNA", pt.size = 0.1, idents = c("2", "4", "5", "7", "8"))
dev.off()

# Fig 4c barplot: Fli1 log2FC per cluster with significance and cell counts
cell_counts <- as.data.frame(table(fli1_vln$cluster, fli1_vln$group))
colnames(cell_counts) <- c("cluster", "group", "n")
cell_counts$cluster  <- paste0("Cluster", cell_counts$cluster)
wt_counts   <- cell_counts[cell_counts$group == "WT",  c("cluster", "n")]; colnames(wt_counts)[2]  <- "n_WT"
het_counts  <- cell_counts[cell_counts$group == "HET", c("cluster", "n")]; colnames(het_counts)[2] <- "n_HET"
total_counts <- merge(wt_counts, het_counts, by = "cluster")
total_counts$n_total <- total_counts$n_WT + total_counts$n_HET
fli1_results <- merge(fli1_results, total_counts, by = "cluster")

p_bar <- ggplot(fli1_results, aes(x = cluster, y = avg_log2FC)) +
  geom_col(aes(fill = neglog10p)) +
  geom_text(aes(label = sig_label,
                y = ifelse(avg_log2FC >= 0, avg_log2FC + 0.05, avg_log2FC - 0.05)),
            vjust = ifelse(fli1_results$avg_log2FC >= 0, 0, 1), size = 2.8,
            color = ifelse(fli1_results$p_val_adj < 0.05, "firebrick3", "gray50")) +
  geom_text(aes(label = paste0("n=", n_total), y = -0.08), size = 2.5, color = "gray40") +
  scale_fill_gradient(low = "lightblue", high = "firebrick3", name = "-log10(adj p)") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  theme_classic() +
  theme(axis.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = "Cluster", y = "avg log2FC (HET vs WT)", title = "Fli1 per Cluster (DESeq2)")

tbl_data <- data.frame(
  Cluster = fli1_results$cluster,
  log2FC  = round(fli1_results$avg_log2FC, 3),
  AdjP    = formatC(fli1_results$p_val_adj, format = "e", digits = 2),
  nWT     = fli1_results$n_WT,
  nHET    = fli1_results$n_HET,
  nTotal  = fli1_results$n_total
)
tbl <- tableGrob(tbl_data, rows = NULL, theme = ttheme_minimal(base_size = 9))

pdf("~/Desktop/Fig4c_Fli1_BarChart.pdf", height = 5, width = 16)
grid.arrange(p_bar, tbl, ncol = 2, widths = c(2, 1))
dev.off()


# -----------------------------------------------------------------------------
# 14. DESeq2 by Cell Type: MPP and STHSC Separately (Figure 4d)
# -----------------------------------------------------------------------------

integrated.obj$celltype_group <- paste0(integrated.obj$predicted, "_", integrated.obj$group)
Idents(integrated.obj) <- "celltype_group"
DefaultAssay(integrated.obj) <- "RNA"
integrated.obj <- JoinLayers(integrated.obj)

Findmarkers_MPP_HetvsWT_DESeq2 <- FindMarkers(
  integrated.obj, ident.1 = "MPP_HET", ident.2 = "MPP_WT",
  verbose = FALSE, test.use = "DESeq2"
)
Findmarkers_STHSC_HetvsWT_DESeq2 <- FindMarkers(
  integrated.obj, ident.1 = "STHSC_HET", ident.2 = "STHSC_WT",
  verbose = FALSE, test.use = "DESeq2"
)

wb2 <- createWorkbook()
addWorksheet(wb2, "MPP_HETvsWT");   writeData(wb2, "MPP_HETvsWT",   Findmarkers_MPP_HetvsWT_DESeq2,   rowNames = TRUE)
addWorksheet(wb2, "STHSC_HETvsWT"); writeData(wb2, "STHSC_HETvsWT", Findmarkers_STHSC_HetvsWT_DESeq2, rowNames = TRUE)
saveWorkbook(wb2, "Findmarkers_MPP_STHSC_HetvsWT_DESeq2.xlsx", overwrite = TRUE)

# Fig 4d: VlnPlot by cell type
pdf("~/Desktop/Figure4d_Fli1_VlnPlot_byCelltype.pdf", height = 5, width = 12)
VlnPlot(integrated.obj,
        features = "Fli1", split.by = "group", group.by = "predicted",
        layer = "data", assay = "RNA", pt.size = 0.1) +
  scale_fill_manual(values = c("WT" = "#F8766D", "HET" = "#00BFC4")) +
  theme_classic() +
  theme(axis.title = element_text(face = "bold"),
        legend.title = element_blank(),
        axis.text.x  = element_text(angle = 45, hjust = 1)) +
  xlab("Cell type") + ylab("Fli1 expression (log normalized)") +
  labs(title = "Fli1 Expression by Cell Type and Genotype")
dev.off()


# -----------------------------------------------------------------------------
# 15. DESeq2 on Merged Significant Clusters (0, 1, 3, 6)
# -----------------------------------------------------------------------------

Idents(integrated.obj) <- "seurat_clusters"
sig.obj <- subset(integrated.obj, idents = c(0, 1, 3, 6))
DefaultAssay(sig.obj) <- "RNA"
sig.obj.joined <- JoinLayers(sig.obj)
Idents(sig.obj.joined) <- "group"

DESeq2_SIGMergedClusters_HETvsWT <- FindMarkers(
  sig.obj.joined, ident.1 = "HET", ident.2 = "WT",
  verbose = TRUE, test.use = "DESeq2"
)

write.table(DESeq2_SIGMergedClusters_HETvsWT,
            "DESeq2OUT_SIGMergedClusters_HETvsWT.csv", sep = ",")

cat("Total genes tested:      ", nrow(DESeq2_SIGMergedClusters_HETvsWT), "\n")
cat("Significant (padj<0.05): ", sum(DESeq2_SIGMergedClusters_HETvsWT$p_val_adj < 0.05, na.rm = TRUE), "\n")
cat("Upregulated in HET:      ", sum(DESeq2_SIGMergedClusters_HETvsWT$p_val_adj < 0.05 &
                                        DESeq2_SIGMergedClusters_HETvsWT$avg_log2FC > 0, na.rm = TRUE), "\n")
cat("Downregulated in HET:    ", sum(DESeq2_SIGMergedClusters_HETvsWT$p_val_adj < 0.05 &
                                        DESeq2_SIGMergedClusters_HETvsWT$avg_log2FC < 0, na.rm = TRUE), "\n")


# -----------------------------------------------------------------------------
# 16. SCENIC Input Preparation (Significant Clusters 0, 1, 3, 6)
#     Note: pySCENIC itself is run externally — see bash/01_pySCENIC_pipeline.sh
# -----------------------------------------------------------------------------

scenic_subset <- subset(integrated.obj, subset = seurat_clusters %in% c("0", "1", "3", "6"))
scenic_subset <- JoinLayers(scenic_subset)
DefaultAssay(scenic_subset) <- "RNA"

exprMat <- as.matrix(LayerData(scenic_subset, assay = "RNA", layer = "data"))

# Filter: keep genes expressed in >= 1% of cells (standard pySCENIC recommendation)
minCells         <- 0.01 * ncol(exprMat)
genesKept        <- rowSums(exprMat > 0) >= minCells
exprMat_filtered <- exprMat[genesKept, ]
cat("Genes retained for SCENIC:", nrow(exprMat_filtered), "\n")

dir.create("int", showWarnings = FALSE)
saveRDS(exprMat_filtered, "int/exprMat_subset_filtered.Rds")

cellInfo <- data.frame(
  group     = scenic_subset$group,
  cluster   = as.character(scenic_subset$seurat_clusters),
  row.names = colnames(scenic_subset)
)
saveRDS(cellInfo, "int/cellInfo_subset.Rds")

# Build .loom file for pySCENIC input
# install.packages("devtools")
# devtools::install_github("aertslab/SCopeLoomR")
library(SCopeLoomR)
dir.create("pyscenic", showWarnings = FALSE)
build_loom("pyscenic/exprMat_subset_filtered.loom", dgem = exprMat_filtered)
cat("Loom file saved: pyscenic/exprMat_subset_filtered.loom\n")

cat("\nScript 02 complete.\n")
cat("Next steps:\n")
cat("  1. Run bash/01_pySCENIC_pipeline.sh to generate pyscenic/auc_matrix.csv\n")
cat("  2. Then run R/03_SCENIC_PostProcessing_Figures.R\n")
