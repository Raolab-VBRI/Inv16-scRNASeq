################################################################################
# Title:   SCENIC Post-Processing & Figure 5 — Regulon Activity Analysis
# Author:  [Your Name]
# Date:    2024
# Project: Inv16 Leukemia scRNA-seq
#
# Description:
#   This script loads the AUC matrix output from pySCENIC and performs
#   downstream analysis in R:
#     - Fli1(+) regulon activity comparison between HET and WT
#     - Heatmaps of selected regulons (Fig 5a)
#     - Fli1 expression vs regulon activity scatter plot (Fig 5d)
#
# Prerequisites:
#   - integratedOBJECT.rds (from 01_Seurat_QC_Integration_Annotation.R)
#   - pyscenic/auc_matrix.csv (from 01_pySCENIC_pipeline.sh)
#
# Output:
#   - FinalFig5a_Heatmap_RegulonsOfInterest_byGenotype_Zscore.pdf
#   - Fig5a_Heatmap_AvgAUC_4regulons_HETvsWT.pdf
#   - Fig5a_Heatmap_AvgZscore_4regulons_HETvsWT.pdf
#   - Figure5_Heatmap_Regulons_byGenotype.pdf   (all 316 regulons)
#   - Fli1_Expression_boxplot_byGenotype.pdf     (Fig 5c)
#   - Fli1_Scatter_Q3_byGenotype_annotated.pdf   (Fig 5d)
################################################################################


# -----------------------------------------------------------------------------
# 0. Libraries
# -----------------------------------------------------------------------------

library(Seurat)
library(ggplot2)
library(pheatmap)
library(ggpubr)    # for stat_compare_means()


# -----------------------------------------------------------------------------
# 1. Load Integrated Seurat Object and AUC Matrix
# -----------------------------------------------------------------------------

setwd("~/Desktop/Integrate_HET and WT only INV16SCRNASEQ/")

# Load integrated Seurat object from Step 1
integrated.obj <- readRDS("integratedOBJECT.rds")

# Load AUC matrix output by pySCENIC (cells x regulons)
# check.names=FALSE preserves regulon names like "Fli1(+)"
auc_raw    <- read.csv("pyscenic/auc_matrix.csv", row.names = 1, check.names = FALSE)
auc_matrix <- t(auc_raw)   # transpose to regulons x cells

cat("AUC matrix dimensions (regulons x cells):", dim(auc_matrix), "\n")
cat("Fli1 regulon name:", grep("Fli1", rownames(auc_matrix), value = TRUE), "\n")


# -----------------------------------------------------------------------------
# 2. Align Genotype Labels to AUC Matrix Cells
# -----------------------------------------------------------------------------

genotype        <- integrated.obj$group[match(colnames(auc_matrix), colnames(integrated.obj))]
genotype_order  <- order(genotype)
auc_sorted      <- auc_matrix[, genotype_order]
genotype_sorted <- genotype[genotype_order]

table(genotype_sorted)

# Annotation data frame for heatmaps
col_annot <- data.frame(
  Genotype  = genotype_sorted,
  row.names = colnames(auc_sorted)
)

# Color palette: consistent with Seurat default colors used in Figures 4a–4d
ann_colors <- list(
  Genotype = c("WT" = "#F8766D", "HET" = "#00BFC4")
)


# -----------------------------------------------------------------------------
# 3. Filter to Activating Regulons Only
# -----------------------------------------------------------------------------

auc_activating <- auc_sorted[grep("\\(\\+\\)", rownames(auc_sorted)), ]
cat("Activating regulons:", nrow(auc_activating), "\n")   # 316


# -----------------------------------------------------------------------------
# 4. Figure 5 — Heatmap: All 316 Activating Regulons by Genotype
# -----------------------------------------------------------------------------

pdf("Figure5_Heatmap_AllRegulons_byGenotype.pdf", height = 8, width = 5)
pheatmap(auc_activating,
         annotation_col    = col_annot,
         annotation_colors = ann_colors,
         show_colnames     = FALSE,
         scale             = "none",
         cluster_rows      = TRUE,
         cluster_cols      = FALSE,
         clustering_method = "ward.D2",
         color             = colorRampPalette(c("#0000FF", "white", "#FF0000"))(100),
         fontsize_row      = 8,
         main              = "Regulon Activity by Genotype")
dev.off()


# -----------------------------------------------------------------------------
# 5. Select Top 10% Regulons by Mean AUC + Add Fli1(+)
# -----------------------------------------------------------------------------

# AUC values from pySCENIC are lower than SCENIC in R (typical for large datasets)
# Use the top 10% by mean AUC as the activity threshold
mean_auc  <- rowMeans(auc_activating)
threshold <- quantile(mean_auc, 0.90)
cat("Top 10% AUC threshold:", round(threshold, 4), "\n")

auc_top <- auc_activating[mean_auc >= threshold, ]
cat("Regulons above threshold:", nrow(auc_top), "\n")   # 32

# Fli1(+) falls just below top 10% (mean = 0.0197); add manually
auc_top_withFli1 <- rbind(auc_top, auc_activating["Fli1(+)", , drop = FALSE])
cat("Regulons in final set:", nrow(auc_top_withFli1), "\n")   # 33


# -----------------------------------------------------------------------------
# 6. Figure 5a — Heatmap: 4 ETS/AP-1 Regulons of Interest
# -----------------------------------------------------------------------------
# Regulons examined: Fli1, Fos, Spi1 (PU.1), Elf4 — all ETS or AP-1 TFs
# relevant to hematopoietic stem cell identity and Inv16 biology

targets <- c("Fli1(+)", "Fos(+)", "Spi1(+)", "Elf4(+)")

# Confirm all targets are in the AUC matrix
cat("Matched regulons:", targets[targets %in% rownames(auc_matrix)], "\n")

auc_interest <- auc_matrix[targets, ]

# Reorder: WT cells first, then HET cells
col_order            <- order(col_annot$Genotype == "HET")
auc_interest_ordered <- auc_interest[, col_order]
col_annot_ordered    <- col_annot[col_order, , drop = FALSE]

# -- 6a: Raw AUC heatmap --
pdf("Fig5a_Heatmap_4regulons_rawAUC.pdf", height = 4, width = 6)
pheatmap(auc_interest_ordered,
         annotation_col    = col_annot_ordered,
         annotation_colors = ann_colors,
         show_colnames     = FALSE,
         scale             = "none",
         cluster_rows      = TRUE,
         cluster_cols      = FALSE,
         clustering_method = "ward.D2",
         color             = colorRampPalette(c("#0000FF", "white", "#FF0000"))(100),
         breaks            = seq(0, 0.14, length.out = 101),
         fontsize_row      = 10,
         main              = "Regulon Activity by Genotype (Raw AUC)",
         legend_breaks     = c(0, 0.07, 0.14),
         legend_labels     = c("0", "0.07", "0.14\nAUC Score"))
dev.off()

# -- 6b: Z-score scaled heatmap --
# Row-scale (per regulon), cap at ±2 to reduce outlier influence
auc_interest_scaled <- t(scale(t(auc_interest_ordered)))
auc_interest_scaled[auc_interest_scaled >  2] <-  2
auc_interest_scaled[auc_interest_scaled < -2] <- -2
rownames(auc_interest_scaled) <- gsub("\\(\\+\\)", "", rownames(auc_interest_scaled))

pdf("FinalFig5a_Heatmap_4regulons_Zscore.pdf", height = 3, width = 5)
pheatmap(auc_interest_scaled,
         annotation_col    = col_annot_ordered,
         annotation_colors = ann_colors,
         show_colnames     = FALSE,
         scale             = "none",
         cluster_rows      = TRUE,
         cluster_cols      = FALSE,
         clustering_method = "ward.D2",
         color             = colorRampPalette(c("#0000FF", "white", "#FF0000"))(100),
         breaks            = seq(-2, 2, length.out = 101),
         fontsize_row      = 10,
         main              = "Regulon Activity by Genotype",
         legend_breaks     = c(-2, 0, 2),
         legend_labels     = c("-2", "0", "2"),
         legend            = TRUE)
dev.off()

# -- 6c: Average AUC per genotype (summary heatmap) --
avg_auc <- data.frame(
  WT  = rowMeans(auc_interest[, col_annot$Genotype == "WT"]),
  HET = rowMeans(auc_interest[, col_annot$Genotype == "HET"])
)
print(avg_auc)

pdf("Fig5a_Heatmap_AvgAUC_4regulons.pdf", height = 4, width = 5)
pheatmap(as.matrix(avg_auc),
         show_colnames     = TRUE,
         show_rownames     = TRUE,
         scale             = "none",
         cluster_rows      = TRUE,
         cluster_cols      = FALSE,
         clustering_method = "ward.D2",
         color             = colorRampPalette(c("#0000FF", "white", "#FF0000"))(100),
         breaks            = seq(0, 0.14, length.out = 101),
         fontsize_row      = 10,
         fontsize_col      = 10,
         main              = "Average Regulon Activity (Raw AUC)",
         legend_breaks     = c(0, 0.07, 0.14),
         legend_labels     = c("0", "0.07", "0.14\nAUC Score"))
dev.off()

# -- 6d: Average Z-score per genotype --
avg_auc_scaled <- data.frame(
  WT  = rowMeans(auc_interest_scaled[, col_annot_ordered$Genotype == "WT"]),
  HET = rowMeans(auc_interest_scaled[, col_annot_ordered$Genotype == "HET"])
)
print(avg_auc_scaled)

pdf("Fig5a_Heatmap_AvgZscore_4regulons.pdf", height = 4, width = 5)
pheatmap(as.matrix(avg_auc_scaled),
         show_colnames     = TRUE,
         show_rownames     = TRUE,
         scale             = "none",
         cluster_rows      = TRUE,
         cluster_cols      = FALSE,
         clustering_method = "ward.D2",
         color             = colorRampPalette(c("#0000FF", "white", "#FF0000"))(100),
         breaks            = seq(-2, 2, length.out = 101),
         fontsize_row      = 10,
         fontsize_col      = 10,
         main              = "Average Regulon Activity (Z-score)",
         legend_breaks     = c(-2, 0, 2),
         legend_labels     = c("-2", "0", "2\nZ-score"))
dev.off()


# -----------------------------------------------------------------------------
# 7. Fli1(+) Regulon Activity: HET vs WT Summary
# -----------------------------------------------------------------------------

fli1_auc <- auc_sorted["Fli1(+)", ]

cat("--- Fli1(+) AUC Summary ---\n")
cat("WT:\n");  print(summary(fli1_auc[genotype_sorted == "WT"]))
cat("HET:\n"); print(summary(fli1_auc[genotype_sorted == "HET"]))

# Wilcoxon test on Z-score
fli1_zscore_wt  <- auc_interest_scaled["Fli1", col_annot_ordered$Genotype == "WT"]
fli1_zscore_het <- auc_interest_scaled["Fli1", col_annot_ordered$Genotype == "HET"]
wt  <- wilcox.test(fli1_zscore_wt, fli1_zscore_het)
cat("\nFli1(+) Z-score Wilcoxon test p-value:", wt$p.value, "\n")
cat("WT mean Z-score:",  mean(fli1_zscore_wt),  "\n")
cat("HET mean Z-score:", mean(fli1_zscore_het), "\n")


# -----------------------------------------------------------------------------
# 8. Figure 5c — Fli1 Expression Boxplot: HET vs WT
# -----------------------------------------------------------------------------

# Extract Fli1 expression from each RNA layer (Seurat v5 multi-layer)
data_layers <- c("data.Inv16SHet1", "data.Inv16SHet2", "data.Inv16SWt1", "data.Inv16SWt2")

fli1_expr_list <- lapply(data_layers, function(layer) {
  mat <- LayerData(integrated.obj, assay = "RNA", layer = layer)
  data.frame(
    expression = as.numeric(mat["Fli1", ]),
    cell       = colnames(mat),
    row.names  = NULL
  )
})

fli1_combined <- do.call(rbind, fli1_expr_list)

fli1_df_all <- data.frame(
  expression = fli1_combined$expression,
  genotype   = as.character(integrated.obj$group[fli1_combined$cell]),
  row.names  = fli1_combined$cell
)

fli1_df_all$genotype <- factor(fli1_df_all$genotype, levels = c("WT", "HET"))

# Wilcoxon test
wt_expr <- wilcox.test(expression ~ genotype, data = fli1_df_all)
cat("Fli1 expression Wilcoxon p-value:", wt_expr$p.value, "\n")

pdf("Fig5c_Fli1_Expression_Boxplot_byGenotype.pdf", height = 5, width = 4)
ggplot(fli1_df_all, aes(x = genotype, y = expression, fill = genotype)) +
  geom_boxplot(outlier.size = 0.5) +
  stat_compare_means(method       = "wilcox.test",
                     label        = "p.format",
                     comparisons  = list(c("WT", "HET"))) +
  scale_fill_manual(values = c("WT" = "#F8766D", "HET" = "#00BFC4")) +
  theme_bw() +
  theme(legend.position = "none",
        axis.title      = element_text(face = "bold")) +
  labs(x = "Genotype",
       y = "Fli1 expression (log normalized)",
       title = "Fli1 Expression by Genotype")
dev.off()


# -----------------------------------------------------------------------------
# 9. Figure 5d — Fli1 Expression vs Regulon Activity Scatter Plot
#    (Top-quartile cells only, colored by genotype)
# -----------------------------------------------------------------------------

# Subset to cells above the Q3 expression threshold per genotype
wt_q3  <- quantile(fli1_df_all$expression[fli1_df_all$genotype == "WT"],  0.75)
het_q3 <- quantile(fli1_df_all$expression[fli1_df_all$genotype == "HET"], 0.75)

cat("WT Q3 expression threshold:", round(wt_q3, 3), "\n")
cat("HET Q3 expression threshold:", round(het_q3, 3), "\n")

scatter_q3 <- fli1_df_all[
  (fli1_df_all$genotype == "WT"  & fli1_df_all$expression >= wt_q3) |
  (fli1_df_all$genotype == "HET" & fli1_df_all$expression >= het_q3), ]

cat("Cells above Q3:", nrow(scatter_q3), "\n")
print(table(scatter_q3$genotype))

# Match AUC scores to Q3 cells (keep only cells present in both objects)
fli1_auc_vec   <- auc_matrix["Fli1(+)", ]
common_cells   <- rownames(scatter_q3)[rownames(scatter_q3) %in% names(fli1_auc_vec)]
cat("Cells with both expression and AUC data:", length(common_cells), "\n")

scatter_final          <- scatter_q3[common_cells, ]
scatter_final$AUC      <- as.numeric(fli1_auc_vec[common_cells])
scatter_final$genotype <- factor(scatter_final$genotype, levels = c("WT", "HET"))

# Linear models per genotype
lm_wt  <- lm(expression ~ AUC, data = scatter_final[scatter_final$genotype == "WT",  ])
lm_het <- lm(expression ~ AUC, data = scatter_final[scatter_final$genotype == "HET", ])

cat("WT  slope:", round(coef(lm_wt)["AUC"],  2), " R²:", round(summary(lm_wt)$r.squared,  3), "\n")
cat("HET slope:", round(coef(lm_het)["AUC"], 2), " R²:", round(summary(lm_het)$r.squared, 3), "\n")

# ANOVA: test AUC × genotype interaction
aov_result <- summary(aov(expression ~ AUC * genotype, data = scatter_final))
print(aov_result)
interaction_p <- aov_result[[1]]["AUC:genotype", "Pr(>F)"]

pdf("Fig5d_Fli1_Scatter_Q3_Annotated.pdf", height = 5, width = 6)
ggplot(scatter_final, aes(x = AUC, y = expression, color = genotype)) +
  geom_point(alpha = 0.3, size = 0.8) +
  geom_smooth(method = "lm", se = TRUE) +
  scale_color_manual(values = c("WT" = "#F8766D", "HET" = "#00BFC4")) +
  annotate("text",
           x     = max(scatter_final$AUC) * 0.5,
           y     = max(scatter_final$expression) * 0.95,
           label = paste("WT slope =",  round(coef(lm_wt)["AUC"],  2)),
           color = "#F8766D", size = 4) +
  annotate("text",
           x     = max(scatter_final$AUC) * 0.5,
           y     = max(scatter_final$expression) * 0.88,
           label = paste("HET slope =", round(coef(lm_het)["AUC"], 2)),
           color = "#00BFC4", size = 4) +
  annotate("text",
           x     = max(scatter_final$AUC) * 0.5,
           y     = max(scatter_final$expression) * 0.81,
           label = paste0("Interaction p = ", formatC(interaction_p, format = "e", digits = 2), "***"),
           color = "black", size = 3.5) +
  theme_bw() +
  theme(axis.title   = element_text(face = "bold"),
        legend.title = element_blank()) +
  labs(x     = "Fli1(+) Regulon Activity (AUC)",
       y     = "Fli1 Expression (log normalized)",
       title = "Fli1 Expression vs Regulon Activity (Q3 cells)")
dev.off()

cat("\nFigure 5 analysis complete.\n")
