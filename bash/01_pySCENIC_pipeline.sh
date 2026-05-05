#!/bin/bash
################################################################################
# Title:   pySCENIC Pipeline — GRN Inference, CisTarget, AUCell
# Author:  [Your Name]
# Date:    2024
# Project: Inv16 Leukemia scRNA-seq
#
# Description:
#   Runs the full pySCENIC workflow on the expression matrix exported from R:
#     Step 1: Download required reference files (TF list, ranking DBs, motif table)
#     Step 2: GRN inference with GRNBoost2
#     Step 3: CisTarget — prune GRN to TF regulons
#     Step 4: AUCell  — score cells per regulon
#
# Prerequisites:
#   - conda environment with pyscenic installed (conda activate pyscenic-env)
#   - exprMat_subset_filtered.loom  (exported from R — see 01_Seurat script)
#   - See README for conda install instructions
#
# Input:
#   - pyscenic/exprMat_subset_filtered.loom
#
# Output:
#   - pyscenic/adjacencies.tsv   (GRN edges)
#   - pyscenic/regulons.csv      (pruned regulons)
#   - pyscenic/auc_matrix.csv    (cell x regulon AUC scores — load in R)
#
# Runtime: ~2–6 hours depending on number of workers and dataset size
################################################################################

set -euo pipefail   # exit on error, undefined variable, or pipe failure

# -----------------------------------------------------------------------------
# 0. Configuration — edit these paths before running
# -----------------------------------------------------------------------------

WORKDIR="pyscenic"
LOOM_FILE="${WORKDIR}/exprMat_subset_filtered.loom"
TF_LIST="${WORKDIR}/allTFs_mm.txt"
MOTIF_ANNOT="${WORKDIR}/motifs-v9-nr.mgi-m0.001-o0.0.tbl"

# Ranking databases (two window sizes)
DB_500BP="${WORKDIR}/mm10__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather"
DB_10KB="${WORKDIR}/mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.feather"

NUM_WORKERS=8   # adjust to available CPU cores

mkdir -p "${WORKDIR}"


# -----------------------------------------------------------------------------
# 1. Download Reference Files
#    Source: https://resources.aertslab.org/cistarget/
#    Skip this block if files already downloaded
# -----------------------------------------------------------------------------

echo "=== Downloading reference files ==="

# TF list for mouse (mm10)
wget -P "${WORKDIR}" \
    https://resources.aertslab.org/cistarget/tf_lists/allTFs_mm.txt

# Ranking databases (gene-based, mm10 refseq r80)
wget -P "${WORKDIR}" \
    https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc9nr/gene_based/mm10__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather

wget -P "${WORKDIR}" \
    https://resources.aertslab.org/cistarget/databases/mus_musculus/mm10/refseq_r80/mc9nr/gene_based/mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.feather

# Motif-to-TF annotation table
wget -P "${WORKDIR}" \
    https://resources.aertslab.org/cistarget/motif2tf/motifs-v9-nr.mgi-m0.001-o0.0.tbl

echo "Downloads complete."


# -----------------------------------------------------------------------------
# 2. Activate Conda Environment
# -----------------------------------------------------------------------------

# Adjust environment name if yours is different
conda activate pyscenic-env
cd "${WORKDIR}"


# -----------------------------------------------------------------------------
# 3. Step 1: GRN Inference with GRNBoost2
#    Input:  expression loom file + TF list
#    Output: adjacencies.tsv (weighted TF–target gene edges)
#    Note:   --seed 42 ensures reproducibility
# -----------------------------------------------------------------------------

echo "=== Step 1: GRN inference (GRNBoost2) ==="

pyscenic grn \
    exprMat_subset_filtered.loom \
    allTFs_mm.txt \
    --output adjacencies.tsv \
    --num_workers "${NUM_WORKERS}" \
    --method grnboost2 \
    --seed 42

echo "GRN inference complete: adjacencies.tsv"


# -----------------------------------------------------------------------------
# 4. Step 2: CisTarget — Prune GRN to Regulons
#    Input:  adjacencies.tsv + ranking databases + motif annotation
#    Output: regulons.csv (TF regulons with motif support)
#    Note:   dask_multiprocessing is recommended for large datasets
# -----------------------------------------------------------------------------

echo "=== Step 2: CisTarget (regulon pruning) ==="

pyscenic ctx \
    adjacencies.tsv \
    "${DB_500BP}" \
    "${DB_10KB}" \
    --annotations_fname "${MOTIF_ANNOT}" \
    --expression_mtx_fname exprMat_subset_filtered.loom \
    --mode "dask_multiprocessing" \
    --output regulons.csv \
    --num_workers "${NUM_WORKERS}"

echo "CisTarget complete: regulons.csv"


# -----------------------------------------------------------------------------
# 5. Step 3: AUCell — Score Cells per Regulon
#    Input:  expression loom + regulons.csv
#    Output: auc_matrix.csv (cells x regulons AUC enrichment scores)
#    Note:   Load auc_matrix.csv in R for downstream analysis
# -----------------------------------------------------------------------------

echo "=== Step 3: AUCell (regulon activity scoring) ==="

pyscenic aucell \
    exprMat_subset_filtered.loom \
    regulons.csv \
    --output auc_matrix.csv \
    --num_workers "${NUM_WORKERS}"

echo "AUCell complete: auc_matrix.csv"
echo ""
echo "=== pySCENIC pipeline finished ==="
echo "Load auc_matrix.csv in R (script: 03_SCENIC_PostProcessing_Figures.R)"
