#!/bin/bash
# Purpose: Annotate RVOD credible sets for FLAMES gene prioritization.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   SuSiE/indexfile.txt and indexed files: locus credible-set membership and probabilities (cred1, prob1).
#   PoPS/pops.preds: gene polygenic priority scores.
#   MAGMA/RVOD.genes.out and RVOD_tissue.gsa.out: gene and tissue association results.
#   FLAMES data/Annotation_data: external functional annotation resources.
# Outputs: Annotated credible sets under data/FLAMES_annotated.
# External software and environments: install the commands used below in the named Conda environment; resources are not bundled.
# Bundled tables contain at most 20 records and demonstrate format only.


set -euo pipefail


# ============================================================
# 1. Environment
# ============================================================

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate FLAMES


# ============================================================
# 2. Paths
# ============================================================

FLAMES="${FLAMES_PY:?Set FLAMES_PY to the external FLAMES.py relative to the package parent}"
DATA=./code_package/data/FLAMES_annotations

BASE=./code_package/data/FLAMES

SUSIE_DIR=./code_package/data/FLAMES_SuSiE
MAGMA_DIR=./code_package/data/MAGMA_gene_level
POPS_DIR=./code_package/data/PoPS

INDEX=${SUSIE_DIR}/indexfile.txt


# ============================================================
# 3. FLAMES annotation
# ============================================================

echo "RVOD FLAMES annotation started: $(date)"

python -u "${FLAMES}" annotate \
    -o "./code_package/data/FLAMES_annotated" \
    -a "${DATA}" \
    -p "${POPS_DIR}/pops.preds" \
    -m "${MAGMA_DIR}/RVOD.genes.out" \
    -mt "./code_package/data/MAGMA_tissue/RVOD_GTEx.gsa.out" \
    -id "${INDEX}" \
    -b GRCh38 \
    -sc cred1 \
    -pc prob1 \
    -c95 False


echo "RVOD FLAMES annotation finished: $(date)"
