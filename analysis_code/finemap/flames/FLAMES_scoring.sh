#!/bin/bash
# Purpose: Score annotated RVOD credible sets with FLAMES.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   SuSiE/indexfile.txt: locus file index and annotation inputs prepared by the FLAMES annotation workflow.
#   FLAMES installation, models and annotation resources: external software/data dependencies.
# Outputs: FLAMES gene scores under data/FLAMES_results.
# External software and environments: install the commands used below in the named Conda environment; resources are not bundled.
# Bundled tables contain at most 20 records and demonstrate format only.

#SBATCH --job-name=RVOD_FLAMES_score
#SBATCH --partition=nature
#SBATCH --cpus-per-task=4
#SBATCH --mem=50G
#SBATCH --time=48:00:00
#SBATCH --output=./code_package/data/FLAMES/FLAMES_score_%j.out
#SBATCH --error=./code_package/data/FLAMES/FLAMES_score_%j.err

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

BASE=./code_package/data/FLAMES

INDEX=./code_package/data/FLAMES_SuSiE/indexfile.txt
RESULT_DIR=./code_package/data/FLAMES_results

mkdir -p "${RESULT_DIR}"


# ============================================================
# 3. FLAMES scoring
# ============================================================

echo "RVOD FLAMES scoring started: $(date)"

python -u "${FLAMES}" FLAMES \
    -id "${INDEX}" \
    -o "${RESULT_DIR}"


echo "RVOD FLAMES scoring finished: $(date)"
