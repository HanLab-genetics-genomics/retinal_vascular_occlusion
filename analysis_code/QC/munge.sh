#!/usr/bin/env bash
# Purpose: Harmonize formatted GWAS tables to GRCh38 with MungeSumstats.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   filelist.txt: one parent-directory-relative formatted GWAS path per line.
#   Listed GWAS tables: cohort summary effects and alleles; SOURCE_BUILD must match each cohort.
#   MungeSumstats reference resources are external and may be downloaded by the installed package.
# Outputs: Harmonized GWAS tables under data/GWAS; full data are never bundled.
# R dependencies: MungeSumstats.
# External software and environments: install the commands used below in the named Conda environment; resources are not bundled.
# Bundled tables contain at most 20 records and demonstrate format only.


#SBATCH --job-name=mungesum
#SBATCH --partition=nature
#SBATCH --array=1-1%4
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=80G
#SBATCH --time=24:00:00
#SBATCH --output=log_%A_%a.out

set -euo pipefail

# ============================================================
# GWAS summary statistics QC and harmonization
# ============================================================
#
# Purpose:
#   Perform quality control, genome-build harmonization,
#   and allele standardization for GWAS summary statistics.
#
# Genome build:
#   All final GWAS summary statistics are standardized
#   to GRCh38 (hg38).
#
#   The source genome build must be verified independently
#   for each input dataset.
#
# Allele convention:
#   Input to MungeSumstats:
#     A1 = reference / non-effect allele
#     A2 = effect allele
#     BETA and Z correspond to A2
#
#   Output from MungeSumstats with save_format="LDSC":
#     A1 = effect allele (EA)
#     A2 = non-effect allele (OA)
#     Effect statistics correspond to A1
#
#   This output allele convention is used consistently
#   for downstream analyses requiring A1 as the effect allele.
#
# Important:
#   The initial effect-allele assignment must be checked
#   against the original cohort GWAS documentation.
#
#   The LDSC output is intended for LDSC-compatible workflows.
#   Required columns must be verified separately before using
#   the file in METAL, MR, fine-mapping or other analyses.
#
#   FRQ handling is cohort-specific and must be checked
#   before enabling automatic frequency flipping.
#
# This script is a representative batch-processing example.
# ============================================================

# 1. Environment

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate r-new

# 2. Directories

BASE=./code_package

FILELIST="${BASE}/data/GWAS_formatted/filelist.txt"
OUTPUT_DIR="${BASE}/data/GWAS"

mkdir -p "${OUTPUT_DIR}" "./code_package/data/GWAS_QC_logs"

# 3. Genome-build configuration
#
# Use GRCh38 if the source file is already on hg38.
# Use GRCh37 for a GRCh37 source file so that MungeSumstats
# performs the corresponding conversion to GRCh38.
#
# For a mixed-build file list, specify SOURCE_BUILD
# separately for each cohort.

SOURCE_BUILD="${SOURCE_BUILD:-GRCh38}"
TARGET_BUILD="GRCh38"

# 4. Select the current GWAS input

FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${FILELIST}")

if [[ -z "${FILE}" || ! -s "${FILE}" ]]; then
    echo "ERROR: Input GWAS file is missing" >&2
    exit 1
fi

BASENAME=$(basename "${FILE}")
BASENAME="${BASENAME%.*}"

OUTPUT_PATH="${OUTPUT_DIR}/${BASENAME}_munge.txt"

echo "=========================================="
echo "GWAS summary statistics harmonization"
echo "Input: ${FILE}"
echo "Source build: ${SOURCE_BUILD}"
echo "Target build: ${TARGET_BUILD}"
echo "Output: ${OUTPUT_PATH}"
echo "Start: $(date)"
echo "=========================================="

# 5. Run MungeSumstats

export FILE
export OUTPUT_PATH
export OUTPUT_DIR
export SOURCE_BUILD
export TARGET_BUILD

Rscript - <<'RSCRIPT'

suppressPackageStartupMessages({
  library(MungeSumstats)
})

cat("MungeSumstats version: ",
    as.character(packageVersion("MungeSumstats")),
    "\n")

# IMPORTANT:
# save_format="LDSC" sets A1 as the effect allele.
# The input effect statistics must originally correspond
# to the input A2 allele.

MungeSumstats::format_sumstats(
  path = Sys.getenv("FILE"),

  # Source and target genome builds
  ref_genome = Sys.getenv("SOURCE_BUILD"),
  convert_ref_genome = Sys.getenv("TARGET_BUILD"),

  # Output convention: A1 = effect allele
  save_format = "LDSC",

  # Retain the original filtering settings
  bi_allelic_filter = FALSE,
  flip_frq_as_biallelic = TRUE,

  # Output
  return_data = FALSE,
  save_path = Sys.getenv("OUTPUT_PATH"),

  # Processing logs
  log_mungesumstats_msgs = TRUE,
  log_folder = "./code_package/data/GWAS_QC_logs"
)

RSCRIPT

# 6. Verify output

test -s "${OUTPUT_PATH}"

echo "=========================================="
echo "MungeSumstats completed"
echo "Output: ${OUTPUT_PATH}"
echo "Finish: $(date)"
echo "=========================================="
