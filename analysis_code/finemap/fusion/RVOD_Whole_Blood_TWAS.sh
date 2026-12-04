#!/bin/bash
# Purpose: Run FUSION TWAS with GTEx v8 whole-blood weights.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_EUR_meta_munge.txt: European RVOD GWAS summary statistics.
#   GTExv8.EUR.Whole_Blood.pos and model files: external transcript prediction weights.
#   1000G.EUR.<chr>.bed/.bim/.fam: external hg19 LD panel; recheck build and alleles.
# Outputs: Chromosome-level and combined TWAS tables under data/TWAS_Whole_Blood.
# External software and environments: install the commands used below in the named Conda environment; resources are not bundled.
# External .pos WGT entries must use basenames in the configured flat weights directory.
# Bundled tables contain at most 20 records and demonstrate format only.

#SBATCH --job-name=RVOD_Blood_TWAS
#SBATCH --partition=nature
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=48:00:00
#SBATCH --output=./code_package/data/TWAS/RVOD_Blood_TWAS_%j.out
#SBATCH --error=./code_package/data/TWAS/RVOD_Blood_TWAS_%j.err

set -euo pipefail

# Run FUSION in its installation directory without changing the caller's paths.
# FUSION_DIR must name an external installation; no software is bundled.
run_fusion() {
    fusion_dir="$1"
    shift
    caller_dir="$PWD"
    [[ "$fusion_dir" == /* ]] || fusion_dir="$caller_dir/$fusion_dir"
    test -f "$fusion_dir/FUSION.assoc_test.R"
    fusion_args=()
    path_next=false
    for value in "$@"; do
        if "$path_next"; then
            [[ "$value" == /* ]] || value="$caller_dir/$value"
            path_next=false
        fi
        fusion_args+=("$value")
        case "$value" in
            --sumstats|--weights|--weights_dir|--ref_ld_chr|--out) path_next=true ;;
        esac
    done
    (
        cd "$fusion_dir"
        Rscript FUSION.assoc_test.R "${fusion_args[@]}"
    )
}

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate r44_qc

# ============================================================
# 1. Paths
# ============================================================

FUSION="${FUSION_DIR:?Set FUSION_DIR to your external FUSION installation relative to the package parent}"

WEIGHTS=./code_package/data/GTEx_v8_weights

LDREF=./code_package/data/FUSION_LD/1000G.EUR.

GWAS=./code_package/data/GWAS/RVOD_EUR_meta_munge.txt

OUT=./code_package/data/TWAS_Whole_Blood

TISSUE=Whole_Blood

WEIGHT_POS=${WEIGHTS}/GTExv8.EUR.${TISSUE}.pos

mkdir -p "${OUT}"

# ============================================================
# 2. Check input files
# ============================================================

test -s "${GWAS}"
test -s "${WEIGHT_POS}"
test -f "${FUSION}/FUSION.assoc_test.R"
test -s "${LDREF}1.bed"
test -s "${LDREF}1.bim"
test -s "${LDREF}1.fam"


# ============================================================
# 3. FUSION TWAS
# ============================================================

echo "Tissue: ${TISSUE}"
echo "Start: $(date)"

# FUSION is launched through the inline function defined above.

for chr in {1..22}
do

    output="${OUT}/${TISSUE}.chr${chr}.dat"

    echo "Running ${TISSUE} chr${chr}"

    run_fusion "${FUSION}" \
        --sumstats "${GWAS}" \
        --weights "${WEIGHT_POS}" \
        --weights_dir "${WEIGHTS}" \
        --ref_ld_chr "${LDREF}" \
        --chr "${chr}" \
        --out "${output}"

    test -s "${output}"

done


# ============================================================
# 4. Merge chromosomes
# ============================================================

MERGE="${OUT}/RVOD_Whole_Blood.TWAS.all.dat"

head -n 1 "${OUT}/${TISSUE}.chr1.dat" > "${MERGE}"

for chr in {1..22}
do
    tail -n +2 "${OUT}/${TISSUE}.chr${chr}.dat" >> "${MERGE}"
done


# ============================================================
# 5. Summary
# ============================================================

echo "========================================"
echo "RVOD Whole Blood TWAS finished"
echo "========================================"

echo "Output: ${MERGE}"

echo -n "Total TWAS results: "
awk 'END {print NR-1}' "${MERGE}"

echo "End: $(date)"


# ============================================================
# LD reference: GRCh37 / hg19
#
# The GWAS summary statistics are based on GRCh38 (hg38),
# whereas the FUSION LD reference is based on GRCh37 (hg19).
#
# This difference does not necessarily affect the primary
# FUSION TWAS association test because SNPs are matched
# primarily by SNP ID and harmonized alleles, rather than
# directly by genomic coordinates.
#
# Validation using 20 sampled GTEx v8 Whole Blood weight
# files showed identical three-way SNP overlap with the
# GWAS for the hg19 and hg38 LD references (7,441 SNPs).
#
# Therefore, the original hg19 LD reference is retained
# for the primary TWAS analysis. This does not guarantee
# identical LD estimates or TWAS results across panels.
#
# Genome-build consistency should be reassessed for
# coordinate-dependent downstream analyses.
# ============================================================
