#!/bin/bash
# Purpose: Run FUSION PWAS with plasma-protein prediction weights.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_EUR_meta_munge.txt: European RVOD GWAS summary statistics.
#   Plasma_Protein_EA_hg19.pos and Plasma_Protein_weights_EA/: external protein prediction models.
#   1000G.EUR.<chr>.bed/.bim/.fam: external hg19 European LD panel.
# Outputs: Chromosome-level and combined PWAS tables in a separate run directory.
# External software and environments: install the commands used below in the named Conda environment; resources are not bundled.
# External .pos WGT entries must use basenames in the configured flat weights directory.
# Bundled tables contain at most 20 records and demonstrate format only.

#SBATCH --job-name=RVOD_PWAS
#SBATCH --partition=nature
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=04:00:00
#SBATCH --output=./code_package/data/TWAS/PWAS_%j.out
#SBATCH --error=./code_package/data/TWAS/PWAS_%j.err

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

# 1. Environment
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate r44_qc

# 2. Input paths
FUSION="${FUSION_DIR:?Set FUSION_DIR to your external FUSION installation relative to the package parent}"

GWAS=./code_package/data/GWAS/RVOD_EUR_meta_munge.txt

POS=./code_package/data/PWAS_weights/Plasma_Protein_EA_hg19.pos

WEIGHTS=./code_package/data/PWAS_weights

LDREF=./code_package/data/FUSION_LD/1000G.EUR.

# Use a separate result directory for each submitted job.
OUT=./code_package/data/PWAS_ARIC_${SLURM_JOB_ID}

mkdir -p "${OUT}"
# FUSION is launched through the inline function defined above.

echo "Start: $(date)"
echo "Output: ${OUT}"

# 3. Analyze chromosomes 1-22 sequentially.
for chr in {1..22}
do
    echo "Running chr${chr}: $(date)"

    run_fusion "${FUSION}" \
        --sumstats "${GWAS}" \
        --weights "${POS}" \
        --weights_dir "${WEIGHTS}" \
        --ref_ld_chr "${LDREF}" \
        --chr "${chr}" \
        --out "${OUT}/RVOD_ARIC.chr${chr}.dat"
done

# 4. Merge results and retain one header.
MERGE="${OUT}/RVOD_ARIC.PWAS.all.dat"

head -n 1 "${OUT}/RVOD_ARIC.chr1.dat" > "${MERGE}"

for chr in {1..22}
do
    tail -n +2 "${OUT}/RVOD_ARIC.chr${chr}.dat" >> "${MERGE}"
done

echo "Merged result: ${MERGE}"
echo "Finished: $(date)"
