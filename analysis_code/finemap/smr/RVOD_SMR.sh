#!/bin/bash
# Purpose: Run tissue-wise SMR and HEIDI tests for European RVOD.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_EUR_meta.ma: GWAS summary table in SMR .ma format (SNP, A1, A2, freq, b, se, p, N).
#   GTEx_v8_SMR/filelist.txt and tissue .besd/.esi/.epi files: external cis-eQTL summaries.
#   g1000.bed/.bim/.fam: external European GRCh38 LD panel.
# Outputs: Tissue-wise SMR results under data/SMR; the .ma conversion step is not supplied.
# External software and environments: install the commands used below in the named Conda environment; resources are not bundled.
# Bundled tables contain at most 20 records and demonstrate format only.


#SBATCH --job-name=RVOD_SMR_EUR
#SBATCH --partition=nature
#SBATCH --cpus-per-task=8
#SBATCH --mem=50G
#SBATCH --time=96:00:00

#SBATCH --output=./code_package/data/SMR/SMR_EUR_%j.out
#SBATCH --error=./code_package/data/SMR/SMR_EUR_%j.err


set -euo pipefail


############################################################
# 1. Paths
############################################################

SMR=smr

BFILE="./code_package/data/LD_reference/g1000"


# European RVOD GWAS; ancestry follows the configured input file.
GWAS="./code_package/data/SMR_input/RVOD_EUR_meta.ma"


# GTEx v8 SMR format; use flat tissue prefixes and verify hg19/hg38 compatibility.
EQTL_DIR="./code_package/data/GTEx_v8_SMR"

FILELIST="${EQTL_DIR}/filelist.txt"


# Output
OUTDIR="./code_package/data/SMR"

mkdir -p "${OUTDIR}"



############################################################
# 2. Parameters
############################################################

MAF=0.01
PEQTL=5e-8
THREADS=8



############################################################
# 3. Tissue list
############################################################

mapfile -t tissues < "${FILELIST}"



############################################################
# 4. Run SMR
############################################################

for tissue in "${tissues[@]}"; do


    tissue="${tissue%.zip}"


    [[ -z "${tissue}" ]] && continue


    EQTL="${EQTL_DIR}/${tissue}"

    OUT="${OUTDIR}/RVOD_${tissue}"


    echo "================================="
    echo "Running: ${tissue}"
    echo "================================="


    "${SMR}" \
        --bfile "${BFILE}" \
        --gwas-summary "${GWAS}" \
        --beqtl-summary "${EQTL}" \
        --maf "${MAF}" \
        --peqtl-smr "${PEQTL}" \
        --heidi-mtd 1 \
        --thread-num "${THREADS}" \
        --out "${OUT}"


    echo "Finished: ${tissue}"


done


echo "RVOD SMR finished!"
