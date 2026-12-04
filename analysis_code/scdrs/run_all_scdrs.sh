#!/bin/bash
# Purpose: Submit scDRS scoring and group-enrichment jobs for human eye datasets.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD.gs and RVOD_HRCA_Ensembl.gs: GWAS-derived weighted gene sets in symbol/Ensembl form.
#   GSE199013, GSE236566, GSE291614, HRCA and RPE_Choroid H5AD paths: external annotated single-cell expression objects.
#   Only aggregate group results are bundled; H5AD objects, cell metadata and cell-level scores are excluded.
# Outputs: RVOD cell scores and group statistics under data/scdrs_RVOD_<dataset>; requires Slurm.
# External software and environments: install the commands used below in the named Conda environment; resources are not bundled.
# Bundled tables contain at most 20 records and demonstrate format only.


#SBATCH --job-name=RVOD_submit
#SBATCH --partition=science
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00

set -euo pipefail

############################################################
# 1. Shared settings
############################################################

BASE="./code_package"
ROOT="${BASE}/data/scdrs_RVOD"

GS_DIR="${BASE}/data/scdrs_genesets"

GS_SYMBOL="${GS_DIR}/RVOD.gs"
GS_ENSEMBL="${GS_DIR}/RVOD_HRCA_Ensembl.gs"

# Number of matched control gene sets used by scDRS.
N_CTRL=1000

############################################################
# 2. Select datasets to run
#
# Available names:
# GSE199013 GSE236566 GSE291614 HRCA RPE_Choroid
############################################################

RUN_DATASETS=(
    "GSE199013"
    "GSE236566"
)

should_run() {
    local requested="$1"
    local selected

    for selected in "${RUN_DATASETS[@]}"; do
        if [[ "${selected}" == "${requested}" ]]; then
            return 0
        fi
    done

    return 1
}

SUBMITTED=0

mkdir -p \
    "${ROOT}_GSE199013" \
    "${ROOT}_GSE236566" \
    "${ROOT}_GSE291614" \
    "${ROOT}_HRCA" \
    "${ROOT}_RPE_Choroid"

############################################################
# 3. GSE199013
#
# Score/tissue: ready H5AD
# Cell type: annotated H5AD
############################################################

if should_run "GSE199013"; then

    test -s "${GS_SYMBOL}"

    sbatch <<EOF
#!/bin/bash

#SBATCH --job-name=RVOD_GSE199013
#SBATCH --partition=science
#SBATCH --cpus-per-task=4
#SBATCH --mem=800G
#SBATCH --time=48:00:00
#SBATCH --output=${ROOT}_GSE199013/scdrs_%j.out
#SBATCH --error=${ROOT}_GSE199013/scdrs_%j.err

set -euo pipefail

source "\$(conda info --base)/etc/profile.d/conda.sh"
conda activate scdrs

H5AD_READY="${BASE}/data/single_cell/GSE199013_human_scDRS_ready.h5ad"
H5AD_ANNOTATED="${BASE}/data/single_cell/GSE199013_human_scDRS_annotated.h5ad"

OUT="${ROOT}_GSE199013"
SCORE="\${OUT}/RVOD.full_score.gz"

test -s "\${H5AD_READY}"
test -s "\${H5AD_ANNOTATED}"

scdrs compute-score \
    --h5ad-file "\${H5AD_READY}" \
    --h5ad-species human \
    --gs-file "${GS_SYMBOL}" \
    --gs-species human \
    --out-folder "\${OUT}" \
    --flag-filter-data False \
    --flag-raw-count False \
    --n-ctrl ${N_CTRL} \
    --flag-return-ctrl-raw-score False \
    --flag-return-ctrl-norm-score True

test -s "\${SCORE}"
gzip -t "\${SCORE}"

scdrs perform-downstream \
    --h5ad-file "\${H5AD_READY}" \
    --score-file "\${SCORE}" \
    --out-folder "\${OUT}" \
    --group-analysis tissue \
    --flag-filter-data False \
    --flag-raw-count False

scdrs perform-downstream \
    --h5ad-file "\${H5AD_ANNOTATED}" \
    --score-file "\${SCORE}" \
    --out-folder "\${OUT}" \
    --group-analysis cell_type \
    --flag-filter-data False \
    --flag-raw-count False

test -s "\${OUT}/RVOD.scdrs_group.tissue"
test -s "\${OUT}/RVOD.scdrs_group.cell_type"

echo "RVOD GSE199013 tissue and cell-type analyses finished"
echo "Score: \${SCORE}"
echo "Output: \${OUT}"
EOF

    SUBMITTED=$((SUBMITTED + 1))
else
    echo "Skip GSE199013"
fi

############################################################
# 4. Helper for the other datasets
############################################################

submit_scdrs_job() {
    local dataset="$1"
    local job_name="$2"
    local memory="$3"
    local runtime="$4"
    local h5ad_score="$5"
    local h5ad_down="$6"
    local species="$7"
    local gs_file="$8"
    local raw_flag="$9"
    local groups="${10}"
    local out="${ROOT}_${dataset}"

    if ! should_run "${dataset}"; then
        echo "Skip ${dataset}"
        return 0
    fi

    test -s "${h5ad_score}"
    test -s "${h5ad_down}"
    test -s "${gs_file}"

    sbatch <<EOF
#!/bin/bash

#SBATCH --job-name=${job_name}
#SBATCH --partition=science
#SBATCH --cpus-per-task=4
#SBATCH --mem=${memory}
#SBATCH --time=${runtime}
#SBATCH --output=${out}/scdrs_%j.out
#SBATCH --error=${out}/scdrs_%j.err

set -euo pipefail

source "\$(conda info --base)/etc/profile.d/conda.sh"
conda activate scdrs

OUT="${out}"
SCORE="\${OUT}/RVOD.full_score.gz"

scdrs compute-score \
    --h5ad-file "${h5ad_score}" \
    --h5ad-species "${species}" \
    --gs-file "${gs_file}" \
    --gs-species human \
    --out-folder "\${OUT}" \
    --flag-filter-data False \
    --flag-raw-count "${raw_flag}" \
    --n-ctrl ${N_CTRL} \
    --flag-return-ctrl-raw-score False \
    --flag-return-ctrl-norm-score True

test -s "\${SCORE}"
gzip -t "\${SCORE}"

scdrs perform-downstream \
    --h5ad-file "${h5ad_down}" \
    --score-file "\${SCORE}" \
    --out-folder "\${OUT}" \
    --group-analysis "${groups}" \
    --flag-filter-data False \
    --flag-raw-count "${raw_flag}"

echo "RVOD ${dataset} analysis finished"
echo "Score: \${SCORE}"
echo "Output: \${OUT}"
EOF

    SUBMITTED=$((SUBMITTED + 1))
}

############################################################
# 5. Dataset settings
############################################################

submit_scdrs_job \
    "GSE236566" \
    "RVOD_GSE236566" \
    "500G" \
    "48:00:00" \
    "${BASE}/data/single_cell/GSE236566_human_posterior_segment_raw_float32.h5ad" \
    "${BASE}/data/single_cell/GSE236566_human_posterior_segment_raw_float32.h5ad" \
    "human" \
    "${GS_SYMBOL}" \
    "True" \
    "cell_type,tissue"

submit_scdrs_job \
    "GSE291614" \
    "RVOD_GSE291614" \
    "250G" \
    "48:00:00" \
    "${BASE}/data/single_cell/GSE291614_Fortmann_JEM_RPE_Choroid_All_Clusters_Scanpy.h5ad" \
    "${BASE}/data/single_cell/GSE291614_Fortmann_JEM_RPE_Choroid_All_Clusters_Scanpy.h5ad" \
    "human" \
    "${GS_SYMBOL}" \
    "False" \
    "clusters,clusters_more,location"

submit_scdrs_job \
    "HRCA" \
    "RVOD_HRCA" \
    "1000G" \
    "48:00:00" \
    "${BASE}/data/single_cell/HRCA_snRNA_scdrs_noRaw.h5ad" \
    "${BASE}/data/single_cell/HRCA_snRNA_scdrs_noRaw_neighbors.h5ad" \
    "human" \
    "${GS_ENSEMBL}" \
    "False" \
    "majorclass,cell_type"

submit_scdrs_job \
    "RPE_Choroid" \
    "RVOD_RPEChoroid" \
    "250G" \
    "48:00:00" \
    "${BASE}/data/single_cell/RPE_Choroid_snRNA_adult_scdrs.h5ad" \
    "${BASE}/data/single_cell/RPE_Choroid_snRNA_adult_scdrs.h5ad" \
    "human" \
    "${GS_ENSEMBL}" \
    "False" \
    "majorclass,cell_type"

############################################################
# 6. Finish
############################################################

echo "========================================"
echo "RVOD jobs submitted: ${SUBMITTED}"
echo "Selected datasets: ${RUN_DATASETS[*]}"
echo "n_ctrl: ${N_CTRL}"
echo "Output root: ${ROOT}"
echo "========================================"
