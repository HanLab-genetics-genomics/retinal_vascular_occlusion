#!/bin/bash
# Purpose: Run MAGMA gene, pathway and tissue association analyses.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_EUR_meta_munge.txt: European RVOD SNP P values and sample sizes.
#   g1000.bed/.bim/.fam: external European GRCh38 LD panel.
#   gencode_v26_hg38_entrez_gene.loc: gene locations; GTEx expression file: tissue expression covariates.
#   MSigDB GMT files: GO, Hallmark, Reactome and C2/C5 gene sets at the versions specified below.
# Outputs: Gene annotations and gene/pathway/tissue results under data/MAGMA.
# External software and environments: install the commands used below in the named Conda environment; resources are not bundled.
# Bundled tables contain at most 20 records and demonstrate format only.


#SBATCH --job-name=magma_RVOD
#SBATCH --partition=nature
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=180G
#SBATCH --time=24:00:00
#SBATCH --output=./code_package/data/MAGMA/magma_RVOD_%j.out
#SBATCH --error=./code_package/data/MAGMA/magma_RVOD_%j.err

set -euo pipefail


# 1. Software

MAGMA=magma


# 2. Input GWAS

GWAS=./code_package/data/GWAS/RVOD_EUR_meta_munge.txt


# 3. MAGMA reference

REF=./code_package/data/MAGMA_reference

# 1000G EUR hg38
BFILE=${REF}/g1000

# SNP positions
SNP_LOC=${REF}/g1000.bim

# GENCODE v26 hg38 Entrez gene locations
GENE_LOC=${REF}/gencode_v26_hg38_entrez_gene.loc

# GTEx v8 tissue expression
GTEX=${REF}/gtex_v8_ts_avg_log2TPM.residOnAverage.txt

# Previous MSigDB gene-set collections
GO_BP=${REF}/c5.go.bp.v2024.1.Hs.entrez.gmt
GO_CC=${REF}/c5.go.cc.v2024.1.Hs.entrez.gmt
GO_MF=${REF}/c5.go.mf.v2024.1.Hs.entrez.gmt
HALLMARK=${REF}/h.all.v2024.1.Hs.entrez.gmt
REACTOME=${REF}/c2.cp.reactome.v2024.1.Hs.entrez.gmt

# New MSigDB C2 + C5 collections
MSIGDB=./code_package/data/LD_reference

C2=${MSIGDB}/c2.all.v2025.1.Hs.entrez.gmt
C5=${MSIGDB}/c5.all.v2025.1.Hs.entrez.gmt


# 4. Output

OUT=./code_package/data/MAGMA

ANNO=./code_package/data/MAGMA_gene_annotation/RVOD
GENE=./code_package/data/MAGMA_gene_level/RVOD

PATHWAY_GO_BP=./code_package/data/MAGMA_geneset/RVOD_GO_BP
PATHWAY_GO_CC=./code_package/data/MAGMA_geneset/RVOD_GO_CC
PATHWAY_GO_MF=./code_package/data/MAGMA_geneset/RVOD_GO_MF
PATHWAY_HALLMARK=./code_package/data/MAGMA_geneset/RVOD_Hallmark
PATHWAY_REACTOME=./code_package/data/MAGMA_geneset/RVOD_Reactome

C2C5=./code_package/data/MAGMA_geneset/MSigDB_C2_C5_v2025.1.Hs.entrez.gmt
PATHWAY_C2C5=./code_package/data/MAGMA_geneset/RVOD_C2C5

TISSUE=./code_package/data/MAGMA_tissue/RVOD_GTEx


mkdir -p \
  "./code_package/data/MAGMA_gene_annotation" \
  "./code_package/data/MAGMA_gene_level" \
  "./code_package/data/MAGMA_geneset" \
  "./code_package/data/MAGMA_tissue"


echo "====================================="
echo "MAGMA RVOD analysis"
echo "Genome build: GRCh38"
echo "Gene ID: Entrez"
echo "Current analysis: MSigDB C2 + C5"
echo "====================================="


# 5. SNP annotation

echo "Step 1: SNP annotation"

"${MAGMA}" \
  --annotate \
  window=10,10 \
  --snp-loc "${SNP_LOC}" \
  --gene-loc "${GENE_LOC}" \
  --out "${ANNO}"


# 6. Gene-level association

echo "Step 2: Gene-level association"

"${MAGMA}" \
  --bfile "${BFILE}" \
  --pval "${GWAS}" \
  use=SNP,P \
  ncol=N \
  --gene-annot "${ANNO}.genes.annot" \
  --out "${GENE}"


# 7. Previous gene-set enrichment

echo "Step 3a: GO Biological Process"

"${MAGMA}" \
  --gene-results "${GENE}.genes.raw" \
  --set-annot "${GO_BP}" \
  --out "${PATHWAY_GO_BP}"


echo "Step 3b: GO Cellular Component"

"${MAGMA}" \
  --gene-results "${GENE}.genes.raw" \
  --set-annot "${GO_CC}" \
  --out "${PATHWAY_GO_CC}"


echo "Step 3c: GO Molecular Function"

"${MAGMA}" \
  --gene-results "${GENE}.genes.raw" \
  --set-annot "${GO_MF}" \
  --out "${PATHWAY_GO_MF}"


echo "Step 3d: Hallmark"

"${MAGMA}" \
  --gene-results "${GENE}.genes.raw" \
  --set-annot "${HALLMARK}" \
  --out "${PATHWAY_HALLMARK}"


echo "Step 3e: Reactome"

"${MAGMA}" \
  --gene-results "${GENE}.genes.raw" \
  --set-annot "${REACTOME}" \
  --out "${PATHWAY_REACTOME}"


# 8. MSigDB C2 + C5 gene-set enrichment

echo "Step 3: MSigDB C2 + C5"

cat "${C2}" "${C5}" > "${C2C5}"

"${MAGMA}" \
  --gene-results "${GENE}.genes.raw" \
  --set-annot "${C2C5}" \
  --out "${PATHWAY_C2C5}"


# 9. GTEx tissue enrichment

echo "Step 4: GTEx tissue enrichment"

"${MAGMA}" \
  --gene-results "${GENE}.genes.raw" \
  --gene-covar "${GTEX}" \
  --out "${TISSUE}"


# 10. Verify output

test -s "${GENE}.genes.raw"
test -s "${PATHWAY_C2C5}.gsa.out"


# 11. Finish

echo "====================================="
echo "MAGMA RVOD C2+C5 completed"
echo "====================================="

echo "Gene-level input:"
echo "${GENE}.genes.raw"

echo "C2+C5 gene-set result:"
echo "${PATHWAY_C2C5}.gsa.out"
