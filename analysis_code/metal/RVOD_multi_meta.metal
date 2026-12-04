# Purpose: Meta-analyze multi-ancestry RVOD cohort summary statistics with METAL.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   FinnGen, MGB, MVP, UCLA ATLAS EUR, UKB, TPMI and MGI tables listed by PROCESS: harmonized cohort SNP effects, alleles, SE, P and N.
#   All cohort tables are external; study-specific access and redistribution terms apply.
# Outputs: RVOD_multi_meta_1.tbl and its METAL info file; the downstream harmonized _munge.txt is a separate preparation step.
# External software: METAL. Create data/metal before running.
# Bundled tables contain at most 20 records and demonstrate format only.

SCHEME STDERR

GENOMICCONTROL OFF

MARKER SNP
ALLELE A1 A2
EFFECT BETA
STDERR SE
PVAL P

CUSTOMVARIABLE TotalSampleSize
LABEL TotalSampleSize AS N

PROCESS ./code_package/data/GWAS/FinnGen_R13_retinal_vascular_disorders_combined_munge.txt
PROCESS ./code_package/data/GWAS/MGB_PheCode_362.4_munge.txt
PROCESS ./code_package/data/GWAS/MVP_GCST90480051_PheCode_362.4_munge.txt
PROCESS ./code_package/data/GWAS/UCLA_ATLAS_PheCode_362.4_EUR_munge.txt
PROCESS ./code_package/data/GWAS/UKB_RVOD_regenie_munge.txt
PROCESS ./code_package/data/GWAS/TPMI_PheCode_362.4_munge.txt
PROCESS ./code_package/data/GWAS/MGI_freeze6_X362.4_munge.txt

OUTFILE ./code_package/data/metal/RVOD_multi_meta_ .tbl

ANALYZE HETEROGENEITY

QUIT
