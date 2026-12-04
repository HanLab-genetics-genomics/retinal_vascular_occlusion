#!/usr/bin/env Rscript
# Purpose: Format cohort GWAS summary statistics before harmonization.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   df.txt.gz: cohort-level variant summary statistics (SNP_ID, chrom, pos, ref, alt, pval, num_samples, BETA, SE).
#   df.vcf: cohort GWAS-VCF with fixed variant fields and the documented UKB-b-19953 summary FORMAT field; not participant genotypes.
#   Verify source genome build, effect allele, FORMAT definition and sample size before use.
# Outputs: Formatted summary-statistic tables under data/processed/gwas; the TXT and VCF examples are independent.
# R dependencies: data.table, dplyr, tidyr, vcfR.
# Bundled tables contain at most 20 records and demonstrate format only.


# ============================================================
# GWAS summary statistics formatting
# ============================================================
#
# Purpose:
#   Standardize GWAS summary statistics from different cohorts
#   into a common column structure before quality control.
#
# Genome build:
#   All datasets are harmonized to GRCh38 (hg38) for downstream
#   GWAS meta-analysis and post-GWAS analyses.
#
#   The original genome build must be verified for each cohort.
#   If necessary, GRCh37-to-GRCh38 conversion is performed
#   during the subsequent MungeSumstats processing step.
#
# Input allele convention:
#   A1 = REF (reference allele)
#   A2 = ALT (alternate allele)
#   BETA and Z must correspond to A2 (ALT).
#
#   IMPORTANT:
#   This convention is valid only when the original GWAS
#   effect estimate is reported relative to ALT.
#   Verify the effect allele in each original dataset before
#   assigning these column names.
#
# Output columns:
#   SNP, CHR, BP, A1, A2, BETA, SE, Z, P, N
#   FRQ is retained when available and verified.
#
# Notes:
#   This script provides representative examples for TXT
#   and GWAS-VCF formats. Input column names, sample sizes
#   and source genome builds are dataset-specific.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(vcfR)
})

# ============================================================
# 1. Example: TXT-format GWAS
# ============================================================

df <- fread(
  "./code_package/data/GWAS_raw_txt/df.txt.gz",
  sep = "\t"
)

head(df)

# Assumption: BETA corresponds to ALT (A2).
# Assumption: pval contains the raw P value.

df <- df %>%
  rename(
    SNP = SNP_ID,
    CHR = chrom,
    BP  = pos,
    A1  = ref,
    A2  = alt,
    P   = pval,
    N   = num_samples
  ) %>%
  mutate(
    Z = BETA / SE
  ) %>%
  select(
    SNP, CHR, BP, A1, A2,
    BETA, SE, Z, P, N
  ) %>%
  filter(
    !is.na(BETA),
    !is.na(SE),
    BETA > -100,
    BETA < 100,
    SE > 0,
    SE < 100
  )

df$A1 <- toupper(df$A1)
df$A2 <- toupper(df$A2)

head(df, n = 5)
summary(df)

fwrite(
  df,
  "./code_package/data/GWAS_formatted_txt/df.txt",
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE
)


# ============================================================
# 2. Example: GWAS-VCF
# ============================================================

# Read VCF
vcf <- read.vcfR(
  "./code_package/data/GWAS_raw/df.vcf"
)

# Extract fixed fields
fixed <- as.data.frame(
  vcf@fix[, c("CHROM", "POS", "ID", "REF", "ALT")]
)

# Extract cohort-specific summary statistics
# Verify the FORMAT definition in the VCF header.
format <- as.data.frame(
  vcf@gt[, "UKB-b-19953", drop = FALSE]
)

df <- cbind(fixed, format)

# This example assumes the FORMAT field contains:
# BETA:SE:LOGP:FRQ:ID2
#
# LOGP is assumed to represent -log10(P).
# BETA must correspond to ALT.
# FRQ must be checked against the original data documentation.

df <- df %>%
  separate(
    "UKB-b-19953",
    into = c("BETA", "SE", "LOGP", "FRQ", "ID2"),
    sep = ":",
    remove = TRUE
  )

head(df)

# Example sample size:
# Replace with verified cohort-level or SNP-level N.
N_TOTAL <- 461460

df <- df %>%
  rename(
    SNP = ID,
    CHR = CHROM,
    BP  = POS,
    A1  = REF,
    A2  = ALT
  ) %>%
  mutate(
    across(
      c(CHR, BP, BETA, SE, FRQ, LOGP),
      as.numeric
    ),
    Z = BETA / SE,
    P = 10^(-LOGP),
    N = N_TOTAL
  ) %>%
  select(
    SNP, CHR, BP, A1, A2,
    FRQ, BETA, SE, Z, P, N
  ) %>%
  filter(
    !is.na(BETA),
    !is.na(SE),
    BETA > -100,
    BETA < 100,
    SE > 0,
    SE < 100
  )

df$A1 <- toupper(df$A1)
df$A2 <- toupper(df$A2)

head(df, n = 5)
summary(df)

fwrite(
  df,
  "./code_package/data/GWAS_formatted/df.txt",
  sep = "\t",
  row.names = FALSE,
  col.names = TRUE
)

