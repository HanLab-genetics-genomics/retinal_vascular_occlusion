# Purpose: Estimate the sampling-overlap intercept between FinnGen RAO subtypes.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   FinnGen_R13_H34.1_CRAO_munge.txt and FinnGen_R13_H34.2_other_RAO_munge.txt: harmonized subtype summary statistics.
#   ldscr European reference resources: external package dependency; sample counts are set below.
# Outputs: RAO_overlap_intercept.tsv and LDSC RDS under data/RAO_overlap.
# R dependencies: data.table, ldscr.
# Bundled tables contain at most 20 records and demonstrate format only.

library(data.table)
library(ldscr)

# 1. Paths
base <- "./code_package"

in_dir <- file.path(base, "data/GWAS")
out_dir <- file.path(base, "data/RAO_overlap")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Read GWAS
files <- c(
  CRAO = "FinnGen_R13_H34.1_CRAO_munge.txt",
  Other_RAO = "FinnGen_R13_H34.2_other_RAO_munge.txt"
)

gwas <- lapply(file.path(in_dir, files), function(f) {
  d <- fread(f, select = c("SNP", "A1", "A2", "Z", "N"))
  d
})
names(gwas) <- names(files)

# Correct N using FinnGen R13 manifest
gwas$CRAO[, N := 797 + 451733]
gwas$Other_RAO[, N := 834 + 451733]

# 3. Cross-trait LDSC
res <- ldsc_rg(
  munged_sumstats = gwas,
  ancestry = "EUR",
  n_blocks = 200
)

# 4. Results
print(res$h2)
print(res$rg)
print(res$raw$I)


# Cross-trait LDSC intercept
rho <- res$raw$I[1, 2]

cat("Cross-trait LDSC intercept =", rho, "\n")

# Save results
saveRDS(res, file.path(out_dir, "RAO_ldscr.rds"))

fwrite(
  data.table(
    trait1 = "CRAO",
    trait2 = "Other_RAO",
    cross_trait_intercept = rho
  ),
  file.path(out_dir, "RAO_overlap_intercept.tsv"),
  sep = "\t"
)

