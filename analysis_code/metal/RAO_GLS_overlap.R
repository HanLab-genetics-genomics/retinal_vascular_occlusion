# Purpose: Combine overlapping RAO cohort summaries using generalized least squares.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   UKB_RAO and FinnGen CRAO/other-RAO harmonized tables: SNP, alleles, BETA and SE.
#   RAO_overlap_intercept.tsv: LDSC sampling-overlap intercept produced by ldsc_sample_overlap.R.
# Outputs: Overlap-corrected RAO meta-analysis and diagnostics under data/RAO_overlap.
# R dependencies: data.table.
# Bundled tables contain at most 20 records and demonstrate format only.

library(data.table)

############################################################
# 1. Settings
############################################################

BASE <- "./code_package"
IN <- file.path(BASE, "data/GWAS")
OUT <- file.path(BASE, "data/RAO_overlap")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

files <- c(
  UKB = file.path(IN, "UKB_RAO_regenie_munge.txt"),
  CRAO = file.path(IN, "FinnGen_R13_H34.1_CRAO_munge.txt"),
  Other = file.path(IN, "FinnGen_R13_H34.2_other_RAO_munge.txt")
)

rho_file <- file.path(
  OUT, "RAO_overlap_intercept.tsv"
)

rho <- fread(rho_file)$cross_trait_intercept[1] # LDSC cross-trait intercept

# Sampling-error correlation matrix used in GLS
R <- matrix(
  c(
    1, 0, 0,
    0, 1, rho,
    0, rho, 1
  ),
  nrow = 3,
  byrow = TRUE,
  dimnames = list(
    c("UKB", "FinnGen_CRAO", "FinnGen_Other_RAO"),
    c("UKB", "FinnGen_CRAO", "FinnGen_Other_RAO")
  )
)

fwrite(
  as.data.table(R, keep.rownames = "GWAS"),
  file.path(OUT, "RAO_GLS_correlation_matrix.tsv"),
  sep = "\t"
)

############################################################
# 2. Read, harmonize and deduplicate by rsID
############################################################

read_gwas <- function(file, cohort) {

  d <- fread(file, select = c(
    "SNP", "A1", "A2", "BETA", "SE"
  ))

  d <- d[
    !is.na(SNP) & !is.na(A1) & !is.na(A2) &
    is.finite(BETA) & is.finite(SE) & SE > 0
  ]

  # A1 = effect allele; sort alleles and flip BETA
  swap <- d$A1 > d$A2
  a1 <- d$A1[swap]
  d[swap, A1 := A2]
  d[swap, A2 := a1]
  d[swap, BETA := -BETA]

  # One record per rsID: retain smallest SE
  setorder(d, SNP, SE)
  n_dup <- sum(duplicated(d$SNP))
  d <- unique(d, by = "SNP")

  cat(cohort, ": ", nrow(d),
      " SNPs; removed ", n_dup, " duplicates\n", sep = "")

  setnames(d, c("A1", "A2", "BETA", "SE"),
           paste0(c("A1", "A2", "BETA", "SE"), "_", cohort))
  d
}

gwas <- Map(read_gwas, files, names(files))

d <- Reduce(
  function(x, y) merge(x, y, by = "SNP", all = TRUE),
  gwas
)

rm(gwas)
gc()

############################################################
# 3. Check allele consistency
############################################################

d[, A1 := fcoalesce(A1_UKB, A1_CRAO, A1_Other)]
d[, A2 := fcoalesce(A2_UKB, A2_CRAO, A2_Other)]

valid <- rep(TRUE, nrow(d))

for (cohort in names(files)) {
  a <- d[[paste0("A1_", cohort)]]
  b <- d[[paste0("A2_", cohort)]]

  valid <- valid & (is.na(a) | (a == d$A1 & b == d$A2))
}

cat("Excluded allele-mismatched SNPs:", sum(!valid), "\n")
d <- d[valid]

############################################################
# 4. Prepare weights
############################################################

for (cohort in names(files)) {

  b <- paste0("BETA_", cohort)
  s <- paste0("SE_", cohort)
  w <- paste0("W_", cohort)

  valid <- is.finite(d[[b]]) &
           is.finite(d[[s]]) & d[[s]] > 0

  d[, (w) := 0.0]
  set(d, which(valid), w, 1 / d[[s]][valid]^2)
  set(d, which(!valid), b, 0.0)
}

d[, N_studies :=
  as.integer(W_UKB > 0) +
  as.integer(W_CRAO > 0) +
  as.integer(W_Other > 0)
]

############################################################
# 5. GLS meta-analysis
############################################################

run_gls <- function(rho) {

  wc <- copy(d$W_CRAO)
  wo <- copy(d$W_Other)

  idx <- which(d$W_CRAO > 0 & d$W_Other > 0)

  cross <- rho * sqrt(d$W_CRAO[idx] * d$W_Other[idx])

  wc[idx] <- (d$W_CRAO[idx] - cross) / (1 - rho^2)
  wo[idx] <- (d$W_Other[idx] - cross) / (1 - rho^2)

  w <- d$W_UKB + wc + wo

  beta <- (
    d$W_UKB * d$BETA_UKB +
    wc * d$BETA_CRAO +
    wo * d$BETA_Other
  ) / w

  se <- sqrt(1 / w)
  z <- beta / se

  data.table(
    SNP = d$SNP,
    A1 = d$A1,
    A2 = d$A2,
    BETA = beta,
    SE = se,
    Z = z,
    P = 2 * pnorm(-abs(z)),
    N_studies = d$N_studies
  )
}

############################################################
# 6. Run and save
############################################################

# Standard inverse-variance meta-analysis
res0 <- run_gls(rho = 0)

# LDSC overlap-adjusted GLS
res1 <- run_gls(rho = rho)

fwrite(
  res0,
  file.path(OUT, "subRAO_GLS_uncorrected.tsv"),
  sep = "\t"
)

fwrite(
  res1,
  file.path(OUT, "subRAO_GLS_overlap_corrected.tsv"),
  sep = "\t"
)

############################################################
# 7. Summary
############################################################

cat("\n========== RAO GLS COMPLETE ==========\n")
cat("LDSC intercept:", rho, "\n")
cat("Total SNPs:", nrow(res1), "\n")

print(d[, .N, by = N_studies][order(N_studies)])

cat("GWS SNPs (uncorrected):",
    sum(res0$P < 5e-8), "\n")

cat("GWS SNPs (corrected):",
    sum(res1$P < 5e-8), "\n")

cat("Median SE ratio:",
    median(res1$SE / res0$SE), "\n")

cat("======================================\n")


############################################################
# 8. Overlap correction summary
############################################################

# 1. LDSC cross-trait intercept
ldsc_intercept <- rho

# 2. Median SE ratio
se_ratio <- res1$SE / res0$SE
median_se_ratio <- median(se_ratio, na.rm = TRUE)

# 3. Genome-wide significant SNPs
gws_before <- sum(res0$P < 5e-8, na.rm = TRUE)
gws_after  <- sum(res1$P < 5e-8, na.rm = TRUE)

# Summary table
summary <- data.table(
  LDSC_intercept = ldsc_intercept,
  Median_SE_ratio = median_se_ratio,
  SE_increase_percent = (median_se_ratio - 1) * 100,
  GWS_before = gws_before,
  GWS_after = gws_after
)

print(summary)

# Save
fwrite(
  summary,
  file.path(OUT, "RAO_overlap_correction_summary.tsv"),
  sep = "\t"
)
