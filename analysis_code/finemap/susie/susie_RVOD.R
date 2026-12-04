#!/usr/bin/env Rscript
# Purpose: Fine-map European RVOD loci with SuSiE-RSS.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_EUR_meta_munge.txt: European RVOD variant effects, standard errors, P values and sample sizes.
#   RVOD_EUR_meta.clumped: lead-variant locus anchors.
#   g1000.bed/.bim/.fam: external European GRCh38 LD panel used by PLINK.
# Outputs: Variant PIPs, credible sets, locus summaries and diagnostics under data/SuSiE.
# R dependencies: data.table, susieR.
# Bundled tables contain at most 20 records and demonstrate format only.


library(data.table)
library(susieR)


# ============================================================
# 1. Paths
# ============================================================

# European-ancestry GWAS for fine-mapping
gwas_file <- './code_package/data/GWAS/RVOD_EUR_meta_munge.txt'

# lead variants used only as locus anchors
clump_file <- "./code_package/data/clump/RVOD_EUR_meta.clumped"

# European LD reference
ref <- "./code_package/data/LD_reference/g1000"

plink <- Sys.which("plink")

out_dir <- "./code_package/data/SuSiE"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 2. Read data
# ============================================================

gwas <- fread(gwas_file)

lead <- fread(clump_file)

bim <- fread(
  paste0(ref, ".bim"),
  col.names = c(
    "CHR_ref",
    "SNP",
    "CM",
    "BP_ref",
    "REF_A1",
    "REF_A2"
  )
)


gwas <- unique(
  gwas,
  by = "SNP"
)

bim <- unique(
  bim,
  by = "SNP"
)

setorder(
  lead,
  CHR,
  BP
)


cat(
  "RVOD loci:",
  nrow(lead),
  "\n"
)

cat(
  "susieR version:",
  as.character(packageVersion("susieR")),
  "\n"
)


# ============================================================
# 3. Result containers
# ============================================================

all_pip <- list()

all_cs <- list()

all_cs_summary <- list()

all_locus_summary <- list()

all_kriging <- list()

cs_count <- 0


# ============================================================
# 4. SuSiE-RSS
# ============================================================

for (i in seq_len(nrow(lead))) {

  chr <- lead$CHR[i]

  bp <- lead$BP[i]

  lead_snp <- lead$SNP[i]


  start <- max(
    1,
    bp - 500000
  )

  end <- bp + 500000


  locus <- paste0(
    "chr",
    chr,
    "_",
    lead_snp
  )


  cat("\n============================\n")

  cat(
    i,
    "/",
    nrow(lead),
    ": ",
    locus,
    "\n",
    sep = ""
  )

  cat("============================\n")


  # ----------------------------------------------------------
  # Reference variants within ±500 kb
  # ----------------------------------------------------------

  ref_region <- bim[
    CHR_ref == chr &
    BP_ref >= start &
    BP_ref <= end
  ]


  # ----------------------------------------------------------
  # Match GWAS and LD reference
  # ----------------------------------------------------------

  x <- merge(
    gwas,
    ref_region[
      ,
      .(
        SNP,
        BP_ref,
        REF_A1,
        REF_A2
      )
    ],
    by = "SNP"
  )


  x <- x[
    CHR == chr &
    BP == BP_ref &
    is.finite(BETA) &
    is.finite(SE) &
    SE > 0 &
    is.finite(Z) &
    is.finite(P)
  ]


  # ----------------------------------------------------------
  # Restrict to biallelic A/C/G/T variants
  # ----------------------------------------------------------

  x <- x[
    A1 %in% c("A", "C", "G", "T") &
    A2 %in% c("A", "C", "G", "T") &
    REF_A1 %in% c("A", "C", "G", "T") &
    REF_A2 %in% c("A", "C", "G", "T")
  ]


  # ----------------------------------------------------------
  # Remove strand-ambiguous variants
  # ----------------------------------------------------------

  x <- x[
    !paste0(
      A1,
      A2
    ) %in%
      c(
        "AT",
        "TA",
        "CG",
        "GC"
      )
  ]


  # ----------------------------------------------------------
  # Keep variants with matching alleles
  # ----------------------------------------------------------

  x <- x[
    (
      A1 == REF_A1 &
      A2 == REF_A2
    ) |
    (
      A1 == REF_A2 &
      A2 == REF_A1
    )
  ]


  # ----------------------------------------------------------
  # Align GWAS Z score to LD-reference A1
  # ----------------------------------------------------------

  x[, Z_LD := Z]

  x[
    A1 == REF_A2 &
    A2 == REF_A1,
    Z_LD := -Z
  ]


  cat(
    "Matched variants:",
    nrow(x),
    "\n"
  )


  # ==========================================================
  # 4.1 PLINK LD matrix
  # ==========================================================

  locus_dir <- out_dir

  dir.create(
    locus_dir,
    showWarnings = FALSE
  )


  snp_file <- file.path(
    locus_dir,
    paste0(locus, "_snps.txt")
  )

  ld_prefix <- file.path(
    locus_dir,
    paste0(locus, "_ld")
  )


  fwrite(
    x[, .(SNP)],
    snp_file,
    col.names = FALSE
  )


  cmd <- sprintf(
    paste(
      "%s",
      "--bfile %s",
      "--extract %s",
      "--keep-allele-order",
      "--write-snplist",
      "--r square",
      "--out %s"
    ),
    plink,
    ref,
    snp_file,
    ld_prefix
  )


  status <- system(cmd)

  stopifnot(
    status == 0
  )


  # ----------------------------------------------------------
  # Match variant order with LD matrix
  # ----------------------------------------------------------

  ld <- as.matrix(
    fread(
      paste0(
        ld_prefix,
        ".ld"
      ),
      header = FALSE
    )
  )


  ld_snps <- fread(
    paste0(
      ld_prefix,
      ".snplist"
    ),
    header = FALSE
  )$V1


  x <- x[
    match(
      ld_snps,
      SNP
    )
  ]


  stopifnot(
    identical(
      as.character(ld_snps),
      as.character(x$SNP)
    )
  )


  cat(
    "Variants used for fine-mapping:",
    nrow(x),
    "\n"
  )


  # ==========================================================
  # 4.2 SNP-level sample-size summary
  #
  # N is used only for QC.
  # It is not supplied to susie_rss because N represents
  # total sample size rather than case-control effective N.
  # ==========================================================

  N_min <- min(
    x$N,
    na.rm = TRUE
  )

  N_median <- median(
    x$N,
    na.rm = TRUE
  )

  N_max <- max(
    x$N,
    na.rm = TRUE
  )

  N_min_max_ratio <- N_min / N_max


  # ==========================================================
  # 4.3 LD-summary-statistic consistency diagnostics
  # ==========================================================

  ld_mismatch_s <- estimate_s_rss(
    z = x$Z_LD,
    R = ld
  )


  kriging <- kriging_rss(
    z = x$Z_LD,
    R = ld,
    s = ld_mismatch_s
  )


  kriging_result <- as.data.table(
    kriging$conditional_dist
  )


  setnames(
    kriging_result,
    "z",
    "Z_LD"
  )


  kriging_result[
    ,
    `:=`(
      locus = locus,
      lead_SNP = lead_snp,
      SNP = x$SNP,
      possible_allele_switch =
        logLR > 2 &
        abs(Z_LD) > 2
    )
  ]


  setcolorder(
    kriging_result,
    c(
      "locus",
      "lead_SNP",
      "SNP",
      "Z_LD",
      "condmean",
      "condvar",
      "z_std_diff",
      "logLR",
      "possible_allele_switch"
    )
  )


  all_kriging[[i]] <- kriging_result


  cat(
    "LD mismatch s:",
    ld_mismatch_s,
    "\n"
  )

  cat(
    "Possible allele switches:",
    sum(
      kriging_result$possible_allele_switch
    ),
    "\n"
  )


  # ==========================================================
  # 4.4 SuSiE-RSS
  # Effective sample size for the five-cohort EUR meta-analysis
  # N_eff = sum(4 * N_case * N_control / (N_case + N_control))
  # Used as an approximation for the case-control meta-analysis
  # ==========================================================
  N_eff_meta <- 79591

  fit <- susie_rss(
    z = x$Z_LD,
    R = ld,
    L = 10,
    n = N_eff_meta,
    coverage = 0.95,
    min_abs_corr = 0.5,
    estimate_residual_variance = FALSE,
    max_iter = 50,
    tol = 1e-4
  )


  cat(
    "Converged:",
    fit$converged,
    "\n"
  )

  cat(
    "Iterations:",
    fit$niter,
    "\n"
  )

  cat(
    "Credible sets:",
    length(
      fit$sets$cs
    ),
    "\n"
  )


  saveRDS(
    fit,
    file.path(
      locus_dir,
      paste0(locus, "_susie_fit.rds")
    )
  )


  # ==========================================================
  # 4.5 Variant-level PIP
  # ==========================================================

  pip <- x[
    ,
    .(
      locus = locus,
      lead_SNP = lead_snp,
      SNP,
      CHR,
      BP,
      A1,
      A2,
      BETA,
      SE,
      Z,
      P,
      N,
      PIP = fit$pip
    )
  ]


  all_pip[[i]] <- pip


  # ==========================================================
  # 4.6 Credible sets
  # ==========================================================

  for (k in seq_along(fit$sets$cs)) {

    cs_count <- cs_count + 1

    idx <- fit$sets$cs[[k]]


    cs <- data.table(
      locus = locus,
      lead_SNP = lead_snp,
      CS = paste0(
        "CS",
        k
      ),
      SuSiE_component = fit$sets$cs_index[k],
      SNP = x$SNP[idx],
      CHR = x$CHR[idx],
      BP = x$BP[idx],
      PIP = fit$pip[idx]
    )


    all_cs[[cs_count]] <- cs


    purity <- fit$sets$purity[
      k,
    ]


    top_idx <- idx[
      which.max(
        fit$pip[idx]
      )
    ]


    cs_summary <- data.table(
      locus = locus,
      lead_SNP = lead_snp,
      CS = paste0(
        "CS",
        k
      ),
      SuSiE_component = fit$sets$cs_index[k],
      CS_size = length(idx),
      CS_coverage = fit$sets$coverage[k],
      top_SNP = x$SNP[top_idx],
      max_PIP = fit$pip[top_idx],
      min_abs_corr = purity[
        "min.abs.corr"
      ],
      mean_abs_corr = purity[
        "mean.abs.corr"
      ],
      median_abs_corr = purity[
        "median.abs.corr"
      ]
    )


    all_cs_summary[[cs_count]] <- cs_summary
  }


  # ==========================================================
  # 4.7 Locus summary
  # ==========================================================

  all_locus_summary[[i]] <- data.table(
    locus = locus,
    lead_SNP = lead_snp,
    CHR = chr,
    lead_BP = bp,
    region_start = start,
    region_end = end,
    n_variants = nrow(x),
    converged = fit$converged,
    n_iterations = fit$niter,
    n_credible_sets = length(
      fit$sets$cs
    ),
    LD_mismatch_s = ld_mismatch_s,
    possible_allele_switches = sum(
      kriging_result$possible_allele_switch
    ),
    N_min = N_min,
    N_median = N_median,
    N_max = N_max,
    N_min_max_ratio = N_min_max_ratio
  )


  rm(
    x,
    ld,
    fit,
    kriging,
    kriging_result
  )

  gc()
}


# ============================================================
# 5. Combine results
# ============================================================

pip_result <- rbindlist(
  all_pip,
  fill = TRUE
)

cs_result <- rbindlist(
  all_cs,
  fill = TRUE
)

cs_summary_result <- rbindlist(
  all_cs_summary,
  fill = TRUE
)

locus_summary_result <- rbindlist(
  all_locus_summary,
  fill = TRUE
)

kriging_result <- rbindlist(
  all_kriging,
  fill = TRUE
)


# ============================================================
# 6. Output
# ============================================================

fwrite(
  pip_result,
  file.path(
    out_dir,
    "RVOD_SuSiE_PIP.txt"
  ),
  sep = "\t"
)


fwrite(
  cs_result,
  file.path(
    out_dir,
    "RVOD_SuSiE_credible_sets.txt"
  ),
  sep = "\t"
)


fwrite(
  cs_summary_result,
  file.path(
    out_dir,
    "RVOD_SuSiE_credible_set_summary.txt"
  ),
  sep = "\t"
)


fwrite(
  locus_summary_result,
  file.path(
    out_dir,
    "RVOD_SuSiE_locus_summary.txt"
  ),
  sep = "\t"
)


fwrite(
  kriging_result,
  file.path(
    out_dir,
    "RVOD_SuSiE_kriging_diagnostics.txt"
  ),
  sep = "\t"
)


cat(
  "\nRVOD SuSiE-RSS finished!\n"
)
