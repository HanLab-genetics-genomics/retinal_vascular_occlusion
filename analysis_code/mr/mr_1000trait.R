#!/usr/bin/env Rscript
# Purpose: Run bidirectional two-sample Mendelian randomization for retinal traits.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_EUR_meta, subRVO and subRAO harmonized GWAS: retinal effects, alleles, P values and sample sizes.
#   filelist.txt and traits/: external GWAS; eight additional GRCh38 traits are listed below.
#   g1000.bed/.bim/.fam: external European GRCh38 LD panel used for PLINK clumping.
# Outputs: MR estimates, sensitivity analyses, errors and checkpoints under data/MR.
# R dependencies: TwoSampleMR, data.table.
# Bundled tables contain at most 20 records and demonstrate format only.

library(data.table)
library(TwoSampleMR)

# Keep one R/data.table thread in the first optimization stage.
data.table::setDTthreads(1L)

# For pilot: MR_MAX_TRAITS=10 Rscript ./code_package/analysis_code/mr/mr_1000trait.R
MAX_TRAITS <- as.integer(Sys.getenv("MR_MAX_TRAITS", "0"))

# ============================================================
# 1. Paths and parameters
# ============================================================
retinal_files <- c(
  RVOD = "./code_package/data/GWAS/RVOD_EUR_meta_munge.txt",
  RVO  = "./code_package/data/GWAS/subRVO_meta_munge.txt",
  RAO  = "./code_package/data/GWAS/subRAO_meta_munge.txt"
)
trait_dir <- "./code_package/data/GWAS_traits"
filelist <-
  "./code_package/data/ldsc_trait_list/filelist.txt"
out_dir <-
  "./code_package/data/MR"
checkpoint_dir <-
  "./code_package/data/MR_checkpoints"
ld_ref <-
  "./code_package/data/LD_reference/g1000"
plink <-
  Sys.which("plink")
P_THRESHOLD <- 5e-8
CLUMP_KB <- 10000
CLUMP_R2 <- 0.001
HARMONISE_ACTION <- 3
STANDARD_ALLELES <- c("A", "C", "G", "T")
RETINAL_COLS <- c(
  "SNP", "CHR", "BP", "A1", "A2",
  "BETA", "SE", "P", "N"
)
EXTERNAL_COLS <- c(
  "CHR", "POS", "REF", "ALT",
  "BETA", "SE", "P", "AAF", "N"
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
# ============================================================
# 2. Helper functions
# ============================================================
normalise_chr <- function(x) {
  gsub("^chr", "", as.character(x), ignore.case = TRUE)
}
make_key <- function(chr, pos, a1, a2) {
  a1 <- toupper(as.character(a1))
  a2 <- toupper(as.character(a2))
  paste(
    normalise_chr(chr),
    pos,
    pmin(a1, a2),
    pmax(a1, a2),
    sep = ":"
  )
}
trait_name <- function(x) {
  x <- basename(x)
  x <- sub(
    "\\.EUR\\.gwama\\.sumstats\\.txt\\.gz$",
    "",
    x
  )
  sub(
    "\\.(txt|tsv)(\\.gz)?$",
    "",
    x,
    ignore.case = TRUE
  )
}
checkpoint_path <- function(i, trait) {
  trait <- substr(
    gsub("[^A-Za-z0-9._-]+", "_", trait),
    1,
    150
  )
  file.path(
    checkpoint_dir,
    sprintf("%04d_%s.rds", i, trait)
  )
}
# ============================================================
# 3. External trait list
# ============================================================
files <- unique(trimws(readLines(filelist)))
files <- files[nzchar(files)]
new_trait_dir <-
  "./code_package/data/GWAS_additional"
new_files <- file.path(
  new_trait_dir,
  c(
    "Cardioembolic_stroke.EUR.gwama.sumstats.txt.gz",
    "Large_artery_stroke.EUR.gwama.sumstats.txt.gz",
    "Small_vessel_stroke.EUR.gwama.sumstats.txt.gz",
    "Lacunar_stroke.EUR.gwama.sumstats.txt.gz",
    "Pulse_pressure.EUR.gwama.sumstats.txt.gz",
    "Vertical_cup_to_disc_ratio_VCDR.EUR.gwama.sumstats.txt.gz",
    "White_matter_hyperintensity_WMH.EUR.gwama.sumstats.txt.gz",
    "Intraocular_pressure_IOPcc.EUR.gwama.sumstats.txt.gz"
  )
)
files <- c(
  files,
  new_files
)
external_paths <- fifelse(
  grepl("^/", files),
  files,
  file.path(trait_dir, files)
)
stopifnot(length(files) == 864)
stopifnot(all(file.exists(external_paths)))
n_traits <- length(files)
if (!is.na(MAX_TRAITS) && MAX_TRAITS > 0L) {
  files <- files[seq_len(min(MAX_TRAITS, n_traits))]
  external_paths <- external_paths[seq_along(files)]
  n_traits <- length(files)
}
cat("External traits:", n_traits, "\n")
# ============================================================
# 4. EUR LD reference
# ============================================================
ld_map <- fread(
  paste0(ld_ref, ".bim"),
  header = FALSE,
  select = c(1, 2, 4, 5, 6),
  col.names = c(
    "CHR", "LD_RSID", "BP", "A1", "A2"
  )
)
ld_map[, `:=`(
  CHR = normalise_chr(CHR),
  LD_RSID = as.character(LD_RSID),
  BP = as.numeric(BP),
  A1 = toupper(A1),
  A2 = toupper(A2)
)]
ld_map <- ld_map[
  A1 %chin% STANDARD_ALLELES &
  A2 %chin% STANDARD_ALLELES
]
ld_map[, KEY := make_key(CHR, BP, A1, A2)]
ld_map <- unique(
  ld_map[, .(KEY, LD_RSID)],
  by = "KEY"
)
setkey(ld_map, KEY)
map_to_ld <- function(dat) {
  merge(
    dat,
    ld_map,
    by = "KEY",
    all = FALSE,
    sort = FALSE
  )
}
# ============================================================
# 5. PLINK clumping
# ============================================================
clump_iv <- function(dat, label) {
  x <- copy(dat)[
    P < P_THRESHOLD &
    !is.na(LD_RSID)
  ]
  setorder(x, P)
  x <- unique(x, by = "LD_RSID")
  if (nrow(x) <= 1L) {
    return(x)
  }
  prefix <- tempfile("mr_clump_")
  assoc_file <- paste0(prefix, ".txt")
  out_file <- paste0(prefix, ".clumped")
  on.exit(
    unlink(
      Sys.glob(paste0(prefix, "*")),
      force = TRUE
    ),
    add = TRUE
  )
  fwrite(
    x[, .(SNP = LD_RSID, P)],
    assoc_file,
    sep = "\t"
  )
  status <- system2(
    plink,
    args = c(
      "--bfile", ld_ref,
      "--clump", assoc_file,
      "--clump-snp-field", "SNP",
      "--clump-field", "P",
      "--clump-kb", CLUMP_KB,
      "--clump-r2", CLUMP_R2,
      "--clump-p1", "1",
      "--out", prefix
    ),
    stdout = FALSE,
    stderr = FALSE
  )
  if (status != 0L || !file.exists(out_file)) {
    stop("PLINK clumping failed: ", label)
  }
  keep <- fread(
    out_file,
    select = "SNP"
  )$SNP
  x[LD_RSID %chin% keep]
}
# ============================================================
# 6. Read retinal GWAS
# ============================================================
read_retinal <- function(path) {
  dat <- fread(
    path,
    select = RETINAL_COLS
  )
  dat[, `:=`(
    SNP = as.character(SNP),
    CHR = normalise_chr(CHR),
    BP = as.numeric(BP),
    A1 = toupper(A1),
    A2 = toupper(A2),
    BETA = as.numeric(BETA),
    SE = as.numeric(SE),
    P = as.numeric(P),
    N = as.numeric(N)
  )]
  dat <- dat[
    A1 %chin% STANDARD_ALLELES &
    A2 %chin% STANDARD_ALLELES &
    is.finite(BP) &
    BP > 0 &
    is.finite(BETA) &
    is.finite(SE) &
    SE > 0 &
    is.finite(P) &
    P > 0 &
    P <= 1
  ]
  setorder(dat, P)
  dat <- unique(dat, by = "SNP")
  dat[, `:=`(
    POS = BP,
    EA = A1,
    OA = A2,
    EAF = NA_real_,
    KEY = make_key(CHR, BP, A1, A2)
  )]
  setindex(dat, KEY)
  dat
}
# ============================================================
# 7. Read external GWAS
# ============================================================
read_external <- function(path) {
  dat <- fread(
    path,
    select = EXTERNAL_COLS
  )
  dat[, `:=`(
    CHR = normalise_chr(CHR),
    POS = as.numeric(POS),
    REF = toupper(REF),
    ALT = toupper(ALT),
    BETA = as.numeric(BETA),
    SE = as.numeric(SE),
    P = as.numeric(P),
    AAF = as.numeric(AAF),
    N = as.numeric(N)
  )]
  dat <- dat[
    REF %chin% STANDARD_ALLELES &
    ALT %chin% STANDARD_ALLELES &
    is.finite(POS) &
    POS > 0 &
    is.finite(BETA) &
    is.finite(SE) &
    SE > 0 &
    is.finite(P) &
    P > 0 &
    P <= 1
  ]
  # External GWAS:
  # ALT = effect allele
  # AAF = ALT allele frequency
  dat[, `:=`(
    EA = ALT,
    OA = REF,
    EAF = fifelse(
      is.finite(AAF) &
      AAF >= 0 &
      AAF <= 1,
      AAF,
      NA_real_
    ),
    KEY = make_key(
      CHR,
      POS,
      ALT,
      REF
    )
  )]
  setorder(dat, P)
  dat <- unique(dat, by = "KEY")
  setindex(dat, KEY)
  dat
}
retinal_data <- lapply(
  retinal_files,
  read_retinal
)
# ============================================================
# 8. Pre-clump retinal instruments
# ============================================================
retinal_iv <- list()
retinal_iv_summary <- list()
for (rt in names(retinal_data)) {
  candidates <- retinal_data[[rt]][
    P < P_THRESHOLD
  ]
  mapped <- map_to_ld(candidates)
  iv <- clump_iv(
    mapped,
    rt
  )
  iv[, SNP := LD_RSID]
  retinal_iv[[rt]] <- iv
  retinal_iv_summary[[rt]] <- data.table(
    retinal_trait = rt,
    n_candidate = nrow(candidates),
    n_ref_mapped = nrow(mapped),
    n_clumped = nrow(iv)
  )
}
retinal_iv_summary <- rbindlist(
  retinal_iv_summary
)
fwrite(
  retinal_iv_summary,
  file.path(
    out_dir,
    "retinal_IV_summary.tsv"
  ),
  sep = "\t"
)
cat("\nRetinal IV summary:\n")
print(retinal_iv_summary)
# ============================================================
# 9. TwoSampleMR formatting
# ============================================================
format_mr <- function(
  dat,
  type,
  phenotype
) {
  x <- data.frame(
    SNP = dat$SNP,
    BETA = dat$BETA,
    SE = dat$SE,
    EA = dat$EA,
    OA = dat$OA,
    EAF = dat$EAF,
    P = dat$P,
    N = dat$N,
    phenotype = phenotype
  )
  format_data(
    x,
    type = type,
    snp_col = "SNP",
    beta_col = "BETA",
    se_col = "SE",
    effect_allele_col = "EA",
    other_allele_col = "OA",
    eaf_col = "EAF",
    pval_col = "P",
    samplesize_col = "N",
    phenotype_col = "phenotype"
  )
}
# ============================================================
# 10. Run one MR method
# ============================================================
# Single mr() call handles the complete requested method list.

# ============================================================
# 11. Run one MR pair
# ============================================================
run_mr <- function(
  exposure_iv,
  outcome,
  exposure_name,
  outcome_name,
  retinal_trait,
  external_trait,
  direction,
  n_candidate,
  n_ref_mapped,
  n_clumped
) {
  if (nrow(exposure_iv) == 0L) {
    stop(
      "No independent genome-wide significant instruments."
    )
  }
  common <- intersect(
    exposure_iv$SNP,
    outcome$SNP
  )
  if (length(common) == 0L) {
    stop(
      "No instruments available in outcome GWAS."
    )
  }
  exposure_iv <- unique(
    exposure_iv[
      SNP %chin% common
    ],
    by = "SNP"
  )
  outcome <- unique(
    outcome[
      SNP %chin% common
    ],
    by = "SNP"
  )
  # Harmonisation
  harm <- harmonise_data(
    format_mr(
      exposure_iv,
      "exposure",
      exposure_name
    ),
    format_mr(
      outcome,
      "outcome",
      outcome_name
    ),
    action = HARMONISE_ACTION
  )
  harm <- harm[
    harm$mr_keep %in% TRUE,
    ,
    drop = FALSE
  ]
  if (nrow(harm) == 0L) {
    stop(
      "No instruments remained after harmonisation."
    )
  }
  k <- nrow(harm)
  F_stat <- (
    harm$beta.exposure /
    harm$se.exposure
  )^2
  # ----------------------------------------------------------
  # MR methods
  # ----------------------------------------------------------
  if (k == 1L) {
    methods <- "mr_wald_ratio"
  } else if (k == 2L) {
    methods <- "mr_ivw"
  } else {
    methods <- c(
      "mr_ivw",
      "mr_weighted_median",
      "mr_egger_regression",
      "mr_simple_mode",
      "mr_weighted_mode"
    )
  }
  # IMPORTANT:
  # Each method is run separately.
  res <- as.data.table(
    TwoSampleMR::mr(harm, method_list = methods)
  )[, .(method, nsnp, b, se, pval)]

  # ----------------------------------------------------------
  # Heterogeneity
  # ----------------------------------------------------------
  Q_ivw <- NA_real_
  Q_pval_ivw <- NA_real_
  Q_egger <- NA_real_
  Q_pval_egger <- NA_real_
  egger_intercept <- NA_real_
  egger_intercept_se <- NA_real_
  egger_intercept_pval <- NA_real_
  if (k >= 2L) {
    h <- as.data.table(
      mr_heterogeneity(
        harm,
        method_list = "mr_ivw"
      )
    )
    Q_ivw <- h$Q[1]
    Q_pval_ivw <- h$Q_pval[1]
  }
  if (k >= 3L) {
    h <- as.data.table(
      mr_heterogeneity(
        harm,
        method_list = "mr_egger_regression"
      )
    )
    Q_egger <- h$Q[1]
    Q_pval_egger <- h$Q_pval[1]
    p <- as.data.table(
      mr_pleiotropy_test(
        harm
      )
    )
    egger_intercept <-
      p$egger_intercept[1]
    egger_intercept_se <-
      p$se[1]
    egger_intercept_pval <-
      p$pval[1]
  }
  # ----------------------------------------------------------
  # Add metadata
  # ----------------------------------------------------------
  res[, `:=`(
    retinal_trait = retinal_trait,
    external_trait = external_trait,
    direction = direction,
    OR = if (direction == "trait_to_retinal") {
      exp(b)
    } else {
      NA_real_
    },
    OR_l95 = if (direction == "trait_to_retinal") {
      exp(b - 1.96 * se)
    } else {
      NA_real_
    },
    OR_u95 = if (direction == "trait_to_retinal") {
      exp(b + 1.96 * se)
    } else {
      NA_real_
    },
    n_candidate = as.integer(n_candidate),
    n_ref_mapped = as.integer(n_ref_mapped),
    n_clumped = as.integer(n_clumped),
    n_outcome_mapped =
      as.integer(length(common)),
    n_harmonised =
      as.integer(k),
    mean_F =
      mean(F_stat),
    min_F =
      min(F_stat),
    n_F_lt10 =
      as.integer(
        sum(F_stat < 10)
      ),
    Q_ivw = Q_ivw,
    Q_pval_ivw = Q_pval_ivw,
    Q_egger = Q_egger,
    Q_pval_egger = Q_pval_egger,
    egger_intercept =
      egger_intercept,
    egger_intercept_se =
      egger_intercept_se,
    egger_intercept_pval =
      egger_intercept_pval,
    error = NA_character_
  )]
  setcolorder(
    res,
    c(
      "retinal_trait",
      "external_trait",
      "direction",
      "method",
      "nsnp",
      "b",
      "se",
      "pval",
      "OR",
      "OR_l95",
      "OR_u95",
      "n_candidate",
      "n_ref_mapped",
      "n_clumped",
      "n_outcome_mapped",
      "n_harmonised",
      "mean_F",
      "min_F",
      "n_F_lt10",
      "Q_ivw",
      "Q_pval_ivw",
      "Q_egger",
      "Q_pval_egger",
      "egger_intercept",
      "egger_intercept_se",
      "egger_intercept_pval",
      "error"
    )
  )
  res
}
# ============================================================
# 12. Safe MR wrapper
# ============================================================
safe_mr <- function(...) {
  args <- list(...)
  tryCatch(
    do.call(
      run_mr,
      args
    ),
    error = function(e) {
      data.table(
        retinal_trait =
          args$retinal_trait,
        external_trait =
          args$external_trait,
        direction =
          args$direction,
        method = NA_character_,
        nsnp = NA_integer_,
        b = NA_real_,
        se = NA_real_,
        pval = NA_real_,
        OR = NA_real_,
        OR_l95 = NA_real_,
        OR_u95 = NA_real_,
        n_candidate =
          as.integer(args$n_candidate),
        n_ref_mapped =
          as.integer(args$n_ref_mapped),
        n_clumped =
          as.integer(args$n_clumped),
        n_outcome_mapped =
          NA_integer_,
        n_harmonised =
          NA_integer_,
        mean_F = NA_real_,
        min_F = NA_real_,
        n_F_lt10 = NA_integer_,
        Q_ivw = NA_real_,
        Q_pval_ivw = NA_real_,
        Q_egger = NA_real_,
        Q_pval_egger = NA_real_,
        egger_intercept = NA_real_,
        egger_intercept_se = NA_real_,
        egger_intercept_pval = NA_real_,
        error =
          conditionMessage(e)
      )
    }
  )
}
# ============================================================
# 13. Process one external trait
#
# Analysis order:
#
#   A. External -> retinal
#   B. Retinal  -> external
#
# ============================================================
process_trait <- function(
  path,
  trait
) {
  start_time <- proc.time()[["elapsed"]]
  dat <- read_external(path)
  read_time <- proc.time()[["elapsed"]]
  out <- list()
  z <- 0L
  # ==========================================================
  # A. External -> retinal
  #
  # External significant SNPs
  #        ↓
  # 1000G mapping
  #        ↓
  # LD clumping
  #        ↓
  # extract retinal outcome
  #        ↓
  # harmonisation
  #        ↓
  # MR
  # ==========================================================
  external_gws <- dat[
    P < P_THRESHOLD
  ]
  external_ref <- map_to_ld(
    external_gws
  )
  external_iv <- clump_iv(
    external_ref,
    trait
  )
  external_iv[, SNP := LD_RSID]
  clump_time <- proc.time()[["elapsed"]]
  for (rt in names(retinal_data)) {
    # Indexed small-key lookup instead of full-GWAS merge.
    iv_keys <- unique(external_iv[, .(KEY, SNP)], by = "KEY")
    retinal_outcome <- retinal_data[[rt]][
      iv_keys,
      on = "KEY",
      nomatch = 0L,
      .(KEY, SNP = i.SNP, BETA, SE, EA, OA, EAF, P, N)
    ]

    z <- z + 1L
    out[[z]] <- safe_mr(
      exposure_iv = external_iv,
      outcome = retinal_outcome,
      exposure_name = trait,
      outcome_name = rt,
      retinal_trait = rt,
      external_trait = trait,
      direction = "trait_to_retinal",
      n_candidate =
        nrow(external_gws),
      n_ref_mapped =
        nrow(external_ref),
      n_clumped =
        nrow(external_iv)
    )
  }
  # ==========================================================
  forward_time <- proc.time()[["elapsed"]]

  # B. Retinal -> external
  # ==========================================================
  for (rt in names(retinal_data)) {
    iv <- retinal_iv[[rt]]
    s <- retinal_iv_summary[
      retinal_trait == rt
    ]
    # Indexed small-key lookup; retain failure recording for empty IVs.
    iv_keys <- unique(iv[, .(KEY, SNP)], by = "KEY")
    outcome <- dat[
      iv_keys,
      on = "KEY",
      nomatch = 0L,
      .(KEY, SNP = i.SNP, BETA, SE, EA, OA, EAF, P, N)
    ]

    z <- z + 1L
    out[[z]] <- safe_mr(
      exposure_iv = iv,
      outcome = outcome,
      exposure_name = rt,
      outcome_name = trait,
      retinal_trait = rt,
      external_trait = trait,
      direction = "retinal_to_trait",
      n_candidate =
        s$n_candidate,
      n_ref_mapped =
        s$n_ref_mapped,
      n_clumped =
        s$n_clumped
    )
  }
  end_time <- proc.time()[["elapsed"]]
  cat(sprintf(
    "[TIMING] %s read=%.2fs instruments_clump=%.2fs forward=%.2fs reverse=%.2fs total=%.2fs\n",
    trait, read_time-start_time, clump_time-read_time,
    forward_time-clump_time, end_time-forward_time, end_time-start_time
  ))
  rbindlist(out, fill = TRUE)
}
# ============================================================
# 14. Main loop
# ============================================================
for (i in seq_along(files)) {
  trait <- trait_name(
    files[i]
  )
  cp <- checkpoint_path(
    i,
    trait
  )
  if (file.exists(cp)) {
    cat(
      "[",
      i,
      "/",
      n_traits,
      "] ",
      trait,
      " -- done, skip\n",
      sep = ""
    )
    next
  }
  cat(
    "[",
    i,
    "/",
    n_traits,
    "] ",
    trait,
    "\n",
    sep = ""
  )
  result <- tryCatch(
    process_trait(
      external_paths[i],
      trait
    ),
    error = function(e) {
      CJ(
        retinal_trait =
          names(retinal_data),
        direction = c(
          "trait_to_retinal",
          "retinal_to_trait"
        ),
        unique = TRUE
      )[
        ,
        `:=`(
          external_trait = trait,
          method = NA_character_,
          error = conditionMessage(e)
        )
      ]
    }
  )
  tmp <- paste0(
    cp,
    ".tmp"
  )
  saveRDS(
    result,
    tmp
  )
  file.rename(
    tmp,
    cp
  )
  rm(result)
  if (i %% 20L == 0L) gc(verbose = FALSE)
}
# ============================================================
# 15. Combine checkpoints
# ============================================================
checkpoint_files <- vapply(
  seq_along(files),
  function(i) {
    checkpoint_path(
      i,
      trait_name(files[i])
    )
  },
  character(1)
)
stopifnot(
  all(
    file.exists(
      checkpoint_files
    )
  )
)
mr_all <- rbindlist(
  lapply(
    checkpoint_files,
    readRDS
  ),
  fill = TRUE
)
# ============================================================
# 16. Successful / failed analyses
# ============================================================
failed <- unique(
  mr_all[
    !is.na(error),
    .(
      retinal_trait,
      external_trait,
      direction,
      error
    )
  ]
)
mr_results <- mr_all[
  is.na(error)
]
# ============================================================
# 17. Primary MR
#
# 1 SNP   -> Wald ratio
# >=2 SNP -> IVW
# ============================================================
primary <- mr_results[
  (
    nsnp == 1L &
    grepl(
      "Wald ratio",
      method,
      ignore.case = TRUE
    )
  )
  |
  (
    nsnp >= 2L &
    grepl(
      "Inverse variance weighted",
      method,
      ignore.case = TRUE
    )
  )
]
# ============================================================
# 18. FDR
# ============================================================
primary[
  ,
  FDR := p.adjust(
    pval,
    method = "BH"
  ),
  by = .(
    retinal_trait,
    direction
  )
]
primary[
  ,
  FDR_significant :=
    FDR < 0.05
]
primary[
  ,
  nominal :=
    pval < 0.05
]
primary[
  ,
  n_FDR_tests := .N,
  by = .(
    retinal_trait,
    direction
  )
]
setorder(
  primary,
  retinal_trait,
  direction,
  pval
)
fdr_significant <- primary[
  FDR_significant == TRUE
]
# ============================================================
# 19. Save results
# ============================================================
setorder(
  mr_results,
  retinal_trait,
  direction,
  external_trait,
  pval
)
setorder(
  fdr_significant,
  retinal_trait,
  direction,
  FDR,
  pval
)
setorder(
  failed,
  retinal_trait,
  direction,
  external_trait
)
fwrite(
  mr_results,
  file.path(
    out_dir,
    "MR_all_methods.tsv"
  ),
  sep = "\t",
  na = "NA",
  quote = FALSE
)
fwrite(
  primary,
  file.path(
    out_dir,
    "MR_primary.tsv"
  ),
  sep = "\t",
  na = "NA",
  quote = FALSE
)
fwrite(
  fdr_significant,
  file.path(
    out_dir,
    "MR_FDR_significant.tsv"
  ),
  sep = "\t",
  na = "NA",
  quote = FALSE
)
fwrite(
  failed,
  file.path(
    out_dir,
    "MR_failed.tsv"
  ),
  sep = "\t",
  na = "NA",
  quote = FALSE
)
# ============================================================
# 20. Final QC
# ============================================================
cat("\n====================================================\n")
cat("MR completed\n")
cat("====================================================\n")
cat(
  "External traits:",
  n_traits,
  "\n"
)
cat(
  "All-method MR rows:",
  nrow(mr_results),
  "\n"
)
cat(
  "Primary MR tests:",
  nrow(primary),
  "\n"
)
cat(
  "FDR-significant tests:",
  nrow(fdr_significant),
  "\n"
)
cat(
  "Failed/skipped MR pairs:",
  nrow(failed),
  "\n\n"
)
cat("Primary MR counts:\n")
print(
  primary[
    ,
    .N,
    by = .(
      retinal_trait,
      direction
    )
  ][
    order(
      direction,
      retinal_trait
    )
  ]
)
cat("\nMR method counts:\n")
print(
  mr_results[
    ,
    .N,
    by = .(
      retinal_trait,
      direction,
      method
    )
  ][
    order(
      direction,
      retinal_trait,
      method
    )
  ]
)
cat("\nFailure reasons:\n")
print(
  failed[
    ,
    .N,
    by = .(
      retinal_trait,
      direction,
      error
    )
  ][
    order(
      direction,
      retinal_trait,
      -N
    )
  ]
)
cat("\nFDR-significant results:\n")
print(
  fdr_significant[
    ,
    .N,
    by = .(
      retinal_trait,
      direction
    )
  ][
    order(
      direction,
      retinal_trait
    )
  ]
)
cat("\nDone.\n")
