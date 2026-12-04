# Purpose: Run MRlap sensitivity analyses with sample-overlap correction.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   Retinal and external GWAS/file lists: variant effects and sample sizes; eight additional traits are listed below.
#   g1000.bed/.bim/.fam: external European GRCh38 LD panel; eur_w_ld_chr/: LDSC reference weights.
#   w_hm3.snplist: HapMap3 SNP list; MR_primary.tsv: full phenotype annotation source for aggregate mode.
#   Prepared RDS files and manifest.tsv are generated in prepare mode and consumed by pilot/array modes.
# Outputs: Prepared inputs, pair results and aggregated MRlap summaries under data/MRlap.
# R dependencies: MRlap, data.table, stringi.
# Bundled tables contain at most 20 records and demonstrate format only.


suppressPackageStartupMessages({
  library(stringi)
  library(data.table)
  library(MRlap)
})

setDTthreads(2L)


############################################################
# 1. Settings
############################################################

BASE <- "./code_package"
OUT  <- file.path(BASE, "data/MRlap")

MODE <- Sys.getenv("MR_MODE", "pilot")
TASK_ID <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))

RETINAL_ORDER <- c("RVOD", "RVO", "RAO")

P_THRESHOLD <- 5e-8
CLUMP_KB <- 10000
CLUMP_R2 <- 0.001
MR_REVERSE <- 0.001

PLINK <- Sys.which("plink")

LD_REF <- paste0(
  "./code_package/data/LD_reference/",
  "g1000"
)

LDSC_DIR <- "./code_package/data/LDSC_reference"

HM3_FILE <- file.path(
  LDSC_DIR, "w_hm3.snplist"
)

FILELIST <- file.path(
  BASE,
  "data/ldsc_traits/filelist.txt"
)

TRAIT_DIR <- "./code_package/data/GWAS_traits"

PREP_DIR <- file.path(BASE, "data/MRlap_prepared")
RUN_DIR <- file.path(BASE, "data/MRlap_runs")
PAIR_DIR <- file.path(BASE, "data/MRlap_pair_results")
PILOT_DIR <- file.path(BASE, "data/MRlap_pilot")

for (p in c(
  OUT, PREP_DIR, RUN_DIR, PAIR_DIR, PILOT_DIR
)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

retinal_files <- c(
  RVOD = file.path(
    BASE,
    "data/GWAS/RVOD_EUR_meta_munge.txt"
  ),
  RVO = file.path(
    BASE,
    "data/GWAS/subRVO_meta_munge.txt"
  ),
  RAO = file.path(
    BASE,
    "data/GWAS/subRAO_meta_munge.txt"
  )
)

############################################################
# 2. Helper functions
############################################################

key_of <- function(chr, pos, a1, a2) {
  a1 <- toupper(as.character(a1))
  a2 <- toupper(as.character(a2))

  paste(
    sub("^chr", "", as.character(chr), ignore.case = TRUE),
    pos,
    pmin(a1, a2),
    pmax(a1, a2),
    sep = ":"
  )
}

valid_base <- function(x) {
  x %chin% c("A", "C", "G", "T")
}

GWS_Z <- qnorm(
  P_THRESHOLD / 2,
  lower.tail = FALSE
)

############################################################
# 3. Create GWAS manifest
############################################################

make_manifest <- function() {

  entries <- unique(trimws(readLines(FILELIST)))
  entries <- entries[nzchar(entries)]

  files <- ifelse(
    grepl("^/", entries),
    entries,
    file.path(TRAIT_DIR, entries)
  )

  extra_names <- c(
    "Cardioembolic_stroke",
    "Large_artery_stroke",
    "Small_vessel_stroke",
    "Lacunar_stroke",
    "Pulse_pressure",
    "Vertical_cup_to_disc_ratio_VCDR",
    "White_matter_hyperintensity_WMH",
    "Intraocular_pressure_IOPcc"
  )

  extra <- file.path(
    BASE,
    "data/GWAS_additional",
    paste0(
      extra_names,
      ".EUR.gwama.sumstats.txt.gz"
    )
  )

  files <- unique(c(files, extra))

  trait_names <- basename(files)

  trait_names <- sub(
    "\\.EUR\\.gwama\\.sumstats\\.txt\\.gz$",
    "",
    trait_names
  )

  trait_names <- sub(
    "\\.(txt|tsv)(\\.gz)?$",
    "",
    trait_names,
    ignore.case = TRUE
  )

  trait_names <- make.unique(trait_names)

  manifest <- data.table(
    index = seq_along(files),
    external_trait = trait_names,
    file = files
  )

  stopifnot(all(file.exists(files)))

  fwrite(
    manifest,
    file.path(OUT, "manifest.tsv"),
    sep = "\t"
  )

  manifest
}

############################################################
# 4. Prepare hg38 SNP reference
############################################################

prepare_reference <- function() {

  cat("\nPreparing hg38 SNP reference...\n")

  bim <- fread(
    paste0(LD_REF, ".bim"),
    header = FALSE,
    select = c(1, 2, 4, 5, 6),
    col.names = c(
      "CHR", "SNP", "POS", "A1", "A2"
    )
  )

  bim[, `:=`(
    A1 = toupper(A1),
    A2 = toupper(A2)
  )]

  bim <- bim[
    CHR %in% 1:22 &
    valid_base(A1) &
    valid_base(A2) &
    A1 != A2 &
    grepl("^rs[0-9]+$", SNP)
  ]

  bim[, KEY := key_of(CHR, POS, A1, A2)]

  setorder(bim, KEY, SNP)

  bim <- unique(
    bim[, .(KEY, SNP)],
    by = "KEY"
  )

  bim <- unique(bim, by = "SNP")

  setkey(bim, KEY)

  saveRDS(
    bim,
    file.path(PREP_DIR, "hg38_snp_map.rds"),
    compress = FALSE
  )

  cat("Reference SNPs:", nrow(bim), "\n")
}

############################################################
# 5. Prepare retinal GWAS
############################################################

prepare_retinal <- function(rt) {

  cat("\nPreparing:", rt, "\n")

  d <- fread(
    retinal_files[[rt]],
    select = c(
      "SNP", "CHR", "BP",
      "A1", "A2",
      "BETA", "SE", "Z", "P", "N"
    )
  )

  d[, `:=`(
    A1 = toupper(A1),
    A2 = toupper(A2)
  )]

  d <- d[
    CHR %in% 1:22 &
    valid_base(A1) &
    valid_base(A2) &
    A1 != A2 &
    grepl("^rs[0-9]+$", SNP) &
    is.finite(Z) &
    is.finite(SE) & SE > 0 &
    is.finite(N) & N > 0 &
    is.finite(P) & P >= 0 & P <= 1
  ]

  setorder(d, P)

  d <- unique(d, by = "SNP")

  out <- d[
    ,
    .(
      SNP = as.character(SNP),
      CHR = as.integer(CHR),
      POS = as.integer(BP),
      ALT = A1,
      REF = A2,
      Z = as.numeric(Z),
      N = as.numeric(N)
    )
  ]

  saveRDS(
    out,
    file.path(PREP_DIR, paste0(rt, ".rds")),
    compress = FALSE
  )

  cat(
    rt,
    "| SNPs:", nrow(out),
    "| GWS:", sum(abs(out$Z) > GWS_Z),
    "\n"
  )

  rm(d, out)
  gc()
}

############################################################
# 6. Read and format external GWAS
############################################################

read_external <- function(path, snp_map) {

  cat("\nReading:", basename(path), "\n")

  d <- fread(
    path,
    select = c(
      "CHR", "POS", "REF", "ALT",
      "BETA", "SE", "P", "N"
    )
  )

  d[, P := suppressWarnings(as.numeric(P))]

  d[, `:=`(
    REF = toupper(REF),
    ALT = toupper(ALT)
  )]

  d <- d[
    CHR %in% 1:22 &
    valid_base(REF) &
    valid_base(ALT) &
    REF != ALT &
    is.finite(BETA) &
    is.finite(SE) & SE > 0 &
    is.finite(N) & N > 0 &
    is.finite(P) & P >= 0 & P <= 1
  ]

  d[, KEY := key_of(CHR, POS, REF, ALT)]

  d <- merge(
    d,
    snp_map,
    by = "KEY",
    all = FALSE,
    sort = FALSE
  )

  setorder(d, P)

  d <- unique(d, by = "SNP")

  d[, Z := BETA / SE]

  result <- d[
    ,
    .(
      SNP = as.character(SNP),
      CHR = as.integer(CHR),
      POS = as.integer(POS),
      ALT = as.character(ALT),
      REF = as.character(REF),
      Z = as.numeric(Z),
      N = as.numeric(N)
    )
  ]

  cat(
    "Mapped SNPs:", nrow(result),
    "| GWS:", sum(abs(result$Z) > GWS_Z),
    "\n"
  )

  result
}

############################################################
# 7. Standard result structure
############################################################

empty_result <- function(
  index, external_trait, retinal_trait, direction
) {

  data.table(
    trait_index = as.integer(index),
    external_trait = external_trait,
    retinal_trait = retinal_trait,
    direction = direction,

    n_exposure_gws = NA_integer_,
    n_common_gws = NA_integer_,
    nsnp = NA_integer_,

    observed_beta = NA_real_,
    observed_se = NA_real_,
    observed_p = NA_real_,

    corrected_beta = NA_real_,
    corrected_se = NA_real_,
    corrected_p = NA_real_,

    test_difference = NA_real_,
    p_difference = NA_real_,

    egger_beta = NA_real_,
    egger_se = NA_real_,
    egger_intercept_p = NA_real_,

    h2_exp = NA_real_,
    h2_exp_se = NA_real_,
    h2_out = NA_real_,
    h2_out_se = NA_real_,

    ldsc_intercept_exp = NA_real_,
    ldsc_intercept_out = NA_real_,

    gcov = NA_real_,
    gcov_se = NA_real_,
    rg = NA_real_,

    cross_trait_intercept = NA_real_,
    cross_trait_intercept_se = NA_real_,

    polygenicity = NA_real_,
    perSNP_heritability = NA_real_,

    status = NA_character_,
    error = NA_character_
  )
}

############################################################
# 8. Run one MRlap analysis
############################################################

run_pair <- function(
  index,
  external_trait,
  retinal_trait,
  direction,
  exposure,
  outcome,
  workdir
) {

  row <- empty_result(
    index, external_trait, retinal_trait, direction
  )

  n_gws <- sum(abs(exposure$Z) > GWS_Z)

  n_common <- sum(
    abs(exposure$Z) > GWS_Z &
    exposure$SNP %chin% outcome$SNP
  )

  row[, `:=`(
    n_exposure_gws = as.integer(n_gws),
    n_common_gws = as.integer(n_common)
  )]

  # MRlap performs IVW and Egger internally.
  # Avoid running LDSC when there are fewer than 3
  # genome-wide significant variants shared by both GWAS.

  if (n_common < 3L) {
    row[, `:=`(
      status = "SKIP_LT3_IV",
      error = "Fewer than 3 shared GWS variants"
    )]
    return(row)
  }

  dir.create(
    workdir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  # Resolve external paths before MRlap changes into its per-pair work directory.
  workdir <- normalizePath(workdir, mustWork = TRUE)
  pair_ldsc <- normalizePath(LDSC_DIR, mustWork = TRUE)
  pair_hm3 <- normalizePath(HM3_FILE, mustWork = TRUE)
  pair_plink <- normalizePath(PLINK, mustWork = TRUE)
  pair_ref <- file.path(normalizePath(dirname(LD_REF), mustWork = TRUE), basename(LD_REF))
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)

  setwd(workdir)

  set.seed(
    20261027L + index * 100L +
    match(retinal_trait, RETINAL_ORDER) * 10L +
    as.integer(direction == "retinal_to_trait")
  )

  cat("\n----------------------------------------\n")
  cat("External:", external_trait, "\n")
  cat("Retinal:", retinal_trait, "\n")
  cat("Direction:", direction, "\n")
  cat("Exposure GWS:", n_gws, "\n")
  cat("Shared GWS:", n_common, "\n")
  cat("----------------------------------------\n")

  result <- MRlap::MRlap(
    exposure = as.data.frame(exposure),
    exposure_name = "Exposure",
    outcome = as.data.frame(outcome),
    outcome_name = "Outcome",

    ld = pair_ldsc,
    hm3 = pair_hm3,

    do_pruning = TRUE,
    MR_threshold = P_THRESHOLD,
    MR_pruning_dist = CLUMP_KB,
    MR_pruning_LD = CLUMP_R2,
    MR_reverse = MR_REVERSE,

    MR_plink = pair_plink,
    MR_bfile = pair_ref,

    save_logfiles = TRUE,
    verbose = TRUE
  )

  saveRDS(
    result,
    file.path(workdir, "MRlap_full_result.rds")
  )

  m <- result$MRcorrection
  l <- result$LDSC
  g <- result$GeneticArchitecture

  row[, `:=`(
    nsnp = as.integer(m$m_IVs),

    observed_beta = as.numeric(m$observed_effect),
    observed_se = as.numeric(m$observed_effect_se),
    observed_p = as.numeric(m$observed_effect_p),

    corrected_beta = as.numeric(m$corrected_effect),
    corrected_se = as.numeric(m$corrected_effect_se),
    corrected_p = as.numeric(m$corrected_effect_p),

    test_difference = as.numeric(m$test_difference),
    p_difference = as.numeric(m$p_difference),

    egger_beta = as.numeric(m$egger_b),
    egger_se = as.numeric(m$egger_se),
    egger_intercept_p = as.numeric(m$egger_intercept_p),

    h2_exp = as.numeric(l$h2_exp),
    h2_exp_se = as.numeric(l$h2_exp_se),
    h2_out = as.numeric(l$h2_out),
    h2_out_se = as.numeric(l$h2_out_se),

    ldsc_intercept_exp = as.numeric(l$int_exp),
    ldsc_intercept_out = as.numeric(l$int_out),

    gcov = as.numeric(l$gcov),
    gcov_se = as.numeric(l$gcov_se),
    rg = as.numeric(l$rg),

    cross_trait_intercept = as.numeric(l$int_crosstrait),
    cross_trait_intercept_se = as.numeric(l$int_crosstrait_se),

    polygenicity = as.numeric(g$polygenicity),
    perSNP_heritability = as.numeric(g$perSNP_heritability)
  )]

  if (
    is.finite(row$corrected_beta) &&
    is.finite(row$corrected_se) &&
    is.finite(row$corrected_p)
  ) {
    row[, status := "OK"]
  } else {
    row[, status := "NO_CORRECTION"]
  }

  row
}

############################################################
# 9. Prepare mode
############################################################

if (MODE == "prepare") {

  manifest <- make_manifest()

  prepare_reference()

  for (rt in RETINAL_ORDER) {
    prepare_retinal(rt)
  }

  cat("\nPreparation completed.\n")
  cat("External traits:", nrow(manifest), "\n")
  cat("Retinal:", paste(RETINAL_ORDER, collapse = ", "), "\n")

  quit(save = "no", status = 0)
}

############################################################
# 10. Aggregate mode
############################################################

if (MODE == "aggregate") {

  manifest <- fread(
    file.path(OUT, "manifest.tsv")
  )

  expected <- CJ(
    trait_index = manifest$index,
    retinal_trait = RETINAL_ORDER,
    direction = c(
      "trait_to_retinal",
      "retinal_to_trait"
    )
  )

  expected[, result_file := file.path(
    PAIR_DIR,
    sprintf(
      "%04d_%s_%s.tsv",
      trait_index,
      retinal_trait,
      direction
    )
  )]

  missing <- expected[!file.exists(result_file)]

  fwrite(
    missing,
    file.path(OUT, "MRlap_missing_tasks.tsv"),
    sep = "\t"
  )

  cat("Expected pairs:", nrow(expected), "\n")
  cat("Missing pairs:", nrow(missing), "\n")

  if (nrow(missing) > 0L) {
    stop("Missing MRlap results. See MRlap_missing_tasks.tsv")
  }

  all <- rbindlist(
    lapply(expected$result_file, fread),
    fill = TRUE
  )

  ##########################################################
  # Add existing PheWAS annotation
  ##########################################################

  ANNOTATION_FILE <- file.path(
    BASE,
    "data/MR_primary/MR_primary.tsv"
  )

  annotation <- fread(
    ANNOTATION_FILE,
    select = c(
      "external_trait",
      "Description",
      "Category",
      "Trait_type"
    )
  )

  annotation <- unique(
    annotation,
    by = "external_trait"
  )

  all <- merge(
    all,
    annotation,
    by = "external_trait",
    all.x = TRUE,
    sort = FALSE
  )

  ##########################################################
  # Corrected MRlap FDR
  ##########################################################

  all[, FDR := NA_real_]

  # BH correction only among valid corrected MRlap tests.
  # Separate correction for each retinal trait/direction.

  all[
    status == "OK" & is.finite(corrected_p),
    FDR := p.adjust(corrected_p, method = "BH"),
    by = .(retinal_trait, direction)
  ]

  all[
    ,
    n_FDR_tests := sum(
      status == "OK" & is.finite(corrected_p)
    ),
    by = .(retinal_trait, direction)
  ]

  all[, `:=`(
    FDR_significant = !is.na(FDR) & FDR < 0.05,
    nominal = !is.na(corrected_p) & corrected_p < 0.05
  )]

  setorder(
    all,
    retinal_trait,
    direction,
    corrected_p
  )

  ##########################################################
  # Save results
  ##########################################################

  fwrite(
    all,
    file.path(OUT, "MRlap_all.tsv"),
    sep = "\t",
    na = "NA"
  )

  fwrite(
    all[status == "OK"],
    file.path(OUT, "MRlap_corrected.tsv"),
    sep = "\t",
    na = "NA"
  )

  fwrite(
    all[FDR_significant == TRUE],
    file.path(OUT, "MRlap_FDR_significant.tsv"),
    sep = "\t",
    na = "NA"
  )

  fwrite(
    all[status != "OK"],
    file.path(OUT, "MRlap_failed.tsv"),
    sep = "\t",
    na = "NA"
  )

  ##########################################################
  # Summary
  ##########################################################

  summary_table <- all[
    ,
    .(
      n_pairs = .N,
      n_success = sum(status == "OK"),
      n_skipped = sum(status == "SKIP_LT3_IV"),
      n_failed = sum(
        !status %in% c("OK", "SKIP_LT3_IV")
      ),
      n_FDR = sum(FDR_significant)
    ),
    by = .(retinal_trait, direction)
  ]

  setorder(
    summary_table,
    retinal_trait,
    direction
  )

  fwrite(
    summary_table,
    file.path(OUT, "MRlap_summary.tsv"),
    sep = "\t"
  )

  print(summary_table)

  cat("\nMRlap aggregation completed.\n")

  quit(save = "no", status = 0)
}

############################################################
# 11. Worker / pilot mode
############################################################

manifest <- fread(
  file.path(OUT, "manifest.tsv")
)

if (MODE == "pilot") {

  i <- manifest[
    external_trait == "Essential_hypertension",
    index
  ]

  stopifnot(length(i) == 1L)

  target_retinal <- "RAO"
  target_directions <- "trait_to_retinal"

  current_run_dir <- PILOT_DIR
  current_result_dir <- PILOT_DIR

} else {

  i <- TASK_ID

  target_retinal <- RETINAL_ORDER

  target_directions <- c(
    "trait_to_retinal",
    "retinal_to_trait"
  )

  current_run_dir <- RUN_DIR
  current_result_dir <- PAIR_DIR
}

trait_name <- manifest[index == i, external_trait]
trait_file <- manifest[index == i, file]

cat("\n========================================\n")
cat("MRlap version:", as.character(packageVersion("MRlap")), "\n")
cat("Task:", i, "\n")
cat("External trait:", trait_name, "\n")
cat("Mode:", MODE, "\n")
cat("========================================\n")

############################################################
# 12. Prepare external GWAS in memory
############################################################

snp_map <- readRDS(
  file.path(PREP_DIR, "hg38_snp_map.rds")
)

external <- read_external(
  trait_file,
  snp_map
)

rm(snp_map)
gc()

############################################################
# 13. Run retinal phenotype pairs
############################################################

for (rt in target_retinal) {

  retinal <- readRDS(
    file.path(PREP_DIR, paste0(rt, ".rds"))
  )

  for (direction in target_directions) {

    result_name <- sprintf(
      "%04d_%s_%s.tsv",
      i,
      rt,
      direction
    )

    result_file <- file.path(
      current_result_dir,
      result_name
    )

    if (file.exists(result_file)) {
      cat("[SKIP EXISTING]", result_file, "\n")
      next
    }

    workdir <- file.path(
      dirname(current_run_dir),
      paste0(basename(current_run_dir), "_", sprintf("%04d_%s_%s", i, rt, direction))
    )

    if (direction == "trait_to_retinal") {
      exposure <- external
      outcome <- retinal
    } else {
      exposure <- retinal
      outcome <- external
    }

    cat("\n[RUN]", trait_name, rt, direction, "\n")

    t0 <- proc.time()[["elapsed"]]

    result <- tryCatch(
      run_pair(
        index = i,
        external_trait = trait_name,
        retinal_trait = rt,
        direction = direction,
        exposure = exposure,
        outcome = outcome,
        workdir = workdir
      ),
      error = function(e) {
        row <- empty_result(
          i, trait_name, rt, direction
        )
        row[, `:=`(
          status = "ERROR",
          error = conditionMessage(e)
        )]
        row
      }
    )

    fwrite(
      result,
      result_file,
      sep = "\t",
      na = "NA"
    )

    cat(
      "[DONE]",
      trait_name,
      rt,
      direction,
      "| status:", result$status,
      "| seconds:",
      round(proc.time()[["elapsed"]] - t0, 1),
      "\n"
    )

    gc()
  }

  rm(retinal)
  gc()
}

rm(external)
gc()

cat("\nMRlap task completed.\n")
