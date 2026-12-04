# Purpose: Estimate genetic correlations between retinal traits and external phenotypes.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_EUR_meta_munge.txt, RAO_GLS_overlap_corrected_meta_munge.txt and subRVO_meta_munge.txt: retinal summary statistics.
#   filelist.txt: external GWAS basenames; traits/: corresponding CHR/POS/REF/ALT/BETA/SE/N summary tables.
#   ldscr ancestry-specific reference resources: external package dependency.
# Outputs: LDSC correlations, errors and summaries under data/ldsc_traits.
# R dependencies: data.table, ldscr.
# Bundled tables contain at most 20 records and demonstrate format only.

library(data.table)
library(ldscr)

# ============================================================
# 1. Input
# ============================================================

target_files <- list(
  RVOD_EUR_meta =
    "./code_package/data/GWAS/RVOD_EUR_meta_munge.txt",
  subRAO =
    "./code_package/data/GWAS/RAO_GLS_overlap_corrected_meta_munge.txt",
  subRVO =
    "./code_package/data/GWAS/subRVO_meta_munge.txt"
)

TRAIT_DIR <-
  "./code_package/data/GWAS_traits"

FILELIST <-
  "./code_package/data/ldsc_traits/filelist.txt"

OUT_DIR <-
  "./code_package/data/ldsc_traits"

files <- trimws(readLines(FILELIST))
files <- files[nzchar(files)]
n_tests <- length(files)

cat("External traits:", n_tests, "\n")

# ============================================================
# 2. RVOD / RAO / RVO
# ============================================================

for (TRAIT_NAME in names(target_files)) {

  TRAIT_FILE <- target_files[[TRAIT_NAME]]

  # ----------------------------------------------------------
  # Read target GWAS
  # ----------------------------------------------------------

  target <- fread(
    TRAIT_FILE,
    select = c("SNP", "CHR", "BP", "A1", "A2", "N", "Z")
  )

  target[, `:=`(
    CHR = as.integer(CHR),
    BP = as.integer(BP),
    A1 = toupper(A1),
    A2 = toupper(A2),
    N = as.numeric(N),
    Z = as.numeric(Z)
  )]

  target <- target[
    grepl("^rs[0-9]+$", SNP) &
      CHR %between% c(1L, 22L) &
      BP > 0 &
      A1 %chin% c("A", "C", "G", "T") &
      A2 %chin% c("A", "C", "G", "T") &
      A1 != A2 &
      is.finite(N) &
      N > 0 &
      is.finite(Z)
  ]

  target <- unique(target, by = "SNP")

  # ----------------------------------------------------------
  # Coordinate map
  # ----------------------------------------------------------

  target_map <- target[
    ,
    .(
      CHR,
      POS = BP,
      SNP,
      TARGET_A1 = A1,
      TARGET_A2 = A2
    )
  ]

  target_map[
    ,
    N_RSID := uniqueN(SNP),
    by = .(CHR, POS)
  ]

  target_map <- target_map[
    N_RSID == 1,
    .(
      CHR,
      POS,
      SNP,
      TARGET_A1,
      TARGET_A2
    )
  ]

  target_map <- unique(
    target_map,
    by = c("CHR", "POS")
  )

  # ----------------------------------------------------------
  # Result containers
  # ----------------------------------------------------------

  rg_list <- list()
  h2_list <- list()
  failed_list <- list()

  # ==========================================================
  # 3. External traits
  # ==========================================================

  for (i in seq_along(files)) {

    file_name <- files[i]

    trait_name <- sub(
      "\\.sumstats\\.txt\\.gz$",
      "",
      basename(file_name)
    )

    trait_file <- file.path(
      TRAIT_DIR,
      file_name
    )

    tryCatch({

      # ------------------------------------------------------
      # Read external GWAS
      # ------------------------------------------------------

      dat <- fread(
        trait_file,
        select = c(
          "CHR",
          "POS",
          "REF",
          "ALT",
          "BETA",
          "SE",
          "N"
        )
      )

      dat[, `:=`(
        CHR = as.integer(CHR),
        POS = as.integer(POS),
        REF = toupper(REF),
        ALT = toupper(ALT),
        BETA = as.numeric(BETA),
        SE = as.numeric(SE),
        N = as.numeric(N)
      )]

      # ------------------------------------------------------
      # QC
      # ------------------------------------------------------

      dat <- dat[
        CHR %between% c(1L, 22L) &
          POS > 0 &
          REF %chin% c("A", "C", "G", "T") &
          ALT %chin% c("A", "C", "G", "T") &
          REF != ALT &
          is.finite(BETA) &
          is.finite(SE) &
          SE > 0 &
          is.finite(N) &
          N > 0
      ]

      # ------------------------------------------------------
      # Match SNPs by GRCh38 coordinate and allele pair
      # ------------------------------------------------------

      dat <- merge(
        dat,
        target_map,
        by = c("CHR", "POS"),
        all = FALSE
      )

      dat <- dat[
        (ALT == TARGET_A1 & REF == TARGET_A2) |
          (ALT == TARGET_A2 & REF == TARGET_A1)
      ]

      # ------------------------------------------------------
      # LDSC input
      # ------------------------------------------------------

      trait_dat <- dat[
        ,
        .(
          SNP,
          A1 = ALT,
          A2 = REF,
          N,
          Z = BETA / SE
        )
      ]

      trait_dat <- unique(
        trait_dat,
        by = "SNP"
      )

      trait_dat <- trait_dat[
        is.finite(Z) &
          is.finite(N) &
          N > 0
      ]

      n_overlap <- nrow(trait_dat)

      cat(
        TRAIT_NAME,
        i,
        "/",
        n_tests,
        trait_name,
        "matched:",
        n_overlap,
        "\n"
      )

      # ------------------------------------------------------
      # LDSC
      # ------------------------------------------------------

      input_list <- list()
      input_list[[TRAIT_NAME]] <- target
      input_list[[trait_name]] <- trait_dat

      res <- ldsc_rg(
        munged_sumstats = input_list,
        ancestry = "EUR",
        n_blocks = 200
      )

      # ------------------------------------------------------
      # rg
      # ------------------------------------------------------

      rg_tmp <- as.data.table(res$rg)

      rg_tmp <- rg_tmp[
        (trait1 == TRAIT_NAME & trait2 == trait_name) |
          (trait1 == trait_name & trait2 == TRAIT_NAME)
      ]

      rg_tmp[, `:=`(
        target_trait = TRAIT_NAME,
        external_trait = trait_name,
        input_file = file_name,
        n_overlap = n_overlap
      )]

      rg_list[[length(rg_list) + 1]] <- rg_tmp

      # ------------------------------------------------------
      # h2
      # ------------------------------------------------------

      h2_tmp <- as.data.table(res$h2)

      h2_tmp[, `:=`(
        target_trait = TRAIT_NAME,
        external_trait = trait_name
      )]

      h2_list[[length(h2_list) + 1]] <- h2_tmp

      # ------------------------------------------------------
      # Running rg
      # ------------------------------------------------------

      fwrite(
        rbindlist(rg_list, fill = TRUE),
        file.path(
          OUT_DIR,
          paste0(
            TRAIT_NAME,
            "_1000trait_LDSC_rg_running.tsv"
          )
        ),
        sep = "\t"
      )

      rm(
        dat,
        trait_dat,
        input_list,
        res,
        rg_tmp,
        h2_tmp
      )

      gc()

    }, error = function(e) {

      cat(
        "ERROR:",
        TRAIT_NAME,
        trait_name,
        conditionMessage(e),
        "\n"
      )

      failed_list[[length(failed_list) + 1]] <<- data.table(
        target_trait = TRAIT_NAME,
        trait = trait_name,
        file = file_name,
        error = conditionMessage(e)
      )

      gc()
    })
  }

  # ==========================================================
  # 4. Combine results
  # ==========================================================

  rg_all <- rbindlist(
    rg_list,
    fill = TRUE
  )

  h2_all <- rbindlist(
    h2_list,
    fill = TRUE
  )

  failed_all <- rbindlist(
    failed_list,
    fill = TRUE
  )

  # ==========================================================
  # 5. Multiple testing
  # ==========================================================

  rg_all[
    ,
    FDR := p.adjust(
      rg_p,
      method = "BH",
      n = n_tests
    )
  ]

  rg_all[
    ,
    Bonferroni_P := 0.05 / n_tests
  ]

  rg_all[
    ,
    Bonferroni := rg_p < Bonferroni_P
  ]

  # ==========================================================
  # 6. Save
  # ==========================================================

  fwrite(
    rg_all,
    file.path(
      OUT_DIR,
      paste0(
        TRAIT_NAME,
        "_1000trait_LDSC_rg.tsv"
      )
    ),
    sep = "\t"
  )

  fwrite(
    h2_all,
    file.path(
      OUT_DIR,
      paste0(
        TRAIT_NAME,
        "_1000trait_LDSC_h2.tsv"
      )
    ),
    sep = "\t"
  )

  if (nrow(failed_all) > 0) {
    fwrite(
      failed_all,
      file.path(
        OUT_DIR,
        paste0(
          TRAIT_NAME,
          "_1000trait_LDSC_failed.tsv"
        )
      ),
      sep = "\t"
    )
  }

  cat(
    TRAIT_NAME,
    "completed | successful:",
    length(rg_list),
    "| failed:",
    length(failed_list),
    "\n"
  )

  rm(
    target,
    target_map,
    rg_list,
    h2_list,
    failed_list,
    rg_all,
    h2_all,
    failed_all
  )

  gc()
}
