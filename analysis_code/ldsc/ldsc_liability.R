# Purpose: Estimate liability-scale GWAS heritability and genetic correlations.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   filelist.txt: basenames of harmonized cohort and meta-analysis GWAS tables.
#   Listed GWAS tables: SNP, alleles, sample sizes and Z statistics.
#   Case/control counts and population prevalence below are original study parameters; verify them for replacement data.
#   ldscr European reference resources: external package dependency.
# Outputs: Heritability/correlation tables and R objects under data/ldsc_liability.
# R dependencies: data.table, ldscr.
# Bundled tables contain at most 20 records and demonstrate format only.

library(data.table)
library(ldscr)


############################################################
# 1. Paths
############################################################

data_dir <- "./code_package/data/GWAS"

filelist <- file.path(data_dir, "filelist.txt")

out_dir <- "./code_package/data/ldsc_liability"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


############################################################
# 2. Read all 5 GWAS files and rename traits
############################################################

files <- trimws(readLines(filelist, warn = FALSE))
files <- files[nzchar(files)]

original_names <- sub(
  "_munge\\.txt$",
  "",
  basename(files)
)

# Map input file stems to output trait names.
trait_map <- c(
  FinnGen_R13_retinal_vascular_disorders_combined = "FinnGen",
  MVP_PheCode_362.4_EUR = "MVP",
  UKB_RVOD_regenie = "UKB",
  UCLA_ATLAS_PheCode_362.4_EUR = "UCLA",
  MGI_freeze3_EUR_X362.4 = "MGI",
  RVOD_EUR_meta = "RVOD_EUR_meta"
)

trait_names <- unname(trait_map[original_names])

munged_list <- setNames(
  lapply(file.path(data_dir, files), fread),
  trait_names
)

cat("\nGWAS files:\n")
print(names(munged_list))


############################################################
# 3. GWAS case and control counts
#
# Keep names consistent with the trait names in munged_list.
############################################################

n_case <- c(
  FinnGen = 5054,
  MVP = 12226,
  UKB = 1525,
  UCLA = 663,
  MGI = 556,
  RVOD_EUR_meta = 20024
)

n_control <- c(
  FinnGen = 451733,
  MVP = 430067,
  UKB = 424924,
  UCLA = 57669,
  MGI = 43849,
  RVOD_EUR_meta = 1408242 
)

############################################################
# 4. Prevalence
############################################################

sample_prev <- n_case / (n_case + n_control)

K <- 0.008  # https://pubmed.ncbi.nlm.nih.gov/31131101/

population_prev <- setNames(
  rep(K, length(trait_names)),
  trait_names
)

cat("\nSample prevalence:\n")
print(sample_prev)

cat("\nPopulation prevalence:\n")
print(population_prev)


############################################################
# 5. Heritability: all 5 GWAS files
############################################################

h2_list <- lapply(
  names(munged_list),

  function(trait) {

    cat("\nHeritability:", trait, "\n")

    res <- ldsc_h2(
      munged_sumstats = munged_list[[trait]],
      ancestry = "EUR",
      sample_prev = sample_prev[[trait]],
      population_prev = population_prev[[trait]],
      n_blocks = 200
    )

    res <- as.data.table(res)

    res[
      ,
      `:=`(
        trait = trait,
        n_case = n_case[[trait]],
        n_control = n_control[[trait]],
        sample_prevalence = sample_prev[[trait]],
        population_prevalence = population_prev[[trait]]
      )
    ]

    front_cols <- c(
      "trait",
      "n_case",
      "n_control",
      "sample_prevalence",
      "population_prevalence"
    )

    setcolorder(
      res,
      c(
        front_cols,
        setdiff(names(res), front_cols)
      )
    )

    res
  }
)

h2_result <- rbindlist(
  h2_list,
  use.names = TRUE,
  fill = TRUE
)


############################################################
# 6. Genetic correlation: all 5 GWAS files
############################################################

rg_result <- ldsc_rg(
  munged_sumstats = munged_list,
  ancestry = "EUR",
  n_blocks = 200
)


############################################################
# 7. Print results
############################################################

cat("\n========== Heritability ==========\n")
print(h2_result)

cat("\n========== Genetic correlation ==========\n")
print(rg_result$rg)


############################################################
# 8. Save results
############################################################

fwrite(
  h2_result,
  file.path(out_dir, "LDSC_h2_5files.tsv"),
  sep = "\t",
  na = "NA",
  quote = FALSE
)

fwrite(
  as.data.table(rg_result$rg),
  file.path(out_dir, "LDSC_rg_5files.tsv"),
  sep = "\t",
  na = "NA",
  quote = FALSE
)

save(
  h2_result,
  rg_result,
  n_case,
  n_control,
  sample_prev,
  population_prev,
  file = file.path(out_dir, "LDSC_5files.RData")
)

cat("\nFinished. Output:", out_dir, "\n")
