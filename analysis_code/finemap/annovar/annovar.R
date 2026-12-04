# Purpose: Annotate clumped European RVOD lead variants with ANNOVAR.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_EUR_meta.clumped: independent lead variant identifiers.
#   RVOD_EUR_meta_munge.txt: variant coordinates, alleles and effect statistics.
#   ANNOVAR humandb/: external hg38 refGeneWithVer annotation database.
# Outputs: ANNOVAR input, annotation and final TSV under data/annovar.
# R dependencies: data.table.
# Bundled tables contain at most 20 records and demonstrate format only.

library(data.table)


annovar <- Sys.getenv("ANNOVAR_DIR")
if (!nzchar(annovar)) stop("Set ANNOVAR_DIR to the external ANNOVAR installation relative to the package parent.")

# ---------- RVOs ----------
clump_file <- "./code_package/data/clump/RVOD_EUR_meta.clumped"
gwas_file  <- "./code_package/data/GWAS/RVOD_EUR_meta_munge.txt"
output_name <- "RVOD_EUR_meta"

out_dir <- "./code_package/data/annovar"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# =========================================================
# 2. Output files
# =========================================================

avinput <- file.path(
  out_dir,
  paste0(output_name, ".avinput")
)

prefix <- file.path(
  out_dir,
  output_name
)

anno_file <- paste0(
  prefix,
  ".hg38_multianno.txt"
)

final_file <- file.path(
  out_dir,
  paste0(output_name, "_ANNOVAR.tsv")
)


# =========================================================
# 3. Read clumped lead SNPs + GWAS
# =========================================================

clump <- fread(clump_file)

gwas <- fread(
  gwas_file,
  select = c(
    "SNP",
    "CHR",
    "BP",
    "A1",
    "A2",
    "BETA",
    "SE",
    "P"
  )
)

# Keep one record per SNP
setorder(gwas, SNP, P)
gwas <- unique(gwas, by = "SNP")


# Keep clumped lead SNPs

lead <- merge(
  clump[, .(
    SNP = as.character(SNP)
  )],
  gwas,
  by = "SNP",
  all.x = TRUE
)


# Check missing SNPs

if (anyNA(lead$CHR)) {

  warning(
    sum(is.na(lead$CHR)),
    " clumped SNPs were not found in the GWAS file."
  )
}

lead <- lead[
  !is.na(CHR) &
    !is.na(BP)
]


# =========================================================
# 4. Create ANNOVAR input
# =========================================================

fwrite(
  lead[, .(
    CHR,
    START = BP,
    END = BP,
    REF = A2,
    ALT = A1,
    SNP
  )],
  avinput,
  sep = "\t",
  col.names = FALSE,
  quote = FALSE
)


# =========================================================
# 5. Run ANNOVAR
# =========================================================

status <- system2(
  "perl",
  c(
    file.path(
      annovar,
      "table_annovar.pl"
    ),

    avinput,

    file.path(
      annovar,
      "humandb"
    ),

    "-buildver", "hg38",
    "-out", prefix,

    "-protocol", "refGeneWithVer",
    "-operation", "g",

    "-nastring", ".",

    # Keep SNP column
    "-otherinfo",

    "-remove",
    "-polish"
  )
)


if (
  status != 0 ||
    !file.exists(anno_file)
) {

  stop(
    "ANNOVAR failed. Please check terminal output."
  )
}


# =========================================================
# 6. Read ANNOVAR annotation
# =========================================================

anno <- fread(anno_file)


# SNP is stored in Otherinfo column

snp_col <- grep(
  "^Otherinfo",
  names(anno),
  value = TRUE
)[1]

setnames(
  anno,
  snp_col,
  "SNP"
)


# Keep simple annotation

anno <- anno[, .(

  SNP,

  func =
    Func.refGeneWithVer,

  gene =
    Gene.refGeneWithVer

)]


anno <- unique(
  anno,
  by = "SNP"
)


# =========================================================
# 7. Merge annotation
# =========================================================

result <- merge(
  lead,
  anno,
  by = "SNP",
  all.x = TRUE
)

# setorder(
#   result,
#   CHR,
#   BP
# )
setorder(result, P)

# =========================================================
# 8. Save
# =========================================================

fwrite(
  result,
  final_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)


# =========================================================
# 9. Summary
# =========================================================

cat("\n============================\n")
cat("Finished:", output_name, "\n")
cat("============================\n")

cat(
  "Lead SNPs:",
  nrow(result),
  "\n"
)

cat(
  "Annotated SNPs:",
  sum(!is.na(result$gene)),
  "\n"
)

cat(
  "Saved:",
  final_file,
  "\n"
)
