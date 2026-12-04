# Purpose: Combine gene evidence with drug targets and target tractability.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_gene_prioritization_candidates_detailed.tsv: locus/gene evidence, method flags, FDR values and HEIDI P values.
#   open_target_DB.txt: Open Targets drug/target annotations with target, drug, CHEMBL_ID, mechanism, indication, approval, phase and status.
#   Optional tractability cache TSVs: previous query status and annotations; missing entries use the Open Targets GraphQL API.
# Outputs: Drug/tractability supplementary tables, audit tables and cache under data/results/drug.
# R dependencies: data.table, httr, jsonlite.
# Bundled tables contain at most 20 records and demonstrate format only.

############################################################
# RVOD drug repurposing and target tractability
# One script: genetic evidence -> Open Targets -> TSV tables
# Output: two concise TSV Supplementary Tables + QC files
# Dependencies: data.table, httr, jsonlite
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(httr)
  library(jsonlite)
})

# ------------------- 1. Input settings -------------------
# GENE_FILE <- "./code_package/data/gene_prior/RVOD_gene_prioritization_candidates_detailed.tsv"
GENE_FILE <- "./code_package/data/gene_prior/RVOD_gene_prioritization_candidates_detailed.tsv"
DRUG_FILE <- "./code_package/data/OpenTargets/open_target_DB.txt"
OUT_DIR   <- "./code_package/data/drug"
CACHE_DIR <- "./code_package/data/drug_tractability"
API_URL   <- "https://api.platform.opentargets.org/api/v4/graphql"

MIN_EVIDENCE <- 1L
FDR_CUTOFF   <- 0.05
HEIDI_CUTOFF <- 0.05
REFRESH_API  <- FALSE  # FALSE = reuse previous tractability results

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(GENE_FILE), file.exists(DRUG_FILE))

combine_text <- function(x) {
  x <- trimws(as.character(x))
  x <- unique(x[!is.na(x) & nzchar(x) & !x %in% c("NA", "NULL")])
  paste(x, collapse = "; ")
}
max_phase <- function(x) {
  x <- suppressWarnings(as.numeric(as.character(x)))
  x <- x[is.finite(x)]
  if (length(x)) max(x) else NA_real_
}

# ------------------- 2. Genetic evidence ----------------
methods <- c("Nearest", "MAGMA", "TWAS", "PWAS", "SMR", "PoPS", "FLAMES")
g0 <- fread(GENE_FILE)
required <- c("Gene", "ENSG", "SNP", "Score", methods,
              "MAGMA_FDR", "Retina_TWAS_FDR", "Blood_TWAS_FDR",
              "PWAS_FDR", "SMR_FDR", "SMR_HEIDI_P")
stopifnot(all(required %in% names(g0)))

g0[, `:=`(Gene = toupper(trimws(as.character(Gene))),
          ENSG = sub("\\.[0-9]+$", "", as.character(ENSG)),
          Original_Score = suppressWarnings(as.numeric(Score)))]

fdr_cols <- c("MAGMA_FDR", "Retina_TWAS_FDR", "Blood_TWAS_FDR",
              "PWAS_FDR", "SMR_FDR", "SMR_HEIDI_P")
g0[, (fdr_cols) := lapply(.SD, as.numeric), .SDcols = fdr_cols]

# The same thresholds as in the previous RVOD evidence audit.
g0[, MAGMA := as.integer(!is.na(MAGMA_FDR) & MAGMA_FDR < FDR_CUTOFF)]
g0[, TWAS := as.integer(
  (!is.na(Retina_TWAS_FDR) & Retina_TWAS_FDR < FDR_CUTOFF) |
  (!is.na(Blood_TWAS_FDR)  & Blood_TWAS_FDR  < FDR_CUTOFF))]
g0[, PWAS := as.integer(!is.na(PWAS_FDR) & PWAS_FDR < FDR_CUTOFF)]
g0[, SMR := as.integer(!is.na(SMR_FDR) & SMR_FDR < FDR_CUTOFF &
                         !is.na(SMR_HEIDI_P) & SMR_HEIDI_P > HEIDI_CUTOFF)]
for (m in c("Nearest", "PoPS", "FLAMES")) {
  g0[, (m) := as.integer(!is.na(get(m)) & as.character(get(m)) == "1")]
}
g0[, Score := rowSums(.SD), .SDcols = methods]
g0[, Score_changed := is.na(Original_Score) | Original_Score != Score]
fwrite(g0, file.path(OUT_DIR, "QC_gene_evidence_audit.tsv"),
       sep = "\t", na = "NA", quote = FALSE)

# Retain best-supported locus per gene, without summing across loci.
g <- g0[Score >= MIN_EVIDENCE & grepl("^ENSG[0-9]+$", ENSG) &
        !is.na(Gene) & nzchar(Gene)]
if (!nrow(g)) stop("No candidate genes were retained.")
setorder(g, Gene, -Score)
g <- unique(g, by = "Gene")
g[, Methods := apply(.SD, 1, function(z)
  paste(methods[as.integer(z) == 1L], collapse = "; ")), .SDcols = methods]
g <- g[, .(Gene, ENSG, SNP, Score, Methods)]
cat("Prioritized genes:", nrow(g), "\n")

# ------------------- 3. Target tractability --------------
# Reuse cached Open Targets annotations, or query missing ENSG IDs.
info_file <- file.path(CACHE_DIR, "RVOD_tractability_query_status.tsv")
raw_file  <- file.path(CACHE_DIR, "RVOD_tractability_all_annotations.tsv")
info <- data.table(ENSG = character(), OT_Symbol = character(),
                   Biotype = character(), Query_status = character())
raw <- data.table(ENSG = character(), Modality = character(),
                  Label = character(), Value = logical())

if (!REFRESH_API && file.exists(info_file) && file.exists(raw_file)) {
  info <- fread(info_file)
  raw  <- fread(raw_file)
  raw[, Value := as.character(Value) %in% c("TRUE", "True", "true", "1")]
  valid <- info[(Query_status == "OK" & ENSG %in% raw$ENSG) |
                Query_status %in% c("No_annotations_returned", "Target_not_found"), ENSG]
  info <- info[ENSG %in% valid]
  raw <- raw[ENSG %in% valid]
}

query <- 'query ($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    approvedSymbol biotype tractability { label modality value }
  }
}'

missing_ids <- setdiff(g$ENSG, info$ENSG)
for (id in missing_ids) {
  cat("Open Targets query:", id, "\n")
  result <- tryCatch({
    response <- httr::RETRY("POST", API_URL, times = 3, quiet = TRUE,
                            body = list(query = query,
                                        variables = list(ensemblId = id)),
                            encode = "json", httr::timeout(30))
    httr::stop_for_status(response)
    payload <- jsonlite::fromJSON(
      httr::content(response, "text", encoding = "UTF-8"),
      simplifyVector = FALSE)
    if (length(payload$errors)) stop("GraphQL returned an error")
    list(target = payload$data$target, failed = FALSE)
  }, error = function(e) {
    message("Query failed for ", id, ": ", conditionMessage(e))
    list(target = NULL, failed = TRUE)
  })

  if (result$failed || is.null(result$target)) {
    info <- rbind(info, data.table(
      ENSG = id, OT_Symbol = NA_character_, Biotype = NA_character_,
      Query_status = if (result$failed) "API_error" else "Target_not_found"))
    next
  }
  target <- result$target

  items <- target$tractability
  info <- rbind(info, data.table(
    ENSG = id,
    OT_Symbol = if (is.null(target$approvedSymbol)) NA_character_ else target$approvedSymbol,
    Biotype = if (is.null(target$biotype)) NA_character_ else target$biotype,
    Query_status = if (length(items)) "OK" else "No_annotations_returned"))

  if (length(items)) {
    one <- rbindlist(lapply(items, function(x) data.table(
      ENSG = id, Modality = as.character(x$modality),
      Label = as.character(x$label), Value = isTRUE(x$value))))
    raw <- rbind(raw, one)
  }
  Sys.sleep(0.15)
}

fwrite(info, info_file, sep = "\t", na = "NA", quote = FALSE)
fwrite(raw, raw_file, sep = "\t", na = "NA", quote = FALSE)
fwrite(info, file.path(OUT_DIR, "QC_tractability_status.tsv"),
       sep = "\t", na = "NA", quote = FALSE)

g <- merge(g, info, by = "ENSG", all.x = TRUE)
for (m in c("SM", "AB", "PR", "OC")) {
  positive <- raw[Modality == m & Value == TRUE,
                  .(Label = combine_text(Label)), by = ENSG]
  setnames(positive, "Label", m)
  g <- merge(g, positive, by = "ENSG", all.x = TRUE)
  # Separate absence of evidence from missing coverage and technical errors.
  g[Query_status == "OK" & is.na(get(m)), (m) := "-"]
  g[Query_status %in% c("No_annotations_returned", "Target_not_found"),
    (m) := "Not annotated"]
  g[is.na(Query_status) | Query_status %in% c("API_error", "API_error_or_target_missing"),
    (m) := "Query failed"]
}

# ------------------- 4. Direct drug matching --------------
d <- fread(DRUG_FILE)
required_drug <- c("target", "drug", "CHEMBL_ID", "mechanism", "indication",
                   "approved", "phase", "maxclinicalphase", "status")
stopifnot(all(required_drug %in% names(d)))
d[, `:=`(Target_symbol = toupper(trimws(as.character(target))),
         Drug = trimws(as.character(drug)))]
d <- d[!is.na(Target_symbol) & nzchar(Target_symbol) &
       !is.na(Drug) & nzchar(Drug)]

# Exact original symbol + Ensembl-verified Open Targets symbol.
lookup <- rbind(
  g[, .(Gene, Target_symbol = Gene)],
  g[!is.na(OT_Symbol) & nzchar(OT_Symbol),
    .(Gene, Target_symbol = toupper(OT_Symbol))])
lookup <- unique(lookup, by = c("Gene", "Target_symbol"))
matched <- merge(lookup, d, by = "Target_symbol", allow.cartesian = TRUE)
fwrite(matched, file.path(OUT_DIR, "QC_drug_matches_raw.tsv"),
       sep = "\t", na = "NA", quote = FALSE)

matched[, Approved_flag := fcase(
  tolower(trimws(as.character(approved))) %in% c("1", "true", "yes", "approved"), 1L,
  tolower(trimws(as.character(approved))) %in% c("0", "false", "no", "not approved"), 0L,
  default = NA_integer_)]
pairs <- matched[, .(
  ChEMBL = combine_text(CHEMBL_ID),
  Phase = max_phase(maxclinicalphase),
  Approved = if (any(Approved_flag == 1L, na.rm = TRUE)) "Yes"
             else if (any(Approved_flag == 0L, na.rm = TRUE)) "No"
             else "Unknown",
  Mechanism = combine_text(mechanism),
  Indications = combine_text(indication)
), by = .(Gene, Drug)]

negative <- grepl("inhibitor|antagonist|blocker|suppress|neutraliz",
                  pairs$Mechanism, ignore.case = TRUE)
positive <- grepl("agonist|activator|stimulator|enhancer",
                  pairs$Mechanism, ignore.case = TRUE)
pairs[, Action := fcase(negative & positive, "Mixed", negative, "Inhibitory",
                      positive, "Activating", default = "Unknown")]
pairs[, Eye_related := grepl(
  "retina|retinal|macular|ocular|eye|uveitis|choroid|ophthalm",
  Indications, ignore.case = TRUE)]
pairs[, Vascular_related := grepl(
  "vascular|angiogenesis|edema|thrombosis|occlusion|ischemia",
  Indications, ignore.case = TRUE)]

# ------------------- 5. One supplementary table -------------------

# Summarize existing drugs by gene
drug_summary <- pairs[, .(
  EXISTING_DRUG = combine_text(Drug),
  PHASE = max_phase(Phase),
  MECHANISM = combine_text(Mechanism)
), by = Gene]

# Merge drug information with tractability
supp <- merge(g, drug_summary, by = "Gene", all.x = TRUE)

# Format missing drug matches
supp[is.na(EXISTING_DRUG), EXISTING_DRUG := "-"]
supp[is.na(MECHANISM), MECHANISM := "-"]

# Select columns
supp <- supp[, .(
  TARGET = Gene,
  EVIDENCE = Score,
  EXISTING_DRUG,
  PHASE,
  MECHANISM,
  SM, AB, PR, OC
)]

# Sort by genetic evidence
setorder(supp, -EVIDENCE, TARGET)

# Export one supplementary table
output <- file.path(
  OUT_DIR,
  "Supplementary_Table_RVOD_Drug_Targets.tsv"
)

fwrite(
  supp,
  output,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

cat("Prioritized targets:", nrow(supp), "\n")
cat("Targets with matched drugs:",
    sum(supp$EXISTING_DRUG != "-"), "\n")
cat("Saved:", output, "\n")
# Interpretation:
# SM = small molecules, AB = antibodies, PR = PROTACs,
# OC = other clinical modalities (Open Targets labels).
# '-' = no positive label or no known drug in the input database.
# 'Not annotated' = Open Targets returned no annotation (including lncRNAs).
# 'Query failed' = an API error; do not treat as evidence of intractability.
# Ensembl IDs and original query statuses are retained in QC_tractability_status.tsv.
# Phase is the highest recorded phase across indications, not RVOD-specific.
# Mechanism/action keywords do not predict therapeutic risk reversal.
