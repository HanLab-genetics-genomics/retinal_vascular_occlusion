#!/usr/bin/env Rscript
# Purpose: Draw LDSC/MR forest plots and a locus-colocalization heatmap for Figure 4.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_LDSC_rg_FDR_significant.tsv: sampled genetic-correlation estimates and FDR.
#   MR_primary.tsv: sampled bidirectional MR estimates and phenotype metadata.
#   RVOD_phenome_coloc_all.tsv: sampled locus posterior probabilities; all three are under RVOD_Figure4_AB_LDSC_MR_ColocHeatmap.
#   LDSC_ALL_FILE is optional and empty; full-data version checks below remain enabled.
# Outputs: Figure panels and source audits under fig_output/ldsc_mr; samples are expected to fail full-data checks.
# R dependencies: data.table, grid.
# Bundled tables contain at most 20 records and demonstrate format only.


suppressPackageStartupMessages({
  library(data.table)
  library(grid)
})
options(scipen = 999)

# ============================================================
# 1. Paths and appearance
# ============================================================
BASE <- "./code_package"
OUT <- file.path(BASE, "fig_output/ldsc_mr/ldsc_mr_coloc/phewas_ldsc")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
STEM <- "RVOD_Figure4_AB_LDSC_MR_ColocHeatmap_noDigestive"

LDSC_FILE <- file.path(BASE,
  "data/RVOD_Figure4_AB_LDSC_MR_ColocHeatmap/RVOD_LDSC_rg_FDR_significant.tsv")
LDSC_ALL_FILE <- ""
MR_FILE <- file.path(BASE, "data/RVOD_Figure4_AB_LDSC_MR_ColocHeatmap/MR_primary.tsv")
COLOC_FILE <- file.path(BASE, "data/RVOD_Figure4_AB_LDSC_MR_ColocHeatmap/RVOD_phenome_coloc_all.tsv")

CHECK_DATA_VERSION <- TRUE
P_CUT <- 0.05
FDR_CUT <- 0.05
FIG_W <- 9.4
DPI <- 350

FS_PANEL <- 15
FS_HEAD <- 10
FS_SUBHEAD <- 9
FS_GROUP <- 10
FS_TRAIT <- 9.5
FS_AXIS <- 8.5
FS_A_STAR <- 8.4

A_SINGLE_H <- 0.25
A_DOUBLE_H <- 0.25
A_BAR_H <- 0.220
A_BAR_TO_ROWS <- 0.045
A_GROUP_GAP <- 0.080
CI_LWD <- 2.8
POINT_MM <- 3.8
STAR_Y_OFFSET <- 0.085

INK <- "#282C30"
GRAY <- "#909DA6"
RULE <- "#D4DEE6"
BAR_FILL <- "#EEF1F4"
GROUP_COLORS <- c(
  Ocular = "#246DA8",
  Cardiovascular = "#E39442",
  Cerebrovascular = "#9181B7",
  Metabolic = "#83B94B",
  Renal = "#35B39C"
)

# Panel B: compact blue heatmap (inches), qualifying traits only.
AB_GAP <- 0.59
B_ROW_H <- 0.25            # uniform height for all heatmap rows
B_GROUP_GAP <- 0       # subtle gap between disease groups
B_TOP_PAD <- 0.16
B_FOOTER_H <- 0.97         # space for angled locus labels
# Panel B: font sizes
B_TRAIT_FS        <- 9.5
B_GENE_FS         <- 10.0
B_STAR_FS         <- 10.0
B_LEGEND_TITLE_FS <- 9.5
B_LEGEND_TICK_FS  <- 9.0
B_LEGEND_NOTE_FS  <- 8.5
B_GENE_ANGLE <- 45
B_TRAIT_RIGHT <- 2.97
B_GRID_LEFT <- 3.10
B_GRID_RIGHT <- 7.77
B_LEGEND_X <- 8.25
B_LEGEND_W <- 0.16
B_LEGEND_H <- 1.25
B_STRONG_CUT <- 0.8
B_MODERATE_CUT <- 0.5
B_LOW_COL <- "#F7F8FA"
B_HIGH_COL <- "#246EA8"
B_NA_COL <- "#C4C9CE"
B_CELL_BORDER <- "#FFFFFF"
B_CELL_LWD <- 0.55

# Preserve the original Panel A physical coordinates.
A_LEFT <- 0.53
A_RIGHT <- 8.77
X_TRAIT <- A_LEFT + 0.12
PANEL_X <- 0.20

FOREST_START <- 3.00  # Starting position of the first forest plot.
FOREST_GAP   <- 0.19  # Gap between adjacent forest plots.
A_RIGHT_PAD <- 0.10   # Right padding between the last forest plot and panel A.
FOREST_WIDTH <- (A_RIGHT - A_RIGHT_PAD - FOREST_START - 2 * FOREST_GAP) / 3

X_LD <- FOREST_START
W_LD <- FOREST_WIDTH

X_FWD <- X_LD + W_LD + FOREST_GAP
W_FWD <- FOREST_WIDTH

X_REV <- X_FWD + W_FWD + FOREST_GAP
W_REV <- FOREST_WIDTH

# ============================================================
# 2. Helper functions
# ============================================================

norm <- function(x) {
  x <- tolower(trimws(as.character(x)))
  gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", x))
}

read_tbl <- function(file, needed, what) {

  if (!file.exists(file)) {
    stop("Missing ", what, ": ", file)
  }

  d <- fread(file)
  setnames(d, make.unique(norm(names(d))))

  miss <- setdiff(needed, names(d))

  if (length(miss)) {
    stop(
      what,
      " missing columns: ",
      paste(miss, collapse = ", ")
    )
  }

  # Keep only plotting/audit inputs; other analysis diagnostics are unnecessary here.
  optional <- if (what %in% c("LDSC", "Full LDSC")) {
    c("trait1", "fdr")
  } else if (what == "MR") {
    "nsnp"
  } else {
    character()
  }
  columns <- intersect(c(needed, optional), names(d))
  d[, ..columns]
}

# Map each displayed row to exactly ONE original external phenotype.
# Never use regular expressions or clinical-similarity matching here.
mk <- function(group, label, id) {
  data.table(group = group, label = label, trait_id = id)
}

# Panel A legend: ** BH-FDR < 0.05; * nominal P < 0.05 (not FDR significant).
star <- function(p, fdr) {
  if (is.finite(fdr) && fdr < FDR_CUT) return("**")
  if (is.finite(p) && p < P_CUT) return("*")
  ""
}

# Warn about missing statistical data without replacing it with a similar phenotype.
report_missing <- function(x, what) {
  if (length(x)) warning(what, ": ", paste(x, collapse = ", "), call. = FALSE)
}


# ============================================================
# 3. Drawing functions
# ============================================================

TXT <- function(
  s, x, y,
  size = FS_TRAIT,
  bold = FALSE,
  italic = FALSE,
  just = "left",
  rot = 0,
  col = INK
) {

  grid::grid.text(
    as.character(s),
    x = grid::unit(x, "in"),
    y = grid::unit(y, "in"),
    just = just,
    rot = rot,
    gp = grid::gpar(
      fontfamily = "sans",
      fontsize = size,
      fontface = if (bold) {
        "bold"
      } else if (italic) {
        "italic"
      } else {
        "plain"
      },
      col = col,
      lineheight = 1.02
    )
  )
}

SEG <- function(
  x0, y0, x1, y1,
  col = RULE,
  lwd = 2, # Line width.
  lty = 1
) {

  grid::grid.segments(
    grid::unit(x0, "in"),
    grid::unit(y0, "in"),
    grid::unit(x1, "in"),
    grid::unit(y1, "in"),
    gp = grid::gpar(
      col = col,
      lwd = lwd,
      lty = lty
    )
  )
}

RECT <- function(x, y, w, h, fill, border = NA) {

  grid::grid.rect(
    x = grid::unit(x, "in"),
    y = grid::unit(y, "in"),
    width = grid::unit(w, "in"),
    height = grid::unit(h, "in"),
    just = c("left", "bottom"),
    gp = grid::gpar(
      fill = fill,
      col = border,
      lwd = 0.7
    )
  )
}

FOREST <- function(
  lo, est, hi,
  y, mapper, col, sig
) {

  if (!all(is.finite(c(lo, est, hi)))) {
    return(invisible(NULL))
  }

  SEG(
    mapper(lo), y,
    mapper(hi), y,
    col, CI_LWD
  )

  grid::grid.points(
    grid::unit(mapper(est), "in"),
    grid::unit(y, "in"),
    pch = 16,
    size = grid::unit(POINT_MM, "mm"),
    gp = grid::gpar(col = col, fill = col)
  )

  if (!is.na(sig) && nzchar(sig)) {

    TXT(
      sig,
      mapper(est),
      y + STAR_Y_OFFSET,
      FS_A_STAR,
      bold = TRUE,
      just = "center"
    )
  }
}

AXIS <- function(
  x, w, mapper, ticks,
  y, title, digits = 2
) {

  SEG(x, y, x + w, y, INK, 0.65)

  for (v in ticks) {

    xx <- mapper(v)

    if (
      !is.finite(xx) ||
      xx < x - 0.001 ||
      xx > x + w + 0.001
    ) {
      next
    }

    SEG(
      xx, y,
      xx, y - 0.055,
      INK, 0.65
    )

    TXT(
      format(
        round(v, digits),
        trim = TRUE,
        scientific = FALSE
      ),
      xx,
      y - 0.15,
      FS_AXIS,
      just = "center"
    )
  }

  TXT(
    title,
    x + w / 2,
    y - 0.36,
    FS_AXIS,
    just = "center"
  )
}


# ============================================================
# 4. Panel A traits
# ============================================================

# These identities are based on the *same* named phenotypes in LDSC and MR.
# In particular, the two similarly named cerebral-artery phenotypes and the
# three CKD/renal phenotypes must never be matched interchangeably.
A <- rbindlist(list(
  mk("Ocular", "Glaucoma", "Glaucoma"),
  mk("Ocular", "Macular/posterior pole\ndegeneration",
     "Degeneration_of_macula_and_posterior_pole_of_retina"),
  mk("Ocular", "Hereditary retinal dystrophies",
     "Hereditary_retinal_dystrophies"),
  mk("Ocular", "Myopia", "Myopia"),

  mk("Cardiovascular", "Hypertension", "Hypertension"),
  mk("Cardiovascular", "Coronary atherosclerosis",
     "Coronary_atherosclerosis"),
  mk("Cardiovascular", "Myocardial infarction", "Myocardial_infarction"),

  mk("Cerebrovascular", "Cerebral ischemia", "Cerebral_ischemia"),
  mk("Cerebrovascular", "Occlusion of cerebral arteries\nwith cerebral infarction",
     "Occlusion_of_cerebral_arteries_with_cerebral_infarction"),
  mk("Cerebrovascular", "Cerebral aneurysm", "Cerebral_aneurysm"),

  mk("Metabolic", "Diabetic retinopathy", "Diabetic_retinopathy"),
  mk("Metabolic", "Hypopotassemia (low potassium)", "Hypopotassemia"),

  # Figure shorthand: Chronic kidney disease.
  # EXACT underlying external phenotype: Chronic renal failure [CKD].
  # Do not substitute the distinct Hypertensive chronic kidney disease trait.
  # The MR result is looked up independently using this exact same ID;
  # if absent in the FULL MR file, its MR estimate is displayed as NA.
  mk("Renal", "Chronic kidney disease",
     "Chronic_renal_failure_CKD_"),
  mk("Renal", "Renal failure", "Renal_failure")
))

A[, `:=`(
  trait_key = norm(trait_id),
  plot_label = label,
  plot_col = unname(GROUP_COLORS[group])
)]
A[, row_h := fifelse(
  grepl("\n", plot_label, fixed = TRUE), A_DOUBLE_H, A_SINGLE_H
)]

stopifnot(nrow(A) == 14L, uniqueN(A$trait_key) == 14L,
          !anyNA(A$plot_col))


# ============================================================
# 5. LDSC
# ============================================================

L <- read_tbl(LDSC_FILE,
              c("description", "rg", "rg_se", "rg_p", "fdr"), "LDSC")
L[, source_rank := 0L]

if (nzchar(LDSC_ALL_FILE)) {
  LA <- read_tbl(LDSC_ALL_FILE,
                 c("description", "rg", "rg_se", "rg_p"), "Full LDSC")
  if (!"fdr" %in% names(LA)) LA[, fdr := NA_real_]
  LA[, source_rank := 1L]
  L <- rbindlist(list(L, LA), use.names = TRUE, fill = TRUE)
}

L[, `:=`(
  dkey = norm(description),
  rg = as.numeric(rg),
  rg_se = as.numeric(rg_se),
  rg_p = as.numeric(rg_p),
  fdr = as.numeric(fdr)
)]

# The primary LDSC file is RVOD-specific. Filter on its phenotype field
# if the input contains multiple retinal phenotypes.
if ("trait1" %in% names(L)) {
  L <- L[grepl("^rvod", norm(trait1))]
}

dup_L <- L[, .N, by = .(source_rank, dkey)][N > 1L]
if (nrow(dup_L)) {
  print(dup_L)
  stop("Duplicate LDSC rows for one normalized phenotype and source")
}
setorder(L, source_rank)
L <- L[!duplicated(dkey)]

# EXACT equality only. No regex, best-P selection, or alias fallback.
li <- match(A$trait_key, L$dkey)
A[, `:=`(
  ldsc_matched = L$description[li],
  rg = L$rg[li],
  rg_se = L$rg_se[li],
  rg_p = L$rg_p[li],
  rg_fdr = L$fdr[li]
)]

report_missing(A[is.na(ldsc_matched), trait_id], "Unmatched LDSC phenotypes")
if (any(!is.finite(A$rg) | !is.finite(A$rg_se) | A$rg_se <= 0)) {
  stop("LDSC estimate missing/invalid for panel A; inspect the exact IDs")
}

A[, `:=`(rg_lo = rg - 1.96 * rg_se,
          rg_hi = rg + 1.96 * rg_se)]
A[, ldsc_star := vapply(seq_len(.N),
                         function(i) star(rg_p[i], rg_fdr[i]), character(1))]


# ============================================================
# 6. Bidirectional MR
# MR input: trait IDs, direction, method, nsnp, b, se, pval and FDR.
# Odds ratios and confidence intervals are calculated below from b and se.
# ============================================================

M <- read_tbl(MR_FILE,
  c("retinal_trait", "external_trait", "direction", "method",
    "b", "se", "pval", "fdr"), "MR")
if (!"nsnp" %in% names(M)) M[, nsnp := NA_integer_]

M[, `:=`(
  retinal_key = norm(retinal_trait),
  ext_key = norm(external_trait),
  dir_key = norm(direction),
  method_key = norm(method),
  b = as.numeric(b),
  se = as.numeric(se),
  pval = as.numeric(pval),
  fdr = as.numeric(fdr),
  nsnp = as.integer(nsnp)
)]

M <- M[retinal_key == "rvod" &
         dir_key %in% c("trait_to_retinal", "retinal_to_trait") &
         method_key %in% c("inverse_variance_weighted", "wald_ratio") &
         is.finite(b) & is.finite(se) & se > 0]
if (!nrow(M[dir_key == "retinal_to_trait"])) {
  stop("MR_primary.tsv does not contain RVOD -> trait MR results")
}

# Each phenotype x direction x method must have at most one result.
mr_dup <- M[, .N, by = .(ext_key, dir_key, method_key)][N > 1L]
if (nrow(mr_dup)) {
  print(mr_dup)
  stop("Duplicate primary-MR methods for an identical phenotype/direction")
}
M[, method_rank := fifelse(method_key == "inverse_variance_weighted", 1L, 2L)]

for (prefix in c("fwd", "rev")) {
  cols <- paste0(prefix,
                 c("_matched", "_method", "_nsnp", "_b", "_se", "_p", "_fdr"))
  A[, (cols) := list(NA_character_, NA_character_, NA_integer_,
                     NA_real_, NA_real_, NA_real_, NA_real_)]
  wanted <- if (prefix == "fwd") "trait_to_retinal" else "retinal_to_trait"

  for (i in seq_len(nrow(A))) {
    # EXACT phenotype identity; no LDSC-derived aliases or regex.
    h <- copy(M[dir_key == wanted & ext_key == A$trait_key[i]])
    if (!nrow(h)) next
    setorder(h, method_rank, pval)
    A[i, (cols) := list(
      as.character(h$external_trait[1]), as.character(h$method[1]),
      h$nsnp[1], h$b[1], h$se[1], h$pval[1], h$fdr[1]
    )]
  }
}

A[, `:=`(
  fwd_or = exp(fwd_b),
  fwd_lo = exp(fwd_b - 1.96 * fwd_se),
  fwd_hi = exp(fwd_b + 1.96 * fwd_se),
  rev_or = exp(rev_b),
  rev_lo = exp(rev_b - 1.96 * rev_se),
  rev_hi = exp(rev_b + 1.96 * rev_se)
)]
A[, fwd_star := vapply(seq_len(.N),
                        function(i) star(fwd_p[i], fwd_fdr[i]), character(1))]
A[, rev_star := vapply(seq_len(.N),
                        function(i) star(rev_p[i], rev_fdr[i]), character(1))]

# Fail fast on mislabeled matched rows. NA is permitted for a genuinely
# unavailable or nonsignificant MR result; it is not filled by another trait.
stopifnot(all(norm(A$ldsc_matched) == A$trait_key),
          all(is.na(A$fwd_matched) | norm(A$fwd_matched) == A$trait_key),
          all(is.na(A$rev_matched) | norm(A$rev_matched) == A$trait_key))
report_missing(A[is.na(fwd_matched), trait_id], "Missing exact forward MR rows")
report_missing(A[is.na(rev_matched), trait_id], "Missing exact reverse MR rows")

# Version-control checks against the source data supplied for this figure.
# They check the *input*, not the graphics, catching accidental file swaps.
if (CHECK_DATA_VERSION) {
  check_anchor <- function(id, field, target, tol = 1e-5) {
    v <- A[trait_key == norm(id), get(field)]
    if (length(v) != 1L || !is.finite(v) || abs(v - target) > tol) {
      stop("Unexpected ", field, " for ", id, ": expected ",
           target, "; found ", if (length(v)) v else "missing",
           ". Check analysis release and phenotype mapping.")
    }
  }
  check_anchor("Occlusion_of_cerebral_arteries_with_cerebral_infarction",
               "rg", 0.518392387690872)
  check_anchor("Occlusion_of_cerebral_arteries_with_cerebral_infarction",
               "fwd_b", 0.276061257388501)
  # S9a: Chronic renal failure [CKD] (NOT hypertensive CKD).
  check_anchor("Chronic_renal_failure_CKD_",
               "rg", 0.374868252416622)
  check_anchor("Chronic_renal_failure_CKD_",
               "rg_fdr", 1.14430350677668e-12)
  # No forward-MR anchor: S11a contains FDR-significant rows only and
  # does not list this phenotype. Read the exact row from MR_primary.tsv.
  check_anchor("Hypopotassemia", "fwd_b", 0.223247144776291)
  check_anchor("Hypopotassemia", "rev_b", 0.213005826313024)
}

# Audit every plotted number back to its named source and direction.
AUDIT_A <- A[, .(
  group, plot_label, requested_trait_id = trait_id,
  ldsc_source_trait = ldsc_matched, rg, rg_se, rg_p, rg_fdr,
  forward_source_trait = fwd_matched, forward_method = fwd_method,
  forward_nsnp = fwd_nsnp, forward_beta = fwd_b, forward_se = fwd_se,
  forward_p = fwd_p, forward_fdr = fwd_fdr,
  forward_OR = fwd_or, forward_OR_low = fwd_lo, forward_OR_high = fwd_hi,
  reverse_source_trait = rev_matched, reverse_method = rev_method,
  reverse_nsnp = rev_nsnp, reverse_beta = rev_b, reverse_se = rev_se,
  reverse_p = rev_p, reverse_fdr = rev_fdr,
  reverse_OR = rev_or, reverse_OR_low = rev_lo, reverse_OR_high = rev_hi,
  ldsc_significance = ldsc_star, forward_significance = fwd_star,
  reverse_significance = rev_star
)]
fwrite(AUDIT_A, file.path(OUT, paste0(STEM, "_SOURCE_AUDIT.tsv")),
       sep = "\t", na = "NA")


# ============================================================
# 7. Panel B: extract exact locus-trait COLOC pairs
# ============================================================
# Start with nine ocular and vascular external traits.
# Retain a trait only if at least one of the eight loci has valid PP.H4 >= 0.5.
# No posterior probabilities are hardcoded.
B_IDS <- c(
  "Glaucoma",
  "Degeneration_of_macula_and_posterior_pole_of_retina",
  "Myopia",
  "Hypertension",
  "Coronary_atherosclerosis",
  "Myocardial_infarction",
  "Cerebral_ischemia",
  "Occlusion_of_cerebral_arteries_with_cerebral_infarction",
  "Cerebral_aneurysm"
)
B <- A[match(norm(B_IDS), trait_key), .(group, trait_id, trait_key, plot_label)]
stopifnot(nrow(B) == length(B_IDS), !anyNA(B$trait_key),
          !anyDuplicated(B$trait_key))
B[, trait_order := .I]

LOCI <- data.table(
  snp = c("rs7535263", "rs225712", "rs62434122", "rs4595106",
          "rs9644862", "rs1076813", "rs12325821", "rs5757572"),
  gene = c("CFH", "VTA1", "PLEKHG1", "RP1", "CDKN2B-AS1",
           "SH3PXD2A", "SMG6", "PDGFB"),
  locus_order = 1:8
)

C0 <- read_tbl(COLOC_FILE, c("trait", "lead_snp", "pp_h4", "status"), "COLOC")
C0[, `:=`(trait_key = norm(trait), snp = norm(lead_snp),
          pp4_raw = as.numeric(pp_h4),
          status_key = tolower(trimws(as.character(status))))]
SOURCE <- C0[snp %in% LOCI$snp & trait_key %in% B$trait_key,
             .(trait_key, snp, source_trait = as.character(trait), pp4_raw, status_key)]
if (nrow(SOURCE[, .N, by = .(trait_key, snp)][N > 1L])) {
  stop("Duplicate trait-locus COLOC results. Check COLOC_FILE.")
}

# Keep every pair for audit, including failed/unavailable estimates.
PAIRS <- CJ(trait_order = B$trait_order, locus_order = LOCI$locus_order)
PAIRS <- merge(PAIRS, B, by = "trait_order", all.x = TRUE)
PAIRS <- merge(PAIRS, LOCI, by = "locus_order", all.x = TRUE)
PAIRS <- merge(PAIRS, SOURCE, by = c("trait_key", "snp"), all.x = TRUE)
setorder(PAIRS, trait_order, locus_order)
stopifnot(nrow(PAIRS) == nrow(B) * nrow(LOCI))
PAIRS[, available := !is.na(status_key) & status_key == "ok" &
        is.finite(pp4_raw) & pp4_raw >= 0 & pp4_raw <= 1]
PAIRS[, pp4 := fifelse(available, pp4_raw, NA_real_)]
PAIRS[, evidence := fcase(
  !available, "Unavailable",
  pp4 >= B_STRONG_CUT, "Strong",
  pp4 >= B_MODERATE_CUT, "Moderate",
  default = "Below threshold"
)]
PAIRS[, coloc_star := fcase(
  evidence == "Strong", "**",
  evidence == "Moderate", "*",
  default = ""
)]
# Filter entire trait rows, not individual cells. Keep all eight loci.
B_KEEP <- unique(PAIRS[available & pp4 >= B_MODERATE_CUT, trait_key])
B_REMOVED <- B[!trait_key %in% B_KEEP, trait_id]
PAIRS[, displayed := trait_key %in% B_KEEP]

# Audit all candidate combinations, including omitted rows and missing estimates.
B_AUDIT <- PAIRS[, .(gene, lead_snp = snp, group, trait_id,
                    source_trait, PP_H4_raw = pp4_raw, PP_H4 = pp4,
                    status = status_key, available, evidence, coloc_star, displayed)]
B <- B[trait_key %in% B_KEEP]
PAIRS <- PAIRS[displayed == TRUE]
if (!nrow(B)) stop("No candidate trait has valid PP.H4 >= 0.5.")
stopifnot(nrow(PAIRS) == nrow(B) * nrow(LOCI))
if (any(!PAIRS$available)) {
  warning(sum(!PAIRS$available), " of ", nrow(PAIRS),
          " displayed COLOC pairs unavailable; marked with x.", call. = FALSE)
}

# Counts refer to displayed traits only.
B_COUNTS <- PAIRS[, .(N_pairs = .N, N_available = sum(available),
                     N_moderate = sum(evidence == "Moderate"),
                     N_strong = sum(evidence == "Strong")),
                 by = .(locus_order, gene, lead_snp = snp)]
setorder(B_COUNTS, locus_order)

# Equal cell height for all traits, including two-line labels.
B[, row_h_b := B_ROW_H]
GB <- unique(B$group)
B_H <- B_TOP_PAD + sum(B$row_h_b) +
  (length(GB) - 1L) * B_GROUP_GAP + B_FOOTER_H

# ============================================================
# 8. Vertical layout
# ============================================================
GA <- unique(A$group)
A_TOP_TO_AXIS <- 1.03 + sum(A$row_h) +
  length(GA) * (A_BAR_H + A_BAR_TO_ROWS) +
  (length(GA) - 1L) * A_GROUP_GAP + 0.16
FIG_H <- A_TOP_TO_AXIS + AB_GAP + B_H
A_TITLE_Y <- FIG_H - 0.32
A_HEADER_Y <- FIG_H - 0.58
cursor <- FIG_H - 1.03

A[, y_a := NA_real_]
A_BOUNDS <- list()


for (g in GA) {

  bar_top <- cursor
  bar_bottom <- cursor - A_BAR_H

  cursor <- bar_bottom - A_BAR_TO_ROWS

  rows_top <- cursor

  for (i in which(A$group == g)) {

    A$y_a[i] <- cursor - A$row_h[i] / 2
    cursor <- cursor - A$row_h[i]
  }

  A_BOUNDS[[length(A_BOUNDS) + 1L]] <- data.table(
    group = g,
    bar_top = bar_top,
    bar_bottom = bar_bottom,
    rows_top = rows_top,
    rows_bottom = cursor
  )

  if (g != tail(GA, 1L)) {
    cursor <- cursor - A_GROUP_GAP
  }
}

A_BOUNDS <- rbindlist(A_BOUNDS)

A_AXIS_Y <- cursor - 0.16
B_TOP <- A_AXIS_Y - AB_GAP

# ============================================================
# 9. Forest x axes
# ============================================================

ldv <- c(
  -0.5, 0, 0.5, 1,
  A$rg_lo, A$rg_hi
)

LD_RANGE <- range(
  ldv[is.finite(ldv)]
) + c(-0.04, 0.04)


fwv <- c(
  0.5, 1, 2, 4,
  A$fwd_lo, A$fwd_hi
)

FW_RANGE <- range(
  log(fwv[is.finite(fwv) & fwv > 0])
) + c(-0.045, 0.045)


rvv <- c(
  0.6, 1, 2, 4,
  A$rev_lo, A$rev_hi
)

RV_RANGE <- range(
  log(rvv[is.finite(rvv) & rvv > 0])
) + c(-0.045, 0.045)


xld <- function(v) {
  X_LD +
    (v - LD_RANGE[1]) /
    diff(LD_RANGE) * W_LD
}

xfw <- function(v) {
  X_FWD +
    (log(v) - FW_RANGE[1]) /
    diff(FW_RANGE) * W_FWD
}

xrv <- function(v) {
  X_REV +
    (log(v) - RV_RANGE[1]) /
    diff(RV_RANGE) * W_REV
}


or_ticks <- function(
  mapper,
  xmin,
  xmax,
  min_gap = 0.40
) {

  pool <- c(
    0.25, 0.5, 0.75, 1,
    1.25, 1.5, 2, 3,
    4, 6, 8, 12
  )

  pool <- pool[
    vapply(
      pool,
      function(v) {

        xx <- mapper(v)

        is.finite(xx) &&
          xx >= xmin &&
          xx <= xmax
      },
      logical(1)
    )
  ]

  if (!length(pool)) {
    return(numeric(0))
  }

  chosen <- if (1 %in% pool) {
    1
  } else {
    pool[which.min(abs(log(pool)))]
  }

  for (v in pool[order(abs(log(pool)))]) {

    if (all(
      abs(mapper(v) - mapper(chosen)) >= min_gap
    )) {
      chosen <- c(chosen, v)
    }
  }

  sort(unique(chosen))
}

FWD_TICKS <- or_ticks(
  xfw,
  X_FWD,
  X_FWD + W_FWD
)

REV_TICKS <- or_ticks(
  xrv,
  X_REV,
  X_REV + W_REV
)


# ============================================================
# 10. Draw Panel A
# ============================================================

draw_panel_A <- function() {

  # ----------------------------------------------------------
  # Panel A: title and headers
  # ----------------------------------------------------------

  TXT(
    "A",
    PANEL_X,
    A_TITLE_Y,
    FS_PANEL,
    bold = TRUE
  )

  TXT(
    "Trait",
    X_TRAIT,
    A_HEADER_Y,
    FS_HEAD,
    bold = TRUE
  )


  headers <- data.table(

    x = c(
      X_LD + W_LD / 2,
      X_FWD + W_FWD / 2,
      X_REV + W_REV / 2
    ),

    title = c(
      "LDSC",
      "MR: trait -> RVOD",
      "MR: RVOD -> trait"
    ),

    sub = c(
      "rg (95% CI)",
      "OR (95% CI)",
      "OR (95% CI)"
    )
  )


  for (j in seq_len(nrow(headers))) {

    TXT(
      headers$title[j],
      headers$x[j],
      A_HEADER_Y,
      FS_HEAD,
      bold = TRUE,
      just = "center"
    )

    TXT(
      headers$sub[j],
      headers$x[j],
      A_HEADER_Y - 0.2,
      FS_SUBHEAD,
      just = "center"
    )
  }

SEG(
  A_LEFT,
  A_HEADER_Y - 0.36,
  A_RIGHT,
  A_HEADER_Y - 0.36,
  "#D4DEE6",
  1.5
)


  # ----------------------------------------------------------
  # Panel A: category strips
  # ----------------------------------------------------------

  for (k in seq_len(nrow(A_BOUNDS))) {

    z <- A_BOUNDS[k]

    RECT(
      A_LEFT,
      z$bar_bottom,
      A_RIGHT - A_LEFT,
      z$bar_top - z$bar_bottom,
      BAR_FILL
    )

    TXT(
      z$group,
      X_TRAIT,
      (z$bar_top + z$bar_bottom) / 2,
      FS_GROUP,
      bold = TRUE
    )
  }


  # Reference lines

  for (xx in c(
    xld(0),
    xfw(1),
    xrv(1)
  )) {

    SEG(
      xx,
      A_AXIS_Y + 0.11,
      xx,
      A_HEADER_Y - 0.39,
      GRAY,
      0.7,
      2
    )
  }


  # ----------------------------------------------------------
  # Panel A: forest plots
  # ----------------------------------------------------------

  for (i in seq_len(nrow(A))) {

    z <- A[i]

    TXT(
      z$plot_label,
      X_TRAIT,
      z$y_a,
      FS_TRAIT
    )


    # LDSC

    if (is.finite(z$rg)) {

      FOREST(
        z$rg_lo,
        z$rg,
        z$rg_hi,
        z$y_a,
        xld,
        z$plot_col,
        z$ldsc_star
      )

    } else {

      TXT(
        "NA",
        X_LD + W_LD / 2,
        z$y_a,
        FS_AXIS,
        just = "center",
        col = GRAY
      )
    }


    # MR: trait -> RVOD

    if (is.finite(z$fwd_or)) {

      FOREST(
        z$fwd_lo,
        z$fwd_or,
        z$fwd_hi,
        z$y_a,
        xfw,
        z$plot_col,
        z$fwd_star
      )

    } else {

      TXT(
        "NA",
        X_FWD + W_FWD / 2,
        z$y_a,
        FS_AXIS,
        just = "center",
        col = GRAY
      )
    }


    # MR: RVOD -> trait

    if (is.finite(z$rev_or)) {

      FOREST(
        z$rev_lo,
        z$rev_or,
        z$rev_hi,
        z$y_a,
        xrv,
        z$plot_col,
        z$rev_star
      )

    } else {

      TXT(
        "NA",
        X_REV + W_REV / 2,
        z$y_a,
        FS_AXIS,
        just = "center",
        col = GRAY
      )
    }
  }


  # A axes

  AXIS(
    X_LD,
    W_LD,
    xld,
    c(-0.5, 0, 0.5, 1),
    A_AXIS_Y,
    "Genetic correlation (rg)",
    1
  )

  AXIS(
    X_FWD,
    W_FWD,
    xfw,
    FWD_TICKS,
    A_AXIS_Y,
    "Odds ratio (OR)",
    2
  )

  AXIS(
    X_REV,
    W_REV,
    xrv,
    REV_TICKS,
    A_AXIS_Y,
    "Odds ratio (OR)",
    2
  )


}

# ============================================================
# 11. Draw Panel B: original blue PP.H4 heatmap
# ============================================================
# The fixed 0-1 color scale is shared by all traits and all loci.
B_PALETTE <- colorRampPalette(c(B_LOW_COL, B_HIGH_COL))(256)
pp_color <- function(v) B_PALETTE[1L + round(255 * v)]

B_CELL_W <- (B_GRID_RIGHT - B_GRID_LEFT) / nrow(LOCI)
LOCI[, x_b := B_GRID_LEFT + (locus_order - 0.5) * B_CELL_W]
B[, y_b := NA_real_]
cursor_b <- B_TOP - B_TOP_PAD
for (g in GB) {
  for (i in which(B$group == g)) {
    B$y_b[i] <- cursor_b - B$row_h_b[i] / 2
    cursor_b <- cursor_b - B$row_h_b[i]
  }
  if (g != tail(GB, 1L)) cursor_b <- cursor_b - B_GROUP_GAP
}
B_GRID_BOTTOM <- cursor_b
B_GRID_TOP <- B_TOP - B_TOP_PAD

PAIRS[, `:=`(
  x_b = LOCI$x_b[match(locus_order, LOCI$locus_order)],
  y_b = B$y_b[match(trait_order, B$trait_order)],
  row_h_b = B$row_h_b[match(trait_order, B$trait_order)]
)]

# Choose dark or white stars according to actual background contrast.
star_color <- function(fill) {
  rgb <- as.numeric(col2rgb(fill)) / 255
  linear <- ifelse(rgb <= 0.04045, rgb / 12.92,
                   ((rgb + 0.055) / 1.055)^2.4)
  lum <- sum(linear * c(0.2126, 0.7152, 0.0722))
  if (1.05 / (lum + 0.05) >= (lum + 0.05) / 0.05) "#FFFFFF" else "#20262C"
}

draw_pp_legend <- function() {
  # Scale legend height for very small numbers of retained traits.
  legend_h <- min(B_LEGEND_H, (B_GRID_TOP - B_GRID_BOTTOM) * 0.65)
  bar_y <- (B_GRID_TOP + B_GRID_BOTTOM - legend_h) / 2
  TXT("PP.H4", B_LEGEND_X, bar_y + legend_h + 0.20,
      B_LEGEND_TITLE_FS, bold = TRUE)
  n <- length(B_PALETTE)
  for (j in seq_len(n)) {
    RECT(B_LEGEND_X, bar_y + (j - 1L) * legend_h / n,
         B_LEGEND_W, legend_h / n + 0.0005, B_PALETTE[j])
  }
  for (v in c(0, 0.5, 0.8, 1)) {
    TXT(sprintf("%.1f", v), B_LEGEND_X + B_LEGEND_W + 0.09,
        bar_y + v * legend_h, B_LEGEND_TICK_FS)
  }
}

draw_panel_B <- function() {
  TXT("B", PANEL_X, B_TOP - 0.09, FS_PANEL, bold = TRUE)

  # Original style: trait labels on the left, no colored bars or headings.
  for (i in seq_len(nrow(B))) {
    TXT(B$plot_label[i], B_TRAIT_RIGHT, B$y_b[i], B_TRAIT_FS, just = "right")
  }

  for (i in seq_len(nrow(PAIRS))) {
    z <- PAIRS[i]
    fill <- if (z$available) pp_color(z$pp4) else B_NA_COL
    grid::grid.rect(x = grid::unit(z$x_b, "in"), y = grid::unit(z$y_b, "in"),
              width = grid::unit(B_CELL_W, "in"), height = grid::unit(z$row_h_b, "in"),
              gp = grid::gpar(fill = fill, col = B_CELL_BORDER, lwd = B_CELL_LWD))
    if (!z$available) {
      TXT("x", z$x_b, z$y_b, B_STAR_FS, just = "center", col = "#66717B")
    } else if (nzchar(z$coloc_star)) {
      TXT(z$coloc_star, z$x_b, z$y_b, B_STAR_FS, bold = TRUE,
          just = "center", col = "#FFFFFF")
    }
  }

  # Gene names remain in chromosome order and below the heatmap.
  for (j in seq_len(nrow(LOCI))) {
    grid::grid.text(LOCI$gene[j],
              x = grid::unit(LOCI$x_b[j] + 0.02, "in"),
              y = grid::unit(B_GRID_BOTTOM - 0.15, "in"),
              just = c("right", "center"), rot = B_GENE_ANGLE,
              gp = grid::gpar(fontfamily = "sans", fontsize = B_GENE_FS,
                        fontface = "italic", col = INK))
  }
  draw_pp_legend()
  if (any(!PAIRS$available)) {
    TXT("x: unavailable COLOC result", B_TRAIT_RIGHT, 0.15,
        B_LEGEND_NOTE_FS, just = "right", col = "#66717B")
  }
}

draw_figure <- function() {
  draw_panel_A()
  draw_panel_B()
}

# ============================================================
# 12. Export audit tables and the complete A+B figure
# ============================================================
fwrite(A, file.path(OUT, paste0(STEM, "_panelA.tsv")), sep = "\t", na = "NA")
fwrite(B_AUDIT, file.path(OUT, paste0(STEM, "_panelB_summary.tsv")), sep = "\t", na = "NA")
fwrite(B_COUNTS, file.path(OUT, paste0(STEM, "_panelB_locus_counts.tsv")), sep = "\t", na = "NA")

PDF_FILE <- file.path(OUT, paste0(STEM, ".pdf"))
PNG_FILE <- file.path(OUT, paste0(STEM, ".png"))


# PDF: render directly to a new file device, not an interactive viewer.

grDevices::pdf(
  PDF_FILE,
  width = FIG_W,
  height = FIG_H,
  family = "Helvetica",
  bg = "white",
  useDingbats = FALSE
)

grid::grid.newpage()
draw_figure()
grDevices::dev.off()


# PNG

if (requireNamespace("ragg", quietly = TRUE)) {

  ragg::agg_png(
    PNG_FILE,
    width = FIG_W,
    height = FIG_H,
    units = "in",
    res = DPI,
    background = "white"
  )

} else if (capabilities("cairo")) {

  grDevices::png(
    PNG_FILE,
    width = FIG_W,
    height = FIG_H,
    units = "in",
    res = DPI,
    type = "cairo",
    bg = "white"
  )

} else {

  grDevices::png(
    PNG_FILE,
    width = FIG_W,
    height = FIG_H,
    units = "in",
    res = DPI,
    bg = "white"
  )
}

grid::grid.newpage()
draw_figure()
grDevices::dev.off()


cat("\n========== FIGURE COMPLETED ==========\n")
cat("Panel A traits:", nrow(A), "\n")
cat("Panel B displayed traits:", nrow(B), "\n")
cat("Panel B omitted traits:", if (length(B_REMOVED)) paste(B_REMOVED, collapse = "; ") else "None", "\n")
cat("Panel B pairs:", nrow(PAIRS), "\n")
cat("Panel B available pairs:", sum(PAIRS$available), "\n")
cat("Strong pairs:", sum(PAIRS$evidence == "Strong"), "\n")
cat("Moderate pairs:", sum(PAIRS$evidence == "Moderate"), "\n")
print(B_COUNTS)
cat("PDF:", PDF_FILE, "\n")
cat("PNG:", PNG_FILE, "\n")
