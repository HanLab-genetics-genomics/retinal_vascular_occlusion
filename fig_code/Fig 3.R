#!/usr/bin/env Rscript
# Purpose: Draw regional associations and gene-prioritization evidence for Figure 3.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_EUR_meta_munge.txt: full European RVOD GWAS (external).
#   RVOD_Figure3_AB/eTable7*.tsv: sampled gene evidence from TWAS, SMR, PoPS, FLAMES, COLOC and combined prioritization.
#   RVOD_Figure3_AB/RVOD.genes.out: sampled gene association statistics.
#   LD files or g1000.bed/.bim/.fam plus PLINK: external LD inputs; gene annotation uses installed EnsDb/org.Hs.eg.db.
# Outputs: Figure panels and audit tables under fig_output/locus_gene_prior; samples cannot reproduce the figure.
# R dependencies: AnnotationDbi, EnsDb.Hsapiens.v86, data.table, ggplot2, locuszoomr, org.Hs.eg.db, patchwork.
# Bundled tables contain at most 20 records and demonstrate format only.

library(data.table)
library(ggplot2)
library(locuszoomr)
library(EnsDb.Hsapiens.v86)
library(patchwork)
library(AnnotationDbi)
library(org.Hs.eg.db)

# 1. Settings ---------------------------------------------------------------
BASE <- "./code_package"
GWAS_FILE <- file.path(BASE, "data/GWAS/RVOD_EUR_meta_munge.txt")
SUPP <- file.path(BASE, "data/RVOD_Figure3_AB")
MAGMA_FILE <- file.path(BASE, "data/RVOD_Figure3_AB/RVOD.genes.out")
OLD_OUT <- file.path(BASE, "fig_output/locus_gene_prior")
OUT <- file.path(OLD_OUT, "new")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# Figure dimensions (inches). Keep the same scale for standalone and combined B.
FIG_WIDTH <- 16
LOCUS_HEIGHT <- 11.2
LD_KEY_HEIGHT <- 0.55
B_WIDTH <- 14.6
B_HEIGHT <- 5.7
B_SCALE <- FIG_WIDTH / B_WIDTH
MATRIX_HEIGHT <- B_HEIGHT * B_SCALE
FIG_HEIGHT <- LOCUS_HEIGHT + LD_KEY_HEIGHT + MATRIX_HEIGHT + 0.02
DPI <- 500
FONT_FAMILY <- "sans"

# Panel B settings
FONT_LEFT <- 14
FONT_GENE <- 14
FONT_LEFT_HEADER <- 14
FONT_RIGHT_HEADER <- 14
FONT_CELL_RIGHT <- 12.2
FONT_LEGEND <- 10.2
HEADER_ANGLE <- 45
ROW_STEP <- 1.00
METHOD_START <- 9.75
METHOD_STEP <- 0.97
TILE_W <- 0.92
TILE_H <- 0.88
EDGE_WIDTH <- 0.4

AB_GAP <- 0.02

# Use the final supplementary evidence criteria.
COLOC_CUTOFF <- 0.8
VERSION <- "COLOC_ge08"

# Deeper journal-inspired colours for Panel B (visual settings only).
COL_ROW <- "#FFFFFF"
COL_EMPTY <- "#FFFFFF"
COL_EDGE <- "#AAAAAA"
COL_EMPTY_EDGE <- "#AAAAAA"
COL_TEXT <- "#252525"
COL_NEAREST <- "#AABBCB"
COL_POPS <- "#A8CDE5"
COL_FLAMES <- "#C4A5D6"
COL_MAGMA <- c(light = "#FFE49A", medium = "#FFC15B", dark = "#F69A35")
COL_MOLECULAR <- c(light = "#D5E9B5", medium = "#A1CE7C", dark = "#68AE55")

methods_plot <- c("Nearest", "MAGMA", "PoPS", "FLAMES", "TWAS", "SMR", "COLOC")
methods <- c("Nearest", "MAGMA", "TWAS", "PWAS", "SMR", "PoPS", "FLAMES", "COLOC")
TIE_BREAK <- c("FLAMES", "PoPS", "SMR", "PWAS", "TWAS", "MAGMA", "Nearest", "COLOC")

# Panel A settings (original regional association plot) -------------------
FONT_LOCUS_AXIS   <- 10
FONT_LOCUS_LABEL  <- 10.5
LOCUS_GENE_CEX    <- 1
FONT_LEAD_SNP     <- 13.5
LEAD_LABEL_GAP   <- 1.20  # minimum vertical spacing for rsID
FONT_PANEL        <- 26
FONT_LD_LEGEND    <- 13
PANEL_GAP_PT      <- 7
FLANK             <- 500000
LOCUS_POINT_SIZE <- 2
LEAD_POINT_SIZE <- 5
MAX_GENES         <- 3
MAX_PRIOR_GENES   <- 2
LOCUS_TRACK_RATIO <- c(3.5, 2)

# Preserve the conventional LD r-squared colour order with stronger contrast.
LD_COLORS <- c(
  "#98A9B8",  # Missing LD
  "#377CB8",  # 0.0–0.2
  "#219CA8",  # 0.2–0.4
  "#4EAD70",  # 0.4–0.6
  "#E9AA32",  # 0.6–0.8
  "#D94D43",  # 0.8–1.0
  "#7944A0"   # Lead SNP
)
GENE_FILL <- "#76B7D0"
GENE_BORDER <- "#427FA6"

LD_DIR <- file.path(OUT, "ld")
OLD_LD_DIR <- file.path(OLD_OUT, "ld")
PLINK <- Sys.which("plink")
LD_REF <- "./code_package/data/LD_reference/g1000"
RECALC_LD <- FALSE

dir.create(LD_DIR, recursive = TRUE, showWarnings = FALSE)

# 2. Read final supplementary evidence -----------------------------------
# The matrix is the single source of truth for binary evidence and Score.
# Example tables keep gene/locus identifiers and fields used for filtering and display.
# SMR HEIDI P, FLAMES causal flags and all score/tie-break method flags are required.
prior <- fread(file.path(SUPP, "eTable7g_Gene_prioritization.tsv"),
               select = c("Lead_SNP", "ENSG", "Gene", methods, "Score"))
setnames(prior, "Lead_SNP", "SNP")

# unify legacy symbol to the current displayed symbol
prior[Gene == "OBFC1", Gene := "STN1"]

stopifnot(!anyDuplicated(prior[, .(SNP, Gene)]),
          all(as.matrix(prior[, ..methods]) %in% 0:1),
          all(prior$Score == rowSums(prior[, ..methods])),
          all(prior$Score >= 1))

# Lead coordinates and alleles from the same GWAS used for Panel A.
gwas <- fread(GWAS_FILE, select = c("SNP", "CHR", "BP", "A1", "A2", "BETA", "P"))
lead_gwas <- unique(gwas[SNP %chin% prior$SNP])
stopifnot(nrow(lead_gwas) == 8L, !anyDuplicated(lead_gwas$SNP),
          setequal(lead_gwas$SNP, prior$SNP))
prior <- merge(prior, lead_gwas, by = "SNP")

# MAGMA: calculate BH over the complete original gene-level test set.
# Apply the same symbol mapping and locus overlap as the export script.
mg <- fread(MAGMA_FILE, select = c("GENE", "CHR", "START", "STOP", "P"))
mg[, MAGMA_FDR := p.adjust(P, "BH")]
ids <- AnnotationDbi::mapIds(org.Hs.eg.db,
  keys = unique(as.character(mg$GENE)), keytype = "ENTREZID",
  column = "SYMBOL", multiVals = "first")
mg[, `:=`(Gene = toupper(unname(ids[as.character(GENE)])),
          CHR = as.character(CHR), START = as.numeric(START), STOP = as.numeric(STOP))]
mg[Gene == "OBFC1", Gene := "STN1"]
mg <- merge(mg[MAGMA_FDR < 0.05, .(Gene, CHR, START, STOP, MAGMA_FDR)],
            lead_gwas[, .(SNP, CHR = as.character(CHR), BP)],
            by = "CHR", allow.cartesian = TRUE)[
              START <= BP + 500000 & STOP >= BP - 500000,
              .(MAGMA_FDR = min(MAGMA_FDR)), by = .(SNP, Gene)]
prior <- merge(prior, mg, by = c("SNP", "Gene"), all.x = TRUE)

# TWAS: minimum tissue-specific FDR among significant tests.
tw <- fread(file.path(SUPP, "eTable7a_TWAS.tsv"),
  select = c("Tissue", "ENSG", "Gene", "FDR"))[
  !is.na(ENSG) & Tissue %in% c("Retina", "Whole blood", "Whole_Blood") &
    is.finite(FDR) & FDR < 0.05,
  .(TWAS_FDR = min(FDR)), by = ENSG]
prior <- merge(prior, tw, by = "ENSG", all.x = TRUE)

# SMR: use FDR and HEIDI P from the SAME qualifying test.
sm <- fread(file.path(SUPP, "eTable7c_SMR.tsv"),
  select = c("Tissue", "ENSG", "Gene", "FDR", "p_HEIDI"))[
  !is.na(ENSG) & is.finite(FDR) & FDR < 0.05 & p_HEIDI > 0.05]
setorder(sm, FDR, -p_HEIDI)
sm <- unique(sm, by = "ENSG")[, .(ENSG, SMR_FDR = FDR, SMR_HEIDI_P = p_HEIDI)]
prior <- merge(prior, sm, by = "ENSG", all.x = TRUE)

# PoPS: one score per locus and Ensembl gene, from the final export.
po <- fread(file.path(SUPP, "eTable7d_PoPS.tsv"),
  select = c("Lead_SNP", "ENSG", "Gene", "PoPS_Score"))[
  , .(SNP = Lead_SNP, ENSG, PoPS_Score)]
stopifnot(!anyDuplicated(po[, .(SNP, ENSG)]))
prior <- merge(prior, po, by = c("SNP", "ENSG"), all.x = TRUE)

# FLAMES: only prioritized genes in retained purity >= 0.5 credible sets.
fl <- fread(file.path(SUPP, "eTable7e_FLAMES.tsv"),
  select = c("Lead_SNP", "ENSG", "Gene", "FLAMES_scaled", "FLAMES_causal"))[
  FLAMES_causal == 1 & is.finite(FLAMES_scaled),
  .(FLAMES_Score = max(FLAMES_scaled)), by = .(SNP = Lead_SNP, ENSG)]
prior <- merge(prior, fl, by = c("SNP", "ENSG"), all.x = TRUE)

# COLOC: same tissue and PP.H4 criteria as the final evidence matrix.
co <- fread(file.path(SUPP, "eTable7f_COLOC.tsv"),
  select = c("Lead_SNP", "ENSG", "Gene", "Tissue", "PP.H4", "status"))[
  status == "ok" & !is.na(ENSG) & is.finite(PP.H4) &
    Tissue %in% c("Retina", "Whole_Blood", "Whole blood") & PP.H4 >= COLOC_CUTOFF,
  .(COLOC_PP.H4 = max(PP.H4)), by = .(SNP = Lead_SNP, ENSG)]
prior <- merge(prior, co, by = c("SNP", "ENSG"), all.x = TRUE)

# Check that every positive displayed indicator has its numerical evidence.
stopifnot(!anyDuplicated(prior[, .(SNP, Gene)]),
          all(prior[MAGMA == 1L, is.finite(MAGMA_FDR) & MAGMA_FDR >= 0 & MAGMA_FDR < 0.05]),
          all(prior[TWAS == 1L, is.finite(TWAS_FDR) & TWAS_FDR >= 0 & TWAS_FDR < 0.05]),
          all(prior[SMR == 1L, is.finite(SMR_FDR) & SMR_FDR >= 0 & SMR_FDR < 0.05 & SMR_HEIDI_P > 0.05]),
          all(prior[PoPS == 1L, is.finite(PoPS_Score)]),
          all(prior[FLAMES == 1L, is.finite(FLAMES_Score)]),
          all(prior[COLOC == 1L, is.finite(COLOC_PP.H4) & COLOC_PP.H4 >= COLOC_CUTOFF]))

# 3. Select one representative gene per locus ----------------------------
# Preserve the original tie-breaking order. PWAS remains in Score only.
setorderv(prior, c("CHR", "BP", "Score", TIE_BREAK, "Gene"),
          order = c(1L, 1L, -1L, rep(-1L, length(TIE_BREAK)), 1L), na.last = TRUE)
selected <- unique(prior, by = "SNP")
setorder(selected, CHR, BP)
stopifnot(nrow(selected) == 8L)
selected[, `:=`(EA_OA = paste(A1, A2, sep = "/"), Beta = BETA,
                y = rev(seq_len(.N)) * ROW_STEP)]
y_max <- max(selected$y)

# Keep the full GWAS for regional association plots.
gwas <- gwas[CHR %in% 1:22 & !is.na(SNP) & is.finite(BP) &
               is.finite(P) & P > 0 & P <= 1, .(SNP, CHR, BP, P)]
setorder(gwas, P)
gwas <- unique(gwas, by = "SNP")
INDEX_SNPS <- selected$SNP

# 4. Panel A: regional association plots ---------------------------------
auto_select_genes <- function(snp) {

  # Gene annotations from locuszoomr (copy before editing).
  tx <- copy(as.data.table(locs[[snp]]$TX))

  tx <- tx[!is.na(gene_name) & gene_name != ""]

  # One record per gene
  tx <- tx[, .(
    start = min(start),
    end = max(end),
    biotype = data.table::first(gene_biotype)
  ), by = gene_name]

  # Lead SNP position
  bp <- selected[SNP == snp, BP][1]

  # Distance from lead SNP to gene body
  tx[, distance := pmax(start - bp, bp - end, 0)]

  # Match current gene symbols to the older Ensembl annotation.
  # Keep the original protein-coding restriction of Panel A.
  tx[, Gene := gene_name]
  tx[Gene == "OBFC1", Gene := "STN1"]
  tx[Gene == "WDR96", Gene := "CFAP43"]
  tx[Gene == "GPR126", Gene := "ADGRG6"]
  tx[Gene == "C9ORF53", Gene := "CDKN2A-AS1"]
  candidates <- prior[SNP == snp, Gene]
  coding <- tx[biotype == "protein_coding"]
  candidates <- coding$gene_name[match(candidates, coding$Gene)]
  candidates <- head(unique(na.omit(candidates)), MAX_PRIOR_GENES)

  # Nearby protein-coding genes
  nearby <- tx[
    biotype == "protein_coding"
  ][order(distance, gene_name), gene_name]

  # Prioritization first, then nearest genes
  keep <- head(
    unique(c(candidates, nearby)),
    MAX_GENES
  )

  # Include the CDKN2B-AS1 candidate only when the Ensembl gene ID matches.
  if (snp == "rs9644862" && "gene_id" %in% names(locs[[snp]]$TX)) {
    raw_tx <- as.data.table(locs[[snp]]$TX)
    target <- selected[SNP == snp & Gene == "CDKN2B-AS1", ENSG]
    if (length(target) == 1L && !is.na(target)) {
      gene_id <- sub("\\.[0-9]+$", "", as.character(raw_tx$gene_id))
      hit <- unique(as.character(raw_tx$gene_name[
        !is.na(gene_id) & gene_id == sub("\\.[0-9]+$", "", target)]))
      hit <- hit[!is.na(hit) & nzchar(hit)]
      if (length(hit) == 1L) {
        keep <- head(unique(c(hit, keep)), MAX_GENES)
      } else {
        warning("CDKN2B-AS1 not uniquely matched in Ensembl v86; keeping original track.")
      }
    }
  }

  cat(snp, ":", paste(keep, collapse = ", "), "\n")

  return(keep)
}

# Retain verified ID replacements if needed for other lead variants.
LD_SNP_MAP <- c(rs10808889 = "rs369840034")

build_locus <- function(snp) {
  index <- gwas[SNP == snp][1]
  chr <- index$CHR
  bp <- index$BP
  ld_snp <- if (snp %in% names(LD_SNP_MAP)) LD_SNP_MAP[[snp]] else snp
  prefix <- file.path(LD_DIR, snp)
  ld_file <- paste0(prefix, ".ld")

  old_ld_file <- file.path(OLD_LD_DIR, paste0(snp, ".ld"))
  if (!RECALC_LD && !file.exists(ld_file) && file.exists(old_ld_file)) {
    ld_file <- old_ld_file
  }

  if (RECALC_LD || !file.exists(ld_file)) {
    status <- system2(PLINK, args = c(
      "--bfile", LD_REF,
      "--chr", chr,
      "--from-bp", max(1, bp - FLANK),
      "--to-bp", bp + FLANK,
      "--r2", "--ld-snp", ld_snp,
      "--ld-window", 999999,
      "--ld-window-kb", FLANK / 1000,
      "--ld-window-r2", 0,
      "--out", prefix
    ), stdout = paste0(prefix, ".stdout.log"),
       stderr = paste0(prefix, ".stderr.log"))
    if (status != 0 || !file.exists(ld_file)) {
      stop("PLINK LD failed for ", snp, ". See ", prefix, ".log")
    }
  }

  raw <- fread(ld_file)
  ld <- rbindlist(list(
    raw[SNP_A == ld_snp, .(SNP = SNP_B, R2 = as.numeric(R2))],
    raw[SNP_B == ld_snp, .(SNP = SNP_A, R2 = as.numeric(R2))]
  ))
  ld[SNP == ld_snp, SNP := snp]
  ld <- rbind(ld[SNP != snp], data.table(SNP = snp, R2 = 1))
  setorder(ld, SNP, -R2)
  ld <- unique(ld, by = "SNP")

  region <- gwas[CHR == chr & BP >= bp - FLANK & BP <= bp + FLANK]
  region <- merge(region, ld, by = "SNP", all.x = TRUE, sort = FALSE)

  # SNP outline color
  region[, col := "#000000"]

  fwrite(region, file.path(OUT, paste0(snp, "_locus_", VERSION, ".tsv")), sep = "\t", quote = FALSE)

  locus(
    data = region, index_snp = snp, flank = FLANK,
    ens_db = "EnsDb.Hsapiens.v86",
    chrom = "CHR", pos = "BP", p = "P", labs = "SNP", LD = "R2"
  )
}

locs <- setNames(lapply(INDEX_SNPS, build_locus), INDEX_SNPS)

# ============================================================
# Panel A: regional association plots, 4 columns x 2 rows
# ============================================================

make_locus_plot <- function(snp, i) {

  keep_genes <- auto_select_genes(snp)

  loc <- locs[[snp]]

  # Keep original annotation names for selection; rename only display labels
  # in the custom track below so locuszoomr cannot restore a cached old label.

  # ==========================================================
  # 1. Lead SNP information
  # ==========================================================

  index <- gwas[SNP == snp][1]

  lead_x <- index$BP / 1e6
  lead_y <- -log10(index$P)

  # Add space above the highest SNP for its label
  y_max <- max(-log10(as.numeric(loc$data[[loc$p]])), lead_y, na.rm = TRUE)
  label_gap <- max(LEAD_LABEL_GAP, 0.09 * y_max)

  lead_data <- data.frame(
    x = lead_x,
    y = lead_y,
    label_y = y_max + label_gap,
    label = snp
  )

  # LocusZoom scatter plot
  p_top <- gg_scatter(
    loc,
    xticks = FALSE,
    labels = NULL,
    legend_pos = NULL,
    cex.axis = FONT_LOCUS_AXIS / 10,
    cex.lab = FONT_LOCUS_LABEL / 10,
    size = LOCUS_POINT_SIZE,
    LD_scheme = LD_COLORS,
    ylim = c(0, y_max + label_gap + max(0.65, 0.045 * y_max))
  )

  # Ordinary SNPs: stronger colour and thin outlines; lead SNP is redrawn below.
  for (k in seq_along(p_top$layers)) {
    if (inherits(p_top$layers[[k]]$geom, "GeomPoint")) {
      p_top$layers[[k]]$aes_params$stroke <- 0.10
      p_top$layers[[k]]$aes_params$alpha <- 1
    }
  }

  # Add lead SNP diamond, label and theme
  p_top <- p_top +
    geom_point(
      data = lead_data,
      aes(x = x, y = y),
      inherit.aes = FALSE,
      shape = 23,
      size = LEAD_POINT_SIZE,
      fill = LD_COLORS[7],
      colour = "#000000",
      stroke = 0.20
    ) +
    geom_text(
      data = lead_data,
      aes(x = x, y = label_y, label = label),
      inherit.aes = FALSE,
      size = FONT_LEAD_SNP / 2.845276,
      fontface = "bold",
      colour = "#252525",
      hjust = 0.5,
      vjust = 0.5
    ) +
    theme(
      axis.text = element_text(
        size = FONT_LOCUS_AXIS,
        colour = "black"
      ),
      axis.title = element_text(
        size = FONT_LOCUS_LABEL,
        colour = "black"
      ),
      text = element_text(family = FONT_FAMILY, colour = COL_TEXT),
      legend.position = "none"
    )

  # ==========================================================
  # 3. Add gene tracks
  # ==========================================================

  # A custom ggplot track places every gene on its own row, preserving
  # true genomic coordinates. This prevents overlapping labels even for
  # genes with adjacent or overlapping bodies.
  tx <- copy(as.data.table(loc$TX))
  tx <- tx[gene_name %in% keep_genes]
  tx[, gene_name := as.character(gene_name)]
  tx[, strand := as.character(strand)]
  tx[, Gene := gene_name]
  tx[Gene == "OBFC1", Gene := "STN1"]
  # Only rename the old CDKN2B-AS1 annotation after stable-ID verification.
  if (snp == "rs9644862" && "gene_id" %in% names(tx)) {
    target <- selected[SNP == snp & Gene == "CDKN2B-AS1", ENSG]
    if (length(target) == 1L && !is.na(target)) {
      tx[sub("\\.[0-9]+$", "", as.character(gene_id)) ==
           sub("\\.[0-9]+$", "", target), Gene := "CDKN2B-AS1"]
    }
  }
  track <- tx[, .(start = min(start), end = max(end),
                  strand = first(strand)), by = Gene]
  xr <- as.numeric(loc$xrange) / 1e6
  track[, `:=`(xmin = pmax(start / 1e6, xr[1]),
               xmax = pmin(end / 1e6, xr[2]))]
  track <- track[is.finite(xmin) & is.finite(xmax) & xmin <= xmax]
  setorder(track, xmin, xmax, Gene)
  track[, `:=`(x = (xmin + xmax) / 2,
               y = MAX_GENES - seq_len(.N) + 1L)]
  track[, Label := ifelse(strand %in% c("-", "-1"), paste0("←", Gene),
                          ifelse(strand %in% c("+", "1"), paste0(Gene, "→"), Gene))]
  # Keep labels inside the panel when genes sit near either boundary.
  # The gene rectangles and their genomic positions are not moved.
  track[, hjust := fcase(x < xr[1] + 0.18 * diff(xr), 0,
                         x > xr[2] - 0.18 * diff(xr), 1,
                         default = 0.5)]
  if (snp == "rs1076813") {
    stopifnot(!any(track$Gene == "OBFC1"))
    if (!"STN1" %in% track$Gene) warning("STN1 not found in selected gene track.")
  }
  p_track <- ggplot(track) +
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = y - 0.16,
                  ymax = y + 0.16), fill = GENE_FILL,
              colour = GENE_BORDER, linewidth = 0.25) +
    geom_text(aes(x = x, y = y + 0.32, label = Label, hjust = hjust),
              size = 10 * LOCUS_GENE_CEX / 2.845276,
              family = FONT_FAMILY, colour = COL_TEXT) +
    scale_x_continuous(limits = xr, expand = expansion(mult = 0.04)) +
    scale_y_continuous(limits = c(0.65, MAX_GENES + 0.62), expand = c(0, 0)) +
    labs(x = paste0("Chromosome ", index$CHR, " (Mb)"), y = NULL) +
    theme_classic(base_family = FONT_FAMILY) +
    theme(axis.text.x = element_text(size = FONT_LOCUS_AXIS, colour = "black"),
          axis.title.x = element_text(size = FONT_LOCUS_LABEL, colour = "black"),
          axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(), axis.title.y = element_blank(),
          plot.margin = margin(3, 5.5, 3, 5.5))
  # Identical x limits and padding in both tracks; align their plotting areas.
  p_top <- p_top +
    scale_x_continuous(limits = xr, expand = expansion(mult = 0.04)) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.title.x = element_blank())
  p <- cowplot::plot_grid(p_top, p_track, ncol = 1, align = "v", axis = "lr",
                          rel_heights = LOCUS_TRACK_RATIO)

  # ==========================================================
  # 4. Panel layout
  # ==========================================================

  p + labs(tag = if (i == 1) "A" else NULL) +
    theme(
      plot.tag = element_text(
        size = FONT_PANEL,
        face = "bold",
        colour = "black"
      ),
      plot.tag.position = c(0.015, 0.97),
      plot.margin = margin(
        PANEL_GAP_PT + 5,
        PANEL_GAP_PT,
        PANEL_GAP_PT,
        PANEL_GAP_PT
      )
    )
}

locus_plots <- lapply(seq_along(INDEX_SNPS), function(i) {
  make_locus_plot(INDEX_SNPS[i], i)
})

p_locus <- wrap_plots(locus_plots, ncol = 4) &
  theme(plot.background = element_rect(fill = "white", color = NA))

# 5. Prepare Panel B plot data ---------------------------------------------
# Full lead-variant information; use the matched GWAS values from section 3.
left_dt <- selected[, .(
  y,
  `Lead SNP` = as.character(SNP),
  CHR = as.character(CHR),
  BP = format(BP, big.mark = ",", scientific = FALSE, trim = TRUE),
  `EA/OA` = as.character(EA_OA),
  Beta = sprintf("%.3f", Beta),
  P = formatC(P, format = "e", digits = 1),
  Gene = as.character(Gene)
)]
left <- melt(left_dt, id.vars = "y", variable.name = "Column",
             value.name = "Label", variable.factor = FALSE)

# Show numeric values only for qualifying evidence. NA and 0 remain blank.
labels <- selected[, .(y,
  Nearest = fifelse(Nearest == 1L, "1", ""),
  MAGMA   = fifelse(MAGMA == 1L, sprintf("%.2f", -log10(pmax(MAGMA_FDR, .Machine$double.xmin))), ""),
  PoPS    = fifelse(PoPS == 1L, sprintf("%.2f", PoPS_Score), ""),
  FLAMES  = fifelse(FLAMES == 1L, sprintf("%.2f", FLAMES_Score), ""),
  TWAS    = fifelse(TWAS == 1L, sprintf("%.2f", -log10(pmax(TWAS_FDR, .Machine$double.xmin))), ""),
  SMR     = fifelse(SMR == 1L, sprintf("%.2f", -log10(pmax(SMR_FDR, .Machine$double.xmin))), ""),
  COLOC   = fifelse(COLOC %in% 1L, sprintf("%.3f", COLOC_PP.H4), "")
)]
mat <- melt(labels, id.vars = "y", variable.name = "Method", value.name = "Label", variable.factor = FALSE)

# Column centres: wider slots for rsIDs, positions and gene symbols.
x_left <- c(
  "Lead SNP" = 1.00,
  "CHR"      = 2.05,
  "BP"       = 3.25,
  "EA/OA"    = 4.75,
  "Beta"     = 5.95,
  "P"        = 7.00,
  "Gene"     = 8.45
)
x_method <- setNames(METHOD_START + (seq_along(methods_plot) - 1) * METHOD_STEP,
                     methods_plot)
left[, x := unname(x_left[Column])]
mat[, x := unname(x_method[Method])]
mat[, Has_evidence := !is.na(Label) & Label != ""]
mat[, Value := as.numeric(fifelse(Has_evidence, Label, NA_character_))]
mat[, `:=`(Fill = COL_EMPTY, Edge = COL_EMPTY_EDGE)]
mat[Has_evidence == TRUE, Edge := COL_EDGE]
mat[Has_evidence & Method == "Nearest", Fill := COL_NEAREST]
mat[Has_evidence & Method == "PoPS", Fill := COL_POPS]
mat[Has_evidence & Method == "FLAMES", Fill := COL_FLAMES]

# Colour tiers are visual only, not new significance thresholds.
# MAGMA/TWAS/SMR show -log10(FDR); COLOC shows PP.H4.
mat[Has_evidence & Method == "MAGMA", Fill := fcase(
  Value < 2, unname(COL_MAGMA["light"]),
  Value < 4, unname(COL_MAGMA["medium"]),
  default = unname(COL_MAGMA["dark"])
)]
mat[Has_evidence & Method %in% c("TWAS", "SMR"), Fill := fcase(
  Value < 2, unname(COL_MOLECULAR["light"]),
  Value < 4, unname(COL_MOLECULAR["medium"]),
  default = unname(COL_MOLECULAR["dark"])
)]
mat[Has_evidence & Method == "COLOC", Fill := unname(COL_MOLECULAR["dark"])]
positive <- mat[Has_evidence == TRUE]

X_MIN <- 0
MATRIX_RIGHT <- max(x_method) + TILE_W / 2
# Keep the original white plotting margin for the rotated COLOC header.
X_MAX <- max(x_method) + 0.70
row_bg <- data.table(y = selected$y, Row = seq_len(nrow(selected)))
row_bg[, Fill := "#FFFFFF"]
# End the alternating row bands exactly at the last tile's right edge.
row_bg[, `:=`(xmin = X_MIN, xmax = MATRIX_RIGHT,
              ymin = y - ROW_STEP / 2, ymax = y + ROW_STEP / 2)]

# White header without category bands.
headers <- data.table(x = unname(x_left), label = names(x_left),
                      y = y_max + 0.86)
method_headers <- data.table(x = unname(x_method) - 0.12,
                             label = methods_plot, y = y_max + 0.82)

# 6. Panel B ---------------------------------------------------------------
legend_y <- min(selected$y) - 1.05
# Compact single-row legend: five evidence colours and one empty tile.
# Evidence categories and colour intensity are explained in the figure caption.
legend_boxes <- data.table(
  x = c(4.95, 5.21, 5.47, 5.73, 5.99, 8.35),
  y = legend_y,
  Fill = c(COL_NEAREST, unname(COL_MAGMA["dark"]), COL_POPS,
           COL_FLAMES, unname(COL_MOLECULAR["dark"]), COL_EMPTY),
  Edge = c(rep(COL_EDGE, 5), COL_EMPTY_EDGE)
)
legend_text <- data.table(
  x = c(6.22, 8.58),
  y = legend_y,
  Label = c("Qualifying evidence", "No qualifying evidence shown")
)

make_panel_b <- function(text_scale = 1, tag_size = FONT_PANEL) {
  ggplot() +
    geom_rect(data = row_bg,
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                  fill = Fill), colour = NA) +
    geom_tile(data = mat, aes(x, y, fill = Fill, colour = Edge),
              width = TILE_W, height = TILE_H,
              linewidth = EDGE_WIDTH * text_scale) +
    geom_text(data = left[Column != "Gene"], aes(x, y, label = Label),
              size = FONT_LEFT * text_scale / 2.845276,
              colour = COL_TEXT, family = FONT_FAMILY) +
    geom_text(data = left[Column == "Gene"], aes(x, y, label = Label),
              size = FONT_GENE * text_scale / 2.845276,
              colour = COL_TEXT, family = FONT_FAMILY, fontface = "italic") +
    geom_text(data = positive, aes(x, y, label = Label),
              size = FONT_CELL_RIGHT * text_scale / 2.845276,
              colour = "#252525", family = FONT_FAMILY) +
    geom_text(data = headers, aes(x, y, label = label),
              size = FONT_LEFT_HEADER * text_scale / 2.845276,
              colour = COL_TEXT, family = FONT_FAMILY, fontface = "bold") +
    geom_text(data = method_headers, aes(x, y, label = label),
              size = FONT_RIGHT_HEADER * text_scale / 2.845276,
              angle = HEADER_ANGLE, hjust = 0, vjust = 0.5,
              colour = "#000000",
              family = FONT_FAMILY,
              fontface = "bold") +
    geom_tile(data = legend_boxes, aes(x, y, fill = Fill, colour = Edge),
              width = 0.23, height = 0.38, linewidth = EDGE_WIDTH * text_scale) +
    geom_text(data = legend_text, aes(x, y, label = Label), hjust = 0,
              size = FONT_LEGEND * text_scale / 2.845276,
              colour = COL_TEXT, family = FONT_FAMILY) +
    scale_fill_identity() +
    scale_colour_identity() +
    scale_x_continuous(limits = c(X_MIN, X_MAX), expand = c(0, 0)) +
    scale_y_continuous(limits = c(legend_y - 0.48, y_max + 2.08),
                       expand = c(0, 0)) +
    labs(tag = "B") +
    theme_void(base_family = FONT_FAMILY) +
    theme(plot.tag = element_text(size = tag_size, face = "bold", colour = COL_TEXT),
          plot.tag.position = c(0.005, 0.995),
          plot.margin = margin(8 * text_scale, 12 * text_scale,
                               4 * text_scale, 12 * text_scale),
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA))
}

p_gene <- make_panel_b(tag_size = FONT_PANEL / B_SCALE)
p_gene_full <- make_panel_b(B_SCALE, tag_size = FONT_PANEL)

# 7. Shared LD legend -------------------------------------------------------
# The lead SNP uses the same diamond shape as the regional plots.
# Include a key for SNPs with missing LD rather than treating them as low LD.
ld_key <- data.table(
  x = c(1.28, 2.30, 3.32, 4.34, 5.36, 6.38, 7.50),
  label = c("0–0.2", "0.2–0.4", "0.4–0.6", "0.6–0.8", "0.8–1.0",
            "Lead SNP", "No LD"),
  Fill = LD_COLORS[c(2:7, 1)],
  Shape = c(rep(21, 5), 23, 21)
)

p_key <- ggplot(ld_key, aes(x = x, y = 0)) +
  annotate("text", x = 0.15, y = 0, label = "LD (r²)", hjust = 0,
           size = FONT_LD_LEGEND / 2.845276, family = FONT_FAMILY,
           colour = COL_TEXT) +
  geom_point(aes(fill = Fill, shape = Shape), size = 2.9, stroke = 0,
             colour = COL_TEXT) +
  geom_text(aes(label = label), nudge_x = 0.13, hjust = 0,
            size = FONT_LD_LEGEND / 2.845276, family = FONT_FAMILY,
            colour = COL_TEXT) +
  scale_fill_identity() + scale_shape_identity() +
  scale_x_continuous(limits = c(0, 8.35), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.5, 0.5), expand = c(0, 0)) +
  theme_void(base_family = FONT_FAMILY) +
  theme(plot.margin = margin(0, 14, 0, 14))

# 8. Combine and export ---------------------------------------------------
# Keep each panel's margins independent so the matrix is not compressed by A's axes.
p_full <- wrap_plots(
  wrap_elements(full = p_locus),
  wrap_elements(full = p_key),
  plot_spacer(),
  wrap_elements(full = p_gene_full),
  ncol = 1,
  heights = c(
    LOCUS_HEIGHT,
    LD_KEY_HEIGHT,
    AB_GAP,
    MATRIX_HEIGHT
  )
)

STEM <- paste0("RVOD_Figure3_AB_", VERSION)

save_both <- function(plot, stem, width, height) {
  ggsave(file.path(OUT, paste0(stem, ".pdf")),
         plot, width = width, height = height, bg = "white", useDingbats = FALSE)
  ggsave(file.path(OUT, paste0(stem, ".png")),
         plot, width = width, height = height, dpi = DPI, bg = "white")
}

# Panel A separately, with the shared LD legend.
p_A <- wrap_plots(wrap_elements(full = p_locus), wrap_elements(full = p_key),
                  ncol = 1, heights = c(LOCUS_HEIGHT, LD_KEY_HEIGHT))
save_both(p_A, paste0(STEM, "_A"), FIG_WIDTH, LOCUS_HEIGHT + LD_KEY_HEIGHT)
save_both(p_gene, paste0(STEM, "_B"), B_WIDTH, B_HEIGHT)
save_both(p_full, STEM, FIG_WIDTH, FIG_HEIGHT)

# Save the shared gene selection and tie report.
tie_report <- prior[, .(TopScore = max(Score),
                        N_tied = sum(Score == max(Score)),
                        Tied_genes = paste(Gene[Score == max(Score)], collapse = ", ")),
                    by = SNP]
tie_report[, Selected_gene := selected$Gene[match(SNP, selected$SNP)]]
fwrite(prior, file.path(OUT, paste0("all_gene_scores_AB_", VERSION, ".tsv")), sep = "\t", na = "NA", quote = FALSE)
fwrite(selected, file.path(OUT, paste0("selected_gene_per_locus_AB_", VERSION, ".tsv")), sep = "\t", na = "NA", quote = FALSE)
fwrite(tie_report, file.path(OUT, paste0("gene_selection_ties_AB_", VERSION, ".tsv")), sep = "\t", na = "NA", quote = FALSE)

print(selected[, .(SNP, Gene, Score, FLAMES, FLAMES_Score, COLOC_PP.H4, COLOC)])
cat("\nAll outputs saved in:\n", OUT, "\n")
cat("Locus order:\n", paste(INDEX_SNPS, collapse = ", "), "\n")
cat("Combined figure (overwritten):\n",
    file.path(OUT, paste0(STEM, ".png")), "\n",
    file.path(OUT, paste0(STEM, ".pdf")), "\n")
