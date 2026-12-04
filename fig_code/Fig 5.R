#!/usr/bin/env Rscript
# Purpose: Draw eye-cell UMAPs, scDRS enrichment and aggregate gene expression for Figure 5.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   SCP_UMAPS.csv and SCP_meta.csv: external cell embedding and cell annotations; absent from the source and not bundled.
#   Fig5_ABCD_inputs/{RVOD,RVO,RAO}_scdrs_group_results.tsv: merged examples with trait, dataset, level, group, association P value and association Z score.
#   Fig5_ABCD_inputs/Fig5_F_expression_data.tsv: sampled cell-type/gene identifiers, expressing-cell percentages and scaled expression.
# Outputs: Figure panels and mapping/audit tables under fig_output/scdrs; no cell-level data are supplied.
# R dependencies: data.table, ggplot2, ggrastr, ggrepel, grid, patchwork, scales, stringr.
# Each merged trait table keeps the first 20 concatenated records in filename order.
# Some datasets/group levels are therefore absent from these format-only samples.
# Bundled tables contain at most 20 records and cannot reproduce the full figure.

# ============================================================================
# Figure 5 | FIXED: independent C/D positions, no white tag overlay
# ============================================================================
# Based on the user's original 2107-line Fig5_ABCDEF script.
# Existing panel A -> A: posterior-eye cell-population UMAP.
# Existing panel B -> B: group-level Z-score overlays (RVOD/RVO/RAO).
# Existing panel D -> C: cross-dataset cell-class enrichment heatmap.
# Existing panel F -> D: expression of RVOD locus genes and PDGFRB.
#   D is transposed: genes on y-axis (9 rows); cell types on x-axis (4 cols).
#
# DROPPED COMPLETELY:
#   Old panel C: tissue-level enrichment.
#   Old panel E: mtCOJO-conditioned enrichment.
#
# No scoring or statistical analyses are rerun. Original cell-class mapping,
# per-trait/dataset/level BH-FDR, minimum-P representative selection, and plot colors
# are unchanged. '**' BH-FDR < 0.05; '*' nominal P < 0.05 only.
# Group-level Z scores on UMAP are assigned to all cells of each cell type;
# they are not cell-specific scDRS scores.
#
# INPUTS: Original UMAP CSV + metadata CSV; precomputed scDRS group results;
# original expression TSV: data/Fig5_ABCD_inputs/Fig5_F_expression_data.tsv.
# OUTPUTS: fig_output/scdrs/final_ABCD_fixed_D_no_overlay/
#   Fig5_ABCD_FINAL.{pdf,png}; Fig5_A...D.{pdf,png};
#   Fig5_AB.{pdf,png}, Fig5_CD.{pdf,png}, plus mapping / audit tables.
# ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(stringr)
  library(grid)
  library(ggrastr)
  library(scales)
})

# ============================================================================
# 01. Paths and required inputs
# ============================================================================

BASE <- "./code_package"

FIGDIR <- file.path(BASE, "fig_output/scdrs/final_ABCD_fixed_D_no_overlay")
OUT <- FIGDIR
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

DATA_DIR <- file.path(
  BASE, "data/Fig5_ABCD_inputs"
)

UMAP_CSV <- file.path(DATA_DIR, "SCP_UMAPS.csv")
META_CSV <- file.path(DATA_DIR, "SCP_meta.csv")

TRAITS <- c("RVOD", "RVO", "RAO")

TRAIT_DIRS <- setNames(
  rep(file.path(BASE, "data/Fig5_ABCD_inputs"), length(TRAITS)),
  TRAITS
)

# Candidate gene expression input (new Panel D)
EXPR_TSV <- file.path(
  BASE, "data/Fig5_ABCD_inputs/Fig5_F_expression_data.tsv"
)

# ============================================================================
# 02. Dataset order and cell-class definitions
# ============================================================================

DATASET_ORDER <- c(
  "GSE236566",
  "HRCA",
  "RPE_Choroid",
  "GSE291614",
  "GSE199013"
)

DATASET_LABELS <- c(
  GSE236566 = "Extra-retinal posterior",
  HRCA = "Human retina",
  RPE_Choroid = "Human RPE/choroid",
  GSE291614 = "Choroid atlas",
  GSE199013 = "Anterior segment"
)

PREFERRED_LEVEL <- c(
  GSE236566 = "cell_type",
  HRCA = "majorclass",
  RPE_Choroid = "majorclass",
  GSE291614 = "clusters",
  GSE199013 = "cell_type"
)

stopifnot(
  identical(DATASET_ORDER, names(DATASET_LABELS)),
  all(DATASET_ORDER %in% names(PREFERRED_LEVEL)),
  !("MRCA" %in% DATASET_ORDER)
)

CELL_CLASS_ORDER <- c(
  "Endothelial cells",
  "EndoMT-annotated cells",
  "Pericytes",
  "Vascular smooth muscle cells",
  "Mixed mural cells",
  "Fibroblasts",
  "Astrocytes",
  "Müller glia",
  "Microglia",
  "Other immune cells",
  "Retinal neurons",
  "RPE",
  "Other epithelial cells"
)

# ============================================================================
# 03. USER SETTINGS: EDIT THIS SECTION ONLY FOR LAYOUT / FONT CHANGES
# ============================================================================
# Important:
#   - All position coordinates below are relative to the respective ROW.
#   - C_TOP == D_TOP places the TOP OF THE TWO PLOT CONTAINERS at the same y.
#   - The actual heatmap / dot-plot PANEL BORDERS may differ slightly because
#     C has facet strips and a longer y-axis, while D has different margins.
#     If needed, adjust D_TOP by ~0.005-0.025 for visual pixel alignment.
#   - Do not increase heights so that TOP - HEIGHT < 0.

# ---- 03A. Overall canvas / two-row layout (dimensions in inches) ----
FIGURE_WIDTH  <- 23.0
ROW_HEIGHTS   <- c(7.5, 10.2) # A+B row height; C+D row height
GAP_AB_CD     <- 0.24         # Vertical gap BETWEEN rows
FIGURE_HEIGHT <- sum(ROW_HEIGHTS) + GAP_AB_CD

# First row: A (left), B (right). Relative widths, incl. center spacer.
TOP_WIDTHS <- c(0.73, 0.045, 1.82)

# ---- 03B. C and D independent positions WITHIN THE SECOND ROW ----
# Range: 0 = left/bottom of row, 1 = right/top of row.
# To move both up/down: change C_TOP and D_TOP together.
# To align their TOP CONTAINERS: give C_TOP and D_TOP the SAME value.
C_TOP    <- 0.995
D_TOP    <- 0.995

# Plot container heights: smaller D_HEIGHT = more compact D gene rows.
C_HEIGHT <- 0.965
D_HEIGHT <- 0.835

# Plot container horizontal placement. C is deliberately wider.
C_LEFT   <- 0.00
C_RIGHT  <- 0.705
D_LEFT   <- 0.730
D_RIGHT  <- 0.995

# A / C letters share the SAME left x-position in their rows.
LEFT_TAG_X <- 0.010

# B manual tag x-position within row_AB (used so A and B top-align exactly).
B_TAG_X <- (TOP_WIDTHS[1] + TOP_WIDTHS[2]) / sum(TOP_WIDTHS) + 0.010

# Shared top y-position for manual row tags.
AB_TAG_TOP <- 0.995
CD_TAG_TOP <- 0.995

# D uses its own NATIVE ggplot tag (not a patchwork inset): no white box.
# 0 = left and 1 = top inside the D ggplot container.
D_NATIVE_TAG_X <- 0.00
D_NATIVE_TAG_Y <- 1.00

# Inset box height applies only to manually added row tags.
TAG_BOX_HEIGHT <- 0.095

# ---- 03C. GLOBAL FONT PARAMETERS ----
# ggplot theme/axis/legend sizes are POINTS (pt).
# geom_text/geom_text_repel sizes are MILLIMETERS by default (mm).
BASE_SIZE       <- 12.5
PANEL_TAG_SIZE  <- 21       # A/B/C/D large letters (pt)
A_TITLE_SIZE    <- 14       # 'Posterior-eye cell populations' (pt)
B_TITLE_SIZE    <- 14       # RVOD / RVO / RAO UMAP titles (pt)
C_TITLE_SIZE    <- 14       # If title is enabled below (pt)
D_TITLE_SIZE    <- 14       # If title is enabled below (pt)

# Titles of C/D are omitted to match current Figure 5. Set to text to enable.
C_TITLE <- NULL            # e.g. 'Cross-dataset cell-class enrichment'
D_TITLE <- NULL            # e.g. 'Expression of RVOD locus genes and PDGFRB'

# Panel A: labels ON the UMAP (ggrepel uses mm).
A_LABEL_SIZE <- 4.05        # mm

# Panel B: legend title and ticks (pt).
B_LEGEND_TITLE_SIZE <- 8.8
B_LEGEND_TEXT_SIZE  <- 8.5

# Panel C: heatmap axis labels, facet names, legend (pt); stars (mm).
C_AXIS_Y_SIZE       <- 14
C_AXIS_X_SIZE       <- 14
C_FACET_SIZE        <- 12
C_LEGEND_TITLE_SIZE <- 12
C_LEGEND_TEXT_SIZE  <- 12
C_STAR_SIZE         <- 7   # mm

# Panel D: gene/cell labels and legends (pt).
D_AXIS_X_SIZE       <- 14
D_AXIS_Y_SIZE       <- 14
D_LEGEND_TITLE_SIZE <- 12
D_LEGEND_TEXT_SIZE  <- 9

# ---- 03D. Symbol, geometry, export controls ----
PNG_DPI         <- 400
UMAP_RASTER_DPI <- 600
FDR_CUTOFF <- 0.05
P_CUTOFF   <- 0.05
Z_CAP      <- 3

A_DOT_SIZE <- 0.20
B_DOT_SIZE <- 0.20
B_GROUP_Z_CAP <- 3

C_TILE_WIDTH  <- 0.92
C_TILE_HEIGHT <- 0.92

D_DOT_MAX_SIZE  <- 13.0
D_BORDER_WIDTH <- 0.95
D_GRID_WIDTH   <- 0.30

# Keep source color palettes unchanged.
B_Z_COLOURS <- c(
  "#5978B8", "#7C99CE", "#A9BBDD",
  "#E5E8EF", "#F7F7F7", "#F5E0DD",
  "#EEAAA4", "#E47770", "#D95759"
)
B_Z_POSITIONS <- c(0, 1/6, 1/3, 2.75/6, 0.5, 3.25/6, 2/3, 5/6, 1)
D_LOW  <- "#508DBC"
D_MID  <- "#F5F5F5"
D_HIGH <- "#A20F30"

# Basic layout validation only; statistical analysis is untouched.
stopifnot(
  C_LEFT >= 0, C_LEFT < C_RIGHT, C_RIGHT <= 1,
  D_LEFT >= 0, D_LEFT < D_RIGHT, D_RIGHT <= 1,
  C_TOP <= 1, C_TOP > 0, D_TOP <= 1, D_TOP > 0,
  C_HEIGHT > 0, D_HEIGHT > 0,
  C_TOP >= C_HEIGHT, D_TOP >= D_HEIGHT,
  C_RIGHT < D_LEFT, GAP_AB_CD >= 0
)

CELLS <- c(
  "pericyte",
  "fibroblast",
  "endothelium",
  "vascular associated smooth muscle cell"
)

CELL_LABELS <- c(
  "Pericyte",
  "Fibroblast",
  "Endothelium",
  "Vascular SMC"
)

GENES <- c(
  "PDGFB", "PDGFRB", "SH3PXD2A",
  "VTA1", "PLEKHG1", "SMG6",
  "CFH", "CDKN2B-AS1", "RP1"
)


# ============================================================================
# 04. Helpers: read scDRS, plot tags and export
# ============================================================================

add_tag <- function(p, tag) {

  p +
    labs(tag = tag) +
    theme(
      plot.tag = element_text(
        size = PANEL_TAG_SIZE,
        face = "bold",
        colour = "black"
      ),
      plot.tag.position = c(0, 1),
      # Keep the A and C letters anchored at the same plot-left boundary,
      # regardless of UMAP aspect ratio or heatmap axis-label width.
      plot.tag.location = "plot"
    )
}

read_trait_results <- function(root, trait_id) {

  path <- file.path(root, paste0(trait_id, "_scdrs_group_results.tsv"))
  if (!file.exists(path)) stop("Missing merged scDRS table: ", path)

  required <- c("trait", "dataset", "level", "group", "assoc_mcp", "assoc_mcz")
  x <- fread(path, select = required, showProgress = FALSE)
  if (!all(required %in% names(x))) {
    stop("Merged scDRS table is missing required columns: ", path)
  }

  x[, `:=`(
    trait = as.character(trait),
    dataset = as.character(dataset),
    level = as.character(level),
    group = as.character(group),
    assoc_mcp = as.numeric(assoc_mcp),
    assoc_mcz = as.numeric(assoc_mcz),
    source_file = path
  )]

  x <- x[
    trait == trait_id &
      dataset %in% DATASET_ORDER &
      !is.na(level) & nzchar(level) &
      !is.na(group) &
      is.finite(assoc_mcp) &
      is.finite(assoc_mcz) &
      assoc_mcp >= 0 & assoc_mcp <= 1
  ]

  if (!nrow(x)) stop("No valid scDRS records for ", trait_id)

  # Each trait/dataset/level combination represents one original group-result file.
  # Keep BH correction within that combination rather than pooling merged groups.
  # The bundled 20-record tables are format examples, not full-data FDR results.
  x[, FDR_plot := p.adjust(assoc_mcp, method = "BH"),
    by = .(trait, dataset, level)]

  x
}

save_figure <- function(plot_object, filename, width, height) {

  message("[Saving] ", filename)

  ggsave(
    filename = file.path(OUT, paste0(filename, ".pdf")),
    plot = plot_object,
    width = width,
    height = height,
    bg = "white",
    limitsize = FALSE
  )

  ggsave(
    filename = file.path(OUT, paste0(filename, ".png")),
    plot = plot_object,
    width = width,
    height = height,
    dpi = PNG_DPI,
    bg = "white",
    limitsize = FALSE
  )
}

# ============================================================================
# 05. Read scDRS group results
# ============================================================================

message("[scDRS] Reading group results...")

all_sc <- rbindlist(
  lapply(
    names(TRAIT_DIRS),
    function(t) {
      read_trait_results(TRAIT_DIRS[[t]], t)
    }
  ),
  use.names = TRUE,
  fill = TRUE
)

all_sc[, trait := as.character(trait)]

# Verify that mouse retina is excluded
stopifnot(!any(all_sc$dataset == "MRCA"))

message("Datasets included:")
print(all_sc[, .N, by = dataset][order(
  match(dataset, DATASET_ORDER)
)])

fwrite(
  all_sc[, .(
    trait, dataset, level, group,
    assoc_mcp, assoc_mcz,
    FDR_plot, source_file
  )],
  file.path(
    FIGDIR,
    "Fig5_all_original_scDRS_audit.tsv"
  ),
  sep = "\t"
)

# ============================================================================
# 06. Read GSE236566 UMAP and metadata
# ============================================================================

message("[UMAP] Reading coordinates and metadata...")

if (!file.exists(UMAP_CSV) || !file.exists(META_CSV)) {
  stop("Missing UMAP or metadata")
}

umap <- fread(UMAP_CSV)[NAME != "TYPE"]
meta <- fread(META_CSV)[NAME != "TYPE"]

stopifnot(
  all(c("NAME", "X", "Y", "Type") %in% names(umap)),
  all(c(
    "NAME", "cell_type__ontology_label"
  ) %in% names(meta)),
  !anyDuplicated(umap$NAME),
  !anyDuplicated(meta$NAME)
)

umap[, `:=`(
  X = as.numeric(X),
  Y = as.numeric(Y)
)]

if (any(!is.finite(umap$X) | !is.finite(umap$Y))) {
  stop("Nonfinite UMAP coordinates")
}

setnames(
  meta,
  "cell_type__ontology_label",
  "cell_type"
)

u <- merge(
  umap,
  meta[, .(NAME, cell_type)],
  by = "NAME",
  sort = FALSE
)

if (nrow(u) != nrow(umap) || nrow(u) != nrow(meta)) {
  stop("UMAP and metadata do not match one-to-one")
}

# ============================================================================
# 07. Panel A: Posterior-eye cell populations
# ============================================================================

message("[Panel A] Building UMAP...")

UMAP_COLS <- c(
  "oligodendrocyte" = "#00BEC5",
  "astrocyte" = "#37B800",
  "fibroblast" = "#F7766D",
  "melanocyte" = "#A6A800",
  "macrophage" = "#D99000",
  "endothelium" = "#00B0F0",
  "T cell" = "#C7BA16",
  "microglial cell" = "#E76BF3",
  "oligodendrocyte precursor cell" = "#4598EF",
  "pigmented epithelial cell" = "#FF62BC",
  "Schwann cell" = "#9B90FF",
  "vascular associated smooth muscle cell" = "#9A8DFA",
  "natural killer cell" = "#77C81A",
  "pericyte" = "#00BE83",
  "B cell" = "#EC56A6",
  "myelinating Schwann cell" = "#AB82D6"
)

SHORT_LABELS <- c(
  "oligodendrocyte" = "Oligodendrocyte",
  "astrocyte" = "Astrocyte",
  "fibroblast" = "Fibroblast",
  "melanocyte" = "Melanocyte",
  "macrophage" = "Macrophage",
  "endothelium" = "Endothelium",
  "T cell" = "T cell",
  "microglial cell" = "Microglia",
  "oligodendrocyte precursor cell" = "OPC",
  "pigmented epithelial cell" = "Pigmented epithelium",
  "Schwann cell" = "Schwann cell",
  "vascular associated smooth muscle cell" = "Vascular SMC",
  "natural killer cell" = "NK cell",
  "pericyte" = "Pericyte",
  "B cell" = "B cell",
  "myelinating Schwann cell" = "Myelinating Schwann"
)

u[, label := unname(SHORT_LABELS[cell_type])]

if (anyNA(u$label)) {
  stop(
    "Unmapped UMAP cell labels: ",
    paste(
      unique(u[is.na(label), cell_type]),
      collapse = ", "
    )
  )
}

representatives <- u[
  , .N,
  by = .(cell_type, Type)
][
  order(cell_type, -N)
][
  , .SD[1L],
  by = cell_type
]

label_pos <- merge(
  u[, .(cell_type, Type, X, Y)],
  representatives[, .(cell_type, Type)],
  by = c("cell_type", "Type")
)[
  , .(
    X = median(X),
    Y = median(Y)
  ),
  by = cell_type
]

label_pos[, label := unname(SHORT_LABELS[cell_type])]

A_SHOW_LABELS <- c(
  "Pericyte",
  "Fibroblast",
  "Endothelium",
  "Vascular SMC",
  "Oligodendrocyte",
  "Astrocyte",
  "Melanocyte",
  "Macrophage",
  "Microglia",
  "Pigmented epithelium"
)

label_pos <- label_pos[label %in% A_SHOW_LABELS]

class_counts <- u[, .N, by = cell_type]

u <- merge(
  u,
  class_counts,
  by = "cell_type",
  sort = FALSE
)

setorder(u, -N)

xlim <- range(u$X) +
  c(-1, 1) * diff(range(u$X)) * 0.04

ylim <- range(u$Y) +
  c(-1, 1) * diff(range(u$Y)) * 0.04

pA <- ggplot(
  u,
  aes(X, Y, colour = cell_type)
) +

  ggrastr::geom_point_rast(
    size = A_DOT_SIZE,
    alpha = 0.98,
    stroke = 0,
    raster.dpi = UMAP_RASTER_DPI
  ) +

  ggrepel::geom_text_repel(
    data = label_pos,
    aes(X, Y, label = label),
    inherit.aes = FALSE,
    colour = "black",
    fontface = "bold",
    size = A_LABEL_SIZE,
    box.padding = 0.48,
    point.padding = 0.08,
    min.segment.length = 0,
    max.overlaps = Inf,
    force = 2,
    max.time = 3,
    segment.size = 0.23,
    segment.colour = "grey55",
    seed = 2026
  ) +

  scale_colour_manual(
    values = UMAP_COLS,
    guide = "none"
  ) +

  coord_fixed(
    xlim = xlim,
    ylim = ylim,
    expand = FALSE,
    clip = "off"
  ) +

  labs(title = "Posterior-eye cell populations") +

  theme_void(base_size = BASE_SIZE) +

  theme(
    plot.title = element_text(
      size = A_TITLE_SIZE,
      face = "bold",
      hjust = 0.5
    ),
    plot.margin = margin(12, 10, 8, 8)
  )

pA <- add_tag(pA, "A")

# ============================================================================
# 08. Panel B: Group-level scDRS Z score overlay
# ============================================================================

message("[Panel B] Group-level scores...")

b_group <- all_sc[
  dataset == "GSE236566" &
    level == "cell_type",
  .(
    trait,
    cell_type = group,
    group_z = assoc_mcz
  )
]

if (
  !nrow(b_group) ||
  anyDuplicated(b_group[, .(trait, cell_type)])
) {
  stop("Missing or duplicated GSE236566 results")
}

for (t in TRAITS) {

  look <- b_group[
    trait == t,
    .(cell_type, group_z)
  ]

  u[, (paste0("Z_", t)) :=
      look$group_z[
        match(
          tolower(trimws(cell_type)),
          tolower(trimws(look$cell_type))
        )
      ]
  ]

  if (mean(is.finite(u[[paste0("Z_", t)]])) < 0.9) {
    stop("Poor cell-type mapping for ", t)
  }
}

make_B <- function(t) {

  zcol <- paste0("Z_", t)

  d <- copy(u)[is.finite(get(zcol))]

  d[, Z_plot := pmax(
    -B_GROUP_Z_CAP,
    pmin(B_GROUP_Z_CAP, get(zcol))
  )]

  setorder(d, Z_plot)

  ggplot(d, aes(X, Y, colour = Z_plot)) +

    ggrastr::geom_point_rast(
      size = B_DOT_SIZE,
      alpha = 0.98,
      stroke = 0,
      raster.dpi = UMAP_RASTER_DPI
    ) +

    scale_colour_gradientn(
      colours = B_Z_COLOURS,
      values = B_Z_POSITIONS,
      limits = c(-B_GROUP_Z_CAP, B_GROUP_Z_CAP),
      oob = scales::squish,
      name = "Group-level\nscDRS Z score",
      breaks = seq(-3, 3, 1),
      guide = guide_colourbar(
        barheight = unit(27, "mm"),
        barwidth = unit(3.5, "mm")
      )
    ) +

    coord_fixed(
      xlim = xlim,
      ylim = ylim,
      expand = FALSE
    ) +

    labs(title = t) +

    theme_void(base_size = BASE_SIZE) +

    theme(
      plot.title = element_text(
        size = B_TITLE_SIZE,
        face = "bold",
        hjust = 0.5
      ),
      legend.title = element_text(size = B_LEGEND_TITLE_SIZE),
      legend.text = element_text(size = B_LEGEND_TEXT_SIZE),
      plot.margin = margin(4, 3, 5, 3)
    )
}

bplots <- lapply(TRAITS, make_B)

bplots[[1]] <- add_tag(bplots[[1]], "B")

pB <- wrap_plots(
  bplots,
  nrow = 1,
  guides = "collect"
) &
  theme(legend.position = "right")

# Composite version without the native B tag; B will be added manually so
# its top aligns exactly with A in the final figure.
bplots_composite <- bplots
bplots_composite[[1]] <- bplots_composite[[1]] + labs(tag = NULL)

pB_composite <- wrap_plots(
  bplots_composite,
  nrow = 1,
  guides = "collect"
) &
  theme(legend.position = "right")

writeLines(
  c(
    "Panel B source: GSE236566 group-level scDRS",
    "Z column: assoc_mcz",
    "Z assigned uniformly within each annotated cell type",
    "NOT individual-cell scDRS scores"
  ),
  file.path(FIGDIR, "Fig5_B_data_provenance.txt")
)

# ============================================================================
# 09. Panel C: Cell-class harmonization
# ============================================================================

message("[Panel C] Harmonizing cell identities...")

classify_one_cell <- function(group, dataset) {

  z <- tolower(trimws(as.character(group)))
  z <- gsub("\\s+", " ", z)

  if (is.na(z) || !nzchar(z)) {
    return(NA_character_)
  }

  # EndoMT
  if (grepl(
    "endomt|endothelial.to.mesenchymal", z
  )) {
    return("EndoMT-annotated cells")
  }

  # Mixed mural cells
  if (
    z %in% c(
      "mural cells",
      "mural cell",
      "pericyte/smooth muscle",
      "pericyte / smooth muscle",
      "pericytes/smooth muscle",
      "pericyte/vsmc"
    ) ||
    (
      grepl("pericyte", z) &&
        grepl("smooth muscle|vsmc", z)
    )
  ) {
    return("Mixed mural cells")
  }

  # Pericytes
  if (grepl("pericyte", z)) {
    return("Pericytes")
  }

  # Vascular smooth muscle
  if (
    grepl(
      "vascular.*smooth muscle|vascular.*smc|vascular smc|^vsmc$|^vsmcs$",
      z
    ) ||
    z %in% c(
      "smooth muscle cell",
      "smooth muscle cells"
    )
  ) {
    return("Vascular smooth muscle cells")
  }

  # Specialized anterior-segment endothelium
  if (
    dataset == "GSE199013" &&
    z %in% c(
      "k_endo",
      "schlemm_endo",
      "lymphatic_endo"
    )
  ) {
    return(NA_character_)
  }

  # Vascular endothelium
  if (grepl(
    "endothelial|endothelium|vasc.?endo|venendo", z
  )) {
    return("Endothelial cells")
  }

  # Fibroblasts
  if (grepl("fibroblast|fibro", z)) {
    return("Fibroblasts")
  }

  # Astrocytes
  if (grepl("astrocy", z)) {
    return("Astrocytes")
  }

  # Müller glia
  if (
    z %in% c(
      "mg", "müller glia", "muller glia"
    ) ||
    grepl("muller|müller", z)
  ) {
    return("Müller glia")
  }

  # Microglia
  if (grepl("microgl", z)) {
    return("Microglia")
  }

  # RPE
  if (
    z %in% c(
      "rpe",
      "rpe cell",
      "rpe cells",
      "retinal pigment epithelium",
      "retinal pigment epithelial cell"
    )
  ) {
    return("RPE")
  }

  # Other epithelial cells
  if (grepl(
    paste0(
      "pigmented epithelial|",
      "^k_epi|^conj_epi|^limbal_epi|",
      "^iris_ppe$|^iris_ape$|",
      "^cb_pce$|^cb_npce$|^anteriorepi$"
    ),
    z
  )) {
    return("Other epithelial cells")
  }

  # Retinal neurons
  if (
    z %in% c(
      "rgc", "hc", "ac", "bc",
      "rod", "cone",
      "retinal ganglion cell",
      "horizontal cell",
      "amacrine cell",
      "bipolar cell",
      "rod photoreceptor",
      "cone photoreceptor"
    ) ||
    grepl(
      "retinal ganglion|horizontal cell|amacrine|bipolar|photoreceptor",
      z
    )
  ) {
    return("Retinal neurons")
  }

  # Other immune cells
  if (grepl(
    paste0(
      "macrophage|monocyte|myeloid|",
      "lymphocyte|immune|b cell|t cell|",
      "natural killer|nk cell|",
      "mast cell|^mast$|dendritic|",
      "^dc$|^pdc$|^ilc"
    ),
    z
  )) {
    return("Other immune cells")
  }

  NA_character_
}

classify_cells <- function(groups, datasets) {

  vapply(
    seq_along(groups),
    function(i) {
      classify_one_cell(
        groups[[i]],
        datasets[[i]]
      )
    },
    character(1)
  )
}

# ============================================================================
# 10. Panel C: Map five human datasets
# ============================================================================

d_raw <- copy(
  all_sc[dataset %in% DATASET_ORDER]
)

d_raw[, expected_level :=
  unname(PREFERRED_LEVEL[dataset])
]

d_raw <- d_raw[level == expected_level]

stopifnot(
  nrow(d_raw) > 0,
  !any(d_raw$dataset == "MRCA")
)

d_raw[, cell_class :=
  classify_cells(group, dataset)
]

# Full mapping audit
fwrite(
  d_raw[, .(
    trait,
    dataset,
    level,
    original_group = group,
    standardized_class = cell_class,
    assoc_mcp,
    assoc_mcz,
    FDR_plot,
    source_file
  )],
  file.path(
    FIGDIR,
    "Fig5_C_ALL_cell_mapping_audit.tsv"
  ),
  sep = "\t"
)

unmapped <- d_raw[is.na(cell_class)]

if (nrow(unmapped)) {
  fwrite(
    unmapped[, .(
      trait, dataset, group,
      assoc_mcp, assoc_mcz, FDR_plot
    )],
    file.path(
      FIGDIR,
      "Fig5_C_unmapped_source_cells.tsv"
    ),
    sep = "\t"
  )
}

d_mapped <- d_raw[
  !is.na(cell_class) &
    cell_class %in% CELL_CLASS_ORDER
]

if (!nrow(d_mapped)) {
  stop("No cell classes mapped for Panel C")
}

mapping_counts <- d_mapped[
  , .(
    n_original_groups = .N,
    source_groups = paste(
      sort(unique(group)),
      collapse = "; "
    )
  ),
  by = .(trait, dataset, cell_class)
]

fwrite(
  mapping_counts,
  file.path(
    FIGDIR,
    "Fig5_C_class_aggregation_audit.tsv"
  ),
  sep = "\t"
)

# Use the original representative-group rule:
# smallest P among mapped source groups.
# This is not a newly combined cell-class test.

setorder(
  d_mapped,
  trait,
  dataset,
  cell_class,
  assoc_mcp,
  group
)

d_rep <- d_mapped[
  , .SD[1L],
  by = .(trait, dataset, cell_class)
]

d_rep[, `:=`(
  dataset_id = dataset,
  original_group = group
)]

d_rep[, `:=`(
  Significant = FDR_plot < FDR_CUTOFF,
  Nominal = assoc_mcp < P_CUTOFF &
    FDR_plot >= FDR_CUTOFF,
  Z_display = pmax(
    -Z_CAP,
    pmin(Z_CAP, assoc_mcz)
  )
)]

d_rep[, star := fcase(
  Significant == TRUE, "**",
  Nominal == TRUE, "*",
  default = ""
)]

d_rep <- merge(
  d_rep,
  mapping_counts,
  by = c("trait", "dataset", "cell_class"),
  all.x = TRUE,
  sort = FALSE
)

# Export original representative data
fwrite(
  d_rep[, .(
    trait,
    dataset_id,
    cell_class,
    original_group,
    n_original_groups,
    source_groups,
    assoc_mcp,
    assoc_mcz,
    FDR_plot,
    Significant,
    Nominal,
    star,
    Z_display,
    source_file
  )],
  file.path(
    FIGDIR,
    "Fig5_C_REPRESENTATIVE_source_data.tsv"
  ),
  sep = "\t"
)

# Verify the main RVOD vascular findings
message("\n--- RVOD vascular cell enrichment ---")

print(
  d_rep[
    trait == "RVOD" &
      cell_class %in% c(
        "Endothelial cells",
        "Pericytes",
        "Vascular smooth muscle cells",
        "Mixed mural cells",
        "Fibroblasts"
      ),
    .(
      dataset_id,
      cell_class,
      original_group,
      assoc_mcp,
      FDR_plot
    )
  ][order(dataset_id, cell_class)]
)

# ============================================================================
# 11. Panel C: Cross-dataset heatmap
# ============================================================================

display_cells <- CELL_CLASS_ORDER[
  CELL_CLASS_ORDER %in% d_rep$cell_class
]

if (!length(display_cells)) {
  stop("No cell classes available for Panel C")
}

grid_d <- CJ(
  trait = TRAITS,
  dataset = DATASET_ORDER,
  cell_class = display_cells,
  sorted = FALSE
)

prepare_d_factors <- function(x) {

  x[, trait := factor(
    as.character(trait),
    levels = TRAITS
  )]

  x[, dataset := factor(
    as.character(dataset),
    levels = DATASET_ORDER,
    labels = unname(
      DATASET_LABELS[DATASET_ORDER]
    )
  )]

  x[, cell_class := factor(
    as.character(cell_class),
    levels = rev(display_cells)
  )]

  x
}

grid_d <- prepare_d_factors(grid_d)
d_rep <- prepare_d_factors(d_rep)

d_nonsig <- d_rep[Significant == FALSE]
d_sig <- d_rep[Significant == TRUE]
d_stars <- d_rep[star != ""]

message(
  "[Panel C] Building heatmap: ",
  nrow(d_rep),
  " representative tiles; ",
  nrow(d_sig),
  " FDR-significant tiles"
)

pC <- ggplot(
  grid_d,
  aes(dataset, cell_class)
) +

  # Missing combinations remain blank
  geom_tile(
    fill = NA,
    colour = "grey93",
    linewidth = 0.20,
    width = C_TILE_WIDTH,
    height = C_TILE_HEIGHT
  ) +

  # FDR nonsignificant
  geom_tile(
    data = d_nonsig,
    aes(fill = Z_display),
    colour = "grey86",
    linewidth = 0.25,
    width = C_TILE_WIDTH,
    height = C_TILE_HEIGHT
  ) +

  # FDR significant
  geom_tile(
    data = d_sig,
    aes(fill = Z_display),
    colour = "black",
    linewidth = 1.05,
    width = C_TILE_WIDTH,
    height = C_TILE_HEIGHT
  ) +

  # Significance annotations
  geom_text(
    data = d_stars,
    aes(label = star),
    size = C_STAR_SIZE,
    fontface = "bold",
    colour = "white"
  ) +

  facet_grid(
    . ~ trait,
    scales = "fixed",
    space = "fixed"
  ) +

  scale_fill_gradient2(
    low = "#C97872",
    mid = "#F7F7F7",
    high = "#5753A6",
    midpoint = 0,
    limits = c(-Z_CAP, Z_CAP),
    oob = scales::squish,
    name = "Group-level\nscDRS Z score"
  ) +

  scale_x_discrete(
    drop = FALSE,
    expand = expansion(add = 0.45)
  ) +

  scale_y_discrete(
    drop = FALSE,
    expand = expansion(add = 0.45)
  ) +

  labs(
    title = C_TITLE,
    x = NULL,
    y = NULL
  ) +

  theme_bw(base_size = BASE_SIZE) +

  theme(
    panel.grid = element_blank(),

    panel.border = element_rect(
      colour = "grey35",
      fill = NA,
      linewidth = 0.65
    ),

    panel.spacing.x = unit(4, "mm"),

    strip.background = element_rect(
      fill = "grey94",
      colour = "grey45",
      linewidth = 0.45
    ),

    strip.text = element_text(
      size = C_FACET_SIZE,
      face = "bold",
      margin = margin(3, 2, 3, 2)
    ),

    axis.text.x = element_text(
      size = C_AXIS_X_SIZE,
      angle = 50,
      hjust = 1,
      vjust = 1,
      colour = "grey20",
      lineheight = 0.90,
      margin = margin(t = 4)
    ),

    axis.text.y = element_text(
      size = C_AXIS_Y_SIZE,
      colour = "grey20",
      lineheight = 0.95,
      margin = margin(r = 4)
    ),

    axis.ticks = element_blank(),
    axis.title = element_blank(),

    plot.title = element_text(
      size = C_TITLE_SIZE,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 4)
    ),

    legend.position = "right",

    legend.title = element_text(
      size = C_LEGEND_TITLE_SIZE,
      lineheight = 0.95
    ),

    legend.text = element_text(size = C_LEGEND_TEXT_SIZE),

    legend.key.height = unit(10, "mm"),
    legend.key.width = unit(3.5, "mm"),

    plot.margin = margin(4, 8, 20, 8)
  )

pC <- add_tag(pC, "C")

# ============================================================================
# 12. Export UMAP score provenance
# ============================================================================

message("[Audit] Exporting source data...")

fwrite(
  b_group,
  file.path(
    FIGDIR,
    "Fig5_B_original_groupZ.tsv"
  ),
  sep = "\t"
)

# ============================================================================
# 13. Panel D: Candidate-gene expression
# ============================================================================

message("[Panel D] Building expression plot...")

if (!file.exists(EXPR_TSV)) {
  stop(
    "Expression table not found: ", EXPR_TSV,
    "\nPlease prepare Fig5_F_expression_data.tsv first."
  )
}

# Only cell/gene identifiers, expression percentage and scaled expression are used.
required_f <- c("Cell_type", "Gene", "Pct_expr", "Expr_Z")
f <- fread(EXPR_TSV, select = required_f)

if (!all(required_f %in% names(f))) {
  stop("Missing required columns in expression table")
}

f <- copy(
  f[
    Cell_type %in% CELLS &
      Gene %in% GENES
  ]
)

if (nrow(f) != length(CELLS) * length(GENES)) {
  stop("Panel D does not contain all 9 genes x 4 cells")
}

f[, Pct_expr := as.numeric(Pct_expr)]
f[, Expr_Z := as.numeric(Expr_Z)]

# Ordered from top to bottom: PDGFB ... RP1 (discrete y axis is bottom-up).
f[, Gene := factor(Gene, levels = rev(GENES))]

# Ordered left to right: Pericyte, Fibroblast, Endothelium, Vascular SMC.
f[, Cell_type := factor(
  Cell_type,
  levels = CELLS,
  labels = CELL_LABELS
)]

fwrite(
  f,
  file.path(OUT, "Fig5_D_display_data.tsv"),
  sep = "\t"
)

D_SIZE_MAX <- max(
  70,
  ceiling(max(f$Pct_expr, na.rm = TRUE) / 10) * 10
)

D_SIZE_BREAKS <- c(10, 30, 50, 70)
D_SIZE_BREAKS <- D_SIZE_BREAKS[D_SIZE_BREAKS <= D_SIZE_MAX]

pD <- ggplot(
  f,
  aes(x = Cell_type, y = Gene)
) +
  geom_point(
    aes(size = Pct_expr, colour = Expr_Z),
    alpha = 0.98
  ) +
  scale_size_area(
    max_size = D_DOT_MAX_SIZE,
    limits = c(0, D_SIZE_MAX),
    breaks = D_SIZE_BREAKS,
    name = "Cells expressing (%)"
  ) +
  scale_colour_gradient2(
    low = D_LOW,
    mid = D_MID,
    high = D_HIGH,
    midpoint = 0,
    limits = c(-2, 2),
    oob = scales::squish,
    name = "Expression\nZ score"
  ) +
  scale_x_discrete(
    expand = expansion(add = 0.40)
  ) +
  scale_y_discrete(
    expand = expansion(add = 0.26)
  ) +
  guides(
    size = guide_legend(
      order = 1,
      override.aes = list(alpha = 1)
    ),
    colour = guide_colourbar(
      order = 2,
      barheight = unit(24, "mm"),
      barwidth = unit(3.5, "mm")
    )
  ) +
  labs(
    tag = "D",
    title = D_TITLE,
    x = NULL,
    y = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.background = element_rect(fill = "white", colour = NA),
    panel.grid.major = element_line(
      colour = "#DDDDDD",
      linewidth = D_GRID_WIDTH
    ),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(
      colour = "#252525",
      fill = NA,
      linewidth = D_BORDER_WIDTH
    ),
    axis.line = element_blank(),
    axis.ticks = element_line(
      colour = "grey35",
      linewidth = 0.35
    ),
    axis.ticks.length = unit(2.5, "pt"),
    axis.text.x = element_text(
      angle = 50,
      hjust = 1,
      vjust = 1,
      size = D_AXIS_X_SIZE,
      colour = "grey15",
      margin = margin(t = 5)
    ),
    axis.text.y = element_text(
      size = D_AXIS_Y_SIZE,
      colour = "grey15",
      margin = margin(r = 5)
    ),
    plot.title = element_text(
      size = D_TITLE_SIZE,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 8)
    ),
    plot.tag = element_text(
      size = PANEL_TAG_SIZE,
      face = "bold",
      hjust = 0,
      vjust = 1
    ),
    plot.tag.position = c(D_NATIVE_TAG_X, D_NATIVE_TAG_Y),
    plot.tag.location = "plot",
    legend.position = "right",
    legend.title = element_text(size = D_LEGEND_TITLE_SIZE),
    legend.text = element_text(size = D_LEGEND_TEXT_SIZE),
    legend.spacing.y = unit(2.5, "mm"),
    # No fixed aspect: D_HEIGHT / D_TOP independently control display geometry.
    # Keeping top margin in sync with C simplifies top alignment.
    aspect.ratio = NULL,
    plot.margin = margin(4, 7, 8, 8)
  )

# ============================================================================
# 14. FINAL COMPOSITION: MANUAL C / D PLACEMENT
# ============================================================================
# Set C_TOP == D_TOP for equal TOP ANCHORS. Adjust C_HEIGHT / D_HEIGHT
# independently for compactness. C_LEFT / C_RIGHT and D_LEFT / D_RIGHT set
# the widths. This does NOT change panel statistics or the underlying plots.
message("[Compose] Independent C_TOP and D_TOP; all fonts centrally configurable")

# A/C keep shared row-level labels so they stay aligned.
# D MUST retain its own native ggplot label. An inset textGrob creates a
# patchwork plot with a white background, which covered PDGFB labels/dots.
pA_composite <- pA + labs(tag = NULL)
pC_composite <- pC + labs(tag = NULL)
pD_composite <- pD

# Font/tag position helpers: consistent A/C horizontal anchoring; tag y can
# follow C_TOP and D_TOP. Text is drawn on top without reserving plot space.
add_manual_tag <- function(p, letter, left, top) {
  p + patchwork::inset_element(
    grid::textGrob(
      label = letter,
      x = unit(0, "npc"), y = unit(1, "npc"),
      just = c("left", "top"),
      gp = grid::gpar(
        fontface = "bold",
        fontsize = PANEL_TAG_SIZE,
        col = "black"
      )
    ),
    left = left,
    bottom = max(0, top - TAG_BOX_HEIGHT),
    right = left + 0.055,
    top = top,
    align_to = "full",
    on_top = TRUE,
    clip = FALSE
  )
}

# ----------------------------------------------------------------------------
# Row 1: A and B
# ----------------------------------------------------------------------------
# A and B are both added manually so their tops align exactly.
row_AB_inner <- (
  wrap_elements(full = pA_composite) +
    plot_spacer() +
    wrap_elements(full = pB_composite)
) + plot_layout(
  ncol = 3,
  widths = TOP_WIDTHS
)

row_AB <- patchwork::wrap_elements(full = row_AB_inner)
row_AB <- add_manual_tag(row_AB, "A", LEFT_TAG_X, AB_TAG_TOP)
row_AB <- add_manual_tag(row_AB, "B", B_TAG_X,    AB_TAG_TOP)

# ----------------------------------------------------------------------------
# Row 2: C and D
# ----------------------------------------------------------------------------
# C and D are INSETS at INDEPENDENT coordinates.
# The equal C_TOP/D_TOP values align their outer plot-container top edges.
row_CD_inner <- patchwork::plot_spacer() +
  patchwork::inset_element(
    wrap_elements(full = pC_composite),
    left = C_LEFT,
    right = C_RIGHT,
    bottom = C_TOP - C_HEIGHT,
    top = C_TOP,
    align_to = "full",
    on_top = TRUE,
    clip = FALSE
  ) +
  patchwork::inset_element(
    wrap_elements(full = pD_composite),
    left = D_LEFT,
    right = D_RIGHT,
    bottom = D_TOP - D_HEIGHT,
    top = D_TOP,
    align_to = "full",
    on_top = TRUE,
    clip = FALSE
  )

# Add C manually so A/C stay left-aligned and C never disappears.
row_CD <- patchwork::wrap_elements(full = row_CD_inner)
row_CD <- add_manual_tag(row_CD, "C", LEFT_TAG_X, CD_TAG_TOP)

# NO separate patchwork::inset_element() for the D label.
# pD_composite already carries the native tag "D" on its own plot canvas.
# This prevents any opaque tag-inset box from masking gene labels or points.

# ----------------------------------------------------------------------------
# Final figure
# ----------------------------------------------------------------------------
# The vertical gap is controlled by GAP_AB_CD at the top of the script.
final_ABCD <- (
  row_AB /
    plot_spacer() /
    row_CD
) +
  plot_layout(
    ncol = 1,
    heights = c(ROW_HEIGHTS[1], GAP_AB_CD, ROW_HEIGHTS[2])
  ) &
  theme(
    plot.background = element_rect(fill = "white", colour = NA)
  )

# ============================================================================
# 15. Export individual panels, both rows, and complete four-panel figure
# ============================================================================

message("[Export] Saving figures...")

save_figure(pA, "Fig5_A", 6.0, 4.2)
save_figure(pB, "Fig5_B", 10.8, 6.0)
save_figure(pC, "Fig5_C", 16.0, 7.6)
save_figure(pD, "Fig5_D", 7.2, 6.5)

save_figure(row_AB, "Fig5_AB", FIGURE_WIDTH, ROW_HEIGHTS[1])
save_figure(row_CD, "Fig5_CD", FIGURE_WIDTH, ROW_HEIGHTS[2])
save_figure(final_ABCD, "Fig5_ABCD_FINAL", FIGURE_WIDTH, FIGURE_HEIGHT)

message("========================================")
message("Figure 5 (A-D) completed")
message("Output directory: ", OUT)
message("Final figure: Fig5_ABCD_FINAL.pdf / .png")
message("========================================")

# ============================================================================
# 16. Record R package versions
# ============================================================================

# The package/session record helps reproduce the submitted figure.
writeLines(
  capture.output(sessionInfo()),
  file.path(OUT, "Fig5_R_sessionInfo.txt")
)
