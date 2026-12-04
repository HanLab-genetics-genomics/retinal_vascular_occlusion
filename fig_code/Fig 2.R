# Purpose: Draw mirrored Manhattan plots for European and multi-ancestry RVOD.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_EUR_meta_munge.txt and RVOD_multi_meta_munge.txt: full GWAS SNP positions and P values (external).
#   Corresponding .clumped files: lead variants; _ANNOVAR.tsv files: lead-variant gene annotations (external/generated).
# Outputs: Manhattan PDF/PNG under fig_output/GWAS; no GWAS example is bundled.
# R dependencies: data.table, ggnewscale, ggplot2, ggrepel.
# Bundled tables contain at most 20 records and demonstrate format only.

############################################################
# RVOD mirrored Manhattan plot
# Top: European ancestry meta-analysis
# Bottom: Multi-ancestry meta-analysis
# GRCh38
############################################################

library(data.table)
library(ggplot2)
library(ggrepel)
library(ggnewscale)


############################################################
# 1. Input
############################################################

eur_gwas_file <- "./code_package/data/GWAS/RVOD_EUR_meta_munge.txt"
multi_gwas_file <- "./code_package/data/GWAS/RVOD_multi_meta_munge.txt"

eur_anno_file <- "./code_package/data/annovar/RVOD_EUR_meta_ANNOVAR.tsv"
multi_anno_file <- "./code_package/data/annovar/RVOD_multi_meta_ANNOVAR.tsv"

eur_clump_file <- "./code_package/data/clump/RVOD_EUR_meta.clumped"
multi_clump_file <- "./code_package/data/clump/RVOD_multi_meta.clumped"

out_dir <- "./code_package/fig_output/GWAS"

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


out_png <- file.path(
  out_dir,
  "RVOD_EUR_vs_multi_mirrored_Manhattan4.png"
)

out_pdf <- file.path(
  out_dir,
  "RVOD_EUR_vs_multi_mirrored_Manhattan4.pdf"
)



############################################################
# 2. Preferred gene labels
############################################################

preferred_gene <- c(
  "rs4657825"  = "CFH",
  "rs225723"   = "VTA1",
  "rs225712"   = "VTA1",
  "rs5757572"  = "PDGFB",
  "rs79327504" = "MEF2C",
  "rs4965242"  = "MEF2A"
)



############################################################
# 3. Functions
############################################################

read_gwas <- function(file){

  x <- fread(
    file,
    select=c(
      "SNP",
      "CHR",
      "BP",
      "P"
    )
  )

  x[, `:=`(
    CHR=as.integer(CHR),
    BP=as.numeric(BP),
    P=as.numeric(P)
  )]


  x <- x[
    CHR %in% 1:22 &
      is.finite(BP) &
      BP > 0 &
      is.finite(P) &
      P > 0 &
      P <= 1
  ]

  x[, logP := -log10(P)]

  return(x)

}



choose_gene <- function(
    snp,
    gene
){

  if(
    snp %in% names(preferred_gene)
  ){

    return(
      preferred_gene[[snp]]
    )

  }


  return(
    trimws(
      strsplit(gene,",")[[1]][1]
    )
  )

}



############################################################
# Read independent lead SNPs from PLINK clumping results
############################################################

read_lead_snps <- function(
  clump_file,
  anno_file,
  gwas_dt
) {

  # 1. Read clumped lead SNPs
  clump <- fread(clump_file)

  if (!"SNP" %in% names(clump)) {
    stop("No SNP column in: ", clump_file)
  }

  clump[, SNP := as.character(SNP)]

  clump <- unique(
    clump[, .(SNP)],
    by = "SNP"
  )

  # 2. Match lead SNPs with GWAS
  lead <- merge(
    clump,
    gwas_dt,
    by = "SNP",
    all.x = TRUE,
    sort = FALSE
  )

  if (nrow(lead) != nrow(clump)) {
    stop("Unexpected duplicate SNPs in GWAS: ", clump_file)
  }

  if (anyNA(lead$P)) {
    warning(
      "Lead SNPs missing from GWAS: ",
      paste(lead[is.na(P), SNP], collapse = ", ")
    )
  }

  lead <- lead[
    is.finite(P) & P < 5e-8
  ]

  # 3. Read ANNOVAR annotations
  anno <- fread(anno_file)

  if (!all(c("SNP", "gene") %in% names(anno))) {
    stop("ANNOVAR requires SNP and gene columns")
  }

  anno[, SNP := as.character(SNP)]

  anno <- unique(
    anno[, .(SNP, gene)],
    by = "SNP"
  )

  # 4. Merge gene annotations
  lead <- merge(
    lead,
    anno,
    by = "SNP",
    all.x = TRUE,
    sort = FALSE
  )

  # 5. Apply preferred gene labels
  lead[
    ,
    label_gene := mapply(
      choose_gene,
      SNP,
      fifelse(is.na(gene), "", gene),
      USE.NAMES = FALSE
    )
  ]

  lead[
    is.na(label_gene) |
      label_gene == "" |
      label_gene == ".",
    label_gene := SNP
  ]

  # 6. Sort
  setorder(lead, CHR, BP)

  cat("\nLead SNPs from:", basename(clump_file), "\n")
  cat("Number of significant lead SNPs:", nrow(lead), "\n")

  print(
    lead[
      ,
      .(SNP, CHR, BP, P, label_gene)
    ]
  )

  return(lead)
}



add_position <- function(
    x,
    chr_length
){

  x <- merge(
    x,
    chr_length[,.(CHR,offset)],
    by="CHR",
    all.x=TRUE,
    sort=FALSE
  )

  x[,BPcum:=BP+offset]

  return(x)

}



############################################################
# 4. Read GWAS
############################################################

eur_gwas <- read_gwas(
  eur_gwas_file
)

multi_gwas <- read_gwas(
  multi_gwas_file
)


eur_sig <- read_lead_snps(
  clump_file = eur_clump_file,
  anno_file = eur_anno_file,
  gwas_dt = eur_gwas
)

multi_sig <- read_lead_snps(
  clump_file = multi_clump_file,
  anno_file = multi_anno_file,
  gwas_dt = multi_gwas
)

# Verify expected number of lead SNPs
if (nrow(eur_sig) != 8) {
  warning("EUR lead SNP count is not 8: ", nrow(eur_sig))
}

if (nrow(multi_sig) != 10) {
  warning("Multi-ancestry lead SNP count is not 10: ", nrow(multi_sig))
}


############################################################
# 5. Common chromosome positions
############################################################

all_gwas <- rbindlist(
  list(
    eur_gwas[,.(CHR,BP)],
    multi_gwas[,.(CHR,BP)]
  )
)


chr_length <- all_gwas[
  ,
  .(
    chr_len=max(BP)
  ),
  by=CHR
][order(CHR)]


chr_length[
  ,
  offset := data.table::shift(
    cumsum(as.numeric(chr_len)),
    n = 1L,
    fill = 0
  )
]

axis_df <- chr_length[
  ,
  .(
    CHR,
    center=offset+chr_len/2
  )
]


eur_gwas <- add_position(
  eur_gwas,
  chr_length
)

multi_gwas <- add_position(
  multi_gwas,
  chr_length
)

eur_sig <- add_position(
  eur_sig,
  chr_length
)

multi_sig <- add_position(
  multi_sig,
  chr_length
)



############################################################
# 6. Mirror direction
# Top: EUR
# Bottom: Multi-ancestry
############################################################

eur_gwas[, y:=logP]

multi_gwas[, y:=-logP]


eur_sig[, y:=logP]

multi_sig[, y:=-logP]


plot_dat <- rbindlist(
  list(
    eur_gwas,
    multi_gwas
  )
)

############################################################
# Identify multi-ancestry-specific significant loci
############################################################

# ±500 kb around EUR lead SNPs defines a matching locus
locus_window <- 500000

multi_sig[
  ,
  EUR_overlap := vapply(
    seq_len(.N),
    function(i) {
      any(
        eur_sig$CHR == multi_sig$CHR[i] &
        abs(eur_sig$BP - multi_sig$BP[i]) <= locus_window
      )
    },
    logical(1)
  )
]

# Highlight loci significant only in multi-ancestry GWAS
multi_sig[
  ,
  label_color := fifelse(
    EUR_overlap,
    "normal",
    "highlight"
  )
]

cat("\nMulti-ancestry-specific loci:\n")

print(
  multi_sig[
    label_color == "highlight",
    .(SNP, CHR, BP, P, label_gene)
  ]
)

y_lim <- max(
  plot_dat$logP,
  na.rm=TRUE
)+5



############################################################
# 7. Plot
############################################################

p <- ggplot(
  plot_dat,
  aes(
    x=BPcum,
    y=y
  )
)+


geom_point(
  aes(
    color=factor(CHR %% 2)
  ),
  size=0.35,
  alpha=0.6
)+



scale_color_manual(
  values=c(
    "1"="#4C78A8", ##"#4C78A8","#9C3F17","#78A6C8"
    "0"="#9E9E9E" ##"#9E9E9E","#F2D58A","#C6E0EA"
  ),
  guide="none"
)+

ggnewscale::new_scale_color() +

# genome-wide significance threshold

geom_hline(
  yintercept=c(
    -log10(5e-8),
    log10(5e-8)
  ),
  linetype="dashed",
  color="#C44E52",
  linewidth=0.5
)+


# center line

geom_hline(
  yintercept=0,
  color="grey70",
  linewidth=0.4
)+


# significant SNPs

geom_point(
  data=eur_sig,
  color="red",
  size=2
)+

geom_point(
  data=multi_sig,
  color="red",
  size=2
)+


############################################################
# EUR labels: all black
############################################################

geom_text_repel(
  data = eur_sig,
  aes(label = label_gene),
  color = "black",
  size = 5,
  fontface = "italic",
  max.overlaps = Inf,
  box.padding = 0.4,
  point.padding = 0.2,
  segment.color = NA
) +

############################################################
# Multi-ancestry labels
# Newly significant loci highlighted in red
############################################################

geom_text_repel(
  data = multi_sig,
  aes(
    label = label_gene,
    color = label_color
  ),
  size = 5,
  fontface = "italic",
  max.overlaps = Inf,
  box.padding = 0.4,
  point.padding = 0.2,
  segment.color = NA
) +

scale_color_manual(
  values = c(
    "normal" = "black",
    "highlight" = "#D73027"
  ),
  guide = "none"
) +


scale_x_continuous(
  breaks=axis_df$center,
  labels=axis_df$CHR,
  expand=expansion(
    mult=c(0.005,0.005)
  )
)+


scale_y_continuous(
  limits=c(
    -y_lim,
    y_lim
  ),
  breaks=pretty(
    c(-y_lim,y_lim),
    n=8
  ),
  labels=function(x) abs(x)
)+


labs(
  x="Chromosome",
  y=expression(-log[10](P))
)+


# Panel labels

annotate(
  "text",
  x=min(axis_df$center),
  y=y_lim-1,
  label="European GWAS",
  hjust=0,
  size=6,
  fontface="bold",
  color="#355C85"
)+

annotate(
  "text",
  x=min(axis_df$center),
  y=-y_lim+1,
  label="Multi-ancestry GWAS",
  hjust=0,
  size=6,
  fontface="bold",
  color="#355C85"
)+


theme_classic(
  base_size=14
)+

theme(

  plot.title=element_text(
    hjust=0.5,
    face="bold",
    size=18
  ),

  axis.text.x=element_text(
    size=11,
    color="black"
  ),

  axis.text.y=element_text(
    size=11,
    color="black"
  )

)



############################################################
# 8. Save
############################################################

ggsave(
  out_png,
  p,
  width=14,
  height=8,
  dpi=500
)


ggsave(
  out_pdf,
  p,
  width=14,
  height=8
)


cat("Saved:\n")
cat(out_png,"\n")
cat(out_pdf,"\n")
