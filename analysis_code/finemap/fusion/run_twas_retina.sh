#!/usr/bin/env bash
# Purpose: Harmonize retina prediction models and run chromosome-wise FUSION TWAS.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_EUR_meta_munge.txt: European RVOD GWAS summary statistics.
#   AMD_GWAS_to_Retina_eQTL_IDs.txt: retina/rsID mapping; final.pos and indexed RData files: retina prediction models.
#   g1000chr<chr>.bed/.bim/.fam: external chromosome-split GRCh38 European LD panel.
# Outputs: Prepared model copies, LD subsets and TWAS results under data/TWAS_Retina.
# R dependencies: data.table.
# External software and environments: install the commands used below in the named Conda environment; resources are not bundled.
# External .pos WGT entries must use basenames in the configured flat weights directory.
# Bundled tables contain at most 20 records and demonstrate format only.

#SBATCH --job-name=RVOD_Retina_TWAS
#SBATCH --partition=science
#SBATCH --array=1-22%22
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=24:00:00
#SBATCH --output=./code_package/data/TWAS/Retina_%A_%a.out
#SBATCH --error=./code_package/data/TWAS/Retina_%A_%a.err

set -euo pipefail

# Run FUSION in its installation directory without changing the caller's paths.
# FUSION_DIR must name an external installation; no software is bundled.
run_fusion() {
    fusion_dir="$1"
    shift
    caller_dir="$PWD"
    [[ "$fusion_dir" == /* ]] || fusion_dir="$caller_dir/$fusion_dir"
    test -f "$fusion_dir/FUSION.assoc_test.R"
    fusion_args=()
    path_next=false
    for value in "$@"; do
        if "$path_next"; then
            [[ "$value" == /* ]] || value="$caller_dir/$value"
            path_next=false
        fi
        fusion_args+=("$value")
        case "$value" in
            --sumstats|--weights|--weights_dir|--ref_ld_chr|--out) path_next=true ;;
        esac
    done
    (
        cd "$fusion_dir"
        Rscript FUSION.assoc_test.R "${fusion_args[@]}"
    )
}

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate r44_qc

export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

# ============================================================
# 1. Paths
# ============================================================

export SRC=./code_package/data/Retina_weights
export GWAS=./code_package/data/GWAS/RVOD_EUR_meta_munge.txt
export FUSION="${FUSION_DIR:?Set FUSION_DIR to your external FUSION installation relative to the package parent}"
export REF=./code_package/data/LD_reference_chr/g1000chr
export OUT=./code_package/data/TWAS_Retina

export RUN="${OUT}_${RETINA_RUN_ID:-${SLURM_ARRAY_JOB_ID}}"
export CHR=${SLURM_ARRAY_TASK_ID}

mkdir -p "$RUN"

echo "Array=${SLURM_ARRAY_JOB_ID} chr=${CHR} start=$(date)"


# ============================================================
# 2. Prepare shared inputs only once
# ============================================================

exec 9>"$RUN/prep.lock"
flock -x 9

if [[ ! -f "$RUN/READY" ]]; then

Rscript - <<'RS'
library(data.table)
setDTthreads(1)

out <- Sys.getenv("RUN")
src <- Sys.getenv("SRC")

# Retina SNP ID mapping
mp <- fread(
  file.path(src,"AMD_GWAS_to_Retina_eQTL_IDs.txt"),
  select=c("Retina_eQTL_ID","AMD_GWAS_ID")
)

# Remove ambiguous mappings
bad <- duplicated(mp$Retina_eQTL_ID) |
       duplicated(mp$Retina_eQTL_ID,fromLast=TRUE)

mp <- mp[!bad & !is.na(AMD_GWAS_ID) & nzchar(AMD_GWAS_ID)]
setkey(mp,Retina_eQTL_ID)

saveRDS(mp,file.path(out,"ID_map.rds"),compress=FALSE)
rm(mp); gc()

# Split GWAS by chromosome
g <- fread(
  Sys.getenv("GWAS"),
  select=c("CHR","SNP","A1","A2","Z")
)

g[,`:=`(
  CHR=as.integer(sub("^chr","",CHR,ignore.case=TRUE)),
  A1=toupper(A1),
  A2=toupper(A2),
  Z=as.numeric(Z)
)]

g <- g[
  CHR %in% 1:22 &
  !is.na(SNP) &
  is.finite(Z) &
  A1 %in% c("A","C","G","T") &
  A2 %in% c("A","C","G","T") &
  A1!=A2
]

setkey(g,CHR)

p <- fread(file.path(src,"final.pos"))
if (anyDuplicated(basename(p$WGT))) stop("Retina weight basenames must be unique in the flat weights directory.")
p[,CHR:=as.integer(sub("^chr","",CHR,ignore.case=TRUE))]

for(chr in 1:22) {

  fwrite(
    g[.(chr),.(SNP,A1,A2,Z)],
    sprintf("%s/GWAS.chr%d.txt",out,chr),
    sep="\t"
  )

  fwrite(
    p[CHR==chr,.(WGT,ID,CHR,P0,P1)],
    sprintf("%s/Retina.chr%d.pos",out,chr),
    sep="\t"
  )
}

cat("GWAS and position files ready\n")
RS

touch "$RUN/READY"

fi

flock -u 9


# ============================================================
# 3. Harmonize Retina weights for this chromosome
# ============================================================

if [[ ! -s "$RUN/Retina.chr${CHR}.ready.pos" ]]; then

Rscript - <<'RS'
library(data.table)
setDTthreads(1)

chr <- as.integer(Sys.getenv("CHR"))
out <- Sys.getenv("RUN")

p <- fread(sprintf("%s/Retina.chr%d.pos",out,chr))
mp <- readRDS(file.path(out,"ID_map.rds"))

wdir <- out
dir.create(wdir,recursive=TRUE,showWarnings=FALSE)

ids <- vector("list",nrow(p))

for(i in seq_len(nrow(p))) {

  e <- new.env(parent=globalenv())
  load(file.path(Sys.getenv("SRC"),basename(p$WGT[i])),envir=e)

  old <- as.character(e$snps[,2])
  mapped <- mp[.(old),AMD_GWAS_ID]

  newid <- old
  ok <- !is.na(mapped) & nzchar(mapped)
  newid[ok] <- mapped[ok]

  if(anyDuplicated(newid))
    stop("Duplicated IDs in ",p$WGT[i])

  e$snps[,2] <- newid
  rownames(e$wgt.matrix) <- newid

  p$WGT[i] <- paste0("chr", chr, "_", basename(p$WGT[i]))
  dest <- file.path(wdir,p$WGT[i])
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)

  save(
    list=ls(e,all.names=TRUE),
    envir=e,
    file=dest,
    compress=FALSE
  )

  ids[[i]] <- newid
}

fwrite(
  data.table(SNP=unique(unlist(ids,use.names=FALSE))),
  sprintf("%s/SNPs.chr%d.txt",out,chr),
  col.names=FALSE
)

fwrite(
  p,
  sprintf("%s/Retina.chr%d.ready.pos",out,chr),
  sep="\t"
)

cat("chr",chr,":",nrow(p),"models prepared\n")
RS

fi


# ============================================================
# 4. Extract LD and run FUSION
# ============================================================

if [[ ! -s "$RUN/retina.chr${CHR}.bed" ||
      ! -s "$RUN/retina.chr${CHR}.bim" ||
      ! -s "$RUN/retina.chr${CHR}.fam" ]]; then

  plink \
    --bfile "${REF}${CHR}" \
    --extract "$RUN/SNPs.chr${CHR}.txt" \
    --keep-allele-order \
    --threads 1 \
    --memory 30000 \
    --make-bed \
    --out "$RUN/retina.chr${CHR}" \
    > "$RUN/plink.chr${CHR}.log" 2>&1

fi

# FUSION is launched through the inline function defined above.

run_fusion "$FUSION" \
  --sumstats "$RUN/GWAS.chr${CHR}.txt" \
  --weights "$RUN/Retina.chr${CHR}.ready.pos" \
  --weights_dir "$RUN" \
  --ref_ld_chr "$RUN/retina.chr" \
  --chr "$CHR" \
  --out "$RUN/Retina.chr${CHR}.dat"

test -s "$RUN/Retina.chr${CHR}.dat"

touch "$RUN/chr${CHR}.ok"

echo "chr${CHR} finished $(date)"


# ============================================================
# 5. Automatically merge after all 22 chromosomes finish
# ============================================================

(
flock -x 8

completed=$(find "$RUN" -maxdepth 1 -name 'chr*.ok' | wc -l)

if [[ "$completed" -eq 22 && ! -f "$RUN/MERGED" ]]; then

Rscript - <<'RS'
library(data.table)
setDTthreads(1)

out <- Sys.getenv("RUN")
f <- sprintf("%s/Retina.chr%d.dat",out,1:22)

stopifnot(all(file.exists(f)),all(file.size(f)>0))

x <- rbindlist(lapply(f,fread),fill=TRUE)

x[,`:=`(
  TWAS.Z=as.numeric(TWAS.Z),
  TWAS.P=as.numeric(TWAS.P)
)]

x <- x[
  is.finite(TWAS.Z) &
  is.finite(TWAS.P) &
  TWAS.P>0 &
  TWAS.P<=1
]

stopifnot(nrow(x)>0)

x[,FDR:=p.adjust(TWAS.P,"BH")]
x[,FDR_sig:=FDR<0.05]

setorder(x,TWAS.P)

fwrite(
  x,
  file.path(out,"Retina_TWAS_all.tsv"),
  sep="\t"
)

cat("Valid tests:",nrow(x),
    "FDR<0.05:",sum(x$FDR_sig),"\n")
RS

cp "$RUN/Retina_TWAS_all.tsv" \
   "$OUT/.Retina_TWAS_${SLURM_ARRAY_JOB_ID}.tmp"

mv "$OUT/.Retina_TWAS_${SLURM_ARRAY_JOB_ID}.tmp" \
   "$OUT/Retina_TWAS_all.tsv"

touch "$RUN/MERGED"

echo "All chromosomes merged: $OUT/Retina_TWAS_all.tsv"

fi

) 8>"$RUN/merge.lock"
