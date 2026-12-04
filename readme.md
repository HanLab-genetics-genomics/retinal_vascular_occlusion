# Retinal vascular genetics

Code for genetic analyses of retinal vascular occlusive disease (RVOD), retinal artery occlusion (RAO) and retinal vein occlusion (RVO).

## Contents

- `analysis_code/`: GWAS preparation, meta-analysis, heritability, genetic correlation, gene prioritization, Mendelian randomization, colocalization, single-cell enrichment and drug-target annotation.
- `fig_code/`: R scripts for Figures 2–5.
- `data/`: example input and result files.
- `fig_output/`: supplied figure outputs.

## Requirements

The scripts use R, Python and Bash. Analysis-specific software includes METAL, PLINK, MAGMA, ANNOVAR, FUSION, SMR, FLAMES, scDRS and GCTA.

Install the packages required by each script. These include `MungeSumstats`, `ldscr`, `susieR`, `TwoSampleMR`, `MRlap` and `coloc`, together with data-handling and plotting packages.

## Running the code

Run commands from the directory containing `code_package/`. Update input paths, software locations and cluster settings as needed. Run individual analysis scripts, followed by the figure scripts once their required result files are available.

For example, after supplying the required inputs:

```bash
Rscript code_package/fig_code/Fig4.R
```

Several shell scripts use Slurm; adjust their job settings for your computing environment. Input and output paths are defined within each script.

## Data

The bundled tabular files are truncated examples showing the expected formats. Full GWAS summary statistics, LD reference panels, expression models and single-cell datasets are not included. Obtain the complete inputs from the relevant data sources before running the analyses.
