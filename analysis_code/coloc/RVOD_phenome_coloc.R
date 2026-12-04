#!/usr/bin/env Rscript
# Purpose: Colocalize RVOD loci with external phenotype GWAS.
# Run from the directory containing code_package (for example, Desktop).
# External full inputs/software are not included; the bundled tables show format only.
# Inputs (full external data are required for formal analysis):
#   RVOD_EUR_meta_munge.txt: European RVOD variant summary statistics.
#   RVOD_EUR_meta.clumped: independent lead variants defining locus windows.
#   description.csv: phenotype descriptions, types, sample sizes and case fractions.
#   traits/: external GWAS summary tables; g1000.bim: European GRCh38 variant coordinate and allele map.
# Outputs: Per-trait colocalization results and posterior-probability matrix under data/results/coloc.
# R dependencies: coloc, data.table.
# Bundled tables contain at most 20 records and demonstrate format only.



library(data.table)
library(coloc)



############################################################
# 1. Paths
############################################################

rvod_file <- "./code_package/data/GWAS/RVOD_EUR_meta_munge.txt"
clump_file <- "./code_package/data/clump/RVOD_EUR_meta.clumped"

meta_file <- "./code_package/data/ldsc_traits/description.csv"

gwas_dir <- "./code_package/data/GWAS_traits"


# 1000 Genomes EUR hg38
bim_file <-
    "./code_package/data/LD_reference/g1000.bim"


out_dir <-
    "./code_package/data/coloc"


dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
)


out_all <-
    file.path(
        out_dir,
        "RVOD_phenome_coloc_all.tsv"
    )


out_matrix <-
    file.path(
        out_dir,
        "RVOD_phenome_coloc_PPH4_matrix.tsv"
    )



############################################################
# 2. Parameters
############################################################

# ±500 kb around each RVOD lead SNP
window <- 500000


# Minimum overlapping SNPs required for coloc
min_snps <- 10


# External GWAS MAF threshold
#
# RVOD GWAS was already filtered at MAF >= 0.01
# during upstream QC, so no RVOD MAF filtering is
# performed again here.
maf_cutoff <- 0.01



############################################################
# RVOD case fraction
#
# These counts should correspond to the RVOD GWAS used here.
############################################################

rvod_cases <- 19750

rvod_controls <- 1439598


rvod_s <-
    rvod_cases /
    (
        rvod_cases +
        rvod_controls
    )


cat(
    "RVOD case fraction:",
    rvod_s,
    "\n"
)



############################################################
# 3. Read RVOD loci
############################################################

clump <- fread(
    clump_file
)


loci <- clump[
    ,
    .(
        CHR =
            as.integer(CHR),

        lead_SNP =
            as.character(SNP),

        BP =
            as.integer(BP),

        P =
            as.numeric(P)
    )
]


loci <- loci[
    CHR %in% 1:22 &
    is.finite(BP)
]


loci[
    ,
    `:=`(
        start =
            pmax(
                1,
                BP - window
            ),

        end =
            BP + window
    )
]


cat(
    "Number of RVOD loci:",
    nrow(loci),
    "\n"
)


print(
    loci[
        ,
        .(
            CHR,
            lead_SNP,
            BP,
            P,
            start,
            end
        )
    ]
)



############################################################
# 4. Read RVOD GWAS
#
# RVOD was already filtered at MAF >= 0.01 upstream.
# The current file therefore does not need a frequency
# column for coloc.
############################################################

rvod <- fread(
    rvod_file,
    select = c(
        "SNP",
        "CHR",
        "BP",
        "BETA",
        "SE"
    ),
    showProgress = TRUE
)



############################################################
# Standardize RVOD columns
############################################################

rvod[
    ,
    `:=`(
        SNP =
            as.character(SNP),

        CHR =
            as.integer(
                gsub(
                    "^chr",
                    "",
                    CHR,
                    ignore.case = TRUE
                )
            ),

        BP =
            as.integer(BP),

        beta_rvod =
            as.numeric(BETA),

        se_rvod =
            as.numeric(SE)
    )
]


rvod[
    ,
    varbeta_rvod :=
        se_rvod^2
]



############################################################
# RVOD QC
#
# MAF QC is NOT repeated here because MAF >= 0.01
# was already applied to this GWAS before this file
# was generated.
############################################################

rvod <- rvod[
    grepl(
        "^rs[0-9]+$",
        SNP
    ) &

    CHR %in% 1:22 &

    is.finite(BP) &

    is.finite(beta_rvod) &

    is.finite(se_rvod) &
    se_rvod > 0 &

    is.finite(varbeta_rvod) &
    varbeta_rvod > 0
]



############################################################
# Keep only required RVOD columns
############################################################

rvod <- rvod[
    ,
    .(
        SNP,
        CHR,
        BP,
        beta_rvod,
        varbeta_rvod
    )
]


cat(
    "RVOD variants after QC:",
    nrow(rvod),
    "\n"
)



############################################################
# 5. Extract RVOD variants within the 8 loci
############################################################

rvod_regions <-
    vector(
        "list",
        nrow(loci)
    )


for(i in 1:nrow(loci)){


    tmp <- rvod[
        CHR == loci$CHR[i] &
        BP >= loci$start[i] &
        BP <= loci$end[i]
    ]


    if(nrow(tmp) > 0){


        tmp[
            ,
            locus_id := i
        ]


        rvod_regions[[i]] <- tmp
    }
}


rvod_locus <- rbindlist(
    rvod_regions,
    fill = TRUE
)


rvod_locus <- unique(
    rvod_locus,
    by = c(
        "locus_id",
        "SNP"
    )
)


rm(
    rvod,
    rvod_regions
)


gc()


cat(
    "RVOD variants within loci:",
    nrow(rvod_locus),
    "\n"
)



############################################################
# 6. Read 1000 Genomes EUR hg38 BIM
#
# Used only to map external GWAS CHR:BP -> rsID
############################################################

bim <- fread(
    bim_file,
    header = FALSE,
    select = c(
        1,
        2,
        4
    ),
    col.names = c(
        "CHR",
        "SNP",
        "BP"
    ),
    showProgress = TRUE
)


bim[
    ,
    `:=`(
        CHR =
            as.integer(
                gsub(
                    "^chr",
                    "",
                    CHR,
                    ignore.case = TRUE
                )
            ),

        SNP =
            as.character(SNP),

        BP =
            as.integer(BP)
    )
]



############################################################
# Keep only chromosomes containing RVOD loci
############################################################

bim <- bim[
    CHR %in% unique(
        loci$CHR
    )
]



############################################################
# Keep only BIM variants inside RVOD loci
############################################################

bim_regions <-
    vector(
        "list",
        nrow(loci)
    )


for(i in 1:nrow(loci)){


    tmp <- bim[
        CHR == loci$CHR[i] &
        BP >= loci$start[i] &
        BP <= loci$end[i]
    ]


    if(nrow(tmp) > 0){


        tmp[
            ,
            locus_id := i
        ]


        bim_regions[[i]] <- tmp
    }
}


snp_map <- rbindlist(
    bim_regions,
    fill = TRUE
)


snp_map <- unique(
    snp_map,
    by = c(
        "locus_id",
        "CHR",
        "BP"
    )
)


rm(
    bim,
    bim_regions
)


gc()


cat(
    "1000G variants within loci:",
    nrow(snp_map),
    "\n"
)



############################################################
# 7. Read and match 856-trait metadata
############################################################

# 1. Metadata
meta <- fread(meta_file)

meta[, match_name := tolower(
  gsub("[^A-Za-z0-9]", "", Description)
)]

# 2. GWAS files
files <- list.files(
  gwas_dir,
  pattern = "\\.EUR\\.gwama\\.sumstats\\.txt\\.gz$",
  full.names = TRUE
)

traits <- data.table(
  trait_name = sub(
    "\\.EUR\\.gwama\\.sumstats\\.txt\\.gz$",
    "",
    basename(files)
  ),
  trait_file = files
)

traits[, match_name := tolower(
  gsub("[^A-Za-z0-9]", "", trait_name)
)]

# 3. Match metadata
traits <- merge(
  traits,
  meta,
  by = "match_name",
  all.x = TRUE
)

# 4. Standardize columns
traits[, `:=`(
  trait_type = tolower(`Trait type`),
  trait_N = as.numeric(gsub(",", "", `N All`)),
  trait_cases = as.numeric(gsub(",", "", `N Cases`))
)]

traits[, trait_s := fifelse(
  trait_type == "binary",
  trait_cases / trait_N,
  NA_real_
)]

# 5. Keep required columns
traits <- traits[, .(
  trait_name,
  trait_file,
  Description,
  Category,
  Population,
  trait_type,
  trait_N,
  trait_s
)]

# 6. Confirm matching
stopifnot(
  nrow(traits) == 856,
  !anyNA(traits$Description),
  !anyDuplicated(traits$trait_name),
  all(file.exists(traits$trait_file)),
  all(traits$Population == "EUR"),
  all(traits$trait_type %in% c("binary", "quantitative")),
  all(is.finite(traits$trait_N) & traits$trait_N > 0),
  all(traits[
    trait_type == "binary",
    is.finite(trait_s) & trait_s > 0 & trait_s < 1
  ])
)

cat("External traits:", nrow(traits), "\n")
cat("Binary traits:", sum(traits$trait_type == "binary"), "\n")
cat("Quantitative traits:", sum(traits$trait_type == "quantitative"), "\n")
cat("Matched GWAS files:", sum(file.exists(traits$trait_file)), "\n")


############################################################
# 8. Phenome-wide coloc
############################################################

results <- list()

result_id <- 0



for(t in 1:nrow(traits)){


    trait <-
        traits$trait_name[t]


    trait_file <-
        traits$trait_file[t]


    description <-
        traits$Description[t]


    category <-
        traits$Category[t]


    trait_type <-
        traits$trait_type[t]


    trait_N <-
        traits$trait_N[t]


    trait_s <-
        traits$trait_s[t]


    is_binary <-
        trait_type == "binary"



    cat(
        "\n",
        t,
        "/",
        nrow(traits),
        "  ",
        trait,
        "\n",
        sep = ""
    )



    ########################################################
    # Read external GWAS
    ########################################################

    ext <- fread(
        trait_file,
        select = c(
            "CHR",
            "POS",
            "BETA",
            "SE",
            "AAF"
        ),
        showProgress = FALSE
    )



    ########################################################
    # Standardize external GWAS
    ########################################################

    ext[
        ,
        `:=`(
            CHR =
                as.integer(
                    gsub(
                        "^chr",
                        "",
                        CHR,
                        ignore.case = TRUE
                    )
                ),

            BP =
                as.integer(
                    POS
                ),

            beta_trait =
                as.numeric(
                    BETA
                ),

            se_trait =
                as.numeric(
                    SE
                ),

            aaf_trait =
                as.numeric(
                    AAF
                )
        )
    ]



    ########################################################
    # External MAF and variance
    ########################################################

    ext[
        ,
        maf_trait :=
            pmin(
                aaf_trait,
                1 - aaf_trait
            )
    ]


    ext[
        ,
        varbeta_trait :=
            se_trait^2
    ]



    ########################################################
    # External GWAS QC
    ########################################################

    ext <- ext[
        CHR %in% 1:22 &

        is.finite(BP) &

        is.finite(beta_trait) &

        is.finite(se_trait) &
        se_trait > 0 &

        is.finite(varbeta_trait) &
        varbeta_trait > 0 &

        is.finite(aaf_trait) &
        aaf_trait > 0 &
        aaf_trait < 1 &

        is.finite(maf_trait) &
        maf_trait >= maf_cutoff
    ]



    ########################################################
    # Keep only required external columns
    ########################################################

    ext <- ext[
        ,
        .(
            CHR,
            BP,
            beta_trait,
            varbeta_trait,
            maf_trait
        )
    ]



    ########################################################
    # Map CHR:BP to rsID using 1000G
    ########################################################

    ext <- merge(
        ext,
        snp_map,
        by = c(
            "CHR",
            "BP"
        ),
        all = FALSE
    )



    ########################################################
    # One rsID per locus
    ########################################################

    ext <- unique(
        ext,
        by = c(
            "locus_id",
            "SNP"
        )
    )



    ########################################################
    # Run coloc for each RVOD locus
    ########################################################

    for(i in 1:nrow(loci)){


        lead <-
            loci$lead_SNP[i]



        ####################################################
        # Match RVOD and external variants
        ####################################################

        dat <- merge(

            rvod_locus[
                locus_id == i
            ],

            ext[
                locus_id == i
            ],

            by = c(
                "locus_id",
                "SNP",
                "CHR",
                "BP"
            ),

            all = FALSE
        )



        ####################################################
        # Number of overlapping SNPs
        ####################################################

        nsnp <-
            nrow(dat)



        ####################################################
        # Too few overlapping SNPs
        ####################################################

        if(nsnp < min_snps){


            result_id <-
                result_id + 1


            results[[result_id]] <-
                data.table(

                    trait =
                        trait,

                    description =
                        description,

                    category =
                        category,

                    trait_type =
                        trait_type,

                    trait_N =
                        trait_N,

                    trait_s =
                        trait_s,

                    lead_SNP =
                        lead,

                    CHR =
                        loci$CHR[i],

                    BP =
                        loci$BP[i],

                    nsnp =
                        nsnp,

                    PP.H0 =
                        NA_real_,

                    PP.H1 =
                        NA_real_,

                    PP.H2 =
                        NA_real_,

                    PP.H3 =
                        NA_real_,

                    PP.H4 =
                        NA_real_,

                    status =
                        "insufficient_snps"
                )


            next
        }



        ####################################################
        # Dataset 1: RVOD
        #
        # RVOD is case-control.
        #
        # MAF is not supplied because:
        # 1. MAF >= 0.01 QC was already performed upstream
        # 2. beta and varbeta are directly available
        ####################################################

        dataset1 <- list(

            snp =
                dat$SNP,

            beta =
                dat$beta_rvod,

            varbeta =
                dat$varbeta_rvod,

            type =
                "cc",

            s =
                rvod_s
        )



        ####################################################
        # Dataset 2: external trait
        #
        # MAF and N are retained because quantitative traits
        # require them when sdY is not available.
        ####################################################

        dataset2 <- list(

            snp =
                dat$SNP,

            beta =
                dat$beta_trait,

            varbeta =
                dat$varbeta_trait,

            MAF =
                dat$maf_trait,

            N =
                trait_N,

            type =
                if(is_binary)
                    "cc"
                else
                    "quant"
        )


        if(is_binary){

            dataset2$s <-
                trait_s
        }



        ####################################################
        # Run coloc
        ####################################################

        fit <- tryCatch(

            suppressMessages(

                coloc.abf(
                    dataset1,
                    dataset2
                )
            ),

            error =
                function(e)
                    NULL
        )



        ####################################################
        # Coloc error
        ####################################################

        if(is.null(fit)){


            result_id <-
                result_id + 1


            results[[result_id]] <-
                data.table(

                    trait =
                        trait,

                    description =
                        description,

                    category =
                        category,

                    trait_type =
                        trait_type,

                    trait_N =
                        trait_N,

                    trait_s =
                        trait_s,

                    lead_SNP =
                        lead,

                    CHR =
                        loci$CHR[i],

                    BP =
                        loci$BP[i],

                    nsnp =
                        nsnp,

                    PP.H0 =
                        NA_real_,

                    PP.H1 =
                        NA_real_,

                    PP.H2 =
                        NA_real_,

                    PP.H3 =
                        NA_real_,

                    PP.H4 =
                        NA_real_,

                    status =
                        "coloc_error"
                )


            next
        }



        ####################################################
        # Save result
        ####################################################

        sm <-
            fit$summary


        result_id <-
            result_id + 1


        results[[result_id]] <-
            data.table(

                trait =
                    trait,

                description =
                    description,

                category =
                    category,

                trait_type =
                    trait_type,

                trait_N =
                    trait_N,

                trait_s =
                    trait_s,

                lead_SNP =
                    lead,

                CHR =
                    loci$CHR[i],

                BP =
                    loci$BP[i],

                nsnp =
                    as.integer(
                        sm["nsnps"]
                    ),

                PP.H0 =
                    as.numeric(
                        sm["PP.H0.abf"]
                    ),

                PP.H1 =
                    as.numeric(
                        sm["PP.H1.abf"]
                    ),

                PP.H2 =
                    as.numeric(
                        sm["PP.H2.abf"]
                    ),

                PP.H3 =
                    as.numeric(
                        sm["PP.H3.abf"]
                    ),

                PP.H4 =
                    as.numeric(
                        sm["PP.H4.abf"]
                    ),

                status =
                    "ok"
            )



        cat(
            "  ",
            lead,
            "  SNP=",
            nsnp,
            "  PP.H4=",
            round(
                as.numeric(
                    sm["PP.H4.abf"]
                ),
                3
            ),
            "\n",
            sep = ""
        )
    }



    rm(ext)

    gc()
}



############################################################
# 9. Combine results
############################################################

final <- rbindlist(
    results,
    fill = TRUE
)



############################################################
# Each trait × locus must occur once
############################################################

stopifnot(
    !anyDuplicated(
        final[
            ,
            .(
                trait,
                lead_SNP
            )
        ]
    )
)



############################################################
# Expected number = 856 × 8 = 6848
############################################################

stopifnot(
    nrow(final) ==
    nrow(traits) *
    nrow(loci)
)



############################################################
# Keep locus order
############################################################

final[
    ,
    lead_SNP :=
        factor(
            lead_SNP,
            levels =
                loci$lead_SNP
        )
]


setorder(
    final,
    trait,
    lead_SNP
)


final[
    ,
    lead_SNP :=
        as.character(
            lead_SNP
        )
]



############################################################
# 10. Output 1
#
# Complete coloc results
############################################################

fwrite(
    final,
    out_all,
    sep = "\t"
)



############################################################
# 11. Output 2
#
# PP.H4 matrix
############################################################

pp_matrix <- dcast(
    final,
    trait ~ lead_SNP,
    value.var = "PP.H4"
)



############################################################
# Keep RVOD locus order
############################################################

setcolorder(
    pp_matrix,
    c(
        "trait",

        loci$lead_SNP[
            loci$lead_SNP %in%
            names(
                pp_matrix
            )
        ]
    )
)



fwrite(
    pp_matrix,
    out_matrix,
    sep = "\t"
)



############################################################
# 12. Summary
############################################################

cat(
    "\n========================================\n"
)


cat(
    "Phenome-wide RVOD coloc finished\n"
)


cat(
    "========================================\n"
)


cat(
    "Traits:",
    nrow(traits),
    "\n"
)


cat(
    "RVOD loci:",
    nrow(loci),
    "\n"
)


cat(
    "Expected trait-locus combinations:",
    nrow(traits) *
    nrow(loci),
    "\n"
)


cat(
    "Observed trait-locus combinations:",
    nrow(final),
    "\n"
)


cat(
    "Successful:",
    sum(
        final$status ==
        "ok"
    ),
    "\n"
)


cat(
    "Insufficient SNPs:",
    sum(
        final$status ==
        "insufficient_snps"
    ),
    "\n"
)


cat(
    "Coloc errors:",
    sum(
        final$status ==
        "coloc_error"
    ),
    "\n"
)


cat(
    "PP.H4 >= 0.80:",
    sum(
        final$PP.H4 >= 0.80,
        na.rm = TRUE
    ),
    "\n"
)


cat(
    "PP.H4 >= 0.90:",
    sum(
        final$PP.H4 >= 0.90,
        na.rm = TRUE
    ),
    "\n"
)


cat(
    "\nOutput files:\n"
)


cat(
    out_all,
    "\n"
)


cat(
    out_matrix,
    "\n"
)


cat(
    "========================================\n"
)
