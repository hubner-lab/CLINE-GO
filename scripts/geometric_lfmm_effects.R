#!/usr/bin/env Rscript
# One LFMM2 fit on the whole imputed matrix: the effect size of EVERY locus on every offset
# predictor, plus the training-site standardisation (Gain et al. 2023; the fit inside
# LEA::genetic.gap()). Set-independent: a SNP set only picks rows of it. Read by
# offset_forward_reverse.R and offset_random_null.R, which project the geometric offset of a
# set -- or of a random draw -- from these rows instead of refitting LFMM2 per set.
#
# geometric_offset.R itself still runs LEA::genetic.gap() (its own fit); the readers of this
# file recompute that script's site offsets from it and stop if they differ (tolerance 1e-10,
# the HOIST_TOL of geometric_offset.R), so the two fits cannot drift apart silently.
#
# Arg order (7 positional):
#  1 LFMM_IMP_FULL  full imputed matrix of the climate-valid samples (lfmm_imp_full_climate)
#  2 VCFSNP         its .vcfsnp (one row per column)
#  3 ENV_SITE_PRES  climate_present_site.tsv (one row per sample, `sample` column)
#  4 PREDICTORS     comma-separated offset predictors (Maladaptation.predictors)
#  5 K              number of latent factors
#  6 SCALE          TRUE/FALSE: standardise the environment (genetic.gap's scale =)
#  7 OUTPUT         .qs: list(effects, scaler, K, scale, predictors, snp_ids, env_samples)

suppressPackageStartupMessages({
    library(data.table)
    library(dplyr)
    library(qs)
    library(stringr)
})
source("/pipeline/scripts/R/lib/offset_engines.R")  # go_fit_effects(), offset_snp_ids()

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7) {
    stop("geometric_lfmm_effects.R: expected 7 arguments, got ", length(args))
}
LFMM_IMP_FULL <- args[1]
VCFSNP        <- args[2]
ENV_SITE_PRES <- args[3]
PREDICTORS    <- args[4] %>% str_split(',') %>% unlist
K             <- as.integer(args[5])
SCALE         <- as.logical(args[6])
OUTPUT        <- args[7]
if (is.na(K)) stop("FATAL: geometric offset needs one integer K, got: ", args[5])

set.seed(42)   # as geometric_offset.R; LFMM2's ridge fit is deterministic
message(paste0('INFO: LFMM2 effects for the geometric offset: K=', K, '  scale=', SCALE))

lfmm_imp <- as.matrix(fread(LFMM_IMP_FULL))
message(paste0('INFO: LFMM matrix: ', nrow(lfmm_imp), ' samples x ', ncol(lfmm_imp), ' SNPs'))
if (any(lfmm_imp == 9, na.rm = TRUE)) {
    stop("Geometric offset effects: genotype matrix contains the LFMM missing code 9 — this is ",
         "an UNIMPUTED LFMM file. Requires an imputed matrix (*_imp*).")
}
snp_ids <- offset_snp_ids(VCFSNP, chr_as_character = FALSE)   # as geometric_offset.R reads it
if (ncol(lfmm_imp) != length(snp_ids)) {
    stop(sprintf('FATAL: Column count mismatch - lfmm_imp has %d columns but vcfsnp has %d rows.',
                 ncol(lfmm_imp), length(snp_ids)))
}

env_tab <- fread(ENV_SITE_PRES, colClasses = c('sample' = 'character'))
if (!'sample' %in% names(env_tab)) {
    stop('FATAL: ', ENV_SITE_PRES, ' has no `sample` column. Re-run mode=structure.')
}
if (nrow(lfmm_imp) != nrow(env_tab)) {
    stop(sprintf(paste0('FATAL: Sample-count mismatch -- %s has %d rows, the genotype matrix %d. ',
                        'Both must be the same climate-valid sample set.'),
                 ENV_SITE_PRES, nrow(env_tab), nrow(lfmm_imp)))
}
env <- as.matrix(env_tab %>% dplyr::select(!!PREDICTORS))

fit <- go_fit_effects(lfmm_imp, env, K, SCALE)
dir.create(dirname(OUTPUT), recursive = TRUE, showWarnings = FALSE)
qsave(list(effects = fit$effects, scaler = fit$scaler, K = K, scale = SCALE,
           predictors = PREDICTORS, snp_ids = snp_ids, env_samples = env_tab$sample), OUTPUT)
message(sprintf('INFO: Saved LFMM2 effects (%d loci x %d predictors): %s',
                nrow(fit$effects), ncol(fit$effects), OUTPUT))
