library(dplyr)
library(data.table)
library(gradientForest)
library(stringr)
library(qs)
source("/pipeline/scripts/R/lib/offset_engines.R")  # gf_fit_snps()
args = commandArgs(trailingOnly=TRUE)
##############
LFMM = args[1]
SIGSNPS = args[2]       # Selected_SNPs.tsv with SNPID column
VCFSNP = args[3]        # .vcfsnp file
REMOVED = args[4]       # .removed file
SAMPLES = args[5]
CLIM_PRESENT_SITE = args[6]
PREDICTORS_SELECTED = args[7] %>% str_split(',') %>% unlist
NTREE = args[8] %>% as.numeric
COR_THRESHOLD = args[9] %>% as.numeric
SPATIAL_CORRECTION = args[10]         # "with" or "without"
MODEL_TYPE = args[11]   # "adaptive" or "random"
OUTPUT = args[12]
# Appended after OUTPUT (positions 13-14), matching rda.R's "append after
# outputs, never insert mid-list" convention — inserting earlier would
# silently shift MODEL_TYPE/OUTPUT. "NULL" (literal string) when
# SPATIAL_CORRECTION == 'without' (workflow/rules/maladaptation.smk's
# nospatial branch never reads these).
DBMEM_VECTORS = args[13]   # PreGEA/tables/spatial/dbmem_vectors.tsv, or "NULL"
DBMEM_SELECTED = args[14]  # PreGEA/tables/varpart/dbmem_selected.tsv, or "NULL"
# Appended 2026-08-22, same "append after outputs" convention as 13-14 above.
RESPONSE_UNIT = if (length(args) >= 15) args[15] else 'individual'  # 'individual' | 'site_frequency'
FREQ_MIN_CALLS = if (length(args) >= 16) as.integer(args[16]) else 2L
##############

if (!RESPONSE_UNIT %in% c('individual', 'site_frequency')) {
  stop(sprintf("ERROR: RESPONSE_UNIT must be 'individual' or 'site_frequency'; got '%s'",
               RESPONSE_UNIT))
}

set.seed(42)
message(paste0('INFO: Building ', MODEL_TYPE, ' Gradient Forest model'))

# Load LFMM genotype matrix
lfmm_dt <- fread(LFMM)
message(paste0('INFO: LFMM matrix: ', nrow(lfmm_dt), ' samples x ', ncol(lfmm_dt), ' SNPs'))

# Load SNP IDs and removed SNPs
sigsnps <- fread(SIGSNPS, header = TRUE)$SNPID
vcfsnp <- fread(VCFSNP, header = FALSE) %>%
  dplyr::select(V1, V2) %>%
  setNames(c('chr', 'pos')) %>%
  dplyr::mutate(chrpos = paste0(chr, ':', pos)) %>%
  .$chrpos

# Column i of LFMM is entry i of vcfsnp; the masks below index columns by that position.
if (ncol(lfmm_dt) != length(vcfsnp)) {
  stop(sprintf('gradient_forest_model.R: %s has %d SNP columns but %s has %d rows -- the SNP mask would select the wrong columns',
               LFMM, ncol(lfmm_dt), VCFSNP, length(vcfsnp)))
}
n_absent <- sum(!sigsnps %in% vcfsnp)
if (n_absent > 0) {
  message(sprintf(paste0('WARNING: %d of %d SNP-set entries are not in this matrix (%s), e.g. dropped by ',
                         'the sNMF.imputed_maf filter after the set was curated; they are skipped'),
                  n_absent, length(sigsnps), VCFSNP))
}

removed_dt <- fread(REMOVED, header = FALSE)
if (!is.null(removed_dt) && nrow(removed_dt) > 0) {
  removed <- removed_dt %>%
    dplyr::select(V1, V2) %>%
    setNames(c('chr', 'pos')) %>%
    dplyr::mutate(chrpos = paste0(chr, ':', pos)) %>%
    .$chrpos
  mask_adaptive <- (!vcfsnp %in% removed) & (vcfsnp %in% sigsnps)
} else {
  mask_adaptive <- vcfsnp %in% sigsnps
}

n_adaptive <- sum(mask_adaptive)
message(paste0('INFO: Adaptive SNPs: ', n_adaptive))

# Select SNPs based on model type
if (MODEL_TYPE == 'adaptive') {
  snp_subset <- lfmm_dt[, ..mask_adaptive]
  message(paste0('INFO: Using ', ncol(snp_subset), ' adaptive SNPs'))
} else if (MODEL_TYPE == 'random') {
  # [CHANGED 2026-08-10] Size-matched to the adaptive set. Was
  # min(max(n_adaptive, 300), ncol(lfmm_dt)) -- a 300-SNP floor, so a 185-SNP curated set was
  # "controlled" by a 300-SNP random model, 62% larger than the thing it controls for. The
  # neutral model only means anything as a like-for-like comparison, and nothing recorded the
  # size difference downstream. See docs/pipeline_improvement_requests.md request M.
  # Drawn OUTSIDE the SNP set: a neutral control that shares SNPs with the adaptive model
  # controls for nothing (5ae1e3; the SIMDATA top100 random model shared 189 of its 300 SNPs).
  random_pool <- names(lfmm_dt)[!vcfsnp %in% sigsnps]
  if (length(random_pool) == 0) {
    stop(sprintf(paste0('gradient_forest_model.R: every one of the %d SNPs in %s is in the SNP set, ',
                        'so no SNP is left to draw a random model from'), ncol(lfmm_dt), LFMM))
  }
  n_random <- min(n_adaptive, length(random_pool))
  if (n_random < n_adaptive) {
    message(sprintf(paste0('WARNING: only %d SNPs lie outside the SNP set, so the random model has %d ',
                           'SNPs, not the adaptive model\'s %d'),
                    length(random_pool), n_random, n_adaptive))
  }
  if (n_random < 50) {
    message(paste0('WARNING: random model has only ', n_random, ' SNPs (matched to the adaptive ',
                   'set). Gradient Forest turnover functions are unstable at this size; the ',
                   'previous 300-SNP floor existed to avoid this, and was removed because it ',
                   'broke the size match. Treat this neutral model as indicative only.'))
  }
  # [CHANGED 2026-08-10] Seed derived from the run label. Previously the global set.seed(42) at
  # the top of this script was the only seed, and the sampling pool is the full matrix regardless
  # of {run_label} -- so EVERY random_model.qs in a project was the identical draw. Verified on
  # Trifolium86FinalPC3: the three run_labels' response column sets were identical(), 300/300
  # overlap. The pipeline reported three neutral models and had one. The spatial tag is stripped
  # so that {label}_nospatial and {label}_spatial share a draw, keeping the spatial-correction
  # comparison like-for-like.
  run_label <- sub('_(no)?spatial$', '', basename(dirname(OUTPUT)))
  set.seed(42L + sum(utf8ToInt(run_label)))
  random_cols <- sample(random_pool, n_random)
  snp_subset <- lfmm_dt[, ..random_cols]
  message(paste0('INFO: Using ', ncol(snp_subset), ' random SNPs for the ', n_adaptive,
                 '-SNP adaptive set, drawn from the ', length(random_pool),
                 ' SNPs outside it (run_label "', run_label, '", seed ',
                 42L + sum(utf8ToInt(run_label)), ')'))
} else {
  stop(paste0('ERROR: Unknown MODEL_TYPE: ', MODEL_TYPE))
}

# Load samples (also the sample-ID key for the dbMEM join inside gf_fit_snps())
samples <- fread(SAMPLES,
                 colClasses = c("site" = "character",
                                'sample' = 'character',
                                'latitude' = 'numeric',
                                'longitude' = 'numeric'))
# The LFMM rows are the climate-valid samples in VCF order, which is `samples`' order; every
# block below is bound to them by row position.
if (nrow(lfmm_dt) != nrow(samples)) {
  stop(sprintf('gradient_forest_model.R: %s has %d rows but %s lists %d samples -- the genotypes would be bound to the wrong samples',
               LFMM, nrow(lfmm_dt), SAMPLES, nrow(samples)))
}

# Load climate predictors in `samples` order, matched on the sample id rather than trusting
# the climate table's own row order (ec0d05), as the dbMEM join is.
env_site <- fread(CLIM_PRESENT_SITE, colClasses = c(sample = "character"))
if (!"sample" %in% names(env_site)) {
  stop(sprintf('gradient_forest_model.R: %s has no `sample` column, so its rows cannot be matched to the samples',
               CLIM_PRESENT_SITE))
}
env_row <- match(samples$sample, env_site$sample)
if (anyNA(env_row)) {
  stop(sprintf('gradient_forest_model.R: %d sample(s) of %s have no row in %s (e.g. %s)',
               sum(is.na(env_row)), SAMPLES, CLIM_PRESENT_SITE,
               paste(head(samples$sample[is.na(env_row)], 3), collapse = ', ')))
}
env.bio <- env_site[env_row] %>% dplyr::select(!!PREDICTORS_SELECTED)

# Spatial covariates: the climate module's forward-selected dbMEM vectors (see gf_fit_snps()).
dbmem_dt <- NULL
sel_dt   <- NULL
if (SPATIAL_CORRECTION == 'with') {
  dbmem_dt <- fread(DBMEM_VECTORS, colClasses = c(sample = "character"))
  sel_dt   <- fread(DBMEM_SELECTED)
}

# Run Gradient Forest: the 9-code guard, the site-frequency aggregation, the dbMEM block and
# gradientForest() itself live in scripts/R/lib/offset_engines.R, shared with the random-SNP
# null, which fits the same model on each random draw.
gf <- gf_fit_snps(snp_subset, env.bio, samples, NTREE, COR_THRESHOLD,
                  response_unit = RESPONSE_UNIT, freq_min_calls = FREQ_MIN_CALLS,
                  dbmem_dt = dbmem_dt, dbmem_sel_dt = sel_dt)
if (gf_is_sentinel(gf)) {
  if (gf$status == 'insufficient') {
    # Do NOT stop(). This model exists only to feed the imputation-sensitivity check, and a
    # diagnostic must never take mode=maladaptation down with it. Write a sentinel the
    # checker recognises, and let every real offset product finish.
    message('WARNING: Gradient Forest site-frequency model: ', gf$reason)
    qsave(gf, OUTPUT)
    message('INFO: wrote insufficient-data sentinel to: ', OUTPUT)
    quit(save = 'no', status = 0)
  }
  if (MODEL_TYPE == 'random' && gf$status == 'empty_forest') {
    # The neutral control explaining nothing is the EXPECTED outcome of the control, not a
    # failure of the run: no random SNP had a positive R^2 against these predictors. Write
    # the same sentinel the frequency model uses so the plots can say so and the mode goes on.
    msg <- sprintf('no random SNP had a positive R^2 against %d predictors — the neutral model is empty (this is the null behaving as a null)',
                   gf$n_predictors)
    message('WARNING: Gradient Forest random model: ', msg)
    qsave(list(status = 'empty_forest', reason = msg,
               n_snps = gf$n_snps, n_sites = gf$n_sites), OUTPUT)
    message('INFO: wrote empty-forest sentinel to: ', OUTPUT)
    quit(save = 'no', status = 0)
  }
  stop(gf$error_message)
}

# Save model
qsave(gf, OUTPUT)
message(paste0('INFO: Saved ', MODEL_TYPE, ' GF model to: ', OUTPUT))
