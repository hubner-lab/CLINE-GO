#!/usr/bin/env Rscript
# The random-SNP null of a genetic offset (Maladaptation.random_sets) for one offset method x SNP
# set x spatial tag, every future scenario in one job: the candidate set's local offset against N
# random sets of its size (rule random_snp_draws, scripts/R/lib/random_snp_sets.R), each run
# through the same method:
#   gradient_forest   a forest refitted on the draw's SNPs with the draw's seed; the candidate
#                     is its own saved model (adaptive_model.qs);
#   geometric_offset  the draw's rows of the set-independent LFMM2 effects (geometric_lfmm_effects);
#   rda_offset(_corrected)  the offset RDA refitted on the draw's SNPs with the candidate's axis
#                     count (rda_axes_used of its diagnostics), capped at the draw's rank, without
#                     a permutation test per draw.
# The candidate's local offset is rebuilt first, and the job STOPS unless it equals the stored
# genetic_offset_site.tsv (as offset_forward_reverse.R does). Per scenario the sites are compared
# by their mean offset (scripts/R/lib/offset_null.R): Kendall tau-b of each draw with the
# candidate and with the mean rank of the other draws (leave-one-out), the candidate's tau-b with
# the mean rank of all draws, and the empirical p = (1 + #(leave-one-out <= candidate)) / (1 + N):
# small when the candidate orders the sites less like random SNPs than random SNPs order them like
# each other.
#
# A draw the method cannot use keeps its row and a status instead of stopping the job:
#   empty_forest         no SNP of the draw had a positive R^2 (Gradient Forest);
#   too_few_snps         fewer than 3 of its SNPs vary among the samples (RDA);
#   no_constrained_axis  its RDA has no constrained axis;
#   no_offset            no offset at a site where the candidate has one;
#   constant_offset      every site has the same offset (no order to compare).
# Only `ok` draws enter the statistics; the summary counts them.
#
# Arg order (30 positional; NULL where a method takes nothing):
#  1 METHOD          gradient_forest | geometric_offset | rda_offset | rda_offset_corrected
#  2 MODEL           GF: adaptive_model.qs; GO: lfmm2_effects.qs; RDA: NULL
#  3 LFMM_IMP        GF, RDA: lfmm_imp_full_climate; GO: NULL
#  4 VCFSNP          vcfsnp_imp_full: the imputed matrix's column labels
#  5 REMOVED         removed_full
#  6 SIGSNPS         the candidate set's selected_snps.tsv
#  7 RDA_DIAG        RDA: rda_offset_diagnostics.tsv; else NULL
#  8 CONDITION_PCS   RDA: integer; else 0
#  9 PCA             RDA with CONDITION_PCS > 0: the PCA projections; else NULL
# 10 SAMPLES_ORDER   idem: samples_order.list
# 11 CLIMATE_VALID   idem: climate_valid_samples.list
# 12 PREDICTORS      comma-separated offset predictors
# 13 EXTRAP          GF: TRUE/FALSE (predict.gradientForest extrap=); else NULL
# 14 NTREE           GF: trees per forest; else NULL
# 15 COR_THRESHOLD   GF: gradientForest corr.threshold; else NULL
# 16 DBMEM           GF spatial: dbmem_vectors.tsv; else NULL
# 17 DBMEM_SELECTED  GF spatial: dbmem_selected.tsv; else NULL
# 18 PRESENT_SITE    climate_present_site.tsv
# 19 FUTURE_SITE     GO, RDA: future site tables, comma-separated, one per scenario; GF: NULL
# 20 PRESENT_ALL     GF: climate_present_all.tsv; else NULL
# 21 FUTURE_ALL      GF: future all-cell tables, comma-separated, one per scenario; else NULL
# 22 PRESENT_RASTER  GF: the present raster (its cells place the samples); else NULL
# 23 SAMPLES         metadata_climate_valid.tsv
# 24 LOCAL_SITE      the stored genetic_offset_site.tsv, comma-separated, one per scenario
# 25 DRAWS           draws.tsv of random_snp_draws (draw, seed, column, SNPID)
# 26 THREADS         draws fitted in parallel (forked, parallel::mclapply)
# 27 SCENARIOS       comma-separated scenario names
# 28 OUT_SITES       genetic_offset_null_sites.tsv per scenario: draw, site, offset (draw 0 =
#                    the candidate; usable draws only)
# 29 OUT_DRAWS       genetic_offset_null.tsv per scenario: draw, seed, n_snps, status, tau_b,
#                    tau_b_p, tau_b_loo
# 30 OUT_SUMMARY     genetic_offset_null_summary.tsv per scenario, one row: n_draws, n_usable,
#                    n_snps, n_sites, tau_b_consensus, loo_p, tau_b_loo_median, tau_b_median

suppressPackageStartupMessages({
    library(data.table)
    library(dplyr)
    library(qs)
    library(stringr)
    library(parallel)
})
source("/pipeline/scripts/R/lib/climate_cells.R")      # pair_climate_cells()
source("/pipeline/scripts/R/lib/offset_engines.R")     # fits, positions, local offsets per method
source("/pipeline/scripts/R/lib/offset_null.R")        # offset_site_means(), null_rank_agreement()
source("/pipeline/scripts/R/lib/random_snp_sets.R")    # snp_ids_as_text(): the draws' labels

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 30) {
    stop("offset_random_null.R: expected 30 arguments, got ", length(args))
}
split_list <- function(x) x %>% str_split(',') %>% unlist
METHOD          <- args[1]
MODEL           <- args[2]
LFMM_IMP        <- args[3]
VCFSNP          <- args[4]
REMOVED         <- args[5]
SIGSNPS         <- args[6]
RDA_DIAG        <- args[7]
CONDITION_PCS   <- as.integer(args[8])
PCA             <- args[9]
SAMPLES_ORDER   <- args[10]
CLIMATE_VALID   <- args[11]
PREDICTORS      <- split_list(args[12])
EXTRAP          <- toupper(args[13]) == 'TRUE'
NTREE           <- suppressWarnings(as.numeric(args[14]))
COR_THRESHOLD   <- suppressWarnings(as.numeric(args[15]))
DBMEM           <- args[16]
DBMEM_SELECTED  <- args[17]
PRESENT_SITE    <- args[18]
FUTURE_SITE     <- split_list(args[19])
PRESENT_ALL     <- args[20]
FUTURE_ALL      <- split_list(args[21])
PRESENT_RASTER  <- args[22]
SAMPLES         <- args[23]
LOCAL_SITE      <- split_list(args[24])
DRAWS           <- args[25]
THREADS         <- as.integer(args[26])
SCENARIOS       <- split_list(args[27])
OUT_SITES       <- split_list(args[28])
OUT_DRAWS       <- split_list(args[29])
OUT_SUMMARY     <- split_list(args[30])

N_SCEN <- length(SCENARIOS)
if (!METHOD %in% c('gradient_forest', 'geometric_offset', 'rda_offset', 'rda_offset_corrected')) {
    stop("offset_random_null.R: unknown METHOD '", METHOD, "'")
}
IS_GF  <- METHOD == 'gradient_forest'
IS_RDA <- METHOD %in% c('rda_offset', 'rda_offset_corrected')
stopifnot(length(LOCAL_SITE) == N_SCEN, length(OUT_SITES) == N_SCEN,
          length(OUT_DRAWS) == N_SCEN, length(OUT_SUMMARY) == N_SCEN)
if (IS_GF) stopifnot(length(FUTURE_ALL) == N_SCEN) else stopifnot(length(FUTURE_SITE) == N_SCEN)
if (is.na(THREADS) || THREADS < 1) stop("THREADS must be a positive integer: ", args[26])

# ── shared inputs ────────────────────────────────────────────────────────────────────────
samples <- fread(SAMPLES, colClasses = c(site = 'character', sample = 'character',
                                         latitude = 'numeric', longitude = 'numeric'))
draws <- fread(DRAWS, colClasses = c(SNPID = 'character'))
if (!all(c('draw', 'seed', 'column', 'SNPID') %in% names(draws))) {
    stop('FATAL: ', DRAWS, ' needs columns draw, seed, column, SNPID')
}
draw_ids <- sort(unique(draws$draw))
N <- length(draw_ids)

# The draws are matrix columns; their SNPIDs (chromosome read as text) must still label them.
snp_ids_text <- snp_ids_as_text(VCFSNP)
if (max(draws$column) > length(snp_ids_text) || any(snp_ids_text[draws$column] != draws$SNPID)) {
    stop('FATAL: ', DRAWS, ' was drawn from another matrix than ', VCFSNP, ': rerun random_snp_draws')
}
# The candidate's columns, read as the method's own offset script reads them.
snp_ids <- offset_snp_ids(VCFSNP, chr_as_character = IS_RDA)
cand <- offset_set_columns(snp_ids, offset_removed_ids(REMOVED),
                           fread(SIGSNPS, colClasses = c(SNPID = 'character'))$SNPID)
if (!length(cand)) stop('FATAL: no SNP of ', SIGSNPS, ' is in the matrix')
sizes <- draws[, .N, by = draw]$N
if (any(sizes != length(cand))) {
    stop(sprintf('FATAL: the draws hold %s SNPs, the set %d usable ones: rerun random_snp_draws',
                 paste(unique(sizes), collapse = '/'), length(cand)))
}
message(sprintf('INFO: random-SNP null, %s, %d draw(s) of %d SNPs (seeds %d-%d), %d scenario(s), %d thread(s)',
                METHOD, N, length(cand), min(draws$seed), max(draws$seed), N_SCEN, THREADS))

# Only the matrix columns of the candidate and of the draws are read.
read_columns <- function(path, columns) {
    n_cols <- ncol(fread(path, header = FALSE, nrows = 1))
    if (n_cols != length(snp_ids)) {
        stop('FATAL: ', path, ' has ', n_cols, ' SNP columns but ', VCFSNP, ' labels ', length(snp_ids))
    }
    fread(path, header = FALSE, select = columns)   # columns keep their names, V<column>
}

# ── methods: the candidate's local offset, and a function fitting one draw ──────────────
# Each returns rows (site, sample per local offset), cand_local (one vector per scenario), and
# fit_draw(columns, seed) -> list(status, local = one vector per scenario).

null_gf <- function() {
    gf0 <- qread(MODEL)
    if (gf_is_sentinel(gf0)) {
        stop('GF model at ', MODEL, ' is not a fitted gradientForest object (', gf0$status, ')')
    }
    rows <- samples[, .(site, sample, longitude, latitude)]
    template <- terra::rast(PRESENT_RASTER)[[1]]
    present_all <- fread(PRESENT_ALL) %>% dplyr::select(ID, !!PREDICTORS)
    cell <- terra::cellFromXY(template, as.matrix(rows[, .(longitude, latitude)]))
    pres_idx <- match(cell, present_all$ID)
    have <- which(!is.na(pres_idx))
    pres_clim <- present_all[pres_idx[have], -1]
    # a sample's future climate is its cell's; only a PAIRED cell has a local offset (as in
    # gradient_forest_offset.R, which leaves every other cell NA)
    scen <- lapply(FUTURE_ALL, function(f) {
        fa <- fread(f) %>% dplyr::select(ID, !!PREDICTORS)
        cells <- pair_climate_cells(present_all, fa, PREDICTORS)
        k <- match(cell, present_all$ID[cells$pres])
        hk <- which(!is.na(k))
        list(k = k, hk = hk, fut_clim = fa[cells$fut[k[hk]], -1])
    })
    rm(present_all)
    blank <- function() as.data.frame(matrix(NA_real_, nrow(rows), length(PREDICTORS),
                                             dimnames = list(NULL, PREDICTORS)))
    local_of <- function(gf) {
        P <- blank()
        if (length(have)) P[have, ] <- gf_positions(gf, pres_clim, EXTRAP)
        lapply(scen, function(s) {
            Fr <- blank()
            if (length(s$hk)) Fr[s$hk, ] <- gf_positions(gf, s$fut_clim, EXTRAP)
            Pr <- P; Pr[is.na(s$k), ] <- NA_real_
            local <- gf_offset_rows(Pr, Fr)
            local[rowSums(!is.na(Pr)) == 0 | rowSums(!is.na(Fr)) == 0] <- NA_real_
            local
        })
    }

    # the fits: gradient_forest_model.R's inputs, one forest per draw
    lfmm_dt <- read_columns(LFMM_IMP, sort(unique(draws$column)))
    if (nrow(lfmm_dt) != nrow(samples)) {
        stop('FATAL: ', LFMM_IMP, ' has ', nrow(lfmm_dt), ' rows, ', SAMPLES, ' lists ', nrow(samples))
    }
    env_site <- fread(PRESENT_SITE, colClasses = c(sample = 'character'))
    env_row <- match(samples$sample, env_site$sample)
    if (anyNA(env_row)) stop('FATAL: ', sum(is.na(env_row)), ' sample(s) have no row in ', PRESENT_SITE)
    env_bio <- env_site[env_row] %>% dplyr::select(!!PREDICTORS)
    dbmem_dt <- if (DBMEM != 'NULL') fread(DBMEM, colClasses = c(sample = 'character')) else NULL
    sel_dt   <- if (DBMEM_SELECTED != 'NULL') fread(DBMEM_SELECTED) else NULL
    fit_draw <- function(columns, seed) {
        set.seed(seed)
        out <- utils::capture.output(gf <- suppressMessages(
            gf_fit_snps(lfmm_dt[, paste0('V', columns), with = FALSE], env_bio, samples, NTREE,
                        COR_THRESHOLD, dbmem_dt = dbmem_dt, dbmem_sel_dt = sel_dt)))
        if (gf_is_sentinel(gf)) return(list(status = gf$status))
        list(status = 'ok', local = local_of(gf))
    }
    list(rows = rows, cand_local = local_of(gf0), fit_draw = fit_draw, tol = 1e-12)
}

null_go <- function() {
    eff <- qread(MODEL)
    if (!identical(eff$predictors, PREDICTORS)) {
        stop('FATAL: ', MODEL, ' was fitted on predictors ', paste(eff$predictors, collapse = ','),
             ', this job uses ', paste(PREDICTORS, collapse = ','))
    }
    if (!identical(snp_ids, eff$snp_ids)) stop('FATAL: ', VCFSNP, ' is not the SNP order of ', MODEL)
    scale_fn <- go_scale_fn(eff$scaler)
    pres_tab <- offset_read_site_table(PRESENT_SITE)
    if (!identical(pres_tab$sample, eff$env_samples)) {
        stop('FATAL: ', PRESENT_SITE, ' lists other samples than the LFMM2 fit in ', MODEL)
    }
    env_p <- as.matrix(pres_tab[, PREDICTORS, with = FALSE])
    env_f <- lapply(offset_future_site_tables(FUTURE_SITE, pres_tab, PREDICTORS, PRESENT_SITE), as.matrix)
    local_of <- function(columns) {
        lapply(env_f, function(f) go_offset_rows(eff$effects[columns, , drop = FALSE], scale_fn, env_p, f))
    }
    list(rows = offset_site_rows(pres_tab, samples, PRESENT_SITE, SAMPLES),
         cand_local = local_of(cand),
         fit_draw = function(columns, seed) list(status = 'ok', local = local_of(columns)),
         tol = 1e-10)
}

null_rda <- function() {
    K <- rda_axes_used(RDA_DIAG)
    columns_read <- sort(unique(c(cand, draws$column)))
    lfmm_imp <- as.matrix(read_columns(LFMM_IMP, columns_read))
    pres_tab <- offset_read_site_table(PRESENT_SITE)
    if (nrow(pres_tab) != nrow(lfmm_imp)) {
        stop('FATAL: ', PRESENT_SITE, ' and ', LFMM_IMP, ' disagree on the sample count')
    }
    env_p_raw <- pres_tab[, PREDICTORS, with = FALSE]
    futs <- offset_future_site_tables(FUTURE_SITE, pres_tab, PREDICTORS, PRESENT_SITE)
    covariates <- NULL
    if (CONDITION_PCS > 0) {
        source("/pipeline/scripts/R/utils/emmax_core.R")   # load_pca_covariates()
        valid_ids <- fread(CLIMATE_VALID, header = FALSE, colClasses = 'character')$V2
        covariates <- load_pca_covariates(PCA, CONDITION_PCS, SAMPLES_ORDER, valid_ids)
    }
    # rda_offset.R's construction: variable SNPs only, the RDA on them, K axes at most its rank
    local_of <- function(columns, candidate = FALSE) {
        Y <- lfmm_imp[, match(columns, columns_read), drop = FALSE]
        sds <- apply(Y, 2, sd, na.rm = TRUE)
        Y <- Y[, !(sds == 0 | is.na(sds)), drop = FALSE]
        if (ncol(Y) < 3) {
            if (candidate) stop('FATAL: fewer than 3 variable SNPs of ', SIGSNPS, ' -- rda_offset could not have run')
            return(list(status = 'too_few_snps'))
        }
        fit <- if (candidate) rda_offset_fit(Y, env_p_raw, PREDICTORS, covariates) else
            suppressMessages(rda_offset_fit(Y, env_p_raw, PREDICTORS, covariates))
        rank <- fit$model$CCA$rank
        if (candidate && K > rank) stop('FATAL: ', RDA_DIAG, ' used ', K, ' axes, the refit has ', rank)
        k_use <- min(K, rank)
        if (k_use < 1) return(list(status = 'no_constrained_axis'))
        space <- rda_offset_space(fit$model, k_use)
        proj <- function(env) rda_project(space, env, fit$center, fit$scale)
        sp <- proj(env_p_raw)
        list(status = 'ok', local = lapply(futs, function(f) rda_offset_rows(sp, proj(f), space$w)))
    }
    message(sprintf('INFO: RDA offset with K=%d axes (from %s), capped at each draw\'s rank',
                    K, basename(RDA_DIAG)))
    list(rows = offset_site_rows(pres_tab, samples, PRESENT_SITE, SAMPLES),
         cand_local = local_of(cand, candidate = TRUE)$local,
         fit_draw = function(columns, seed) local_of(columns),
         tol = 1e-10)
}

ctx <- switch(METHOD,
              gradient_forest      = null_gf(),
              geometric_offset     = null_go(),
              rda_offset           = null_rda(),
              rda_offset_corrected = null_rda())
rows <- ctx$rows

# Self-check: the candidate rebuilt here is the stored local offset, sample by sample.
for (i in seq_len(N_SCEN)) offset_check_local(ctx$cand_local[[i]], rows$sample, LOCAL_SITE[i], ctx$tol)

# ── the draws ────────────────────────────────────────────────────────────────────────────
run_draw <- function(d) {
    dd <- draws[draw == d]
    res <- ctx$fit_draw(dd$column, dd$seed[1])
    c(res, list(draw = d, seed = dd$seed[1], n_snps = nrow(dd)))
}
results <- parallel::mclapply(draw_ids, run_draw, mc.cores = THREADS, mc.preschedule = FALSE)
failed <- vapply(results, function(r) inherits(r, 'try-error') || is.null(r), logical(1))
if (any(failed)) {
    stop('FATAL: draw(s) ', paste(draw_ids[failed], collapse = ', '), ' failed: ',
         as.character(results[[which(failed)[1]]]))
}
fit_status <- vapply(results, `[[`, character(1), 'status')
message(sprintf('INFO: %d of %d draw(s) fitted (%s)', sum(fit_status == 'ok'), N,
                paste(names(table(fit_status)), table(fit_status), sep = ' ', collapse = ', ')))

# ── per scenario: site means, rank agreement, tables ─────────────────────────────────────
for (i in seq_len(N_SCEN)) {
    stored <- fread(LOCAL_SITE[i], colClasses = c(site = 'character', sample = 'character'))
    cand_sites <- offset_site_means(stored$site, stored$genetic_offset)
    sites <- names(cand_sites)[is.finite(cand_sites)]
    status <- fit_status
    means <- vector('list', N)
    for (j in seq_len(N)) {
        if (status[j] != 'ok') next
        m <- offset_site_means(rows$site, results[[j]]$local[[i]])[sites]
        if (anyNA(m)) { status[j] <- 'no_offset'; next }
        if (length(unique(m)) < 2) { status[j] <- 'constant_offset'; next }
        means[[j]] <- m
    }
    usable <- which(status == 'ok')
    M <- matrix(as.numeric(unlist(means[usable])), nrow = length(sites), ncol = length(usable),
                dimnames = list(sites, NULL))
    st <- null_rank_agreement(M, cand_sites[sites])

    per_draw <- data.table(draw = draw_ids, seed = vapply(results, `[[`, integer(1), 'seed'),
                           n_snps = vapply(results, `[[`, integer(1), 'n_snps'), status = status,
                           tau_b = NA_real_, tau_b_p = NA_real_, tau_b_loo = NA_real_)
    if (length(usable)) {
        per_draw[usable, `:=`(tau_b = st$tau_b, tau_b_p = st$tau_b_p, tau_b_loo = st$tau_b_loo)]
    }
    site_tab <- rbindlist(c(
        list(data.table(draw = 0L, site = sites, offset = unname(cand_sites[sites]))),
        lapply(usable, function(j) data.table(draw = draw_ids[j], site = sites, offset = unname(means[[j]])))))
    med <- function(x) if (length(x) && any(!is.na(x))) stats::median(x, na.rm = TRUE) else NA_real_
    summary_tab <- data.table(n_draws = N, n_usable = length(usable), n_snps = length(cand),
                              n_sites = length(sites), tau_b_consensus = st$consensus,
                              loo_p = st$loo_p, tau_b_loo_median = med(st$tau_b_loo),
                              tau_b_median = med(st$tau_b))

    dir.create(dirname(OUT_SITES[i]), recursive = TRUE, showWarnings = FALSE)
    fwrite(site_tab, OUT_SITES[i], sep = '\t')
    fwrite(per_draw, OUT_DRAWS[i], sep = '\t')
    fwrite(summary_tab, OUT_SUMMARY[i], sep = '\t')
    message(sprintf(paste0('INFO: [%d/%d] %s: %d of %d draw(s) usable over %d sites; candidate vs ',
                           'random consensus tau-b %.3f, leave-one-out p %.3f; draws vs candidate ',
                           'median tau-b %.3f'),
                    i, N_SCEN, SCENARIOS[i], length(usable), N, length(sites), st$consensus,
                    st$loo_p, summary_tab$tau_b_median))
    if (length(usable) < N) {
        message('WARNING: ', N - length(usable), ' draw(s) not usable in ', SCENARIOS[i], ': ',
                paste(sprintf('%d (%s)', draw_ids[status != 'ok'], status[status != 'ok']),
                      collapse = ', '))
    }
}
message('INFO: random-SNP null complete')
