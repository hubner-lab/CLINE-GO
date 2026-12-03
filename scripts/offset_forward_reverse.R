#!/usr/bin/env Rscript
# Forward and reverse genetic offset (Gougherty, Keller & Fitzpatrick 2021) for one offset
# method x SNP set x spatial tag, every future scenario in one job.
#
#   forward  per sample (its present position): the minimum offset to every future cell of
#            the map; the target cell, its distance (geosphere::distGeo) and initial bearing,
#            the number of tied cells, whether the target lies on the map's outer edge, and
#            optionally the minimum within each migration radius.
#   reverse  per sample (its future position): the minimum offset to the present positions of
#            the sampled accessions (the donors), and which donor reaches it; plus a raster of
#            the same minimum for EVERY future cell (novel climates: no sampled genotype ready).
#
# Each method's positions are rebuilt exactly as its local offset is computed
# (scripts/R/lib/offset_engines.R), and the job first recomputes the local offset of every
# sample and STOPS unless it matches the stored genetic_offset_site.tsv:
#   gradient_forest   predict() of the saved adaptive model at each sample's raster cell
#                     (gradient_forest_offset.R extracts its site values from the raster);
#   geometric_offset  the set's rows of the LFMM2 effects (geometric_lfmm_effects.R), on the
#                     per-sample climate site tables (as genetic.gap() is called);
#   rda_offset(_corrected)  the offset RDA refitted on the set, with the axis count the
#                     offset job selected (rda_axes_used in its diagnostics), on the site tables.
# Searches run in each method's Euclidean position space (scripts/R/lib/offset_directions.R);
# the value reported for a chosen pair is the method's own local formula.
#
# Arg order (26 positional; NULL where a method takes nothing):
#  1 METHOD          gradient_forest | geometric_offset | rda_offset | rda_offset_corrected
#  2 MODEL           GF: adaptive_model.qs; GO: lfmm2_effects.qs; RDA: NULL
#  3 LFMM_IMP        RDA: lfmm_imp_full_climate; else NULL
#  4 VCFSNP          GO/RDA: vcfsnp_imp_full; GF: NULL
#  5 REMOVED         GO/RDA: removed_full; GF: NULL
#  6 SIGSNPS         GO/RDA: the set's selected_snps.tsv; GF: NULL
#  7 RDA_DIAG        RDA: rda_offset_diagnostics.tsv; else NULL
#  8 CONDITION_PCS   RDA: integer; else 0
#  9 PCA             RDA: PCA projections (read when CONDITION_PCS > 0); else NULL
# 10 SAMPLES_ORDER   RDA: samples_order.list; else NULL
# 11 CLIMATE_VALID   RDA: climate_valid_samples.list; else NULL
# 12 PREDICTORS      comma-separated offset predictors
# 13 EXTRAP          GF: TRUE/FALSE (predict.gradientForest extrap=); else NULL
# 14 PRESENT_SITE    climate_present_site.tsv
# 15 FUTURE_SITE     climate future site tables, comma-separated, one per scenario
# 16 PRESENT_ALL     climate_present_all.tsv
# 17 FUTURE_ALL      climate future all-cell tables, comma-separated, one per scenario
# 18 PRESENT_RASTER  the present raster (grid template)
# 19 SAMPLES         metadata_climate_valid.tsv
# 20 LOCAL_SITE      the stored genetic_offset_site.tsv, comma-separated, one per scenario
# 21 MAX_DISTANCE_KM comma-separated migration radii (km), or NULL
# 22 SCENARIOS       comma-separated scenario names
# 23 OUT_FORWARD     genetic_offset_forward.tsv, one per scenario
# 24 OUT_REVERSE     genetic_offset_reverse.tsv, one per scenario
# 25 OUT_REVERSE_MAP genetic_offset_reverse_map.tsv (headerless raster grid), one per scenario
# 26 OUT_REVERSE_RASTER reverse_offset_raster.tif, one per scenario

suppressPackageStartupMessages({
    library(data.table)
    library(dplyr)
    library(qs)
    library(stringr)
    library(terra)
})
source("/pipeline/scripts/R/lib/climate_cells.R")      # pair_climate_cells()
source("/pipeline/scripts/R/lib/offset_engines.R")     # positions and local offsets per method
source("/pipeline/scripts/R/lib/offset_directions.R")  # forward_offsets(), reverse_offsets()

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 26) {
    stop("offset_forward_reverse.R: expected 26 arguments, got ", length(args))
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
PRESENT_SITE    <- args[14]
FUTURE_SITE     <- split_list(args[15])
PRESENT_ALL     <- args[16]
FUTURE_ALL      <- split_list(args[17])
PRESENT_RASTER  <- args[18]
SAMPLES         <- args[19]
LOCAL_SITE      <- split_list(args[20])
MAX_KM          <- if (args[21] %in% c('', 'NULL')) numeric(0) else as.numeric(split_list(args[21]))
SCENARIOS       <- split_list(args[22])
OUT_FORWARD     <- split_list(args[23])
OUT_REVERSE     <- split_list(args[24])
OUT_REVERSE_MAP <- split_list(args[25])
OUT_REVERSE_RAS <- split_list(args[26])

N_SCEN <- length(SCENARIOS)
stopifnot(length(FUTURE_SITE) == N_SCEN, length(FUTURE_ALL) == N_SCEN, length(LOCAL_SITE) == N_SCEN,
          length(OUT_FORWARD) == N_SCEN, length(OUT_REVERSE) == N_SCEN,
          length(OUT_REVERSE_MAP) == N_SCEN, length(OUT_REVERSE_RAS) == N_SCEN)
if (!METHOD %in% c('gradient_forest', 'geometric_offset', 'rda_offset', 'rda_offset_corrected')) {
    stop("offset_forward_reverse.R: unknown METHOD '", METHOD, "'")
}
if (anyNA(MAX_KM) || any(MAX_KM <= 0)) stop("migration radii must be positive numbers: ", args[21])
message(sprintf('INFO: forward/reverse offset, %s, %d scenario(s), radii: %s', METHOD, N_SCEN,
                if (length(MAX_KM)) paste(MAX_KM, collapse = ', ') else 'none'))

set.seed(42)   # nothing below draws; fixed for any future random use

# ── shared inputs ────────────────────────────────────────────────────────────────────────
samples <- fread(SAMPLES, colClasses = c(site = 'character', sample = 'character',
                                         latitude = 'numeric', longitude = 'numeric'))
template <- rast(PRESENT_RASTER)[[1]]
present_all <- fread(PRESENT_ALL) %>% dplyr::select(ID, !!PREDICTORS)
future_all  <- lapply(FUTURE_ALL, function(f) fread(f) %>% dplyr::select(ID, !!PREDICTORS))

read_site_table <- function(path) {
    tab <- fread(path, colClasses = c('sample' = 'character'))
    if (!'sample' %in% names(tab)) stop('FATAL: ', path, ' has no `sample` column. Re-run mode=structure.')
    tab
}

# ── method adapters: positions, exact pair values, local offsets ────────────────────────
# Each returns rows (site, sample, longitude, latitude in its own row order), the present
# positions P of the rows, and per scenario: future positions F of the rows, the paired search
# cells, their future positions, and the exact value functions.
adapt_gf <- function() {
    gf <- qread(MODEL)
    if (gf_is_sentinel(gf)) stop('GF model at ', MODEL, ' is not a fitted gradientForest object (',
                                 gf$status, ')')
    rows <- samples[, .(site, sample, longitude, latitude)]
    cell <- terra::cellFromXY(template, as.matrix(rows[, .(longitude, latitude)]))
    pres_idx <- match(cell, present_all$ID)
    P <- as.data.frame(matrix(NA_real_, nrow(rows), length(PREDICTORS),
                              dimnames = list(NULL, PREDICTORS)))
    have <- which(!is.na(pres_idx))
    if (length(have)) P[have, ] <- gf_positions(gf, present_all[pres_idx[have], -1], EXTRAP)
    scen <- lapply(seq_len(N_SCEN), function(i) {
        fa <- future_all[[i]]
        cells <- pair_climate_cells(present_all, fa, PREDICTORS)
        Fc <- gf_positions(gf, fa[cells$fut, -1], EXTRAP)
        cell_id <- present_all$ID[cells$pres]
        # a sample's future position is its cell's, and only a PAIRED cell has a local offset
        # (gradient_forest_offset.R leaves every other cell NA in the raster it extracts from)
        k <- match(cell, cell_id)
        Fr <- as.data.frame(matrix(NA_real_, nrow(rows), length(PREDICTORS),
                                   dimnames = list(NULL, PREDICTORS)))
        hk <- which(!is.na(k)); if (length(hk)) Fr[hk, ] <- Fc[k[hk], ]
        Pr <- P; Pr[is.na(k), ] <- NA_real_
        # rowSums(na.rm = TRUE) would give an all-NA row an offset of 0: such a sample has none
        local <- gf_offset_rows(Pr, Fr)
        local[rowSums(!is.na(Pr)) == 0 | rowSums(!is.na(Fr)) == 0] <- NA_real_
        list(F_rows = Fr, P_rows = Pr, cell_id = cell_id, F_cells = Fc,
             local = local,
             fwd_value = function(r, c) gf_offset_rows(Pr, Fc, r, c),
             rev_value = function(r, d) gf_offset_rows(Pr, Fr, d, r),
             P_search = as.matrix(Pr), F_rows_search = as.matrix(Fr), F_cells_search = as.matrix(Fc))
    })
    list(rows = rows, scen = scen, power = 1, na_rm = TRUE, tol = 1e-12)
}

site_rows_from <- function(site_tab) {
    rows <- merge(data.table(sample = site_tab$sample, .ord = seq_len(nrow(site_tab))),
                  samples[, .(site, sample, longitude, latitude)], by = 'sample', all.x = TRUE)
    rows <- rows[order(.ord)][, .ord := NULL]
    if (anyNA(rows$site)) {
        stop('FATAL: ', sum(is.na(rows$site)), ' sample(s) of ', PRESENT_SITE, ' have no row in ', SAMPLES)
    }
    setcolorder(rows, c('site', 'sample', 'longitude', 'latitude'))
    rows
}

future_site_tables <- function(pres_tab) {
    lapply(FUTURE_SITE, function(f) {
        fut <- read_site_table(f)
        if (!identical(fut$sample, pres_tab$sample)) {
            stop('FATAL: ', PRESENT_SITE, ' and ', f, ' do not list the same samples in the same order.')
        }
        fut %>% dplyr::select(!!PREDICTORS)
    })
}

adapt_go <- function() {
    eff <- qread(MODEL)
    if (!identical(eff$predictors, PREDICTORS)) {
        stop('FATAL: ', MODEL, ' was fitted on predictors ', paste(eff$predictors, collapse = ','),
             ', this job uses ', paste(PREDICTORS, collapse = ','))
    }
    snp_ids <- offset_snp_ids(VCFSNP, chr_as_character = FALSE)   # as geometric_offset.R
    if (!identical(snp_ids, eff$snp_ids)) stop('FATAL: ', VCFSNP, ' is not the SNP order of ', MODEL)
    cand <- offset_set_columns(snp_ids, offset_removed_ids(REMOVED),
                               fread(SIGSNPS, colClasses = c(SNPID = 'character'))$SNPID)
    if (!length(cand)) stop('FATAL: no SNP of ', SIGSNPS, ' is in the matrix')
    B <- eff$effects[cand, , drop = FALSE]
    scale_fn <- go_scale_fn(eff$scaler)
    space <- go_space(B)
    pres_tab <- read_site_table(PRESENT_SITE)
    if (!identical(pres_tab$sample, eff$env_samples)) {
        stop('FATAL: ', PRESENT_SITE, ' lists other samples than the LFMM2 fit in ', MODEL)
    }
    rows <- site_rows_from(pres_tab)
    env_p <- as.matrix(pres_tab %>% dplyr::select(!!PREDICTORS))
    futs <- future_site_tables(pres_tab)
    P <- go_positions(space, scale_fn, env_p)
    scen <- lapply(seq_len(N_SCEN), function(i) {
        env_f <- as.matrix(futs[[i]])
        cells <- pair_climate_cells(present_all, future_all[[i]], PREDICTORS)
        env_fc <- as.matrix(future_all[[i]][cells$fut, -1])
        list(cell_id = present_all$ID[cells$pres],
             local = go_offset_rows(B, scale_fn, env_p, env_f),
             fwd_value = function(r, c) go_offset_rows(B, scale_fn, env_p[r, , drop = FALSE], env_fc[c, , drop = FALSE]),
             rev_value = function(r, d) go_offset_rows(B, scale_fn, env_p[d, , drop = FALSE], env_f[r, , drop = FALSE]),
             P_search = P, F_rows_search = go_positions(space, scale_fn, env_f),
             F_cells_search = go_positions(space, scale_fn, env_fc))
    })
    message(sprintf('INFO: geometric offset space: %d candidate loci, eigenvalues %s', nrow(B),
                    paste(signif(space$sqrt_lambda^2, 3), collapse = ', ')))
    list(rows = rows, scen = scen, power = 2, na_rm = FALSE, tol = 1e-10)
}

adapt_rda <- function() {
    source("/pipeline/scripts/R/utils/emmax_core.R")   # load_pca_covariates()
    diag_dt <- fread(RDA_DIAG, colClasses = 'character')
    K <- as.integer(diag_dt[key == 'rda_axes_used', value])
    if (length(K) != 1L || is.na(K)) stop('FATAL: no rda_axes_used in ', RDA_DIAG)
    lfmm_imp <- as.matrix(fread(LFMM_IMP))
    snp_ids <- offset_snp_ids(VCFSNP, chr_as_character = TRUE)   # as rda_offset.R
    if (ncol(lfmm_imp) != length(snp_ids)) stop('FATAL: ', LFMM_IMP, ' and ', VCFSNP, ' disagree on the SNP count')
    cand <- offset_set_columns(snp_ids, offset_removed_ids(REMOVED),
                               fread(SIGSNPS, header = TRUE, colClasses = c(SNPID = 'character'))$SNPID)
    Y <- lfmm_imp[, cand, drop = FALSE]
    sds <- apply(Y, 2, sd, na.rm = TRUE)
    Y <- Y[, !(sds == 0 | is.na(sds)), drop = FALSE]
    if (ncol(Y) < 3) stop('FATAL: fewer than 3 variable SNPs of ', SIGSNPS, ' -- rda_offset could not have run')
    pres_tab <- read_site_table(PRESENT_SITE)
    if (nrow(pres_tab) != nrow(Y)) stop('FATAL: ', PRESENT_SITE, ' and ', LFMM_IMP, ' disagree on the sample count')
    env_p_raw <- pres_tab %>% dplyr::select(!!PREDICTORS)
    covariates <- NULL
    if (CONDITION_PCS > 0) {
        valid_ids <- fread(CLIMATE_VALID, header = FALSE, colClasses = 'character')$V2
        covariates <- load_pca_covariates(PCA, CONDITION_PCS, SAMPLES_ORDER, valid_ids)
    }
    fit <- rda_offset_fit(Y, env_p_raw, PREDICTORS, covariates)
    if (K > fit$model$CCA$rank) stop('FATAL: ', RDA_DIAG, ' used ', K, ' axes, the refit has ', fit$model$CCA$rank)
    space <- rda_offset_space(fit$model, K)
    proj <- function(env) rda_project(space, env, fit$center, fit$scale)
    W <- diag(space$w, nrow = length(space$w))
    rows <- site_rows_from(pres_tab)
    futs <- future_site_tables(pres_tab)
    sp <- proj(env_p_raw)
    scen <- lapply(seq_len(N_SCEN), function(i) {
        sf <- proj(futs[[i]])
        cells <- pair_climate_cells(present_all, future_all[[i]], PREDICTORS)
        sfc <- proj(future_all[[i]][cells$fut, -1])
        list(cell_id = present_all$ID[cells$pres],
             local = rda_offset_rows(sp, sf, space$w),
             fwd_value = function(r, c) rda_offset_rows(sp[r, , drop = FALSE], sfc[c, , drop = FALSE], space$w),
             rev_value = function(r, d) rda_offset_rows(sp[d, , drop = FALSE], sf[r, , drop = FALSE], space$w),
             P_search = sp %*% W, F_rows_search = sf %*% W, F_cells_search = sfc %*% W)
    })
    message(sprintf('INFO: RDA offset space: %d SNPs, K=%d axes (from %s), weights %s', ncol(Y), K,
                    basename(RDA_DIAG), paste(round(space$w, 4), collapse = ', ')))
    list(rows = rows, scen = scen, power = 1, na_rm = FALSE, tol = 1e-10)
}

ad <- switch(METHOD,
             gradient_forest      = adapt_gf(),
             geometric_offset     = adapt_go(),
             rda_offset           = adapt_rda(),
             rda_offset_corrected = adapt_rda())
rows <- ad$rows
row_xy <- as.matrix(rows[, .(longitude, latitude)])
donor_order <- frank(rows, site, sample, ties.method = 'first')

# ── per scenario ─────────────────────────────────────────────────────────────────────────
for (i in seq_len(N_SCEN)) {
    s <- ad$scen[[i]]
    message(sprintf('INFO: [%d/%d] scenario %s: %d samples, %d search cells', i, N_SCEN, SCENARIOS[i],
                    nrow(rows), length(s$cell_id)))

    # Self-check: the local offset rebuilt here must be the stored one, sample by sample.
    stored <- fread(LOCAL_SITE[i], colClasses = c(site = 'character', sample = 'character'))
    st <- stored$genetic_offset[match(rows$sample, stored$sample)]
    if (anyNA(match(rows$sample, stored$sample))) stop('FATAL: samples missing from ', LOCAL_SITE[i])
    both <- !is.na(st) & !is.na(s$local)
    if (any(is.na(st) != is.na(s$local))) {
        stop(sprintf('FATAL: %d sample(s) have a local offset in only one of %s and this rebuild (e.g. %s)',
                     sum(is.na(st) != is.na(s$local)), LOCAL_SITE[i],
                     paste(head(rows$sample[is.na(st) != is.na(s$local)], 3), collapse = ', ')))
    }
    if (any(both)) {
        rel <- max(abs(s$local[both] - st[both])) / max(max(abs(st[both])), .Machine$double.xmin)
        message(sprintf('INFO: local offset rebuilt vs %s: max relative difference %.3g (tolerance %.0e)',
                        basename(LOCAL_SITE[i]), rel, ad$tol))
        if (!is.finite(rel) || rel > ad$tol) {
            stop(sprintf(paste0('FATAL: the local offset rebuilt from the model differs from %s ',
                                '(relative %.3g > %.0e). The stored table is stale or was made from ',
                                'other inputs: re-run the offset rule before forward/reverse.'),
                         LOCAL_SITE[i], rel, ad$tol))
        }
    }

    cell_xy <- terra::xyFromCell(template, s$cell_id)
    on_edge <- cells_on_grid_edge(s$cell_id, nrow(template), ncol(template))

    fw <- forward_offsets(s$P_search, row_xy, s$F_cells_search, s$cell_id, cell_xy, on_edge,
                          s$fwd_value, MAX_KM, ad$na_rm)
    rv <- reverse_offsets(s$F_rows_search, row_xy, s$P_search, row_xy, donor_order,
                          s$rev_value, ad$na_rm)

    # Invariants: the row itself is a donor, so reverse <= local always; forward <= local
    # whenever the sample's own future cell is in the search region (GF: always).
    tol_cmp <- function(a, b) !is.na(a) & !is.na(b) & a > b * (1 + 1e-9) + 1e-300
    n_rev <- sum(tol_cmp(rv$reverse_offset, s$local))
    n_fwd <- sum(tol_cmp(fw$forward_offset, s$local))
    if (n_rev > 0) stop('FATAL: reverse offset above the local offset for ', n_rev, ' sample(s)')
    if (n_fwd > 0) {
        msg <- sprintf('%d sample(s) have a forward offset above their local offset: their own future cell is not in the search region (nearest-valid-pixel climate)', n_fwd)
        if (METHOD == 'gradient_forest') stop('FATAL: ', msg) else message('WARNING: ', msg)
    }

    fwd <- cbind(rows, local_offset = s$local,
                 fw[, !c('target_index'), with = FALSE])
    setorder(fwd, -forward_offset, na.last = TRUE)
    dir.create(dirname(OUT_FORWARD[i]), recursive = TRUE, showWarnings = FALSE)
    fwrite(fwd, OUT_FORWARD[i], sep = '\t')

    d <- rv$donor_index
    rev <- cbind(rows, local_offset = s$local, reverse_offset = rv$reverse_offset,
                 donor_site = rows$site[d], donor_sample = rows$sample[d],
                 donor_longitude = rows$longitude[d], donor_latitude = rows$latitude[d],
                 rv[, .(donor_distance_km, donor_bearing_deg, n_tied)])
    setorder(rev, -reverse_offset, na.last = TRUE)
    fwrite(rev, OUT_REVERSE[i], sep = '\t')

    vals <- reverse_offset_cells(s$F_cells_search, s$P_search, ad$power, ad$na_rm)
    r <- template
    r[] <- NA
    r[s$cell_id] <- vals
    names(r) <- 'reverse_offset'
    dir.create(dirname(OUT_REVERSE_RAS[i]), recursive = TRUE, showWarnings = FALSE)
    writeRaster(r, filename = OUT_REVERSE_RAS[i], overwrite = TRUE,
                gdal = c('INTERLEAVE=BAND', 'COMPRESS=LZW'))
    matrix(values(r), ncol = ncol(r), byrow = TRUE) %>% as.data.table() %>%
        fwrite(OUT_REVERSE_MAP[i], sep = '\t', col.names = FALSE)

    message(sprintf(paste0('INFO: forward offset %.4g-%.4g (median distance %.1f km, %d target(s) on ',
                           'the map edge, max %d tied cells); reverse offset %.4g-%.4g at the samples, ',
                           '%.4g-%.4g over the map'),
                    min(fwd$forward_offset, na.rm = TRUE), max(fwd$forward_offset, na.rm = TRUE),
                    median(fwd$distance_km, na.rm = TRUE), sum(fwd$target_on_edge, na.rm = TRUE),
                    max(fwd$n_tied, na.rm = TRUE),
                    min(rev$reverse_offset, na.rm = TRUE), max(rev$reverse_offset, na.rm = TRUE),
                    min(vals), max(vals)))
    if (any(fwd$target_on_edge, na.rm = TRUE)) {
        message('WARNING: ', sum(fwd$target_on_edge, na.rm = TRUE), ' forward target(s) lie on the ',
                'outer edge of the map: the best future climate may lie beyond it (Map.climate_extent).')
    }
}
message('INFO: forward/reverse offset complete')
