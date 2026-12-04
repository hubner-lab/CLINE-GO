# Offset engines: the fit and the climate transform of each genetic-offset method, shared by
# the scripts that compute offsets from them.
#
#   gradient_forest_model.R, gradient_forest_offset.R, geometric_offset.R, rda_offset.R
#       the local offset (same cell, present vs future), unchanged in output;
#   offset_forward_reverse.R, offset_random_null.R
#       forward/reverse offset and the random-SNP null, which must reproduce the local
#       offset of the scripts above exactly before they compute anything new.
#
# Every function here was MOVED out of those scripts, not rewritten: the floating-point steps
# are the same, in the same order, so the scripts' outputs stay byte-identical (checked on
# SIMDATA when the engines were extracted, 2026-12-03). Change the arithmetic only together
# with that check.
#
# Each method's offset is a distance between two "positions" of a climate row:
#   GF   position = predict(gf, climate)               offset = Euclidean distance
#   GO   position = scaled(climate) . V . sqrt(Lambda)  offset = SQUARED distance (genetic gap)
#   RDA  position = scaled(climate) . B . diag(w)        offset = Euclidean distance
# so forward/reverse offsets are nearest-position searches in that space
# (scripts/R/lib/offset_directions.R).
#
# Like every lib under scripts/R/lib, this file attaches no package: the calling script
# loads data.table/dplyr. Package functions used here are called with their namespace.

# ── Gradient Forest ─────────────────────────────────────────────────────────────────────

#' Fit a Gradient Forest on SNP response columns (moved from gradient_forest_model.R).
#'
#' @param snp_subset  samples x SNPs (data.table/data.frame), the response columns.
#' @param env_bio     samples x predictors, in the row order of `samples`.
#' @param samples     metadata rows (site, sample, ...), the row order of both tables.
#' @param response_unit 'individual' or 'site_frequency' (observed calls aggregated per site).
#' @param dbmem_dt,dbmem_sel_dt  the climate module's dbMEM vectors and their selection table
#'        (data.tables), or NULL for a model without spatial correction.
#' @return a fitted gradientForest object, or a sentinel list with `status`:
#'   'insufficient' (fewer than 10 SNPs survive site aggregation; carries `reason`, n_snps,
#'   n_sites, the record gradient_forest_model.R writes) or 'empty_forest' (no SNP had a
#'   positive R^2; carries gradientForest()'s own `error_message`, n_snps, n_sites and
#'   n_predictors, from which each caller words its own record). Any other error stops.
gf_fit_snps <- function(snp_subset, env_bio, samples, ntree, cor_threshold,
                        response_unit = 'individual', freq_min_calls = 2L,
                        dbmem_dt = NULL, dbmem_sel_dt = NULL) {
  if (!response_unit %in% c('individual', 'site_frequency')) {
    stop(sprintf("ERROR: RESPONSE_UNIT must be 'individual' or 'site_frequency'; got '%s'",
                 response_unit))
  }
  # Guard: these columns become gradientForest() RESPONSE variables, and gradientForest() has no
  # na.action. An unimputed LFMM file encodes a missing call as the literal 9, which would enter
  # the regression forest as a genotype 3.5x further from the reference homozygote than the real
  # alternate homozygote is -- so the forest learns which samples were CALLED, not which carry the
  # allele. Checked on the subset actually passed to the model. Same guard as scripts/rda_offset.R,
  # scripts/rda.R and scripts/geometric_offset.R. Keyed on the sentinel 9, LFMM's reserved missing
  # code, because that is the condition itself; the pipeline runs sNMF diploid only (PLOIDY = 2 in
  # common.smk, no config key), so an imputed matrix holds 0/1/2 and nothing else (899581).
  subset_mat <- as.matrix(snp_subset)
  if (response_unit == 'individual' && any(subset_mat == 9, na.rm = TRUE)) {
    frac9 <- mean(subset_mat == 9, na.rm = TRUE)
    stop(sprintf(paste0('Gradient Forest: genotype matrix contains the LFMM missing code 9 in ',
                        '%.1f%% of cells - this is an UNIMPUTED LFMM file. gradientForest() has no ',
                        'na.action and would read 9 as a genotype, so the forest learns which ',
                        'samples were CALLED rather than which carry the allele. Requires an ',
                        'imputed matrix (*_imp*). Check the Snakemake input wiring.'), 100 * frac9))
  }
  rm(subset_mat)

  # Compute maxLevel for gradient forest. Recomputed after site aggregation below when
  # response_unit == 'site_frequency' (n rows drops from samples to sites).
  maxLevel <- log2(0.368 * nrow(snp_subset) / 2)

  # ── Site-allele-frequency aggregation (imputation-sensitivity control) ──────────────────
  # Collapse samples to one row per site, with each SNP's value the observed allele frequency
  # mean(x[x != 9]) / 2. Nothing is imputed: a site's frequency is computed from the calls it
  # actually has, and a site with fewer than freq_min_calls observed calls at a SNP yields NA,
  # which drops that SNP entirely (gradientForest() has no na.action). `site_rows` is reused
  # below to collapse the dbMEM scores the same way.
  site_rows <- NULL
  if (response_unit == 'site_frequency') {
    stopifnot(nrow(snp_subset) == nrow(samples))
    site_levels <- unique(samples$site)
    site_rows   <- lapply(site_levels, function(s) which(samples$site == s))
    names(site_rows) <- site_levels

    geno <- as.matrix(snp_subset)
    geno[geno == 9] <- NA_real_
    n_calls <- t(vapply(site_rows, function(ix) colSums(!is.na(geno[ix, , drop = FALSE])),
                        numeric(ncol(geno))))
    freq <- t(vapply(site_rows, function(ix) colMeans(geno[ix, , drop = FALSE], na.rm = TRUE) / 2,
                     numeric(ncol(geno))))
    freq[n_calls < freq_min_calls] <- NA_real_

    n_in       <- ncol(freq)
    keep_full  <- colSums(is.na(freq)) == 0
    # A SNP constant across every site carries no turnover signal and gradientForest() cannot
    # fit it. Note this is variance ACROSS sites, NOT within-site polymorphism: Fitzpatrick &
    # Keller's "polymorphic in >5 populations" filter assumes an outcrosser and removes 100% of
    # markers on a het-collapsed selfer, where every site is internally fixed but sites differ
    # from each other — which is exactly the informative case.
    keep_var   <- keep_full & (apply(freq, 2, function(v) var(v, na.rm = TRUE)) > 0)
    keep_var[is.na(keep_var)] <- FALSE
    freq <- freq[, keep_var, drop = FALSE]

    message(sprintf('INFO: site-frequency aggregation: %d samples -> %d sites', nrow(geno), nrow(freq)))
    message(sprintf('INFO: observed calls per SNP per site: min %.2f, mean %.2f, max %.2f',
                    min(rowMeans(n_calls)), mean(n_calls), max(rowMeans(n_calls))))
    message(sprintf('INFO: SNPs %d in -> %d kept (%d dropped: a site below %d observed calls; %d constant across sites)',
                    n_in, ncol(freq), sum(!keep_full), freq_min_calls, sum(keep_full & !keep_var)))
    if (ncol(freq) > 0) {
      message(sprintf('INFO: %.1f%% of site-frequency cells are exactly 0 or 1 (near-fixed)',
                      100 * mean(freq == 0 | freq == 1, na.rm = TRUE)))
    }
    if (ncol(freq) < 10) {
      msg <- sprintf(paste0('only %d SNPs survived observed-only aggregation (need >=10) — too ',
                            'few observed calls per site. Lower ',
                            'Maladaptation.methods.gradient_forest.freq_min_calls (currently %d), ',
                            'or accept that this panel cannot support the check.'),
                     ncol(freq), freq_min_calls)
      return(list(status = 'insufficient', reason = msg,
                  n_snps = ncol(freq), n_sites = nrow(freq)))
    }

    snp_subset <- as.data.frame(freq)
    # Predictors are already constant within a site, so take the first row of each.
    env_bio <- env_bio[vapply(site_rows, `[`, integer(1), 1), , drop = FALSE]
    maxLevel <- log2(0.368 * nrow(snp_subset) / 2)
    message(sprintf('INFO: maxLevel recomputed for %d site rows: %.2f', nrow(snp_subset), maxLevel))
  }

  # Build input matrix and predictor list. Spatial covariates are the climate
  # module's forward-selected dbMEM vectors (adespatial::dbmem() + ordiR2step,
  # climate.smk Block 2 — scripts/pregea_dbmem.R + scripts/pregea_varpart.R,
  # moved out of PreGEA in the module split), NOT the old ad hoc
  # vegan::pcnm(dist(raw lon/lat)) + "keep half the positive eigenvalues"
  # heuristic this replaces. "Keep all positive MEMs" was considered and
  # rejected: docs/rda_research.md's A20/C4 rows always pair dbMEM WITH forward
  # selection, never recommend the raw set alone as a GF predictor block.
  if (!is.null(dbmem_dt)) {
    selected_mems <- dbmem_sel_dt[selected == TRUE, mem]

    mem_cols <- grep("^MEM\\d+$", names(dbmem_dt), value = TRUE)
    if (length(mem_cols) == 0 || length(selected_mems) == 0) {
      stop("HARD STOP: dbMEM produced no usable spatial vectors for this project ",
           "(see PreGEA/tables/spatial/dbmem_diagnostics.tsv and ",
           "PreGEA/tables/varpart/dbmem_selected.tsv for why — e.g. too few ",
           "unique sample coordinates, or ordiR2step selected 0 MEMs). A ",
           "'spatial' Gradient Forest model cannot be built on this dataset. ",
           "Set Maladaptation.methods.gradient_forest.spatial_correction to ",
           "'without', or investigate why dbMEM/forward-selection degenerated.")
    }

    # dbmem_vectors.tsv is keyed by sample (preGEA's own row order); the genotype and
    # predictor matrices are positionally aligned to `samples` -- match() explicitly here
    # rather than assuming row order, since dbMEM comes from a different source file.
    dbmem_dt <- dbmem_dt[match(samples$sample, sample)]
    stopifnot(!anyNA(dbmem_dt$sample))  # every GF sample must resolve to a dbMEM row

    mem_scores <- as.data.frame(dbmem_dt[, ..selected_mems])
    colnames(mem_scores) <- selected_mems
    message(paste0('INFO: Using ', ncol(mem_scores), ' forward-selected dbMEM axes: ',
                   paste(selected_mems, collapse = ', ')))

    # Collapse dbMEM scores to site rows when the response was aggregated, so the predictor
    # block keeps the same row count as snp_subset. dbMEMs are built from coordinates, which
    # are identical within a site, so the site mean is the site's value.
    if (response_unit == 'site_frequency') {
      # rbind of per-site rows, NOT t(vapply(...)): with exactly ONE selected MEM vapply
      # returns a plain vector, t() turns it into a 1 x n_sites matrix and the predictor
      # block came out as n_sites columns named NA (2026-09-14, seen on SIMDATA once the
      # site-level forward selection kept MEM2 alone).
      mem_scores <- as.data.frame(do.call(rbind, lapply(
        site_rows,
        function(ix) colMeans(mem_scores[ix, , drop = FALSE])
      )))
      colnames(mem_scores) <- selected_mems
    }

    stopifnot(nrow(env_bio) == nrow(snp_subset), nrow(mem_scores) == nrow(snp_subset))
    input_matrix <- cbind(env_bio, mem_scores, snp_subset)
    predictor_vars <- c(colnames(env_bio), colnames(mem_scores))
  } else {
    stopifnot(nrow(env_bio) == nrow(snp_subset))
    input_matrix <- cbind(env_bio, snp_subset)
    predictor_vars <- colnames(env_bio)
  }

  message(paste0('INFO: Input matrix: ', nrow(input_matrix), ' samples x ', ncol(input_matrix), ' variables'))
  message(paste0('INFO: Predictor variables: ', paste(predictor_vars, collapse = ', ')))
  message(paste0('INFO: Response variables (SNPs): ', ncol(snp_subset)))

  gf <- tryCatch(
    gradientForest::gradientForest(input_matrix,
                                   predictor.vars = predictor_vars,
                                   response.vars = colnames(snp_subset),
                                   ntree = ntree,
                                   maxLevel = maxLevel,
                                   trace = TRUE,
                                   corr.threshold = cor_threshold),
    error = function(e) e)
  if (inherits(gf, 'error')) {
    if (grepl('No species models provided a positive R', conditionMessage(gf))) {
      return(list(status = 'empty_forest', error_message = conditionMessage(gf),
                  n_snps = ncol(snp_subset), n_sites = length(unique(samples$site)),
                  n_predictors = length(predictor_vars)))
    }
    stop(conditionMessage(gf))
  }
  gf
}

#' TRUE for a sentinel returned by gf_fit_snps() (or read back from a model file).
gf_is_sentinel <- function(x) !inherits(x, 'gradientForest')

#' GF positions of climate rows: the fitted turnover functions (cumulative importance) of each
#' predictor (moved from gradient_forest_offset.R).
gf_positions <- function(gf, climate, extrap) {
  requireNamespace('gradientForest', quietly = TRUE)   # registers predict.gradientForest
  predict(gf, climate, extrap = extrap)
}

#' GF offset between paired rows of two position tables: sqrt(sum((future - present)^2)),
#' NA predictions skipped (moved from gradient_forest_offset.R). Row i of the result pairs
#' pres[pres_idx[i], ] with fut[fut_idx[i], ]; the rows are indexed per column, as the original
#' did, so a 10^7-cell map is never copied whole.
gf_offset_rows <- function(pres, fut, pres_idx = seq_len(nrow(pres)), fut_idx = seq_len(nrow(fut))) {
  stopifnot(length(pres_idx) == length(fut_idx))
  sapply(seq_len(ncol(fut)), function(j) {
    (fut[fut_idx, j] - pres[pres_idx, j])^2
  }) %>%
    matrix(nrow = length(fut_idx)) %>%
    rowSums(na.rm = TRUE) %>%
    sqrt()
}

# ── Geometric offset (Gain et al. 2023; LEA::genetic.gap) ──────────────────────────────

#' Standardisation of the geometric offset, fixed by the TRAINING sites (moved from
#' geometric_offset.R §7a). Per-column mean() and sd(), as genetic.gap() computes them.
go_scaler <- function(train_env, scale) {
  train_env <- as.matrix(train_env)
  if (!isTRUE(scale)) return(list(scale = FALSE, centre = NULL, spread = NULL))
  env_centre <- vapply(seq_len(ncol(train_env)), function(j) mean(train_env[, j]), numeric(1))
  env_spread <- vapply(seq_len(ncol(train_env)), function(j) sd(train_env[, j]),   numeric(1))
  if (any(env_spread == 0)) stop('FATAL: scale = TRUE but a predictor is constant across sites.')
  list(scale = TRUE, centre = env_centre, spread = env_spread)
}

#' The function applying a go_scaler(): centring by subtraction, scaling as a product with
#' diag(1 / sd) rather than a division, as genetic.gap() does.
go_scale_fn <- function(scaler) {
  if (!isTRUE(scaler$scale)) return(identity)
  env_centre <- scaler$centre
  inv_spread <- diag(1 / scaler$spread, nrow = length(scaler$spread))
  function(M) sweep(M, 2L, env_centre, `-`) %*% inv_spread
}

#' One LFMM2 fit on the whole imputed matrix: effect sizes of EVERY locus (loci x predictors)
#' plus the standardisation (moved from geometric_offset.R §7a). Set-independent: a SNP set
#' only picks rows of `effects`.
go_fit_effects <- function(geno, env, K, scale) {
  # Genotypes: LEA's missing-value codes (9, -9) must not survive imputation.
  geno_mat <- as.matrix(geno)
  geno_mat[geno_mat %in% c(9, -9)] <- NA
  if (anyNA(geno_mat)) stop('FATAL: imputed genotype matrix contains missing values (NA, 9 or -9).')

  train_env <- as.matrix(env)
  if (anyNA(train_env)) stop('FATAL: present site environment contains NA.')

  scaler <- go_scaler(train_env, scale)
  train_env <- go_scale_fn(scaler)(train_env)

  lfmm_once <- LEA::lfmm2(input = geno_mat, env = train_env, K = K, effect.sizes = TRUE)
  list(effects = as.matrix(lfmm_once@B), scaler = scaler, K = K)
}

#' Geometric offset of paired rows: mean over candidate loci of the squared genotype change
#' their effect sizes predict, sum_l (B_l . d)^2 / n_loci with d = scaled(new) - scaled(pred)
#' (moved from geometric_offset.R §7a, where it is checked against genetic.gap()).
go_offset_rows <- function(effects, scale_fn, new_env, pred_env) {
  from <- as.matrix(new_env)
  to   <- as.matrix(pred_env)
  if (anyNA(from) || anyNA(to)) stop('FATAL: new/predicted environment contains NA.')
  env_shift   <- scale_fn(from) - scale_fn(to)          # rows x predictors
  locus_shift <- env_shift %*% t(effects)               # rows x candidate loci
  rowSums(locus_shift^2) / nrow(effects)
}

#' The geometric offset as a Euclidean space (forward/reverse offset, the random-SNP null):
#' with C = t(B) %*% B / n_loci = V diag(lambda) t(V), the position E(x) = scaled(x) V
#' diag(sqrt(lambda)) gives ||E(x) - E(y)||^2 = d C t(d) = go_offset_rows(), up to rounding.
#' Searches run on E; reported values come from go_offset_rows() itself.
go_space <- function(effects) {
  C <- crossprod(effects) / nrow(effects)
  e <- eigen(C, symmetric = TRUE)
  list(V = e$vectors, sqrt_lambda = sqrt(pmax(e$values, 0)))
}

go_positions <- function(space, scale_fn, env) {
  scale_fn(as.matrix(env)) %*% space$V %*% diag(space$sqrt_lambda, nrow = length(space$sqrt_lambda))
}

#' chr:pos of every column of an imputed matrix, from its .vcfsnp; the .removed list in the
#' same form. `chr_as_character` follows the reading of the offset script being reproduced:
#' rda_offset.R reads chr as character, gradient_forest_model.R and geometric_offset.R let
#' fread type it (a zero-padded "01" then becomes "1").
offset_snp_ids <- function(vcfsnp_path, chr_as_character) {
  v <- data.table::fread(vcfsnp_path, header = FALSE)
  chr <- if (chr_as_character) as.character(v$V1) else v$V1
  paste0(chr, ':', v$V2)
}

offset_removed_ids <- function(removed_path) {
  r <- data.table::fread(removed_path, header = FALSE)
  if (is.null(r) || nrow(r) == 0) return(character(0))
  paste0(r$V1, ':', r$V2)
}

#' Matrix columns of a SNP set: in the set and not removed, as every offset script selects them.
offset_set_columns <- function(snp_ids, removed, set_ids) {
  which((!snp_ids %in% removed) & (snp_ids %in% set_ids))
}

# ── RDA offset (Capblancq & Forester 2021) ──────────────────────────────────────────────

#' The offset RDA on candidate SNPs (moved from rda_offset.R §3 + §6). The environment is
#' standardised ONCE from the present site rows (B11); the returned centre/scale are applied
#' identically to present and future.
rda_offset_fit <- function(Y_cand, env_site_pres_raw, predictors, covariates = NULL) {
  Env_scaled <- scale(as.matrix(env_site_pres_raw), center = TRUE, scale = TRUE)
  center_env <- attr(Env_scaled, 'scaled:center')
  scale_env  <- attr(Env_scaled, 'scaled:scale')
  Variables  <- as.data.frame(Env_scaled)
  colnames(Variables) <- predictors

  rhs_terms <- predictors
  if (!is.null(covariates)) {
    Variables <- cbind(Variables, as.data.frame(covariates))
    rhs_terms <- c(rhs_terms, paste0("Condition(", paste(colnames(covariates), collapse = "+"), ")"))
  }
  rda_formula <- as.formula(paste("Y_cand ~", paste(rhs_terms, collapse = " + ")))
  message(paste0("INFO: Formula: ", deparse(rda_formula)))
  model <- vegan::rda(rda_formula, data = Variables, scale = TRUE)
  list(model = model, center = center_env, scale = scale_env)
}

#' Constrained-axis count of the offset RDA (moved from rda_offset.R §7): by-axis permutation
#' ANOVA, `axes` 'auto' keeps the axes below `axis_alpha` (floor 2) or takes a fixed integer;
#' never above the model's rank; capped at 3 below 10 sites (B22).
rda_select_axes <- function(model, axes, axis_alpha, permutations, seed, n_sites) {
  K_max <- model$CCA$rank
  set.seed(seed)
  anova_axis <- tryCatch(
    vegan::anova.cca(model, by = "axis", permutations = permutations),
    error = function(e) { message("WARNING: by-axis anova.cca failed: ", e$message); NULL }
  )
  axis_pvals <- if (!is.null(anova_axis) && "Pr(>F)" %in% colnames(as.data.frame(anova_axis))) {
    as.data.frame(anova_axis)[["Pr(>F)"]][seq_len(K_max)]
  } else rep(NA_real_, K_max)

  K_floored <- FALSE
  if (axes == "auto") {
    K_sel <- sum(axis_pvals < axis_alpha, na.rm = TRUE)
    if (K_sel < 2) { K_floored <- TRUE; K_sel <- 2 }
    K_selection <- "auto"
  } else {
    K_sel <- as.integer(axes)
    if (K_sel < 2) stop("RDA offset: axes must be >= 2.")
    K_selection <- "fixed"
  }
  K_sel <- min(K_sel, K_max)

  # B22: cap at 2-3 when site count is small.
  if (n_sites < 10 && K_sel > 3) {
    message(paste0("INFO: n_sites=", n_sites, " (small) — capping K_sel at 3 per B22"))
    K_sel <- 3
  }
  message(paste0("INFO: Selected K=", K_sel, " constrained axes (K_max=", K_max,
                 ", selection=", K_selection, ", floored=", K_floored, ")"))
  list(K_sel = K_sel, K_max = K_max, axis_pvals = axis_pvals,
       K_selection = K_selection, K_floored = K_floored)
}

#' The offset space of a fitted offset RDA with K axes (moved from rda_offset.R §8-9):
#' weights w = each axis's eigenvalue share over ALL constrained axes, first K (B2/B3); B = the
#' biplot loadings of the first K axes (B4/G1/G5: never predict(type = "lc")).
rda_offset_space <- function(model, K) {
  w <- (model$CCA$eig / sum(model$CCA$eig))[seq_len(K)]
  v <- rownames(model$CCA$biplot)
  B <- model$CCA$biplot[v, seq_len(K), drop = FALSE]
  list(w = w, v = v, B = B)
}

#' RDA scores of climate rows: scaled with the FIT's constants, projected on the loadings
#' (moved from rda_offset.R §9, project_scores()). as.matrix() first, then subset by name:
#' a data.table's `[` would read `v` as a column-name literal (NSE).
rda_project <- function(space, env_df, center, scale) {
  z <- scale(as.matrix(env_df)[, space$v, drop = FALSE], center[space$v], scale[space$v])
  z %*% space$B
}

#' RDA offset of paired score rows: the weighted Euclidean distance, weights applied to the
#' score difference so that they enter squared (moved from rda_offset.R §10).
rda_offset_rows <- function(sp, sf, w) {
  sqrt(rowSums(sweep((sp - sf), 2, w, `*`)^2))
}

#' The constrained-axis count the offset job kept (rda_axes_used of rda_offset_diagnostics.tsv).
rda_axes_used <- function(diag_path) {
  d <- data.table::fread(diag_path, colClasses = 'character')
  K <- suppressWarnings(as.integer(d$value[d$key == 'rda_axes_used']))
  if (length(K) != 1L || is.na(K)) stop('FATAL: no rda_axes_used in ', diag_path)
  K
}

# ── Jobs that rebuild a local offset (offset_forward_reverse.R, offset_random_null.R) ──────

#' A per-sample climate site table (download_climate_present.R and merge_climate_future.R write
#' them keyed by `sample`).
offset_read_site_table <- function(path) {
  tab <- data.table::fread(path, colClasses = c(sample = 'character'))
  if (!'sample' %in% names(tab)) stop('FATAL: ', path, ' has no `sample` column. Re-run mode=structure.')
  tab
}

#' The rows (site, sample, longitude, latitude) of a site table, from the metadata, in the
#' table's own row order.
offset_site_rows <- function(site_tab, samples, site_path, samples_path) {
  i <- match(site_tab$sample, samples$sample)
  if (anyNA(i)) {
    stop('FATAL: ', sum(is.na(i)), ' sample(s) of ', site_path, ' have no row in ', samples_path)
  }
  data.table::data.table(site = samples$site[i], sample = site_tab$sample,
                         longitude = samples$longitude[i], latitude = samples$latitude[i])
}

#' The future site tables' predictor columns, each checked to list the present table's samples
#' in its order.
offset_future_site_tables <- function(paths, pres_tab, predictors, present_path) {
  lapply(paths, function(f) {
    fut <- offset_read_site_table(f)
    if (!identical(fut$sample, pres_tab$sample)) {
      stop('FATAL: ', present_path, ' and ', f, ' do not list the same samples in the same order.')
    }
    fut[, predictors, with = FALSE]
  })
}

#' The self-check of every job that rebuilds a method's local offset: the rebuilt per-sample
#' offset must be the stored genetic_offset_site.tsv's, sample by sample, to a relative `tol`.
#' Stops otherwise (the stored table is stale or was made from other inputs). Returns the stored
#' offsets in `samples`' order, invisibly.
offset_check_local <- function(rebuilt, samples, stored_path, tol) {
  stored <- data.table::fread(stored_path, colClasses = c(site = 'character', sample = 'character'))
  idx <- match(samples, stored$sample)
  if (anyNA(idx)) stop('FATAL: samples missing from ', stored_path)
  st <- stored$genetic_offset[idx]
  one_sided <- is.na(st) != is.na(rebuilt)
  if (any(one_sided)) {
    stop(sprintf('FATAL: %d sample(s) have a local offset in only one of %s and this rebuild (e.g. %s)',
                 sum(one_sided), stored_path,
                 paste(utils::head(samples[one_sided], 3), collapse = ', ')))
  }
  both <- !is.na(st) & !is.na(rebuilt)
  if (any(both)) {
    rel <- max(abs(rebuilt[both] - st[both])) / max(max(abs(st[both])), .Machine$double.xmin)
    message(sprintf('INFO: local offset rebuilt vs %s: max relative difference %.3g (tolerance %.0e)',
                    basename(stored_path), rel, tol))
    if (!is.finite(rel) || rel > tol) {
      stop(sprintf(paste0('FATAL: the local offset rebuilt from the model differs from %s ',
                          '(relative %.3g > %.0e). The stored table is stale or was made from ',
                          'other inputs: re-run the offset rule first.'),
                   stored_path, rel, tol))
    }
  }
  invisible(st)
}
