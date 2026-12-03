# Offset engines (scripts/R/lib/offset_engines.R): the fit and the climate transform of each
# genetic-offset method, moved out of gradient_forest_model.R, gradient_forest_offset.R,
# geometric_offset.R and rda_offset.R on 2026-12-03 so that forward/reverse offset and the
# random-SNP null reproduce the local offset exactly. The move was checked on SIMDATA: every
# offset table, raster, diagnostic and plot came out byte-identical (the GF model files differ
# only in their stored call). These tests pin each function's own contract.

# gradientForest() prints its progress to stdout and randomForest warns, for every 0/1/2
# response, that "the response has five or fewer unique values". Both are third-party noise
# about the fixtures' genotype coding, not about the code under test.
fit_gf <- function(...) {
    res <- NULL
    utils::capture.output(res <- suppressWarnings(quiet(gf_fit_snps(...))))
    res
}

gf_world <- function() {
    set.seed(2)
    n <- 30
    samples <- data.table(site = rep(letters[1:10], each = 3), sample = sprintf("s%02d", 1:n))
    env <- data.frame(bio_1 = rep(seq(10, 20, length.out = 10), each = 3) + rnorm(n, 0, 0.1),
                      bio_12 = rep(runif(10, 200, 600), each = 3))
    geno <- as.data.frame(sapply(1:12, function(j)
        pmin(2, pmax(0, round(1 + 0.15 * (env$bio_1 - 15) + rnorm(n, 0, 0.3))))))
    list(samples = samples, env = env, geno = geno, n = n)
}

test_that("gf_fit_snps() fits a forest whose positions give the script's offset", {
    w <- gf_world()
    set.seed(42)
    gf <- fit_gf(w$geno, w$env, w$samples, 50, 0.5)
    expect_s3_class(gf, "gradientForest")
    expect_false(gf_is_sentinel(gf))

    P <- gf_positions(gf, w$env, TRUE)
    F <- gf_positions(gf, transform(w$env, bio_1 = bio_1 + 1), TRUE)
    expect_equal(gf_offset_rows(P, F), sqrt(rowSums((as.matrix(F) - as.matrix(P))^2)))
    # paired by index, one row included (sapply() then returns a vector, not a matrix)
    expect_equal(gf_offset_rows(P, F, 3L, 5L), sqrt(sum((unlist(F[5, ]) - unlist(P[3, ]))^2)))
    expect_equal(gf_offset_rows(P, F, c(1L, 2L), c(2L, 1L)),
                 unname(sqrt(rowSums((as.matrix(F[c(2, 1), ]) - as.matrix(P[c(1, 2), ]))^2))))
})

test_that("gf_fit_snps() is reproducible from the seed set before it", {
    w <- gf_world()
    set.seed(42); a <- fit_gf(w$geno, w$env, w$samples, 50, 0.5)
    set.seed(42); b <- fit_gf(w$geno, w$env, w$samples, 50, 0.5)
    expect_identical(a$result, b$result)
})

test_that("gf_fit_snps() returns sentinels where the scripts write one, and stops otherwise", {
    w <- gf_world()
    # fewer than 10 SNPs survive site aggregation: the record gradient_forest_model.R saves
    few <- fit_gf(w$geno[, 1:5], w$env, w$samples, 50, 0.5,
                  response_unit = "site_frequency", freq_min_calls = 1L)
    expect_true(gf_is_sentinel(few))
    expect_named(few, c("status", "reason", "n_snps", "n_sites"))
    expect_identical(few$status, "insufficient")
    expect_identical(few$n_sites, 10L)

    # no SNP with a positive R^2 (pure noise, seed known to give an empty forest)
    set.seed(103)
    noise <- as.data.frame(matrix(sample(0:2, w$n * 4, TRUE), nrow = w$n))
    set.seed(42)
    empty <- fit_gf(noise, w$env, w$samples, 50, 0.5)
    expect_true(gf_is_sentinel(empty))
    expect_identical(empty$status, "empty_forest")
    expect_match(empty$error_message, "No species models provided a positive R")
    expect_identical(empty$n_predictors, 2L)

    # an unimputed matrix (LFMM missing code 9) is refused outright
    geno9 <- w$geno; geno9[1, 1] <- 9
    expect_error(fit_gf(geno9, w$env, w$samples, 50, 0.5), "UNIMPUTED")
    expect_error(fit_gf(w$geno, w$env, w$samples, 50, 0.5, response_unit = "pool"),
                 "RESPONSE_UNIT")
})

test_that("gf_fit_snps() adds the selected dbMEM vectors, matched by sample id", {
    w <- gf_world()
    set.seed(9)
    mem <- data.table(sample = rev(w$samples$sample), MEM1 = rnorm(w$n), MEM2 = rnorm(w$n))
    sel <- data.table(mem = c("MEM1", "MEM2"), selected = c(TRUE, FALSE))
    set.seed(42); g1 <- fit_gf(w$geno, w$env, w$samples, 50, 0.5, dbmem_dt = mem, dbmem_sel_dt = sel)
    expect_identical(colnames(g1$X), c("bio_1", "bio_12", "MEM1"))
    set.seed(42); g2 <- fit_gf(w$geno, w$env, w$samples, 50, 0.5,
                               dbmem_dt = mem[order(sample)], dbmem_sel_dt = sel)
    expect_identical(g1$result, g2$result)
    expect_error(fit_gf(w$geno, w$env, w$samples, 50, 0.5, dbmem_dt = mem,
                        dbmem_sel_dt = sel[, selected := FALSE]), "dbMEM produced no usable")
})

test_that("go_scale_fn() standardises by the training sites, identity when scale is off", {
    tr <- matrix(c(1, 2, 3, 4, 10, 20, 30, 50), ncol = 2)
    f <- go_scale_fn(go_scaler(tr, TRUE))
    expect_equal(unname(f(tr)), unname(sweep(sweep(tr, 2, colMeans(tr)), 2, apply(tr, 2, sd), "/")))
    expect_equal(as.numeric(f(matrix(c(5, 60), nrow = 1))), (c(5, 60) - colMeans(tr)) / apply(tr, 2, sd))
    expect_identical(go_scale_fn(go_scaler(tr, FALSE)), identity)
    expect_error(go_scaler(cbind(tr, 7), TRUE), "constant")
})

test_that("go_offset_rows() is the mean over loci of the squared predicted genotype change", {
    B <- matrix(c(1, 0, 2, 1, -1, 0.5), nrow = 3, byrow = TRUE)   # 3 loci x 2 predictors
    new  <- matrix(c(0, 0, 1, 2), nrow = 2, byrow = TRUE)
    pred <- matrix(c(1, 1, 1, 0), nrow = 2, byrow = TRUE)
    expect_equal(go_offset_rows(B, identity, new, pred), rowMeans(((new - pred) %*% t(B))^2))
    expect_equal(go_offset_rows(B, identity, new, new), c(0, 0))
    expect_error(go_offset_rows(B, identity, rbind(new, NA), rbind(pred, 1)), "NA")
})

test_that("rda_offset_rows() weights the score difference, so the weights enter squared", {
    sp <- matrix(c(0, 0, 1, 1), nrow = 2, byrow = TRUE)
    sf <- matrix(c(3, 4, 1, 2), nrow = 2, byrow = TRUE)
    w <- c(0.5, 0.25)
    expect_equal(rda_offset_rows(sp, sf, w), c(sqrt((3 * 0.5)^2 + (4 * 0.25)^2), 0.25))
})

test_that("the RDA engine fits, tests axes by permutation and projects from inside functions", {
    set.seed(1)
    n <- 40
    env <- data.table(bio_1 = rnorm(n), bio_12 = rnorm(n), bio_4 = rnorm(n))
    Y <- sapply(1:20, function(j)
        pmin(2, pmax(0, round(1 + 0.8 * env$bio_1 * (j <= 10) + 0.6 * env$bio_12 * (j > 10) +
                                  rnorm(n, 0, 0.4)))))
    fit <- quiet(rda_offset_fit(Y, env, names(env)))
    expect_s3_class(fit$model, "rda")
    expect_equal(unname(fit$center), unname(colMeans(env)))

    sel <- quiet(rda_select_axes(fit$model, "auto", 0.05, 99, 42, n_sites = 40))
    # by = "axis" refits nothing from the caller's frame: the p-values must survive the move
    # of the ANOVA into a function (a lost formula would give NA and a silent floor of 2)
    expect_false(anyNA(sel$axis_pvals))
    expect_identical(sel$K_selection, "auto")
    expect_gte(sel$K_sel, 2L)
    expect_identical(quiet(rda_select_axes(fit$model, "auto", 0.05, 99, 42, 40))$axis_pvals,
                     sel$axis_pvals)
    fixed <- quiet(rda_select_axes(fit$model, "3", 0.05, 9, 42, n_sites = 40))
    expect_identical(fixed$K_sel, 3L)
    expect_identical(fixed$K_selection, "fixed")
    expect_error(quiet(rda_select_axes(fit$model, "1", 0.05, 9, 42, n_sites = 40)), ">= 2")

    # B22: below 10 sites the axis count is capped at 3
    env5 <- cbind(env, bio_5 = rnorm(n), bio_6 = rnorm(n))
    fit5 <- quiet(rda_offset_fit(Y, env5, names(env5)))
    expect_identical(quiet(rda_select_axes(fit5$model, "5", 0.05, 9, 42, n_sites = 40))$K_sel, 5L)
    expect_identical(quiet(rda_select_axes(fit5$model, "5", 0.05, 9, 42, n_sites = 9))$K_sel, 3)

    sp <- rda_offset_space(fit$model, 2L)
    expect_length(sp$w, 2L)
    expect_lte(sum(sp$w), 1)
    expect_identical(dim(sp$B), c(3L, 2L))
    scores <- rda_project(sp, env, fit$center, fit$scale)
    expect_equal(unname(scores), unname(scale(as.matrix(env))[, sp$v] %*% sp$B))

    # a Condition() term is carried into the fit
    pcs <- matrix(rnorm(n * 2), ncol = 2, dimnames = list(NULL, c("PC1", "PC2")))
    cond <- quiet(rda_offset_fit(Y, env, names(env), pcs))
    expect_false(is.null(cond$model$pCCA))
})
