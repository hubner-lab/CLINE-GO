# plot_gf_cumimp.R and plot_gf_importance.R refuse a saved model fitted on another predictor
# set (178ead). A copied tree whose Maladaptation.predictors changed kept its old random
# model, and plot_gf_cumimp.R failed inside cumimp() ("Predictor bio_4 does not belong to
# gradientForest object") while plot_gf_importance.R drew the stale model beside the new one.

source(file.path(getOption("clinego.repo_root", "/pipeline"),
                 "tests", "lib", "wrapper_harness.R"))

# A tiny forest on `predictors` (gf_world() of test-offset_engines.R plus a bio_4 column),
# saved as the model rules save it.
gf_model_file <- function(d, name, predictors) {
    set.seed(2)
    n <- 30
    samples <- data.table::data.table(site = rep(letters[1:10], each = 3),
                                      sample = sprintf("s%02d", 1:n))
    env <- data.frame(bio_1  = rep(seq(10, 20, length.out = 10), each = 3) + rnorm(n, 0, 0.1),
                      bio_4  = rep(runif(10, 50, 90), each = 3),
                      bio_12 = rep(runif(10, 200, 600), each = 3))
    geno <- as.data.frame(sapply(1:12, function(j)
        pmin(2, pmax(0, round(1 + 0.15 * (env$bio_1 - 15) + rnorm(n, 0, 0.3))))))
    set.seed(42)
    gf <- NULL
    utils::capture.output(gf <- suppressWarnings(quiet(
        gf_fit_snps(geno, env[, predictors, drop = FALSE], samples, 50, 0.5))))
    expect_s3_class(gf, "gradientForest")
    path <- file.path(d, name)
    qs::qsave(gf, path)
    path
}

run_plot <- function(script, args) {
    res <- run_wrapper(script, args, wd = withr::local_tempdir(.local_envir = parent.frame()))
    res$text <- paste(res$output, collapse = "\n")
    res
}

test_that("plot_gf_cumimp.R names a model fitted on other predictors (178ead)", {
    d <- withr::local_tempdir()
    adaptive <- gf_model_file(d, "adaptive.qs", c("bio_1", "bio_12"))
    stale    <- gf_model_file(d, "random.qs",   c("bio_1", "bio_4"))
    png      <- file.path(d, "cumimp.png")

    res <- run_plot("plot_gf_cumimp.R", c(adaptive, stale, "bio_1,bio_12", png, d))
    expect_false(identical(res$status, 0L))
    expect_match(res$text, "random.qs was fitted on bio_1,bio_4")

    res <- run_plot("plot_gf_cumimp.R", c(adaptive, "NULL", "bio_1,bio_4", png, d))
    expect_false(identical(res$status, 0L))
    expect_match(res$text, "adaptive.qs was fitted on bio_1,bio_12")

    res <- run_plot("plot_gf_cumimp.R", c(adaptive, "NULL", "bio_12,bio_1", png, d))
    expect_identical(res$status, 0L, info = res$text)
    expect_gt(file.size(png), 0)
})

test_that("plot_gf_importance.R refuses a random model on other predictors (178ead)", {
    d <- withr::local_tempdir()
    adaptive <- gf_model_file(d, "adaptive.qs", c("bio_1", "bio_12"))
    stale    <- gf_model_file(d, "random.qs",   c("bio_1", "bio_4"))
    fresh    <- gf_model_file(d, "random_ok.qs", c("bio_12", "bio_1"))
    png      <- file.path(d, "importance.png")

    res <- run_plot("plot_gf_importance.R", c(adaptive, stale, png, d))
    expect_false(identical(res$status, 0L))
    expect_match(res$text, "random.qs was fitted on bio_1,bio_4")

    res <- run_plot("plot_gf_importance.R", c(adaptive, fresh, png, d))
    expect_identical(res$status, 0L, info = res$text)
    expect_gt(file.size(png), 0)
})
