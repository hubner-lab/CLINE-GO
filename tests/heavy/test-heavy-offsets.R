# geometric_offset.R — present and future raster cells paired by ID (2c9c67). Heavy tier:
# the script attaches LEA. Same contract as the quick tier's test-id_binding.R: the future
# table permuted must give the unpermuted output byte for byte.

test_that("geometric_offset.R pairs present and future cells by ID", {
    skip_if_not(dir.exists(SCRIPTS), "scripts/ not mounted")
    d <- withr::local_tempdir()
    w <- fx_offset_world(d)
    run <- function(tag, all_fut) {
        o <- file.path(d, paste0(tag, c("_site.tsv", "_map.tsv", "_offset.tif", "_imp.png",
                                        "_diag.tsv")))
        res <- run_wrapper("geometric_offset.R",
                           c(w$lfmm, w$vcfsnp, w$removed, w$snps, w$site_pres, w$site_fut,
                             w$all_pres, all_fut, w$raster, w$meta, "bio_1,bio_12", "2", "TRUE",
                             o[1], o[2], o[3], o[4], "s1", o[5]))
        list(res = res, site = o[1], map = o[2])
    }
    base <- run("base", w$all_fut)
    expect_identical(base$res$status, 0L, info = base$res$output)
    shuffled <- fx_reorder_rows(w$all_fut, c(51:100, 1:50), file.path(d, "fut_shuffled.tsv"))
    perm <- run("perm", shuffled)
    expect_identical(perm$res$status, 0L, info = perm$res$output)
    expect_identical(readLines(perm$map), readLines(base$map))
    expect_identical(readLines(perm$site), readLines(base$site))
})

# The geometric engine (scripts/R/lib/offset_engines.R) that forward/reverse offset and the
# random-SNP null project from: one LFMM2 fit's effects, a candidate subset of them, and the
# training-site standardisation must give genetic.gap()'s offset for any pair of tables.
test_that("go_fit_effects() and go_offset_rows() reproduce LEA::genetic.gap()", {
    d <- withr::local_tempdir()
    w <- fx_offset_world(d)
    geno <- as.matrix(data.table::fread(w$lfmm, header = FALSE))
    env  <- as.matrix(data.table::fread(w$site_pres)[, .(bio_1, bio_12)])
    fut  <- as.matrix(data.table::fread(w$site_fut)[, .(bio_1, bio_12)])
    for (scale in c(TRUE, FALSE)) {
        gap <- quiet(LEA::genetic.gap(input = geno, env = env, new.env = env, pred.env = fut,
                                      K = 2, scale = scale, candidate.loci = 1:15))
        fit <- quiet(go_fit_effects(geno, env, 2L, scale))
        expect_identical(dim(fit$effects), c(30L, 2L))
        mine <- go_offset_rows(fit$effects[1:15, , drop = FALSE], go_scale_fn(fit$scaler), env, fut)
        expect_equal(mine, gap$offset, tolerance = 1e-10, info = paste("scale", scale))
    }
})

# With more than one scenario the LFMM2 fit runs once and scenarios 2.. are projected by the
# script's own §7a, not by LEA::genetic.gap(). Scenario 1 still calls genetic.gap() and the
# job stops if the two disagree. Two identical scenarios: the job passes that guard, and
# scenario 2 (the script's projection) carries scenario 1's (genetic.gap()'s) offsets.
test_that("geometric_offset.R projects later scenarios as genetic.gap() does", {
    skip_if_not(dir.exists(SCRIPTS), "scripts/ not mounted")
    d <- withr::local_tempdir()
    w <- fx_offset_world(d)
    for (scale in c("TRUE", "FALSE")) {
        o <- function(s, x) file.path(d, paste0(scale, "_", s, x))
        res <- run_wrapper("geometric_offset.R",
                           c(w$lfmm, w$vcfsnp, w$removed, w$snps, w$site_pres,
                             paste(w$site_fut, w$site_fut, sep = ","),
                             w$all_pres, paste(w$all_fut, w$all_fut, sep = ","),
                             w$raster, w$meta, "bio_1,bio_12", "2", scale,
                             paste(o("s1", "_site.tsv"), o("s2", "_site.tsv"), sep = ","),
                             paste(o("s1", "_map.tsv"),  o("s2", "_map.tsv"),  sep = ","),
                             paste(o("s1", "_offset.tif"), o("s2", "_offset.tif"), sep = ","),
                             o("", "imp.png"), "s1,s2", o("", "diag.tsv")))
        expect_identical(res$status, 0L, info = paste(scale, res$output))
        expect_true(any(grepl("hoisted LFMM2 fit vs LEA::genetic.gap", res$output)),
                    info = "the two-scenario call must take the hoisted path")
        s1 <- data.table::fread(o("s1", "_site.tsv")); s2 <- data.table::fread(o("s2", "_site.tsv"))
        expect_identical(s2[, !"genetic_offset"], s1[, !"genetic_offset"], info = scale)
        expect_gt(sum(is.finite(s1$genetic_offset)), 0)
        expect_equal(s2$genetic_offset, s1$genetic_offset, tolerance = 1e-10, info = scale)
        # The map is the raster as a headerless grid (NA cells empty).
        m1 <- as.matrix(data.table::fread(o("s1", "_map.tsv"), header = FALSE))
        m2 <- as.matrix(data.table::fread(o("s2", "_map.tsv"), header = FALSE))
        expect_identical(is.na(m2), is.na(m1), info = scale)
        expect_gt(sum(!is.na(m1)), 0)
        expect_equal(m2, m1, tolerance = 1e-10, info = scale)
    }
})

# Forward/reverse offset of the geometric offset (offset_forward_reverse.R): the set's rows of
# the set-independent LFMM2 effects (geometric_lfmm_effects.R) must rebuild genetic.gap()'s site
# offsets before anything is searched, and the sample is its own reverse donor.
test_that("offset_forward_reverse.R rebuilds the geometric offset from the LFMM2 effects", {
    skip_if_not(dir.exists(SCRIPTS), "scripts/ not mounted")
    d <- withr::local_tempdir()
    w <- fx_offset_world(d)
    eff <- file.path(d, "lfmm2_effects.qs")
    res <- run_wrapper("geometric_lfmm_effects.R",
                       c(w$lfmm, w$vcfsnp, w$site_pres, "bio_1,bio_12", "2", "TRUE", eff))
    expect_identical(res$status, 0L, info = res$output)
    e <- qs::qread(eff)
    expect_identical(dim(e$effects), c(30L, 2L))
    expect_identical(e$env_samples, sprintf("S%02d", 1:12))

    o <- file.path(d, c("go_site.tsv", "go_map.tsv", "go_offset.tif", "go_imp.png", "go_diag.tsv"))
    res <- run_wrapper("geometric_offset.R",
                       c(w$lfmm, w$vcfsnp, w$removed, w$snps, w$site_pres, w$site_fut,
                         w$all_pres, w$all_fut, w$raster, w$meta, "bio_1,bio_12", "2", "TRUE",
                         o[1], o[2], o[3], o[4], "s1", o[5]))
    expect_identical(res$status, 0L, info = res$output)

    f <- file.path(d, c("fwd.tsv", "rev.tsv", "revmap.tsv", "rev.tif"))
    res <- run_wrapper("offset_forward_reverse.R",
                       c("geometric_offset", eff, "NULL", w$vcfsnp, w$removed, w$snps, "NULL", "0",
                         "NULL", "NULL", "NULL", "bio_1,bio_12", "NULL", w$site_pres, w$site_fut,
                         w$all_pres, w$all_fut, w$raster, w$meta, o[1], "NULL", "s1",
                         f[1], f[2], f[3], f[4]))
    expect_identical(res$status, 0L, info = res$output)
    expect_match(res$output, "local offset rebuilt vs go_site.tsv")
    fwd <- data.table::fread(f[1]); rev <- data.table::fread(f[2])
    stored <- data.table::fread(o[1])
    expect_equal(fwd$local_offset, stored$genetic_offset[match(fwd$sample, stored$sample)],
                 tolerance = 1e-10)
    expect_true(all(rev$reverse_offset <= rev$local_offset * (1 + 1e-9)))
    expect_true(all(fwd$forward_offset <= fwd$local_offset * (1 + 1e-9)))

    # effects fitted on other predictors are refused, not silently projected
    eff1 <- file.path(d, "lfmm2_effects_bio1.qs")
    res <- run_wrapper("geometric_lfmm_effects.R",
                       c(w$lfmm, w$vcfsnp, w$site_pres, "bio_1", "2", "TRUE", eff1))
    expect_identical(res$status, 0L, info = res$output)
    bad <- run_wrapper("offset_forward_reverse.R",
                       c("geometric_offset", eff1, "NULL", w$vcfsnp, w$removed, w$snps, "NULL", "0",
                         "NULL", "NULL", "NULL", "bio_1,bio_12", "NULL", w$site_pres, w$site_fut,
                         w$all_pres, w$all_fut, w$raster, w$meta, o[1], "NULL", "s1",
                         paste0(f[1], ".bad"), paste0(f[2], ".bad"), paste0(f[3], ".bad"),
                         paste0(f[4], ".bad")))
    expect_false(identical(bad$status, 0L))
    expect_match(bad$output, "was fitted on predictors")
})

# The random-SNP null of the geometric offset (offset_random_null.R): each draw is its rows of the
# set-independent LFMM2 effects, so draw 0 must rebuild genetic.gap()'s site offsets and every
# draw is usable; the draws come from draw_random_snp_sets.R.
test_that("offset_random_null.R: the geometric offset's null from the LFMM2 effects", {
    skip_if_not(dir.exists(SCRIPTS), "scripts/ not mounted")
    d <- withr::local_tempdir()
    w <- fx_offset_world(d)
    set <- write_tsv(data.table::data.table(SNPID = c("1:1000", "1:2000", "1:3000", "2:1000", "2:2000")),
                     file.path(d, "set5.tsv"))
    eff <- file.path(d, "lfmm2_effects.qs")
    res <- run_wrapper("geometric_lfmm_effects.R",
                       c(w$lfmm, w$vcfsnp, w$site_pres, "bio_1,bio_12", "2", "TRUE", eff))
    expect_identical(res$status, 0L, info = res$output)
    o <- file.path(d, c("go_site.tsv", "go_map.tsv", "go_offset.tif", "go_imp.png", "go_diag.tsv"))
    res <- run_wrapper("geometric_offset.R",
                       c(w$lfmm, w$vcfsnp, w$removed, set, w$site_pres, w$site_fut,
                         w$all_pres, w$all_fut, w$raster, w$meta, "bio_1,bio_12", "2", "TRUE",
                         o[1], o[2], o[3], o[4], "s1", o[5]))
    expect_identical(res$status, 0L, info = res$output)
    draws <- file.path(d, "draws.tsv")
    res <- run_wrapper("draw_random_snp_sets.R", c(set, w$vcfsnp, w$removed, "6", "3", draws))
    expect_identical(res$status, 0L, info = res$output)

    out <- file.path(d, c("null_sites.tsv", "null.tsv", "null_summary.tsv"))
    res <- run_wrapper("offset_random_null.R",
                       c("geometric_offset", eff, "NULL", w$vcfsnp, w$removed, set, "NULL", "0",
                         "NULL", "NULL", "NULL", "bio_1,bio_12", "NULL", "NULL", "NULL", "NULL",
                         "NULL", w$site_pres, w$site_fut, "NULL", "NULL", "NULL", w$meta, o[1],
                         draws, "2", "s1", out[1], out[2], out[3]))
    expect_identical(res$status, 0L, info = res$output)
    expect_match(res$output, "local offset rebuilt vs go_site.tsv")
    per <- data.table::fread(out[2]); smry <- data.table::fread(out[3])
    sites <- data.table::fread(out[1], colClasses = c(site = "character"))
    expect_identical(per$status, rep("ok", 6))
    expect_identical(smry$n_usable, 6L)
    stored <- data.table::fread(o[1], colClasses = c(site = "character"))
    expect_equal(sites[draw == 0][order(site), offset],
                 stored[, .(m = mean(genetic_offset)), keyby = site]$m)
    expect_equal(smry$loo_p, (1 + sum(per$tau_b_loo <= smry$tau_b_consensus)) / 7)
    # draw 1 is its own rows of the effects: the same offset genetic.gap() gives that set
    dr <- data.table::fread(draws, colClasses = c(SNPID = "character"))
    set1 <- write_tsv(dr[draw == 1, .(SNPID)], file.path(d, "set_draw1.tsv"))
    o1 <- file.path(d, c("d1_site.tsv", "d1_map.tsv", "d1_offset.tif", "d1_imp.png", "d1_diag.tsv"))
    res <- run_wrapper("geometric_offset.R",
                       c(w$lfmm, w$vcfsnp, w$removed, set1, w$site_pres, w$site_fut,
                         w$all_pres, w$all_fut, w$raster, w$meta, "bio_1,bio_12", "2", "TRUE",
                         o1[1], o1[2], o1[3], o1[4], "s1", o1[5]))
    expect_identical(res$status, 0L, info = res$output)
    gap1 <- data.table::fread(o1[1], colClasses = c(site = "character"))
    expect_equal(sites[draw == 1][order(site), offset],
                 gap1[, .(m = mean(genetic_offset)), keyby = site]$m, tolerance = 1e-10)
})
