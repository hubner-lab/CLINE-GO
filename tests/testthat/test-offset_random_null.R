# The random-SNP null end to end on the offset world (tests/lib/wrapper_harness.R), quick tier:
# draw_random_snp_sets.R, then offset_random_null.R for Gradient Forest and the RDA offset
# (gradientForest and vegan are in the image). The geometric offset needs LEA for its effects and
# is in tests/heavy/test-heavy-offsets.R.
#
# Pinned: draws exclude the set and hold its usable size, one seed each; the job rebuilds the
# candidate's local offset and stops on a stored table that disagrees, on draws from another
# matrix and on draws of another size; draw 0 of the site table is the stored candidate; every
# draw gets a status and only `ok` ones enter the statistics; parallel fits give the same tables
# as serial ones.

source(file.path(getOption("clinego.repo_root", "/pipeline"),
                 "tests", "lib", "wrapper_harness.R"))

expect_ok <- function(res) expect_identical(res$status, 0L, info = res$output)

# The set: three SNPs that follow bio_1 (columns 1-3) and two that do not (16-17), so random draws
# from the other 25 columns sometimes hold climate-following SNPs and sometimes not.
null_world <- function(d) {
    w <- fx_offset_world(d)
    set <- file.path(d, "set5.tsv")
    write_tsv(data.table::data.table(SNPID = c("1:1000", "1:2000", "1:3000", "2:1000", "2:2000")), set)
    w$set <- set
    w
}

run_draws <- function(d, w, n = "4", seed = "11", out = file.path(d, "draws.tsv")) {
    res <- run_wrapper("draw_random_snp_sets.R", c(w$set, w$vcfsnp, w$removed, n, seed, out))
    list(res = res, path = out)
}

# The 30 positions of offset_random_null.R; `x` fills the method-specific ones.
null_args <- function(w, method, local, draws, out, x = list(), threads = "1") {
    get <- function(k, default = "NULL") if (is.null(x[[k]])) default else x[[k]]
    c(method, get("model"), get("lfmm"), w$vcfsnp, w$removed, w$set, get("diag"), "0", "NULL",
      "NULL", "NULL", "bio_1,bio_12", get("extrap"), get("ntree"), get("cor"), "NULL", "NULL",
      w$site_pres, get("fut_site"), get("all_pres"), get("all_fut"), get("raster"), w$meta, local,
      draws, threads, "s1", out$sites, out$draws, out$summary)
}

null_out <- function(d, tag) {
    o <- file.path(d, paste0(tag, c("_null_sites.tsv", "_null.tsv", "_null_summary.tsv")))
    list(sites = o[1], draws = o[2], summary = o[3])
}

read_sites <- function(p) data.table::fread(p, colClasses = c(site = "character"))

check_null_tables <- function(out, stored_site, n_draws = 4L) {
    sites <- read_sites(out$sites); per <- data.table::fread(out$draws); smry <- data.table::fread(out$summary)
    expect_named(per, c("draw", "seed", "n_snps", "status", "tau_b", "tau_b_p", "tau_b_loo"))
    expect_named(smry, c("n_draws", "n_usable", "n_snps", "n_sites", "tau_b_consensus", "loo_p",
                         "tau_b_loo_median", "tau_b_median"))
    expect_identical(per$draw, seq_len(n_draws))
    expect_identical(per$seed, 10L + seq_len(n_draws))
    expect_true(all(per$n_snps == 5L))
    expect_true(all(per$status %in% c("ok", "empty_forest", "too_few_snps", "no_constrained_axis",
                                      "no_offset", "constant_offset")))
    expect_identical(smry$n_draws, n_draws)
    expect_identical(smry$n_usable, sum(per$status == "ok"))
    expect_identical(smry$n_sites, 4L)
    # draw 0 is the stored candidate's site means
    st <- read_sites(stored_site)
    want <- st[, .(offset = mean(genetic_offset)), keyby = site]
    expect_equal(sites[draw == 0][order(site), offset], want$offset)
    # only usable draws carry statistics and site rows
    expect_identical(sort(unique(sites[draw > 0, draw])), per[status == "ok", draw])
    expect_true(all(is.na(per[status != "ok", tau_b])))
    expect_true(all(abs(per[status == "ok", tau_b]) <= 1))
    if (smry$n_usable >= 2) {
        expect_true(smry$loo_p > 0 && smry$loo_p <= 1)
        expect_equal(smry$loo_p,
                     (1 + sum(per[status == "ok", tau_b_loo] <= smry$tau_b_consensus)) / (1 + smry$n_usable))
    }
    list(sites = sites, per = per, smry = smry)
}

test_that("draws: the set's usable size, outside the set, one seed per draw", {
    d <- withr::local_tempdir()
    w <- null_world(d)
    x <- run_draws(d, w)
    expect_ok(x$res)
    dr <- data.table::fread(x$path, colClasses = c(SNPID = "character"))
    expect_named(dr, c("draw", "seed", "column", "SNPID"))
    expect_identical(dr[, .N, by = draw]$N, rep(5L, 4))
    expect_identical(unique(dr$seed), 11:14)
    expect_false(any(dr$column %in% c(1L, 2L, 3L, 16L, 17L)))
    ids <- snp_ids_as_text(w$vcfsnp)
    expect_identical(dr$SNPID, ids[dr$column])
    again <- run_draws(d, w, out = file.path(d, "draws2.tsv"))
    expect_identical(readLines(again$path), readLines(x$path))
    # a pool smaller than the set stops
    big <- file.path(d, "set28.tsv")
    write_tsv(data.table::data.table(SNPID = ids[1:28]), big)
    bad <- run_wrapper("draw_random_snp_sets.R", c(big, w$vcfsnp, w$removed, "2", "1",
                                                   file.path(d, "bad.tsv")))
    expect_false(identical(bad$status, 0L))
    expect_match(bad$output, "fewer than the set")
})

test_that("draws: written in the pipeline's layout, the set's earlier n/seed folders are removed", {
    d <- withr::local_tempdir()
    w <- null_world(d)
    set_dir <- file.path(d, "random_sets", "set5")
    old <- file.path(set_dir, "n3_seed1")
    dir.create(old, recursive = TRUE)
    writeLines(c("draw\tseed\tcolumn\tSNPID", "1\t1\t4\t1:4000"), file.path(old, "draws.tsv"))
    dir.create(file.path(set_dir, "keep_dir"))
    writeLines("x", file.path(set_dir, "keep.txt"))
    x <- run_draws(d, w, out = file.path(set_dir, "n4_seed11", "draws.tsv"))
    expect_ok(x$res)
    expect_match(x$res$output, "removed the draws of an earlier n or seed", fixed = TRUE)
    expect_identical(data.table::fread(x$path)[, .N, by = draw]$N, rep(5L, 4))
    expect_false(dir.exists(old))
    expect_true(dir.exists(file.path(set_dir, "keep_dir")))
    expect_true(file.exists(file.path(set_dir, "keep.txt")))
    expect_setequal(list.files(set_dir), c("n4_seed11", "keep_dir", "keep.txt"))
})

test_that("Gradient Forest: forests refitted per draw, the candidate from its own model", {
    d <- withr::local_tempdir()
    w <- null_world(d)
    model <- file.path(d, "gf.qs")
    expect_ok(run_wrapper("gradient_forest_model.R",
                          c(w$lfmm, w$set, w$vcfsnp, w$removed, w$meta, w$site_pres, "bio_1,bio_12",
                            "100", "0.5", "without", "adaptive", model, "NULL", "NULL")))
    o <- file.path(d, c("gf_offset.tif", "gf_map.tsv", "gf_site.tsv", "gf_diag.tsv"))
    expect_ok(run_wrapper("gradient_forest_offset.R",
                          c(model, "bio_1,bio_12", w$all_fut, w$all_pres, w$raster, w$meta,
                            o[1], o[2], o[3], "s1", "TRUE", o[4])))
    x <- run_draws(d, w)
    expect_ok(x$res)
    gf_x <- list(model = model, lfmm = w$lfmm, extrap = "TRUE", ntree = "100", cor = "0.5",
                 all_pres = w$all_pres, all_fut = w$all_fut, raster = w$raster)
    serial <- null_out(d, "gf1")
    res <- run_wrapper("offset_random_null.R",
                       null_args(w, "gradient_forest", o[3], x$path, serial, gf_x, threads = "1"))
    expect_ok(res)
    expect_match(res$output, "local offset rebuilt vs gf_site.tsv: max relative difference")
    tabs <- check_null_tables(serial, o[3])
    # each draw's forest takes its own seed: two workers give the serial tables byte for byte
    parallel <- null_out(d, "gf2")
    expect_ok(run_wrapper("offset_random_null.R",
                          null_args(w, "gradient_forest", o[3], x$path, parallel, gf_x, threads = "2")))
    for (k in c("sites", "draws", "summary")) {
        expect_identical(readLines(parallel[[k]]), readLines(serial[[k]]), info = k)
    }

    # a stored local offset the model does not reproduce stops the job
    stale <- read_sites(o[3])[, genetic_offset := genetic_offset * 1.01]
    stale_path <- file.path(d, "stale_site.tsv")
    data.table::fwrite(stale, stale_path, sep = "\t")
    bad <- run_wrapper("offset_random_null.R",
                       null_args(w, "gradient_forest", stale_path, x$path, null_out(d, "stale"), gf_x))
    expect_false(identical(bad$status, 0L))
    expect_match(bad$output, "differs from")
})

test_that("the RDA offset: refits with the candidate's axis count; stale draws stop", {
    d <- withr::local_tempdir()
    w <- null_world(d)
    o <- file.path(d, c("rda_site.tsv", "rda_map.tsv", "rda_offset.tif", "rda_imp.png", "rda_diag.tsv"))
    expect_ok(run_wrapper("rda_offset.R",
                          c(w$lfmm, w$vcfsnp, w$removed, w$set, w$site_pres, w$site_fut,
                            w$all_pres, w$all_fut, w$raster, w$meta, "bio_1,bio_12", "2", "0.05",
                            "99", "0", "NULL", "NULL", "NULL", "42", "1",
                            o[1], o[2], o[3], o[4], o[5], file.path(d, "rda_plots"), "s1")))
    x <- run_draws(d, w)
    expect_ok(x$res)
    rda_x <- list(lfmm = w$lfmm, diag = o[5], fut_site = w$site_fut)
    out <- null_out(d, "rda")
    res <- run_wrapper("offset_random_null.R", null_args(w, "rda_offset", o[1], x$path, out, rda_x))
    expect_ok(res)
    expect_match(res$output, "K=2 axes")
    tabs <- check_null_tables(out, o[1])
    expect_identical(tabs$smry$n_usable, 4L)   # every draw of 5 variable SNPs fits an RDA

    # draws whose labels no longer match the matrix
    dr <- data.table::fread(x$path, colClasses = c(SNPID = "character"))
    moved <- data.table::copy(dr)[, SNPID := paste0(SNPID, "0")]
    moved_path <- file.path(d, "moved.tsv")
    data.table::fwrite(moved, moved_path, sep = "\t")
    bad <- run_wrapper("offset_random_null.R", null_args(w, "rda_offset", o[1], moved_path,
                                                         null_out(d, "moved"), rda_x))
    expect_false(identical(bad$status, 0L))
    expect_match(bad$output, "drawn from another matrix")
    # draws of another size than the set
    short_path <- file.path(d, "short.tsv")
    data.table::fwrite(dr[, .SD[-1], by = draw], short_path, sep = "\t")
    bad <- run_wrapper("offset_random_null.R", null_args(w, "rda_offset", o[1], short_path,
                                                         null_out(d, "short"), rda_x))
    expect_false(identical(bad$status, 0L))
    expect_match(bad$output, "rerun random_snp_draws")
    # an argument list that is not the 30-position contract is refused
    short_args <- run_wrapper("offset_random_null.R", c("rda_offset", "NULL"))
    expect_false(identical(short_args$status, 0L))
    expect_match(short_args$output, "expected 30 arguments")
})

test_that("a spatial Gradient Forest (dbMEM predictors): forward/reverse and the null run", {
    d <- withr::local_tempdir()
    w <- null_world(d)
    # stand-ins for the climate module's dbMEM vectors and forward selection, keyed by sample
    meta <- data.table::fread(w$meta, colClasses = c(site = "character", sample = "character"))
    dbmem <- write_tsv(data.table::data.table(sample = meta$sample,
                                              MEM1 = as.numeric(scale(meta$longitude)),
                                              MEM2 = as.numeric(scale(meta$latitude))),
                       file.path(d, "dbmem_vectors.tsv"))
    sel <- write_tsv(data.table::data.table(mem = c("MEM1", "MEM2"), selected = c(TRUE, FALSE)),
                     file.path(d, "dbmem_selected.tsv"))
    model <- file.path(d, "gf_spatial.qs")
    expect_ok(run_wrapper("gradient_forest_model.R",
                          c(w$lfmm, w$set, w$vcfsnp, w$removed, w$meta, w$site_pres, "bio_1,bio_12",
                            "100", "0.5", "with", "adaptive", model, dbmem, sel)))
    o <- file.path(d, c("sp_offset.tif", "sp_map.tsv", "sp_site.tsv", "sp_diag.tsv"))
    expect_ok(run_wrapper("gradient_forest_offset.R",
                          c(model, "bio_1,bio_12", w$all_fut, w$all_pres, w$raster, w$meta,
                            o[1], o[2], o[3], "s1", "TRUE", o[4])))
    # forward/reverse read the spatial model as they read any other
    fr <- file.path(d, c("sp_fwd.tsv", "sp_rev.tsv", "sp_revmap.tsv", "sp_rev.tif"))
    res <- run_wrapper("offset_forward_reverse.R",
                       c("gradient_forest", model, "NULL", "NULL", "NULL", "NULL", "NULL", "0", "NULL",
                         "NULL", "NULL", "bio_1,bio_12", "TRUE", w$site_pres, w$site_fut, w$all_pres,
                         w$all_fut, w$raster, w$meta, o[3], "NULL", "s1", fr[1], fr[2], fr[3], fr[4]))
    expect_ok(res)
    expect_match(res$output, "local offset rebuilt vs sp_site.tsv")
    # the null refits every draw with the same dbMEM predictors
    x <- run_draws(d, w)
    expect_ok(x$res)
    out <- null_out(d, "sp")
    a <- null_args(w, "gradient_forest", o[3], x$path, out,
                   list(model = model, lfmm = w$lfmm, extrap = "TRUE", ntree = "100", cor = "0.5",
                        all_pres = w$all_pres, all_fut = w$all_fut, raster = w$raster))
    a[16] <- dbmem
    a[17] <- sel
    res <- run_wrapper("offset_random_null.R", a)
    expect_ok(res)
    expect_match(res$output, "local offset rebuilt vs sp_site.tsv")
    check_null_tables(out, o[3])
})
