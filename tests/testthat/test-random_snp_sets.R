# Random SNP sets of a candidate set's size (scripts/R/lib/random_snp_sets.R): the pool, the
# matched size, plain uniform draws under seed + d - 1, and the text labels they are stored with.

test_that("the pool is every usable column outside the set; the size is the set's usable columns", {
    ids <- c("1:10", "1:20", "1:30", "2:10", "2:20", "2:30")
    p <- random_set_pool(ids, removed = c("2:10", "1:20"), set_ids = c("1:10", "1:20", "9:99"))
    expect_identical(p$pool, c(3L, 5L, 6L))     # 1:30, 2:20, 2:30
    expect_identical(p$size, 1L)                # 1:20 is removed, 9:99 is not in the matrix
})

test_that("draw d is set.seed(seed + d - 1) and a sorted sample of the pool", {
    pool <- c(2L, 5L, 7L, 8L, 11L, 13L, 20L, 21L)
    d <- draw_random_snp_columns(pool, size = 3L, n = 4L, seed = 100L)
    expect_named(d, c("draw", "seed", "column"))
    expect_identical(d$draw, rep(1:4, each = 3L))
    expect_identical(unique(d$seed), 100:103)
    for (k in 1:4) {
        set.seed(99L + k)
        want <- sort(pool[sample.int(length(pool), 3L)])
        expect_identical(d[draw == k, column], want)
    }
    expect_true(all(d$column %in% pool))
    expect_false(any(duplicated(d[, .(draw, column)])))
    # reproducible, and any draw can be rebuilt alone
    expect_identical(as.list(draw_random_snp_columns(pool, 3L, 4L, 100L)), as.list(d))
    expect_identical(draw_random_snp_columns(pool, 3L, 1L, 102L)$column, d[draw == 3, column])
})

test_that("a one-column pool is drawn from, not read as 1:x (the sample() trap)", {
    d <- draw_random_snp_columns(17L, size = 1L, n = 2L, seed = 1L)
    expect_identical(d$column, c(17L, 17L))
})

test_that("a pool smaller than the set, or a set with nothing to match, stops", {
    expect_error(draw_random_snp_columns(1:3, size = 4L, n = 2L, seed = 1L), "fewer than the set")
    expect_error(draw_random_snp_columns(1:3, size = 0L, n = 2L, seed = 1L), "no usable SNP")
})

test_that("one draws folder per set: the earlier n/seed folders go, nothing else does", {
    d <- withr::local_tempdir()
    set_dir <- file.path(d, "random_sets", "gea.default")
    mk <- function(...) { p <- file.path(set_dir, ...); dir.create(p, recursive = TRUE); p }
    old1 <- mk("n3_seed1"); writeLines("draw", file.path(old1, "draws.tsv"))
    old2 <- mk("n20_seed7")
    own  <- mk("n5_seed1"); out <- file.path(own, "draws.tsv"); writeLines("draw", out)
    keep_dirs <- c(mk("n5_seed1_old"), mk("xn3_seed1"), mk("notes"))
    file.create(file.path(set_dir, c("n9_seed9", "readme.txt")))   # files, never removed
    removed <- prune_earlier_draws(out)
    expect_setequal(removed, c(old1, old2))
    expect_false(any(dir.exists(c(old1, old2))))
    expect_true(file.exists(out))
    expect_true(all(dir.exists(keep_dirs)))
    expect_true(all(file.exists(file.path(set_dir, c("n9_seed9", "readme.txt")))))
    # the only folder left of the pattern is the current one: a second call removes nothing
    expect_identical(prune_earlier_draws(out), character(0))
})

test_that("an output outside an n<N>_seed<S> folder prunes nothing", {
    d <- withr::local_tempdir()
    sib <- file.path(d, "n3_seed1")
    dir.create(sib)
    dir.create(file.path(d, "results"))
    expect_identical(prune_earlier_draws(file.path(d, "results", "draws.tsv")), character(0))
    expect_identical(prune_earlier_draws(file.path(d, "draws.tsv")), character(0))
    expect_true(dir.exists(sib))
})

test_that("labels keep the chromosome as text; an empty list has none", {
    d <- withr::local_tempdir()
    f <- file.path(d, "geno.vcfsnp")
    writeLines(c("01 1000 snp1 A G . . PR GT ", "2H 50 snp2 A G . . PR GT "), f)
    expect_identical(snp_ids_as_text(f), c("01:1000", "2H:50"))
    empty <- file.path(d, "geno.removed")
    file.create(empty)
    expect_identical(snp_ids_as_text(empty), character(0))
})
