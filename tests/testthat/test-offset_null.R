# The random-SNP null's statistics (scripts/R/lib/offset_null.R), checked against the code they
# were promoted from: loo_dist() of manuscript/trifolium/.../build_paper_pack.R, copied here
# verbatim so the comparison does not depend on the manuscript tree.

tau <- function(a, b) cor(a, b, method = "kendall")
loo_dist <- function(draws, adaptive) {   # draws: draw, site, offset; adaptive: site, offset
    rk <- dcast(draws[, .(draw, site, r = frank(offset)), by = draw][, .(draw, site, r)], draw ~ site, value.var = "r")
    M <- as.matrix(rk[, -1]); tot <- colSums(M); n <- nrow(M)
    loo <- vapply(seq_len(n), function(i) tau(M[i, ], (tot - M[i, ]) / (n - 1)), 0)
    a <- adaptive[match(colnames(M), site), offset]
    list(loo = loo, adaptive = tau(a, tot / n))
}

test_that("site means skip missing samples; a site with none is NA", {
    m <- offset_site_means(c("B", "A", "A", "C", "B"), c(2, 1, 3, NA, NA))
    expect_identical(names(m), c("A", "B", "C"))
    expect_equal(unname(m), c(2, 2, NA))
})

test_that("leave-one-out tau-b and the candidate's consensus tau-b match loo_dist()", {
    set.seed(5)
    sites <- sprintf("s%02d", 1:12)
    n <- 9
    draws <- matrix(round(runif(12 * n), 1), nrow = 12, dimnames = list(sites, NULL))  # ties in it
    candidate <- round(runif(12), 2)
    st <- null_rank_agreement(draws, candidate)
    long <- data.table::data.table(draw = rep(seq_len(n), each = 12), site = rep(sites, n),
                                   offset = as.vector(draws))
    ref <- loo_dist(long, data.table::data.table(site = sites, offset = candidate))
    expect_equal(st$tau_b_loo, ref$loo)
    expect_equal(st$consensus, ref$adaptive)
    expect_equal(st$loo_p, (1 + sum(ref$loo <= ref$adaptive)) / (1 + n))
    expect_equal(st$tau_b, vapply(seq_len(n), function(i) tau(draws[, i], candidate), 0))
    expect_equal(st$tau_b_p, vapply(seq_len(n), function(i) suppressWarnings(
        cor.test(draws[, i], candidate, method = "kendall")$p.value), 0))
})

test_that("a candidate ordering sites against the random consensus gets a small p", {
    set.seed(8)
    base <- 1:15
    draws <- sapply(1:19, function(i) base + rnorm(15, 0, 2))   # random sets agree with each other
    st <- null_rank_agreement(draws, rev(base))                   # the candidate reverses them
    expect_lt(st$consensus, -0.5)
    expect_equal(st$loo_p, 1 / 20)                                # below every draw
    st_same <- null_rank_agreement(draws, base)
    expect_gt(st_same$loo_p, 0.5)
})

test_that("below two draws there is no leave-one-out; a constant side has no tau", {
    one <- null_rank_agreement(matrix(c(3, 1, 2), ncol = 1), c(1, 2, 3))
    expect_identical(one$tau_b_loo, NA_real_)
    expect_identical(one$loo_p, NA_real_)
    expect_equal(one$tau_b, tau(c(3, 1, 2), c(1, 2, 3)))
    flat <- null_rank_agreement(cbind(c(1, 2, 3), c(5, 5, 5)), c(1, 2, 3))
    expect_identical(flat$tau_b[2], NA_real_)
    none <- null_rank_agreement(matrix(numeric(0), nrow = 3, ncol = 0), c(1, 2, 3))
    expect_length(none$tau_b, 0L)
    expect_identical(none$consensus, NA_real_)
})
