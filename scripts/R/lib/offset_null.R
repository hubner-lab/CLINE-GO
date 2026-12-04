# The random-SNP null of a genetic offset (Maladaptation.random_sets; scripts/offset_random_null.R):
# does the candidate set order the sites as random sets of its size do?
#
# Promoted from the Trifolium manuscript's build_paper_pack.R (loo_dist()), where the same test
# compared the adaptive set with random 27-SNP sets: each random draw is set against the consensus
# of the OTHER draws (leave-one-out), giving the spread of agreement among random sets, and the
# candidate is set against the consensus of all draws. A candidate that agrees with the random
# consensus less than random draws agree with each other orders the sites differently from random
# SNPs: the empirical p is small.
#
# Like every lib under scripts/R/lib, this file attaches no package.

#' Site means of per-sample offsets, one row per sample with its site (genetic_offset_site.tsv):
#' missing samples skipped, a site without any offset is NA. Named by site, sorted by site.
offset_site_means <- function(site, offset) {
  stopifnot(length(site) == length(offset))
  site <- as.character(site)
  s <- sort(unique(site))
  m <- vapply(s, function(x) {
    v <- offset[site == x & !is.na(offset)]
    if (length(v)) mean(v) else NA_real_
  }, numeric(1))
  stats::setNames(m, s)
}

#' Kendall tau-b, as cor() computes it (ties handled); NA when either side is constant.
.null_tau <- function(a, b) {
  if (stats::sd(a) == 0 || stats::sd(b) == 0) return(NA_real_)
  stats::cor(a, b, method = "kendall")
}

#' Rank agreement between a candidate's site offsets and random draws'.
#'
#' @param draws      sites x N matrix of site offsets, one column per usable draw, no NA.
#' @param candidate  the candidate's site offsets, in the rows' order, no NA.
#' @return list:
#'   tau_b      per draw: Kendall tau-b with the candidate;
#'   tau_b_p    per draw: its two-sided p (cor.test(method = "kendall"));
#'   tau_b_loo  per draw: tau-b with the mean rank of the OTHER draws (NA below 2 draws);
#'   consensus  the candidate's tau-b with the mean rank of all draws;
#'   loo_p      (1 + #(tau_b_loo <= consensus)) / (1 + N), NA below 2 draws.
#'   Ranks are average ranks within each draw (data.table::frank's default), as loo_dist() took.
null_rank_agreement <- function(draws, candidate) {
  draws <- as.matrix(draws)
  stopifnot(nrow(draws) == length(candidate), !anyNA(draws), !anyNA(candidate))
  n <- ncol(draws)
  if (n == 0L) {
    return(list(tau_b = numeric(0), tau_b_p = numeric(0), tau_b_loo = numeric(0),
                consensus = NA_real_, loo_p = NA_real_))
  }
  ranks <- apply(draws, 2, data.table::frank)
  ranks <- matrix(ranks, nrow = nrow(draws))
  total <- rowSums(ranks)
  tau_b <- vapply(seq_len(n), function(i) .null_tau(draws[, i], candidate), numeric(1))
  tau_b_p <- vapply(seq_len(n), function(i) {
    if (is.na(tau_b[i])) return(NA_real_)
    suppressWarnings(stats::cor.test(draws[, i], candidate, method = "kendall")$p.value)
  }, numeric(1))
  if (n < 2L) {
    return(list(tau_b = tau_b, tau_b_p = tau_b_p, tau_b_loo = NA_real_,
                consensus = .null_tau(candidate, total / n), loo_p = NA_real_))
  }
  tau_b_loo <- vapply(seq_len(n), function(i) .null_tau(ranks[, i], (total - ranks[, i]) / (n - 1)),
                      numeric(1))
  consensus <- .null_tau(candidate, total / n)
  loo_p <- if (is.na(consensus) || anyNA(tau_b_loo)) NA_real_ else
    (1 + sum(tau_b_loo <= consensus)) / (1 + n)
  list(tau_b = tau_b, tau_b_p = tau_b_p, tau_b_loo = tau_b_loo, consensus = consensus,
       loo_p = loo_p)
}
