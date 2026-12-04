# Random SNP sets of a candidate set's size (Maladaptation.random_sets): the null its genetic
# offset is compared against (scripts/offset_random_null.R). Láruson et al. (2022) found Gradient
# Forest offsets performed similarly with all loci and with the causal loci only, which motivates
# comparing a candidate set with size-matched sets that are not candidates.
#
# A plain uniform draw: no matching on allele frequency, LD or genomic position (the limits are
# documented in docs/maladaptation_methods.md). The pool is the rule of the manuscript's
# random_sets.R: every column of the imputed matrix outside the set and outside the .removed list.
# Draws are matrix COLUMNS (positions in the .vcfsnp), so every offset method reads the same SNPs
# whatever chromosome-name convention its own script applies to the set's SNPIDs.
#
# Like every lib under scripts/R/lib, this file attaches no package.

#' chr:pos of every line of a .vcfsnp (or .removed) file, the chromosome read as TEXT (a
#' zero-padded "01" stays "01", as the sets write it): the labels the draws are stored and
#' checked with. An empty file gives none.
snp_ids_as_text <- function(path) {
  if (file.size(path) == 0) return(character(0))
  v <- data.table::fread(path, header = FALSE, select = 1:2, colClasses = list(character = 1))
  paste0(v[[1]], ':', v[[2]])
}

#' The pool and the size of a set's draws.
#'
#' @param snp_ids  chr:pos of every matrix column, in matrix order.
#' @param removed  chr:pos of the .removed list (never drawn, never counted).
#' @param set_ids  the set's SNPIDs.
#' @return list(pool = the columns outside the set and the removed list, size = the set's own
#'   usable columns: what offset_set_columns() gives every offset script).
random_set_pool <- function(snp_ids, removed, set_ids) {
  usable <- !snp_ids %in% removed
  list(pool = which(usable & !snp_ids %in% set_ids),
       size = sum(usable & snp_ids %in% set_ids))
}

#' `n` draws of `size` columns from `pool`, draw d under set.seed(seed + d - 1) (the convention
#' of LDdecay.background_draws), each draw sorted into matrix order (chromosome, position).
#' Any one draw can be rebuilt alone from its seed.
#'
#' @return data.table(draw, seed, column), `size` rows per draw.
draw_random_snp_columns <- function(pool, size, n, seed) {
  if (length(size) != 1L || is.na(size) || size < 1L) {
    stop("draw_random_snp_columns(): the set has no usable SNP to match")
  }
  if (length(n) != 1L || is.na(n) || n < 1L) stop("draw_random_snp_columns(): n must be >= 1")
  if (length(pool) < size) {
    stop(sprintf("the pool holds %d SNP(s) outside the set, fewer than the set's %d", length(pool), size))
  }
  data.table::rbindlist(lapply(seq_len(n), function(d) {
    s <- seed + d - 1L
    set.seed(s)
    # index into pool, never sample(pool, ...): sample() of a single number draws from 1:x
    data.table::data.table(draw = d, seed = as.integer(s),
                           column = sort(pool[sample.int(length(pool), size)]))
  }))
}

#' Keep one draws folder per set. The draws live at random_sets/<set>/n<N>_seed<S>/draws.tsv: n and
#' seed are in the path so that a new n or seed is a missing file even under --rerun-triggers
#' mtime. A folder left from an earlier n or seed breaks that on the way back: its draws.tsv is
#' older than the null tables (fixed names), so returning to that n or seed would schedule nothing
#' and the null tables would keep the later draws' result. Once `out` is written, the set's other
#' n<N>_seed<S> folders therefore go, and a return to any of them is a missing file again.
#'
#' Only when `out`'s own folder is named n<N>_seed<S> (any other output path, e.g. a test's, is
#' left alone), and only sibling DIRECTORIES named that way: nothing else in the set's folder is
#' touched. Stops when a folder cannot be removed.
#'
#' @param out the draws.tsv just written.
#' @return the removed folders' paths, character(0) when there were none.
prune_earlier_draws <- function(out) {
  pattern <- "^n[0-9]+_seed[0-9]+$"
  own <- basename(dirname(out))
  if (!grepl(pattern, own)) return(character(0))
  set_dir <- dirname(dirname(out))
  siblings <- list.dirs(set_dir, full.names = FALSE, recursive = FALSE)
  stale <- file.path(set_dir, setdiff(siblings[grepl(pattern, siblings)], own))
  for (p in stale) {
    unlink(p, recursive = TRUE, expand = FALSE)
    if (dir.exists(p)) stop("could not remove the earlier draws folder ", p)
  }
  stale
}
