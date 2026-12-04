#!/usr/bin/env Rscript
# Random SNP sets of one stored set's size (Maladaptation.random_sets): the draws that every
# offset method's random-SNP null reads (scripts/offset_random_null.R). Plain uniform draws, no
# allele-frequency or LD matching, from the imputed matrix's columns outside the set and outside
# the .removed list; draw d under set.seed(SEED + d - 1) (scripts/R/lib/random_snp_sets.R). The
# draws are written outside the SNP-set store, so `Maladaptation.snp_sets: all`, the app's set
# picker and snp_sets_summary.tsv never take them for sets. Once the table is written, the set's
# draws from an earlier n or seed (its other n<N>_seed<S> folders) are removed, so that returning to
# one of them redraws under --rerun-triggers mtime too (prune_earlier_draws()).
#
# Arg order (6 positional):
#  1 SIGSNPS  the set's selected_snps.tsv
#  2 VCFSNP   the imputed matrix's .vcfsnp (W['vcfsnp_imp_full']: the FILTERED matrix's labels)
#  3 REMOVED  the .removed list
#  4 N        number of draws (>= 1)
#  5 SEED     the seed of draw 1
#  6 OUT      draws.tsv: draw, seed, column (1-based column of the matrix), SNPID

suppressPackageStartupMessages(library(data.table))
source("/pipeline/scripts/R/lib/random_snp_sets.R")   # random_set_pool(), draw_random_snp_columns(),
                                                      # prune_earlier_draws()

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6) stop("draw_random_snp_sets.R: expected 6 arguments, got ", length(args))
SIGSNPS <- args[1]
VCFSNP  <- args[2]
REMOVED <- args[3]
N       <- suppressWarnings(as.integer(args[4]))
SEED    <- suppressWarnings(as.integer(args[5]))
OUT     <- args[6]
if (is.na(N) || N < 1) stop("N must be a positive integer: ", args[4])
if (is.na(SEED)) stop("SEED must be an integer: ", args[5])

snp_ids <- snp_ids_as_text(VCFSNP)   # the chromosome read as text, as the sets write it
removed <- snp_ids_as_text(REMOVED)
set_ids <- fread(SIGSNPS, colClasses = c(SNPID = 'character'))$SNPID
p <- random_set_pool(snp_ids, removed, set_ids)
message(sprintf('INFO: %s: %d SNPs listed, %d usable in the matrix; pool %d SNPs (matrix %d, removed %d)',
                basename(dirname(SIGSNPS)), length(set_ids), p$size, length(p$pool),
                length(snp_ids), sum(snp_ids %in% removed)))

draws <- draw_random_snp_columns(p$pool, p$size, N, SEED)
draws[, SNPID := snp_ids[column]]
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
fwrite(draws, OUT, sep = '\t')
message(sprintf('INFO: %d draw(s) of %d SNPs, seeds %d-%d, written to %s', N, p$size, SEED,
                SEED + N - 1L, OUT))
for (old in prune_earlier_draws(OUT)) {
  message('INFO: removed the draws of an earlier n or seed: ', old)
}
