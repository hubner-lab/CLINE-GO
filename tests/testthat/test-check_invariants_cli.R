# check_invariants.R's shaping layer: WHICH tables the CLI hands to the checkers.
# test-invariants.R covers the checkers on hand-built tables; the two rows of
# test-cli-wrappers.R cover exit status only. These cases pin what the CLI feeds
# the checkers, each paired: the case the old shaping misread (must stay clean)
# and a genuinely broken tree (must still be flagged).
#   - 771c3e: overlap_snps may name any SNP a method TESTED; selected_snps.tsv
#     is the cross-method consensus, not the run's SNP universe.
#   - 023d71: pipeline_summary.tsv's genes_found counts distinct gene_id in
#     genes_per_region.tsv (write_summary.R); a gene table holds one row per
#     transcript.

source(file.path(getOption("clinego.repo_root", "/pipeline"),
                 "tests", "lib", "wrapper_harness.R"))

run_checker <- function(res) {
    sandbox <- file.path(dirname(res), "cwd")
    dir.create(sandbox, showWarnings = FALSE)
    run_wrapper("check_invariants.R", c(res, "--modules", "GEA"), wd = sandbox)
}

# Adds a tested SNP outside the consensus and lets the first sig row name it,
# plus `extra` (an id appended to the same overlap_snps cell).
mutate_overlap_snps <- function(res, extra = NULL) {
    mth <- file.path(res, "GEA", "tables", "methods", "EMMAX")
    pv_f <- file.path(mth, "EMMAX_pvalues_K3.tsv")
    pv <- data.table::fread(pv_f, colClasses = c(SNPID = "character", chr = "character"))
    pv <- rbind(pv, data.table::data.table(SNPID = "1:300", chr = "1", pos = 300L,
                                           bio_1 = 0.2, bio_2 = 0.3))
    write_tsv(pv, pv_f)
    sig_f <- file.path(mth, "EMMAX_pvalues_K3_sig_snps_bonf_0.05.tsv")
    sig <- data.table::fread(sig_f, colClasses = "character")
    sig[1L, overlap_snps := paste(c("2:100", "1:300", extra), collapse = ",")]
    write_tsv(sig, sig_f)
}

add_second_transcript <- function(res, genes_found = NULL) {
    gea <- file.path(res, "GEA", "tables")
    for (nm in c("genes_per_region.tsv", "genes_combined.tsv")) {
        f <- file.path(gea, nm)
        g <- data.table::fread(f, colClasses = "character")
        tr2 <- g[1L]
        if ("gene_end" %in% names(tr2)) tr2[, gene_end := "110"]
        write_tsv(rbind(g, tr2), f)
    }
    if (!is.null(genes_found)) {
        sf <- file.path(res, "pipeline_summary.tsv")
        s <- data.table::fread(sf, colClasses = "character")
        s[step == "gea" & metric == "genes_found", value := genes_found]
        write_tsv(s, sf)
    }
}

test_that("overlap_snps may name a tested SNP outside the consensus (771c3e)", {
    d <- withr::local_tempdir()
    res <- fx_results_tree(d)
    mutate_overlap_snps(res)
    out <- run_checker(res)
    expect_identical(out$status, 0L, info = out$output)
    expect_false(grepl("overlap_snps_names_unknown_snp", out$output, fixed = TRUE),
                 info = out$output)
})

test_that("overlap_snps naming a SNP no method tested is still flagged (771c3e)", {
    d <- withr::local_tempdir()
    res <- fx_results_tree(d)
    mutate_overlap_snps(res, extra = "1:999")
    out <- run_checker(res)
    expect_identical(out$status, 1L, info = out$output)
    expect_true(grepl("overlap_snps_names_unknown_snp", out$output, fixed = TRUE),
                info = out$output)
    expect_true(grepl("'1:999'", out$output, fixed = TRUE), info = out$output)
    expect_false(grepl("'1:300'", out$output, fixed = TRUE), info = out$output)
})

test_that("a gene with two transcripts counts once against genes_found (023d71)", {
    d <- withr::local_tempdir()
    res <- fx_results_tree(d)
    add_second_transcript(res)
    out <- run_checker(res)
    expect_identical(out$status, 0L, info = out$output)
    expect_false(grepl("summary_count_disagrees_with_table", out$output, fixed = TRUE),
                 info = out$output)
})

test_that("a genes_found that disagrees with the distinct genes is still flagged (023d71)", {
    d <- withr::local_tempdir()
    res <- fx_results_tree(d)
    add_second_transcript(res, genes_found = "3")
    out <- run_checker(res)
    expect_true(grepl("summary_count_disagrees_with_table", out$output, fixed = TRUE),
                info = out$output)
})
