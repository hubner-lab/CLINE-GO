# Forward/reverse offset, the random-SNP null and the clipped colour scale in the app
# (Maladaptation.forward_reverse, .random_sets, .clipped_scale): the path builders, the
# Local | Forward | Reverse and Full range | 99th pct discovery, the loaders, the config rows
# and delete_snp_set's cleanup.

local_tree <- function(env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    withr::local_options(clinego.pipeline_path = root, .local_envir = env)
    root
}

put <- function(path, lines = "x") {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    writeLines(lines, path)
    path
}

test_that("each offset type has its own map and site table beside the local ones", {
    withr::local_options(clinego.pipeline_path = "/pipeline")
    suf <- "gea.set_nospatial"
    local <- gf_offset_piemap_path("P", suf, "base")
    rev_p <- gf_offset_piemap_path("P", suf, "base", offset_type = "reverse")
    expect_identical(basename(rev_p), "genetic_offset_reverse_piemap_pies.png")
    expect_identical(basename(gf_offset_piemap_path("P", suf, "points", offset_type = "reverse")),
                     "genetic_offset_reverse_piemap_points.png")
    expect_identical(basename(gf_offset_piemap_path("P", suf, "points", offset_type = "forward")),
                     "genetic_offset_forward_map.png")
    expect_identical(dirname(rev_p), dirname(local))
    expect_identical(basename(gf_offset_piemap_path("P", suf, "points")), "genetic_offset_piemap_points.png")

    expect_identical(basename(gf_site_table_path("P", suf)), "genetic_offset_site.tsv")
    expect_identical(basename(gf_site_table_path("P", suf, offset_type = "forward")),
                     "genetic_offset_forward.tsv")
    expect_identical(basename(gf_site_table_path("P", suf, offset_type = "reverse")),
                     "genetic_offset_reverse.tsv")
    expect_null(gf_map_table_path("P", suf, offset_type = "forward"))   # searched per sample
    expect_identical(basename(gf_map_table_path("P", suf, offset_type = "reverse")),
                     "genetic_offset_reverse_map.tsv")
    expect_identical(vapply(c("local", "forward", "reverse"), offset_value_column, ""),
                     c(local = "genetic_offset", forward = "forward_offset", reverse = "reverse_offset"))
    expect_error(gf_site_table_path("P", suf, offset_type = "sideways"), "unknown offset_type")

    expect_identical(basename(gf_null_path("P", suf, "summary")), "genetic_offset_null_summary.tsv")
    expect_identical(basename(gf_null_path("P", suf, "draws")), "genetic_offset_null.tsv")
    expect_identical(basename(gf_null_path("P", suf, "sites")), "genetic_offset_null_sites.tsv")
    expect_identical(random_sets_dir("P", "gea.set"),
                     file.path("/pipeline", "P_results", "_intermediate", "random_sets", "gea.set"))
})

test_that("Forward and Reverse are offered only when their tables exist, and are no scenarios", {
    local_tree()
    suf <- "setA_nospatial"
    base <- mod_path("P", MOD_MALAD, "tables", "rda_offset", suf, "s1")
    put(file.path(base, "genetic_offset_site.tsv"), c("site\tsample\tgenetic_offset", "A\tS1\t0.5"))
    expect_identical(find_offset_types("P", suf, method = "rda_offset"), c(Local = "local"))
    put(file.path(base, "genetic_offset_reverse.tsv"), c("site\tsample\treverse_offset", "A\tS1\t0.2"))
    expect_identical(find_offset_types("P", suf, method = "rda_offset"),
                     c(Local = "local", Reverse = "reverse"))
    put(file.path(base, "genetic_offset_forward.tsv"), c("site\tsample\tforward_offset", "A\tS1\t0.1"))
    expect_identical(find_offset_types("P", suf, method = "rda_offset"),
                     c(Local = "local", Forward = "forward", Reverse = "reverse"))
    put(file.path(base, "genetic_offset_null.tsv"))
    expect_identical(find_offset_scenarios("P", suf, method = "rda_offset"), "s1")
})

test_that("the site summary reads each type's offset column", {
    dt <- data.table::data.table(site = c("A", "A", "B"), reverse_offset = c(1, 3, 5))
    s <- offset_site_summary(dt, value_col = "reverse_offset")
    expect_equal(c(s$min, s$max, s$n_sites), c(2, 5, 2))
    expect_null(offset_site_summary(dt))   # a reverse table has no genetic_offset column
})

test_that("the null loader returns the summary and the per-draw table, NULL without either", {
    local_tree()
    suf <- "setA_nospatial"
    base <- mod_path("P", MOD_MALAD, "tables", "gradient_forest", suf, "s1")
    put(file.path(base, "genetic_offset_site.tsv"), c("site\tsample\tgenetic_offset", "A\tS1\t0.5"))
    expect_null(load_offset_null("P", suf))
    put(file.path(base, "genetic_offset_null_summary.tsv"),
        c("n_draws\tn_usable\tn_snps\tn_sites\ttau_b_consensus\tloo_p\ttau_b_loo_median\ttau_b_median",
          "5\t3\t7\t9\t0.197\t0.75\t0.171\t0.222"))
    expect_null(load_offset_null("P", suf))
    put(file.path(base, "genetic_offset_null.tsv"),
        c("draw\tseed\tn_snps\tstatus\ttau_b\ttau_b_p\ttau_b_loo",
          "1\t1\t7\tok\t0.78\t0.002\t0.17", "2\t2\t7\tempty_forest\tNA\tNA\tNA",
          "3\t3\t7\tok\t0.22\t0.48\t0.31", "4\t4\t7\tok\t-0.28\t0.36\t-0.06",
          "5\t5\t7\tempty_forest\tNA\tNA\tNA"))
    nd <- load_offset_null("P", suf)
    expect_identical(nd$summary$n_usable, 3L)
    expect_identical(nd$draws$status, c("ok", "empty_forest", "ok", "ok", "empty_forest"))
})

test_that("the maladaptation tab carries the forward/reverse and random-set keys", {
    sch <- schema_for_tab("maladaptation")
    by_key <- stats::setNames(sch, vapply(sch, `[[`, "", "key"))
    expect_identical(by_key[["Maladaptation.forward_reverse.enabled"]]$type, "checkbox")
    expect_identical(by_key[["Maladaptation.forward_reverse.max_distance_km"]]$type, "textarea")
    expect_identical(by_key[["Maladaptation.random_sets.n"]]$type, "numeric")
    expect_identical(by_key[["Maladaptation.random_sets.seed"]]$type, "numeric")
    # the radii go to the config as a list of numbers, the form common.smk reads
    expect_identical(input_to_config_value("50, 100,250", "textarea"), list(50, 100, 250))
    expect_identical(input_to_config_value("20", "numeric"), 20L)
})

test_that("delete_snp_set removes the set's random draws and no other set's", {
    local_tree()
    mine  <- put(file.path(random_sets_dir("P", "setA"), "n5_seed1", "draws.tsv"))
    other <- put(file.path(random_sets_dir("P", "setA_x"), "n5_seed1", "draws.tsv"))
    delete_snp_set("P", "setA", remove_gf_results = FALSE)
    expect_false(dir.exists(random_sets_dir("P", "setA")))
    expect_true(file.exists(other))
})

test_that("each local and reverse map names a q99_ twin beside it; the forward map has one scale", {
    withr::local_options(clinego.pipeline_path = "/pipeline")
    suf  <- "gea.set_nospatial"
    full <- gf_offset_piemap_path("P", suf, "base")
    q99  <- gf_offset_piemap_path("P", suf, "base", scale = "q99")
    expect_identical(basename(q99), "q99_genetic_offset_piemap_notrait.png")
    expect_identical(dirname(q99), dirname(full))
    expect_identical(basename(gf_offset_piemap_path("P", suf, "ranks", scale = "q99")),
                     "q99_genetic_offset_piemap_ranks.png")
    expect_identical(basename(gf_offset_piemap_path("P", suf, "points", offset_type = "reverse",
                                                    scale = "q99")),
                     "q99_genetic_offset_reverse_piemap_points.png")
    expect_identical(gf_offset_piemap_path("P", suf, offset_type = "forward", scale = "q99"),
                     gf_offset_piemap_path("P", suf, offset_type = "forward"))
    z <- gf_offset_zoom_piemap_path("P", suf, "34p5_35p5_31_32p5", "tajima_d", scale = "q99")
    expect_identical(basename(z), "q99_genetic_offset_piemap_tajima_d.png")
    expect_identical(basename(dirname(z)), "34p5_35p5_31_32p5")
    expect_identical(basename(gf_offset_zoom_piemap_path("P", suf, "34p5_35p5_31_32p5")),
                     "genetic_offset_piemap_notrait.png")
    expect_error(gf_offset_piemap_path("P", suf, scale = "q95"), "unknown offset map scale")
})

test_that("offset_map_path resolves what the tab shows: zoom and variant for local pies only", {
    withr::local_options(clinego.pipeline_path = "/pipeline")
    suf <- "gea.set_nospatial"
    m   <- "geometric_offset"
    expect_identical(offset_map_path("P", suf, m, variant = "tajima_d", zoom = "z1", scale = "q99"),
                     gf_offset_zoom_piemap_path("P", suf, "z1", "tajima_d", method = m, scale = "q99"))
    # points and ranks: the full view, whatever the variant and zoom
    expect_identical(offset_map_path("P", suf, m, view = "ranks", variant = "tajima_d", zoom = "z1"),
                     gf_offset_piemap_path("P", suf, "ranks", method = m))
    expect_identical(offset_map_path("P", suf, m, type = "reverse", view = "points", zoom = "z1",
                                     scale = "q99"),
                     gf_offset_piemap_path("P", suf, "points", method = m, offset_type = "reverse",
                                           scale = "q99"))
    expect_identical(offset_map_path("P", suf, m, type = "forward", scale = "q99"),
                     gf_offset_piemap_path("P", suf, method = m, offset_type = "forward"))
})

test_that("99th pct is offered only when the twin of the map on screen exists", {
    local_tree()
    suf   <- "setA_nospatial"
    m     <- "geometric_offset"
    put(file.path(mod_path("P", MOD_MALAD, "tables", m, suf, "s1"), "genetic_offset_site.tsv"),
        c("site\tsample\tgenetic_offset", "A\tS1\t0.5"))
    plots <- mod_path("P", MOD_MALAD, "plots", m, suf, "s1")
    put(file.path(plots, "genetic_offset_piemap_notrait.png"))
    put(file.path(plots, "genetic_offset_piemap_points.png"))
    full_only <- c("Full range" = "full")
    both      <- c("Full range" = "full", "99th pct" = "q99")
    expect_identical(offset_scale_choices("P", suf, m), full_only)          # key off: no twins
    put(file.path(plots, "q99_genetic_offset_piemap_notrait.png"))
    expect_identical(offset_scale_choices("P", suf, m), both)
    expect_identical(offset_scale_choices("P", suf, m, view = "points"), full_only)   # no twin
    # a zoom map needs a twin of its own
    put(file.path(plots, "zoom", "z1", "genetic_offset_piemap_notrait.png"))
    expect_identical(offset_scale_choices("P", suf, m, zoom = "z1"), full_only)
    put(file.path(plots, "zoom", "z1", "q99_genetic_offset_piemap_notrait.png"))
    expect_identical(offset_scale_choices("P", suf, m, zoom = "z1"), both)
    # reverse twins count; the forward map never offers the clipped scale
    expect_identical(offset_scale_choices("P", suf, m, type = "reverse"), full_only)
    put(file.path(plots, "q99_genetic_offset_reverse_piemap_pies.png"))
    expect_identical(offset_scale_choices("P", suf, m, type = "reverse"), both)
    put(file.path(plots, "genetic_offset_forward_map.png"))
    put(file.path(plots, "q99_genetic_offset_forward_map.png"))   # never written by the pipeline
    expect_identical(offset_scale_choices("P", suf, m, type = "forward"), full_only)
})

test_that("the clipped scale has its config row and its help note", {
    sch <- schema_for_tab("maladaptation")
    by_key <- stats::setNames(sch, vapply(sch, `[[`, "", "key"))
    expect_identical(by_key[["Maladaptation.clipped_scale"]]$type, "checkbox")
    expect_identical(HELP_NOTES$offset_scale_q99$config, "Maladaptation.clipped_scale")
    expect_false(is.null(help_note("offset_scale_q99", label = "99th pct")))
})
