# Release 6 figures that need a raster or LEA, so the heavy tier: what the saved plot objects
# hold, beyond the exit-0 rows in heavy_wrappers.R.

test_that("plot_piemap.R draws one round pie per site, at the site's centroid (f3fcce, cdb1a1)", {
    skip_if_not(dir.exists(SCRIPTS), "scripts/ not mounted")
    d <- withr::local_tempdir()
    f <- heavy_piemap_inputs(d)
    res <- run_wrapper("plot_piemap.R",
                       c(f[1], "bio_1", "bio_1", f[2], f[3], "NULL", "NULL", "0.6", "FALSE", "4",
                         f[4], f[5], "piemap_bio_1", "NULL", "1", "Clusters", "FALSE"), wd = d)
    expect_identical(res$status, 0L, info = res$output)

    g <- qs::qread(file.path(f[5], "piemap_bio_1.qs"))
    is_poly <- vapply(g$layers, function(l) inherits(l$geom, "GeomPolygon"), logical(1))
    expect_identical(sum(is_poly), 1L)
    w <- g$layers[[which(is_poly)]]$data
    expect_setequal(unique(w$pie), c("A", "B", "C"))     # three sites, three pies
    a <- w[w$pie == "A", ]
    # Every slice's polygon starts at its pie's centre: site A's centroid.
    expect_equal(unique(round(a$x[!duplicated(a$wedge)], 9)), 34.7)
    expect_equal(unique(round(a$y[!duplicated(a$wedge)], 9)), 31.1)
    # Round on the map: coord_sf scales latitude by 1/cos(panel mid-latitude); the pie's
    # longitude radius carries the same factor. The arcs are sampled (120 vertices a circle),
    # so the extents are measured to 0.1 %; the old pies were 18 % taller than wide here.
    mid <- mean(range(c(30, 34, w$y)))
    expect_equal(diff(range(a$x)) / diff(range(a$y)), 1 / cos(mid * pi / 180), tolerance = 1e-3)
    expect_match(res$output, "Pie longitude radius x1.1", fixed = TRUE)
})

test_that("plot_piemap.R's ranks map labels each site with its offset rank at its centroid", {
    skip_if_not(dir.exists(SCRIPTS), "scripts/ not mounted")
    d <- withr::local_tempdir()
    f <- heavy_piemap_inputs(d)
    ranks <- heavy_piemap_site_offsets(d)
    res <- run_wrapper("plot_piemap.R",
                       c(f[1], "1", "Genetic Offset", f[2], f[3], "NULL", "NULL", "0.6", "TRUE", "4",
                         f[4], f[5], "genetic_offset_piemap_ranks", "NULL", "1", "Clusters", "F",
                         ranks), wd = d)
    expect_identical(res$status, 0L, info = res$output)

    g <- qs::qread(file.path(f[5], "genetic_offset_piemap_ranks.qs"))
    geoms <- vapply(g$layers, function(l) class(l$geom)[1], character(1))
    expect_false("GeomPolygon" %in% geoms)                  # no pies
    expect_false("GeomTextRepel" %in% geoms)                # no site-name labels
    lab <- g$layers[[which(geoms == "GeomLabelRepel")]]$data
    lab <- lab[order(lab$site), ]
    # A's samples average 0.9, B and C tie at 0.4: 1 = highest, the tie shares the lower rank.
    expect_identical(lab$site, c("A", "B", "C"))
    expect_identical(lab$rank, c(1L, 2L, 2L))
    expect_equal(lab$longitude[1], 34.7)                    # site A's centroid
    expect_equal(lab$latitude[1], 31.1)
    # The raster takes the manuscript's map gradient, blue (low) to red (high).
    pal <- g$scales$get_scales("fill")$palette(c(0, 1))
    expect_identical(toupper(pal), c("#095786", "#AE0000"))
})

test_that("plot_offset_forward.R draws one arrow per cell pair, from the sample's cell centre", {
    skip_if_not(dir.exists(SCRIPTS), "scripts/ not mounted")
    d <- withr::local_tempdir()
    f <- heavy_forward_inputs(d)
    qs_path <- file.path(d, "inter", "fwd.qs")
    res <- run_wrapper("plot_offset_forward.R",
                       c(f[2], f[1], file.path(d, "fwd.png"), file.path(d, "fwd.svg"), qs_path),
                       wd = d)
    expect_identical(res$status, 0L, info = res$output)
    expect_match(res$output, paste0("2 arrow(s); 1 sample cell(s) have their best future climate ",
                                    "in place; 1 arrow(s) end on the map edge"), fixed = TRUE)
    expect_false(grepl("Removed [0-9]+ rows", res$output))   # sea cells are dropped quietly

    g <- qs::qread(qs_path)
    geoms <- vapply(g$layers, function(l) class(l$geom)[1], character(1))
    # structure only: no text layered on the map
    expect_false(any(geoms %in% c("GeomText", "GeomLabel", "GeomTextRepel", "GeomLabelRepel")))
    seg <- g$layers[geoms == "GeomSegment"]
    expect_length(seg, 2L)                                   # a dark halo under each arrow
    a <- as.data.frame(seg[[2]]$data)
    a <- a[order(a$forward_offset), ]
    # A's two samples share a cell and a target: one arrow, from the cell's centre (34.45 E,
    # 31.45 N; the table's distance starts there), not from either sample's coordinates. B's best
    # cell is its own: no arrow. S06 has no forward offset: nothing.
    expect_identical(nrow(a), 2L)
    expect_equal(unlist(a[1, c("x", "y", "xend", "yend")], use.names = FALSE),
                 c(34.45, 31.45, 34.75, 31.75))
    expect_identical(as.character(a$edge), c("no", "yes"))   # C's target is the corner cell
    pts <- as.data.frame(g$layers[geoms == "GeomPoint"][[2]]$data)
    expect_identical(nrow(pts), 3L)
    expect_true(any(abs(pts$x - 34.65) < 1e-9 & abs(pts$y - 31.15) < 1e-9))   # B, a point only
    # the manuscript's map gradient, blue (low) to red (high); the edge legend only when needed
    pal <- g$scales$get_scales("colour")$palette(c(0, 1))
    expect_identical(toupper(pal), c("#095786", "#AE0000"))
    expect_identical(g$scales$get_scales("linetype")$guide, "legend")

    # no sample with a forward offset: an empty-state map, not a crash
    t <- data.table::fread(f[2])[, forward_offset := NA_real_]
    empty <- write_tsv(t, file.path(d, "empty_forward.tsv"))
    res <- run_wrapper("plot_offset_forward.R",
                       c(empty, f[1], file.path(d, "e.png"), file.path(d, "e.svg"),
                         file.path(d, "e.qs")), wd = d)
    expect_identical(res$status, 0L, info = res$output)
    expect_gt(file.size(file.path(d, "e.png")), 0)
})

test_that("plot_pca.R labels each axis with its variance and marks the Tracy-Widom axes (576d53, fff847)", {
    skip_if_not(dir.exists(SCRIPTS), "scripts/ not mounted")
    d <- withr::local_tempdir()
    # Two populations of 12 with diverged allele frequencies: PC1 carries real structure.
    set.seed(11)
    p1 <- runif(80, 0.1, 0.9); p2 <- pmin(pmax(p1 + rnorm(80, 0, 0.35), 0.02), 0.98)
    g <- rbind(t(replicate(12, rbinom(80, 2, p1))), t(replicate(12, rbinom(80, 2, p2))))
    g <- g[, apply(g, 2, stats::var) > 0]   # LEA's scaled PCA stops (and segfaults) on a constant SNP
    lfmm <- file.path(d, "geno.lfmm")
    write.table(g, lfmm, sep = " ", row.names = FALSE, col.names = FALSE)
    meta <- write_tsv(data.table::data.table(site = rep(c("P1", "P2"), each = 12),
                                             sample = sprintf("I%02d", 1:24),
                                             latitude = 31, longitude = 35),
                      file.path(d, "metadata.tsv"))
    inter <- fx_inter_dir(d, "inter")
    # LEA::pca() writes its project into the working directory, so the run's cwd is d.
    res <- run_wrapper("plot_pca.R", c(lfmm, meta, file.path(d, "pca.png"),
                                       file.path(d, "tracy_widom.png"), inter), wd = d)
    expect_identical(res$status, 0L, info = res$output)
    expect_gt(file.size(file.path(d, "tracy_widom.png")), 0)

    pca <- qs::qread(file.path(inter, "pca.qs"))
    expect_match(pca$labels$x, "^PC1 \\([0-9.]+%\\)$")
    expect_match(pca$labels$y, "^PC2 \\([0-9.]+%\\)$")
    tw <- qs::qread(file.path(inter, "tracy_widom.qs"))
    expect_identical(levels(tw$data$significant), c("p < 0.05", "p ≥ 0.05"))
    expect_identical(as.character(tw$data$significant[1]), "p < 0.05")
    pc1 <- as.numeric(sub("^PC1 \\(([0-9.]+)%\\)$", "\\1", pca$labels$x))
    expect_equal(tw$data$variance[1], pc1, tolerance = 0.05)   # one number, shown twice
    expect_identical(tw$labels$y, "Variance explained (%)")
})
