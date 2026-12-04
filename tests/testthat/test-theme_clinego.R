# scripts/R/utils/theme_clinego.R — the shared plot look and the semantic palette.
#
# Worth testing despite being "just styling": the semantic constants are a
# CONTRACT (CLAUDE.md Code Structure Rule 9 — "always use these constants, never
# raw hex, so meaning stays consistent everywhere"), and the file's own comments
# claim two convergences that nothing checked: CLINEGO_CATEGORICAL is asserted to
# be identical to manhattan_utils.R's Okabe-Ito vector, and theme_clinego_grid()
# is asserted to blank the axis line that theme_clinego() draws.

test_that("the semantic color constants hold their documented meanings", {
    expect_identical(CLINEGO_RETAINED,  "#0B775E")   # green  — passed a filter
    expect_identical(CLINEGO_REMOVED,   "#F2300F")   # red    — dropped
    expect_identical(CLINEGO_THRESHOLD, "#35274A")   # plum   — cutoff lines
    # Aliased on purpose: "no more grey dots" (user preference, documented :34-35).
    expect_identical(CLINEGO_NEUTRAL, CLINEGO_RETAINED)
    # Aliased on purpose: every significance-threshold line in one red (F7, region plot).
    expect_identical(CLINEGO_SIGNIFICANCE, CLINEGO_REMOVED)
})

test_that("the Manhattans take their trait colours from CLINEGO_CATEGORICAL (one rule, I1)", {
    # get_trait_colors() (manhattan_utils.R) is clinego_trait_colors(): one palette, one rule,
    # which the app's overlays read too (zzz.R's shared libs)
    from_manhattan <- unname(get_trait_colors(sprintf("t%d", 1:8)))
    expect_identical(CLINEGO_CATEGORICAL, from_manhattan)
    expect_length(CLINEGO_CATEGORICAL, 8L)
    expect_identical(get_trait_colors(c("bio_2", "bio_1")),
                     c(bio_2 = CLINEGO_CATEGORICAL[[1]], bio_1 = CLINEGO_CATEGORICAL[[2]]))
    expect_length(clinego_trait_colors(character(0)), 0L)
    expect_length(unique(clinego_trait_colors(sprintf("t%d", 1:9))), 9L)   # turbo past 8
})

test_that("clinego_cluster_palette returns the first n colors within the palette", {
    expect_identical(clinego_cluster_palette(1), "#0072B2")
    expect_identical(clinego_cluster_palette(3), CLINEGO_CLUSTERS[1:3])
    expect_identical(clinego_cluster_palette(length(CLINEGO_CLUSTERS)),
                     CLINEGO_CLUSTERS)
})

test_that("clinego_cluster_palette interpolates beyond the palette length", {
    n <- length(CLINEGO_CLUSTERS) + 5L
    got <- clinego_cluster_palette(n)
    expect_length(got, n)
    expect_true(all(grepl("^#[0-9A-Fa-f]{6}", got)))
})

test_that("clinego_cluster_palette contains no grey", {
    # CLINEGO_NEUTRAL owns "no flag"; a grey cluster would read as one.
    expect_false("#999999" %in% CLINEGO_CLUSTERS)
})

test_that("theme_clinego draws axis lines and puts the legend at the bottom", {
    th <- theme_clinego()
    expect_s3_class(th, "theme")
    expect_s3_class(th$axis.line, "element_line")
    expect_identical(th$legend.position, "bottom")
})

test_that("theme_clinego scales its type sizes off base_size", {
    th <- theme_clinego(base_size = 20)
    expect_identical(th$plot.title$size, 22)      # base + 2
    expect_identical(th$plot.subtitle$size, 18)   # base - 2
    expect_identical(th$axis.title$size, 20)
})

test_that("theme_clinego_grid swaps the axis line for a panel border", {
    # This is the whole difference between the two themes, and it is easy to
    # break by reordering the + composition.
    base <- theme_clinego()
    grid <- theme_clinego_grid()
    expect_s3_class(base$axis.line, "element_line")
    expect_s3_class(grid$axis.line, "element_blank")
    expect_s3_class(grid$panel.border, "element_rect")
    expect_s3_class(grid$strip.background, "element_rect")
})

test_that("scale_color_clinego and scale_fill_clinego carry the shared palette", {
    sc <- scale_color_clinego()
    sf <- scale_fill_clinego()
    expect_s3_class(sc, "ggproto")
    expect_s3_class(sf, "ggproto")
    expect_identical(sc$palette(8), CLINEGO_CATEGORICAL)
    expect_identical(sf$palette(8), CLINEGO_CATEGORICAL)
})

test_that("scale_*_clinego forwards its arguments to the underlying scale", {
    sc <- scale_color_clinego(name = "Trait")
    expect_identical(sc$name, "Trait")
})

test_that("clinego_empty_plot builds a real plot carrying the message", {
    p <- clinego_empty_plot("Not enough samples")
    expect_s3_class(p, "ggplot")
    # The message must survive into the layer data, not just the call.
    labels <- unlist(lapply(p$layers, function(l) l$aes_params$label))
    expect_true("Not enough samples" %in% labels)
})

test_that("clinego_save_both writes a non-empty PNG and SVG pair", {
    # Pins the documented defense at :120-125: the old file.create() stub pattern
    # produced 0-byte PNGs that render as broken images.
    d <- withr::local_tempdir()
    stem <- file.path(d, "figure")
    p <- clinego_empty_plot("x")
    quiet(clinego_save_both(stem, p, w = 4, h = 3))

    for (ext in c(".png", ".svg")) {
        f <- paste0(stem, ext)
        expect_true(file.exists(f))
        expect_gt(file.size(f), 0)
    }
})

# clinego_map_fill_scale(): the map raster's colour scale. Min-max is every map's scale; the
# clipped scale (Maladaptation.clipped_scale) stops at a quantile of the map's cells.

test_that("clinego_map_fill_scale without a clip is the plain min-max gradient", {
    sc <- clinego_map_fill_scale()
    expect_s3_class(sc, "ScaleContinuous")
    expect_null(sc$limits)                                   # ggplot takes the data's range
    expect_identical(toupper(sc$palette(c(0, 1))), toupper(CLINEGO_MAP_GRADIENT[c(1, 5)]))
    # values alone change nothing: the clip is what clips
    expect_null(clinego_map_fill_scale(values = c(1, 50, 1000))$limits)
})

test_that("clinego_map_fill_scale with a clip stops at that quantile of the cells", {
    v  <- c(seq(0, 1, length.out = 990), seq(50, 100, length.out = 10))   # 1 % extreme cells
    sc <- clinego_map_fill_scale(values = c(v, NA, Inf), clip = 0.99)    # NA/Inf are no cells
    q  <- unname(quantile(v, 0.99))
    expect_equal(sc$limits, c(0, q))
    # cells above the quantile take the top colour, below the minimum the bottom one
    expect_equal(sc$oob(c(-1, 0.5, 80), range = sc$limits), c(0, 0.5, q))
    # the legend's top break is the quantile, labelled as a floor ("≥")
    expect_equal(tail(sc$breaks, 1), q)
    expect_match(tail(sc$labels, 1), "^≥")
    expect_true(all(head(sc$breaks, -1) < q))
    expect_identical(length(sc$labels), length(sc$breaks))
})

test_that("clinego_map_fill_scale formats the inner breaks apart from the top one", {
    # HordeumGBS-like: the top label needs 3 significant digits, the pretty inner breaks do not
    v  <- c(seq(0.001, 0.07, length.out = 990), seq(0.2, 0.26, length.out = 10))
    sc <- clinego_map_fill_scale(values = v, clip = 0.99)
    expect_identical(head(sc$labels, -1), c("0.02", "0.04", "0.06"))   # not "0.0200" ...
    expect_identical(tail(sc$labels, 1),
                     paste0("≥", format(unname(quantile(v, 0.99)), digits = 3)))
    sc <- clinego_map_fill_scale(values = c(seq(0.18, 25, length.out = 990), rep(200, 10)),
                                 clip = 0.99)
    expect_identical(head(sc$labels, -1), c("5", "10", "15", "20"))     # not "5.0", "10.0"
    # no inner break crowds the top label: "0.3" under "≥0.331" overlapped at a 9 % gap
    v  <- c(seq(0.002, 0.33, length.out = 990), rep(1.4, 10))
    sc <- clinego_map_fill_scale(values = v, clip = 0.99)
    gap <- (tail(sc$breaks, 1) - tail(head(sc$breaks, -1), 1)) / diff(sc$limits)
    expect_gte(gap, 0.15)
})

test_that("clinego_map_fill_scale keeps min-max on a map with no spread below the quantile", {
    expect_null(clinego_map_fill_scale(values = rep(3, 100), clip = 0.99)$limits)
    expect_null(clinego_map_fill_scale(values = c(rep(0, 995), 1:5), clip = 0.99)$limits)
    expect_null(clinego_map_fill_scale(values = numeric(0), clip = 0.99)$limits)
})
