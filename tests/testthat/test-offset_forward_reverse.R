# offset_forward_reverse.R end to end on the offset world (tests/lib/wrapper_harness.R), quick
# tier: Gradient Forest and the RDA offset (gradientForest and vegan are in the image). The
# geometric offset needs LEA and is in tests/heavy/test-heavy-offsets.R.
#
# Pinned: the job rebuilds the local offset and refuses a stored table that disagrees; reverse
# offset never exceeds the local one (the sample is its own donor); forward offset never does
# either when the sample's own cell is in the search region (always, here); the radii columns
# narrow monotonically; the reverse map is the raster grid and holds, at a sample's cell, that
# sample's reverse offset.

source(file.path(getOption("clinego.repo_root", "/pipeline"),
                 "tests", "lib", "wrapper_harness.R"))

expect_ok <- function(res) expect_identical(res$status, 0L, info = res$output)

# The 26 positions of offset_forward_reverse.R; `x` fills the method-specific ones.
fr_args <- function(w, method, model, local, out, x = list(), max_km = "NULL") {
    get <- function(k, default = "NULL") if (is.null(x[[k]])) default else x[[k]]
    c(method, model, get("lfmm"), get("vcfsnp"), get("removed"), get("snps"), get("diag"),
      get("condition_pcs", "0"), "NULL", "NULL", "NULL", "bio_1,bio_12", get("extrap"),
      w$site_pres, w$site_fut, w$all_pres, w$all_fut, w$raster, w$meta, local, max_km, "s1",
      out$fwd, out$rev, out$map, out$ras)
}

fr_out <- function(d, tag) {
    o <- file.path(d, paste0(tag, c("_fwd.tsv", "_rev.tsv", "_revmap.tsv", "_rev.tif")))
    list(fwd = o[1], rev = o[2], map = o[3], ras = o[4])
}

read_fr <- function(path) data.table::fread(path, colClasses = c(site = "character", sample = "character"))

gf_local <- function(d, w) {
    model <- file.path(d, "gf.qs")
    expect_ok(run_wrapper("gradient_forest_model.R",
                          c(w$lfmm, w$snps, w$vcfsnp, w$removed, w$meta, w$site_pres, "bio_1,bio_12",
                            "100", "0.5", "without", "adaptive", model, "NULL", "NULL")))
    o <- file.path(d, c("gf_offset.tif", "gf_map.tsv", "gf_site.tsv", "gf_diag.tsv"))
    expect_ok(run_wrapper("gradient_forest_offset.R",
                          c(model, "bio_1,bio_12", w$all_fut, w$all_pres, w$raster, w$meta,
                            o[1], o[2], o[3], "s1", "TRUE", o[4])))
    list(model = model, site = o[3])
}

check_invariants <- function(fwd, rev) {
    expect_true(all(rev$reverse_offset <= rev$local_offset * (1 + 1e-9)))
    expect_true(all(fwd$forward_offset <= fwd$local_offset * (1 + 1e-9)))
    expect_true(all(fwd$distance_km >= 0))
    expect_true(all(fwd$n_tied >= 1L) && all(rev$n_tied >= 1L))
}

test_that("Gradient Forest: forward and reverse offset per sample, and the reverse map", {
    d <- withr::local_tempdir()
    w <- fx_offset_world(d)
    gf <- gf_local(d, w)
    out <- fr_out(d, "gf")
    res <- run_wrapper("offset_forward_reverse.R",
                       fr_args(w, "gradient_forest", gf$model, gf$site, out, list(extrap = "TRUE"),
                               max_km = "10,40"))
    expect_ok(res)
    expect_match(res$output, "local offset rebuilt vs gf_site.tsv: max relative difference")

    fwd <- read_fr(out$fwd); rev <- read_fr(out$rev)
    expect_identical(names(fwd), c("site", "sample", "longitude", "latitude", "local_offset",
                                   "forward_offset", "target_cell", "target_longitude",
                                   "target_latitude", "distance_km", "bearing_deg", "n_tied",
                                   "target_on_edge", "forward_offset_10km", "forward_offset_40km"))
    expect_identical(names(rev), c("site", "sample", "longitude", "latitude", "local_offset",
                                   "reverse_offset", "donor_site", "donor_sample", "donor_longitude",
                                   "donor_latitude", "donor_distance_km", "donor_bearing_deg", "n_tied"))
    expect_setequal(fwd$sample, sprintf("S%02d", 1:12))
    stored <- read_fr(gf$site)
    expect_equal(fwd$local_offset, stored$genetic_offset[match(fwd$sample, stored$sample)])
    check_invariants(fwd, rev)
    expect_true(all(fwd$target_cell %in% 1:100))
    # a smaller radius can only keep a worse (or the same) best cell
    expect_true(all(fwd$forward_offset_10km >= fwd$forward_offset_40km - 1e-12, na.rm = TRUE))
    expect_true(all(fwd$forward_offset_40km >= fwd$forward_offset - 1e-12))
    expect_true(all(rev$donor_sample %in% fwd$sample))

    # the map: the raster grid, every cell complete here, and a sample's cell holds its reverse offset
    m <- as.matrix(data.table::fread(out$map, header = FALSE))
    expect_identical(dim(m), c(10L, 10L))
    expect_false(anyNA(m))
    r <- terra::rast(out$ras)
    rc <- terra::rowColFromCell(r, terra::cellFromXY(r, as.matrix(rev[, .(longitude, latitude)])))
    expect_equal(m[rc], rev$reverse_offset, tolerance = 1e-12)
    # the .tif holds 32-bit floats (terra's default, as for every offset raster)
    expect_equal(as.numeric(terra::values(r))[terra::cellFromRowCol(r, rc[, 1], rc[, 2])],
                 rev$reverse_offset, tolerance = 1e-6)
})

test_that("forward distances run from the sample's cell centre, reverse ones between accessions", {
    d <- withr::local_tempdir()
    w <- fx_offset_world(d)
    # site A's three samples moved off their cell's centre (34.15, 31.15), still inside the cell
    meta <- data.table::fread(w$meta, colClasses = c(site = "character", sample = "character"))
    meta[site == "A", `:=`(longitude = c(34.12, 34.13, 34.18), latitude = c(31.13, 31.12, 31.17))]
    write_tsv(meta, w$meta)
    gf <- gf_local(d, w)
    out <- fr_out(d, "jit")
    expect_ok(run_wrapper("offset_forward_reverse.R",
                          fr_args(w, "gradient_forest", gf$model, gf$site, out, list(extrap = "TRUE"))))
    fwd <- read_fr(out$fwd); rev <- read_fr(out$rev)
    r <- terra::rast(w$raster)
    origin <- terra::xyFromCell(r, terra::cellFromXY(r, as.matrix(fwd[, .(longitude, latitude)])))
    target <- as.matrix(fwd[, .(target_longitude, target_latitude)])
    expect_equal(fwd$distance_km, geosphere::distGeo(origin, target) / 1000)
    a <- fwd$site == "A"
    expect_equal(unname(origin[a, , drop = FALSE]), matrix(c(34.15, 31.15), sum(a), 2, byrow = TRUE))
    expect_identical(data.table::uniqueN(fwd[a, distance_km]), 1L)   # one cell, one search
    # reverse: from the sample's own coordinates to the donor's
    expect_equal(rev$donor_distance_km,
                 geosphere::distGeo(as.matrix(rev[, .(longitude, latitude)]),
                                    as.matrix(rev[, .(donor_longitude, donor_latitude)])) / 1000)
    # no direction where the two ends coincide, a direction everywhere else
    expect_identical(is.na(fwd$bearing_deg), fwd$distance_km == 0)
    expect_identical(is.na(rev$donor_bearing_deg), rev$donor_distance_km == 0)
})

test_that("a stored local offset that the model does not reproduce stops the job", {
    d <- withr::local_tempdir()
    w <- fx_offset_world(d)
    gf <- gf_local(d, w)
    stale <- read_fr(gf$site)[, genetic_offset := genetic_offset * 1.01]
    stale_path <- file.path(d, "stale_site.tsv")
    data.table::fwrite(stale, stale_path, sep = "\t")
    out <- fr_out(d, "stale")
    res <- run_wrapper("offset_forward_reverse.R",
                       fr_args(w, "gradient_forest", gf$model, stale_path, out, list(extrap = "TRUE")))
    expect_false(identical(res$status, 0L))
    expect_match(res$output, "differs from")
    expect_false(file.exists(out$fwd))
})

test_that("the RDA offset: positions rebuilt with the offset job's axis count", {
    d <- withr::local_tempdir()
    w <- fx_offset_world(d)
    o <- file.path(d, c("rda_site.tsv", "rda_map.tsv", "rda_offset.tif", "rda_imp.png", "rda_diag.tsv"))
    expect_ok(run_wrapper("rda_offset.R",
                          c(w$lfmm, w$vcfsnp, w$removed, w$snps, w$site_pres, w$site_fut,
                            w$all_pres, w$all_fut, w$raster, w$meta, "bio_1,bio_12", "2", "0.05",
                            "99", "0", "NULL", "NULL", "NULL", "42", "1",
                            o[1], o[2], o[3], o[4], o[5], file.path(d, "rda_plots"), "s1")))
    out <- fr_out(d, "rda")
    res <- run_wrapper("offset_forward_reverse.R",
                       fr_args(w, "rda_offset", "NULL", o[1], out,
                               list(lfmm = w$lfmm, vcfsnp = w$vcfsnp, removed = w$removed,
                                    snps = w$snps, diag = o[5])))
    expect_ok(res)
    expect_match(res$output, "K=2 axes")
    fwd <- read_fr(out$fwd); rev <- read_fr(out$rev)
    stored <- read_fr(o[1])
    expect_equal(fwd$local_offset, stored$genetic_offset[match(fwd$sample, stored$sample)])
    check_invariants(fwd, rev)

    # an argument list that is not the 26-position contract is refused
    short <- run_wrapper("offset_forward_reverse.R", c("rda_offset", "NULL"))
    expect_false(identical(short$status, 0L))
    expect_match(short$output, "expected 26 arguments")
})
