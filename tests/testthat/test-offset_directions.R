# Forward and reverse offset searches (scripts/R/lib/offset_directions.R; Gougherty, Keller &
# Fitzpatrick 2021): nearest positions, the tie rule, distance and bearing, migration radii,
# the reverse search against donors and the reverse map's running minimum. The scripts that
# call them are tested end to end in test-offset_forward_reverse.R.

cells_line <- function(pos, lon, id = seq_along(pos), lat = 31) {
    list(pos = matrix(pos, ncol = 1), id = id, xy = cbind(lon, lat), edge = rep(FALSE, length(pos)))
}

test_that("forward_offsets() finds each row's nearest future position and reports its own value", {
    cl <- cells_line(c(5, 3, 8, 3.5), lon = 34:37, id = c(11, 12, 13, 14))
    row_pos <- matrix(c(3.2, 7), ncol = 1)
    row_xy <- cbind(c(34, 36), 31)
    vf <- function(r, c) abs(row_pos[r, 1] - cl$pos[c, 1])
    fw <- forward_offsets(row_pos, row_xy, cl$pos, cl$id, cl$xy, cl$edge, vf)
    expect_identical(fw$target_cell, c(12, 13))
    expect_equal(fw$forward_offset, c(0.2, 1))
    expect_identical(fw$n_tied, c(1L, 1L))
    expect_equal(fw$target_longitude, c(35, 36))
    expect_equal(fw$distance_km, geosphere::distGeo(row_xy, cl$xy[2:3, ]) / 1000)
    # row 2's best cell lies where it stands: no bearing (geosphere would say 180)
    expect_equal(fw$bearing_deg, c(geosphere::bearing(row_xy[1, ], cl$xy[2, ]), NA))
    expect_identical(fw$target_on_edge, c(FALSE, FALSE))
})

test_that("an identical minimum goes to the cell nearest the row, then to the lowest cell ID", {
    # three cells share the minimum; the row sits 0.1 degree from cell 40
    cl <- cells_line(c(1, 1, 1, 9), lon = c(35, 36, 34.5, 35.1), id = c(40, 30, 20, 10))
    fw <- forward_offsets(matrix(1, 1, 1), cbind(35.1, 31), cl$pos, cl$id, cl$xy, cl$edge,
                          function(r, c) 0)
    expect_identical(fw$target_cell, 40)
    expect_identical(fw$n_tied, 3L)
    # two tied cells at one location (the same distance by construction): the lower ID wins
    cl2 <- cells_line(c(2, 2), lon = c(34, 34), id = c(7, 5))
    fw2 <- forward_offsets(matrix(2, 1, 1), cbind(35, 31), cl2$pos, cl2$id, cl2$xy, cl2$edge,
                           function(r, c) 0)
    expect_identical(fw2$target_cell, 5)
})

test_that("identical rows are searched once but each row gets its own value", {
    cl <- cells_line(c(0, 10), lon = c(34, 35))
    fw <- forward_offsets(matrix(c(1, 1), ncol = 1), cbind(c(34, 34), 31), cl$pos, cl$id, cl$xy,
                          cl$edge, function(r, c) r * 100 + c)
    expect_identical(fw$forward_offset, c(101, 201))
})

test_that("a row without a position gets NA; with na_rm a missing coordinate is skipped", {
    cl <- list(pos = rbind(c(0, 0), c(5, 5)), id = 1:2, xy = cbind(c(34, 35), 31), edge = c(FALSE, TRUE))
    rows <- rbind(c(4, 4), c(NA, NA), c(NA, 6))
    fw <- forward_offsets(rows, cbind(c(34, 34, 34), 31), cl$pos, cl$id, cl$xy, cl$edge,
                          function(r, c) 1, na_rm = TRUE)
    expect_identical(fw$target_cell, c(2, NA, 2))
    expect_identical(fw$target_on_edge, c(TRUE, NA, TRUE))
    fw_strict <- forward_offsets(rows, cbind(c(34, 34, 34), 31), cl$pos, cl$id, cl$xy, cl$edge,
                                 function(r, c) 1)
    expect_identical(fw_strict$target_cell, c(2, NA, NA))
})

test_that("migration radii keep the best cell within reach, NA when none is that close", {
    # the row at 34 E: cell 1 (best overall) 300 km away, cell 2 at 34.1 E (~9.5 km), cell 3 far
    cl <- cells_line(c(0, 4, 2), lon = c(37.2, 34.1, 38))
    row <- matrix(0.5, 1, 1)
    vf <- function(r, c) abs(row[r, 1] - cl$pos[c, 1])
    fw <- forward_offsets(row, cbind(34, 31), cl$pos, cl$id, cl$xy, cl$edge, vf,
                          max_distance_km = c(5, 50, 1000))
    expect_named(fw, c("forward_offset", "target_index", "target_cell", "target_longitude",
                       "target_latitude", "distance_km", "bearing_deg", "n_tied", "target_on_edge",
                       "forward_offset_5km", "forward_offset_50km", "forward_offset_1000km"))
    expect_identical(fw$forward_offset_5km, NA_real_)
    expect_equal(fw$forward_offset_50km, 3.5)
    expect_equal(fw$forward_offset_1000km, fw$forward_offset)
    expect_equal(fw$forward_offset, 0.5)
})

test_that("reverse_offsets() takes the nearest donor position, the row itself included", {
    # present positions of three donors; row 2's own present is 5, its future 7.9
    donors <- matrix(c(1, 5, 8), ncol = 1)
    fut <- matrix(c(1.2, 7.9, 4.6), ncol = 1)
    xy <- cbind(c(34, 35, 36), 31)
    vf <- function(r, d) abs(fut[r, 1] - donors[d, 1])
    rv <- reverse_offsets(fut, xy, donors, xy, 1:3, vf)
    expect_identical(rv$donor_index, c(1L, 3L, 2L))
    expect_equal(rv$reverse_offset, c(0.2, 0.1, 0.4))
    local <- abs(fut[, 1] - donors[, 1])
    expect_true(all(rv$reverse_offset <= local))
    expect_equal(rv$donor_distance_km, c(0, geosphere::distGeo(xy[2, ], xy[3, ]) / 1000,
                                         geosphere::distGeo(xy[3, ], xy[2, ]) / 1000))
    # row 1 is its own donor: no direction (geosphere's bearing between coincident points is 180)
    expect_identical(rv$donor_bearing_deg[1], NA_real_)
    expect_equal(rv$donor_bearing_deg[2:3], c(geosphere::bearing(xy[2, ], xy[3, ]),
                                              geosphere::bearing(xy[3, ], xy[2, ])))
})

test_that("a target where the row stands is 0 km away with no bearing", {
    # row 1's best cell is at its own coordinates; row 2's lies 1 degree east
    cl <- cells_line(c(2, 6), lon = c(34, 35))
    fw <- forward_offsets(matrix(c(2.1, 5.8), ncol = 1), cbind(c(34, 34), 31), cl$pos, cl$id,
                          cl$xy, cl$edge, function(r, c) 1)
    expect_identical(fw$target_cell, c(1, 2))
    expect_identical(fw$distance_km[1], 0)
    expect_identical(fw$bearing_deg[1], NA_real_)
    expect_equal(fw$bearing_deg[2], geosphere::bearing(c(34, 31), c(35, 31)))
})

test_that("reverse ties go to the nearest donor, then the donor order; n_tied counts positions", {
    donors <- matrix(c(3, 3, 3, 9), ncol = 1)          # donors 1-3 share one position
    dxy <- cbind(c(36, 34.5, 34.5, 34), 31)
    rv <- reverse_offsets(matrix(3, 1, 1), cbind(34.4, 31), donors, dxy, c(4L, 2L, 1L, 3L),
                          function(r, d) d)
    expect_identical(rv$donor_index, 3L)        # 2 and 3 equally near: donor order 1 < 2
    expect_identical(rv$n_tied, 1L)
    # two distinct donor positions equally far in offset space: a tie of two positions
    rv2 <- reverse_offsets(matrix(4, 1, 1), cbind(35, 31), rbind(2, 6), cbind(c(34, 36), 31),
                           1:2, function(r, d) d)
    expect_identical(rv2$n_tied, 2L)
})

test_that("reverse_offset_cells() is the minimum over donors, as a distance or its square", {
    set.seed(4)
    cells <- matrix(rnorm(40), ncol = 2)
    donors <- rbind(matrix(rnorm(6), ncol = 2), c(NA, NA))
    brute <- apply(cells, 1, function(p) min(colSums((t(donors[1:3, ]) - p)^2)))
    expect_equal(reverse_offset_cells(cells, donors, power = 1), sqrt(brute))
    expect_equal(reverse_offset_cells(cells, donors, power = 2), brute)
    expect_error(reverse_offset_cells(cells, donors[4, , drop = FALSE], 1), "no donor")
})

test_that("cells_on_grid_edge() marks the outer row and column of the grid", {
    # 3 rows x 4 columns, cells numbered row by row from the top left (terra)
    expect_identical(which(cells_on_grid_edge(1:12, nrow = 3, ncol = 4)), c(1:5, 8:12))
    expect_identical(format_km(c(50, 2.5, 100, 0.25)), c("50", "2.5", "100", "0.25"))
})
