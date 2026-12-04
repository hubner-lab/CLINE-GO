# Forward and reverse genetic offset (Gougherty, Keller & Fitzpatrick 2021, Nat. Clim. Change
# 11:166): nearest-position searches in a method's offset space (scripts/R/lib/offset_engines.R).
#
#   forward offset  for a sampled row under PRESENT climate, the minimum offset to every
#                   FUTURE-climate cell of the search region; the cell reaching it gives the
#                   migration distance (Dmin) and initial bearing.
#   reverse offset  for a row (or any cell) under FUTURE climate, the minimum offset to the
#                   PRESENT positions of the sampled rows (the donors): high = no sampled
#                   genotype is pre-adapted to that future.
#
# Deviations from Gougherty, all documented in docs/maladaptation_methods.md:
#   - the search region is the map crop (sample bounding box +/- Map.gap), not a continent;
#     a target on the crop's outer row or column is flagged, since the true minimum may lie
#     beyond it;
#   - reverse donors are the sampled rows, not every present cell of a species range;
#   - ties (identical minima, frequent on Gradient Forest's step-shaped turnover functions)
#     go to the cell nearest the focal row (as Gougherty), then to the lowest cell ID, never
#     to a random draw.
#
# A position is a row of a numeric matrix; the offset of two rows is a function of their
# squared Euclidean distance d2: sqrt(d2) for GF and RDA (power 1), d2 itself for the
# geometric offset (power 2). The search runs on d2. The value REPORTED for the chosen pair
# comes from `value_fn`, the method's own local-offset formula, so that a row whose best
# target is its own cell reports exactly its local offset.
#
# Like every lib under scripts/R/lib, this file attaches no package; geosphere and
# data.table are called by namespace.

#' Squared Euclidean distance from one position `p` to every row of `M`. With `na_rm`, a
#' missing coordinate contributes nothing (GF's rowSums(na.rm = TRUE)).
offset_sq_dist <- function(M, p, na_rm = FALSE) {
  d2 <- numeric(nrow(M))
  for (j in seq_along(p)) {
    term <- (M[, j] - p[j])^2
    if (na_rm) term[is.na(term)] <- 0
    d2 <- d2 + term
  }
  d2
}

#' The offset value of a squared distance: power 1 = Euclidean distance, power 2 = the
#' squared distance itself (geometric offset).
offset_from_d2 <- function(d2, power) if (power == 2) d2 else sqrt(d2)

#' Row keys for collapsing identical rows (exact equality, all columns).
.offset_row_key <- function(M) {
  M <- as.matrix(M)
  do.call(paste, c(lapply(seq_len(ncol(M)), function(j) sprintf("%.17g", M[, j])), sep = "|"))
}

#' Initial bearing from `a` to `b` (geosphere::bearing), NA when the two points coincide
#' (`dist_km` 0): geosphere returns 180 there, a direction that does not exist.
.offset_bearing <- function(a, b, dist_km) {
  if (dist_km == 0) NA_real_ else geosphere::bearing(a, b)
}

#' Among the indices `cand` (all at the minimum), the one nearest to `xy` (geodesic), then the
#' lowest `id`.
.offset_nearest_tie <- function(cand, xy, cand_xy, id) {
  if (length(cand) == 1L) return(cand)
  dist <- geosphere::distGeo(xy, cand_xy[cand, , drop = FALSE])
  cand[order(dist, id[cand])][1L]
}

#' Forward offset of each row.
#'
#' @param row_pos   rows x k present positions (NA rows give NA results).
#' @param row_xy    rows x 2 (longitude, latitude) each row's distance, bearing, ties and radii
#'        are measured from (offset_forward_reverse.R passes the centre of the row's own raster
#'        cell, so the search runs cell to cell as Gougherty's did and a row whose best cell is
#'        its own reports 0 km).
#' @param cell_pos  cells x k FUTURE positions of the search region.
#' @param cell_id   cell IDs (raster cell numbers) of `cell_pos`'s rows.
#' @param cell_xy   cells x 2 (longitude, latitude) of the cell centres.
#' @param cell_on_edge logical per cell: on the outer row or column of the map's grid.
#' @param value_fn  function(row_index, cell_index) -> the method's exact offset of the pair.
#' @param max_distance_km optional radii: column forward_offset_<d>km = the minimum over cells
#'        within d km (great-circle, haversine) of the row; NA when no cell lies that close.
#' @return data.table, one row per input row: forward_offset, target_index, target_cell,
#'   target_longitude, target_latitude, distance_km, bearing_deg (NA at 0 km), n_tied,
#'   target_on_edge and one forward_offset_<d>km column per radius.
forward_offsets <- function(row_pos, row_xy, cell_pos, cell_id, cell_xy, cell_on_edge,
                            value_fn, max_distance_km = numeric(0), na_rm = FALSE) {
  row_pos <- as.matrix(row_pos); row_xy <- as.matrix(row_xy)
  cell_pos <- as.matrix(cell_pos); cell_xy <- as.matrix(cell_xy)
  stopifnot(nrow(row_pos) == nrow(row_xy), nrow(cell_pos) == length(cell_id),
            nrow(cell_xy) == length(cell_id), length(cell_on_edge) == length(cell_id),
            ncol(row_pos) == ncol(cell_pos))
  if (length(cell_id) == 0L) stop("forward_offsets(): the search region has no cell")
  n <- nrow(row_pos)
  limit_cols <- if (length(max_distance_km)) paste0("forward_offset_", format_km(max_distance_km), "km") else character(0)

  out <- data.table::data.table(
    forward_offset = rep(NA_real_, n), target_index = NA_integer_, target_cell = NA_real_,
    target_longitude = NA_real_, target_latitude = NA_real_, distance_km = NA_real_,
    bearing_deg = NA_real_, n_tied = NA_integer_, target_on_edge = NA)
  for (col in limit_cols) data.table::set(out, j = col, value = rep(NA_real_, n))

  ok <- stats::complete.cases(row_pos) & stats::complete.cases(row_xy)
  if (na_rm) ok <- stats::complete.cases(row_xy) & rowSums(!is.na(row_pos)) > 0
  key <- .offset_row_key(cbind(row_pos, row_xy))
  for (u in unique(which(ok)[!duplicated(key[ok])])) {
    p  <- row_pos[u, ]
    d2 <- offset_sq_dist(cell_pos, p, na_rm)
    m  <- min(d2)
    tied <- which(d2 == m)
    t  <- .offset_nearest_tie(tied, row_xy[u, ], cell_xy, cell_id)
    same <- which(key == key[u] & ok)
    vals <- vapply(same, function(r) value_fn(r, t), numeric(1))
    data.table::set(out, i = same, j = "forward_offset", value = vals)
    data.table::set(out, i = same, j = "target_index", value = as.integer(t))
    data.table::set(out, i = same, j = "target_cell", value = as.numeric(cell_id[t]))
    data.table::set(out, i = same, j = "target_longitude", value = cell_xy[t, 1])
    data.table::set(out, i = same, j = "target_latitude", value = cell_xy[t, 2])
    dist_km <- geosphere::distGeo(row_xy[u, ], cell_xy[t, ]) / 1000
    data.table::set(out, i = same, j = "distance_km", value = dist_km)
    data.table::set(out, i = same, j = "bearing_deg",
                    value = .offset_bearing(row_xy[u, ], cell_xy[t, ], dist_km))
    data.table::set(out, i = same, j = "n_tied", value = length(tied))
    data.table::set(out, i = same, j = "target_on_edge", value = isTRUE(cell_on_edge[t]))
    if (length(max_distance_km)) {
      km <- geosphere::distHaversine(row_xy[u, ], cell_xy) / 1000
      for (k in seq_along(max_distance_km)) {
        within <- which(km <= max_distance_km[k])
        if (!length(within)) next
        mk <- min(d2[within])
        tk <- .offset_nearest_tie(within[d2[within] == mk], row_xy[u, ], cell_xy, cell_id)
        data.table::set(out, i = same, j = limit_cols[k],
                        value = vapply(same, function(r) value_fn(r, tk), numeric(1)))
      }
    }
  }
  out
}

#' Reverse offset of each row against the donors.
#'
#' @param row_pos   rows x k FUTURE positions of the focal rows.
#' @param row_xy    rows x 2 coordinates of the focal rows.
#' @param donor_pos donors x k PRESENT positions (NA rows are not donors).
#' @param donor_xy  donors x 2 coordinates.
#' @param donor_order integer rank breaking ties left after distance (e.g. by site, sample).
#' @param value_fn  function(row_index, donor_index) -> the method's exact offset of the pair.
#' @return data.table: reverse_offset, donor_index, donor_distance_km, donor_bearing_deg (NA
#'   when the donor stands where the row does, the row itself above all), n_tied (the number of
#'   DISTINCT donor positions at the minimum: samples of one site that share a cell are one
#'   position, not a tie).
reverse_offsets <- function(row_pos, row_xy, donor_pos, donor_xy, donor_order, value_fn,
                            na_rm = FALSE) {
  row_pos <- as.matrix(row_pos); row_xy <- as.matrix(row_xy)
  donor_pos <- as.matrix(donor_pos); donor_xy <- as.matrix(donor_xy)
  stopifnot(nrow(row_pos) == nrow(row_xy), nrow(donor_pos) == nrow(donor_xy),
            length(donor_order) == nrow(donor_pos), ncol(row_pos) == ncol(donor_pos))
  donors <- which(if (na_rm) rowSums(!is.na(donor_pos)) > 0 else stats::complete.cases(donor_pos))
  if (!length(donors)) stop("reverse_offsets(): no donor has a position")
  donor_key <- .offset_row_key(donor_pos)
  n <- nrow(row_pos)
  out <- data.table::data.table(reverse_offset = rep(NA_real_, n), donor_index = NA_integer_,
                                donor_distance_km = NA_real_, donor_bearing_deg = NA_real_,
                                n_tied = NA_integer_)
  ok <- if (na_rm) rowSums(!is.na(row_pos)) > 0 else stats::complete.cases(row_pos)
  for (r in which(ok & stats::complete.cases(row_xy))) {
    d2 <- offset_sq_dist(donor_pos[donors, , drop = FALSE], row_pos[r, ], na_rm)
    m  <- min(d2)
    tied <- donors[d2 == m]
    best <- if (length(tied) == 1L) tied else {
      dist <- geosphere::distGeo(row_xy[r, ], donor_xy[tied, , drop = FALSE])
      tied[order(dist, donor_order[tied])][1L]
    }
    data.table::set(out, i = r, j = "reverse_offset", value = value_fn(r, best))
    data.table::set(out, i = r, j = "donor_index", value = as.integer(best))
    dist_km <- geosphere::distGeo(row_xy[r, ], donor_xy[best, ]) / 1000
    data.table::set(out, i = r, j = "donor_distance_km", value = dist_km)
    data.table::set(out, i = r, j = "donor_bearing_deg",
                    value = .offset_bearing(row_xy[r, ], donor_xy[best, ], dist_km))
    data.table::set(out, i = r, j = "n_tied", value = length(unique(donor_key[tied])))
  }
  out
}

#' Reverse offset of every cell against the donors' distinct present positions: a running
#' minimum over donors, one pass over the cells per distinct donor. Returns the offset per
#' cell (sqrt or squared distance, by `power`), from the search distances themselves.
reverse_offset_cells <- function(cell_pos, donor_pos, power, na_rm = FALSE) {
  cell_pos <- as.matrix(cell_pos); donor_pos <- as.matrix(donor_pos)
  keep <- if (na_rm) rowSums(!is.na(donor_pos)) > 0 else stats::complete.cases(donor_pos)
  donor_pos <- unique(donor_pos[keep, , drop = FALSE])
  if (!nrow(donor_pos)) stop("reverse_offset_cells(): no donor has a position")
  best <- rep(Inf, nrow(cell_pos))
  for (i in seq_len(nrow(donor_pos))) {
    best <- pmin(best, offset_sq_dist(cell_pos, donor_pos[i, ], na_rm))
  }
  offset_from_d2(best, power)
}

#' Cells of a raster grid on its outer row or column.
cells_on_grid_edge <- function(cell_id, nrow, ncol) {
  r <- (cell_id - 1) %/% ncol + 1
  c <- (cell_id - 1) %% ncol + 1
  r == 1 | r == nrow | c == 1 | c == ncol
}

#' Radii as column-name text: 50 -> "50", 2.5 -> "2.5".
format_km <- function(x) sub("\\.?0+$", "", formatC(x, format = "f", digits = 3))
