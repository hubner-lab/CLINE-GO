#!/usr/bin/env Rscript
# Forward offset map (Gougherty, Keller & Fitzpatrick 2021): an arrow from each sample's raster
# cell to the future cell where its forward offset is reached (scripts/offset_forward_reverse.R),
# coloured by the forward offset in the map gradient, over the map's land cells (the present
# raster's non-missing cells, grey).
#   - An arrow starts at the centre of the sample's own cell, where the table's distance and
#     bearing are measured from, and ends at the target cell's centre.
#   - A sample whose best future cell is its own is a point with no arrow.
#   - An arrow whose target lies on the map's outer edge is dashed: the best future climate may
#     lie beyond the map (Map.climate_extent).
#   - One arrow per distinct cell pair: the samples of a site share theirs.
# Samples, not SNPs: tens to hundreds of arrows, so they are drawn one by one.
#
# Arg order (5 positional):
#  1 FORWARD         genetic_offset_forward.tsv (one row per sample)
#  2 PRESENT_RASTER  the present climate raster: the grid the search ran on (layer 1 = land)
#  3 OUT_PNG         genetic_offset_forward_map.png
#  4 OUT_SVG         genetic_offset_forward_map.svg
#  5 OUT_QS          the ggplot object (.qs), as plot_piemap.R keeps one per map

suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(ggspatial)
    library(terra)
    library(qs)
    library(svglite)
})
source("/pipeline/scripts/R/utils/theme_clinego.R")   # theme_clinego(), CLINEGO_MAP_GRADIENT

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) {
    stop("plot_offset_forward.R: expected 5 arguments, got ", length(args))
}
FORWARD        <- args[1]
PRESENT_RASTER <- args[2]
OUT_PNG        <- args[3]
OUT_SVG        <- args[4]
OUT_QS         <- args[5]

LAND_FILL      <- "grey85"
LAND_MAX_CELLS <- 1e6   # above this the land mask is drawn from aggregated blocks
HALO           <- "grey15"
# Thin, translucent arrows: hundreds of long arrows (HordeumGBS_site: 254 from 303 samples, RDA's
# median 609-725 km) overlap less, and where they still cross the overlap shows as a darker band.
# The halo is wider than the arrow it sits under, so each arrow stays apart from the grey land, and
# faint, so the arrow keeps its own colour (at 0.4 it greyed every arrow under it).
ARROW_WIDTH    <- 0.3
ARROW_ALPHA    <- 0.6
HALO_WIDTH     <- 0.5
HALO_ALPHA     <- 0.2
HEAD_MM        <- 1.2

fwd <- fread(FORWARD, colClasses = c(site = 'character', sample = 'character'))
need <- c('longitude', 'latitude', 'forward_offset', 'target_cell', 'target_longitude',
          'target_latitude', 'target_on_edge')
miss <- setdiff(need, names(fwd))
if (length(miss)) stop('FATAL: ', FORWARD, ' has no column(s) ', paste(miss, collapse = ', '))

grid <- rast(PRESENT_RASTER)[[1]]

# Land: the grid's non-missing cells; on a large grid a block is land when any cell of it is.
land <- ifel(is.na(grid), NA, 1)
fact <- ceiling(sqrt(ncell(grid) / LAND_MAX_CELLS))
if (fact > 1) {
    land <- aggregate(land, fact = fact, fun = 'max', na.rm = TRUE)
    message(sprintf('INFO: land mask drawn from %d x %d blocks (%d cells)', fact, fact, ncell(grid)))
}

# Each sample's own cell: the arrow's origin (the table measured its distance from there).
cell <- cellFromXY(grid, as.matrix(fwd[, .(longitude, latitude)]))
fwd[, own_cell := cell]
fwd <- fwd[is.finite(forward_offset) & !is.na(own_cell)]
message(sprintf('INFO: %d sample(s) with a forward offset', nrow(fwd)))

if (nrow(fwd) == 0) {
    g <- clinego_empty_plot('No sample has a forward offset')
} else {
    xy <- xyFromCell(grid, fwd$own_cell)
    fwd[, `:=`(x = xy[, 1], y = xy[, 2])]
    points <- unique(fwd[, .(x, y, forward_offset)])[order(forward_offset)]
    arrows <- unique(fwd[target_cell != own_cell,
                         .(x, y, xend = target_longitude, yend = target_latitude, forward_offset,
                           edge = factor(ifelse(target_on_edge %in% TRUE, 'yes', 'no'),
                                         levels = c('no', 'yes')))])[order(forward_offset)]
    message(sprintf(paste0('INFO: %d arrow(s); %d sample cell(s) have their best future climate ',
                           'in place; %d arrow(s) end on the map edge'),
                    nrow(arrows), uniqueN(fwd[target_cell == own_cell, own_cell]),
                    sum(arrows$edge == 'yes')))

    head_mm <- grid::unit(HEAD_MM, 'mm')
    g <- ggplot() +
        layer_spatial(land, aes(fill = after_stat(band1)), na.rm = TRUE) +   # sea cells: NA
        scale_fill_gradient(low = LAND_FILL, high = LAND_FILL, na.value = NA, guide = 'none')
    if (nrow(arrows)) {
        g <- g +
            geom_segment(data = arrows, aes(x = x, y = y, xend = xend, yend = yend, linetype = edge),
                         colour = HALO, linewidth = HALO_WIDTH, alpha = HALO_ALPHA,
                         arrow = grid::arrow(length = head_mm, angle = 25, type = 'closed')) +
            geom_segment(data = arrows,
                         aes(x = x, y = y, xend = xend, yend = yend, colour = forward_offset,
                             linetype = edge),
                         linewidth = ARROW_WIDTH, alpha = ARROW_ALPHA,
                         arrow = grid::arrow(length = head_mm, angle = 25, type = 'closed')) +
            scale_linetype_manual(values = c(no = 'solid', yes = '22'), drop = TRUE,
                                  name = 'Target on map edge',
                                  guide = if (any(arrows$edge == 'yes')) 'legend' else 'none')
    }
    g <- g +
        geom_point(data = points, aes(x = x, y = y), colour = HALO, size = 2.4) +
        geom_point(data = points, aes(x = x, y = y, colour = forward_offset), size = 1.6) +
        scale_colour_gradientn(colours = CLINEGO_MAP_GRADIENT, name = 'Forward offset') +
        labs(x = NULL, y = NULL) +
        theme_clinego() +
        theme(legend.position = 'right')   # beside the map, as the piemaps place theirs
}

ggsave(OUT_PNG, g, width = 7, height = 7, dpi = 300)
ggsave(OUT_SVG, g, width = 7, height = 7, device = svglite::svglite, bg = 'transparent',
       fix_text_size = FALSE)
dir.create(dirname(OUT_QS), recursive = TRUE, showWarnings = FALSE)
qsave(g, OUT_QS)
message('INFO: forward offset map complete: ', OUT_PNG)
