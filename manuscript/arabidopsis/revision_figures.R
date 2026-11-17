#!/usr/bin/env Rscript
# revision_figures.R: two new supplementary figures for the Arabidopsis section (revision of 2026-11-17).
#
#   Rscript manuscript/arabidopsis/revision_figures.R [project] [out_dir]
#     (defaults: Arabidopsis1135it3, ANALYSIS/<project>/section/revision_2026-11/figures)
#
# s_structure    population structure of the project's accessions, assembled (panels a-e) and each panel alone
#                (s_structure_a ... s_structure_e):
#   a  sNMF cross-entropy of every run at every K (PreStructure/tables/cross_entropy_K<from>-<to>.tsv), the run
#      each K takes (best_run, checked to be the lowest cross-entropy) marked, k_best as a dashed line
#   b  the Tracy-Widom test on the LD-pruned PCA (PreStructure/tables/tracy_widom.tsv), the pipeline's plot
#      (scripts/plot_pca.R) without its title: the variance each of the first 20 axes explains, filled where LEA's
#      test gives p < 0.05 (user, 2026-11-17: it replaces the share of replicated clusters, 20 axes)
#   c  ancestry at k_best (PreStructure/tables/K<k>/clusters_K<k>.tsv), one bar per accession, the accessions
#      grouped by main cluster (largest share) in the order of Figure 6a's key, by their share of it within a group
#   d  the LD-pruned PCA that the pipeline and pc_climate_r2.R read (LEA projections and eigenvalues, rows in
#      _intermediate/samples/samples_order.list order), PC1-PC2 and PC3-PC4, accessions by main cluster; the axis
#      share is the eigenvalue over the sum of all eigenvalues, as pc_climate_r2.R computes it
#   e  the ancestry pies at k_best, one per site at the mean of its accessions' coordinates with their mean
#      ancestry (the pipeline's pie geometry, scripts/R/lib/piemap_geometry.R), on Figure 6a's map with Europe
#      enlarged in the same box; the world map is cropped to the accessions' longitudes, since no accession
#      comes from the Americas (Figure 6a shows them for the gardens only; user, 2026-11-17)
# s_correlogram  Pearson's r between the 19 BIO, the pipeline's matrix (climate/tables/present/
#                climate_correlation.tsv: one row per site), labelled BIO1-BIO19, the PreGEA.predictors in bold
#                and the cells of their pairs framed
# Colours: theme_clinego.R; the clusters as Figure 6a sets them (section_figures.R), clinego_cluster_palette(k)
# over k_evidence/clusters.tsv's clusters ordered by n_main, descending; the correlogram runs between the two ends
# of CLINEGO_MAP_GRADIENT through white. No title, subtitle or explanatory text on any plot.
#
# Run from the repo root, in the image (the pipeline's pie geometry is read from /pipeline).

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(here)
  library(terra)
  library(yaml)
})
source(here("scripts", "R", "utils", "theme_clinego.R"))
source("/pipeline/scripts/R/lib/piemap_geometry.R")

args <- commandArgs(trailingOnly = TRUE)
project <- if (length(args) >= 1L) args[1] else "Arabidopsis1135it3"
out_dir <- if (length(args) >= 2L) args[2] else here("ANALYSIS", project, "section", "revision_2026-11", "figures")
if (!dir.exists(out_dir)) stop("no output folder ", out_dir)

config <- read_yaml(here(paste0("config_", project, ".yaml")))
k_best <- as.integer(config$sNMF$k_best)
results <- here(paste0(project, "_results"))
k_dir <- here("ANALYSIS", project, "k_evidence")

save_figure <- function(stem, plot, w, h) {
  clinego_save_both(file.path(out_dir, stem), plot, w = w, h = h, dpi = 300)
  message("wrote ", stem)
}
k_line <- geom_vline(xintercept = k_best, colour = CLINEGO_THRESHOLD, linetype = "dashed", linewidth = 0.4)

# Clusters and their colours, as Figure 6a sets them --------------------------------------------------------
clusters <- fread(file.path(k_dir, "clusters.tsv"))[K == k_best][order(-n_main)]
cluster_colours <- setNames(clinego_cluster_palette(k_best), clusters$cluster)
cluster_scale <- function() {
  list(scale_fill_manual(values = cluster_colours, limits = clusters$cluster, name = NULL),
       guides(fill = guide_legend(nrow = 1)))
}

q <- fread(file.path(results, "PreStructure", "tables", paste0("K", k_best), sprintf("clusters_K%d.tsv", k_best)),
           colClasses = c(sample = "character", site = "character"))
q_cols <- grep("^C[0-9]+$", names(q), value = TRUE)
if (!setequal(q_cols, clusters$cluster)) stop("clusters_K", k_best, ".tsv and k_evidence/clusters.tsv disagree")
q[, main := q_cols[max.col(as.matrix(.SD), ties.method = "first")], .SDcols = q_cols]
assignments <- fread(file.path(k_dir, "assignments.tsv"), colClasses = c(sample = "character"))
main_6a <- assignments[.(q$sample), on = "sample"][[paste0("K", k_best)]]
if (!identical(q$main, main_6a)) stop("main clusters differ from Figure 6a's (k_evidence/assignments.tsv)")

# a: cross-entropy -------------------------------------------------------------------------------------------
ce_file <- Sys.glob(file.path(results, "PreStructure", "tables", "cross_entropy_K*-*.tsv"))
if (length(ce_file) != 1L) stop("expected one cross-entropy table, found ", length(ce_file))
ce <- fread(ce_file)
lowest <- ce[, .SD[which.min(cross_entropy)], by = K][order(K)]
taken <- ce[best_run == TRUE][order(K)]
if (nrow(taken) != uniqueN(ce$K) || !identical(taken$run, lowest$run)) {
  stop("best_run is not the lowest cross-entropy run at every K")
}
reproducibility <- fread(file.path(k_dir, "reproducibility.tsv"))[order(K)]
if (!identical(as.integer(reproducibility$best_run), as.integer(taken[K %in% reproducibility$K, run]))) {
  stop("k_evidence's best run differs from the pipeline's run taken")
}
run_kinds <- c("Run", "Run taken")
ce[, kind := factor(fifelse(best_run, run_kinds[2], run_kinds[1]), levels = run_kinds)]
p_a <- ggplot(ce, aes(K, cross_entropy)) +
  k_line +
  geom_point(data = ce[best_run == FALSE], aes(colour = kind, shape = kind, size = kind), alpha = 0.6,
             position = position_jitter(width = 0.22, height = 0, seed = 1)) +
  geom_line(data = taken, colour = CLINEGO_COL$fg, linewidth = 0.35) +
  geom_point(data = ce[best_run == TRUE], aes(colour = kind, shape = kind, size = kind)) +
  scale_colour_manual(values = setNames(c(CLINEGO_NEUTRAL, CLINEGO_COL$fg), run_kinds), name = NULL) +
  scale_shape_manual(values = setNames(c(16, 18), run_kinds), name = NULL) +
  scale_size_manual(values = setNames(c(1.1, 2.2), run_kinds), name = NULL) +
  scale_x_continuous(breaks = seq(min(ce$K), max(ce$K), 2)) +
  labs(x = "K", y = "Cross-entropy") +
  theme_clinego(base_size = 9) +
  theme(legend.position = "inside", legend.position.inside = c(0.82, 0.85))

# b: Tracy-Widom test, as the pipeline draws it (scripts/plot_pca.R): a missing p counts as not significant ------
tw_axes <- 20L
tracy <- fread(file.path(results, "PreStructure", "tables", "tracy_widom.tsv"))[axis <= tw_axes]
tw_levels <- c("p < 0.05", "p ≥ 0.05")
tracy[, significant := factor(fifelse(!is.na(tw_pvalue) & tw_pvalue < 0.05, tw_levels[1], tw_levels[2]),
                              levels = tw_levels)]
p_b <- ggplot(tracy, aes(axis, 100 * variance_fraction, shape = significant)) +
  geom_point(colour = CLINEGO_NEUTRAL, size = 1.3, stroke = 0.6) +
  scale_shape_manual(values = setNames(c(16, 1), tw_levels), name = "Tracy–Widom", drop = FALSE) +
  scale_x_continuous(breaks = scales::breaks_pretty()) +
  labs(x = "PCA axis", y = "Variance explained (%)") +
  theme_clinego(base_size = 9) +
  theme(legend.position = "inside", legend.position.inside = c(0.8, 0.8))

# c: ancestry bars ---------------------------------------------------------------------------------------------
bars <- melt(q[, c("sample", "main", q_cols), with = FALSE], id.vars = c("sample", "main"),
             variable.name = "cluster", value.name = "share", variable.factor = FALSE)
own <- bars[cluster == main, .(sample, main = factor(main, levels = clusters$cluster), own = share)]
setorder(own, main, -own)
own[, x := seq_len(.N), by = main]
bars[own, x := i.x, on = "sample"]
bars[, `:=`(main = factor(main, levels = clusters$cluster), cluster = factor(cluster, levels = clusters$cluster))]
p_c <- ggplot(bars, aes(x, share, fill = cluster)) +
  geom_col(width = 1, key_glyph = "rect") +
  facet_grid(. ~ main, scales = "free_x", space = "free_x", switch = "x") +
  cluster_scale() +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0), labels = scales::label_percent()) +
  labs(x = NULL, y = sprintf("Ancestry, K = %d", k_best)) +
  theme_clinego(base_size = 9) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        panel.spacing.x = unit(1.5, "pt"), strip.placement = "outside", strip.background = element_blank())

# d: PCA -------------------------------------------------------------------------------------------------------
pca_dir <- Sys.glob(file.path(results, "_work", "*", "ld*", "*.pca"))
if (length(pca_dir) != 1L) stop("expected one LD-pruned PCA, found ", length(pca_dir))
stem <- sub("\\.pca$", "", basename(pca_dir))
scores <- fread(file.path(pca_dir, paste0(stem, ".projections")), sep = " ", header = FALSE, select = 1:4)
eigenvalues <- scan(file.path(pca_dir, paste0(stem, ".eigenvalues")), quiet = TRUE)
samples <- readLines(file.path(results, "_intermediate", "samples", "samples_order.list"))
if (nrow(scores) != length(samples)) stop("PCA rows and samples_order.list differ in length")
pct <- 100 * eigenvalues / sum(eigenvalues)
pcs <- data.table(sample = samples, PC1 = scores$V1, PC2 = scores$V2, PC3 = scores$V3, PC4 = scores$V4)
pcs[q, main := factor(i.main, levels = clusters$cluster), on = "sample"]
if (anyNA(pcs$main) || nrow(pcs) != nrow(q)) stop("PCA samples and clusters_K", k_best, ".tsv differ")
set.seed(1)
pcs <- pcs[sample(.N)]   # random drawing order, so no cluster always covers another
pca_panel <- function(a, b) {
  ggplot(pcs, aes(.data[[a]], .data[[b]], fill = main)) +
    geom_point(shape = 21, stroke = 0, colour = "transparent", size = 1.3, alpha = 0.85, key_glyph = "rect") +
    cluster_scale() +
    labs(x = sprintf("%s (%.1f %%)", a, pct[as.integer(sub("PC", "", a))]),
         y = sprintf("%s (%.1f %%)", b, pct[as.integer(sub("PC", "", b))])) +
    theme_clinego(base_size = 9)
}
p_d <- (pca_panel("PC1", "PC2") | pca_panel("PC3", "PC4")) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

# e: ancestry pies on Figure 6a's map ----------------------------------------------------------------------------
metadata <- fread(file.path(results, "Processing", "tables", "metadata.tsv"),
                  colClasses = c(site = "character", sample = "character"),
                  select = c("site", "sample", "latitude", "longitude"))
if (!setequal(metadata$sample, q$sample)) stop("metadata.tsv and clusters_K", k_best, ".tsv hold other samples")
if (!identical(metadata[.(q$sample), on = "sample", site], q$site)) stop("sites differ between the two tables")
sites <- as.data.table(site_centroids(metadata))
site_q <- q[, lapply(.SD, mean), by = site, .SDcols = q_cols]
pies <- merge(sites, site_q, by = "site")
if (nrow(pies) != uniqueN(q$site)) stop("a site has no coordinate")

xlim <- c(floor(min(pies$longitude) / 5) * 5 - 5, 145)   # Figure 6a's map, without the Americas
ylim <- c(10, 70)
europe <- list(x = c(-11, 31), y = c(35.5, 62))
bio1 <- rast(here("data", "wc2.1_30s", "wc2.1_30s_bio_1.tif"))
land <- as.data.frame(resample(bio1, rast(ext(xlim[1], xlim[2], ylim[1], ylim[2]), resolution = 0.5, crs = crs(bio1)),
                               method = "near"), xy = TRUE, na.rm = TRUE)
land_eu <- as.data.frame(resample(bio1, rast(ext(europe$x[1], europe$x[2], europe$y[1], europe$y[2]),
                                             resolution = 0.1, crs = crs(bio1)), method = "near"),
                         xy = TRUE, na.rm = TRUE)

pie_layers <- function(radius, y_range) {
  stretch <- pie_x_stretch(y_range)
  input <- data.frame(x = pies$longitude, y = pies$latitude, r = radius, group = pies$site,
                      pies[, q_cols, with = FALSE], check.names = FALSE)
  wedges <- pie_wedges(input, slice_cols = clusters$cluster, x_stretch = stretch)
  theta <- seq(0, 2 * pi, length.out = 73)
  rims <- pies[, .(x = longitude + radius * stretch * sin(theta), y = latitude + radius * cos(theta)), by = site]
  list(geom_polygon(data = wedges, aes(x, y, group = wedge, fill = slice), colour = NA, key_glyph = "rect"),
       geom_polygon(data = rims, aes(x, y, group = site), fill = NA, colour = "grey25", linewidth = 0.08))
}
p_world <- ggplot() +
  geom_raster(data = land, aes(x, y), fill = "grey90") +
  pie_layers(1.1, ylim) +
  annotate("rect", xmin = europe$x[1], xmax = europe$x[2], ymin = europe$y[1], ymax = europe$y[2],
           fill = NA, colour = CLINEGO_THRESHOLD, linewidth = 0.4) +
  cluster_scale() +
  coord_quickmap(xlim = xlim, ylim = ylim, expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_clinego(base_size = 9)
p_europe <- ggplot() +
  geom_raster(data = land_eu, aes(x, y), fill = "grey90") +
  pie_layers(0.32, europe$y) +
  cluster_scale() +
  coord_quickmap(xlim = europe$x, ylim = europe$y, expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_clinego(base_size = 9) +
  theme(panel.border = element_rect(colour = CLINEGO_THRESHOLD, fill = NA, linewidth = 0.6))
p_e <- (p_world | p_europe) + plot_layout(widths = c(2.3, 1), guides = "collect") & theme(legend.position = "bottom")

# Assembled, and each panel alone. In the assembled figure panel c carries the one cluster key. ---------------------
no_key <- guides(fill = "none")
structure <- ((p_a + labs(tag = "a")) | (p_b + labs(tag = "b"))) /
  (p_c + labs(tag = "c") + theme(legend.position = "bottom")) /
  ((pca_panel("PC1", "PC2") + labs(tag = "d") + no_key) | (pca_panel("PC3", "PC4") + no_key)) /
  (((p_world + labs(tag = "e") + no_key) | (p_europe + no_key)) + plot_layout(widths = c(2.3, 1))) +
  plot_layout(heights = c(1, 1.15, 1.35, 1.15))
save_figure("s_structure", structure, w = 10, h = 13)
save_figure("s_structure_a", p_a, w = 5, h = 3.2)
save_figure("s_structure_b", p_b, w = 5, h = 3.2)
save_figure("s_structure_c", p_c, w = 10, h = 3.2)
save_figure("s_structure_d", p_d, w = 10, h = 4.8)
save_figure("s_structure_e", p_e, w = 10, h = 4.2)

# Correlogram -----------------------------------------------------------------------------------------------------
bio <- paste0("bio_", 1:19)
corr <- fread(file.path(results, "climate", "tables", "present", "climate_correlation.tsv"))[
  factor_1 %in% bio & factor_2 %in% bio]
if (nrow(corr) != choose(19, 2) || any(corr$basis != "sites")) stop("climate_correlation.tsv is not 171 site pairs")
predictors <- strsplit(config$PreGEA$predictors, ",", fixed = TRUE)[[1]]
if (!all(predictors %in% bio)) stop("a PreGEA predictor is not a BIO")
label_of <- function(x) sub("^bio_", "BIO", x)
number_of <- function(x) as.integer(sub("^bio_", "", x))
corr[, `:=`(low = fifelse(number_of(factor_1) < number_of(factor_2), factor_1, factor_2),
            high = fifelse(number_of(factor_1) < number_of(factor_2), factor_2, factor_1))]
corr[, `:=`(column = factor(label_of(low), levels = label_of(bio[1:18])),
            row = factor(label_of(high), levels = rev(label_of(bio[2:19]))),
            framed = low %in% predictors & high %in% predictors,
            label = sprintf("%.2f", round(r, 2) + 0))]   # + 0 turns a rounded -0 into 0, so no "-0.00"
bold_labels <- function(x) parse(text = ifelse(x %in% label_of(predictors), sprintf("bold(%s)", x), x))
p_corr <- ggplot(corr, aes(column, row)) +
  geom_tile(aes(fill = r), colour = "white", linewidth = 0.3) +
  geom_tile(data = corr[framed == TRUE], fill = NA, colour = CLINEGO_COL$fg, linewidth = 0.55) +
  geom_text(aes(label = label, colour = abs(r) > 0.65), size = 2.1, show.legend = FALSE) +
  scale_fill_gradient2(low = CLINEGO_MAP_GRADIENT[1], mid = "white", high = CLINEGO_MAP_GRADIENT[5], midpoint = 0,
                       limits = c(-1, 1), breaks = seq(-1, 1, 0.5), name = "Pearson's r") +
  scale_colour_manual(values = c(`FALSE` = CLINEGO_COL$fg, `TRUE` = "white")) +
  scale_x_discrete(labels = bold_labels) +
  scale_y_discrete(labels = bold_labels) +
  coord_fixed() +
  labs(x = NULL, y = NULL) +
  theme_clinego(base_size = 9) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
        legend.position = "inside", legend.position.inside = c(0.85, 0.72))
save_figure("s_correlogram", p_corr, w = 7.5, h = 7)
