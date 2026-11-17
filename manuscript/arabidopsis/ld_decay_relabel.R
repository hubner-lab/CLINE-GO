#!/usr/bin/env Rscript
# ld_decay_relabel.R: the pipeline's genome-wide LD-decay plot with the manuscript's labels (Arabidopsis
# revision, 2026-11-17). Three changes and nothing else: no plot title; the linetype key's title
# "Decay distance, all accessions" instead of "'All' decay distance"; the group "All accessions (n = ...)"
# instead of "All (n = ...)".
#
#   Rscript manuscript/arabidopsis/ld_decay_relabel.R <project> <out_dir> <scratch_dir>
#
# The title and labels are hardcoded in the pipeline's scripts/ld_decay_analyze.R, and the plot is drawn from
# objects that script computes but does not write (the binned mean r2), so a copy of the pipeline's PNG cannot
# be relabelled cleanly. This evaluates the image's own ld_decay_analyze.R (the code the run used), statement
# by statement, on a copy of the run's per-distance r2 sums in <scratch_dir> (the script makes a scratch folder
# beside them), with its table and curve written into <scratch_dir> and its plot paths "NULL". It stops unless
# that table and curve are byte-identical to the run's (Structure/tables/ld_decay_half_distances.tsv and
# ld_decay_curve.tsv). It then draws the genome-wide plot with the script's own decay_plot(), replaces the colour
# and linetype scales with the same values and the new names, and saves it as the script does (10 x 7 in,
# 300 dpi PNG, svglite SVG). Writes <out_dir>/s_ld_decay.{png,svg}.
#
# Run from the repo root, in the image (the pipeline code is baked at /pipeline).

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(here)
  library(yaml)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("usage: ld_decay_relabel.R <project> <out_dir> <scratch_dir>")
project <- args[1]
out_dir <- args[2]
scratch <- args[3]
if (!dir.exists(out_dir)) stop("no output folder ", out_dir)

results <- here(paste0(project, "_results"))
tables <- file.path(results, "Structure", "tables")
ld <- read_yaml(here(paste0("config_", project, ".yaml")))$LDdecay
ld_dir <- Sys.glob(file.path(results, "_intermediate", "ld_decay", "*"))
if (length(ld_dir) != 1L) stop("expected one LD-decay work folder, found ", length(ld_dir))

# The run's per-distance r2 sums, copied: ld_decay_analyze.R makes its scratch folder beside them.
work <- file.path(scratch, "ld_decay")
unlink(work, recursive = TRUE)
for (stat in c("stat_gw", "stat_chr")) {
  dir.create(file.path(work, stat), recursive = TRUE)
  files <- list.files(file.path(ld_dir, stat), full.names = TRUE)
  if (length(files) == 0L || !all(file.copy(files, file.path(work, stat)))) stop("could not copy ", stat)
}

# The rule's arguments (workflow/rules/structure.smk, rule ld_decay_analyze), with the outputs redirected and the
# config's values or common.smk's defaults.
ld_args <- c(
  ld$scope %||% "both", file.path(work, "stat_gw"), file.path(work, "stat_chr"),
  file.path(ld_dir, "sample_lists", "manifest.tsv"), file.path(ld_dir, "chr_vcfs", "chromosomes.txt"),
  file.path(work, "ld_decay_half_distances.tsv"), "NULL", "NULL",
  file.path(tables, "ld_decay_background.tsv"), as.character(ld$r2_threshold %||% 0.2),
  file.path(work, "ld_decay_curve.tsv"), as.character(ld$loess_span %||% 0.3),
  as.character(ld$min_signal_ratio %||% 2)
)

analysis <- new.env(parent = globalenv())
analysis$args <- ld_args
for (statement in parse("/pipeline/scripts/ld_decay_analyze.R")) {
  is_args <- is.call(statement) && identical(statement[[1]], as.name("<-")) &&
    identical(statement[[2]], as.name("args"))
  if (!is_args) eval(statement, analysis)
}

same_bytes <- function(a, b) identical(unname(tools::md5sum(a)), unname(tools::md5sum(b)))
for (table in c("ld_decay_half_distances.tsv", "ld_decay_curve.tsv")) {
  if (!same_bytes(file.path(work, table), file.path(tables, table))) {
    stop("the re-evaluated ", table, " differs from the run's: the plot would not show the run's data")
  }
}
message("ld_decay_half_distances.tsv and ld_decay_curve.tsv reproduced byte for byte")

p <- with(analysis, decay_plot(points_all[scope == "genome_wide"], curves_all[scope == "genome_wide"], gw_res))
colour_values <- p$scales$get_scales("colour")$palette(1L)
if (!any(startsWith(names(colour_values), "All ("))) stop("no 'All' group in the plot")
p <- suppressMessages(
  p +
    scale_color_manual(values = colour_values, name = "Group",
                       labels = function(breaks) sub("^All \\(", "All accessions (", breaks)) +
    scale_linetype_manual(values = c("critical r²" = "solid", "half-decay" = "dotted"),
                          name = "Decay distance, all accessions") +
    guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 2))   # the pipeline plot's order
)

ggsave(file.path(out_dir, "s_ld_decay.png"), p, width = 10, height = 7, dpi = 300)
ggsave(file.path(out_dir, "s_ld_decay.svg"), p, width = 10, height = 7, device = svglite::svglite)
message("wrote ", file.path(out_dir, "s_ld_decay.{png,svg}"))
