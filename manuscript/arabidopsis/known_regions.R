#!/usr/bin/env Rscript
# known_regions.R: GrENE-net's 22 parallel-selection blocks against every region and window scan, and the
# stretches where a GEA unit meets a GWAS unit (Arabidopsis revision, 2026-11-17).
#
#   Rscript manuscript/arabidopsis/known_regions.R [project]      (default Arabidopsis1135it3)
#
# Units. A unit is one scan's set of intervals:
#   GEA regions    the regions of the six declared GEA sets as score_regions.R wrote them
#                  (ANALYSIS/Arabidopsis1135/regions/<project>/regions_gea.<set>.tsv). Their calls are the set's
#                  own SNPs (<project>_results/_intermediate/snp_sets/gea.<set>/selected_snps.tsv, whose
#                  min_pvalue is the set's own p), with the methods and predictors of GEA/tables/selected_snps.tsv
#                  limited to the set's methods.
#   GEA windows    the significant WZA windows of GEA EMMAX and LFMM (RDA has none), one interval per window
#                  whatever the number of predictors it is significant for; bounds from the SNPID chr:start-end.
#   GWAS regions   regions_gwas.<trait>.tsv. Their calls are the trait's calls in the per-method sig tables,
#                  with the trait's own p (selected_snps.tsv pools FT10 and FT16 in min_pvalue).
#   GWAS windows   the significant WZA windows of GWAS EMMAX and BLINK, one unit per method and trait.
# The overlap rule is score_regions.R's own (closed intervals): touches(), merge_intervals(), region_items()
# and shared_stretches(), evaluated from that file as region_check.R does. Nothing here defines another.
#
# Writes ANALYSIS/<project>/section/revision_2026-11/tables/:
#   blocks_by_unit.tsv  one row per block and unit: the block (width_bp = end - start + 1), the unit, whether it
#                       touches the block and the ids that touch it, and the unit's nearest significant SNP to the
#                       block (the nearest window for a unit of windows) with its methods, predictors or trait, p
#                       and distance to the block, 0 inside. Ties on distance go to the smaller p.
#   blocks_summary.tsv  one row per unit: blocks touched of 22, intervals touching a block, intervals in all.
#   gxg_meetings.tsv    one row per stretch. A meeting is the overlap of a GEA unit and a GWAS unit
#                       (shared_stretches()), and overlapping meetings merge into one stretch (merge_intervals()).
#                       Per stretch: the GEA units, the GEA calls inside the stretch, the GWAS units and calls, the
#                       closest pair of a GEA call and a GWAS call, and the classic genes and GrENE-net blocks
#                       the stretch overlaps.
# The closest pair follows the rule of the section's table "GEA meets GWAS at DOG1" (report/build.py
# meetings()): per meeting of a GEA region and a GWAS region, the set's calls inside the GEA region against the
# region trait's calls inside the GWAS region; the smallest distance over the stretch's meetings. Windows carry
# no calls, so a stretch whose meetings all have windows on one side has no pair, and pair_note says which.
# pair_in_stretch says whether the pair's calls lie inside the stretch itself: at chr2 9.22-9.30 Mb neither does,
# because the two regions meet by their padding of one clumping distance.
#
# Anchors, each a hard stop before anything is written:
#   GATE 1  the six GEA sets reproduce check/scores.tsv (arm bonf at the sets' clumping distance, list
#           grenenet_blocks): blocks touched = items_touched, regions touching = n_with_item, regions = n_regions;
#           the GEA windows' blocks touched equal the wza_bonf rows' items_touched.
#   GATE 2  every merged gxg.union.* stretch of shared_regions.tsv lies inside one stretch here and keeps the
#           section's closest pair; the FLC window meeting (LFMM call 5:3169669 inside the GWAS WZA window
#           5:3165729-3264657) is held.
#
# Run from the repo root, in the image (score_regions.R's file is read from the checkout).

suppressPackageStartupMessages({
  library(data.table)
  library(here)
  library(yaml)
})

args <- commandArgs(trailingOnly = TRUE)
project <- if (length(args) >= 1L) args[1] else "Arabidopsis1135it3"

# score_regions.R's overlap rule: only its top-level function definitions are evaluated (its body runs the
# scoring), as region_check.R does.
for (statement in parse(here("manuscript", "arabidopsis", "score_regions.R"))) {
  if (!is.call(statement) || !identical(statement[[1]], as.name("<-"))) next
  assigned <- statement[[3]]
  if (is.name(statement[[2]]) && is.call(assigned) && identical(assigned[[1]], as.name("function"))) {
    eval(statement)
  }
}
stopifnot(is.function(touches), is.function(merge_intervals), is.function(region_items),
          is.function(shared_stretches))

results <- here(paste0(project, "_results"))
region_dir <- here("ANALYSIS", "Arabidopsis1135", "regions", project)
list_dir <- here("data", "arabidopsis1135", "lists")
out_dir <- here("ANALYSIS", project, "section", "revision_2026-11", "tables")
if (!dir.exists(out_dir)) stop("no output folder ", out_dir)
k_best <- read_yaml(here(paste0("config_", project, ".yaml")))$sNMF$k_best

gea_sets <- c("emmax", "lfmm", "rda", "union", "two_of_three", "three_of_three")
gea_methods <- c("EMMAX", "LFMM", "RDA")
gwas_methods <- c("EMMAX", "BLINK")
gwas_traits <- c("FT10", "FT16")
set_methods <- list(emmax = "EMMAX", lfmm = "LFMM", rda = "RDA", union = gea_methods,
                    two_of_three = gea_methods, three_of_three = gea_methods)

blocks <- fread(file.path(list_dir, "grenenet_blocks.tsv"), colClasses = c(chr = "character", label = "character"))
classic <- fread(file.path(list_dir, "classic_genes.tsv"), colClasses = c(chr = "character", label = "character"))
stopifnot(nrow(blocks) == 22L, !anyDuplicated(blocks$item), nrow(classic) == 5L)
blocks[, width_bp := end - start + 1]

# Predictor or trait names in order: bio_1 to bio_19 by number, then any other name.
sort_factors <- function(x) {
  x <- as.character(x)
  x <- unique(x[!is.na(x) & nzchar(x)])
  number <- suppressWarnings(as.integer(sub("^bio_", "", x)))
  x[order(is.na(number), number, x)]
}
collapse <- function(x, sep = ",") paste(x, collapse = sep)

# Calls -----------------------------------------------------------------------------------------------------

# GEA/tables/selected_snps.tsv: per SNP, the predictors each method calls it on ("" when it does not).
gea_calls <- fread(file.path(results, "GEA", "tables", "selected_snps.tsv"),
                   colClasses = c(SNPID = "character", chr = "character", EMMAX = "character",
                                  LFMM = "character", RDA = "character"))

# A set's SNPs with the methods (of the set's) that call each one and their predictors.
call_detail <- function(snps, methods) {
  joined <- gea_calls[snps, on = "SNPID", nomatch = NA]
  if (anyNA(joined$EMMAX)) stop("a set SNP is missing from GEA/tables/selected_snps.tsv")
  per_method <- as.matrix(joined[, methods, with = FALSE])
  out <- data.table(SNPID = joined$SNPID, chr = joined$i.chr, pos = joined$i.pos, p = joined$i.min_pvalue,
                    methods = apply(per_method, 1, function(row) collapse(methods[nzchar(row)], "/")),
                    factors = apply(per_method, 1, function(row) {
                      collapse(sort_factors(unlist(strsplit(row, ",", fixed = TRUE))))
                    }))
  if (any(!nzchar(out$methods))) stop("a set SNP is called by none of the set's methods")
  out
}
union_calls <- call_detail(gea_calls[, .(SNPID, chr, pos, min_pvalue)], gea_methods)

read_sig <- function(module, method) {
  fread(file.path(results, module, "tables", "methods", method,
                  sprintf("%s_pvalues_K%s_sig_snps_bonf_0.05.tsv", method, k_best)),
        select = c("SNPID", "chr", "pos", "pvalue", "method", "trait"),
        colClasses = c(SNPID = "character", chr = "character", trait = "character"))
}
gwas_sig <- rbindlist(lapply(gwas_methods, function(m) read_sig("GWAS", m)))
gwas_selected <- fread(file.path(results, "GWAS", "tables", "selected_snps.tsv"),
                       colClasses = c(SNPID = "character", chr = "character"))
if (!setequal(gwas_sig$SNPID, gwas_selected$SNPID)) stop("GWAS sig tables and selected_snps.tsv disagree")

# A trait's GWAS calls, with the methods that call each SNP on that trait and the trait's own smallest p.
trait_calls <- function(this_trait) {
  gwas_sig[trait == this_trait,
           .(chr = chr[1], pos = pos[1], p = min(pvalue),
             methods = collapse(intersect(gwas_methods, method), "/"), factors = this_trait), by = SNPID]
}

# Windows ---------------------------------------------------------------------------------------------------

read_windows <- function(module, method) {
  fread(file.path(results, module, "tables", "methods", method,
                  sprintf("%s_wza_K%s_sig_windows_bonf_0.05.tsv", method, k_best)),
        select = c("SNPID", "chr", "pvalue", "method", "trait"),
        colClasses = c(SNPID = "character", chr = "character", method = "character", trait = "character"))
}

# One interval per window: its bounds, its predictors or traits and its smallest WZA p.
window_intervals <- function(rows) {
  if (nrow(rows) == 0L) {
    return(data.table(id = character(), chr = character(), start = numeric(), end = numeric(),
                      methods = character(), factors = character(), p = numeric()))
  }
  bounds <- tstrsplit(sub("^[^:]+:", "", rows$SNPID), "-", fixed = TRUE)
  rows <- copy(rows)[, `:=`(start = as.numeric(bounds[[1]]), end = as.numeric(bounds[[2]]))]
  stopifnot(all(sub(":.*$", "", rows$SNPID) == rows$chr), all(rows$start <= rows$end))
  rows[, .(chr = chr[1], start = start[1], end = end[1], methods = collapse(unique(method), "/"),
           factors = collapse(sort_factors(trait)), p = min(pvalue)), by = .(id = SNPID)]
}

# Units -----------------------------------------------------------------------------------------------------

check_scores <- fread(file.path(region_dir, "check", "scores.tsv"))
set_summary <- fread(file.path(results, "Maladaptation", "tables", "snp_sets_summary.tsv"))
distance <- unique(set_summary[set %in% paste0("gea.", gea_sets), clumping_distance])
stopifnot(length(distance) == 1L, is.finite(distance))
primary_arm <- sprintf("bonf_%.0fkb", distance / 1e3)
message("Sets' clumping distance: ", distance, " bp; check arm ", primary_arm)

units <- list()
add_unit <- function(module, kind, unit, scan, trait, intervals, calls = NULL) {
  units[[unit]] <<- list(module = module, kind = kind, unit = unit, scan = scan, trait = trait,
                         intervals = intervals, calls = calls)
}

for (set in gea_sets) {
  regions <- fread(file.path(region_dir, sprintf("regions_gea.%s.tsv", set)), colClasses = c(chr = "character"))
  snps <- fread(file.path(results, "_intermediate", "snp_sets", paste0("gea.", set), "selected_snps.tsv"),
                colClasses = c(SNPID = "character", chr = "character"))
  if (!setequal(unlist(strsplit(regions$snp_ids, ",", fixed = TRUE)), snps$SNPID)) {
    stop("regions_gea.", set, ".tsv does not hold exactly the set's SNPs")
  }
  add_unit("GEA", "region", paste0("gea.", set), set, "",
           regions[, .(id = region_id, chr, start, end, methods = "", factors = "", p = min_pvalue)],
           call_detail(snps, set_methods[[set]]))
}
for (method in gea_methods) {
  windows <- window_intervals(read_windows("GEA", method))
  if (nrow(windows) == 0L) {
    message("GEA ", method, ": no significant WZA window")
    next
  }
  add_unit("GEA", "window", paste0("gea.wza.", method), method, "", windows)
}
for (this_trait in gwas_traits) {
  regions <- fread(file.path(region_dir, sprintf("regions_gwas.%s.tsv", this_trait)), colClasses = c(chr = "character"))
  calls <- trait_calls(this_trait)
  if (!setequal(unlist(strsplit(regions$snp_ids, ",", fixed = TRUE)), calls$SNPID)) {
    stop("regions_gwas.", this_trait, ".tsv does not hold exactly the trait's calls")
  }
  add_unit("GWAS", "region", paste0("gwas.", this_trait), "regions_per_trait", this_trait,
           regions[, .(id = region_id, chr, start, end, methods = "", factors = this_trait, p = min_pvalue)], calls)
}
gwas_window_rows <- rbindlist(lapply(gwas_methods, function(m) read_windows("GWAS", m)))
for (m in gwas_methods) {
  for (this_trait in gwas_traits) {
    windows <- window_intervals(gwas_window_rows[method == m & trait == this_trait])
    if (nrow(windows) == 0L) {
      message("GWAS ", m, " ", this_trait, ": no significant WZA window")
      next
    }
    add_unit("GWAS", "window", sprintf("gwas.wza.%s.%s", m, this_trait), m, this_trait, windows)
  }
}

# Job 1: blocks against every unit --------------------------------------------------------------------------

merged_blocks <- merge_intervals(blocks)
nearest_one <- function(candidates, block_start, block_end, kind) {
  if (nrow(candidates) == 0L) {
    return(list(nearest_kind = NA_character_, nearest = NA_character_, nearest_methods = NA_character_,
                nearest_factors = NA_character_, nearest_p = NA_real_, nearest_distance_bp = NA_real_))
  }
  if (kind == "region") {
    gap <- pmax(block_start - candidates$pos, candidates$pos - block_end, 0)
    best <- order(gap, candidates$p, candidates$pos)[1]
    id <- candidates$SNPID[best]
  } else {
    gap <- pmax(candidates$start - block_end, block_start - candidates$end, 0)
    best <- order(gap, candidates$p, candidates$start)[1]
    id <- candidates$id[best]
  }
  list(nearest_kind = if (kind == "region") "snp" else "window", nearest = id,
       nearest_methods = candidates$methods[best], nearest_factors = candidates$factors[best],
       nearest_p = candidates$p[best], nearest_distance_bp = gap[best])
}

block_rows <- list()
summary_rows <- list()
for (u in units) {
  intervals <- u$intervals
  merged <- merge_intervals(intervals)
  touched <- vapply(seq_len(nrow(blocks)), function(i) {
    on_chr <- merged[chr == blocks$chr[i]]
    nrow(on_chr) > 0L && touches(blocks$start[i], blocks$end[i], on_chr$start, on_chr$end)
  }, logical(1))
  found <- region_items(blocks[, .(region_id = item, chr, start, end)],
                        intervals[, .(chr, start, end, item = id, label = id)])
  ids <- if (is.null(found)) rep(NA_character_, nrow(blocks)) else found$items[match(blocks$item, found$region_id)]
  if (!identical(touched, !is.na(ids))) stop("touches() and region_items() disagree for ", u$unit)
  touching <- vapply(seq_len(nrow(intervals)), function(i) {
    on_chr <- merged_blocks[chr == intervals$chr[i]]
    nrow(on_chr) > 0L && touches(intervals$start[i], intervals$end[i], on_chr$start, on_chr$end)
  }, logical(1))

  candidates <- if (u$kind == "region") u$calls else intervals
  nearest <- rbindlist(lapply(seq_len(nrow(blocks)), function(i) {
    nearest_one(candidates[chr == blocks$chr[i]], blocks$start[i], blocks$end[i], u$kind)
  }))
  block_rows[[u$unit]] <- cbind(
    blocks[, .(block = item, chr, start, end, width_bp)],
    data.table(module = u$module, kind = u$kind, unit = u$unit, set_or_scan = u$scan, trait = u$trait,
               touched = touched, touching_ids = fifelse(is.na(ids), "", ids)),
    nearest
  )
  summary_rows[[u$unit]] <- data.table(module = u$module, kind = u$kind, unit = u$unit, set_or_scan = u$scan,
                                       trait = u$trait, blocks_touched = sum(touched), n_blocks = nrow(blocks),
                                       intervals_touching = sum(touching), intervals_total = nrow(intervals))
}
blocks_by_unit <- rbindlist(block_rows)
blocks_summary <- rbindlist(summary_rows)

# GATE 1 ------------------------------------------------------------------------------------------------------
anchor <- check_scores[arm == primary_arm & list == "grenenet_blocks" & scan %in% paste0("gea.", gea_sets),
                       .(unit = scan, items_touched, n_with_item, n_regions)]
gate1 <- merge(blocks_summary[module == "GEA" & kind == "region",
                              .(unit, blocks_touched, intervals_touching, intervals_total)],
               anchor, by = "unit", all = TRUE)
window_anchor <- check_scores[arm == "wza_bonf" & list == "grenenet_blocks" & scan %in% paste0("gea.", gea_methods),
                              .(unit = sub("^gea\\.", "gea.wza.", scan), items_touched)]
gate1_windows <- merge(blocks_summary[module == "GEA" & kind == "window", .(unit, blocks_touched)],
                       window_anchor, by = "unit", all = TRUE)
print(gate1)
print(gate1_windows)
if (nrow(gate1) != length(gea_sets) || gate1[, anyNA(.SD)] ||
    gate1[, any(blocks_touched != items_touched | intervals_touching != n_with_item | intervals_total != n_regions)]) {
  stop("GATE 1: the six GEA sets do not reproduce check/scores.tsv (", primary_arm, ", grenenet_blocks)")
}
if (gate1_windows[, anyNA(.SD) || any(blocks_touched != items_touched)]) {
  stop("GATE 1: the GEA windows do not reproduce check/scores.tsv (wza_bonf, grenenet_blocks)")
}
message("GATE 1 passed: ", primary_arm, " reproduced for the six sets, wza_bonf for the GEA windows")

# Job 2: GEA x GWAS meetings ------------------------------------------------------------------------------------

interval_keys <- rbindlist(lapply(units, function(u) {
  u$intervals[, .(key = paste0(u$unit, "|", id), module = u$module, kind = u$kind, unit = u$unit,
                  scan = u$scan, trait = u$trait, id, chr, start, end)]
}))
setkey(interval_keys, key)
meetings <- shared_stretches(interval_keys[module == "GEA", .(region_id = key, chr, start, end)],
                             interval_keys[module == "GWAS", .(region_id = key, chr, start, end)])
if (nrow(meetings) == 0L) stop("no GEA unit meets a GWAS unit")
# The two units of each meeting, row for row.
gea_info <- interval_keys[.(meetings$gea_region)]
gwas_info <- interval_keys[.(meetings$gwas_region)]
stopifnot(!anyNA(gea_info$unit), !anyNA(gwas_info$unit))

stretches <- merge_intervals(meetings)
stretches[, stretch := sprintf("%s_%.0f-%.0f", chr, start, end)]
meetings[, stretch := {
  on_chr <- stretches[chr == .BY$chr]
  on_chr$stretch[findInterval(start, on_chr$start)]
}, by = chr]
held <- stretches[meetings$stretch, on = "stretch"]
if (anyNA(meetings$stretch) || any(meetings$start < held$start | meetings$end > held$end)) {
  stop("a meeting lies outside its stretch")
}

# Section stretches: the gxg.union.* rows of shared_regions.tsv, overlapping rows merged (build.py shared()).
section_rows <- fread(file.path(region_dir, "shared_regions.tsv"), colClasses = c(chr = "character"))[
  startsWith(scan, "gxg.union.")]
section_stretches <- merge_intervals(section_rows)
section_stretches[, section_stretch := sprintf("%s_%.0f-%.0f", chr, start, end)]

call_by <- function(rows) {
  if (nrow(rows) == 0L) return("")
  combos <- unique(rows[, .(method, trait)])
  collapse(combos[, sprintf("%s on %s", method, trait)], "; ")
}

stretch_rows <- lapply(seq_len(nrow(stretches)), function(s) {
  this <- stretches[s]
  rows <- which(meetings$stretch == this$stretch)
  gea <- gea_info[rows]
  gwas <- gwas_info[rows]
  kinds <- unique(paste(gea$kind, gwas$kind, sep = "-"))

  gea_inside <- union_calls[chr == this$chr & pos >= this$start & pos <= this$end]
  gwas_inside <- gwas_sig[chr == this$chr & pos >= this$start & pos <= this$end]

  # Closest pair over the stretch's region-to-region meetings (build.py meetings()).
  pairs <- rbindlist(lapply(which(gea$kind == "region" & gwas$kind == "region"), function(m) {
    a <- gea[m]
    b <- gwas[m]
    gea_side <- units[[a$unit]]$calls[chr == a$chr & pos >= a$start & pos <= a$end]
    gwas_side <- units[[b$unit]]$calls[chr == b$chr & pos >= b$start & pos <= b$end]
    if (nrow(gea_side) == 0L || nrow(gwas_side) == 0L) stop("a region of a meeting holds no call: ", a$key, b$key)
    grid <- CJ(i = seq_len(nrow(gea_side)), j = seq_len(nrow(gwas_side)))
    data.table(gea_snp = gea_side$SNPID[grid$i], gea_pos = gea_side$pos[grid$i],
               gwas_snp = gwas_side$SNPID[grid$j], gwas_pos = gwas_side$pos[grid$j],
               gwas_trait = b$trait, gwas_methods = gwas_side$methods[grid$j], gwas_p = gwas_side$p[grid$j],
               distance = abs(gea_side$pos[grid$i] - gwas_side$pos[grid$j]))
  }))
  if (nrow(pairs)) {
    setorder(pairs, distance, gea_pos, gwas_pos)
    best <- pairs[1]
    gea_detail <- union_calls[SNPID == best$gea_snp]
    inside <- c(best$gea_pos >= this$start & best$gea_pos <= this$end,
                best$gwas_pos >= this$start & best$gwas_pos <= this$end)
    pair <- data.table(closest_gea_call = best$gea_snp, closest_gea_methods = gea_detail$methods,
                       closest_gea_predictors = gea_detail$factors, closest_gea_p = gea_detail$p,
                       closest_gwas_call = best$gwas_snp, closest_gwas_trait = best$gwas_trait,
                       closest_gwas_methods = best$gwas_methods, closest_gwas_p = best$gwas_p,
                       closest_distance_bp = best$distance,
                       pair_in_stretch = if (all(inside)) "both" else if (!any(inside)) "neither" else
                         if (inside[1]) "GEA call only" else "GWAS call only",
                       pair_note = "")
  } else {
    gea_regions_present <- any(gea$kind == "region")
    gwas_regions_present <- any(gwas$kind == "region")
    note <-if (!gea_regions_present && !gwas_regions_present) "both sides windows only" else
      if (!gwas_regions_present) "GWAS side windows only" else if (!gea_regions_present) "GEA side windows only" else
        "no region of one side meets a region of the other"
    pair <- data.table(closest_gea_call = "", closest_gea_methods = "", closest_gea_predictors = "",
                       closest_gea_p = NA_real_, closest_gwas_call = "", closest_gwas_trait = "",
                       closest_gwas_methods = "", closest_gwas_p = NA_real_, closest_distance_bp = NA_real_,
                       pair_in_stretch = "", pair_note = note)
  }

  section <- section_stretches[chr == this$chr & start >= this$start & end <= this$end]
  gea_region_units <- unique(gea[kind == "region"])
  gwas_region_units <- unique(gwas[kind == "region"])
  data.table(
    stretch = this$stretch, chr = this$chr, start = this$start, end = this$end,
    width_bp = this$end - this$start + 1,
    section_stretch = collapse(section$section_stretch),
    grew = if (nrow(section)) this$start < min(section$start) | this$end > max(section$end) else NA,
    meeting_kinds = collapse(sort(kinds)),
    gea_sets = collapse(intersect(gea_sets, gea_region_units$scan)),
    gea_union_regions = collapse(sort(unique(gea_region_units[unit == "gea.union", id]))),
    gea_wza_windows = collapse(unique(gea[kind == "window", paste(scan, id)]), "; "),
    gea_calls_in_stretch = nrow(gea_inside),
    gea_call_ids = collapse(gea_inside[order(pos), SNPID]),
    gea_call_methods =collapse(gea_methods[vapply(gea_methods, function(m) {
      any(grepl(m, gea_inside$methods, fixed = TRUE))
    }, logical(1))], "/"),
    gea_call_predictors = collapse(sort_factors(unlist(strsplit(gea_inside$factors, ",", fixed = TRUE)))),
    gea_call_min_p = if (nrow(gea_inside)) min(gea_inside$p) else NA_real_,
    gwas_regions = collapse(gwas_region_units[order(trait, start), sprintf("%s %s", trait, id)], "; "),
    gwas_region_methods = collapse(vapply(seq_len(nrow(gwas_region_units)), function(i) {
      r <- gwas_region_units[order(trait, start)][i]
      inside <- units[[r$unit]]$calls[chr == r$chr & pos >= r$start & pos <= r$end]
      sprintf("%s: %s", r$trait,
              collapse(intersect(gwas_methods, unlist(strsplit(inside$methods, "/", fixed = TRUE))), "/"))
    }, ""), "; "),
    gwas_wza_windows = collapse(unique(gwas[kind == "window", sprintf("%s %s %s", scan, trait, id)]), "; "),
    gwas_calls_in_stretch = uniqueN(gwas_inside$SNPID),
    gwas_call_by = call_by(gwas_inside),
    gwas_call_min_p = if (nrow(gwas_inside)) min(gwas_inside$pvalue) else NA_real_,
    pair
  )
})
gxg <- rbindlist(stretch_rows)

# Classic genes and GrENE-net blocks the stretch overlaps (the same rule: region_items()).
stretch_ids <- gxg[, .(region_id = stretch, chr, start, end)]
genes_found <- region_items(stretch_ids, classic)
blocks_found <- region_items(stretch_ids, blocks[, .(chr, start, end, item, label = item)])
gxg[, classic_genes := if (is.null(genes_found)) "" else fcoalesce(genes_found$labels[match(stretch, genes_found$region_id)], "")]
gxg[, classic_agi := if (is.null(genes_found)) "" else fcoalesce(genes_found$items[match(stretch, genes_found$region_id)], "")]
gxg[, grenenet_blocks := if (is.null(blocks_found)) "" else fcoalesce(blocks_found$items[match(stretch, blocks_found$region_id)], "")]
setorder(gxg, chr, start)

# GATE 2 ------------------------------------------------------------------------------------------------------
# The section's table "GEA meets GWAS at DOG1" (ANALYSIS/<project>/section/arabidopsis_section.md, built by
# report/build.py meetings()): per merged gxg.union.* stretch, the closest GEA union call and GWAS call.
section_pairs <- data.table(
  section_stretch = c("1_7814060-7984789", "2_2052314-2230012", "2_9220431-9298882", "4_16213598-16393611",
                      "5_6887644-7085502", "5_18491318-18699152"),
  expected_gea = c("1:7912989", "2:2151243", "2:9199953", "4:16294682", "5:6988006", "5:18591264"),
  expected_gwas = c("1:7885860", "2:2131083", "2:9319360", "4:16312527", "5:6986573", "5:18590501"),
  expected_distance = c(27129, 20160, 119407, 17845, 1433, 763)
)
if (!setequal(section_stretches$section_stretch, section_pairs$section_stretch)) {
  stop("GATE 2: shared_regions.tsv's merged gxg.union stretches are not the section's six")
}
gate2 <- rbindlist(lapply(seq_len(nrow(section_stretches)), function(i) {
  s <- section_stretches[i]
  holder <- gxg[chr == s$chr & start <= s$start & end >= s$end]
  data.table(section_stretch = s$section_stretch, held_by = collapse(holder$stretch),
             gea = if (nrow(holder) == 1L) holder$closest_gea_call else NA_character_,
             gwas = if (nrow(holder) == 1L) holder$closest_gwas_call else NA_character_,
             distance = if (nrow(holder) == 1L) holder$closest_distance_bp else NA_real_)
}))
gate2 <- merge(gate2, section_pairs, by = "section_stretch")
print(gate2)
if (nrow(gate2) != 6L || gate2[, any(!nzchar(held_by) | grepl(",", held_by, fixed = TRUE) | is.na(distance) |
                                      distance != expected_distance | gea != expected_gea |
                                      gwas != expected_gwas)]) {
  stop("GATE 2: a section stretch is missing or its closest pair differs")
}
flc <- gxg[chr == "5" & start <= 3169669 & end >= 3169669]
flc_ok <- nrow(flc) == 1L && grepl("5:3165729-3264657", flc$gwas_wza_windows, fixed = TRUE) &&
  nrow(union_calls[SNPID == "5:3169669" & grepl("LFMM", methods, fixed = TRUE)]) == 1L &&
  flc$gea_calls_in_stretch > 0L
if (!isTRUE(flc_ok)) stop("GATE 2: the FLC window meeting (5:3169669 in 5:3165729-3264657) is missing")
message("GATE 2 passed: the six section stretches with their pairs, and the FLC window meeting ", flc$stretch)
message(sprintf("%d stretches; beyond the section's six: %s", nrow(gxg),
                collapse(gxg[!nzchar(section_stretch), stretch], "; ")))

# Write -------------------------------------------------------------------------------------------------------
fwrite(blocks_by_unit, file.path(out_dir, "blocks_by_unit.tsv"), sep = "\t")
fwrite(blocks_summary, file.path(out_dir, "blocks_summary.tsv"), sep = "\t")
fwrite(gxg, file.path(out_dir, "gxg_meetings.tsv"), sep = "\t")
message("Wrote blocks_by_unit.tsv (", nrow(blocks_by_unit), " rows), blocks_summary.tsv (", nrow(blocks_summary),
        " rows) and gxg_meetings.tsv (", nrow(gxg), " rows) to ", out_dir)
