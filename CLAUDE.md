# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Development Workflow (MANDATORY)

**Every new feature or change MUST follow this process. No exceptions.**

### 1. Discuss Before Implementing

Before writing any code, **always** start with a discussion:
- Clarify requirements with the user via questions and options
- Identify which existing outputs, scripts, and rules can be reused
- Agree on the approach before touching any files
- Use plan mode for anything non-trivial

### 2. Snakemake First, Scripts Second

Implementation order is strict:

1. **Design the Snakemake rules first** — Define inputs, outputs, and the DAG structure. This is where most effort goes: avoiding redundancy, reusing existing rules/scripts with different inputs, and keeping the workflow clean.
2. **Reuse existing scripts wherever possible** — Many scripts are generic (e.g., `plot_piemap.R` works for ancestry, traits, Tajima's D, genetic offset — just different inputs). Before writing a new script, check if an existing one can handle the job with different arguments.
3. **Add placeholder comments for new scripts** — If a new script is genuinely needed, add the rule with a comment describing what the script should do, its expected inputs/outputs, and argument order. This serves as a specification.
4. **Write scripts last** — Only after the Snakemake structure is finalized and approved, implement the actual R/Python scripts.

### 3. Avoid Redundancy Aggressively

- If two rules differ only in their inputs, use **one generic rule** (or a shared script with different arguments) rather than duplicating logic.
- Check the existing Snakefile for patterns that already solve the problem (e.g., piemap plotting, Manhattan plots, gene finding, enrichment — these are already parameterized).
- When adding a new mode or analysis, map its steps onto existing scripts before proposing new ones.

## Project Overview

CLINE-GO is a Dockerized, Snakemake-based bioinformatics pipeline for population genomics performing VCF preprocessing, population structure analysis (PCA, sNMF), GWAS/GEA (EMMAX, LFMM), and maladaptation assessment (Gradient Forest).

## Pipeline Philosophy

**Core Principle: Reduce Data Uncertainty**

Biological data is messy. Different tools and file formats introduce inconsistencies (chr1 vs 1 vs 1H, silent format changes, mismatched identifiers).

**CLINE-GO's approach**:
1. **Normalize early, normalize consistently** - Standardize at the earliest step
2. **Enforce consistency across all outputs** - All outputs maintain same standards
3. **Fail loudly, not silently** - Error early rather than propagate bad data
4. **Document all transformations** - Log normalization steps

**Example**: LEA's `vcf2lfmm()` strips "chr" prefix, so we normalize BOTH VCF and GFF early (in processing mode) ensuring all downstream outputs have consistent chromosome names.

**Code Structure Rules**:
1. **Compute once, reuse downstream** — Each stage produces finished outputs. Downstream scripts use them as-is, never re-derive or re-extend.
2. **No pass-through parameters** — Don't pass values a script doesn't use. If a parameter only matters at creation time, only the creation script should receive it.
3. **No dead code paths** — Don't add conditional logic for cases that never occur (e.g., `if distance > 0` when always called with `0`). Remove it instead.
4. **Single source of truth** — Region boundaries live in the regions table. Gene distances live in the genes table. Don't recompute from raw parameters downstream.
5. **One responsibility per script** — Read upstream outputs, do one thing, write downstream outputs. Don't mix concerns.
6. **Design for WGS density** — The pipeline processes whole-genome sequencing data with hundreds of thousands to millions of SNPs. Never use raw data points (geom_point, scatter) in plots where the number of observations scales with SNP count or pairwise comparisons. Use binned summaries, smoothed curves (geom_smooth/loess), or density representations instead. Individual points become unreadable noise at WGS scale.
7. **Prefer the most intuitive data transformation** — When multiple approaches produce equivalent output, choose the one a user can follow step-by-step through the analysis without needing to know implementation details. For example: filtering data before plotting is clearer than filtering inside a plot layer; explicit `df_background <- plot_data_all` (all SNPs) is clearer than a hidden `filter(method == first)` that silently drops methods. When a single transformation rule applies across multiple scripts or contexts (per-method, combined, Miami), use the **same rule everywhere** — inconsistency between scripts with no documented reason creates unpredictable output and maintenance debt.

   **Example — Manhattan background**: Background PNG = all SNPs, all methods (no filtering). Interactive overlay = sig SNP highlight markers. Toggle = highlight on/off. Every sig SNP always has a ghost dot behind it. Same rule in `plot_manhattan.R`, `plot_manhattan_combined.R`, `plot_miami.R`. Never use a "first-method-only" de-dup shortcut in the background — it makes behavior differ unpredictably by method order.

8. **Instructional text belongs in Shiny, not baked into plots** — Plots (PNG/SVG) should carry only structural elements: title, axis labels, legend, geometry that directly encodes data (bar/point value labels, `geom_vline`/`geom_hline` reference lines). Never add floating `annotate("text", ...)`/`labs(subtitle=...)` commentary that *explains* a count, threshold, or what a dashed line means (e.g. "0 SNPs below threshold", "Dashed lines: missingness threshold + het mean ± SD") — even when the number itself is data-derived. Those overflow small plot cards, can't be styled/positioned responsively, and duplicate what the app already says. Put that explanation in the `note` reactive passed to `mod_image_card_server()` instead (rendered as the card's hover badge/tooltip via `filter_note()`/`relatedness_note()`/etc. in `utils_ui.R`) — same content, one place, actually readable. If the number needed for the note isn't already computed in Shiny, derive it from a table the app already loads (e.g. `filtering_summary.tsv` via `load_filtering_summary()`) rather than writing a new file just to carry one count.

   **Exception**: an empty-state placeholder that IS the entire plot content when there's no data to show (e.g. "Not enough samples for relatedness MDS") is fine to keep on-plot — it's not commentary layered on top of real data, matching the `plot_placeholder()` convention used elsewhere in the app.

9. **Use the shared theme for new plots** — `scripts/R/utils/theme_clinego.R` (`source()` it, same pattern as `scripts/R/utils/manhattan_utils.R`) defines the pipeline's plot look, rolled out to `plot_qc_processing.R` first and intended to extend to the rest of `scripts/*.R` over time. Reuse it rather than inventing per-script themes/palettes:
   - `theme_clinego()` — "Publication Classic": `theme_classic()` base (axis lines, no gridlines), no `base_family` (Docker ships no fonts; setting one silently falls back to default sans while implying a match that isn't there).
   - Semantic colors (from `wesanderson::wes_palette("Rushmore1")`'s last 3 entries, user preference) — always use these constants, never raw hex, so meaning stays consistent everywhere: `CLINEGO_RETAINED` (green `#0B775E`, also aliased as `CLINEGO_NEUTRAL` for plain/no-flag data points — no grey dots by request), `CLINEGO_REMOVED` (red `#F2300F`, flagged/dropped/discarded), `CLINEGO_THRESHOLD` (dark plum `#35274A`, cutoff/reference lines).
   - `CLINEGO_SIGNIFICANCE` (alias of `CLINEGO_REMOVED`, red) — significance-threshold lines (A4, F7): the region plot draws every threshold in it, one line per distinct threshold, each with its own dash pattern (never solid; dotted is the region's edges), named in its "Significance threshold" legend by the methods it carries, or by its series when a method is split over lines (`threshold_lines()` / `add_threshold_lines()`, `scripts/R/lib/region_plot.R`). The Manhattans' and the Miami's dashed significance lines take it too (the user, A4); the other plots keep their cutoffs in plum `CLINEGO_THRESHOLD`.
   - `CLINEGO_MAP_GRADIENT` — the map raster gradient, blue (low) to red (high): color-hex 111971 "Beige Blue Red", the manuscript's palette for both climate and offset maps, drawn min-max (`clinego_map_fill_scale()`). `plot_piemap.R` takes it for every piemap raster (Structure BIO, Maladaptation offset, GWAS phenomap); it replaced viridis plasma on 2026-11-02. Under `Maladaptation.clipped_scale` (14e) each local and reverse offset map also gets a `q99_` twin whose colours stop at the 99th percentile of its cells (`clinego_map_fill_scale(values, clip = 0.99)`, `plot_piemap.R` argument 19): the cells above take the top colour, labelled "≥" that value, and a map whose 99th percentile equals its minimum keeps min-max.
   - `CLINEGO_CATEGORICAL` — Okabe-Ito colorblind-safe palette + `scale_color_clinego()`/`scale_fill_clinego()`, for multi-level categorical grouping (traits, methods, etc.). Its one copy since A4 (I1): `clinego_trait_colors()` (the palette in the order given, turbo above 8) is the rule the Manhattans (`get_trait_colors()`, which the three Manhattan scripts reach by sourcing `theme_clinego.R`) and the Shiny app's overlays (`trait_color_map()`, `theme_clinego.R` being one of `zzz.R`'s shared libs, traits in the config's order) share.

## Build and Run Commands

### Build Docker Image
```bash
docker build -t cline-go .
```
Rebuild required after any Dockerfile or R package version change.

### Run Pipeline (SIMDATA — main testing dataset)
```bash
docker run --user $(id -u):$(id -g) --rm --memory=20g -e USER=pipeline \
  -v $PWD:/pipeline cline-go:latest \
  snakemake -c4 -s Snakefile --config mode=<MODE> --configfile config_SIMDATA.yaml --scheduler greedy
```

### Run Pipeline (additional real-data project — validation only, on demand)
No default config file for this anymore (see Test Datasets below) — create a
`config_<PROJECT>.yaml` naming the project after its actual VCF before running:
```bash
docker run --user $(id -u):$(id -g) --rm --memory=20g -e USER=pipeline \
  -v $PWD:/pipeline cline-go:latest \
  snakemake -c4 -s Snakefile --config mode=<MODE> --configfile config_<PROJECT>.yaml --scheduler greedy
```

### Interactive Docker Entry
```bash
docker run -w /pipeline --user $(id -u):$(id -g) -it -v $PWD:/pipeline cline-go bash
```

### Dry Run (check what would execute)
```bash
docker run --user $(id -u):$(id -g) --rm -e USER=pipeline -v $PWD:/pipeline cline-go:latest \
  snakemake -n -s Snakefile --config mode=<MODE> --configfile config_SIMDATA.yaml --scheduler greedy
```

**`-e USER=pipeline` is what stops the startup crash.** `--user $(id -u):$(id -g)` puts the
container on a uid with no `/etc/passwd` entry and Snakemake resolves the current user at startup,
so without `USER` every run dies before scheduling with
`KeyError: 'getpwuid(): uid not found: 1000'`. The `Dockerfile` now ends with `ENV USER=pipeline`,
so a **rebuilt** image no longer needs the flag; against an older `cline-go:latest` it is still
load-bearing, which is why the commands keep it. `HOME` needs no flag (Docker gives an unknown uid
`HOME=/`, and `/.cache` is made writable for it) — measured 2026-09-23. Note also that piping `docker run` into `tail`
reports **`tail`'s** exit status — a failed run then looks like exit 0. Redirect to a file instead.

**Pipeline modes**: `processing`, `prestructure`, `structure`, `climate`, `traits`, `pregea`, `gea`, `gwas`, `gea_x_gwas`, `maladaptation`

*`climate` — predictor characterization: correlation heatmap, density plots, invariant-predictor detection, plus the shared spatial artifacts — dbMEM eigenvectors + climate/structure/geography variance partitioning (`climate/{plots,tables}/{spatial,varpart}/`). The dbMEM/varpart products are reused by the spatial Gradient Forest, so **run `mode=climate` before requesting a spatial (or `both`) Gradient Forest in `mode=maladaptation`** — there is no config-time guard for this ordering anymore (varpart is now unconditional inside `mode=climate`, no `enabled` switch). WorldClim download / custom-climate staging stays in `mode=structure` (climate_site feeds Structure's own piemaps); the climate/structure boundary is "predictor characterization" vs "raw data acquisition".*

*`traits` — the phenotypic counterpart of `mode=climate`: per-trait density plots, a traits-only correlogram, a pairs grid, and trait summary / invariant-trait tables (`Traits/{plots,tables}/`). **Runs in both regimes and needs no coordinates and no climate** — that is the point: `mode=climate` raises when `Climate.enabled: false`, so in `gwas_only` (where traits are the only factors a project has) trait characterization used to be unreachable. The one climate-dependent product is the joint traits x climate correlogram (`correlation_heatmap_traits_climate.png`), emitted only when `Climate.enabled: true`, which means `mode=structure` (climate extraction) must have run first; the Shiny Phenotypic tab toggles between the two correlograms and hides the toggle when the joint one is absent. `Traits.pairs_max_factors` (default 8) caps the pairs grid — above it the rule writes a placeholder PNG+SVG instead of an unreadable k x k grid. Phenotype density moved here from `mode=climate`; the climate correlogram is climate-only now.*

*`pregea` (optional, added alongside RDA integration) — LD-pruned-only hyperparameter exploration: LFMM-K / EMMAX-#PC / RDA Condition()-PC ladders, now ONE decision (LFMM/EMMAX/RDA always run together, no per-block switches). EMMAX #PCs and RDA Condition()-PCs sweep ONE shared range (`PreGEA.n_pcs_max`). Predictor characterization + dbMEM/varpart moved out to `mode=climate`. Writes `PreGEA/tables/pregea_recommendations.tsv`, one row per (method, param); the Shiny GEA tab's method editor reads it for pre-fill/Apply badges. See `docs/rda_research.md` Part C for the design rationale.*

*`haplotype_scan` / `haplotype` modes removed in Phase 3 — haplotype analysis now runs interactively in the Shiny app (Region Explorer → Run Haplotype Scan / Run Haplotype Viz).*

**CRITICAL: Never run multiple modes in parallel for the same project.** All modes share the same `{PROJECT}_results/` working directory and Snakemake lock. Running two modes concurrently (e.g., `gea` and `gwas` for SIMDATA) causes lock conflicts and potential file corruption. Always run modes sequentially. Parallel runs are only safe across **different projects** (e.g., two projects with distinct `project_name` values, each with its own `_results/` directory).

**CRITICAL: `{PROJECT}_results/` is keyed by `project_name` alone — the pipeline never checks that a config's `Input.vcf/metadata/gff` still matches what actually produced the existing outputs in that folder.** Two different config files sharing the same `project_name` (e.g., the CLI's config file and the Shiny app's own `config_{project_name}.yaml`, written separately from the Home tab's Input Files section) will both read/write the same `_results/` directory even if they point at completely different raw data. Non-parameterized paths (`Processing/tables/metadata.tsv`, `PreStructure/plots/K*/`, etc.) get silently overwritten by whichever config ran most recently — this already happened once (2026-07-21, a CLI run and a Shiny-triggered run both targeting `project_name: TEST` with different `Input.vcf`, three minutes apart). **Name projects after their actual VCF/dataset, never reuse a project name across datasets, and never run the CLI and the Shiny "Run" button against the same project concurrently.**

**CRITICAL: never branch a parameter by copying a results tree to a new project name** (08cb45, 8f1176). Snakemake keeps each output's record (params, code, input) in `.snakemake/metadata/`, keyed by the output's absolute path, and every pipeline path is absolute (`/pipeline/{PROJECT}_results/...`). In a `cp -a`/rsync copy under a new name no output has a record, and a missing record never triggers a rerun (`persistence` compares only a record that exists): a changed `EMMAX.n_pcs`, `RDA.condition_pcs` or `GEA.snp_clumping_distance` schedules nothing and the copied tables stay, silently. Checked 2026-10-30 by decoding a tree's metadata keys. Start the new project from the inputs, or force the rules that read the parameter with `-R <rule>`.

**Snakemake debug flags**: `-n` (dry run), `-R <rule>` (rerun rule + downstream), `--forcerun <rule>` (rerun only rule), `-F` (force all), `-p` (print shell commands)

**Editing an R script does NOT make Snakemake re-run its rule.** The rerun triggers are the
rule's inputs, params, shell text and software env — `Rscript /pipeline/scripts/x.R` is the same
shell text whatever `x.R` now contains, so after a script fix the outputs on disk are still the
OLD script's until you `-R <rule>` (observed 2026-09-14: a full ten-mode chain "re-ran" in 4 s
per mode and `variance_partition.tsv` kept the pre-fix numbers). Verify a script change by
forcing its rule, then reading the output.

## Architecture

### Key Files
- `Snakefile` - Thin orchestrator (~50 lines): includes, the job temp folder (every job's `TMPDIR` is `_intermediate/tmp/`, 441eee), the run-record hooks (onstart/onsuccess/onerror) + `rule all`. Both stay here: `tests/python/_smk_harness.py` exec()s common.smk as plain Python, where an `onstart:` block is a SyntaxError and a process-wide `tempfile.tempdir` would leak into the tests
- `workflow/rules/common.smk` - Config parsing, path dicts, helpers, `get_targets()`
- `workflow/run_record.py` - Builds and writes `_intermediate/run_records/` (stdlib JSON: the image's system python3, which runs the Python tests, has no PyYAML)
- `workflow/rules/{mode}.smk` - Per-mode rules: `processing`, `prestructure`, `structure`, `climate`, `traits`, `pregea`, `gea`, `gwas`, `gea_x_gwas`, `maladaptation`, plus `summary.smk` (write_summary per mode) and `_assoc_downstream.smk` (the rules GEA and GWAS share: significant SNPs, regions, genes, Manhattans, keyed by a `{source}` wildcard). `regionplot.smk` is gone (58419cf): the app converts the GFF for its region plot itself (`gff2topr.py`, `fct_regions.R`)
- `workflow/methods/{gea,gwas,maladaptation}.py` - Method registries (`GEA_METHODS`, `GWAS_METHODS`, `MALADAPTATION_METHODS`)
- `config_SIMDATA.yaml` - Main testing dataset config (nested YAML). Additional per-project configs (`config_<PROJECT>.yaml`, named after the actual VCF/dataset) are created on demand for real-data validation runs — see Test Datasets.
- `scripts/*.R` - R scripts (executed at `/pipeline/scripts/` inside Docker)
- `scripts/emmax-intel64`, `scripts/emmax-kin-intel64` - Pre-built EMMAX binaries (checked in, not built from source)
- `Dockerfile` - Container with pinned package versions (rocker/shiny:4.5, Bioconductor 3.22)

### Configuration Groups (Nested YAML)

Config uses nested YAML groups, spelled as below (case matters). The original workflow's flat `UPPER_SNAKE_CASE` keys are no longer read (their migration layer went in 0bfc46b); the one migration left renames the legacy `region_distance`/`combine_gap` to `snp_clumping_distance` with a DeprecationWarning (`_migrate_assoc_config()`).

1. **Input** - `dir`, `vcf`, `metadata`, `gff` + top-level `project_name`, `cpu`
1b. **Regime** - `mode`: `standard` (geography + climate: structure, GEA, maladaptation) or `gwas_only` (no coordinates: Home/Processing/PreStructure/Structure/GWAS). Declared once at project creation and **hard-validated** in `common.smk` — an unknown value raises at parse time. `Climate.enabled` is **derived** from it (`gwas_only` forces `false`) on every write the Shiny app makes, and forced to `False` in `common.smk` for a hand-written CLI config; it is no longer user-editable in the app. A project predating the key is read as `gwas_only` only when it sets `Climate.enabled: false` explicitly, else `standard`.
2. **Filter** - `maf`, `snp_miss`, `sample_miss`, `relatedness`, `relatedness_action`, `het_outlier_sd`, `min_depth`, `max_depth`
3. **LD** - `window`, `step`, `r2`
4. **sNMF** - `k_start`, `k_end`, `k_best`, `repeats` (no ploidy key: sNMF runs diploid only, `PLOIDY = 2` in `common.smk`, and a `sNMF.ploidy` other than 2 is refused at parse time, 899581)
5. **Map** - `climate_extent` (was MAP_CROP), `gap`, `resolution`, `zoom_extent` (was MAP_REGIONMAP_EXTENT)
6. **Climate** - `enabled` (derived from Regime), `predictors` (was CLIMATE_VARS), `source` (`worldclim` | `custom`, with `custom.*`), `Varpart.*`
6b. **Traits** - `pairs_max_factors` (default 8; above it the pairs grid is a placeholder)
7. **Population** - `calc_stats`, `window_size`, `custom_trait_file`
8. **Piemap** - `alpha`, `show_labels`, `label_size`, `pie_scale`, `use_points`
9. **GEA** - `configs` (list of method/adjust/threshold, optional `params`), `combine_method`, `snp_clumping_distance` (ONE distance for the cross-method agreement, the cross-trait overlap annotation and the region merge: bp, or `auto_genome_wide`/`auto_per_chromosome` resolved from the LD-decay table by every consumer since 2026-10-24; the legacy `combine_gap`/`region_distance` names migrate to it; unset or null it is `auto_genome_wide` since 2026-10-26, said once on stderr, where it was a fixed 100 kb — so a config that relied on the old default now needs `mode=structure`'s LD-decay table, and `LDdecay.scope: per_chromosome` refuses it at parse time; a group that does not run, GEA in `gwas_only`, is neither announced nor scope-checked), `clumping_ld_rule` (since 2026-10-26: which LD-decay column an auto distance reads, `critical` (default) | `half_decay` | `r2_threshold`; replaces `clumping_r2_threshold`, whose level is now `LDdecay.r2_threshold` (a leftover `clumping_r2_threshold` must equal it, no longer picks the rule, and says so on stderr: an old config gets the default unless it sets `clumping_ld_rule`); declared SNP sets resolve an auto gap the same way instead of the old silent 100 kb; `auto_genome_wide` needs `LDdecay.scope` genome_wide or both and `auto_per_chromosome` per_chromosome or both, both checked at parse time), `region_clumping_distance` (advanced, unset by default: a separate distance for the region merge only), `ld_decay_group`, `promoter_length`, `snp_sets` (declared SNP sets), `wza.*`
9b. **LDdecay** - `group_by`, `min_samples`, `max_distance` (kb), `scope`, `max_pairs`, `background_markers_per_chr`, `background_draws` (default 100), `background_quantile`, `r2_threshold`, `loess_span`, `min_signal_ratio` (default 2), `seed`, `exclude_chromosomes` (optional, none by default: contigs left out of the curve and background, one comma-separated string such as `"X,Y,MT,Pt"`). Since 2026-11-09 the background marker sample is drawn `background_draws` times, draw b on seed `seed + b - 1`, so `background_draws: 1` reproduces earlier tables value for value. The critical r² is the median over draws. `ld_decay_background.tsv` adds `n_draws`, `critical_r2_lo` and `critical_r2_hi` (the 2.5 and 97.5 % quantiles over draws). The LD-decay table appends `background_r2_lo`, `background_r2_hi`, `decay_critical_bp_lo`, `decay_critical_bp_hi` (the curve's crossings of the higher and the lower level) and `n_background_draws` after `ld_status_reason`, 20 columns in all. An older background table gives NA there. The per-draw values go to `Structure/tables/ld_decay_background_draws.tsv`, a side file passed through params rather than a declared output, so a finished tree never counts as incomplete for it. Since 2026-10-27 every row carries `ld_status` (`reliable`/`unreliable`) and `ld_status_reason`: unreliable when short-range r² < `min_signal_ratio` x the critical r² (the background lies above half the short-range LD, so the curve meets noise before it halves), too few bins, or no background; an `auto_*` distance **stops** on an unreliable genome-wide row (declare bp), an unreliable chromosome falls back to a reliable genome-wide value, WZA keeps its fallback. A table written before 2026-10-27 has no `ld_status`: its rows are judged by the same rule from their own `short_r2` / `background_r2` at ratio 2 (`.ld_table_status()` in `region_distance.R`, mirrored by `_ld_auto_refusal()` in `common.smk`; they used to read as reliable, 96e4fd), with a WARNING to re-run mode=structure. Trifolium (57 plants, 5 selfing lineages) is 1.75, unreliable; Arabidopsis 14.5, barley panels 3.9-4.7, 57-plant subsamples of those 2.7-5.4, SS-Clines 4.8-36.5. Since 2026-10-26 r² is PLINK 1.9 `--r2` (allele-count correlation, missing calls excluded pairwise) for the curve (`ld_decay_pairs`, which replaced PopLDdecay: its unphased r² pseudo-phases heterozygotes) and for the unlinked background (`ld_decay_background`); `ld_decay_analyze.R` bins, fits LOESS and writes `decay_critical_bp` (curve meets the critical r² of unlinked markers, Breseghello & Sorrells 2006), `decay_half_bp` (half the short-range r², Zhao 2011 / Vos 2017) and `decay_r2thr_bp`. The Hill–Weir fit is gone: with no background term it overstated every distance (Trifolium r² = 0.2: 130.8 kb fitted, 8.8 kb in the data). PLINK runs with `--chr-set 95 --allow-extra-chr` in these steps (`no-x no-y no-xy no-mt` made PLINK refuse a VCF with an X or MT contig, fixed 2026-10-26): X, MT and other names (Pt) enter the curve and background with an autosome's r², Y gives no pairs; since 2026-10-29 every plink call in the pipeline does the same (12f364), so a contig numbered 23-26 keeps its number instead of becoming X/Y/XY/MT; 96-99 still map to X/Y/XY/MT (95 is plink 1.9's autosome maximum).
9c. **PreGEA** - `predictors`, `k_offset`, `n_pcs_max`, `Advanced.*` (`collinearity_r`, `vif_max`, `axis_alpha`, `permutations`), `TransferGuard.*` (`enabled`, `lfmm_k`, `emmax_n_pcs`)
10. **GFF** - `feature`, `go_field`; `gene_name` and `biotype` are read only by the app's region plot (its gene track), by no rule
11. **Enrichment** - `top_terms`, `plot_width`, `plot_height`, `cnet_label` (GO enrichment runs in the app, on demand)
12. **Future** - `ssp` (the number, e.g. `585`), `year`, `models` (one comma-separated string)
14. **Maladaptation.methods.gradient_forest** - `ntree`, `cor_threshold`, `spatial_correction` (was GF_PCNM), `run_label` (was `suffix`), `random_model`, `extrap` (2026-09-13: `true` = `predict.gradientForest`'s default linear continuation beyond the training climate range — what every published GF-offset code base runs; `false` = plateau. Recorded with the share of cells outside the training envelope in `gradient_forest_diagnostics.tsv`; the three design docs that claimed the pipeline plateaus were wrong — audit SC1)
14b. **Maladaptation.predictors** - predictors every offset model is fitted on (`MALA_PREDICTORS`, 2026-10-15); `auto` = `Climate.predictors`, else a parse-time-validated subset. With more predictors than sites - 1 the RDA offset aliases the surplus by column order (Trifolium, 16 on 11 sites: all precipitation dropped), so pass a non-redundant subset. Not in the output path: changing it reruns maladaptation in place
14c. **Maladaptation.forward_reverse** - `enabled` (default `false`), `max_distance_km` (positive km radii, each one more `forward_offset_{d}km` column; Gougherty tested 50-1000). Forward and reverse offset (Gougherty, Keller & Fitzpatrick 2021) per sample for every method x set x tag x scenario: rules `offset_forward_reverse` (+ `geometric_lfmm_effects`, ONE set-independent LFMM2 fit per project, `_intermediate/geometric_offset/lfmm2_effects.qs`), and under `emit_plots` `plot_offset_reverse_piemap` (`{view}` pies|points, `plot_piemap.R`) and `plot_offset_forward_map` (`scripts/plot_offset_forward.R`, arrows). They sit BESIDE the offset rules, whose shell text, params and inputs are unchanged, so switching the key on adds jobs to a finished tree and reruns nothing (key off, 2026-12-04, `SIMDATA_v_p7`/`_labbase`: no new rule under default triggers, and `--list-changes code|params|input` name no Maladaptation file; the params listing needs `TEMP/offset_ext/list_params_changes.py`, Snakemake 9.27.1's lists every job). Each job rebuilds the method's offset space (`scripts/R/lib/offset_engines.R`: GF from the saved model; GO E(x) = scaled(x) V Λ^½ from the LFMM2 effects, squared distance = the genetic gap; RDA weighted biplot scores with the axis count of `rda_offset_diagnostics.tsv`), recomputes the local offset and **stops** unless it equals the stored `genetic_offset_site.tsv` (rel. 1e-12 GF, 1e-10 GO/RDA): a stale site table must be rerun first. Searches (`scripts/R/lib/offset_directions.R`): forward = minimum over the local map's paired cells (the map crop, not Gougherty's continent; `target_on_edge` flags a target on its outer row/column), distance/bearing cell centre to cell centre (`geosphere::distGeo`/`bearing`, no bearing at 0 km), ties exact, broken by nearest then lowest id (`n_tied`); reverse = minimum over the sampled accessions' present positions (the donor named), and for every future cell (`genetic_offset_reverse_map.tsv`). One row per sample with the keys of `genetic_offset_site.tsv`; the offset column is `local_offset`, never `genetic_offset` (generic readers take the site table's first non-key column). GO and RDA nospatial only. Invariants: `reverse_exceeds_local` (error), `forward_exceeds_local` (warn)
14d. **Maladaptation.random_sets** - `n` (default 0 = off; else at least 2, 20 suggested), `seed` (default 1; draw d uses seed + d - 1). The random-SNP null of every offset: rule `random_snp_draws` (`scripts/draw_random_snp_sets.R`) draws n plain uniform sets of the set's usable size (pool: the `W['vcfsnp_imp_full']` columns outside the set and `removed_full`; no MAF/LD matching, the user's choice) into `_intermediate/random_sets/{set}/n{N}_seed{S}/draws.tsv`, outside the SNP-set store (`snp_sets: all`, the picker and `snp_sets_summary.tsv` never see draws). n and seed are IN the path because an mtime-triggered run ignores params, and the script keeps ONE such folder per set (`prune_earlier_draws()`), so a return to an earlier n or seed redraws too (n 6 -> 5 under mtime schedules 4 draws + 12 null jobs on SIMDATA, 2026-12-04). Rule `offset_random_null` (threads CPU, draws over `mclapply`; libs `random_snp_sets.R`, `offset_null.R`): GF refits a forest per draw under the draw's seed (the set keeps its saved model), GO takes the draw's rows of the LFMM2 effects, RDA refits with the set's axis count capped at the draw's rank and no per-draw permutation test; same self-check as 14c. Per scenario: `genetic_offset_null_sites.tsv` (site means, draw 0 = the set, usable draws only), `genetic_offset_null.tsv` (draw, seed, n_snps, status ok|empty_forest|too_few_snps|no_constrained_axis|no_offset|constant_offset, tau_b, tau_b_p, tau_b_loo) and `genetic_offset_null_summary.tsv` (n_draws, n_usable, n_snps, n_sites, tau_b_consensus, loo_p = (1 + #draws with tau_b_loo <= tau_b_consensus) / (1 + n_usable), medians). Setting n back to 0 leaves the tables on disk, and the app shows them
14e. **Maladaptation.clipped_scale** - `true` | `false` (default `false`; any other value is refused at parse time). With `emit_plots`, every local offset map (`genetic_offset_piemap_{notrait,points,ranks}`, plus `tajima_d`/`pi_diversity` under `Population.calc_stats`) and, under 14c, both reverse maps get a twin `q99_{map}.png`/`.svg` beside them whose colours stop at the 99th percentile of the map's cells (`CLIP_QUANTILE = 0.99` in `common.smk`, not a key): one generic rule `plot_offset_map_q99` (`plot_piemap.R` argument 19), whose job for a local map also draws the zoom twin `zoom/{coords}/q99_{map}.png` (clipped at the zoomed cells' 99th percentile) when `Map.zoom_extent` is set. A prefix, not a suffix, so no `genetic_offset_*` glob or constraint-blind pattern reads a twin as a min-max map. The min-max map rules are untouched: with the key off a finished tree schedules nothing new (`SIMDATA_v_p7`, 2026-12-04: the default-trigger `-n` is the same job list as before, no `plot_offset_map_q99`), and switching it on adds only the twin jobs. The forward arrows map keeps one scale. The app shows Full range | 99th pct when the twin of the map on screen exists. Lowest-fifth share of map cells (min-max -> q99), HordeumGBS_site: geometric offset local 0.99 -> 0.92-0.94, reverse 0.96-0.98 -> 0.63-0.77; GF local 0.94 -> 0.49-0.72, reverse 0.50-0.65 -> 0.19-0.31; RDA local 0.75-0.76 -> 0.13, reverse 0.83-0.87 -> 0.61-0.81
15. **GWAS** - `configs`, `missing_strategy` (`DROP` by default; `MEAN`/`MEDIAN` fill the trait itself, see `docs/configuration.md`), `traits`, `snp_sets`; the distances, LD rule and promoter length inherit from `GEA.*` unless set, `combine_method` does not
16. **GEAxGWAS** - `region_distance` (Shiny filter bar default, falls back to `max(GEA, GWAS)`); `pairwise.window_size`, `pairwise.min_snps` for pairwise trait overlap table. Overlap regions/genes/enrichment are computed interactively in Shiny — not pipeline-side.
17. **haplotype** (lowercase, read only by the app's haplotype scan and viz) - `scan.regions_source`, `scan.regions_file`, `scan.top_regions`, `scan.min_snps`, `scan.min_group_size` (was MGMIN), `scan.min_haplotype_size` (was MINHAP), `scan.epsilon_range`, `scan.metadata_type`, `epsilon_selected`
18. **Simulation** - `enabled`, `source`, `truth_table`, `fitness.identity_table`, `fitness.gardens`: declares a simulated benchmark dataset with its truth set (absent = a real dataset)

### Output Organization

Organized by **module** (matching pipeline modes). Each module owns its plots and tables.

```
{PROJECT}_results/
├── Processing/tables/                     # metadata.tsv, filtering_summary.tsv (one row per filter step that ran:
│                                          # sample rows count the lists the filters wrote, SNP rows are plink's own
│                                          # report of filter_vcf's --geno, then --maf, replayed by rule filter_vcf_steps),
│                                          # sample_qc_by_site.tsv (missing calls and depth per sampling site, dropped
│                                          # samples included), sample_heterozygosity.tsv, relatedness_*.tsv; depth QC
│                                          # reads the raw input VCF's FORMAT/DP (the filtered VCF has none), 2026-10-30
├── PreStructure/
│   ├── plots/                             # pca.png, tracy_widom.png, cross_entropy_K{start}-{end}.png
│   │   └── K{k}/                          # structure_K{k}.png, pca_structure_K{k}.png, pop_diff_K{k}.png
│   └── tables/                            # tracy_widom.tsv (LEA's test per PCA axis), cross_entropy_K{start}-{end}.tsv
│       │                                  # (every K x run, best_run = the run extract_clusters.R takes), 2026-10-30
│       └── K{k}/                          # clusters_K{k}.tsv (Q-matrices)
├── climate/                               # mode=climate owns predictor characterization + spatial/varpart
│   ├── plots/                             # density_plot_present, correlation_heatmap, density_plot_future_*
│   ├── plots/{spatial,varpart}/           # dbmem_screeplot, varpart_venn (nested donut), px_barplot, dbmem_selection_path
│   ├── tables/present/                    # climate_present_all.tsv, _site.tsv, _site_scaled.tsv, climate_invariant_predictors.tsv
│   │                                      # (also written by mode=structure since 2026-10-30, so the app can strike chips after
│   │                                      # mode=climate refuses an invariant predictor), climate_correlation.tsv (the correlogram's matrix
│   │                                      # over every layer; the correlogram and density_plot_present draw Climate.predictors, c9edc9)
│   ├── tables/spatial/                    # dbmem_vectors.tsv, dbmem_diagnostics.tsv
│   ├── tables/varpart/                    # variance_partition (+ unit/n_units/df_env — fitted on ONE ROW PER SITE since 2026-09-13, audit ST1), climate_confounding (+ joint_p/n_sites), px_per_variable, dbmem_selected, dbmem_selection_path
│   │                                      # (both carry `selection` since 2026-10-30: forward_selection | fallback_best_marginal_r2 |
│   │                                      # not_selected | skipped_insufficient_sites; a table written earlier has no such column)
│   ├── tables/future/                     # climate_future_year{Y}_ssp{S}_site.tsv, _all.tsv
│   └── rasters/{present,future}/          # WorldClim .tif rasters (terra)
├── Traits/                                # mode=traits — phenotypic factor characterization, BOTH regimes
│   ├── plots/                             # density_plot_phenotypes, correlation_heatmap_traits,
│   │                                      # correlation_heatmap_traits_climate (standard only), trait_pairs
│   └── tables/                            # trait_summary.tsv, trait_invariant.tsv, trait_correlation.tsv,
│                                          # trait_climate_correlation.tsv (standard only): the correlograms' matrices as pairs
├── Structure/
│   ├── plots/piemap/                      # piemap_{bio}.png/svg/qs + _points.png/svg/qs (clear-map companion) + zoom/
│   ├── plots/piemap/{tajima_d,pi_diversity}/  # trait-scaled piemaps (optional)
│   ├── plots/pop_stats/                   # mantel_test, amova (optional)
│   └── tables/pop_stats/                  # tajima_d_by_pop, pi_diversity_by_pop, amova
├── PreGEA/                                # optional, mode=pregea — grid-level plots only, no per-rung files (EXCEPT RDA per-model artifacts below)
│   ├── plots/{structure,lfmm,emmax,rda,transfer}/
│   ├── plots/rda/models/pc{n}/            # per-Condition()-PC: biplot.png/svg, axis_screeplot.png/svg (Shiny RDA tab selector)
│   ├── tables/{structure,lfmm,emmax,rda}/
│   ├── tables/rda/models/pc{n}/           # per-Condition()-PC: axis_anova.tsv
│   ├── tables/pregea_recommendations.tsv  # one row per (method, param); read by GEA tab's method editor
│   └── tables/pregea_transfer_guard.tsv   # opt-in (PreGEA.TransferGuard.enabled)
├── GEA/
│   ├── GAPIT_native_output/{model}/       # raw GAPIT output files
│   ├── plots/manhattan/
│   │   ├── {method}/                      # manhattan_{trait}_K{k}_{adjust}.png/svg, qq_{trait}_K{k}_{adjust}.png/svg
│   │   └── combined/                      # manhattan_combined_K{k}.png/svg, qq_combined_K{k}.png/svg
│   ├── plots/enrichment/{trait}/          # region_{id}_dotplot/emapplot/cnetplot
│   └── tables/
│       ├── methods/{method}/              # {method}_pvalues_K{k}.tsv, _sig_snps_{adjust}.tsv, {method}_params_K{k}.tsv
│       │                                  # (_params_: the method's configs entry as resolved, one row per parameter with
│       │                                  # set_by; the K in these names is sNMF.k_best, not LFMM K / n_pcs, ce8cd4)
│       │                                  # {method}_lambda_K{k}.tsv: lambda_GC per trait + `correction` (genomic_control |
│       │                                  # rdadapt_gif | none: LFMM and RDA hold lambda near 1 by construction), 00d7a8;
│       │                                  # {method}_thresholds_K{k}.tsv: per trait the rule, threshold, n_tested (Bonferroni's
│       │                                  # family) and n_significant, from find_sig_snps.R's own function, bb27e1 (2026-10-30)
│       ├── selected_snps.tsv, selected_snps_per_trait.tsv (per-(SNP, trait) min p — feeds regions_per_trait's trait-scoped min_pvalue), regions_per_trait.tsv, regions_combined.tsv
│       ├── genes_per_region.tsv, genes_per_region_collapsed.tsv, genes_combined.tsv
│       └── enrichment/{trait}/            # GO enrichment TSVs per region
├── GWAS/                                  # same structure as GEA/ + phenomap piemaps
├── GEAxGWAS/
│   ├── plots/miami_combined_K{k}.{png,svg,_background.png,_coords.json}
│   └── tables/pairwise_{overlap_table,collapsed_snps}.tsv
│   # NOTE: overlap regions/genes/enrichment are fully interactive in Shiny (not pipeline-computed)
├── Maladaptation/
│   ├── plots/{method}/{SUFFIX}/           # cumulative_importance, overall_importance
│   │   └── {scenario}/                    # genetic_offset_piemap[_{tajima_d,pi_diversity,points,ranks}]; with forward_reverse (14c):
│   │       │                              # genetic_offset_reverse_piemap_{pies,points}, genetic_offset_forward_map; with
│   │       │                              # clipped_scale (14e): q99_{map} beside each local and reverse map
│   │       └── zoom/{coords}/             # zoomed piemaps (and their q99_ twins)
│   ├── tables/{method}/{SUFFIX}/          # {method}_diagnostics.tsv (gradient_forest: extrap + % cells outside the training range)
│   │   └── {scenario}/                    # genetic_offset_map, genetic_offset_site; with forward_reverse (14c):
│   │                                      # genetic_offset_{forward,reverse,reverse_map}.tsv; with random_sets (14d):
│   │                                      # genetic_offset_null{,_sites,_summary}.tsv. Files only, never new folders: the app
│   │                                      # reads every folder here as a method, run or scenario
│   └── tables/snp_sets_summary.tsv        # every stored SNP set: origin, strategy, clumping distance, n_snps, usable_for_offset,
│                                          # used, reason (used | below_min_offset_snps | not_listed), 922fa9 (2026-10-30)
├── haplotype_scan/{tag}/                  # clustree plots, selected_regions.tsv, scan_status.tsv
├── haplotype/{tag}/                       # crosshap_viz, boxplots, haplotype piemaps, assignment/frequency tables
├── pipeline_summary.tsv                   # all modes append here
├── _work/maf{}_miss{}_smiss{}/ld{}_win{}_step{}/  # parameterized intermediates
└── _intermediate/                         # internal: samples/, annotation/, enrichment/, {method}/{SUFFIX}/, haplotype/, qs_cache/, flags/
    ├── tmp/                               # every job's TMPDIR (R's tempdir(), fread(cmd = ) copies, mktemp): empty
    │                                      # after a clean run; an inherited TMPDIR or --default-resources tmpdir= wins (441eee)
    ├── run_records/                       # {mode}.json: what the mode last ran with (config + its sha256, command, git commit
    │                                      # and dirty paths, image when -e CLINEGO_IMAGE_ID is passed, gea/gwas method params);
    │                                      # history.jsonl: one line per finished run. Written by the Snakefile's
    │                                      # onstart/onsuccess/onerror (workflow/run_record.py), so never by -n (665953, 96ccfb)
    ├── {method}/{SUFFIX}/{scenario}/      # offset_raster.tif; with forward_reverse: reverse_offset_raster.tif + the new maps' .qs
    ├── geometric_offset/lfmm2_effects.qs  # LFMM2 effects of every locus (geometric_lfmm_effects; forward/reverse and the null)
    ├── random_sets/{set}/n{N}_seed{S}/    # draws.tsv (draw, seed, column, SNPID): Maladaptation.random_sets, one folder per set
    └── snp_sets/                          # curated SNP sets mode=maladaptation reads (Maladaptation.snp_sets)
        ├── manifest.json                  # app-saved sets only; the pipeline never writes it
        ├── {name}/                        # saved from the GEA tab: selected_snps.tsv + snp_set.yaml (record + config_snippet)
        └── {gea,gwas}.{name}/             # declared in GEA/GWAS.snp_sets, built by mode=gea/gwas (snp_set_declare →
                                           # snp_set_build, scripts/build_snp_set.R on the app's own selection lib
                                           # scripts/R/lib/snp_set_select.R): selected_snps.tsv, snp_set.yaml, declaration.json

{PROJECT}_logs/{module}/                   # per-module log directories: processing/ prestructure/ structure/ climate/
                                           # traits/ pregea/ GEA/ GWAS/ gea_x_gwas/ maladaptation/ snp_sets/
```

### Workflow Dependencies

**Pipeline flow**: Processing → PreStructure → Structure → Climate / Traits → PreGEA (optional) → GEA/GWAS → GEAxGWAS → Maladaptation

(Climate, Traits and PreGEA are all siblings — none is a hard input to another; the spatial Gradient Forest in Maladaptation depends on Climate's dbMEM/varpart outputs. Traits needs only Processing's `metadata.tsv`, except for its optional joint traits x climate correlogram, which needs Structure's climate extraction.)

Each mode is run separately via `--config mode=<MODE>`.

## Test Datasets (CRITICAL)

**SIMDATA is the main, primary testing dataset (`config_SIMDATA.yaml` / `SIMDATA_results/`).** All routine development and testing runs use SIMDATA — fast, self-contained, no ambiguity about what it contains.

Real-data projects (e.g. a specific WGS/GBS dataset) are **additional, on-demand validation** — not the default. There is no standing "TEST" project or config file anymore (2026-07-21: a leftover `config.yaml`/`TEST_results/` pairing under the generic name `TEST` collided with an unrelated Shiny-side project also named `TEST`, silently mixing two different datasets' outputs — see the CRITICAL note under Build and Run Commands). When a real dataset is needed:
- Create `config_<PROJECT>.yaml` naming the project after its actual VCF/dataset (e.g. `config_WBDC.yaml`, `project_name: WBDC`) — never the generic name `TEST`.
- This applies to both the CLI config and the Shiny app's own per-project `config_{project_name}.yaml` (written from the Home tab's Input Files section) — **keep the same project name and Input files in both, or don't reuse the name at all.**

| | **SIMDATA** |
|---|---|
| **Config** | `config_SIMDATA.yaml` |
| **Size** | 51 samples / 9 sites raw (50 samples after filtering), 350 SNPs raw / 337 filtered / 230 LD-pruned, 5 chr, 3 traits (height, flowering_time, disease_score) |
| **Speed** | Seconds to ~2 min |
| **Purpose** | Primary testing dataset — all routine development |
| **Features** | 3 original pops (Negev/TelAviv/Galilee) + 6 preGEA sites added by `scripts/add_pregea_sites.R` (spatially IDW-interpolated genotypes/phenotypes, inside the original coordinate bounding box so `Climate.climate_extent: auto` reuses the cached WorldClim raster), missing data test, climate-associated SNPs, GO terms, relatedness-test duplicate samples (`*_DUP`, `scripts/add_related_samples.R`) |

**`test_data/config_testdata.yaml` is a separate, tracked copy of SIMDATA for GitHub** (2026-08-19) — `data/` and `config_SIMDATA.yaml` are gitignored, so a fresh clone had no runnable dataset. `test_data/` ships copies of the SIMDATA VCF/metadata/GFF renamed to `testdata.*` (`project_name: testdata`), plus `config_testdata.yaml` (a copy of `config_SIMDATA.yaml` as it stood on 2026-08-19, with `Map.resolution: 2.5` — avoids a 10.4 GB WorldClim download on first clone; the two have drifted since, e.g. `GEA.snp_clumping_distance` is 1,000,000 bp in the test config, stated under that name since 2026-10-30 (it was the deprecated `region_distance`), and 100,000 in the local one on this machine). **Do not confuse the two**: `config_SIMDATA.yaml` is the local working config (37 GB WorldClim cache in `data/`, 30s resolution) — never edit `test_data/*` expecting it to affect local SIMDATA runs, and never point local dev at `test_data/`. See README "Test Dataset" section.
**Rebuilding SIMDATA from scratch** (it is gitignored — `data/` and `config_*.yaml` both are — so a fresh clone has no fixture; rebuilt 2026-08-15 after exactly that):
1. `Rscript scripts/generate_simdata.R data/` — writes **only** `data/SIMDATA.vcf` and `data/SIMDATA.gff3`
2. **Write `data/SIMDATA_metadata.tsv` by hand** — the generator does not produce it. Columns must be exactly `site sample latitude longitude height flowering_time disease_score` (both injector scripts below hardcode those trait names), sample names `NEG01-10`/`TAV01-10`/`GAL01-10`, and coordinates **identical within a site** (Negev 30.854/34.7826, TelAviv 32.0837/34.7817, Galilee 33.0128/35.4985) — `add_pregea_sites.R:74` asserts exactly 3 distinct `(site, lat, lon)` triples and dies otherwise
3. `Rscript scripts/add_related_samples.R` **then** `Rscript scripts/add_pregea_sites.R` — that order matters: the second excludes `_DUP` samples from its IDW anchor set
4. Write `config_SIMDATA.yaml` from `scripts/clinego.app/inst/config_default.yaml`; `sNMF.k_best: 3` is ground truth (3 simulated ancestral populations), not a cross-entropy guess
5. WorldClim: `data/wc2.1_30s/` is a cached 11 GB global extract — as long as it is present, `mode=structure` does no download

**Testing workflow**:
1. Make code changes to `Snakefile` or `scripts/*.R`
2. Test with SIMDATA (`config_SIMDATA.yaml`)
3. Only spin up a real-data project (its own `config_<PROJECT>.yaml`) for validation the user explicitly requests

### Retired: Láruson et al. 2022 — unusable as a GEA benchmark (2026-08-01)

Archived to `_archive/laruson/`. **Do not revive it for GEA benchmarking.** Two disqualifying properties, both confirmed from the Dryad archive's own simulation parameters and from our runs:

1. **No population structure.** SLiM parameters are `m = 0.2`, `n = 100` → Nm = 20 migrants/deme/generation, expected Fst ≈ 0.012. Measured: PC1 = 0.38% of variance, PC1–3 = 0.94%. Worse, **PC1/PC2 are just a rotation of the two environmental axes** (R²_env = 0.835 / 0.838; PC3 onward ≈ 0.006). There is no structure confounding the environment — the only structure present *is* the adaptive signal. Consequence: structure correction can only destroy signal (EMMAX `n_pcs` 0 → 3 collapses AUC-PR 0.580 → 0.052; RDA `condition_pcs` likewise), so the dataset cannot exercise or validate the pipeline's structure-correction machinery at all. It was built to test Gradient Forest genetic-offset prediction, not GEA.
2. **Truth set incompatible with our MAF filter.** `causal_mutations_pos_filtered.txt` lists causal variants already MAF-filtered by the authors at **MAF ≥ 0.01** (minimum causal MAF is exactly 0.010000), but the shipped VCF is their *unfiltered* one. At our `Filter.maf: 0.05` only **28 of 102** causal loci are testable; at 0.01 all 102 are. Any recall figure against the 102 denominator is capped at ~27% by construction.

Also: LD decays to r²=0.2 at **591 bp** (`r = 1e-5`, ≈5 Morgans over the 500 kb contig), so causal loci cannot be picked up via linked markers — and WZA is useless here (only 50 windows genome-wide).

The reusable parts were kept out of the archive: `benchmarks/lib_detection.R`, `eval_detection.R`, `sweep_thresholds.R`, `sweep_rda.sh`, `score_ladders.sh` are dataset-agnostic (they take any wide p-value table + a `chr/pos/category` truth table) and should be reused by the next simulation benchmark.

### Testing Guidelines

**CRITICAL - Preserve output directories**:
- **DO NOT** remove `SIMDATA_results/`, `SIMDATA_logs/` (or any other project's `_results/`/`_logs/`) between runs
- Snakemake skips rules with valid outputs (saves time)
- `download_climate_present` is very slow - preserve it!

**Force re-runs** (when needed):
- `snakemake -R <rule>` - Re-run rule + downstream
- `snakemake --forcerun <rule>` - Re-run only this rule
- `snakemake -F` - Force all rules

Prefer Snakemake flags over manually removing files.

### What cannot be tested on mac-studio (and the rule for it)

mac-studio is arm64 (colima, Virtualization.framework, 8 CPU / 16 GiB). The image is
**amd64-only** — `rocker/shiny:4.5` publishes no arm64 manifest — so every `docker run`
here is QEMU emulation, and some things simply do not work. **Verified 2026-08-21:**

| What | Symptom on mac-studio | Where it does work |
|---|---|---|
| `emmax-kin-intel64` / `emmax-intel64` | Used to **hang forever** after `Identified N individuals` / `nex = 0` — no crash, no exit, `docker run` sat there until killed. Every call site now goes through `scripts/emmax_run.sh`, which refuses to launch on an emulated x86-64 host and **fails in under a second** with the reason. Override for experiments: `-e ADAPTOGENE_ALLOW_EMULATED_EMMAX=1` (adds disabled thread affinity and MKL's sequential layer to the fixed environment every call gets; may still hang). | Linux (x86) |
| `mode=pregea` (end to end) | Fails at `pregea_kinship_pruned` (the EMMAX preflight, immediately — no longer a hang), which is upstream of `pregea_emmax_ladder` → `pregea_recommend`. The LFMM ladder, the RDA setup and the screeplot have no EMMAX dependency, so sub-targets that avoid that branch DO run — e.g. `snakemake … <file>` for `PreGEA/tables/rda/rda_predictor_collinearity.tsv`. **Still never verified end to end on any machine.** | Linux |
| `mode=gwas`, `mode=gea` with EMMAX in `association.configs` | Same preflight failure (was: same hang). GAPIT/LFMM/RDA methods are unaffected. | Linux |
| `docker build` | Random `gcc: internal compiler error: Segmentation fault … cc1` under QEMU, a different package each time. Retry — layers that compiled are cached, so each attempt resumes. ~11+ min. | native x86 |
| `-c4` on a heavy mode | OOM-kills the container (exit 137) inside the 16 GiB VM. Use `--workflow-profile workflow/profiles/lowmem` (cores 2 + a `mem_mb` budget that bounds concurrency; no rule declares `resources:` otherwise, so `-cN` is the only dial and it ignores memory entirely). A kill also leaves a Snakemake lock → `snakemake --unlock` (see Known Quirks). | bigger box |

**Always pass `--name` to `docker run` on this machine.** `--rm` removes a container that *exits*; killing the docker **client** (Ctrl-C, a timeout) leaves the **container** running, still holding the `{PROJECT}_results/` lock. Three orphans once fought over one results directory before anyone noticed. With `--name adaptogene-run` the orphan is one `docker stop adaptogene-run` away; without it, `docker ps` and guesswork.


Per-architecture EMMAX binaries do **not** fix this: architecture is a property of the
image, so inside an amd64 container `uname -m` is always `x86_64` and the arm64 binary
could not execute anyway. The only real fix is a multi-arch image (base would have to
move to `rocker/r-ver:4.5`, which does publish arm64, and the Shiny server layer
re-added by hand) — a project, not a task.

**THE RULE — when you cannot test something here, write it down, in both places:**

1. Add a row to the table above if it is a *new* class of mac-studio limitation.
2. Append a line to the ADAPTOGENE dossier's `## Findings` (`~/Orthidian/AGENTS.md` §13
   grammar) naming the rule/script that went unverified and why.

Never let "could not run it" quietly become "ran fine". A change that shipped untested
must say so where the next session will see it — a green review with an unverified
script in the diff is the exact failure this rule exists to prevent.

## Important Rules

1. **Image files may be viewed** (PNG, SVG, JPG) — the old ban ("User checks plots themselves") was lifted by the user on 2026-10-17. Look at a figure whenever a claim depends on what it shows; prefer the PNG (some region SVGs are 20–50 MB). The user still judges how a figure looks.
2. **Do NOT modify `Snakefile_old`** - Reference only
3. **Chromosome normalization** - Pipeline strips "chr" prefix early (chr1→1, chr2H→2H). Both VCF and GFF normalized in processing mode. All outputs use normalized names.
4. **Log every manual workaround to `docs/pipeline_improvement_requests.md`** — see below. This is mandatory in every session, not optional.

## MANDATORY: Log pipeline gaps as you hit them

**Whenever you have to work *around* the pipeline, append an entry to
[`docs/pipeline_improvement_requests.md`](docs/pipeline_improvement_requests.md) — in the same
session, at the moment you hit it, not at the end.**

The trigger is any of:

- **You wrote a helper script to obtain something the pipeline already computed but never wrote to
  disk.** (Canonical case: cross-entropy was rendered as a PNG only, so `sNMF.k_best` could not be
  chosen from pipeline output at all without extracting the values from the `.snmfProject` by
  hand. Fixed 2026-10-30: `PreStructure/tables/cross_entropy_K{start}-{end}.tsv`.)
- **You hand-built an output the pipeline cannot emit**, even though the logic exists somewhere in
  the codebase (e.g. `combine_sigsnps()` implements the ≥2-method consensus rule, but
  `SIGSNPS_METHOD` is hardcoded so batch mode can only union).
- **A config value was accepted at parse time and rejected at run time**, after other rules had
  already burned compute.
- **An output is misleading, stale, or contradicts a sibling output** in the same directory.
- **You needed a number to make a decision and no table contained it** — especially a dispersion
  or uncertainty measure that turns "the minimum is at X" into "the minimum is inside the noise".
- **Cross-run / cross-project comparison** beyond what `scripts/compare_results.R` does. Since
  2026-10-28 it compares two `_results/` trees file by file and cell by cell (project names
  normalised, `--tol`, exit 1 on any difference not listed in an `--expect` file; header in the
  script). A multi-arm design that needs more (a metric across arms, a rank comparison) is still a gap.

**Entry format:** what happened → why it cost something → what would fix it. Cite `file:line` when
known. Tag `[workaround]` and name the script when a script was written — those are the strongest
candidates, since the fix already exists and only needs adopting.

**This file is a request queue, not a changelog.** Under `CLAUDE.local.md`'s USE-ONLY mode you log
the request and move on; you do not implement it. The user decides later what graduates into the
pipeline. Do not let a gap live only in the session transcript — that is exactly what this file
exists to prevent.

## Common Development Tasks

### Adding a New Plot
1. Create `scripts/plot_<name>.R`
2. Add rule to appropriate `workflow/rules/{module}.smk`
3. Define output path in `O` dictionary (in `common.smk`)
4. Add to mode's target list in `get_targets()`
5. Test with SIMDATA, then TEST

### Adding a GEA/GWAS Association Method
1. Create `scripts/<method>.R`
2. Add entry to `workflow/methods/gea.py` (`GEA_METHODS` dict) with `engine`, `script`, and capability flags
3. Add config parameters if needed (in `common.smk` config parsing)
4. Test with SIMDATA

### Adding a Maladaptation Method
1. Add entry to `workflow/methods/maladaptation.py` (`MALADAPTATION_METHODS` dict) — fields: `engine`, `model_script`, `offset_script`, `cumimp_script`, `importance_script`, `supports_spatial`, `supports_random_model`
2. Add a new rule block in `workflow/rules/maladaptation.smk` using the `mala_*` template functions (e.g., `mala_model(method, ...)`, `mala_offset_piemap(method, ...)`) — output paths automatically land under `Maladaptation/{plots,tables}/{method}/{run_label}_{spatial_tag}/`
3. Add config block under `Maladaptation.methods.<method_name>:` in the relevant config YAML files
4. Forward/reverse (14c) and the random-SNP null (14d) are asked for every active method once their keys are on: give the method its offset space in `scripts/R/lib/offset_engines.R` (fit, positions, local offset rows), an adapter in `offset_forward_reverse.R` and in `offset_random_null.R` (their `switch(METHOD, …)`), and add it to `maladaptation.smk`'s `method` wildcard constraint
5. Test with SIMDATA

### Debugging Failed Rule
1. Check `{PROJECT}_logs/{module}/<rule_name>.log` (GEA and GWAS log to `GEA/` and `GWAS/`: their shared downstream rules can only name the folder by their `{source}` wildcard, 973468)
2. Verify input files exist and aren't empty
3. Re-run with `-p` flag for verbose output
4. Test R scripts interactively inside Docker

## Technical Details

### File Format Conversions
- **VCF → GENO/LFMM**: `vcf2lfmm.R` (LEA strips "chr" prefix - why we normalize early)
- **LFMM → VCF**: `lfmm2vcf.R`
- **VCF → TPED/TFAM**: the `tped_*` rules (plink, separate from emmax.R), always from the **sNMF-imputed**, `sNMF.imputed_maf`-filtered VCF (`W['vcf_imp_full']`, or `W['vcf_imp']` for the preGEA ladder) — never `vcf_filt`/`vcf_ld` nor the `*_raw` imputed VCFs; `tests/python/test_emmax_imputed_input.py` enforces both
- **VCF → GD/GM**: `vcf_to_gapit_numeric.R` (numeric 0/1/2 for GAPIT)
- **GFF3 → topr**: `gff2topr.py`
- **GFF3 → normalized.gff3**: `normalize_gff.py` — strips `chr` case-insensitively (the same rule `filter_vcf` applies to the VCF, whose plink calls all carry `--output-chr MT` so X/Y/MT stay letters) and **fails when the GFF and the filtered VCF share no contig name** (audit B1: a `Chr1`/TAIR10-style GFF used to yield an empty annotation with exit 0)

### Key R Packages
- **LEA** - sNMF, PCA, imputation
- **vcfR** - VCF manipulation
- **terra** (1.8-5) - Raster operations (replaced `raster` package — 64-bit, no overflow at 30s resolution)
- **gradientForest** - Landscape genomics
- **qvalue** - FDR correction
- **topr** (≥2.0.0) - Regional Manhattan plots
- **geodata** - WorldClim download
- **scattermore** - Fast Manhattan rendering (>30k SNPs)
- **enrichplot** - GO enrichment visualizations
- **ggraph** - Network plot support
- **GAPIT3** (tag GAPIT3.5) - GLM, MLM, CMLM, ECMLM, SUPER, MLMM, FarmCPU, BLINK

### Association Workflow
1. **EMMAX** - Mixed model with BN kinship (PCA covariates, full dataset). TPED and kinship are built from the sNMF-imputed matrix since 2026-10-04: fed the filtered VCF, `emmax-intel64` fills each missing call with the per-SNP mean of the observed dosages (measured: an R GLS reproduction matches EMMAX only at that fill value). Both binaries run through `scripts/emmax_run.sh`, which execs them under `env -i` with only `MKL_CBWR=COMPATIBLE OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`: their static Intel MKL otherwise gives p-values that follow the size of the process environment (one more container variable moved SIMDATA's GWAS EMMAX p-values by up to 7e-5 relative) and the thread count, and `MKL_CBWR` alone did not stop that (2026-10-29)
2. **LFMM** - Latent factor model (trains on LD-pruned, tests on full)
3. **GAPIT3** - 8 additional models (GLM, MLM, CMLM, ECMLM, SUPER, MLMM, FarmCPU, BLINK) via pre-computed GD/GM numeric format
4. **Combine** - Merge methods via `association.combine_method` (Sum/Overlap/single)
5. **Region clustering** - Per-trait and combined climate regions
6. **Gene annotation** - Genes within extended regions
7. **GO enrichment** - Per-region analysis with dotplot/emapplot/cnetplot

GAPIT models are auto-detected from config method names and routed through `gapit.R` with shared BN kinship + LEA PCA covariates. EMMAX/LFMM continue through their existing scripts. All methods produce standardized pvalue TSVs consumed by the same downstream rules.

### Phenotype Association Workflow (`mode=gwas`)
1. **prepare_phenotypes** - Extract traits from metadata columns 5+, handle missing values (MEAN/MEDIAN/DROP)
2. **Per-trait VCF subsetting** (DROP mode) - Subset VCF to samples with non-missing trait values
3. **TPED/Kinship** - Separate Snakemake rules (not inside R script) for TPED conversion and BN kinship computation
4. **EMMAX** - `emmax_phenotypes.R` receives pre-computed TPED, kinship, whole-dataset PCA projections
5. **GAPIT3** - Same 8 models as GEA; Path A: single call with all traits; Path B: per-trait calls with sample subset
6. **Combine** (DROP mode) - `combine_pheno_pvalues.R` merges per-trait results (per method)
7. **Downstream** - Reuses existing scripts: find_sig_snps, create_regions, find_genes, enrichment, manhattan
- Two paths: Path A (MEAN/MEDIAN, single sample set) vs Path B (DROP, per-trait `{pheno_trait}` wildcard rules)
- PCA: uses whole-dataset PCA projections (subsetted to trait samples in `emmax_phenotypes.R`)
- Config: `GWAS.*` inherits the distances, LD rule and promoter length from `GEA.*`, override only if different
- GAPIT DROP mode uses full-dataset GD + kinship; `gapit.R` subsets internally via `SAMPLES_SUBSET` arg

### GEA.configs / GWAS.configs Format
`GEA.configs` (and `GWAS.configs`) in config YAML is a list of `{method, adjust, threshold}` entries. Parsed into a dict mapping method name to `"adjust_threshold"` string. Controls which association methods run, their p-value adjustment, and significance thresholds.

The rules are `bonf | qval | top | toppct | custom`, all in `compute_pval_threshold()` (`scripts/R/utils/pval_threshold.R`), validated at parse time (`PVAL_ADJUSTMENTS`, `_THRESHOLD_VALID` in `common.smk`, mirrored by the app's `threshold_value_valid_for_type()`). `toppct` (since 2026-10-27) is `top` with N = ceiling(share/100 × the table's rows, NA rows included), the MVP benchmark's operating point (0.25 % per predictor, RDA 0.5 %). A rule name never contains `_`: every consumer splits `adjust_threshold` at the first underscore.

Declared SNP sets (`GEA/GWAS.snp_sets`) also take the strategy `Cross-method >=K` (k-of-n agreement, since 2026-10-27): at least K of the set's methods call within `clumping_distance`, its own call included, methods counted rather than cells, no chaining. It lives only in `snp_set_select.R` and `_SNP_SET_STRATEGIES`, never in `combine_method` (`combine_sigsnps.R` has no such branch). `Cross-method >=2` equals `Cross-method`; `>=3` of LFMM/EMMAX/RDA is the benchmark's 3/3 set. `Maladaptation.snp_sets: all` skips a set under 3 SNPs (`MIN_OFFSET_SNPS`, the RDA offset's floor) and an explicit list refuses one; the app's set picker uses the same floor.

### Imputation Strategy
- Uses sNMF Q-matrix (ancestry-informed); LEA `impute(method="mode")` writes hard 0/1/2 calls and never changes an observed call
- Happens twice: LD-pruned (for PCA/structure/climate and the preGEA EMMAX ladder) and full (for association)
- Every GEA/GWAS genotype consumer reads it — LFMM, RDA, GAPIT (GD **and** BN kinship) and EMMAX (TPED + kinship). Observed-call consumers: sNMF, LEA PCA, Tajima's D / π, the GF frequency refit
- **Then MAF-filtered again (`sNMF.imputed_maf`, since 2026-10-14).** `Filter.maf` ran on observed calls; imputation fills non-carriers' missing calls with the major allele, so the tested MAF can fall below it. `filter_imputed_maf_ld` / `_full` (`scripts/filter_imputed_maf.R`) write ONE aligned triple — `.lfmm` columns = `.vcfsnp` lines = `.vcf` body rows — under `{VCF_BASE}_K{K}imp_maf{X}.*`. The unsuffixed keys (`W['lfmm_imp']`, `W['vcf_imp']`, `W['lfmm_imp_full']`, `W['vcf_imp_full']`) point at the FILTERED set; `impute_*` / `lfmm2vcf_*` write the `*_raw` keys, read only by the filter. Blank/null = `Filter.maf`, 0 = off. Every consumer that labels imputed columns by position must take `W['vcfsnp_imp*']`, never `W['vcfsnp*']` — `tests/python/test_imputed_maf_wiring.py` enforces it; `gradient_forest_frequency` (observed matrix) is the one exception. Known limitation: climate-valid and GWAS DROP per-trait subsets drop samples, so their tested MAF can sit slightly below the threshold

### Path Management
- `W` - Working files (`_work/`, `_intermediate/`)
- `O` - Organized outputs (module-based: `GEA/plots/`, `PreStructure/tables/`, etc.)
- Module path constants: `MOD_PROCESSING`, `MOD_PRESTRUCT`, `MOD_CLIMATE`, `MOD_STRUCT`, `MOD_PREGEA`, `MOD_GEA`, `MOD_GWAS`, `MOD_GEAXGWAS`, `MOD_MALAD`
- Paths expand dynamically based on config parameters

## Snakefile Internals

### workdir
The main Snakefile includes `workflow/rules/common.smk` which sets `workdir: OUTDIR`, so all rule paths are relative to `{PROJECT}_results/`. The `W` and `O` dictionaries use absolute paths, so this mostly affects `shell:` directives that use relative paths.

### Path Dictionaries
- `W` dict: Working/intermediate file paths. Populated at parse time + dynamically by `add_kbest_paths()`, `add_association_paths()`, `add_maladaptation_paths()`.
- `O` dict: Organized output paths (plots/, tables/).
- Template functions (e.g., `clusters_table(k)`, `manhattan_plot(method, trait, adjust)`): For outputs parameterized by K, trait, or method.

To add a new output: add to the appropriate dict/function, add to `get_targets()` for the relevant mode, then create the rule.

### R Script Conventions
- Args parsed via `commandArgs(trailingOnly=TRUE)` positionally (args[1], args[2], etc.)
- Logging via `message()` (stderr, captured by Snakemake log)
- Libraries loaded at top; never installed in scripts
- `tryCatch()` for optional operations (enrichment plots that may fail with small data)
- All scripts executed as `Rscript /pipeline/scripts/<name>.R` inside Docker
- **CRITICAL: Always use `colClasses` when reading files with sample/site IDs via `fread()`**. Numeric sample IDs (e.g., `88`, `108`) cause `fread()` to infer integer type, breaking `%in%` and `left_join` against character VCF headers. Use `fread(..., colClasses = c("site" = "character", "sample" = "character"))` for metadata/sample files, or `fread(..., colClasses = "character")` for headerless sample lists.

### Known Quirks
- LEA's `vcf2lfmm()` silently strips "chr" prefix — this is why we normalize both VCF and GFF early
- LEA's `pca()` strips file extension and creates `{basename}.pca/` directory, and saves `{basename}.pcaProject` in the
  WORKING directory (the results tree root in a run): a test that calls it in-process must run it from a temp dir
- sNMF creates `.snmfProject` directory — must use `mode="new"` or `mode="continue"`
- `qvalue` can fail with small datasets — scripts fall back to `p.adjust`
- `emapplot` requires `pairwise_termsim()` called first (adds similarity matrix to enrichResult)
- `emapplot` and `cnetplot` need ≥2 enriched terms; `dotplot` works with 1+
- `download_climate_present` (WorldClim) is very slow — always preserve its output
- Dead `assoc_genes()`/`assoc_genes_collapsed()` template functions referencing undefined `GENE_DISTANCE` were removed — gene finding uses `find_genes_around_regions.R` directly
- Manhattan backgrounds always draw every SNP with `scattermore`; no config key sets a threshold (the documented `scattermore_threshold` was never read)
- scattermore 1.2 blurs its points with one thread per host core (`apply_kernel_rgbwt(threads = 0)`), past every cap a job sets (de7512: 194 threads in a 1-thread job on the 192-core lab). Every script that draws `geom_scattermore()` sources `scripts/R/utils/scattermore_threads.R`, which sets that default to the job's `OMP_NUM_THREADS`; `test-scattermore_threads.R` fails a script that draws one without it. Renders are byte-identical at any thread count, but the blur covers the whole raster whatever the SNP count, so a 1-thread plot job is slower than HEAD's borrowed cores (plot_manhattan on 24.5k SNPs: 17 s with 194 threads, 41 s with 1, 23 s with 4). Only `miami_plot`, the one job of mode=gea_x_gwas, takes `threads: CPU` (560 s on one thread, 268 s on four). The other plot rules stay at 1 thread: the combined Manhattans were tried at 4 and held up the per-trait plots beside them (gea 408 -> 439 s, gwas 270 -> 348 s at `-c4`)
- `ld_prune`'s sed strips `\t0_0_` while `filter_vcf` and `subset_vcf_pheno` strip `0_`. Measured (audit B29, 52289b): ld_prune reads the already-stripped `vcf_filt`, so its one `--const-fid` pass writes a SINGLE `0_` and the sed never matches; `W['vcf_ld']`, `W['vcf_imp']` and the other LD-pruned VCFs keep `0_NEG01`-style names. There is no doubled prefix. Readers of those names handle it explicitly: `amova.R` matches by id after stripping one leading `0_` (2026-10-29), `pregea_subset_vcf_pruned_climate` prefixes its `--keep` list. Do not change the sed: it would rewrite every LD-pruned VCF header those readers expect.

## Shiny App — golem Package (`scripts/clinego.app/`)

Interactive results viewer built as a **golem R package** using bslib (Bootstrap 5). The legacy `scripts/app.R` was deleted in 0bfc46b.

### Dev Mode (no Docker rebuild)

```bash
docker run --user $(id -u):$(id -g) --rm -e USER=pipeline -p 3838:3838 -v $PWD:/pipeline cline-go:latest \
  Rscript /pipeline/scripts/clinego.app/dev.R
```

`dev.R` sources all `R/*.R` files from the mounted volume at startup. Docker rebuild only needed when adding new R package dependencies to DESCRIPTION.

**Always restart the container after any R file change.** Shiny autoreload does not work reliably when files are modified from outside the container (inotify events from the host volume mount are not forwarded). Use `docker stop $(docker ps -q --filter ancestor=cline-go:latest) && docker run ...` — the restart takes ~10s and is the only reliable way to pick up changes.

**Input persistence in `renderUI` (UI rule):** When user-editable inputs live inside `renderUI`, they reset to their default value on every re-render. **Never silently discard a user's chosen parameter value.** For any input the user can modify that lives inside a `renderUI`:
- Store the user's value in a `reactiveVal` (captured with `observeEvent(..., ignoreInit = TRUE)`)
- Use the stored value as the input's `value` in the `renderUI` (fallback to config default when NULL)
- Show a visual "modified" indicator (amber `badge bg-warning` badge) when the value differs from **saved params** (`region_params.json`), NOT the config default. The badge means "current value doesn't match what produced the visible output". No badge when no computation has been done yet for the region.
- This rule applies to any parameter where users pick a specific value to run a computation (epsilon, distance thresholds, etc.)

**Exploratory parameter persistence (UX rule):** Exploratory parameters (region_distance, hap scan/viz params) are stored per-region in `{PROJECT}_results/_intermediate/region_params.json`, separate from the pipeline config YAML. When a computation (haplotype scan/viz) completes successfully, save the params used. When a region is selected, load saved params as input defaults. Config defaults shown only for new regions with no prior computations. Use `read_region_params()`, `save_region_params()`, `get_region_param()`, `set_region_param()`, `get_global_param()`, `set_global_param()` from `fct_region_params.R`. Global params (like `region_distance`) are keyed by module name. Complex parameter groups should have a "Reset to defaults" button (`btn-link text-muted`) that restores config YAML defaults.

**Playwright project switching:** The selectize.js project dropdown cannot be set with `Shiny.setInputValue()` or `playwright-cli select` — it ignores programmatic value changes. To switch projects in playwright-cli: click the dropdown container (`e14`), wait for the snapshot to reveal the option refs, then click the option ref directly (e.g. `playwright-cli click e274`).

### Visual Testing

**Playwright is allowed and encouraged for layout/visual checks — no need to ask per session.**
(Reversed 2026-08-14: the old blanket ban cost more than it saved. One 40-line script caught two
layout bugs — a flex-shrunk nav bar and a 12px page-level horizontal scroll — that parse checks,
Sass compilation and HTML inspection all passed clean.)

**How to invoke:** the `playwright-cli` wrapper named in the global CLAUDE.md is *not* on PATH on
this machine. Use plain `playwright` (1.58.0) or, for anything involving clicks and assertions,
the Python API — `python3` + `from playwright.sync_api import sync_playwright`. Browsers are
cached at `~/.cache/ms-playwright/`.

**What it is good for:** anything measurable in the DOM or visible in a screenshot — element
geometry, overflow/scroll behaviour at several viewport widths, computed styles, which pane is
active, whether a control is visible. Prefer *asserting* over eyeballing: screenshot for the look,
`page.evaluate()` for the facts.

**What it is still bad for:** deep stateful flows. The app's reactive dependencies and selectize.js
dropdowns make long scripted journeys brittle (a known one: the project dropdown ignores
`Shiny.setInputValue()` — you must click the container, wait for the option refs, then click the
option). Keep scripts short and single-purpose; do not build a UI regression suite out of them.

**Gotcha — scope your selectors.** The app nests navsets inside module panels, so a bare
`.tab-content > .tab-pane.active` matches an inner tabset, not the main one. Read
`#main_tabs`'s `data-tabsetid` and query
`.tab-content[data-tabsetid="<id>"] > .tab-pane.active` instead.

The user still reviews the actual design — send screenshots and wait for the verdict on anything
aesthetic. Playwright replaces the *mechanical* half of that loop, not the judgement half.

### Architecture

**Framework**: golem + bslib (Bootstrap 5). All plots served as static PNG/SVG images — no `.qs` dependencies.

**Manhattan performance**: Static background PNG (**all SNPs, all methods**, via scattermore, generated by pipeline) + lightweight plotly overlay (sig SNPs only, ~100-500 points). Pipeline outputs `_background.png` + `_coords.json` alongside normal plots. The background is the complete, static Manhattan cloud — the overlay only adds interactive highlight markers on top. Toggling a trait/method in the matrix removes the overlay marker; a faint ghost dot always remains in the background.

**Module files** (`R/`):
- `app_ui.R`, `app_server.R`, `run_app.R` — top-level app entry point
- `app_theme.R` — bslib Bootstrap 5 theme ("Precision Genomics": primary #1B7A6E, navbar #1A2332); `APP_COLORS` is the one place the app writes its colours (the SCSS reads the theme's Sass variables, R code reads `APP_COLORS`). Dark mode only since A4: `app_ui.R` sets `data-bs-theme="dark"` in `<head>`, there is no light theme and no toggle, and the SCSS has no light variant to keep in step
- `app_config.R` — `get_pipeline_path()` (option → golem-config.yml → env var → /pipeline)
- `fct_paths.R` — all output path functions, MOD_* constants
- `fct_discovery.R` — runtime discovery: `find_projects()`, `find_k_values()`, `find_assoc_methods()`, etc.
- `fct_config.R` — YAML config reader, `config_get()`, `%||%`
- `fct_data_loading.R` — TSV loaders, `load_cached()` with 200MB cachem cache
- `fct_manhattan.R` — `build_manhattan_plotly()`, coord alignment, `add_cum_pos()`
- `fct_labels.R` — `build_region_labels()`, `format_region_id()`, `format_hap_tag()`
- `fct_modules.R` — module registry: the single source of truth for top-level navigation (the module bar)
- `fct_config_schema.R`, `fct_config_writer.R` — config parameter schema for every tab; the working config written back to YAML
- `fct_pipeline.R` — launches Snakemake as a background process, parses `{project}_logs/.run.log` for progress
- `fct_regions.R`, `fct_combine.R`, `fct_overlap.R` — on-the-fly regions, combine strategies and GEA x GWAS overlap for interactive exploration
- `fct_threshold_rules.R`, `fct_region_params.R`, `fct_snp_sets.R` — per-cell significance rules; per-region parameter persistence; curated SNP sets
- `fct_help_notes.R`, `fct_method_registry.R`, `fct_model_compare.R` — plot help notes; the GEA method registry bridged from Python; offset-model comparison (`compare_offsets.R`)
- `fct_warnings.R` — amber warnings about data problems (Manhattan stripes, LD decay unreliable, identical / two-valued predictors and traits on the chips, samples without climate, cross-entropy without a minimum, the dbMEM fallback): pure rules on exact equalities or the pipeline's own rule, rendered by `warning_note()`, whose tooltip informs rather than teaches: what was found, item by item (which scan, predictor, trait or sample, which problem, its value), then at most one short clause and the Config line from the `warn_*` entry of `HELP_NOTES`; they never change an analysis
- `utils_ui.R`, `utils_dashboard.R` — `plot_placeholder()`, `region_info_bar()`, `help_note()` and the shared dashboard primitives
- `utils_helpers.R` — `file_ok()`, `resolve_adjust()`, `make_project_data()`, `safe_datatable()`
- `zzz.R` — loads the shared pipeline libraries into the package namespace at load time
- `mod_image_card.R` — reusable static image card (full-screen + SVG/PNG download)
- `mod_manhattan_overlay.R` — plotly overlay on background PNG; returns `selected_region` reactive
- `mod_region_explorer.R` — Region explorer: genes, GO enrichment, regional plot, haplotype scan and viz (used by the GEA, GWAS and GEA x GWAS tabs)
- `mod_piemap_viewer.R` — piemap display with bio/metric/zoom path resolution
- `mod_home.R`, `mod_processing.R`, `mod_prestructure.R`, `mod_structure.R`, `mod_climate.R`, `mod_traits.R`, `mod_pregea.R`, `mod_gea.R` (+ `mod_rda_details.R`), `mod_gwas.R`, `mod_gea_x_gwas.R` (+ `mod_pairwise_overlap.R`), `mod_maladaptation.R` — one tab per module
- `mod_config_sidebar.R`, `mod_create_project.R`, `mod_pipeline_runner.R`, `mod_dashboard_outputs.R` — config sidebar, New Project modal, Run/Stop/progress, dashboard-only outputs

**Region-centric design**: Clicking a sig SNP in any Manhattan → selects region → the Region explorer (`mod_region_explorer.R`) renders below (genes, GO enrichment, regional plot, haplotype viz). Same pattern in the GEA, GWAS and GEA x GWAS tabs.

**Haplotype tag resolution**: Tags are `{meta_type}_{source}` (e.g., `site_association`). Each association tab finds its matching haplotype tag by splitting on `_` and matching source part.

**Plotly source scoping**: Each `mod_manhattan_overlay` instance uses `ns("overlay")` as the plotly event source to prevent click events from cross-firing between Combined and Per-Method Manhattans.

### Piemap Pie/Points Toggle

Dense sampling makes pie charts overlap and occlude the raster/geography. Every geo piemap (Structure ancestry, Maladaptation genetic-offset, GWAS phenomap) is generated **twice** by the pipeline: the pie chart (main render) and a `*_points` companion (tiny dark dots marking sample locations only, via `plot_piemap.R`'s `use_points` branch). The Shiny app renders both and lets the user flip between them at runtime with a `bslib::input_switch("Points")` in each tab's `.control-bar` — no pipeline re-run needed.

- Points are **trait/metric-independent** (they only plot lon/lat) — one points file per background raster (per bio for Structure, per method/run_label/spatial_tag for Maladaptation, per project for GWAS phenomap), not per metric/trait/variant.
- `piemap_path()` and `pheno_piemap_path()` (`fct_paths.R`) take a `points = FALSE` param that resolves the companion filename and ignores `metric`/`trait` when TRUE. `gf_offset_piemap_path(..., variant = "points")` already works via its verbatim-variant branch — no change needed there.
- Structure's `_no_spatial_variance.flag` placeholder (climate var invariant across sites) is **bypassed** in points mode — points show geography, which stays meaningful even when the climate signal doesn't vary spatially.
- Maladaptation's map strip has a segmented **Pies | Points | Ranks** control (2026-11-02) instead of the Points switch; each view shows only when its PNG exists. The ranks map (`genetic_offset_piemap_ranks.png`, rule `plot_gf_offset_piemap_ranks`, `plot_piemap.R` argument 18 = the site table) labels each site with its offset rank: 1 = highest site-mean offset in `genetic_offset_site.tsv`, ties share the lower rank (the manuscript's rule). Like Points, it ignores zoom and variant.
- Maladaptation's points toggle ignores the zoom/variant selectors and always shows the project-level points file. Zoom maps live beside a run's offset maps, `{run}/{scenario}/zoom/{coords}/genetic_offset_piemap_{variant}.png` (`find_gf_zooms()`, `gf_offset_zoom_piemap_path()`; the selector looked for `{run}/zoom/*.png` and never showed until A1, a0a580).
- Before it, a **Local | Forward | Reverse** control (2026-12-04, `find_offset_types()`: Forward/Reverse only when their site tables exist; the pick kept in a `reactiveVal`). Reverse offers Pies | Points from its PNGs, Forward one arrows map, the variant and zoom selectors are Local only; the site table, range badge, card title, help note (`offset_forward_map`, `offset_reverse_map`) and download names follow the type. Paths: `gf_offset_piemap_path()`, `gf_site_table_path()`, `gf_map_table_path()` take `offset_type` (`local` | `forward` | `reverse`; Forward has no map table), `offset_value_column()` names each table's value column. The random-SNP null is its own collapsed accordion below "Cross-model comparison" (`load_offset_null()`, `gf_null_path(kind = summary|draws|sites)`, help note `offset_null`), rendered only for a run that has its tables. `delete_snp_set()` also removes `_intermediate/random_sets/{name}/` (`random_sets_dir()`).
- `Piemap.use_points` config key still exists but only governs the on-demand haplotype-viz piemaps (`fct_regions.R`) — it is NOT read by the Structure/Maladaptation/GWAS map rules, which always emit both renders.
- One pie (or point) per site, at the mean of its samples' coordinates, and round on the map (since 2026-10-30, `scripts/R/lib/piemap_geometry.R`): `coord_sf` stretches latitude by 1/cos(mid-latitude) on a lon/lat map, so each pie's longitude radius carries the same factor. The pies are polygons now, not `scatterpie`.
- Maladaptation's map strip ends with a **Full range | 99th pct** control (2026-12-04, `offset_scale_choices()`), offered only when the `q99_` twin (14e) of the map on screen exists, never on Forward; the pick is kept in a `reactiveVal`, Full range first. The card title gains " (99th percentile scale)", the download names `_q99`, the note a "99th pct" badge (help note `offset_scale_q99`), and the range badge's popover says the legend stops at the cells' 99th percentile. `offset_map_path()` resolves what the tab shows for one pick (type, view, variant, zoom, scale); `gf_offset_piemap_path()` and `gf_offset_zoom_piemap_path()` take `scale` (`full` | `q99`, `offset_scale_prefix()`).

### Piemap Sizing

Pipeline outputs piemaps at diverse aspect ratios — from small regional maps (e.g., Israel) to global projections (e.g., Arabidopsis 1001 genomes). The app handles this via CSS:
- `max-height: 70vh` prevents tall maps from pushing content off-screen
- `object-fit: contain` preserves aspect ratio in full-screen mode
- `width: auto; max-width: 100%` — natural size up to card width, no stretching
- No fixed pixel dimensions — the pipeline determines the map extent via `map.climate_extent`

When adding new map-type images, wrap the card in `htmltools::div(class = "piemap-container", ...)`.

### Conditional Content Display

When pipeline modules produce optional outputs (pop_stats piemaps, zoom maps, haplotype viz), the app hides controls/sections that have no data rather than showing empty placeholders:
- Build selector `choices` dynamically by checking `file_ok()` on each variant path
- If only one variant exists, hide the selector entirely (`return(NULL)`)
- Prefer "no selector" over "selector with one disabled option"
- Use `plot_placeholder(message, suggestion)` — the `suggestion` param adds a smaller line explaining which pipeline mode to run

**CRITICAL — selectInput inside cards**: Never wrap `selectInput` inside `bslib::card()` without `overflow: visible` on the card. Bootstrap 5 cards have `overflow: hidden` by default (for border-radius clipping), which hides selectize.js dropdown menus. The `.control-bar` CSS class in `custom.scss` handles this automatically — always use that class for inline control bars.

### Running the App

Two run paths, both verified 2026-09-10. Prefer **dev mode** for day-to-day work — it needs no
rebuild after an R file change. Use the **package mode** only to check that the installed
package itself is sound.

**Dev mode** (file path — `dev.R` sources `R/*.R` off the mount, `.onLoad()` never fires):
```bash
docker run --user $(id -u):$(id -g) --rm --name clinego_app -e USER=pipeline -p 3838:3838 \
  -v $PWD:/pipeline cline-go:latest Rscript /pipeline/scripts/clinego.app/dev.R
```

**Package mode** (`library(clinego.app)` → `.onLoad()` in `zzz.R` loads the shared libs):
```bash
docker run --user $(id -u):$(id -g) --rm --name clinego_prod -e USER=pipeline -p 3838:3838 \
  -v $PWD:/pipeline cline-go:latest R -e "clinego.app::run_app(host = '0.0.0.0', port = 3838)"
```

**Pass `host`/`port` directly — NOT `options = list(...)`.** `run_app(...)` already wraps its
`...` in `shinyApp(options = list(...))`, so the old documented form nested to
`options = list(options = list(host, port))`, which Shiny ignores: the app came up on a random
loopback port (observed: `127.0.0.1:7729`) and the published `-p` mapping went nowhere.

`-v $PWD:/pipeline` is required for **both** paths: the image contains no pipeline code (see the
marker comment at the app-install block in `Dockerfile`).

### Key Config Files
- `scripts/clinego.app/inst/golem-config.yml` — sets `pipeline_path: /pipeline`
- `scripts/clinego.app/DESCRIPTION` — package metadata + Imports

### Legacy App
- `scripts/app.R`, the shinydashboard monolith, was deleted in 0bfc46b (2026-04-08); `git show 0bfc46b^:scripts/app.R` still has it.

## TODO

### Unit Testing

Three testthat roots plus a Python root. **The default gate must be green before a merge.**
One command runs everything:

```bash
./tests/run_all.sh                                # the merge gate
./tests/run_all.sh --heavy                        # + the tool-dependent wrapper tests
./tests/run_all.sh --invariants SIMDATA_results   # + validate a results tree
```

**Three gates, three DIFFERENT contracts — do not confuse them:**

| gate | contract |
|---|---|
| default | **MUST be green.** Hermetic, no genomics tool, ~5 min. |
| `--heavy` | **EXPECTED green.** Needs plink / LEA / EMMAX / vcftools. Separated by RUNTIME and tool dependency, NOT by correctness. Run before publishing a pipeline version. |
| `--invariants` | **EXPECTED RED on `SIMDATA_results`.** Every violation maps to a filed defect; a fresh tree comes back clean since 2026-10-29. |

Heavy tests **fail, never skip**, on a missing tool (`require_tools()` uses `expect_true`): inside
the image plink/LEA/vcftools/EMMAX are all present, so absence means the image is wrong. And
because a separate root is invisible by construction, `tests/testthat/test-heavy-tier-registry.R`
runs in the DEFAULT gate and asserts the heavy tier's shape without running it — a deleted or
emptied heavy file turns the quick gate red.

It runs every suite to completion (never stops at the first failure), prints one line per
suite and exits non-zero if any failed. The suites individually:

```bash
# Tier 1 — scripts/R/lib + scripts/R/utils (the shared science) + Tier 6's CLI
# wrapper smoke tests. ~60 s.
docker run --rm --user $(id -u):$(id -g) -e USER=pipeline -v $PWD:/pipeline \
  cline-go:latest Rscript /pipeline/tests/run_tests.R

# The Shiny app package. ~40 s.
docker run --rm --user $(id -u):$(id -g) -e USER=pipeline -v $PWD:/pipeline \
  cline-go:latest Rscript -e 'setwd("/pipeline/scripts/clinego.app/tests"); source("testthat.R")'

# Tier 6 — scripts/*.py + workflow/methods/. stdlib unittest, NOT pytest. <1 s.
# -B keeps __pycache__ out of the mounted repo; -t puts tests/python on sys.path.
docker run --rm --user $(id -u):$(id -g) -e USER=pipeline -v $PWD:/pipeline \
  cline-go:latest python3 -B -m unittest discover -s /pipeline/tests/python -t /pipeline/tests/python

# The HEAVY root — opt-in, needs the genomics toolchain. ~1 min.
docker run --rm --user $(id -u):$(id -g) -e USER=pipeline -v $PWD:/pipeline \
  cline-go:latest Rscript /pipeline/tests/run_heavy.R
```

**Shared wrapper harness.** `tests/lib/wrapper_harness.R` holds the `fx_*` fixture builders and
the subprocess runner, sourced by BOTH `tests/testthat/test-cli-wrappers.R` (quick) and
`tests/heavy/test-heavy-wrappers.R`. Read it before adding a row. Two things there are
load-bearing and not obvious:
- **The cwd sandbox.** `run_wrapper(..., wd = )` runs each script in an empty throwaway dir and
  `expect_wrapper_ok()` asserts it is still empty afterwards. This — not a `git status` check — is
  the containment: `data/` and `*_results/` are both gitignored, so git is blind to exactly the
  writes that matter (`generate_simdata.R` defaulted `OUTDIR` to a relative `"data/"` until 2026-10-30; it now
  refuses to run without one, b9be33).
- **`fx_inter_dir()` returns a directory WITHOUT a trailing slash, on purpose.** Scripts used to
  join a directory argument with `paste0` and worked only because `common.smk` gives `INTER` and
  every plot/table dir a trailing slash; since 2026-10-29 (5c8fce) they join with `file.path`, and
  every row built on this fixture exercises the no-slash case. A new script must join its
  directory arguments with `file.path` too.

`add_related_samples.R` and `add_pregea_sites.R` must NEVER get a spec row — they take no argv and
rewrite the tracked SIMDATA fixtures in place. A denylist test enforces it rather than leaving it
to review.

**Baseline 2026-10-14, after declared SNP sets** (`GEA/GWAS.snp_sets`, measured on this tree with
the full gate incl. `--heavy`): `tests/` = **1525 passing / 8 skipped**, app = **926 / 2**,
python = **211 / 1 skipped**, heavy = **65 passing**, WARN 0. The libs increment is
`test-snp_set_select.R`, the `build_snp_set.R` wrapper row + content tests and Tier 5 Block 7b; app
+91 and python +44 are the SNP-set record/snippet/picker tests and `test_snp_set_declarations.py`.

Previous baseline 2026-10-14 (after the `sNMF.imputed_maf` tests): `tests/` = **1421 passing / 8
skipped**, app = **835 / 2**, python = **167 / 1 skipped**, heavy = **65 passing**, WARN 0.

Previous baseline as of 2026-10-03, **measured on the merged tree** (after the `/findings` sweep of the 11
open high-severity findings, rebased onto the benchmarks/SS-Clines line):
`tests/` = **1306 passing / 8 skipped**, app = **803 passing / 2 skipped**, python =
**149 tests / 1 skipped**, heavy = **62 passing**. WARN 0 in both R tiers. `run_tests.R` and
`run_heavy.R` both exit non-zero on any failure, so both are CI-able as-is.

This supersedes the previous entry's `~1229 / 11` *estimate*, which was never measured together —
the real merged figure is 1306/8, so roughly 77 of the increment came from the two lines meeting,
not from either alone. Do not extrapolate a merged baseline from a branch measurement again; the
gate is cheap and the estimate was off by more than any single change in it.

The sweep's own contribution: `tests/testthat/test-ld_decay_grouping.R` and
`test-wza_callability.R` (two new files, subprocess + CONTENT assertions, which is what the exit-0
wrapper rows structurally could not see), 5 extent cases in `tests/python/test_normalize_gff.py`,
and two heavy-tier contract tests — the plink `--double-id` FID/IID contract across three
sample-naming schemes, and sNMF seed reproducibility. Skips fell by TWO from the sweep: both
`region_distance.R` `group == group` quarantines in `test-known-bugs.R` now run (finding 240d18).
Tier 5's gene-finding block changed shape rather than count — it asserted a *measured divergence*
and now asserts plain agreement (finding f6dab7).

(Previous figures: 1217/12, 780/3, 82, 37 — the increments
are new rows for `compare_offsets.R`, `pregea_varpart.R` ×2, `write_summary.R (processing)` ×2,
`create_regions.R` with the per-trait table, the B1 plink+sed contract row in the heavy tier,
`tests/python/test_normalize_gff.py`, and app tests for `compare_scenario_label()` /
`load_gf_diagnostics()` / two path builders. Before that: 1064/19, 769/3, 74, 29 — the skips dropped
by SEVEN because that many quarantined defects were fixed and their `skip()`s deleted; see the
invariants table below, which fell from 41 violations to 3 in the same change. Before that:
1051/21, 749/7; and 934/18, 417/3.)

**THE APP PACKAGE IN THE IMAGE IS STALE BY DEFAULT — the gate installs it from the mount.**
`scripts/clinego.app/tests/testthat.R` is `library(clinego.app)` + `test_check("clinego.app")`, and
Tier 5 reaches the app through `clinego.app:::`. Left alone, both resolve against
`/usr/local/lib/R/site-library/clinego.app` — the copy baked in at `Dockerfile:180-182` — not
against `scripts/clinego.app/R/*.R` on the `-v` mount, so the gate reported on the previous build.
(Measured 2026-09-23 on a 9-day-old image: 12 of 402 app functions differed from the repo,
`load_gff_genes` and `compute_method_thresholds` among them.)

`tests/run_all.sh` therefore routes suites 1 and 2 through **`tests/with_app_from_mount.sh`**: it
`R CMD INSTALL`s the mounted package into `/tmp/clinego_applib`, puts that first on `.libPaths()`,
and **asserts** `find.package("clinego.app")` resolves there before exec'ing the suite. A failed
install fails the suite instead of falling back. Three things about it are not free choices:
- It exports **`R_LIBS`, not `R_LIBS_USER`.** rocker's `Renviron.site` sets
  `R_LIBS=site-library:library`, and `R_LIBS` precedes `R_LIBS_USER` on `.libPaths()`, so an
  `R_LIBS_USER` library loses to the image copy. The assertion caught exactly that.
- Do **not** swap in `remotes::install_local()` — it silently skips the install when the local
  SHA1 has not changed, leaving the target lib empty while `find.package()` still points at
  site-library.
- `docker build -t cline-go .` is still what makes the **image** current (package-mode Shiny
  uses the image copy). An app change invalidates the COPY at `:180`, so every layer after it rebuilds:
  tens of minutes, not the ~11 a cached rebuild takes. The gate no longer depends on it.

**The quick gate's warning baseline is ZERO**, and that is load-bearing rather than cosmetic: a
suite carrying standing warnings is one the next real warning hides in. No warning is suppressed
for the combine code any more: the data.table shallow-copy notice that every empty combine result
raised (`.empty_combined_snps_dt()` in `scripts/R/lib/combine_sigsnps.R`, 6b725e) is fixed, and
`test-combine_sigsnps.R` asserts the empty path is warning-free.

The 8 and the 2 are QUARANTINE counts (the 8 is 7 since 2026-10-30: bb27e1's `sig_snps.R`
diagnostics assertion runs). An increment that moves either is adding a `skip()`, and
the commit must name the filing it points at; a DECREMENT means a defect was fixed and its
correct-behaviour assertion now runs.

**Newly covered 2026-09-12**, closing gaps that were scoped out earlier on a premise that turned
out to be false:
- `scripts/R/utils/{manhattan_utils,theme_clinego,emmax_core}.R` and
  `scripts/R/lib/{enrichment,enrichment_plots}.R`. The recorded reason for skipping them
  ("globals + /pipeline paths at source time") was wrong — all of them `sys.source()` cleanly with
  zero symbol collisions. `emmax_core.R` is still sourced LOCALLY inside its own test file, for a
  real reason: `test_dir()` shares one environment, and that test rebinds `EMMAX_BIN` to
  `/bin/false` to exercise `run_emmax()`'s stop-on-nonzero contract.
- 18 more CLI wrappers (11 → 29 of ~40), including 9 plot scripts as exit-0 + non-empty-PNG
  smokes. The "needs a VCF/plink/LEA" classification was wrong for most of them:
  `plot_pca_structure.R` and `plot_pregea_screeplot.R` read LEA *output text* and never call
  `library(LEA)`.
- `workflow/methods/` registries — but only the two assertion families that are NOT value
  restatements (the existing docstring's objection stands for the rest): every declared script path
  is checked against the FILESYSTEM, and capability flags must agree with the script paths they
  imply.
- `scripts/R/utils/logging.R` remains deliberately untested: it is dead code (zero callers
  repo-wide, nothing sources it). Filed for deletion. A test would be its only caller.

**Tier 5 — app/pipeline equivalence** lives in
`tests/testthat/test-equivalence-app-pipeline.R` (33 tests, 73 assertions, 4 `skip()`ped).
It asserts the Shiny app and the Snakemake pipeline compute the same science across the
**five** divergence surfaces, and is the only place that does. Two facts about it matter
before editing:

- **Both sides load in one session without colliding**, which is what makes the file
  possible: `zzz.R:57-60` sources the shared libs into `asNamespace("clinego.app")` while
  `helper-libs.R:28-41` sources the pipeline libs into the test env. `combine_sigsnps`
  exists on **both** sides with different arity, so the app's must always be written
  `clinego.app:::combine_sigsnps`. Do **not** add `library(clinego.app)` to
  `helper-libs.R` — `test_dir()` sources every helper for the directory, so the whole
  pipeline suite would fail whenever the app is not installed; the skip is file-local.
- **The `qval` equivalence is asserted structurally, not live, on purpose.**
  `helper-libs.R:14` attaches `qvalue` and namespace lookup falls through to the search
  path, so the app's qval branch *works under this suite* while returning `NA` in
  production. The file asserts the cause instead — that `qvalue` is absent from the app's
  DESCRIPTION Imports. A live qval comparison there would pass and prove nothing.

**`--invariants` is opt-in and is EXPECTED to be red on `SIMDATA_results`**, which is why it is
not part of the default gate. `scripts/check_invariants.R` validates a `{PROJECT}_results/` tree against
`scripts/R/lib/invariants.R` — checks that must hold on ANY dataset (region/SNP consistency,
p-values in [0,1], chromosome names never re-acquiring a `chr` prefix, sample accounting that
closes, cross-module referential integrity, and — since 2026-09-13 — that a per-trait region's
`min_pvalue` is never below the trait's own best p, `per_trait_region_min_pvalue_below_own_trait`).
On `SIMDATA_results` it reports 1 violation once `mode=structure` has re-run there (2 until then), **a
defect already filed in `docs/pipeline_improvement_requests.md`**:

| count | check | filed as |
|---|---|---|
| 1 | `multiple_threshold_variants_on_disk` | RDA sig table orphaned by a threshold change |

**Was 2 until 2026-10-29**: `climate_predictor_count_disagrees` was fixed (2e7ba2: `write_summary.R`
counted the climate site table as `ncol - 4`, 16 for 19 predictors); `SIMDATA_results` still shows it
until `mode=structure` re-runs there. A fresh tree (the release windows' `SIMDATA_v_*`) has no
orphaned threshold variant either, so `--invariants` on one comes back clean.

**Was 3 until 2026-09-14**: `pairwise_table_references_unknown_trait` cleared because the full
sequential re-run put `mode=gea_x_gwas` after `mode=gea` again — it was a staleness artefact, not
a fixed defect, and it comes back whenever `mode=gea` is re-run alone.

**Was 41 until 2026-09-13**, when three fixes plus a `mode=gea` + `mode=gwas` re-run cleared 38 of
them: `overlap_traits_includes_own_trait` (14) and `overlap_snps_names_unknown_snp` (14) by the
`sig_snps.R` subject-side fix, and `duplicate_column_names` (10) by moving `.SDcols` out of `j` in
`genes_in_regions.R`. Fixing the library alone moves nothing — `--invariants` reads the TSVs on
disk, so the count only falls after the modes that wrote them are re-run.

On `SIMDATA_results`, a run that comes back **clean is itself a failure signal** — the orphaned
variant is confirmed present.
Any check name outside that table is new and must be triaged: a real defect gets filed, a
checker misreading a schema gets fixed. Never tune a check down to make the output green.

**The count may move on the next `--invariants` run, and not because the tree changed.**
`check_summary_counts()` ignored its `step` argument until 2026-09-14 (`step == step` inside the
data.table `i` is column-vs-column, always TRUE), so with both GEA and GWAS in
`pipeline_summary.tsv` the match was length 2 and every count check `next`ed out unrun, while with
only one module present the OTHER module's row was compared and the violation was keyed to the
step that was asked for. Now that the filter works, `summary_count_disagrees_with_table` fires
for the first time — treat anything new it reports as an untriaged finding, not as a regression
from this fix. In the same change the `exon_snp_count <= regions$snp_count` cap was **removed**,
not weakened: `exon_snp_count` is counted over the whole VCF
(`find_genes_around_regions.R:56`) while `snp_count` counts a cluster of SIGNIFICANT SNPs
(`regions.R:96`), so on any dataset with real exon coverage the cap reported ordinary data as an
error. It never fired only because SIMDATA hits no CDS. Two checks that follow from the row
itself replace it — `gene_snp_count_disagrees_with_ids` (error) and `exon_snp_outside_gene`
(warn).

The checkers are pure (data.tables in, a violations data.table out) and unit-tested against
hand-built fixtures in `tests/testthat/test-invariants.R` — each one paired: a clean fixture
that must return zero violations and a broken fixture that must return exactly the expected
violation. Those tests are **not** quarantined and must never be skipped; they assert that new
code fires, not that a defect exists.

`tests/` is a **non-package** root: it uses `test_dir()` plus
`tests/testthat/helper-libs.R`, which attaches the packages the libs assume (they never
call `library()` themselves — several need a bare `%>%`, `qvalue()` or `covRob()`) and
`source()`s them in dependency order. Add a new lib to that vector when you add one.
Both commands need `-v $PWD:/pipeline`; the image ships no pipeline code. Do **not** route
either through `dev.R` or prepend `.R_libs_dev` — that carries testthat 3.3.2 while the
image pins 3.2.3.

`tests/testthat/test-known-bugs.R` holds correct-behaviour assertions for defects that are
known and deliberately unfixed, each behind a `skip()` naming where it is filed. Fixing one
means deleting a `skip()` line. Never weaken a test there to match current output. The app
suite now uses the same convention — `test-fct_threshold_rules.R` carries one `skip()`ped
correct-behaviour assertion for the qvalue-not-in-Imports defect.

Every such `skip()` names `docs/pipeline_improvement_requests.md`, which is **gitignored** — a
fresh clone has the quarantined tests but not the queue they cite. The same filings are also in
the ADAPTOGENE testing track dossier's `## Findings`
(`~/Orthidian/projects/ADAPTOGENE/ADAPTOGENE-testing.md`); read them there when the local `docs/`
tree is absent.

**Tier 6 — Python + CLI wrappers** landed 2026-09-12, in two places. `tests/python/`
is a third suite (`unittest`, registered at `run_all.sh:70-78`) covering
`design_adequacy.py`'s hand-rolled eigensolver, `gff2topr.py` (subprocess only — it has no
`__main__` guard and `sys.exit()`s from its module body), every workflow file through Snakemake's own
parser (`test_smk_parse.py`, `snakemake --print-compilation`, 9f4c4a), and the one part of `workflow/methods/` that is code rather than data: `gwas.py`'s
comprehension filtering `GEA_METHODS` by `supports_phenotypes`. `tests/testthat/test-cli-wrappers.R`
smoke-tests **33 of the ~40** zero-function `commandArgs()` wrappers, asserting exit 0 and
non-empty declared outputs — the layer Tier 1 could not see. One row asserts a NON-zero exit:
`check_invariants.R` is a validator, so `quit(status = 1)` on an error-severity violation is its
contract, expressed through the spec's optional `expect_status` field.

**A green smoke row does not prove the interesting branch ran**, and three wrappers needed a
separate check at authoring time to establish that it did. `fit_ld_curve` degrades to LOESS and
then to `insufficient_data`, `pregea_recommend.R`'s three recommenders each have a fallback, and
`check_invariants.R` exits 1 on an uncaught R error exactly as it does on a real violation — all
of them writing the same files with the same status. Where a row targets a specific branch, run
the script directly once and read the output (`method = hill_weir`, the `rule` strings, the
violation report) rather than trusting the row. **No Dockerfile change was needed**: the image already ships python3.12 + numpy +
pandas + scipy + stdlib `unittest`, and pytest was deliberately not added (PEP 668 marker plus
cleaned apt lists make it a layer for no gain).

Six defects were filed from it, all in `docs/pipeline_improvement_requests.md`. The worst is
that `combine_pheno_pvalues.R` / `combine_selected_snps.R` never validate `length(args)`, so an
unquoted file-list argument shifts every positional and the script **overwrites one of its own
inputs and exits 0**.

Still missing: golden-file regression on SIMDATA outputs (see below), and smoke coverage for
the wrappers needing a VCF / plink / LEA / EMMAX / GAPIT / WorldClim, which are integration
runs rather than smoke tests.

**On golden files specifically**: no longer blocked (66f74e). The three known-wrong SIMDATA
outputs (`overlap_traits`/`overlap_snps`, exon/promoter counts) were fixed in 66ff928;
`find_significant_snps_per_trait()`'s diagnostics, **core-count-dependent** until 2026-10-30
(2 rows at `cpu=1`, 0 at `cpu>=2`), now come from each worker and are written as
`{method}_thresholds_K{k}.tsv` (bb27e1); sNMF takes the project seed (8d07b1). Two SIMDATA trees
built from scratch match in every TSV (release prep Phase 0, 2026-10-28: only logs, PDFs,
`.snmfProject`, `relatedness_mds.png` and cached `.qs` objects differ), and
`scripts/compare_results.R` compares a tree with such a reference. What is missing is the gate
step: a reference tree is ~266 MB, too big to commit, so the comparison runs per release window
(`docs/release/`, local), not in `run_all.sh`.

**On Shiny/pipeline equivalence**: the surface is larger than it looks. `zzz.R:39-42` shares
only `regions.R` and `pval_threshold.R` with the pipeline; gene finding (`fct_regions.R:67` vs
`genes_in_regions.R`), combining (`fct_combine.R` vs `combine_sigsnps.R`) and region distance
are **reimplemented** in the app, and nothing asserts the two agree.

See the "Regression tests for scientific outputs" objective in the ADAPTOGENE pipeline dossier
for the full tier plan.

### Exon/Promoter SNP Validation — fixed 2026-09-13
`.count_snps_in_features()` (`scripts/R/lib/genes_in_regions.R:174`) built its SNP id from
the plain, feature-side `s` column of `foverlaps(snps, feats)`, so `exon_snps` /
`promoter_snps` reported the **feature's start coordinate** and `exon_snp_count` /
`promoter_snp_count` counted features hit, not SNPs. Two SNPs at 120 and 130 inside a
100-200 exon yielded `1:100` and a count of 1. Now reads `i.s` (the SNP side), and both
quarantined assertions in `tests/testthat/test-known-bugs.R` run.

The promoter window is strand-aware in the same change: `read_gff()` keeps GFF3 field 7, and
the window is `[gene_end, gene_end + L]` on the `-` strand, `[gene_start - L, gene_start]`
otherwise (a gff_dt with no `strand` column is treated as `+`, so every existing caller is
unchanged). `strand` is therefore a new column in `genes_per_region.tsv` and its collapsed
sibling — no consumer reads those positionally, and `test-gff_parsing.R`'s two column-set
pins were updated to match.

**Still unvalidated end to end.** SIMDATA's GFF has 25 CDS features (no `exon`, so the CDS
fallback runs) and 33 minus-strand rows, but its 350 SNPs over 5 chromosomes put nothing
inside a CDS — every `exon_snp_count`/`promoter_snp_count` cell is still 0 after the fix.
The unit tests are the only evidence for both the SNP-id and the strand behaviour.

## Active Obsidian Project
- Project: ADAPTOGENE
- File: ~/Orthidian/projects/ADAPTOGENE/ADAPTOGENE.md
- Track: arabidopsis
- Track file: ~/Orthidian/projects/ADAPTOGENE/ADAPTOGENE-arabidopsis.md

## Permission Guidelines

### Allowed (no approval needed)
- `docker build` or `docker run` commands
- Reading any project files
- Writing/editing: `Snakefile`, `scripts/*.R`, `scripts/*.py`, `scripts/clinego.app/R/*.R`, `config*.yaml`, `CLAUDE.md`, `Dockerfile`
- Writing/editing test data: `data/SIMDATA*`
- Removing individual output files (prefer `-R`/`--forcerun`)

### Requires permission
- Removing entire `*_results/` or `*_logs/` directories
- Git operations (user handles manually)
- Modifying `Snakefile_old`
- Installing new R packages or changing Dockerfile versions

## graphify — DISABLED for this project

Do not use graphify (`graphify-out/`, `graphify query/path/explain/update`) in CLINE-GO. Use normal Grep/Glob/Explore instead, even for architecture/cross-module questions. `graphify-out/` may still exist on disk — ignore it, do not read `GRAPH_REPORT.md` or `wiki/index.md`, do not run `graphify update` after edits.
