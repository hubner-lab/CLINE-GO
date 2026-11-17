#!/usr/bin/env python3
"""numbers_addendum.py: the values of the Arabidopsis revision (2026-11-17) that the text may cite, each with its
file and cell, in the columns of ANALYSIS/<project>/section/numbers.tsv (key, value, file, cell, lines; lines empty).

Prefixes, none used by numbers.tsv:
  b.   GrENE-net's 22 blocks against every unit (known_regions.R: blocks_summary.tsv, blocks_by_unit.tsv)
  m.   the stretches where a GEA unit meets a GWAS unit (known_regions.R: gxg_meetings.tsv)
  d.   the data: filtering stages, the relatedness threshold, heterozygous calls, sites
  p.   the seven predictors
  gn.  GrENE-net's design, from its paper, Supplement and script, and the tables built from them
Values are printed as the text would print them: thousands with commas, kb with one decimal, and a distance under
10 kb in bp, as the section prints its pairs. Names keep the pipeline's (gea.union, two_of_three, lfmm, bio_1); the
text renames them. A value read from a sentence is checked against that line, so a changed source stops the script.
The PreGEA forward selection is left out: the text names PreGEA as an exploratory step without its results (user,
2026-11-17), and its RDA block did not run on this project.

Usage, from the repo root: python3 -I -B manuscript/arabidopsis/numbers_addendum.py [project]
Writes ANALYSIS/<project>/section/revision_2026-11/numbers_addendum.tsv; stops if a key of numbers.tsv recurs.
"""
import csv
import re
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PROJECT = sys.argv[1] if len(sys.argv) > 1 else "Arabidopsis1135it3"
RES = f"{PROJECT}_results"
REV = f"ANALYSIS/{PROJECT}/section/revision_2026-11"
LIT = "ANALYSIS/Arabidopsis1135/literature/grenenet"
PAPER = f"{LIT}/10.1126_science.adz0777.txt"
SUPPLEMENT = f"{LIT}/10.1126_science.adz0777_SM.txt"
GRENE_SCRIPT = "data/arabidopsis1135/sources/dl_grene/gh/GENOMIC_OFFSET_climate_distance_loo_prediction.R"
CONFIG = f"config_{PROJECT}.yaml"

rows = []


def stop(why):
    sys.exit(f"numbers_addendum.py: {why}")


def read(rel):
    with open(ROOT / rel, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def put(key, value, file, cell):
    rows.append({"key": key, "value": str(value), "file": file, "cell": cell, "lines": ""})


def line_of(rel, number, needle):
    """The cell for a value read from a sentence: line <number> of <rel>, which must hold <needle>."""
    with open(ROOT / rel, encoding="utf-8") as fh:
        text = fh.read().split("\n")
    if needle not in text[number - 1]:
        stop(f"line {number} of {rel} no longer holds {needle!r}")
    return f"line {number}"


def num(n):
    return f"{int(float(n)):,}"


def kb(bp):
    return f"{float(bp) / 1000:,.1f} kb"


def gap(bp):
    bp = int(float(bp))
    return f"{bp:,} bp" if bp < 10000 else kb(bp)


def span(chrom, start, end):
    return f"chr{chrom} {int(start) / 1e6:.2f}-{int(end) / 1e6:.2f} Mb"


def config_value(path):
    """A scalar of the config by its dotted path (the config is plain YAML of nested two-space blocks)."""
    lines = (ROOT / CONFIG).read_text().split("\n")
    depth, found = 0, None
    keys = path.split(".")
    for line in lines:
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        indent = (len(line) - len(line.lstrip(" "))) // 2
        if indent < depth:
            stop(f"{path} not in {CONFIG}")
        match = re.match(r"\s*([^:#]+):\s*(.*?)\s*(#.*)?$", line)
        if indent == depth and match and match.group(1) == keys[depth]:
            if depth == len(keys) - 1:
                found = match.group(2)
                break
            depth += 1
    if found is None:
        stop(f"{path} not in {CONFIG}")
    return found


# b. GrENE-net's blocks against every unit -------------------------------------------------------------------------
blocks_file = "data/arabidopsis1135/lists/grenenet_blocks.tsv"
blocks = read(blocks_file)
widths = sorted(int(b["end"]) - int(b["start"]) + 1 for b in blocks)
put("b.n", len(blocks), blocks_file, "rows")
put("b.min_gardens", ",".join(sorted({b["label"] for b in blocks})), blocks_file,
    "column label: gardens in which the block is significant (Table S13 sheet num_significant_garden_15)")
per_chr = {}
for b in blocks:
    per_chr[b["chr"]] = per_chr.get(b["chr"], 0) + 1
put("b.per_chr", ", ".join(f"chr{c} {n}" for c, n in sorted(per_chr.items())), blocks_file, "rows per chr")
put("b.width_min", kb(widths[0]), blocks_file, "smallest end - start + 1")
put("b.width_median", kb(statistics.median(widths)), blocks_file, "median of end - start + 1")
put("b.width_max", kb(widths[-1]), blocks_file, "largest end - start + 1")
put("b.width_total", kb(sum(widths)), blocks_file, "sum of end - start + 1 (the blocks do not overlap)")

summary_file = f"{REV}/tables/blocks_summary.tsv"
by_unit_file = f"{REV}/tables/blocks_by_unit.tsv"
by_unit = read(by_unit_file)
for r in read(summary_file):
    u, kind = r["unit"], r["kind"]
    put(f"b.{u}.touched", r["blocks_touched"], summary_file, f"unit {u}, column blocks_touched (of {r['n_blocks']})")
    put(f"b.{u}.touching", r["intervals_touching"], summary_file,
        f"unit {u}, column intervals_touching ({kind}s touching at least one block)")
    put(f"b.{u}.n", r["intervals_total"], summary_file, f"unit {u}, column intervals_total ({kind}s in all)")
    touched = [x["block"] for x in by_unit if x["unit"] == u and x["touched"] == "TRUE"]
    if touched:
        put(f"b.{u}.blocks", ", ".join(touched), by_unit_file, f"unit {u}: column block where touched is TRUE")
    if kind == "region":
        inside = [x["block"] for x in by_unit if x["unit"] == u and x["nearest_distance_bp"] not in ("", "NA")
                  and float(x["nearest_distance_bp"]) == 0]
        put(f"b.{u}.call_inside", len(inside), by_unit_file,
            f"unit {u}: blocks whose nearest significant SNP of the unit lies inside (nearest_distance_bp 0)")

# m. GEA x GWAS meetings ---------------------------------------------------------------------------------------------
gxg_file = f"{REV}/tables/gxg_meetings.tsv"
gxg = read(gxg_file)
put("m.n", len(gxg), gxg_file, "rows: stretches where a GEA unit and a GWAS unit overlap, overlapping meetings merged")
put("m.n_section", sum(1 for r in gxg if r["section_stretch"]), gxg_file,
    "rows with a section_stretch: the merged gxg.union.* rows of shared_regions.tsv")
put("m.n_new", sum(1 for r in gxg if not r["section_stretch"]), gxg_file, "rows without a section_stretch")
put("m.n_grew", sum(1 for r in gxg if r["grew"] == "TRUE"), gxg_file, "column grew TRUE: a section stretch that "
    "windows widened")
for r in gxg:
    k, where = f"m.chr{r['chr']}_{r['start']}", f"stretch {r['stretch']}"
    put(f"{k}.span", span(r["chr"], r["start"], r["end"]), gxg_file, f"{where}, columns chr, start, end")
    put(f"{k}.bounds", f"{r['chr']}:{num(r['start'])}-{num(r['end'])}", gxg_file, f"{where}, columns chr, start, end")
    put(f"{k}.kinds", r["meeting_kinds"], gxg_file, f"{where}, column meeting_kinds (GEA unit kind-GWAS unit kind)")
    if r["gea_sets"]:
        put(f"{k}.gea_sets", r["gea_sets"].replace(",", ", "), gxg_file, f"{where}, column gea_sets")
    if r["gea_wza_windows"]:
        put(f"{k}.gea_windows", r["gea_wza_windows"], gxg_file, f"{where}, column gea_wza_windows")
    if r["gwas_regions"]:
        put(f"{k}.gwas_regions", r["gwas_region_methods"], gxg_file, f"{where}, column gwas_region_methods")
    if r["gwas_wza_windows"]:
        put(f"{k}.gwas_windows", r["gwas_wza_windows"], gxg_file, f"{where}, column gwas_wza_windows")
    put(f"{k}.gea_calls", r["gea_calls_in_stretch"], gxg_file, f"{where}, column gea_calls_in_stretch")
    if 0 < int(r["gea_calls_in_stretch"]) <= 3:
        put(f"{k}.gea_call_ids", r["gea_call_ids"].replace(",", ", "), gxg_file, f"{where}, column gea_call_ids")
    if int(r["gwas_calls_in_stretch"]) > 0:
        put(f"{k}.gwas_calls", f"{r['gwas_calls_in_stretch']} ({r['gwas_call_by']})", gxg_file,
            f"{where}, columns gwas_calls_in_stretch, gwas_call_by")
    if int(r["gea_calls_in_stretch"]) > 0:
        put(f"{k}.gea_methods", r["gea_call_methods"], gxg_file, f"{where}, column gea_call_methods")
        put(f"{k}.gea_predictors", r["gea_call_predictors"].replace(",", ", "), gxg_file,
            f"{where}, column gea_call_predictors")
        put(f"{k}.gea_min_p", f"{float(r['gea_call_min_p']):.1e}", gxg_file, f"{where}, column gea_call_min_p")
    if r["closest_distance_bp"] not in ("", "NA"):
        put(f"{k}.gap", gap(r["closest_distance_bp"]), gxg_file, f"{where}, column closest_distance_bp")
        put(f"{k}.gea_call", f"{r['closest_gea_call']} ({r['closest_gea_methods']})", gxg_file,
            f"{where}, columns closest_gea_call, closest_gea_methods")
        put(f"{k}.gwas_call", f"{r['closest_gwas_call']} ({r['closest_gwas_methods']} on {r['closest_gwas_trait']})",
            gxg_file, f"{where}, columns closest_gwas_call, closest_gwas_methods, closest_gwas_trait")
        put(f"{k}.pair_in_stretch", r["pair_in_stretch"], gxg_file, f"{where}, column pair_in_stretch")
    else:
        put(f"{k}.pair_note", r["pair_note"], gxg_file, f"{where}, column pair_note (no closest pair)")
    if r["classic_genes"]:
        put(f"{k}.classic", r["classic_genes"], gxg_file, f"{where}, column classic_genes")
    if r["grenenet_blocks"]:
        put(f"{k}.block", r["grenenet_blocks"], gxg_file, f"{where}, column grenenet_blocks")

# d. Data ------------------------------------------------------------------------------------------------------------
fs_file = f"{RES}/Processing/tables/filtering_summary.tsv"
stages = {r["stage"]: r for r in read(fs_file)}
for key, stage, column in [
    ("d.acc_raw", "Raw VCF", "n_samples"),
    ("d.acc_sample_miss", "After sample missingness filter", "n_samples"),
    ("d.acc_related", "After relatedness filter", "n_samples"),
    ("d.snp_raw", "Raw VCF", "n_snps"),
    ("d.snp_miss", "After SNP missingness filter", "n_snps"),
    ("d.snp_maf", "After MAF + SNP missingness filter", "n_snps"),
    ("d.snp_ld", "After LD pruning", "n_snps"),
]:
    put(key, num(stages[stage][column]), fs_file, f"stage {stage}, column {column}")
reports = sorted((ROOT / RES / "_work").glob("*/*imp_maf*_report.tsv"))
if len(reports) != 1:
    stop(f"expected one imputed-MAF report of the full SNP set, found {len(reports)}")
report_file = str(reports[0].relative_to(ROOT))
report = read(report_file)[0]
put("d.snp_tested", num(report["n_snps_after"]), report_file,
    f"column n_snps_after (sNMF.imputed_maf {report['threshold']} on the imputed matrix)")
put("d.snp_imputed_maf_removed", num(report["n_snps_removed"]), report_file, "column n_snps_removed")

threshold = config_value("Filter.relatedness")
put("d.rel_threshold", threshold, CONFIG, "Filter.relatedness")
rel_dir = f"ANALYSIS/{PROJECT}/relatedness"
rel_summary = read(f"{rel_dir}/summary.tsv")[0]
put("d.rel_pairs", num(rel_summary["pairs"]), f"{rel_dir}/summary.tsv",
    f"column pairs (accession pairs over the {rel_summary['samples']} accessions the relatedness filter saw)")
put("d.rel_snps", num(rel_summary["snps_pruned"]), f"{rel_dir}/summary.tsv",
    "column snps_pruned (the SNPs plink's IBS ran on)")
put("d.rel_ibs_median", f"{float(rel_summary['ibs_median']):.3f}", f"{rel_dir}/summary.tsv", "column ibs_median")
at = [r for r in read(f"{rel_dir}/thresholds.tsv") if float(r["threshold"]) == float(threshold)]
if len(at) != 1:
    stop(f"no row for {threshold} in thresholds.tsv")
put("d.rel_pairs_above", at[0]["n_pairs_above"], f"{rel_dir}/thresholds.tsv", f"threshold {threshold}, n_pairs_above")
put("d.rel_removed", at[0]["n_removed"], f"{rel_dir}/thresholds.tsv", f"threshold {threshold}, n_removed")
put("d.rel_founders_removed", at[0]["founders_removed"], f"{rel_dir}/thresholds.tsv",
    f"threshold {threshold}, founders_removed")
density = read(f"{rel_dir}/density.tsv")
empty = [r["bin"] for r in density if float(threshold) - 0.0035 < float(r["bin"]) < float(threshold) + 0.0005
         and int(r["pairs"]) == 0]
put("d.rel_empty_bins", f"{empty[0]}-{empty[-1]}", f"{rel_dir}/density.tsv",
    f"bins of width 0.001 (lower edge) holding 0 pairs, from {empty[0]} to {empty[-1]}")
pairs_file = f"{RES}/Processing/tables/relatedness_pairs.tsv"
below = above = None
with open(ROOT / pairs_file) as fh:
    next(fh)
    for line in fh:
        value = line.rstrip("\n").rsplit("\t", 1)[1]
        if float(value) < float(threshold):
            if below is None or float(value) > float(below):
                below = value
        elif above is None or float(value) < float(above):
            above = value
put("d.rel_ibs_below", below, pairs_file, f"largest IBS below {threshold}")
put("d.rel_ibs_above", above, pairs_file, f"smallest IBS at or above {threshold}")

vcf = config_value("Input.dir").rstrip("/") + "/" + config_value("Input.vcf")
with open(ROOT / vcf) as fh:
    for line in fh:
        if line.startswith("#CHROM"):
            put("d.vcf_samples", num(len(line.rstrip("\n").split("\t")) - 9), vcf, "#CHROM header fields after FORMAT")
            break
# The count comes from one full scan (115 GB): LC_ALL=C grep -c -E $'\t(0[|/]1|1[|/]0)(:|\t|$)' on 2026-11-17.
put("d.het_records", "0", vcf,
    "records holding a 0|1, 1|0, 0/1 or 1/0 genotype in any sample (grep -c over the whole file, 2026-11-17)")
het_file = f"{RES}/Processing/tables/sample_heterozygosity.tsv"
het = read(het_file)
put("d.obs_het_zero", f"{sum(1 for r in het if float(r['obs_het']) == 0)} of {len(het)}", het_file,
    "rows with obs_het 0, of all rows")
adequacy_file = f"{RES}/climate/tables/present/design_adequacy.tsv"
adequacy = {r["metric"]: r["value"] for r in read(adequacy_file)}
put("d.sites", adequacy["n_sites"], adequacy_file, "metric n_sites (30-arc-second cells)")
put("d.singleton_sites", adequacy["n_singleton_sites"], adequacy_file, "metric n_singleton_sites (one accession)")
metadata_file = f"{RES}/Processing/tables/metadata.tsv"
per_site = {}
for r in read(metadata_file):
    per_site[r["site"]] = per_site.get(r["site"], 0) + 1
put("d.sites_two", sum(1 for n in per_site.values() if n == 2), metadata_file, "sites holding two accessions")
put("d.site_max", max(per_site.values()), metadata_file, "accessions at the largest site")

# The structure figure (revision_figures.R): runs, Tracy-Widom, PCA shares, cluster sizes.
ce_files = sorted((ROOT / RES / "PreStructure" / "tables").glob("cross_entropy_K*-*.tsv"))
if len(ce_files) != 1:
    stop(f"expected one cross-entropy table, found {len(ce_files)}")
ce_file = str(ce_files[0].relative_to(ROOT))
ce = read(ce_file)
runs_per_k = {r["K"] for r in ce}
put("d.ce_runs", f"{len(ce) // len(runs_per_k)} per K, {len(ce)} in all", ce_file, "rows per K and rows")
tw_file = f"{RES}/PreStructure/tables/tracy_widom.tsv"
tw = read(tw_file)
first_ns = next(r for r in tw if r["tw_pvalue"] in ("", "NA") or float(r["tw_pvalue"]) >= 0.05)
put("d.tw_first_ns", f"{first_ns['axis']} (p {float(first_ns['tw_pvalue']):.3f})", tw_file,
    "first axis with tw_pvalue at or above 0.05")
for r in tw[:4]:
    put(f"d.pc{r['axis']}_var", f"{100 * float(r['variance_fraction']):.1f} %", tw_file,
        f"axis {r['axis']}, column variance_fraction x 100")
k_best = config_value("sNMF.k_best")
clusters_file = f"ANALYSIS/{PROJECT}/k_evidence/clusters.tsv"
sizes = sorted(((r["cluster"], int(r["n_main"])) for r in read(clusters_file) if r["K"] == k_best),
               key=lambda x: -x[1])
put(f"d.k{k_best}_sizes", ", ".join(f"{c} {n}" for c, n in sizes), clusters_file,
    f"K {k_best}, column n_main (accessions whose largest ancestry share is the cluster), descending")

# p. The seven predictors -----------------------------------------------------------------------------------------
predictors = config_value("PreGEA.predictors").split(",")
put("p.set", ", ".join(predictors), CONFIG, "PreGEA.predictors (also the RDA set and Maladaptation.predictors)")
put("p.n", len(predictors), CONFIG, "PreGEA.predictors, count")
corr_file = f"{RES}/climate/tables/present/climate_correlation.tsv"
pairs = [r for r in read(corr_file) if r["factor_1"] in predictors and r["factor_2"] in predictors]
if len(pairs) != 21:
    stop("climate_correlation.tsv does not hold the 21 pairs of the seven predictors")
top = max(pairs, key=lambda r: abs(float(r["r"])))
put("p.max_r", f"{abs(float(top['r'])):.3f}", corr_file, "largest |r| over the 21 pairs of the seven")
put("p.max_r_pair", f"{top['factor_1']} and {top['factor_2']} (r = {float(top['r']):.3f})", corr_file,
    "the pair holding the largest |r|")
put("p.r_basis", f"{num(top['n_obs'])} {top['basis']}", corr_file, "columns n_obs and basis (one row per site)")
diag_file = f"{RES}/GEA/tables/methods/RDA/RDA_diagnostics_K{config_value('sNMF.k_best')}.tsv"
diag = {r["key"]: r["value"] for r in read(diag_file)}
put("p.max_vif", f"{float(diag['max_vif']):.1f}", diag_file, "key max_vif (vegan vif.cca on the GEA RDA)")
put("p.vif_flagged", diag["vif_flagged_predictors"] or "none", diag_file,
    "key vif_flagged_predictors (scripts/rda.R flags VIF > 10)")
put("p.cfg_collinearity_r", f"{float(config_value('PreGEA.Advanced.collinearity_r')):g}", CONFIG,
    "PreGEA.Advanced.collinearity_r")
put("p.cfg_vif_max", f"{float(config_value('PreGEA.Advanced.vif_max')):g}", CONFIG, "PreGEA.Advanced.vif_max")
design = "docs/design/arabidopsis-1001g.md"
cell = line_of(design, 99, "max |r| 0.54, VIF не больше 4.1")
put("p.design_max_r", "0.54", design, f"{cell}: the set at design time (the line names no sample set)")
put("p.design_max_vif", "4.1", design, cell)
put("p.design_eight_vif", "6.6", design, line_of(design, 99, "он дал бы 8 предикторов с VIF до 6.6"))

# gn. GrENE-net ---------------------------------------------------------------------------------------------------
gardens_file = "data/arabidopsis1135/garden_sites.tsv"
gardens = read(gardens_file)
names = {"US": "United States", "GERMANY": "Germany", "SPAIN": "Spain", "FRANCE": "France", "AUSTRIA": "Austria",
         "ISRAEL": "Israel", "ESTONIA": "Estonia", "NORWAY": "Norway", "POLAND": "Poland", "GRECE": "Greece",
         "NETHERLANDS": "Netherlands"}
continent = {"US": "North America", "ISRAEL": "Asia"}
countries = {}
for g in gardens:
    if g["country"] not in names:
        stop(f"unknown country {g['country']} in {gardens_file}")
    countries[g["country"]] = countries.get(g["country"], 0) + 1
put("gn.gardens", len(gardens), gardens_file, "rows")
put("gn.gardens_started", "43", PAPER, line_of(PAPER, 450, "The map shows 43 gardens (sites)"))
put("gn.countries", len(countries), gardens_file, "distinct country")
put("gn.country_counts",
    ", ".join(f"{names[c]} {n}" for c, n in sorted(countries.items(), key=lambda x: (-x[1], names[x[0]]))),
    gardens_file, "column country (GRECE in the file is Greece)")
by_continent = {}
for c, n in countries.items():
    by_continent[continent.get(c, "Europe")] = by_continent.get(continent.get(c, "Europe"), 0) + n
put("gn.continents", ", ".join(f"{k} {v}" for k, v in sorted(by_continent.items(), key=lambda x: -x[1])),
    gardens_file, "column country grouped by continent (Israel: Asia)")
founders_file = "data/arabidopsis1135/founder_sites.tsv"
founders = read(founders_file)
put("gn.founders", len(founders), founders_file, "rows")
put("gn.founders_paper", "231", PAPER, line_of(PAPER, 230, "founder genotypes: 231 A. thaliana accessions"))
in_metadata = {f["sample"] for f in founders if f["in_metadata"] == "TRUE"}
put("gn.founders_in_metadata", len(in_metadata), founders_file, "in_metadata TRUE")
kept ={r["sample"] for r in read(metadata_file)}
put("gn.founders_kept", len(in_metadata & kept), f"{founders_file} and {metadata_file}",
    "founders with in_metadata TRUE among the project's accessions")
put("gn.trays", "12", PAPER, line_of(PAPER, 222, "At each location, 12 inde-"))
put("gn.seeds_per_tray", "~15,000", PAPER, line_of(PAPER, 229, "sown with ~ 15,000 seeds"))
put("gn.seeds_per_tube", "~5,000", PAPER, line_of(PAPER, 449, "~5000 seeds"))
put("gn.tubes_per_tray", "3", PAPER, line_of(PAPER, 449, "Each experimental tray was sown with three tubes"))
put("gn.sowing", "every 2 weeks throughout fall 2017", PAPER, line_of(PAPER, 449, "every 2 weeks throughout fall 2017"))
put("gn.plots", "325", "manuscript/arabidopsis/offset_eval.R",
    line_of("manuscript/arabidopsis/offset_eval.R", 50, "n_replicates_all <- 325L")
    + ": generation-1 replicates, garden 33 left out as in GrENE-net's script")
put("gn.garden_left_out", "33", GRENE_SCRIPT, line_of(GRENE_SCRIPT, 23, "filter(!site==33)"))
put("gn.fitness", "p1/p0", GRENE_SCRIPT, line_of(GRENE_SCRIPT, 52, "true <- (df$pt1)/df$pt0"))
put("gn.go_train_gardens", "29", SUPPLEMENT, line_of(SUPPLEMENT, 606, "allele frequency changes observed in 29 gardens"))
put("gn.go_climate", "BIO1", SUPPLEMENT, line_of(SUPPLEMENT, 607, "temperature gradient (BIO1)"))
put("gn.climate_source", "ERA5-Land", SUPPLEMENT, line_of(SUPPLEMENT, 315, "ERA5-Land climatic data"))
put("gn.reference", "TAIR 10.1", SUPPLEMENT, line_of(SUPPLEMENT, 269, "reference genome TAIR 10.1"))
put("gn.gff_build", "TAIR10", "data/Arabidopsis_1001G.gff3",
    line_of("data/Arabidopsis_1001G.gff3", 9, "#!genome-build The Arabidopsis Information Resource TAIR10"))
gene_log = "ANALYSIS/Arabidopsis1135/runlogs/build_gene_lists.log"
cell = line_of(gene_log, 4, "837 genes in Table S14, 837 of them inside the blocks on our GFF")
put("gn.s14_genes", "837", gene_log, cell)
put("gn.s14_genes_inside", "837", gene_log, cell + ": inside the 22 blocks on our GFF")

# Write -----------------------------------------------------------------------------------------------------------
existing = {r["key"] for r in read(f"ANALYSIS/{PROJECT}/section/numbers.tsv")}
keys = [r["key"] for r in rows]
if len(set(keys)) != len(keys):
    stop("a key recurs in the addendum")
if existing & set(keys):
    stop(f"keys of numbers.tsv recur: {sorted(existing & set(keys))}")
out = ROOT / REV / "numbers_addendum.tsv"
with open(out, "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=["key", "value", "file", "cell", "lines"], delimiter="\t",
                            lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
print(f"wrote {out.relative_to(ROOT)} ({len(rows)} rows)")
