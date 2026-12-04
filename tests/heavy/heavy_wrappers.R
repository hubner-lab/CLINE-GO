# HEAVY-tier wrapper specs — the ones that need a genomics toolchain.
#
# Kept in a side-effect-free file of its own so that BOTH the heavy test
# (tests/heavy/test-heavy-wrappers.R) and the quick-tier registry canary
# (tests/testthat/test-heavy-tier-registry.R) can read the table. The canary is
# the reason this file must stay free of tool calls at source time: it runs in the
# default gate, where none of these tools is exercised.
#
# CONTRACT: the heavy tier is EXPECTED GREEN. It is separated from the quick gate
# by RUNTIME and tool dependency, not by correctness — unlike --invariants, which
# is expected red by design. A missing tool is therefore a FAILURE here, never a
# skip: inside cline-go:latest plink, LEA, vcftools and the EMMAX binaries are all
# present, so their absence means the image is wrong.
#
# Every row that consumes test_data/ must COPY the fixture into its sandbox
# first. test_data/ is tracked (5 files on origin/main) and vcf2lfmm.R derives its
# outputs from the INPUT path — pointed at the tracked copy it would write
# testdata.lfmm straight into the repo.

HEAVY_TESTDATA <- file.path(REPO, "test_data")

# Copy the tracked VCF into d and return the copy's path.
heavy_copy_vcf <- function(d, name = "testdata.vcf") {
    src <- file.path(HEAVY_TESTDATA, "testdata.vcf")
    dst <- file.path(d, name)
    stopifnot(file.exists(src))
    file.copy(src, dst, overwrite = TRUE)
    dst
}

heavy_copy_metadata <- function(d) {
    src <- file.path(HEAVY_TESTDATA, "testdata_metadata.tsv")
    dst <- file.path(d, "metadata.tsv")
    file.copy(src, dst, overwrite = TRUE)
    dst
}

# Number of samples in a VCF, read off the #CHROM header.
heavy_vcf_n_samples <- function(vcf) {
    hdr <- system2("grep", c("-m1", shQuote("^#CHROM"), shQuote(vcf)), stdout = TRUE)
    length(strsplit(hdr, "\t")[[1]]) - 9L
}

# Build everything emmax.R needs: TPED/TFAM via plink, BN kinship via the
# preflight-guarded emmax-kin, a trait table and a LEA-shaped covariates file.
# This is the most expensive fixture in the suite and the reason emmax.R is heavy
# rather than quick — but it is also the only test anywhere that exercises the
# plink -> emmax-kin -> emmax chain end to end.
heavy_build_emmax_inputs <- function(d) {
    vcf    <- heavy_copy_vcf(d)
    prefix <- file.path(d, "emmax_in")

    # Verbatim flags of the tped_* rules (gea.smk tped_gea_climate): --double-id keeps a
    # sample name such as NEG01_DUP whole as FID and IID. Without it plink split it into
    # FID NEG01 / IID DUP, which emmax.R's IID lookup (df2fe3) rightly refuses.
    plink_log <- system2("plink", c("--vcf", shQuote(vcf), "--double-id", "--chr-set", "95",
                                    "--allow-extra-chr", "--output-chr", "MT",
                                    "--recode12", "transpose",
                                    "--output-missing-genotype", "0",
                                    "--out", shQuote(prefix)),
                         stdout = TRUE, stderr = TRUE)
    tfam <- paste0(prefix, ".tfam")
    if (!file.exists(tfam)) {
        stop("plink did not write ", tfam, "\n", paste(plink_log, collapse = "\n"))
    }

    kin_log <- system2(file.path(SCRIPTS, "emmax_run.sh"),
                       c(shQuote(file.path(SCRIPTS, "emmax-kin-intel64")),
                         "-v", "-d", "10", "-x", shQuote(prefix)),
                       stdout = TRUE, stderr = TRUE)
    kinship <- paste0(prefix, ".aBN.kinf")
    if (!file.exists(kinship)) {
        stop("emmax-kin did not write ", kinship, "\n", paste(kin_log, collapse = "\n"))
    }

    n <- heavy_vcf_n_samples(vcf)
    # Keyed on `sample` like climate_present_site_scaled.tsv, and written in REVERSE VCF order:
    # emmax.R must look each value up by the TFAM's IID, never bind it by row (df2fe3).
    hdr <- system2("grep", c("-m1", shQuote("^#CHROM"), shQuote(vcf)), stdout = TRUE)
    trait_file <- file.path(d, "trait.tsv")
    data.table::fwrite(
        data.table::data.table(sample = rev(strsplit(hdr, "\t")[[1]][-(1:9)]),
                               bio_1 = rev(as.numeric(seq_len(n)) + 0.5)),
        trait_file, sep = "\t")

    # LEA-shaped projections: plain space-separated numerics, one row per sample.
    covar <- file.path(d, "projections.txt")
    m <- matrix(round(stats::rnorm(n * 3), 4), nrow = n)
    utils::write.table(m, covar, sep = " ", row.names = FALSE, col.names = FALSE)

    samples_file <- file.path(d, "samples.list")
    writeLines(sprintf("S%03d", seq_len(n)), samples_file)

    inter <- file.path(d, "inter")
    dir.create(inter, showWarnings = FALSE)

    list(vcf = vcf, trait = trait_file, covar = covar, samples = samples_file,
         inter = paste0(inter, "/"), prefix = prefix, kinship = kinship)
}

# A VCF for the LD-decay scripts that PLINK's default human chromosome mode would
# break: 26 numeric chromosomes (23-26 read as X/Y/XY/MT), heterozygous calls and ~15%
# missing calls. `chr_names` replaces the numeric names (e.g. X, MT and Pt contigs).
# Returns the paths and the dosage matrix (samples x SNPs), so a test can recompute
# every r^2 in R. Seeded; written into d.
heavy_ld_fixture <- function(d, n = 30L, n_chr = 26L, per_chr = 15L, seed = 11L,
                             chr_names = as.character(seq_len(n_chr))) {
    set.seed(seed)
    info <- data.table::rbindlist(lapply(chr_names, function(ch) data.table::data.table(
        chr = ch, pos = sort(sample.int(20000L, per_chr)))))
    info[, id := paste0("s", .I)]
    X <- matrix(NA_real_, n, nrow(info))
    for (ch in unique(info$chr)) {
        base <- stats::rbinom(n, 2, 0.4)
        for (k in which(info$chr == ch)) {
            g <- ifelse(stats::runif(n) < 0.7, base, stats::rbinom(n, 2, stats::runif(1, 0.1, 0.5)))
            g[stats::runif(n) < 0.15] <- NA
            X[, k] <- g
        }
    }
    gt <- ifelse(is.na(X), "./.", c("0/0", "0/1", "1/1")[X + 1])
    smp <- sprintf("p%02d", seq_len(n))
    vcf <- file.path(d, "ld.vcf")
    con <- file(vcf, "w")
    writeLines(c("##fileformat=VCFv4.2",
                 paste0("##contig=<ID=", unique(info$chr), ">"),
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                 paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                         "FORMAT", smp), collapse = "\t")), con)
    for (i in seq_len(nrow(info))) {
        writeLines(paste(c(info$chr[i], info$pos[i], ".", "A", "G", ".", "PASS", ".", "GT",
                           gt[, i]), collapse = "\t"), con)
    }
    close(con)
    sl <- file.path(d, "sample_lists")
    dir.create(sl, showWarnings = FALSE)
    writeLines(smp, file.path(sl, "All.txt"))
    writeLines(smp[1:15], file.path(sl, "G_1.txt"))
    data.table::fwrite(data.table::data.table(group = c("All", "G 1"), n_samples = c(n, 15L),
                                              list_file = c("All", "G_1")),
                       file.path(sl, "manifest.tsv"), sep = "\t")
    list(vcf = vcf, sl = sl, info = info, X = X, samples = smp)
}

# r^2 of every within-chromosome pair at 0 < distance <= max_dist, recomputed in R as
# the squared correlation with missing calls excluded pairwise, summed per distance
# (genome-wide). What ld_decay_pairs.R must reproduce from PLINK.
heavy_ld_expected <- function(fx, max_dist, rows = seq_len(nrow(fx$X))) {
    out <- list()
    for (ch in unique(fx$info$chr)) {
        k <- which(fx$info$chr == ch)
        for (a in seq_along(k)) for (b in seq_along(k)) if (a < b) {
            dd <- abs(fx$info$pos[k[b]] - fx$info$pos[k[a]])
            if (dd == 0 || dd > max_dist) next
            r <- suppressWarnings(stats::cor(fx$X[rows, k[a]], fx$X[rows, k[b]],
                                             use = "pairwise.complete.obs"))
            if (is.finite(r)) out[[length(out) + 1]] <- data.table::data.table(dist_bp = dd, r2 = r^2)
        }
    }
    data.table::rbindlist(out)[, .(sum_r2 = sum(r2), n_pairs = .N), keyby = dist_bp]
}

# A small sNMF project as snmf.R writes it (t.snmfProject beside t.geno): a random
# 24 x 60 .geno, K 2-3, 2 repetitions, seed 42 inside snmf.R. For the scripts that read one.
heavy_snmf_project <- function(d) {
    set.seed(7)
    geno <- file.path(d, "t.geno")
    writeLines(vapply(seq_len(60L), function(i)
        paste(sample(c(0L, 1L, 2L), 24L, replace = TRUE), collapse = ""), character(1)), geno)
    res <- run_wrapper("snmf.R", c(geno, "2", "3", "2", "2", "1", "new"))
    if (!identical(res$status, 0L))
        stop("snmf.R failed while building the fixture:\n", paste(res$output, collapse = "\n"))
    file.path(d, "t.snmfProject")
}

# plot_piemap.R's inputs: a lon/lat bio_1 raster over 34-36 E, 30-34 N, and seven samples at
# three sites, site A's three at jittered coordinates (31.0-31.2 N, 34.6-34.8 E; cdb1a1), with a
# K = 3 Q-matrix. Returns c(raster, metadata, clusters, plot dir, inter dir).
heavy_piemap_inputs <- function(d) {
    r <- terra::rast(nrows = 40, ncols = 20, xmin = 34, xmax = 36, ymin = 30, ymax = 34,
                     crs = "EPSG:4326")
    xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
    terra::values(r) <- 10 + 2 * (xy[, 2] - 30) + (xy[, 1] - 34)
    names(r) <- "bio_1"
    ras <- file.path(d, "bio_present.tif")
    terra::writeRaster(r, ras, overwrite = TRUE)
    meta <- data.table::data.table(
        site = c("A", "A", "A", "B", "B", "C", "C"), sample = sprintf("S%02d", 1:7),
        latitude = c(31.0, 31.1, 31.2, 32.5, 32.5, 33.4, 33.4),
        longitude = c(34.6, 34.7, 34.8, 35.2, 35.2, 35.6, 35.6))
    set.seed(3)
    q <- matrix(runif(21), nrow = 7); q <- q / rowSums(q)
    cl <- data.table::data.table(sample = meta$sample, site = meta$site,
                                 C1 = q[, 1], C2 = q[, 2], C3 = q[, 3])
    c(ras, write_tsv(meta, file.path(d, "metadata_climate.tsv")),
      write_tsv(cl, file.path(d, "clusters_K3.tsv")),
      fx_inter_dir(d, "plots"), fx_inter_dir(d, "inter"))
}

# The offset site table for those seven samples (one row per sample, as the offset scripts write
# it): site A averages 0.9, sites B and C tie at 0.4.
heavy_piemap_site_offsets <- function(d) {
    write_tsv(data.table::data.table(site = c("A", "A", "A", "B", "B", "C", "C"),
                                     sample = sprintf("S%02d", 1:7),
                                     genetic_offset = c(0.8, 0.9, 1.0, 0.4, 0.4, 0.4, 0.4)),
              file.path(d, "genetic_offset_site.tsv"))
}

# plot_offset_forward.R's inputs: a 10 x 10 lon/lat raster over 34-35 E, 31-32 N (0.1 degree
# cells, the western column missing: sea) and a forward table as offset_forward_reverse.R writes
# it. Site A's two samples share the cell centred at 34.45 E 31.45 N and its target (34.75,
# 31.75); site B's best future cell is its own; site C's target is the grid's corner cell (on the
# edge); S06 has no forward offset. Returns c(raster, forward table).
heavy_forward_inputs <- function(d) {
    r <- terra::rast(nrows = 10, ncols = 10, xmin = 34, xmax = 35, ymin = 31, ymax = 32,
                     crs = "EPSG:4326")
    xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
    v <- 20 + xy[, 2] - 31
    v[xy[, 1] < 34.1] <- NA
    terra::values(r) <- v
    names(r) <- "bio_1"
    ras <- file.path(d, "present.tif")
    terra::writeRaster(r, ras, overwrite = TRUE)
    fwd <- data.table::data.table(
        site = c("A", "A", "B", "C", "C", "D"), sample = sprintf("S%02d", 1:6),
        longitude = c(34.42, 34.44, 34.65, 34.85, 34.85, 34.25),
        latitude  = c(31.43, 31.46, 31.15, 31.85, 31.85, 31.25),
        local_offset = c(0.8, 0.8, 0.1, 1.2, 1.2, NA),
        forward_offset = c(0.5, 0.5, 0.1, 0.9, 0.9, NA),
        target_longitude = c(34.75, 34.75, 34.65, 34.95, 34.95, NA),
        target_latitude  = c(31.75, 31.75, 31.15, 31.95, 31.95, NA))
    fwd[, target_cell := as.numeric(terra::cellFromXY(r, cbind(target_longitude, target_latitude)))]
    fwd[, target_on_edge := c(FALSE, FALSE, FALSE, TRUE, TRUE, NA)]
    c(ras, write_tsv(fwd, file.path(d, "genetic_offset_forward.tsv")))
}

HEAVY_WRAPPERS <- list(
    list(
        # Release 6 (f3fcce, cdb1a1): round pies, one per site, on a raster (heavy: terra).
        label   = "plot_piemap.R (raster, a jittered site)",
        script  = "plot_piemap.R",
        tools   = character(0),          # terra, ggspatial: R packages
        build   = function(d) heavy_piemap_inputs(d),
        args    = function(d, f) c(f[1], "bio_1", "bio_1", f[2], f[3], "NULL", "NULL", "0.6",
                                   "TRUE", "4", f[4], f[5], "piemap_bio_1", "NULL", "1",
                                   "Clusters", "FALSE"),
        outputs = function(d) file.path(d, "plots", c("piemap_bio_1.png", "piemap_bio_1.svg"))
    ),
    list(
        # The ranks companion of the offset map: argument 18 is the offset site table.
        label   = "plot_piemap.R (ranks map from a site table)",
        script  = "plot_piemap.R",
        tools   = character(0),
        build   = function(d) c(heavy_piemap_inputs(d), heavy_piemap_site_offsets(d)),
        args    = function(d, f) c(f[1], "1", "Genetic Offset", f[2], f[3], "NULL", "NULL", "0.6",
                                   "TRUE", "4", f[4], f[5], "genetic_offset_piemap_ranks", "NULL",
                                   "1", "Clusters", "F", f[6]),
        outputs = function(d) file.path(d, "plots", c("genetic_offset_piemap_ranks.png",
                                                      "genetic_offset_piemap_ranks.svg"))
    ),
    list(
        # The reverse offset's map, as rule plot_offset_reverse_piemap calls it: a single-layer
        # raster, no zoom, the points view (argument 17).
        label   = "plot_piemap.R (reverse offset map, points view)",
        script  = "plot_piemap.R",
        tools   = character(0),
        build   = function(d) heavy_piemap_inputs(d),
        args    = function(d, f) c(f[1], "1", "Reverse offset", f[2], f[3], "NULL", "NULL", "0.6",
                                   "FALSE", "4", f[4], f[5], "genetic_offset_reverse_piemap_points",
                                   "NULL", "1", "Clusters", "T"),
        outputs = function(d) file.path(d, "plots", c("genetic_offset_reverse_piemap_points.png",
                                                      "genetic_offset_reverse_piemap_points.svg"))
    ),
    list(
        # The forward offset's arrows map (terra, ggspatial).
        label   = "plot_offset_forward.R (forward offset arrows)",
        script  = "plot_offset_forward.R",
        tools   = character(0),
        build   = function(d) heavy_forward_inputs(d),
        args    = function(d, f) c(f[2], f[1], file.path(d, "fwd_map.png"),
                                   file.path(d, "fwd_map.svg"), file.path(d, "inter", "fwd_map.qs")),
        outputs = function(d) file.path(d, c("fwd_map.png", "fwd_map.svg", "inter/fwd_map.qs"))
    ),
    list(
        # Release 4b (f59f46): the cross-entropy numbers the plot never wrote.
        label   = "cross_entropy_table.R (LEA sNMF project)",
        script  = "cross_entropy_table.R",
        tools   = character(0),          # LEA is an R package
        build   = function(d) heavy_snmf_project(d),
        args    = function(d, proj) c(proj, "2", "3", file.path(d, "cross_entropy_K2-3.tsv")),
        outputs = function(d) file.path(d, "cross_entropy_K2-3.tsv")
    ),
    list(
        # Release 4b (6bf499): LEA's Tracy-Widom routine on a copy of the eigenvalues, so
        # nothing is written beside the input or into the cwd.
        label   = "tracy_widom_table.R (LEA Tracy-Widom)",
        script  = "tracy_widom_table.R",
        tools   = character(0),          # LEA is an R package
        build   = function(d) fx_eigenvalues(d, "pca.eigenvalues", n = 20),
        args    = function(d, ev) c(ev, file.path(d, "tracy_widom.tsv")),
        outputs = function(d) file.path(d, "tracy_widom.tsv")
    ),
    list(
        label   = "vcf_to_gapit_numeric.R (vcfR)",
        script  = "vcf_to_gapit_numeric.R",
        tools   = character(0),          # pure R: vcfR, no external binary
        build   = function(d) heavy_copy_vcf(d),
        args    = function(d, vcf) c(vcf, file.path(d, "GD.txt"),
                                     file.path(d, "GM.txt")),
        outputs = function(d) file.path(d, c("GD.txt", "GM.txt"))
    ),
    list(
        # The hermeticity demo of the set: vcf2lfmm() derives <base>.lfmm and
        # <base>.lfmm_nmissing from the INPUT path, so `outputs` must name what is
        # written, not what is passed, and the fixture must be a copy.
        label   = "vcf2lfmm.R (LEA)",
        script  = "vcf2lfmm.R",
        tools   = character(0),          # LEA is an R package
        build   = function(d) heavy_copy_vcf(d, "geno.vcf"),
        args    = function(d, vcf) c(vcf, "TRUE"),
        outputs = function(d) file.path(d, c("geno.lfmm", "geno.lfmm_nmissing"))
    ),
    list(
        label   = "ld_decay_prepare.R (plink + shell)",
        script  = "ld_decay_prepare.R",
        tools   = "plink",
        build   = function(d) {
            vcf  <- heavy_copy_vcf(d)
            meta <- heavy_copy_metadata(d)
            dir.create(file.path(d, "sample_lists"), showWarnings = FALSE)
            dir.create(file.path(d, "chr_vcfs"), showWarnings = FALSE)
            c(vcf, meta)
        },
        args    = function(d, f) c(f[1], f[2], "site", "3", "genome_wide",
                                   file.path(d, "sample_lists"),
                                   file.path(d, "chr_vcfs"), "NULL", "NULL"),
        outputs = function(d) character(0),
        out_min = function(d) list(dir = file.path(d, "sample_lists"),
                                   pattern = "\\.", n = 1)
    ),
    list(
        # The full plink -> emmax-kin -> emmax chain. emmax_run.sh's preflight
        # (ELF e_machine vs uname -m, then an emulation probe on /proc/cpuinfo)
        # passes on a native x86-64 Linux host and correctly REFUSES on
        # amd64-under-emulation (mac-studio), where the Intel MKL topology probe
        # hangs forever. So this row is expected to fail fast, with a readable
        # reason, on an Apple-silicon host — that is the wrapper working.
        label   = "emmax.R (plink + emmax-kin + emmax)",
        script  = "emmax.R",
        tools   = c("plink", file.path(SCRIPTS, "emmax-intel64"),
                    file.path(SCRIPTS, "emmax-kin-intel64"),
                    file.path(SCRIPTS, "emmax_run.sh")),
        build   = function(d) heavy_build_emmax_inputs(d),
        args    = function(d, f) c(f$vcf, "3", f$trait, f$covar, "bio_1",
                                   f$inter, f$samples,
                                   file.path(d, "EMMAX_pvalues.tsv"),
                                   f$prefix, f$kinship),
        outputs = function(d) file.path(d, "EMMAX_pvalues.tsv")
    ),
    list(
        # Background LD of unlinked markers: plink --r2 inter-chr on three seeded
        # samples of markers per chromosome, for All and one sub-group, with the
        # per-draw side table. testdata.vcf has five chromosomes, so both rows get
        # unlinked pairs and a finite critical r2.
        label   = "ld_decay_background.R (plink inter-chr r2)",
        script  = "ld_decay_background.R",
        tools   = c("plink", "bcftools"),
        build   = function(d) {
            vcf <- heavy_copy_vcf(d)
            sl  <- file.path(d, "sample_lists")
            dir.create(sl, showWarnings = FALSE)
            hdr <- system2("grep", c("-m1", shQuote("^#CHROM"), shQuote(vcf)), stdout = TRUE)
            smp <- strsplit(hdr, "\t")[[1]][-(1:9)]
            writeLines(smp, file.path(sl, "All.txt"))
            writeLines(smp[seq(1, length(smp), 2)], file.path(sl, "G1.txt"))
            data.table::fwrite(data.table::data.table(
                group = c("All", "G1"),
                n_samples = c(length(smp), length(seq(1, length(smp), 2)))),
                file.path(sl, "manifest.tsv"), sep = "\t")
            list(vcf = vcf, sl = sl)
        },
        args    = function(d, f) c(f$vcf, f$sl, "20", "0.95", "1",
                                   file.path(d, "ld_decay_background.tsv"), "3",
                                   file.path(d, "ld_decay_background_draws.tsv"), "NULL"),
        outputs = function(d) file.path(d, c("ld_decay_background.tsv",
                                             "ld_decay_background_draws.tsv"))
    ),
    list(
        # LD-decay pairs: PLINK --r2 within 20 kb on a 26-chromosome fixture with
        # heterozygous and missing calls, summed per distance for All and one group
        # whose name is not file-safe. Content is asserted in test-heavy-ld-decay.R.
        label   = "ld_decay_pairs.R (plink r2 per distance, 26 chromosomes)",
        script  = "ld_decay_pairs.R",
        tools   = c("plink", "bcftools"),
        build   = function(d) heavy_ld_fixture(d),
        args    = function(d, f) c(f$vcf, f$sl, "20", "1e6", "1", "both",
                                   file.path(d, "stat_gw"), file.path(d, "stat_chr"),
                                   file.path(d, "pairs_summary.tsv"), "NULL"),
        outputs = function(d) file.path(d, c("pairs_summary.tsv", "stat_gw/All.stat.gz",
                                             "stat_gw/G_1.stat.gz", "stat_chr/All_26.stat.gz"))
    )
)
