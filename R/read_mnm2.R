#' Read miR&moRe2 results into SummarizedExperiment objects
#'
#' Collects the tables of a miR&moRe2 run into two
#' [SummarizedExperiment::SummarizedExperiment] objects with the same samples
#' (columns) and sample information (`colData`):
#' \describe{
#'   \item{`srna`}{One row per small RNA (miRNA, moRNA or miRNA loop), from
#'     `results/raw_data.txt`.}
#'   \item{`isoforms`}{One row per isoform, from `results/raw_variants.txt`.}
#' }
#'
#' @section Small RNAs (`srna`):
#' A `RangedSummarizedExperiment`. The assay `counts` is `raw_data.txt`,
#' unchanged. `rowRanges` is a `GRangesList` with the genomic loci of each
#' small RNA (from `results/mnm2_sRNA.gff3`, 1-based coordinates): small RNAs
#' from more than one precursor have more than one locus. `rowData` holds
#' `srna_type` (`miRNA`, `moRNA`, `miRNA_loop`), `mirbase_id` (the `Alias` of
#' the GFF, e.g. MIMAT0000256 for miRNAs), `precursor_id` (miRBase precursor
#' accessions), `precursor` (precursor names, as in the `pre` column of
#' `raw_variants.txt` without the `-ext` suffix), `n_loci` and `sequence`.
#'
#' @section Isoforms (`isoforms`):
#' The assay `counts` holds the read counts of `raw_variants.txt`. A row is a
#' read sequence on an extended precursor, assigned to one small RNA; its
#' name is `pre:start-end:seq`. `rowData` holds the columns `pre`, `mature`,
#' `seq`, `start`, `end` (1-based positions on the extended precursor),
#' `category` (`exact`, `shorter_or_longer`, `mismatch_1`, `mismatch_2`),
#' `type` (the isoform end that differs: `5p`, `3p`, `both`; empty for
#' `exact`), and `srna_type` of the small RNA.
#'
#' Read counts of a sequence that aligns to several precursors are repeated
#' on each precursor, so do not sum isoforms by `mature` to get small RNA
#' counts: miR&moRe2 sums reads by precursor and takes the ceiling of the mean
#' over the precursors with reads, which gives `raw_data.txt`.
#'
#' @section Samples:
#' `colData` holds the columns of the sample table (the run's `META`, by
#' default `meta.csv`, in its row order), then `input_reads` and `output_reads` from
#' `results/read_quality_stats/depth.csv` and the read counts of
#' `results/read_quality_stats/filter_reports.txt` (`filter_processed`,
#' `filter_low_qual_bases`, `filter_low_mean_qual`, `filter_too_long`,
#' `filter_too_short`), when those files exist.
#'
#' @section Run settings (`metadata()`):
#' Both objects have the same `metadata()`:
#' \describe{
#'   \item{`mnm2_version`}{The miR&moRe2 version of the run, or `NA` when
#'     unknown.}
#'   \item{`parameters`}{A `data.frame` with one row per run parameter:
#'     `name`, `value` (a string, as the pipeline uses it, e.g. `"30"` or
#'     `"False"`) and `source` (`vars.py`, `default` or `command line`).}
#'   \item{`tools`}{The versions of the tools the run used (named character
#'     vector; empty when unknown).}
#'   \item{`vars_py`}{The lines of the run's `vars.py` (`NULL` if it does not
#'     exist).}
#'   \item{`project_dir`}{The project directory.}
#' }
#' When the run wrote `results/mirandmore_run.json`, these come from that
#' file. Otherwise the version is the `mnm2_version` argument, there are no
#' tool versions, and the parameters are those set in `vars.py` (the
#' upper-case names; `vars.py` is evaluated as simple Python assignments of
#' literals, earlier names and `+`, with a warning for anything else) with
#' the defaults of miR&moRe2 v0.4.0 for the others (v0.3.0 has the same
#' defaults, without `HAIRPINS_DIR`). Parameters given on the `mirandmore`
#' command line are not recorded in a project without
#' `mirandmore_run.json`, so check that the run did not use any.
#'
#' @param project_dir The miR&moRe2 project directory, where the pipeline was
#'   run (it contains `results/`).
#' @param meta The sample table, a semicolon separated file with at least the
#'   column `sample`. Default: the `META` parameter of the run (from
#'   `results/mirandmore_run.json`, else from `vars.py`, else `meta.csv`),
#'   relative to `project_dir` unless it is an absolute path, as the
#'   pipeline reads it.
#' @param results_dir The results directory. Default: `results` in
#'   `project_dir`.
#' @param mnm2_version The miR&moRe2 version that made the results, recorded
#'   in `metadata()` when the run did not write
#'   `results/mirandmore_run.json` (which has it).
#'
#' @return A list with the `SummarizedExperiment` objects `srna` and
#'   `isoforms`.
#' @export
#'
#' @examples
#' prj <- system.file("extdata", "mnm2_example", package = "mnm2tools")
#' mnm2 <- read_mnm2(prj)
#' mnm2$srna
#' mnm2$isoforms
#' SummarizedExperiment::assay(mnm2$srna, "counts")
read_mnm2 <- function(project_dir = ".",
                      meta = NULL,
                      results_dir = file.path(project_dir, "results"),
                      mnm2_version = NA_character_) {
    stopifnot(is.character(mnm2_version), length(mnm2_version) == 1)

    vars_file <- file.path(project_dir, "vars.py")
    settings <- read_mnm2_settings(vars_file, results_dir, mnm2_version)
    if (is.null(meta)) meta <- run_meta_file(settings$parameters, project_dir)

    raw_data_file <- file.path(results_dir, "raw_data.txt")
    variants_file <- file.path(results_dir, "raw_variants.txt")
    gff_file <- file.path(results_dir, "mnm2_sRNA.gff3")
    seq_file <- file.path(results_dir, "mnm2_sRNA.sequences")
    required <- c(meta, raw_data_file, variants_file, gff_file, seq_file)
    missing <- required[!file.exists(required)]
    if (length(missing) > 0) {
        stop("miR&moRe2 files not found: ",
             paste(missing, collapse = ", "), call. = FALSE)
    }

    ## samples
    samples <- read_mnm2_meta(meta)
    sample_ids <- samples$sample
    ## small RNAs
    counts <- read_count_table(raw_data_file, first_col = "name")
    check_samples(colnames(counts), sample_ids, raw_data_file)
    counts <- counts[, sample_ids, drop = FALSE]
    srnas <- rownames(counts)

    ## isoforms
    variants <- read_variants(variants_file)
    check_samples(setdiff(colnames(variants), variant_key_cols),
                  sample_ids, variants_file)
    not_in_counts <- setdiff(variants$mature, srnas)
    if (length(not_in_counts) > 0) {
        stop("small RNAs of ", variants_file, " not in ", raw_data_file, ": ",
             paste(utils::head(not_in_counts), collapse = ", "), call. = FALSE)
    }
    iso_names <- paste0(variants$pre, ":", variants$start, "-", variants$end,
                        ":", variants$seq)
    if (anyDuplicated(iso_names)) {
        stop(variants_file, ": duplicated isoforms (same pre, start, end, seq)",
             call. = FALSE)
    }
    iso_counts <- as.matrix(variants[, sample_ids, drop = FALSE])
    storage.mode(iso_counts) <- "integer"
    rownames(iso_counts) <- iso_names

    ## sample information
    col_data <- S4Vectors::DataFrame(samples, row.names = sample_ids,
                                     check.names = FALSE)
    depth_file <- file.path(results_dir, "read_quality_stats", "depth.csv")
    if (file.exists(depth_file)) {
        col_data <- add_sample_columns(col_data, read_depth(depth_file),
                                       depth_file)
    }
    filter_file <- file.path(results_dir, "read_quality_stats",
                             "filter_reports.txt")
    if (file.exists(filter_file)) {
        col_data <- add_sample_columns(col_data,
                                       read_filter_reports(filter_file),
                                       filter_file)
    }
    md <- c(settings,
            list(vars_py = if (file.exists(vars_file)) readLines(vars_file)
                           else NULL,
                 project_dir = normalizePath(project_dir)))

    ## small RNA rows
    loci <- read_srna_gff(gff_file, srnas)
    seqs <- read_srna_sequences(seq_file, srnas)
    precursors <- split(sub("-ext$", "", variants$pre),
                        factor(variants$mature, levels = srnas))
    precursors <- IRanges::CharacterList(lapply(precursors, unique))
    S4Vectors::mcols(loci)$precursor <- precursors[srnas]
    S4Vectors::mcols(loci)$n_loci <- unname(lengths(loci))
    S4Vectors::mcols(loci)$sequence <- unname(seqs[srnas])

    ## isoform rows
    iso_rows <- S4Vectors::DataFrame(variants[, variant_key_cols],
                                     row.names = iso_names)
    iso_rows$srna_type <- S4Vectors::mcols(loci)$srna_type[
        match(variants$mature, srnas)]

    list(
        srna = SummarizedExperiment::SummarizedExperiment(
            assays = list(counts = counts),
            rowRanges = loci,
            colData = col_data,
            metadata = md),
        isoforms = SummarizedExperiment::SummarizedExperiment(
            assays = list(counts = iso_counts),
            rowData = iso_rows,
            colData = col_data,
            metadata = md))
}

variant_key_cols <- c("pre", "mature", "seq", "start", "end",
                      "category", "type")

read_mnm2_meta <- function(file) {
    meta <- utils::read.delim(file, sep = ";", check.names = FALSE,
                              stringsAsFactors = FALSE, strip.white = TRUE,
                              colClasses = c(sample = "character"))
    if (!"sample" %in% colnames(meta)) {
        stop(file, " has no 'sample' column", call. = FALSE)
    }
    dups <- unique(meta$sample[duplicated(meta$sample)])
    if (length(dups) > 0) {
        stop("duplicated samples in ", file, ": ",
             paste(dups, collapse = ", "), call. = FALSE)
    }
    meta
}

## A table with a name column then one integer column per sample
read_count_table <- function(file, first_col) {
    tab <- utils::read.delim(file, check.names = FALSE,
                             stringsAsFactors = FALSE,
                             colClasses = stats::setNames("character",
                                                          first_col))
    if (colnames(tab)[1] != first_col) {
        stop(file, ": first column is not '", first_col, "'", call. = FALSE)
    }
    if (anyDuplicated(tab[[1]])) {
        stop(file, ": duplicated names", call. = FALSE)
    }
    m <- as.matrix(tab[, -1, drop = FALSE])
    storage.mode(m) <- "integer"
    rownames(m) <- tab[[1]]
    m
}

read_variants <- function(file) {
    v <- utils::read.delim(file, check.names = FALSE,
                           stringsAsFactors = FALSE, na.strings = character(),
                           colClasses = c(pre = "character",
                                          mature = "character",
                                          seq = "character",
                                          category = "character",
                                          type = "character"))
    absent <- setdiff(variant_key_cols, colnames(v))
    if (length(absent) > 0) {
        stop(file, ": missing columns ", paste(absent, collapse = ", "),
             call. = FALSE)
    }
    v
}

## Small RNA counts from isoform counts, as vacuum_cleaner.R of miR&moRe2
## builds raw_data.txt: per sample, reads summed by precursor, then the
## ceiling of the mean over the precursors with reads. `counts` is the isoform
## count matrix; `pre` and `mature` are the isoform precursors and small RNAs.
isoforms_to_srna <- function(counts, pre, mature) {
    by_pre <- paste(pre, mature, sep = "\r")
    pre_sums <- rowsum(counts, by_pre, reorder = FALSE)
    pre_mature <- mature[match(rownames(pre_sums), by_pre)]
    num <- rowsum(pre_sums, pre_mature, reorder = FALSE)
    den <- rowsum((pre_sums > 0) * 1L, pre_mature, reorder = FALSE)
    out <- ceiling(num / den)
    out[den == 0] <- 0
    storage.mode(out) <- "integer"
    out
}

parse_gff_attr <- function(attrs, key) {
    re <- paste0("(^|;)", key, "=([^;]*)")
    out <- rep(NA_character_, length(attrs))
    hit <- regmatches(attrs, regexec(re, attrs))
    ok <- lengths(hit) > 0
    out[ok] <- vapply(hit[ok], `[`, "", 3)
    out
}

read_srna_gff <- function(file, srnas) {
    gff <- utils::read.delim(file, header = FALSE, comment.char = "#",
                             stringsAsFactors = FALSE, quote = "",
                             colClasses = c("character", "character",
                                            "character", "integer",
                                            "integer", "character",
                                            "character", "character",
                                            "character"))
    name <- parse_gff_attr(gff$V9, "Name")
    missing <- setdiff(srnas, name)
    if (length(missing) > 0) {
        stop("small RNAs not in ", file, ": ",
             paste(utils::head(missing), collapse = ", "), call. = FALSE)
    }
    keep <- name %in% srnas
    gff <- gff[keep, ]
    name <- name[keep]
    gr <- GenomicRanges::GRanges(
        seqnames = gff$V1,
        ranges = IRanges::IRanges(start = gff$V4, end = gff$V5),
        strand = gff$V7,
        type = gff$V3,
        ID = parse_gff_attr(gff$V9, "ID"),
        Derives_from = parse_gff_attr(gff$V9, "Derives_from"))
    by_srna <- factor(name, levels = srnas)
    grl <- GenomicRanges::split(gr, by_srna)

    types <- unique(IRanges::CharacterList(split(gff$V3, by_srna)))
    if (any(lengths(types) != 1)) {
        stop(file, ": small RNAs with loci of different types", call. = FALSE)
    }
    alias <- parse_gff_attr(gff$V9, "Alias")
    S4Vectors::mcols(grl) <- S4Vectors::DataFrame(
        srna_type = unlist(types, use.names = FALSE),
        mirbase_id = unique(IRanges::CharacterList(split(alias, by_srna))),
        precursor_id = unique(IRanges::CharacterList(
            split(gr$Derives_from, by_srna))))
    grl
}

read_srna_sequences <- function(file, srnas) {
    s <- utils::read.delim(file, header = FALSE, stringsAsFactors = FALSE,
                           quote = "", colClasses = "character")
    name <- sub("::.*$", "", s$V1)
    by_name <- tapply(toupper(s$V2), name, unique, simplify = FALSE)
    multi <- names(by_name)[lengths(by_name) > 1]
    if (length(multi) > 0) {
        warning(file, ": small RNAs with different sequences at their loci ",
                "(the first is kept): ", paste(utils::head(multi),
                                               collapse = ", "),
                call. = FALSE)
    }
    seqs <- vapply(by_name, `[`, "", 1)
    out <- seqs[srnas]
    names(out) <- srnas
    out
}

read_depth <- function(file) {
    d <- utils::read.csv(file, check.names = FALSE, stringsAsFactors = FALSE,
                         colClasses = c(sample = "character"))
    d
}

filter_report_patterns <- c(
    filter_processed = "processed reads$",
    filter_low_qual_bases = "bases had quality <",
    filter_low_mean_qual = "mean quality was <",
    filter_too_long = "reads were > [0-9]+ nt long$",
    filter_too_short = "empty or < [0-9]+ nt long$")

read_filter_reports <- function(file) {
    lines <- readLines(file)
    lines <- lines[nzchar(lines)]
    m <- regmatches(lines,
                    regexec("^(.*)_raw_filter_report\\.txt:([0-9]+) (.*)$",
                            lines))
    bad <- lengths(m) == 0
    if (any(bad)) {
        stop(file, ": lines not understood: ",
             paste(utils::head(lines[bad], 3), collapse = " | "),
             call. = FALSE)
    }
    sample <- basename(vapply(m, `[`, "", 2))
    value <- as.numeric(vapply(m, `[`, "", 3))
    text <- vapply(m, `[`, "", 4)
    column <- rep(NA_character_, length(text))
    for (k in names(filter_report_patterns)) {
        column[grepl(filter_report_patterns[[k]], text)] <- k
    }
    if (anyNA(column)) {
        warning(file, ": lines skipped: ",
                paste(unique(text[is.na(column)]), collapse = " | "),
                call. = FALSE)
    }
    keep <- !is.na(column)
    samples <- unique(sample)
    out <- data.frame(sample = samples, stringsAsFactors = FALSE)
    for (k in names(filter_report_patterns)) {
        sel <- keep & column == k
        out[[k]] <- value[sel][match(samples, sample[sel])]
    }
    out
}

## Adds the columns of `tab` (with a `sample` column) to `col_data`, by sample
add_sample_columns <- function(col_data, tab, file) {
    missing <- setdiff(rownames(col_data), tab$sample)
    if (length(missing) > 0) {
        warning(file, ": no values for samples ",
                paste(missing, collapse = ", "), call. = FALSE)
    }
    new <- setdiff(colnames(tab), c("sample", colnames(col_data)))
    i <- match(rownames(col_data), tab$sample)
    for (k in new) col_data[[k]] <- tab[[k]][i]
    col_data
}

check_samples <- function(found, expected, file) {
    extra <- setdiff(found, expected)
    absent <- setdiff(expected, found)
    if (length(extra) > 0 || length(absent) > 0) {
        stop(file, ": samples do not match the sample table",
             if (length(absent) > 0)
                 paste0("; missing: ", paste(absent, collapse = ", ")),
             if (length(extra) > 0)
                 paste0("; not in the sample table: ",
                        paste(extra, collapse = ", ")),
             call. = FALSE)
    }
}
