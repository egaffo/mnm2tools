test_that("read_mnm2 returns the small RNA and isoform objects", {
    mnm2 <- read_mnm2(example_dir())
    expect_named(mnm2, c("srna", "isoforms"))
    se <- mnm2$srna
    expect_s4_class(se, "RangedSummarizedExperiment")
    expect_equal(dim(se), c(4L, 2L))
    expect_equal(colnames(se), c("S1", "S2"))
    expect_equal(SummarizedExperiment::assayNames(se), "counts")

    counts <- SummarizedExperiment::assay(se, "counts")
    expect_type(counts, "integer")
    expect_equal(counts["hsa-miR-181a-5p", ], c(S1 = 123L, S2 = 12L))
    expect_equal(counts["hsa-loop-34a", ], c(S1 = 0L, S2 = 4L))

    expect_identical(SummarizedExperiment::colData(mnm2$isoforms),
                     SummarizedExperiment::colData(se))
})

test_that("isoforms keep raw_variants.txt rows", {
    iso <- read_mnm2(example_dir())$isoforms
    expect_s4_class(iso, "SummarizedExperiment")
    expect_equal(dim(iso), c(10L, 2L))
    expect_equal(SummarizedExperiment::assayNames(iso), "counts")
    id <- "hsa-mir-181a-2-ext:34-55:ACATTCAACGCTGTCGGTGAGT"
    expect_equal(SummarizedExperiment::assay(iso)[id, ], c(S1 = 0L, S2 = 3L))
    rd <- SummarizedExperiment::rowData(iso)
    expect_equal(colnames(rd), c("pre", "mature", "seq", "start", "end",
                                 "category", "type", "srna_type"))
    expect_equal(rd[id, "category"], "shorter_or_longer")
    expect_equal(rd[id, "type"], "5p")
    expect_equal(rd[id, "start"], 34L)
    expect_equal(rd["hsa-mir-34a-ext:53-73:GTCATTTGTTTTTTCTCTTCA",
                    "srna_type"], "miRNA_loop")
    expect_equal(rd[rd$category == "exact", "type"], rep("", 5))
})

test_that("isoforms_to_srna reproduces raw_data.txt", {
    mnm2 <- read_mnm2(example_dir())
    iso <- mnm2$isoforms
    rd <- SummarizedExperiment::rowData(iso)
    got <- isoforms_to_srna(SummarizedExperiment::assay(iso), rd$pre,
                            rd$mature)
    want <- SummarizedExperiment::assay(mnm2$srna)
    expect_equal(got[rownames(want), ], want)
})

test_that("small RNA rows carry loci, types and sequences", {
    se <- read_mnm2(example_dir())$srna
    rr <- SummarizedExperiment::rowRanges(se)
    expect_s4_class(rr, "GRangesList")
    expect_equal(lengths(rr)[["hsa-miR-181a-5p"]], 2L)
    expect_equal(as.character(GenomicRanges::strand(rr[["hsa-miR-181a-5p"]])),
                 c("+", "-"))
    expect_equal(GenomicRanges::start(rr[["hsa-miR-34a-5p"]]), 9151735L)

    rd <- SummarizedExperiment::rowData(se)
    expect_equal(rd["hsa-loop-34a", "srna_type"], "miRNA_loop")
    expect_equal(rd["hsa-moR-101-1-5p", "srna_type"], "moRNA")
    expect_equal(rd["hsa-miR-181a-5p", "n_loci"], 2L)
    expect_equal(as.character(rd[["mirbase_id"]][["hsa-miR-181a-5p"]]),
                 "MIMAT0000256")
    expect_equal(sort(as.character(rd[["precursor"]][["hsa-miR-181a-5p"]])),
                 c("hsa-mir-181a-1", "hsa-mir-181a-2"))
    expect_equal(rd["hsa-miR-34a-5p", "sequence"], "TGGCAGTGTCTTAGCTGGTTGT")
})

test_that("colData joins meta, depth and filter reports", {
    se <- read_mnm2(example_dir())$srna
    cd <- SummarizedExperiment::colData(se)
    expect_equal(cd$condition, c("A", "B"))
    expect_equal(cd$input_reads, c(1000, 2000))
    expect_equal(cd$output_reads, c(800, 1500))
    expect_equal(cd$filter_processed, c(800, 1500))
    expect_equal(cd$filter_too_short, c(1, 3))

    expect_true(any(grepl("^META", S4Vectors::metadata(se)$vars_py)))
})

test_that("colData follows the sample table order", {
    dir <- copy_example()
    meta <- file.path(dir, "meta.csv")
    writeLines(rev(readLines(meta))[c(3, 1, 2)], meta)  # header, S2, S1
    mnm2 <- read_mnm2(dir)
    se <- mnm2$srna
    expect_equal(colnames(se), c("S2", "S1"))
    expect_equal(colnames(mnm2$isoforms), c("S2", "S1"))
    expect_equal(SummarizedExperiment::assay(se)["hsa-miR-34a-5p", ],
                 c(S2 = 62L, S1 = 40L))
    expect_equal(se$input_reads, c(2000, 1000))
})

test_that("optional quality files may be absent", {
    dir <- copy_example()
    unlink(file.path(dir, "results", "read_quality_stats"), recursive = TRUE)
    unlink(file.path(dir, "vars.py"))
    se <- read_mnm2(dir)$srna
    expect_false("input_reads" %in% colnames(SummarizedExperiment::colData(se)))
    expect_null(S4Vectors::metadata(se)$vars_py)
})

test_that("sample mismatches and missing files are errors", {
    dir <- copy_example()
    meta <- file.path(dir, "meta.csv")
    writeLines(c(readLines(meta), "S3;data/S3.fastq.gz;A"), meta)
    expect_error(read_mnm2(dir), "missing: S3")

    expect_error(read_mnm2(tempfile()), "files not found")
})

## Real run, only where it is available
test_that("real run: isoforms_to_srna reproduces raw_data.txt", {
    prj <- Sys.getenv("MNM2_TEST_PROJECT", "")
    skip_if_not(file.exists(file.path(prj, "results", "raw_data.txt")),
                "no real run results")
    mnm2 <- read_mnm2(prj)
    rd <- SummarizedExperiment::rowData(mnm2$isoforms)
    got <- isoforms_to_srna(SummarizedExperiment::assay(mnm2$isoforms),
                            rd$pre, rd$mature)
    want <- SummarizedExperiment::assay(mnm2$srna)
    expect_equal(got[rownames(want), colnames(want)], want)
})

test_that("the sample table is the META of vars.py", {
    dir <- copy_example()
    file.rename(file.path(dir, "meta.csv"), file.path(dir, "samples.csv"))
    vars <- file.path(dir, "vars.py")
    writeLines(sub("^META = .*$", "META = 'samples.csv'", readLines(vars)),
               vars)
    se <- read_mnm2(dir)$srna
    expect_equal(colnames(se), c("S1", "S2"))
    expect_equal(se$condition, c("A", "B"))

    ## an absolute path
    abs_meta <- file.path(tempfile("meta_"), "m.csv")
    dir.create(dirname(abs_meta))
    file.copy(file.path(dir, "samples.csv"), abs_meta)
    writeLines(sub("^META = .*$", sprintf("META = '%s'", abs_meta),
                   readLines(vars)), vars)
    unlink(file.path(dir, "samples.csv"))
    expect_equal(colnames(read_mnm2(dir)$srna), c("S1", "S2"))

    ## an explicit meta wins
    expect_error(read_mnm2(dir, meta = file.path(dir, "none.csv")),
                 "none.csv")
})

test_that("the sample table is the META of mirandmore_run.json", {
    dir <- copy_example()
    file.rename(file.path(dir, "meta.csv"), file.path(dir, "run_meta.csv"))
    writeLines(c(
        '{"format": 1, "kind": "run", "mirandmore_version": "0.5.0",',
        ' "parameters": {"META": "run_meta.csv"},',
        ' "parameter_sources": {"META": "command line"}, "tools": {}}'),
        file.path(dir, "results", "mirandmore_run.json"))
    expect_equal(colnames(read_mnm2(dir)$srna), c("S1", "S2"))
})

test_that("without vars.py the sample table is meta.csv", {
    dir <- copy_example()
    unlink(file.path(dir, "vars.py"))
    expect_equal(colnames(read_mnm2(dir)$srna), c("S1", "S2"))
})

## Real run, only where it is available
test_that("real run: the samples are those of the run's META, in its order", {
    prj <- Sys.getenv("MNM2_TEST_PROJECT", "")
    skip_if_not(file.exists(file.path(prj, "results", "raw_data.txt")),
                "no real run results")
    se <- read_mnm2(prj)$srna
    p <- S4Vectors::metadata(se)$parameters
    meta <- p$value[p$name == "META"]
    if (length(meta) == 0 || meta == "") meta <- "meta.csv"
    if (!startsWith(meta, "/")) meta <- file.path(prj, meta)
    samples <- utils::read.table(meta, sep = ";", header = TRUE,
                                 colClasses = "character")$sample
    expect_identical(colnames(se), samples)
})
