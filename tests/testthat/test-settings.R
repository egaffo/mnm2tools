param <- function(se, name, col = "value") {
    p <- S4Vectors::metadata(se)$parameters
    p[[col]][p$name == name]
}

test_that("parameters merge vars.py with the defaults", {
    mnm2 <- read_mnm2(example_dir())
    md <- S4Vectors::metadata(mnm2$srna)
    expect_identical(md, S4Vectors::metadata(mnm2$isoforms))
    p <- md$parameters
    expect_s3_class(p, "data.frame")
    expect_equal(colnames(p), c("name", "value", "source"))
    expect_false(anyDuplicated(p$name) > 0)
    expect_true(all(mnm2_default_parameters$name %in% p$name))

    expect_equal(param(mnm2$srna, "CPUS"), "2")
    expect_equal(param(mnm2$srna, "CPUS", "source"), "vars.py")
    expect_equal(param(mnm2$srna, "GFF_FILE"), "/data/references/hsa.gff3")
    expect_equal(param(mnm2$srna, "MIN_COUNT"), "5")
    expect_equal(param(mnm2$srna, "PREDICT_NOVEL_PREMIRS"), "False")
    expect_equal(param(mnm2$srna, "MAX_LEN_FILTER"), "30")
    expect_equal(param(mnm2$srna, "MAX_LEN_FILTER", "source"), "default")
    expect_equal(param(mnm2$srna, "ADAPTER"), "truseq")
    ## lower-case names of vars.py are not parameters
    expect_false("ref_dir" %in% p$name)

    expect_identical(md$mnm2_version, NA_character_)
    expect_identical(md$tools, character())
})

test_that("the version can be given", {
    md <- S4Vectors::metadata(read_mnm2(example_dir(),
                                        mnm2_version = "0.4.0")$srna)
    expect_equal(md$mnm2_version, "0.4.0")
})

test_that("without vars.py all parameters are defaults", {
    dir <- copy_example()
    unlink(file.path(dir, "vars.py"))
    p <- S4Vectors::metadata(read_mnm2(dir)$srna)$parameters
    expect_equal(p$name, mnm2_default_parameters$name)
    expect_equal(unique(p$source), "default")
})

write_run_info <- function(dir, version = "0.5.0") {
    writeLines(c(
        "{",
        '  "format": 1,',
        '  "kind": "run",',
        '  "created": "2026-12-11",',
        sprintf('  "mirandmore_version": "%s",', version),
        '  "parameters": {"CPUS": "8", "MIN_COUNT": "10", "NEW_PARAM": "x"},',
        '  "parameter_sources": {"CPUS": "command line", "MIN_COUNT": "default",',
        '                        "NEW_PARAM": "vars.py"},',
        '  "tools": {"bowtie": "1.3.1", "cutadapt": "4.9"}',
        "}"), file.path(dir, "results", "mirandmore_run.json"))
}

test_that("results/mirandmore_run.json gives version, parameters and tools", {
    dir <- copy_example()
    write_run_info(dir)
    md <- S4Vectors::metadata(read_mnm2(dir)$srna)
    expect_equal(md$mnm2_version, "0.5.0")
    expect_equal(md$parameters,
                 data.frame(name = c("CPUS", "MIN_COUNT", "NEW_PARAM"),
                            value = c("8", "10", "x"),
                            source = c("command line", "default", "vars.py")))
    expect_equal(md$tools, c(bowtie = "1.3.1", cutadapt = "4.9"))
    expect_true(any(grepl("^META", md$vars_py)))

    expect_warning(md <- S4Vectors::metadata(
                       read_mnm2(dir, mnm2_version = "0.4.0")$srna),
                   "mirandmore_run.json")
    expect_equal(md$mnm2_version, "0.5.0")
})

test_that("parse_vars_py evaluates simple Python assignments", {
    lines <- c(
        "## comment",
        "A = 'x#y'   # a '#' in a string",
        'B = "dq" + \'sq\'',
        "base = '/ref'",
        "C = base + '/g.fa'",
        "D = (base +",
        "     '/x')",
        "E = 30",
        "F = True",
        "G = 'a' \\",
        "    'b'",
        "H = 'it\\'s'",
        "I = 1",
        "I = 2",
        "J = undefined + 'z'",
        "K = 3.5")
    expect_warning(v <- parse_vars_py(lines), "J")
    expect_equal(v[c("A", "B", "C", "D", "E", "F", "G", "H", "I", "K")],
                 c(A = "x#y", B = "dqsq", C = "/ref/g.fa", D = "/ref/x",
                   E = "30", F = "True", G = "ab", H = "it's", I = "2",
                   K = "3.5"))
    expect_true(is.na(v[["J"]]))
    expect_false("base" %in% names(v))
})

## Real run, only where it is available
test_that("real run: parameters of vars.py", {
    prj <- Sys.getenv("MNM2_TEST_PROJECT",
                      "")
    skip_if_not(file.exists(file.path(prj, "vars.py")), "no real run")
    vars <- parse_vars_py(readLines(file.path(prj, "vars.py")))
    expect_false(anyNA(vars))
    expect_true(all(grepl("^[A-Z_]+$", names(vars))))
})

## fixtures/mirandmore_run.json: written by miR&moRe2 0.4.0-4-g852abb0
## (mnm2 master, image mirandmore2:v0.4.0-4-g852abb0) on a real test project
test_that("a run file written by miR&moRe2 is read", {
    s <- read_run_info(test_path("fixtures", "mirandmore_run.json"))
    expect_equal(s$mnm2_version, "0.4.0-4-g852abb0")
    expect_true(all(s$parameters$source %in%
                        c("vars.py", "default", "command line")))
    expect_equal(s$parameters$value[s$parameters$name == "CPUS"], "8")
    expect_equal(s$parameters$source[s$parameters$name == "SPECIES"],
                 "default")
    expect_true(all(c("bowtie", "cutadapt", "samtools") %in% names(s$tools)))
    ## the defaults table of this package has the same parameters
    expect_setequal(s$parameters$name, mnm2_default_parameters$name)
    def <- s$parameters[s$parameters$source == "default", ]
    expect_equal(def$value,
                 mnm2_default_parameters$value[
                     match(def$name, mnm2_default_parameters$name)])
})
