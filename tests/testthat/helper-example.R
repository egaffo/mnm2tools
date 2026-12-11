example_dir <- function() {
    system.file("extdata", "mnm2_example", package = "mnm2tools",
                mustWork = TRUE)
}

copy_example <- function() {
    dir <- file.path(tempfile("mnm2_"), "prj")
    dir.create(dir, recursive = TRUE)
    file.copy(list.files(example_dir(), full.names = TRUE), dir,
              recursive = TRUE)
    dir
}

