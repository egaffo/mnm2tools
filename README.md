# mnm2tools

R package to analyse the results of [miR&moRe2](https://github.com/egaffo/mirandmore2),
the small RNA-seq pipeline that quantifies microRNAs, microRNA-offset RNAs
(moRNAs) and their isoforms.

`read_mnm2()` reads the `results/` folder of a miR&moRe2 project into two
[SummarizedExperiment](https://bioconductor.org/packages/SummarizedExperiment/)
objects with the same samples:

- `srna`: read counts of each small RNA (miRNA, moRNA, miRNA loop), with its
  genomic loci, miRBase identifiers and sequence;
- `isoforms`: read counts of each isoform (read sequence on a precursor).

The sample table (the run's `META`, by default `meta.csv`) and the read
quality statistics are in `colData`; the miR&moRe2 version, the run
parameters and the tool versions, when the run recorded them
(`results/mirandmore_run.json`, miR&moRe2 0.5.0 or later), are in `metadata()`.

## Installation

The package needs Bioconductor packages, so install it with BiocManager:

```r
install.packages("BiocManager")
BiocManager::install("egaffo/mnm2tools")
```

## Example

```r
library(mnm2tools)
mnm2 <- read_mnm2("path/to/project")   # the folder with vars.py and results/
mnm2$srna
SummarizedExperiment::assay(mnm2$srna, "counts")
S4Vectors::metadata(mnm2$srna)$parameters

## a small example project included in the package
example <- system.file("extdata", "mnm2_example", package = "mnm2tools")
read_mnm2(example)
```

## License

GPL (>= 3). Copyright (C) 2026 Enrico Gaffo.
