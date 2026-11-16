# Query BigWig files at shared uniform bins via megadepth

Internal helper used by
[`average_coverage()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/average_coverage.md).
Queries each BigWig file at exactly the same pre-computed `bins_gr`, so
no bin-alignment is needed when stacking scores across samples.

## Usage

``` r
.query_bigwig_bins(files, bins_gr, nans_to_zeros = TRUE, verbose = FALSE)
```

## Arguments

- files:

  Character vector of file paths.

- bins_gr:

  Pre-computed GRanges of uniform bins (shared across all files).

- nans_to_zeros:

  Replace NA/NaN with 0.

- verbose:

  Logical. If `TRUE`, print megadepth progress output.

## Value

A numeric matrix (n_bins × n_files).
