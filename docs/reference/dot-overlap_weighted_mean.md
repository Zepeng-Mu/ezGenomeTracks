# Overlap-weighted mean of signal onto bins

Overlap-weighted mean of signal onto bins

## Usage

``` r
.overlap_weighted_mean(bins_gr, signal_gr)
```

## Arguments

- bins_gr:

  GRanges of uniform bins.

- signal_gr:

  GRanges of signal ranges with a `score` metadata column.

## Value

Numeric vector of length `length(bins_gr)`.
