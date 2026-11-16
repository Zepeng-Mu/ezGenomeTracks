# Compute overlap-weighted mean for data frame inputs on uniform bins

Compute overlap-weighted mean for data frame inputs on uniform bins

## Usage

``` r
.query_df_bins(dfs, bins_gr, region_gr, nans_to_zeros = TRUE)
```

## Arguments

- dfs:

  List of data frames with seqnames, start, end, score.

- bins_gr:

  GRanges of uniform bins.

- region_gr:

  GRanges of the full region (for filtering).

- nans_to_zeros:

  Replace NaNs with 0.

## Value

A numeric matrix (n_bins x n_dfs).
