# Get default discrete color palette

Returns `n` discrete colors for multi-track or multi-group plots. Uses
vibeColors CBsafe1 palette if available, otherwise falls back to a
built-in colorblind-friendly palette.

## Usage

``` r
ez_default_palette(n = NULL)
```

## Arguments

- n:

  Number of colors to return. If NULL, returns the full palette.

## Value

A character vector of hex color codes.
