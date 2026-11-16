# Get Hi-C sequential palette colors

Returns colors for Hi-C sequential palettes (e.g., cooler). Uses
vibeColors Crimson palette if available, otherwise falls back.

## Usage

``` r
ez_hic_palette(name = c("cooler", "ylgnbu"), n = 256)
```

## Arguments

- name:

  Character. Palette name: "cooler" or "ylgnbu".

- n:

  Integer. Number of colors to generate.

## Value

A character vector of hex color codes.
