# Hi-C color palettes

Predefined color palettes commonly used for Hi-C contact matrix
visualization.

## Usage

``` r
hic_palette_cooler(n = 256)

hic_palette_ylgnbu(n = 256)

hic_palette_viridis(n = 256)

hic_palette_bwr(n = 256)
```

## Arguments

- n:

  Number of colors to generate (default: 256)

## Value

A vector of colors

## Examples

``` r
if (FALSE) { # \dontrun{
# Get 100 colors from the cooler palette
cols <- hic_palette_cooler(100)
} # }
```
