# UCSC nucleotide color palette

Returns the UCSC Genome Browser nucleotide color conventions as a named
character vector. Colors follow standard bioinformatics conventions: A
(green), C (blue), G (gold), T (red), N (grey).

## Usage

``` r
ez_sequence_palette(colors = NULL)
```

## Arguments

- colors:

  Optional named character vector of color overrides (e.g.,
  `c(A = "purple")`). Unspecified bases retain their UCSC defaults.

## Value

A named character vector with hex color codes for A, C, G, T, N.

## Examples

``` r
# Default UCSC colors
ez_sequence_palette()
#>         A         C         G         T         N 
#> "#00A800" "#0000CC" "#CC9900" "#CC0000" "#999999" 

# Override A to purple
ez_sequence_palette(colors = c(A = "purple"))
#>         A         C         G         T         N 
#>  "purple" "#0000CC" "#CC9900" "#CC0000" "#999999" 
```
