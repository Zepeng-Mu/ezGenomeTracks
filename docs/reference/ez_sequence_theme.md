# A theme for nucleotide sequence tracks

This function creates a theme specifically for sequence tracks produced
by
[`ez_sequence()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_sequence.md).
It removes all y-axis elements (the track is always a single row of
colored tiles) and strips the panel background.

## Usage

``` r
ez_sequence_theme(...)
```

## Arguments

- ...:

  Additional arguments passed to `ez_theme`.

## Value

A ggplot2 theme object.

## Examples

``` r
if (FALSE) { # \dontrun{
library(ggplot2)
p <- ggplot(df, aes(x = position, label = nucleotide, fill = fill)) +
  geom_sequence() +
  ez_sequence_theme()
} # }
```
