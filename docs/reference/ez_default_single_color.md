# Get default single-track color

Returns the default color for a single track of the given type. Uses
vibeColors named colors if available, otherwise falls back to built-in
defaults.

## Usage

``` r
ez_default_single_color(
  type = c("coverage", "feature", "gene", "link", "sashimi", "manhattan")
)
```

## Arguments

- type:

  Character. One of "coverage", "feature", "gene", "link", "sashimi",
  "manhattan".

## Value

A single hex color code string.
