# Geom for genomic interaction links

This function creates a geom for genomic interaction links, such as
chromatin loops, eQTL links, or sashimi plots. It displays the
interactions as bezier curves.

## Usage

``` r
geom_link(
  mapping = NULL,
  data = NULL,
  stat = "identity",
  position = "identity",
  ...,
  curvature = 0.15,
  height_factor = 0.15,
  direction = c("down", "up"),
  arrow_length = 0,
  arrow_type = "closed",
  na.rm = TRUE,
  show.legend = NA,
  inherit.aes = TRUE
)
```

## Arguments

- mapping:

  Set of aesthetic mappings created by
  [`aes()`](https://ggplot2.tidyverse.org/reference/aes.html). If
  specified and `inherit.aes = TRUE` (the default), it is combined with
  the default mapping at the top level of the plot. You must supply
  `mapping` if there is no plot mapping.

- data:

  The data to be displayed in this layer. There are three options:

  If `NULL`, the default, the data is inherited from the plot data as
  specified in the call to
  [`ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html).

  A `data.frame`, or other object, will override the plot data. All
  objects will be fortified to produce a data frame. See
  [`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
  for which variables will be created.

  A `function` will be called with a single argument, the plot data. The
  return value must be a `data.frame`, and will be used as the layer
  data. A `function` can be created from a `formula` (e.g.
  `~ head(.x, 10)`).

- stat:

  The statistical transformation to use on the data for this layer. When
  using a `geom_*()` function to construct a layer, the `stat` argument
  can be used to override the default coupling between geoms and stats.
  The `stat` argument accepts the following:

  - A `Stat` ggproto subclass, for example `StatCount`.

  - A string naming the stat. To give the stat as a string, strip the
    function name of the `stat_` prefix. For example, to use
    [`stat_count()`](https://ggplot2.tidyverse.org/reference/geom_bar.html),
    give the stat as `"count"`.

  - For more information and other ways to specify the stat, see the
    [layer
    stat](https://ggplot2.tidyverse.org/reference/layer_stats.html)
    documentation.

- position:

  A position adjustment to use on the data for this layer. This can be
  used in various ways, including to prevent overplotting and improving
  the display. The `position` argument accepts the following:

  - The result of calling a position function, such as
    [`position_jitter()`](https://ggplot2.tidyverse.org/reference/position_jitter.html).
    This method allows for passing extra arguments to the position.

  - A string naming the position adjustment. To give the position as a
    string, strip the function name of the `position_` prefix. For
    example, to use
    [`position_jitter()`](https://ggplot2.tidyverse.org/reference/position_jitter.html),
    give the position as `"jitter"`.

  - For more information and other ways to specify the position, see the
    [layer
    position](https://ggplot2.tidyverse.org/reference/layer_positions.html)
    documentation.

- ...:

  Additional arguments passed to
  [`ggplot2::layer()`](https://ggplot2.tidyverse.org/reference/layer.html),
  e.g. `color = "black"`, `linewidth = 0.8`, or `alpha = 0.6`.

- curvature:

  Amount of curvature (default: 0.5)

- height_factor:

  Height of curves as proportion of genomic distance span. Higher values
  create taller arcs. Default: 0.15

- direction:

  Direction of curve arcs: "down" (negative y, default) or "up"
  (positive y)

- arrow_length:

  Length of directional arrows (default: 0)

- arrow_type:

  Type of arrow (default: "closed")

- na.rm:

  If `TRUE`, silently drop `NA` values.

- show.legend:

  logical. Should this layer be included in the legends? `NA`, the
  default, includes if any aesthetics are mapped. `FALSE` never
  includes, and `TRUE` always includes. It can also be a named logical
  vector to finely select the aesthetics to display. To include legend
  keys for all levels, even when no data exists, use `TRUE`. If `NA`,
  all levels are shown in legend, but unobserved levels are omitted.

- inherit.aes:

  If `FALSE`, overrides the default aesthetics, rather than combining
  with them. This is most useful for helper functions that define both
  data and aesthetics and shouldn't inherit behaviour from the default
  plot specification, e.g.
  [`annotation_borders()`](https://ggplot2.tidyverse.org/reference/annotation_borders.html).

## Value

A ggplot2 layer that can be added to a plot.

## Details

An optional `arc_height` aesthetic specifies a non-negative Bezier
control-point offset in y-data units for each link, overriding
`height_factor`. The `direction` parameter determines the sign of that
offset. For equal-height endpoints, the visible curve excursion is 75%
of the control-point offset.

## Examples

``` r
if (FALSE) { # \dontrun{
library(ggplot2)
df <- data.frame(
  start1 = c(1000, 2000, 3000),
  end1 = c(1100, 2100, 3100),
  start2 = c(5000, 6000, 7000),
  end2 = c(5100, 6100, 7100),
  score = c(0.8, 0.6, 0.9)
)

# Basic link plot (curves extend downward by default)
ggplot(df) +
  geom_link(aes(start1 = start1, start2 = start2)) +
  coord_cartesian(clip = "off")

# Upward curves with custom height
ggplot(df) +
  geom_link(aes(start1 = start1, start2 = start2),
    height_factor = 0.2, direction = "up"
  ) +
  coord_cartesian(clip = "off")

# With curvature, score coloring, and arrows
ggplot(df) +
  geom_link(aes(start1 = start1, start2 = start2, color = score),
    curvature = 0.8, height_factor = 0.15, arrow_length = 0.1
  ) +
  coord_cartesian(clip = "off")
} # }
```
