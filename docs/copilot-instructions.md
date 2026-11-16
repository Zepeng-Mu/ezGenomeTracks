# ezGenomeTracks AI Coding Guide

## Project Overview

`ezGenomeTracks` is a ggplot2-based R package for creating genome
browser-style visualizations. It provides custom geoms and wrapper
functions for plotting genomic data types (signal tracks, peaks, gene
models, interactions, Hi-C) with a common genomic coordinate system,
stacked using the `aplot` package.

## Architecture & Design Patterns

### Three-Tier API Design

1.  **Low-level geoms** (`geom_*`): Pure ggplot2 geoms for direct data
    visualization
    - [`geom_gene()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_gene.md),
      [`geom_coverage()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_coverage.md),
      [`geom_feature()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_feature.md),
      `geom_arc()`,
      [`geom_hic()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_hic.md),
      [`geom_manhattan()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_manhattan.md)
    - Located in `R/geom_*.R` files
    - Use ggproto objects (e.g., `GeomGene`, `GeomCoverage`)
2.  **Easy wrappers** (`ez_*`): High-level convenience functions that
    combine geoms with themes/scales
    - [`ez_coverage()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_coverage.md),
      [`ez_gene()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_gene.md),
      [`ez_feature()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_feature.md),
      [`ez_link()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_link.md),
      [`ez_hic()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_hic.md),
      [`ez_manhattan()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_manhattan.md),
      [`ez_sashimi()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_sashimi.md)
    - Each in separate files: `R/ez_coverage.R`, `R/ez_gene.R`,
      `R/ez_feature.R`, etc.
    - Handle multiple input types: file paths, data frames, named lists
    - Apply appropriate themes automatically
3.  **Track composition**
    ([`vstack_plot()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/vstack_plot.md)/[`hstack_plot()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/hstack_plot.md)):
    Stacks multiple tracks
    - Uses
      [`aplot::insert_bottom()`](https://rdrr.io/pkg/aplot/man/plot-insertion.html)
      and
      [`aplot::insert_right()`](https://rdrr.io/pkg/aplot/man/plot-insertion.html)
      for stacking
    - Located in `R/stack_plot.R`

### Data Flow Pattern

    Input (file/df/list) → process_*_data() → ez_*() → geom_*() → theme/scales → vstack_plot()

**Helper functions (split by domain in `R/helpers_*.R`):** -
`helpers_region.R`:
[`parse_region()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/parse_region.md) -
converts “chr1:1000-2000” strings to GRanges - `helpers_conversions.R`:
[`granges_to_df()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/granges_to_df.md)/[`df_to_granges()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/df_to_granges.md) -
bidirectional conversion - `helpers_signal.R`:
`process_signal_input()` - normalizes diverse input types -
`helpers_processing.R`: `get_single_signal()`,
[`import_genomic_data()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/import_genomic_data.md) -
data extraction - `helpers_gene.R`: Gene-specific utilities (label
filtering, TxDb extraction) - `helpers_interaction.R`:
[`calculate_link_ylim()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/calculate_link_ylim.md),
[`process_interaction_input()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/process_interaction_input.md) -
`helpers_averaging.R`: `average_signal()` - cross-sample signal
averaging - `helpers_internal.R`: Internal utilities
(`validate_required_columns`, `detect_column`, etc.)

### Column Name Conventions

- **Coordinates**: `seqnames`, `start`, `end`, `strand`
  (GRanges-compatible)
- **Signal data**: `score` for numeric values
- **Gene data**: `gene_id`, `gene_name`, `transcript_id`, `type`
  (“gene”/“exon”)
- **Interactions**: `chr1`, `start1`, `end1`, `chr2`, `start2`, `end2`
- **Required aesthetics**: Use `.data$` pronoun for NSE (e.g.,
  `.data$start`)

## R Package Development Workflows

### Building & Testing

``` bash
# Standard R package workflow (use R console or devtools)
devtools::load_all()           # Load package for testing
devtools::document()           # Update NAMESPACE and .Rd files
devtools::check()              # Run R CMD check
devtools::test()               # Run testthat tests
pkgdown::build_site()          # Build documentation site
```

### Documentation Standards

- **Roxygen2**: All exported functions must have `@export` tags
- Use `@importFrom` for specific imports (avoid `@import` for entire
  packages)
- Include `@examples` with `\dontrun{}` for functions requiring external
  data
- Document ggproto objects with `@rdname`, `@format NULL`, `@usage NULL`

### Testing Conventions

- Tests in `tests/testthat/test-*.R` follow pattern:
  `test-<source_file>.R`
- Use `testthat` edition 3 (`Config/testthat/edition: 3`)
- Mock/example data in `data/` (`.rda` files) and `inst/extdata/` (raw
  files)

## Critical Integration Points

### Bioconductor Dependencies

- **GenomicRanges/IRanges**: Core data structures; use
  [`methods::is()`](https://rdrr.io/r/methods/is.html) for type checking
- **rtracklayer**: File I/O; wrap imports in `which = region_gr` for
  region filtering
- **GenomicFeatures**: TxDb support (optional, check with
  [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html))

### ggplot2 Extension Mechanics

- **Custom geoms**: Inherit from
  [`ggplot2::Geom`](https://ggplot2.tidyverse.org/reference/Geom.html),
  implement `draw_panel()` and `setup_data()`
- **Aesthetics**: Define `required_aes`, `optional_aes`, and
  `default_aes` in ggproto
- **Discrete y-axes**: Use `ggplot2:::compute_data_size()` for proper
  height calculation (see `GeomGene`)

### aplot Stacking

- [`vstack_plot()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/vstack_plot.md)
  uses
  [`aplot::insert_bottom()`](https://rdrr.io/pkg/aplot/man/plot-insertion.html)
  for vertical stacking
- [`hstack_plot()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/hstack_plot.md)
  uses
  [`aplot::insert_right()`](https://rdrr.io/pkg/aplot/man/plot-insertion.html)
  for horizontal stacking
- All tracks MUST share the same x-axis limits (via
  [`scale_x_genome_region()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/scale_x_genome_region.md))
- Use `heights`/`widths` parameter for relative track sizing

## Project-Specific Conventions

### Function Naming

- `ez_*`: User-facing wrappers (e.g.,
  [`ez_coverage()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_coverage.md),
  [`ez_gene()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_gene.md))
- `geom_*`: ggplot2 geom layers
- `process_*_data()`: Data transformation utilities
- `add_*`: Plot annotations
  ([`add_vline()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/add_vline.md),
  [`add_hline()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/add_hline.md),
  [`add_rect()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/add_rect.md),
  [`add_text()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/add_text.md))

### Theme System

- **Base**:
  [`ez_theme()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_theme.md) -
  Minimal theme removing gridlines/backgrounds
- **Track-specific**:
  [`ez_coverage_theme()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_coverage_theme.md),
  [`ez_gene_theme()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_gene_theme.md),
  [`ez_feature_theme()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_feature_theme.md)
- **Y-axis control**: `y_axis_style = c("none", "simple", "full")`
  parameter pattern

### Genomic Region Handling

- Always use
  [`parse_region()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/parse_region.md)
  to convert strings to GRanges
- Support flexible separators: “chr1:1000-2000”, “chr1_1000-2000”,
  “chr1:1000:2000”
- Apply
  [`scale_x_genome_region()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/scale_x_genome_region.md)
  to ensure consistent coordinate scales

### Example Data Pattern

- Raw files in `inst/extdata/` (GTF, BED, bedgraph, etc.)
- Processed `.rda` objects in `data/` (loaded via
  [`data()`](https://rdrr.io/r/utils/data.html))
- Creation script in `data-raw/create_example_data.R`

## Common Pitfalls

1.  **Coordinate mismatch**: Tracks won’t align if x-scale limits
    differ; always apply
    [`scale_x_genome_region()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/scale_x_genome_region.md)
    with the same region
2.  **Missing strand levels**:
    [`geom_gene()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_gene.md)
    expects factor levels `c("minus", "plus", "Unknown")` with labels
    `c("-", "+", "Unknown")`
3.  **GRanges vs data.frame**: Use `methods::is(obj, "GRanges")` to
    type-check; convert with
    [`granges_to_df()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/granges_to_df.md)
4.  **File imports**: Always pass `which = region_gr` to
    `rtracklayer::import()` for large files
5.  **Namespace conflicts**: Use explicit `ggplot2::` prefixes in
    ggproto methods (not standard functions)

## Key Files Reference

- **Easy wrappers**: `R/ez_coverage.R`, `R/ez_gene.R`, `R/ez_feature.R`,
  `R/ez_link.R`, `R/ez_hic.R`, `R/ez_manhattan.R`, `R/ez_sashimi.R`
- **Geoms**: `R/geom_gene.R`, `R/geom_coverage.R`, `R/geom_feature.R`,
  `R/geom_link.R`, `R/geom_hic.R`, `R/geom_manhattan.R`
- **Track stacking**: `R/stack_plot.R`
- **Helpers**: `R/helpers_*.R` (split by domain: region, conversions,
  signal, gene, interaction, etc.)
- **Scales & themes**: `R/scales.R`, `R/theme.R`, `R/color_utils.R`
- **Package metadata**: `DESCRIPTION`, `NAMESPACE` (auto-generated)
- **Vignettes**: `vignettes/introduction.Rmd`,
  `vignettes/advanced_usage.Rmd`
