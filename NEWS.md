# ezGenomeTracks 0.0.20

## Changes

* Added opt-in rasterization for dense Manhattan plots with
  `ez_manhattan(scattermore = TRUE)`. Only the main SNP layer is rasterized.

# ezGenomeTracks 0.0.19

## Changes

* Added `ez_gene(y = "pack")` to place overlapping genes on separate rows,
  including genes on the same strand. Nonoverlapping genes reuse rows,
  strand colors are preserved, and `y = "strand"` remains the default.
* Added transcript-level gene tracks with `ez_gene(y = "transcript_id")`
  for GTF files and annotation data frames. Connecting lines use transcript
  bounds or span the visible exons when transcript rows are missing.

# ezGenomeTracks 0.0.18

## Changes

* Added optional `label` and `label_snps` arguments to `ez_manhattan()` and
  `geom_manhattan()` for labeling selected SNPs with `ggrepel`.
* Added selected-SNP labeling examples and tests.

# ezGenomeTracks 0.0.17

## Changes

* Made `height_factor = "auto"` the default in `ez_sashimi()`, using bounded
  square-root heights based on pooled junction clusters and shared coverage.
  A viewport safeguard prevents small clusters from receiving excessive heights.
* Retained numeric `height_factor` values as manual overrides; use `0.05` for
  the previous default behavior.
* Added an optional `arc_height` aesthetic to `geom_link()` so curves, labels,
  and sashimi y-axis limits use the same resolved junction heights.

# ezGenomeTracks 0.0.16

## Changes

* Reduced whitespace in `ez_sashimi()` by fitting shared y-axis limits to coverage
  and actual junction curve extrema, with a single 5% padding allowance.
* Added validation for finite, non-negative `height_factor` values and regression
  coverage for unequal arc endpoints, multiple tracks, and zero-height plots.

# ezGenomeTracks 0.0.15

## Changes

* Fixed integer overflow in genome-wide Manhattan cumulative positions, preventing
  later chromosomes and highlighted SNPs from being dropped with integer BP inputs.

* Consolidated GTF/GFF loading in `ez_gene()`:
  - GTF/GFF file paths are now standardized through `import_gtf()` to produce a consistent data-frame schema.
  - Retained direct `rtracklayer::import()` handling only for non-GTF generic file paths.
  - Updated `ez_gene()` documentation to reflect the canonical `import_gtf()` pathway and deprecate `auto_import` behavior.

# ezGenomeTracks (development version)

## Major Changes
* BigWig file processing now uses `megadepth` for significantly improved performance
  - Region-based BigWig queries are 2-50x faster depending on the number of regions
  - Particularly beneficial for remote BigWig files (HTTP/HTTPS URLs)
  - Built-in parallelization support for processing multiple BigWig files
  - All existing APIs remain unchanged; upgrade is transparent to users

* v0.0.1 release.
