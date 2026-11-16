# Package index

## Core Functions

Main functions for creating genomic tracks

- [`ez_coverage()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_coverage.md)
  : Easy coverage track visualization
- [`ez_feature()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_feature.md)
  : Create a feature track from genomic regions
- [`ez_gene()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_gene.md)
  : Easy gene track visualization
- [`ez_link()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_link.md)
  : Easy interaction track visualization
- [`ez_sashimi()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_sashimi.md)
  : Easy sashimi plot visualization
- [`ez_manhattan()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_manhattan.md)
  : Easy genome-wide Manhattan plot visualization
- [`ez_sequence()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_sequence.md)
  : Easy nucleotide sequence track visualization
- [`ez_hic()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_hic.md)
  : Easy Hi-C track visualization
- [`ez_locusZoom()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_locusZoom.md)
  : Easy LocusZoom-style regional association plot
- [`vstack_plot()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/vstack_plot.md)
  : Stack multiple genome tracks
- [`hstack_plot()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/hstack_plot.md)
  : Stack multiple plots horizontally

## Geom Functions

Low-level geometric objects for genomic data

- [`geom_coverage()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_coverage.md)
  : Coverage visualization geom
- [`geom_feature()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_feature.md)
  : Geom for genomic feature tracks
- [`geom_gene()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_gene.md)
  : Geom for gene model tracks
- [`geom_link()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_link.md)
  : Geom for genomic interaction links
- [`geom_manhattan()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_manhattan.md)
  : Create a Manhattan plot
- [`geom_sequence()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_sequence.md)
  : Geom for nucleotide sequence tracks
- [`geom_hic()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_hic.md)
  : Geom for Hi-C contact matrix visualization (square heatmap)
- [`geom_hic_triangle()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/geom_hic_triangle.md)
  : Geom for Hi-C contact matrix visualization (triangle/rotated view)

## Data Processing Functions

Functions for importing and processing track data

- [`process_coverage_input()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/process_coverage_input.md)
  : Process signal input into standardized data frame
- [`process_gene_data()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/process_gene_data.md)
  : Process gene annotation data for visualization
- [`process_interaction_data()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/process_interaction_data.md)
  : Process interaction data for visualization
- [`process_interaction_input()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/process_interaction_input.md)
  : Process interaction input into standardized data frame
- [`process_sashimi_data()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/process_sashimi_data.md)
  : Process sashimi plot data for visualization
- [`process_sashimi_input()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/process_sashimi_input.md)
  : Process sashimi plot input into standardized data frames
- [`process_manhattan_input()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/process_manhattan_input.md)
  : Process Manhattan plot input into standardized data frame
- [`process_hic_data()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/process_hic_data.md)
  : Process Hi-C data for visualization
- [`import_genomic_data()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/import_genomic_data.md)
  : Import genomic data from a file into a tidy data frame
- [`import_gtf()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/import_gtf.md)
  : Import and parse GTF/GFF files into standardized data frame
- [`interaction_track()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/interaction_track.md)
  : Create an interaction track from a file

## Themes and Scales

Functions for customizing track appearance

- [`ez_theme()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_theme.md)
  : A minimal theme for genome track visualization
- [`ez_coverage_theme()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_coverage_theme.md)
  : A theme for coverage tracks
- [`ez_feature_theme()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_feature_theme.md)
  : A theme for feature tracks
- [`ez_gene_theme()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_gene_theme.md)
  : A theme for gene tracks
- [`ez_sashimi_theme()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_sashimi_theme.md)
  : A theme for sashimi plots
- [`ez_manhattan_theme()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_manhattan_theme.md)
  : A theme for Manhattan plots
- [`ez_hic_theme()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_hic_theme.md)
  : Hi-C theme
- [`ez_sequence_theme()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_sequence_theme.md)
  : A theme for nucleotide sequence tracks
- [`ez_sequence_palette()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_sequence_palette.md)
  : UCSC nucleotide color palette
- [`scale_x_genome()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/scale_x_genome.md)
  : Scale for genomic coordinates on the x-axis
- [`scale_x_genome_region()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/scale_x_genome_region.md)
  : Create a genomic position scale for a specific chromosome region
- [`scale_y_strand()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/scale_y_strand.md)
  : Y-axis scale for strand tracks
- [`scale_fill_hic()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/scale_fill_hic.md)
  : Scale for Hi-C contact matrix fill colors
- [`hic_palette_cooler()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/hic_palettes.md)
  [`hic_palette_ylgnbu()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/hic_palettes.md)
  [`hic_palette_viridis()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/hic_palettes.md)
  [`hic_palette_bwr()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/hic_palettes.md)
  : Hi-C color palettes

## Annotation Functions

Functions for adding annotations to tracks

- [`add_vline()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/add_vline.md)
  : Add a vertical line to a genome track
- [`add_hline()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/add_hline.md)
  : Add a horizontal line to a genome track
- [`add_rect()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/add_rect.md)
  : Add a rectangle to a genome track
- [`add_text()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/add_text.md)
  : Add text annotation to a genome track

## Helper Functions

Utility functions for data conversion and calculation

- [`granges_to_df()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/granges_to_df.md)
  : Convert a GRanges object to a tidy data frame
- [`df_to_granges()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/df_to_granges.md)
  : Convert a data frame to a GRanges object
- [`parse_region()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/parse_region.md)
  : Parse a genomic region string into a GRanges object
- [`format_genomic_coord()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/format_genomic_coord.md)
  : Format genomic coordinates
- [`extract_txdb_data()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/extract_txdb_data.md)
  : Extract gene data from TxDb object
- [`gene_to_region()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/gene_to_region.md)
  : Convert gene name to genomic region
- [`get_single_coverage()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/get_single_coverage.md)
  : Extract signal data for a single input element
- [`average_coverage()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/average_coverage.md)
  : Average coverage across multiple samples on a common binned grid
- [`plot_signal_df()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/plot_signal_df.md)
  : Plot signal tracks from a data frame with grouping
- [`calculate_link_ylim()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/calculate_link_ylim.md)
  : Calculate y-axis limits for link tracks
- [`stat_bin_signal()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/stat_bin_signal.md)
  : Stat for binning genomic signal data

## Example Datasets

Example datasets for demonstration

- [`example_signal`](https://zepeng-mu.github.io/ezGenomeTracks/reference/example_signal.md)
  : Example signal data
- [`example_peaks`](https://zepeng-mu.github.io/ezGenomeTracks/reference/example_peaks.md)
  : Example peak data
- [`example_genes`](https://zepeng-mu.github.io/ezGenomeTracks/reference/example_genes.md)
  : Example gene data
- [`example_interactions`](https://zepeng-mu.github.io/ezGenomeTracks/reference/example_interactions.md)
  : Example interaction data
- [`example_junctions`](https://zepeng-mu.github.io/ezGenomeTracks/reference/example_junctions.md)
  : Example splice junction data for sashimi plots
- [`example_hic`](https://zepeng-mu.github.io/ezGenomeTracks/reference/example_hic.md)
  : Example Hi-C data
