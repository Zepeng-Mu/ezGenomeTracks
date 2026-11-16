# ezGenomeTracks Helper

`ezGenomeTracks` is a ggplot2-based R package for genome browser-style
track visualization. It provides `ez_*()` wrappers (quick, high-level)
and `geom_*()` layers (full ggplot2 control).

## Installation

``` r

# install.packages("pak")
pak::pak("Zepeng-Mu/ezGenomeTracks")
```

------------------------------------------------------------------------

## Core Concepts

### 1. Region and gene lookup

Regional track functions accept a region such as
`"chr1:1000000-2000000"`. Most also accept `gene =` with `gene_db =` to
resolve coordinates; the database can be a TxDb object, GTF/GFF path, or
annotation data frame returned by
[`import_gtf()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/import_gtf.md).
Some functions can infer the lookup database from their annotation
data-frame input. If both `region` and `gene` are given, `region` takes
precedence.
[`ez_manhattan()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_manhattan.md)
is genome-wide and does not require a region; use
[`ez_locusZoom()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_locusZoom.md)
for a regional GWAS plot.

All regional tracks in a stacked figure must use the same region so
their x-axes align.

### 2. Input types

Input types depend on the wrapper; they are not interchangeable across
all functions: - Coverage accepts GRanges, a data frame, file paths, or
lists of data sources. Multiple files can be shown as tracks or
averaged. - Gene tracks accept a GTF/GFF path, TxDb object, or
annotation data frame. - Feature tracks accept a BED-like file path or a
data frame; interaction tracks accept supported interaction objects,
data frames, file paths, or lists. - Hi-C accepts a dense matrix, sparse
data frame, or file path. -
[`ez_manhattan()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_manhattan.md)
and
[`ez_locusZoom()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_locusZoom.md)
accept GWAS data frames (and
[`ez_manhattan()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_manhattan.md)
also accepts multiple inputs);
[`ez_sequence()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_sequence.md)
requires a BSgenome object.

### 3. Required column names

Follow GRanges-style naming: \| Column \| Meaning \| \|—\|—\| \|
`seqnames` \| chromosome, e.g. `"chr1"` \| \| `start` \| start position
(1-based) \| \| `end` \| end position \| \| `strand` \| `"+"`, `"-"`, or
an unknown value for gene tracks; factor levels are optional \| \|
`score` \| numeric signal value (coverage, peak score, etc.) \|

### 4. All tracks are ggplot2 objects

`ez_*()` returns a `ggplot` object — you can add ggplot2 layers
(`+ theme(...)`, `+ labs(...)`) on top of any track.

------------------------------------------------------------------------

## Track Types & `ez_*` Wrappers

### Coverage / Signal Track — `ez_coverage()`

Plot a signal over intervals (bigWig, bedGraph, or a data frame with
`seqnames/start/end/score`).

``` r

library(ezGenomeTracks)
region <- "chr1:100000-101000"

# From a data frame
cov_df <- data.frame(
  seqnames = "chr1",
  start = seq(100000, 100990, by = 10),
  end   = seq(100009, 100999, by = 10),
  score = rnorm(100, 10, 2)
)
track_cov <- ez_coverage(cov_df, region = region)

# From a file path
track_cov <- ez_coverage("path/to/signal.bw", region = region)

# Multiple tracks via named list
track_cov <- ez_coverage(
  list(Sample1 = "s1.bw", Sample2 = "s2.bw"),
  region = region,
  colors = c("steelblue", "tomato")
)
```

**Key parameters:** - `type`: `"area"` (default), `"line"`, or
`"heatmap"` - `colors`: single color or vector of colors for multiple
tracks/groups - `group_var`: column name to color by within a single
data frame - `y_axis_style`: `"none"` (default) \| `"simple"` \|
`"minmax"` \| `"full"` - `alpha`: transparency (default `0.5`) -
`average = TRUE`: average multiple files into one track - `summary_fun`:
`"mean"` (default), `"median"`, `"max"`, `"min"`, or `"sum"` when
averaging - `n_bins`: maximum bins for BigWig queries (default `2000`;
raise for finer detail) - `strand = "R"`: negate the signal to display
reverse-strand coverage below zero - `y_range`: fix y-axis limits,
e.g. `c(0, 50)`

Region-filtered local or remote BigWig inputs use `megadepth` for faster
bin queries. Install its command-line binary once with
[`megadepth::install_megadepth()`](https://rdrr.io/pkg/megadepth/man/install_megadepth.html)
after installing the package.

------------------------------------------------------------------------

### Gene / Transcript Track — `ez_gene()`

Plot gene models from a GTF file, TxDb object, or a data frame.

``` r

# From a data frame (must have seqnames, start, end, strand, type, gene_id)
genes_df <- data.frame(
  seqnames      = "chr1",
  start         = c(100050, 100200),
  end           = c(100150, 100350),
  strand        = factor(c("+", "+"), levels = c("-", "+", "*")),
  type          = "exon",
  gene_id       = "GENE1",
  transcript_id = "TX1",
  gene_name     = "GENE1"
)
track_gene <- ez_gene(genes_df, region = region)

# From a GTF file (auto-imports with region filtering)
track_gene <- ez_gene("genes.gtf", region = region)

# From a TxDb object
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
track_gene <- ez_gene(TxDb.Hsapiens.UCSC.hg38.knownGene, region = region)

# Look up region by gene name instead of coordinates
track_gene <- ez_gene(txdb, gene = "PTPRC", gene_db = txdb)
```

**Key parameters:** - `label`: column to label genes with (default
`"gene_name"`); set `label = NULL` to hide - `label_style`: `"auto"` \|
`"repel"` \| `"simple"` \| `"none"` - `max_labels`: limit number of
labels shown - `exon_fill`, `exon_color`, `intron_color`: explicit
colors (bypasses strand-based coloring) - Default colors: plus strand =
`"green4"`, minus strand = `"orange2"`

Gene annotations should use `"+"` and `"-"` strand values. If a factor
is desired, use:

``` r

strand = factor(strand_vec, levels = c("-", "+", "*"))
```

GTF/GFF paths are standardized through
[`import_gtf()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/import_gtf.md)
before plotting. It returns a data frame with `seqnames`, `start`,
`end`, `strand`, `type`, `gene_id`, `gene_name`, and `transcript_id`.
The default retained feature types include genes, exons, transcripts,
CDS, and start/stop codons; use `features = "all"` to retain every
feature. Supply `region` to import only a locus.

Gene labels support `label_style = "auto"`, `"simple"`, `"repel"`, or
`"none"`; `"repel"` requires the optional `ggrepel` package. Use
`max_labels` and `label_priority` to limit labels in dense loci.

------------------------------------------------------------------------

### Feature / Peak Track — `ez_feature()`

Plot genomic intervals as rectangles (e.g. ChIP-seq peaks, regulatory
elements).

``` r

features_df <- data.frame(
  seqnames = "chr1",
  start    = c(100120, 100300),
  end      = c(100180, 100360),
  score    = c(12, 8)
)
track_feat <- ez_feature(features_df, region = region)

# Color by score (gradient)
track_feat <- ez_feature(features_df, region = region,
                         use_score = TRUE, fill = "darkred")

# From a BED file
track_feat <- ez_feature("peaks.bed", region = region)
```

**Key parameters:** - `fill`: fill color (or high end of gradient when
`use_score = TRUE`) - `color`: border color (default `"black"`) -
`alpha`: transparency (default `0.7`) - `height`: rectangle height 0–1
(default `0.8`) - `use_score`: color-code by `score` column (default
`FALSE`)

------------------------------------------------------------------------

### Interaction / Arc Track — `ez_link()`

Draw arcs between pairs of genomic intervals (enhancer–promoter
contacts, etc.).

Input data frame needs columns: `chr1`, `start1`, `end1`, `chr2`,
`start2`, `end2`, optionally `score`.

``` r

interactions_df <- data.frame(
  chr1 = "chr1", start1 = 100120, end1 = 100160,
  chr2 = "chr1", start2 = 100300, end2 = 100340,
  score = 5
)
track_arc <- ez_link(interactions_df, region = region)

# Score-based coloring
track_arc <- ez_link(interactions_df, region = region,
                     use_score = TRUE, colors = "steelblue")
```

**Key parameters:** - `direction`: `"down"` (default) \| `"up"` -
`curvature`: arc curvature 0–1 (default `0.5`) - `size`: line width
(default `0.5`) - `use_score`: color arcs by score - `colors`: color or
vector of colors

------------------------------------------------------------------------

### Manhattan Track — `ez_manhattan()`

Plot association statistics (e.g. GWAS -log10 p-values).

``` r

manhattan_df <- data.frame(
  CHR = rep(1:3, each = 50),
  BP  = rep(seq(100000, 109800, by = 200), 3),
  P   = runif(150, 1e-8, 1),
  SNP = paste0("rs", seq_len(150))
)
track_manh <- ez_manhattan(manhattan_df)
```

------------------------------------------------------------------------

### Hi-C Contact Matrix — `ez_hic()`

Plot binned pairwise contact frequencies as a triangular heatmap
(default) or square matrix.

Input: sparse data frame with `seqnames`, `start1`, `start2`, `score`;
or a dense matrix; or a file path.

``` r

hic_df <- tidyr::expand_grid(
  bin1 = seq(100000, 100000 + 4 * 200, by = 200),
  bin2 = seq(100000, 100000 + 4 * 200, by = 200)
) |>
  dplyr::filter(bin2 >= bin1) |>
  dplyr::mutate(score = runif(dplyr::n()), seqnames = "chr1") |>
  dplyr::rename(start1 = bin1, start2 = bin2)

track_hic <- ez_hic(hic_df, region = region, resolution = 200)

# Square view
track_hic <- ez_hic(hic_df, region = region, resolution = 200, style = "square")
```

**Key parameters:** - `resolution`: bin size in bp (default `10000`) -
`style`: `"triangle"` (default) \| `"square"` - `palette`: `"cooler"`
(default) \| `"ylgnbu"` \| `"viridis"` \| `"bwr"` - `transform`:
`"identity"` (default) \| `"log10"` \| `"log2"` \| `"sqrt"` -
`max_distance`: trim triangle to a max interaction distance (bp) -
`show_diagonal`: whether to include diagonal/self-interactions (default
`TRUE`) - `rasterize = TRUE`: optionally rasterize large matrices when
`ggrastr` is installed

------------------------------------------------------------------------

### Nucleotide Sequence Track — `ez_sequence()`

Fetch reference sequence from a BSgenome object and render one base per
genomic position. The relevant BSgenome data package must be installed
separately (for example `BSgenome.Hsapiens.UCSC.hg38`).

``` r

library(BSgenome.Hsapiens.UCSC.hg38)
seq_track <- ez_sequence(
  Hsapiens,
  region = "chr1:1000000-1000050"
)

# Colored tiles with letters; customize selected base colors
seq_tiles <- ez_sequence(
  Hsapiens,
  region = "chr1:1000000-1000050",
  style = "tile",
  colors = c(A = "purple", T = "pink")
)
```

**Key parameters:** - `style`: `"text"` (default; colored letters) or
`"tile"` (colored base tiles) - `show_labels`: `TRUE`, `FALSE`, or
`"auto"`; auto labels only regions up to `max_label_bp` - `colors`:
named base-color overrides for A, C, G, T, and N - `gene`, `gene_db`,
`extend`, `extend_type`: optionally resolve the region from a gene

------------------------------------------------------------------------

### Regional GWAS / LocusZoom — `ez_locusZoom()`

Use for a single locus; use
[`ez_manhattan()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_manhattan.md)
for genome-wide, multi-chromosome results. Input is a GWAS data frame
and supports common GWAS columns (`CHR`, `BP`, `P`, `SNP`) as well as
GRanges-style column names, with automatic detection or explicit `chr`,
`bp`, `p`, and `snp`.

``` r

regional <- ez_locusZoom(
  gwas_df,
  region = "chr3:1000-100000",
  r2 = ld_r2,
  lead_snp = "rs96"
)
```

`r2` colors points by linkage disequilibrium and must have one value per
input row; the function subsets it when filtering to the region.
`lead_snp`, `highlight_snps`, and `threshold_p` control variant
highlighting and the significance line. Like other regional tracks, it
can resolve a region using `gene` and `gene_db` and can be stacked with
[`vstack_plot()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/vstack_plot.md).

[`ez_manhattan()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_manhattan.md)
is for genome-wide data from multiple chromosomes. Regional
`region`/`gene` arguments on
[`ez_manhattan()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_manhattan.md)
are deprecated; use
[`ez_locusZoom()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_locusZoom.md)
instead.

------------------------------------------------------------------------

### Sashimi Plot — `ez_sashimi()`

RNA-seq coverage + splice junction arcs in one track.

``` r

coverage <- data.frame(
  seqnames = "chr1", start = 1:100, end = 2:101,
  score = c(runif(30, 5, 10), rep(0, 20), runif(50, 5, 10))
)
junctions <- data.frame(
  seqnames = "chr1", start = 30, end = 50, score = 15
)
track_sashimi <- ez_sashimi(coverage, junctions, "chr1:1-100")

# Multi-sample
track_sashimi <- ez_sashimi(
  coverage_data = list(S1 = cov1, S2 = cov2),
  junction_data = list(S1 = junc1, S2 = junc2),
  region = region,
  colors = c("purple", "orange")
)
```

**Key parameters:** - `junction_direction`: `"alternate"` (default) \|
`"up"` \| `"down"` - `show_labels`: show arc read-count labels (default
`TRUE`) - `score_transform`: `"identity"` \| `"log10"` \| `"sqrt"`
(scale arc thickness)

------------------------------------------------------------------------

## Composing Multiple Tracks

### Vertical stacking — `vstack_plot()`

All tracks must use the **same region**. Pass each plot as a separate
argument.

``` r

combined <- vstack_plot(
  track_cov,
  track_gene,
  track_feat,
  track_arc,
  region  = region,
  heights = c(2, 1, 1)   # one value per additional track (length = n_tracks - 1)
)
combined
```

Pass plots as separate arguments (not a list). `heights` must have
length **n_tracks − 1**, not n_tracks. `region` reapplies the same
genomic x-scale to each track.

### Horizontal stacking — `hstack_plot()`

Side-by-side regions (no shared x-axis required).

``` r

combined_h <- hstack_plot(track_cov, track_gene, widths = 2)
```

[`hstack_plot()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/hstack_plot.md)
also takes separate plot arguments; `widths` has length **n_plots − 1**.

------------------------------------------------------------------------

## Annotation Helpers

Add lines, rectangles, and text to any track:

``` r

track <- add_vline(track_cov, position = 100500, color = "red", linetype = "dashed")
track <- add_hline(track_cov, y = 15, color = "blue")
track <- add_rect(track_cov, xmin = 100200, xmax = 100400, fill = "yellow", alpha = 0.2)
track <- add_text(track_cov, x = 100350, y = 20, label = "peak")
```

------------------------------------------------------------------------

## Using Gene Name Instead of Coordinates

Regional wrappers accept `gene =` + `gene_db =` to auto-resolve the
region. Use a TxDb object, GTF/GFF path, or
[`import_gtf()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/import_gtf.md)
annotation data frame:

``` r

library(TxDb.Hsapiens.UCSC.hg38.knownGene)
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene

track_cov  <- ez_coverage(signal_df, gene = "PTPRC", gene_db = txdb)
track_gene <- ez_gene(txdb, gene = "PTPRC", gene_db = txdb)

# Extend the window by 20%
track_cov <- ez_coverage(signal_df, gene = "PTPRC", gene_db = txdb, extend = 0.2)
# Or by exact bp
track_cov <- ez_coverage(signal_df, gene = "PTPRC", gene_db = txdb,
                          extend = 5000, extend_type = "bp")
```

------------------------------------------------------------------------

## Common Patterns

### Quick multi-sample coverage panel

``` r

region <- "chr6:29900000-30100000"

tracks <- ez_coverage(
  list(
    "Naive B"  = "naive_b.bw",
    "Memory B" = "memory_b.bw",
    "Plasma"   = "plasma.bw"
  ),
  region = region,
  colors = c("#4C72B0", "#DD8452", "#55A868"),
  y_axis_style = "simple"
)

genes <- ez_gene("hg38_genes.gtf", region = region, label = "gene_name")

vstack_plot(tracks, genes, region = region, heights = c(3))
```

### Fix y-axis across samples for fair comparison

``` r

t1 <- ez_coverage(df1, region = region, y_range = c(0, 50))
t2 <- ez_coverage(df2, region = region, y_range = c(0, 50))
vstack_plot(t1, t2, region = region, heights = c(1))
```

### Average biological replicates

``` r

track_avg <- ez_coverage(
  c("rep1.bw", "rep2.bw", "rep3.bw"),
  region = region,
  average = TRUE,
  summary_fun = "mean"
)
```

------------------------------------------------------------------------

## Tips & Common Pitfalls

- **Same region for all tracks** —
  [`vstack_plot()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/vstack_plot.md)
  relies on this; mismatched regions will produce misaligned x-axes.
- **`heights` length** — must be `n_tracks − 1`. For 3 tracks pass
  `heights = c(2, 1)`.
- **Gene strand values** — use `"+"` or `"-"` (unknown values are also
  supported); factor levels are optional.
- **Column names are exact** — `seqnames` not `chr`, `start` not
  `chromStart`. Wrappers look for these names specifically.
- **Large files** — supply `region =` to enable region-filtered import;
  BigWig region queries use megadepth when available.
- **GTF/GFF annotations** — use
  [`import_gtf()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/import_gtf.md)
  for a standardized annotation data frame, or pass the path directly to
  [`ez_gene()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_gene.md).
- **GWAS scope** — use
  [`ez_manhattan()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_manhattan.md)
  for multiple chromosomes and
  [`ez_locusZoom()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_locusZoom.md)
  for one region.
- **Sequence tracks** —
  [`ez_sequence()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_sequence.md)
  needs a compatible, separately installed BSgenome reference package.
- **ggplot2 composability** — every `ez_*()` result is a plain ggplot
  object. Add `+ theme(...)`, `+ ggtitle(...)`, etc. freely.
