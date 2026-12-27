---
name: ezgenometracks
description: >
  Helper for writing R code with the ezGenomeTracks package — a ggplot2-based genome browser track library.
  Use this skill whenever the user is working with ezGenomeTracks, asks how to plot genomic data in R
  (coverage, genes, peaks, Hi-C, interactions, Manhattan/LocusZoom, sashimi, or nucleotide sequence),
  wants to stack genome tracks, or asks about any of its functions (ez_coverage, ez_gene, ez_feature,
  ez_link, ez_hic, ez_manhattan, ez_locusZoom, ez_sashimi, ez_sequence, import_gtf,
  vstack_plot, hstack_plot, or geom_* layers). Also trigger for bigWig (.bw), bedGraph, BED,
  BEDPE, GTF/GFF (including .gz), tab-delimited Hi-C matrices, BSgenome, or TxDb inputs
  in the context of plotting in R. Do NOT wait for the user to explicitly say
  "use the skill" — if the task involves genome track visualization in R, use this skill proactively.
---

# ezGenomeTracks Helper

`ezGenomeTracks` is a ggplot2-based R package for genome browser-style track visualization.
It provides `ez_*()` wrappers (quick, high-level) and `geom_*()` layers (full ggplot2 control).

## Installation

```r
# install.packages("pak")
pak::pak("Zepeng-Mu/ezGenomeTracks")
```

---

## Core Concepts

### 1. Region and gene lookup
Regional track functions accept a region such as `"chr1:1000000-2000000"`. They also accept
`gene =` with `gene_db =` to resolve coordinates; the database can be a TxDb object, GTF/GFF path,
or annotation data frame from `import_gtf()` with `gene` rows. `ez_gene()` can use its TxDb or
annotation input for lookup. If both `region` and `gene` are given, use `region` alone to avoid a
warning. `ez_manhattan()` requires multiple chromosomes; use `ez_locusZoom()` for a regional GWAS plot.

All regional tracks in a stacked figure must use the same region so their x-axes align.

### 2. Input types
Input types depend on the wrapper; they are not interchangeable across all functions:
- Coverage accepts GRanges, a data frame, file paths, or lists of data sources. Multiple files
  can be overlaid, faceted, or averaged.
- Gene tracks accept a GTF/GFF path, TxDb object, or annotation data frame.
- Feature tracks accept a BED file path or a data frame; interaction tracks accept GRanges,
  GInteractions, data frames, BEDPE paths, or lists.
- Hi-C accepts a dense matrix, sparse data frame, or tab-delimited matrix file with row and column headers.
- `ez_manhattan()` and `ez_locusZoom()` accept GWAS data frames (and `ez_manhattan()` also accepts
  lists of data frames); `ez_sequence()` requires a BSgenome object.

### 3. Required column names
Follow GRanges-style naming:
| Column | Meaning |
|---|---|
| `seqnames` | chromosome, e.g. `"chr1"` |
| `start` | start position (1-based) |
| `end` | end position |
| `strand` | `"+"`, `"-"`, or an unknown value for gene tracks; factor levels are optional |
| `score` | numeric signal value (coverage, peak score, etc.) |

### 4. All tracks are ggplot2 objects
Each track wrapper returns a `ggplot` object — add ggplot2 layers (`+ theme(...)`, `+ labs(...)`)
to customize it. For low-level plots, combine `geom_*()` layers with `scale_x_genome_region()`
to format genomic coordinates and align tracks.

---

## Track Types & `ez_*` Wrappers

### Coverage / Signal Track — `ez_coverage()`

Plot a signal over intervals (bigWig, bedGraph, or a data frame with `seqnames/start/end/score`).

```r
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

# From a file path (replace with your own file)
track_bw <- ez_coverage("path/to/signal.bw", region = region)

# Facet a list of inputs; use c("s1.bw", "s2.bw") instead to overlay the files
track_cov_facets <- ez_coverage(
  list(Sample1 = "s1.bw", Sample2 = "s2.bw"),
  region = region,
  colors = c("steelblue", "tomato")
)
```

**Key parameters:**
- `type`: `"area"` (default), `"line"`, or `"heatmap"`
- `colors`: single color or vector of colors for multiple tracks/groups
- `group_var`: column to group by; `color_by` selects `"group"` (default) or `"track"`
- `track_labels`: custom sample labels; `facet_label_position`: `"top"` (default) or `"left"`
- `y_axis_style`: `"none"` (default) | `"simple"` | `"minmax"` | `"full"`
- `alpha`: transparency (default `0.5`)
- `average = TRUE`: summarize a vector of files into one track, or summarize file vectors
  within each list element separately
- `summary_fun`: `"mean"` (default), `"median"`, `"max"`, `"min"`, or `"sum"` when averaging
- `n_bins`: maximum bins for BigWig queries (default `2000`; raise for finer detail)
- `strand = "R"`: negate the signal to display reverse-strand coverage below zero
- `bin_width`: binning width in bp (default `NULL`); `area_border = FALSE` removes area rectangle borders
- `y_range`: fix y-axis limits, e.g. `c(0, 50)`; `NULL` (default) uses a shared data-derived range

Region-filtered local or remote BigWig inputs try `megadepth` for faster bin queries and fall back
to `rtracklayer` with a warning on failure. Install the binary once with `megadepth::install_megadepth()`.

---

### Gene / Transcript Track — `ez_gene()`

Plot gene models from a GTF file, TxDb object, or a data frame.

```r
# From a data frame (gene bounds plus exons)
genes_df <- data.frame(
  seqnames      = "chr1",
  start         = c(100050, 100050, 100200),
  end           = c(100350, 100150, 100350),
  strand        = "+",
  type          = c("gene", "exon", "exon"),
  gene_id       = "GENE1",
  transcript_id = c(NA, "TX1", "TX1"),
  gene_name     = "GENE1"
)
track_gene <- ez_gene(genes_df, region = region)
track_packed <- ez_gene(genes_df, region = region, y = "pack")
track_tx <- ez_gene(genes_df, region = region, y = "transcript_id", label = "transcript_id")

# Import once and reuse the annotation across loci
gtf_file <- system.file("extdata", "example_genes.gtf", package = "ezGenomeTracks")
annotation <- import_gtf(gtf_file, features = c("gene", "transcript", "exon"))
track_gtf <- ez_gene(annotation, region = "chr1:1009000-1043000")
```

**Key parameters:**
- `y = "strand"` (default) separates strands; `"pack"` puts overlapping genes on separate rows
  and reuses rows for nonoverlapping genes without losing strand colors
- `y = "transcript_id"` draws one model per transcript from GTF/GFF or an annotation data frame
  with transcript IDs, not a TxDb. Connecting lines use transcript bounds or span visible exons
  when transcript rows are missing
- `label`: column to label genes with (default `"gene_name"`); set `label = NULL` to hide
- `label_style`: `"auto"` (default) | `"simple"` | `"repel"` | `"none"`;
  `"repel"` requires `ggrepel`
- `max_labels`: limit labels, ordered by `label_priority` (default `"length"`)
- `exon_fill`, `exon_color`, `intron_color`: explicit colors (bypasses strand-based coloring)
- Strand colors for `"strand"` and `"pack"`: plus = `"green4"`, minus = `"orange2"`

GTF/GFF paths are standardized through `import_gtf()` before plotting; `auto_import` is deprecated
and ignored. Prepared annotations use `seqnames`, `start`, `end`, `strand`, `type`, `gene_id`,
`gene_name`, and `transcript_id` (needed for transcript layout).
The default retained feature types include genes, exons, transcripts, CDS, and start/stop codons;
use `features = "all"` to retain every feature. Supply `region` to import only a locus, or omit it
to reuse the same data frame across loci. `ez_gene()` does not take GRanges directly.

---

### Feature / Peak Track — `ez_feature()`

Plot genomic intervals as rectangles (e.g. ChIP-seq peaks, regulatory elements).

```r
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
track_bed <- ez_feature("peaks.bed", region = region)
```

**Key parameters:**
- `fill`: fill color (default `"gray70"`; high end of gradient when `use_score = TRUE`)
- `color`: border color (default `"black"`)
- `alpha`: transparency (default `0.7`)
- `height`: rectangle height 0–1 (default `0.8`)
- `use_score`: color-code by `score` column (default `FALSE`)

---

### Interaction / Arc Track — `ez_link()`

Draw arcs between pairs of genomic intervals (enhancer–promoter contacts, etc.).

For data frames, supply both anchor intervals (`start1`, `end1`, `start2`, `end2`) and subset the
intended chromosome before plotting. Include `score` for score-based coloring.

```r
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

**Key parameters:**
- `direction`: `"down"` (default) | `"up"`
- `curvature`: arc curvature 0–1 (default `0.5`)
- `height_factor`: scales arc height with genomic span (default `0.15`)
- `size`: line width (default `0.5`)
- `use_score`: color arcs by score (default `FALSE`); otherwise use `colors` (default `"gray50"`)
- `geom_link()` also accepts an optional `arc_height` aesthetic for explicit non-negative
  Bezier control-point heights in y-axis units

---

### Manhattan Track — `ez_manhattan()`

Plot genome-wide association statistics from a data frame or a list of data frames.
Columns are auto-detected or set with `chr`, `bp`, `p`, and `snp`.

```r
manhattan_df <- data.frame(
  CHR = rep(1:3, each = 50),
  BP  = rep(seq(100000, 109800, by = 200), 3),
  P   = runif(150, 1e-8, 1),
  SNP = paste0("rs", seq_len(150))
)
manhattan_df$P[101] <- 1e-10
track_manh <- ez_manhattan(manhattan_df)

# Label selected SNPs (requires ggrepel)
track_labeled <- ez_manhattan(manhattan_df, label = "SNP", label_snps = c("rs1", "rs51"))

# Rasterize dense SNP layers (requires scattermore)
track_raster <- ez_manhattan(manhattan_df, scattermore = TRUE, pixels = c(2400, 1000))
```

- `logp = TRUE` (default) plots `-log10(p)`; use `logp = FALSE` for pre-transformed scores.
  Supply `threshold_p` on the same scale as the input.
- Pass `label` (text column) and `label_snps` (SNP IDs) together; these also work in `geom_manhattan()`.
- `scattermore = TRUE` rasterizes only the main SNP layer. Set the raster dimensions with
  `pixels` and use `pointsize` instead of `size`; highlights, labels, and thresholds stay vector.

---

### Hi-C Contact Matrix — `ez_hic()`

Plot binned pairwise contact frequencies as a triangular heatmap (default) or square matrix.

Use `pos1`/`pos2` for genomic bin centers or `bin1`/`bin2` for one-based bin indices, plus
`score` or `count`. Dense matrices and tab-delimited matrix files are positioned using the
region start and `resolution`; they should contain the locus you want to plot.

```r
hic_df <- expand.grid(bin1 = 1:5, bin2 = 1:5)
hic_df$score <- 1 / (1 + abs(hic_df$bin1 - hic_df$bin2))

track_hic <- ez_hic(hic_df, region = region, resolution = 200)

# Square view
track_hic_square <- ez_hic(hic_df, region = region, resolution = 200, style = "square")
```

**Key parameters:**
- `resolution`: bin size in bp (default `10000`)
- `style`: `"triangle"` (default) | `"square"`
- `palette`: `"cooler"` (default) | `"ylgnbu"` | `"viridis"` | `"bwr"`
- `transform`: `"identity"` (default) | `"log10"` | `"log2"` | `"sqrt"`
- Triangle only: `max_distance` trims to a maximum interaction distance (bp);
  `show_diagonal = FALSE` hides self-interactions (default `TRUE`)
- `rasterize = TRUE`: optionally rasterize large matrices when `ggrastr` is installed

---

### Nucleotide Sequence Track — `ez_sequence()`

Fetch reference sequence from a BSgenome object and render one base per genomic position.
The relevant BSgenome data package must be installed separately (for example
`BSgenome.Hsapiens.UCSC.hg38`).

```r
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

**Key parameters:**
- `style`: `"text"` (default; colored letters) or `"tile"` (colored base tiles)
- `show_labels`: `TRUE`, `FALSE`, or `"auto"` (default); auto labels regions up to
  `max_label_bp` (default `200`). Use `"tile"` for wider regions: `"text"` without labels is blank
- `colors`: named base-color overrides for A, C, G, T, and N; inspect defaults with `ez_sequence_palette()`
- `gene`, `gene_db`, `extend`, `extend_type`: optionally resolve the region from a gene

---

### Regional GWAS / LocusZoom — `ez_locusZoom()`

Use for a single locus; use `ez_manhattan()` for genome-wide, multi-chromosome results.
Input is a GWAS data frame and supports common GWAS columns (`CHR`, `BP`, `P`, `SNP`) as well as
GRanges-style column names, with automatic detection or explicit `chr`, `bp`, `p`, and `snp`.

```r
regional <- ez_locusZoom(
  manhattan_df,
  region = "chr3:100000-105000",
  r2 = ifelse(manhattan_df$CHR == 3, exp(-abs(manhattan_df$BP - 100000) / 1000), 0),
  lead_snp = "rs101",
  threshold_p = 5e-8
)
```

The example uses simulated LD values. `r2` must have one value per input row; the function
subsets it when filtering to the region. `lead_snp`, `highlight_snps`, and `threshold_p` control
variant highlighting and the significance line. Like other regional tracks, it can resolve a
region using `gene` and `gene_db` and can be stacked with `vstack_plot()`.

`ez_manhattan()` is for genome-wide data from multiple chromosomes. Regional `region`/`gene`
arguments on `ez_manhattan()` are deprecated; use `ez_locusZoom()` instead.

---

### Sashimi Plot — `ez_sashimi()`

RNA-seq coverage + splice junction arcs in one track. Each source can be a data frame,
GRanges, or a supported file path (e.g. BigWig for coverage or BED for junctions).
For facets, use matching named lists of coverage and junction sources.

```r
coverage <- data.frame(
  seqnames = "chr1", start = 1:100, end = 1:100,
  score = c(runif(30, 5, 10), rep(0, 20), runif(50, 5, 10))
)
junctions <- data.frame(
  seqnames = "chr1", start = 30, end = 50, score = 15
)
track_sashimi <- ez_sashimi(coverage, junctions, "chr1:1-100")

# Multi-sample (scaled copies for illustration)
track_sashimi_facets <- ez_sashimi(
  coverage_data = list(S1 = coverage, S2 = transform(coverage, score = score / 2)),
  junction_data = list(S1 = junctions, S2 = transform(junctions, score = 8)),
  region = "chr1:1-100",
  colors = c("purple", "orange")
)
```

**Key parameters:**
- `junction_direction`: `"alternate"` (default) | `"up"` | `"down"`
- `height_factor = "auto"` (default): shared, bounded square-root arc heights based on junction
  clusters and coverage; use a finite non-negative number for manual length-proportional heights
- `show_labels`: show arc read-count labels (default `TRUE`)
- `score_transform`: `"identity"` (default) | `"log10"` | `"sqrt"`; `linewidth_range`
  controls arc thickness (default `c(0.1, 1.5)`)

---

## Composing Multiple Tracks

### Vertical stacking — `vstack_plot()`

All tracks must use the **same region**. Pass each plot as a separate argument.

```r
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

Pass plots as separate arguments (not a list). `heights` must have length **n_tracks − 1**,
not n_tracks. `region` reapplies `scale_x_genome_region()` to each track; omit it when the plots
already have the desired shared scale and limits.

### Horizontal stacking — `hstack_plot()`

Side-by-side regions (no shared x-axis required).

```r
combined_h <- hstack_plot(track_cov, track_gene, widths = 2)
```

`hstack_plot()` also takes separate plot arguments; `widths` has length **n_plots − 1**.

---

## Annotation Helpers

Add lines, rectangles, and text to any track:

```r
track <- add_vline(track_cov, position = 100500, linewidth = 0.5, linetype = "dashed")
track <- add_hline(track, y = 15, color = "blue")
track <- add_rect(track, xmin = 100200, xmax = 100400, fill = "yellow", alpha = 0.2)
track <- add_text(track, x = 100350, y = 20, label = "peak")
```

---

## Using Gene Name Instead of Coordinates

Use `extend_type = "proportion"` (default) to extend by a fraction of the gene length on each
side (`extend = 0.1` by default), or `"bp"` for a fixed number of base pairs.
For TxDb symbol lookup supply `org_db` if the matching OrgDb is not detected. Use explicit
`region` values if lookup fails on a GTF annotation with multiple gene rows.

```r
gene_cov <- ez_coverage(cov_df, gene = "GENE1", gene_db = genes_df, extend = 0.2)
gene_model <- ez_gene(genes_df, gene = "GENE1", extend = 0.2)
vstack_plot(gene_cov, gene_model)

# Or extend by an exact number of bp on each side
gene_cov_bp <- ez_coverage(cov_df, gene = "GENE1", gene_db = genes_df,
                           extend = 40, extend_type = "bp")
```

---

## Common Patterns

### Quick multi-sample coverage panel

```r
# Replace the example paths with files from the same genome assembly
panel_region <- "chr6:29900000-30100000"

tracks <- ez_coverage(
  list(
    "Naive B"  = "naive_b.bw",
    "Memory B" = "memory_b.bw",
    "Plasma"   = "plasma.bw"
  ),
  region = panel_region,
  colors = c("#4C72B0", "#DD8452", "#55A868"),
  y_axis_style = "simple"
)

genes <- ez_gene("hg38_genes.gtf", region = panel_region, label = "gene_name")

vstack_plot(tracks, genes, heights = 1/3)
```

### Fix y-axis across samples for fair comparison

```r
t1 <- ez_coverage(cov_df, region = region, y_range = c(0, 50))
t2 <- ez_coverage(transform(cov_df, score = score * 2), region = region, y_range = c(0, 50))
vstack_plot(t1, t2, region = region, heights = c(1))
```

### Average biological replicates

```r
track_avg <- ez_coverage(
  # Replace with your replicate files
  c("rep1.bw", "rep2.bw", "rep3.bw"),
  region = region,
  average = TRUE,
  summary_fun = "mean"
)
```

---

## Tips & Common Pitfalls

- **Same region for all tracks** — `vstack_plot()` relies on this; mismatched regions will produce misaligned x-axes.
- **`heights` length** — must be `n_tracks − 1`. For 3 tracks pass `heights = c(2, 1)`.
- **Gene strand values** — use `"+"` or `"-"` (unknown values are also supported); factor levels are optional.
- **Coordinate columns** — use `seqnames`, `start`, and `end` for interval data frames, and
  match chromosome names to the input. GWAS, interaction, and Hi-C inputs use their own schemas.
- **Large files** — supply a narrow region for region-filtered imports; BigWig queries use megadepth when available.
- **GTF/GFF annotations** — use `import_gtf()` for a standardized annotation data frame, or pass the path directly to `ez_gene()`.
- **GWAS scope** — use `ez_manhattan()` for multiple chromosomes and `ez_locusZoom()` for one region.
- **Sequence tracks** — `ez_sequence()` needs a compatible, separately installed BSgenome reference package.
- **ggplot2 composability** — every `ez_*()` result is a plain ggplot object. Add `+ theme(...)`, `+ ggtitle(...)`, etc. freely.
