# Import a GTF once, plot many times

When making gene tracks for several loci, import your GTF once with
[`import_gtf()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/import_gtf.md)
and pass the returned data frame to
[`ez_gene()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_gene.md)
for each plot. Passing a file path to
[`ez_gene()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_gene.md)
reads and parses the GTF each time. Passing the data frame skips that
step: each plot selects its region from the annotation already in
memory.
[`ez_gene()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_gene.md)
does not accept a `GRanges` object directly, so keep the data frame
returned by
[`import_gtf()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/import_gtf.md)
as your plotting input.

## Import your annotation

``` r

library(ezGenomeTracks)

genes <- import_gtf(
  "path/to/annotation.gtf.gz",
  features = c("gene", "transcript", "exon")
)
```

Use a plain `.gtf` or a compressed `.gtf.gz` for the same genome
assembly as your other tracks. Leave `region` unset in
[`import_gtf()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/import_gtf.md)
if you plan to plot loci across the genome. Set it at import only if all
your plots will use the same part of the annotation.

The `features` argument above keeps the rows needed for gene and
transcript tracks without storing unused types. `gene` rows define gene
spans, `exon` rows draw exon boxes, and `transcript` rows define the
spans of individual transcripts.

## Reuse the annotation for different plots

The package includes a small GTF so you can try the workflow without
downloading an annotation.

``` r

library(ezGenomeTracks)
#> Warning: replacing previous import 'AnnotationDbi::select' by 'dplyr::select'
#> when loading 'ezGenomeTracks'
#> ▓▓▓▓▓ ▓▓▓▓▓  ▓▓▓  ▓▓▓▓▓ ▓   ▓  ▓▓▓  ▓   ▓ ▓▓▓▓▓ ▓▓▓▓▓ ▓▓▓▓   ▓▓▓   ▓▓▓  ▓   ▓  ▓▓▓▓
#> ▓░░░░░ ░░▓░░▓ ░░░ ▓░░░░░▓▓  ▓░▓ ░░▓ ▓▓ ▓▓░▓░░░░░ ░▓░░░▓░░░▓ ▓ ░░▓ ▓ ░░░ ▓░ ▓ ░▓ ░░░░
#> ▓▓▓▓░░░ ▓░░░▓░ ▓▓░▓▓▓▓░░▓░▓ ▓░▓░ ░▓░▓░▓ ▓░▓▓▓▓░░░ ▓░░░▓▓▓▓░░▓▓▓▓▓░▓░ ░░░▓▓▓ ░ ░▓▓▓░░░
#> ▓░░░░  ▓ ░ ░▓░░ ▓░▓░░░░ ▓░░▓▓░▓░░ ▓░▓░░░▓░▓░░░░   ▓░░ ▓░░▓░ ▓░░░▓░▓░░   ▓░░▓ ░  ░░▓
#> ▓▓▓▓▓░▓▓▓▓▓  ▓▓▓ ░▓▓▓▓▓░▓░░ ▓░░▓▓▓ ░▓░░ ▓░▓▓▓▓▓░  ▓░░ ▓░░░▓░▓░░░▓░░▓▓▓  ▓░░░▓ ▓▓▓▓░░
#>  ░░░░░ ░░░░░  ░░░ ░░░░░░ ░░  ░░ ░░░ ░░░  ░░░░░░░   ░░  ░░  ░ ░░  ░░ ░░░  ░░  ░ ░░░░ ░
#>   ░░░░░ ░░░░░  ░░░  ░░░░░ ░   ░  ░░░  ░   ░ ░░░░░   ░   ░   ░ ░   ░  ░░░  ░   ░ ░░░░
#> 
#> ezGenomeTracks v0.0.19
#> Easy and flexible genomic track visualization
#> GitHub: https://github.com/Zepeng-Mu/ezGenomeTracks
#> Citation: citation('ezGenomeTracks')

gtf_file <- system.file("extdata", "example_genes.gtf", package = "ezGenomeTracks")
genes <- import_gtf(gtf_file, features = c("gene", "transcript", "exon"))
```

Pass a different `region` to
[`ez_gene()`](https://zepeng-mu.github.io/ezGenomeTracks/reference/ez_gene.md)
for each plot. The chromosome name must match the annotation exactly
(`chr1` and `1` are different).

``` r

ez_gene(genes, region = "chr1:1009000-1043000")
```

![Gene1 on the minus strand and Gene2 on the plus strand in the first
chr1 window.](import_gtf_files/figure-html/first-locus-1.png)

``` r

ez_gene(genes, region = "chr1:1068000-1082000")
```

![Gene4 on the minus strand in the second chr1
window.](import_gtf_files/figure-html/second-locus-1.png)

Use `region` rather than `gene` with a GTF data frame that contains
multiple `gene` rows: the current name or ID lookup can fail on those
inputs.

For a GTF with transcript IDs (unlike the bundled example), use
`y = "transcript_id"` to draw one model per transcript. Choose a region
where your annotation has transcript and exon records with
`transcript_id` values.

``` r

ez_gene(genes, region = "chr1:11869-14409", y = "transcript_id", label = "transcript_id")
```

## Reuse the import across R sessions

Save the data frame as an RDS file after importing:

``` r

saveRDS(genes, "genes.rds")
```

In a later session, load the data frame instead of parsing the GTF
again:

``` r

library(ezGenomeTracks)

genes <- readRDS("genes.rds")
ez_gene(genes, region = "chr1:1068000-1082000")
```

Rebuild the RDS file if you change the annotation release or import
options.
