# Example splice junction data for sashimi plots

A small example dataset containing splice junctions for RNA-seq sashimi
plot visualization. Each row represents a splice junction with donor and
acceptor sites and the number of supporting reads.

## Usage

``` r
example_junctions
```

## Format

A data frame with 8 rows and 4 variables:

- seqnames:

  Chromosome name

- start:

  Splice donor site position (5' end of intron)

- end:

  Splice acceptor site position (3' end of intron)

- score:

  Number of reads supporting the junction

## Source

Simulated data
