test_that("ez_gene draws and labels transcript models from a GTF", {
  gtf <- withr::local_tempfile(fileext = ".gtf")
  writeLines(paste(
    "chr1", "test",
    c("gene", "transcript", rep("exon", 5)),
    c(80, 90, 110, 150, 125, 245, 180),
    c(340, 330, 125, 170, 140, 275, 200),
    ".", "+", ".",
    paste0(
      'gene_id "g1"; gene_name "G1";',
      c("", ' transcript_id "tx2";', rep(' transcript_id "tx1";', 2),
        rep(' transcript_id "tx2";', 2), "")
    ),
    sep = "\t"
  ), gtf)

  plot <- ez_gene(
    gtf, "chr1:100-300", y = "transcript_id",
    label = "transcript_id", label_style = "simple", max_labels = 1
  )
  built <- ggplot2::ggplot_build(plot)
  expect_equal(built$layout$panel_scales_y[[1]]$get_limits(), c("tx1", "tx2"))

  layer <- built$data[[1]]
  bodies <- layer[layer$type == "transcript", ]
  expect_equal(bodies$start, c(110, 100))
  expect_equal(bodies$end, c(170, 300))
  expect_equal(as.numeric(layer$y[layer$type == "exon"]), c(1, 1, 2, 2))
  expect_equal(as.character(built$data[[2]]$label), "tx2")
  expect_equal(as.numeric(built$data[[2]]$y), 2.3)

  grob <- ggplot2::ggplot_gtable(built)
  panel <- grob$grobs[[match("panel", grob$layout$name)]]
  lines <- grid::getGrob(panel, "^GRID[.]segments", grep = TRUE)
  expect_length(lines$y0, 2L)
  expect_length(unique(as.numeric(lines$y0)), 2L)
})

test_that("ez_gene still accepts prepared transcript bodies", {
  annotation <- data.frame(
    seqnames = "chr1", strand = "+", gene_id = "g1",
    transcript_id = "tx1", type = c("gene", "exon"), start = c(80, 150),
    end = c(330, 170)
  )
  plot <- ez_gene(annotation, "chr1:100-300", y = "transcript_id", label = NULL)
  body <- plot$data[plot$data$type == "transcript", ]
  expect_equal(body$start, 100)
  expect_equal(body$end, 300)

  annotation$transcript_id <- NULL
  expect_error(
    ez_gene(annotation, "chr1:100-300", y = "transcript_id"),
    "requires a transcript_id column"
  )
})
