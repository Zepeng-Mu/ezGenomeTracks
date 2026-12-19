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

test_that("prepared transcript bodies render without visible exons", {
  annotation <- data.frame(
    seqnames = c(rep("chr1", 4), "chr2"), strand = "+", gene_id = "g1",
    transcript_id = c("tx1", "tx1", "tx1", "other", "other"),
    type = c("gene", "exon", "exon", "gene", "exon"),
    start = c(50, 50, 250, 50, 130), end = c(300, 80, 300, 300, 160)
  )
  plot <- ez_gene(annotation, "chr1:100-200", y = "transcript_id", label = NULL)
  built <- ggplot2::ggplot_build(plot)
  expect_equal(built$layout$panel_scales_y[[1]]$get_limits(), "tx1")

  layer <- built$data[[1]]
  expect_equal(layer$type, "transcript")
  expect_equal(layer$start, 100)
  expect_equal(layer$end, 200)

  grob <- ggplot2::ggplot_gtable(built)
  panel <- grob$grobs[[match("panel", grob$layout$name)]]
  lines <- grid::getGrob(panel, "^GRID[.]segments", grep = TRUE)
  expect_length(lines$x0, 1L)
})

test_that("transcript tracks exclude gene rows without a matching exon", {
  annotation <- data.frame(
    seqnames = "chr1", strand = "+", gene_id = "g1",
    transcript_id = c("ghost", "tx1", "tx1", "tx1", "tx2"),
    type = c("gene", "gene", "transcript", "exon", "exon"),
    start = c(90, 95, 110, 120, 180), end = c(290, 270, 160, 140, 190)
  )
  plot <- ez_gene(annotation, "chr1:100-300", y = "transcript_id", label = NULL)
  bodies <- plot$data[plot$data$type == "transcript", ]
  bodies <- bodies[order(bodies$transcript_id), ]

  expect_equal(as.character(bodies$transcript_id), c("tx1", "tx2"))
  expect_equal(bodies$start, c(110, 180))
  expect_equal(bodies$end, c(160, 190))
})

test_that("packed gene models share lanes only when their spans do not overlap", {
  annotation <- data.frame(
    seqnames = "chr1",
    gene_id = c("C", "A", "B", "D", "C", "A", "B", "D"),
    gene_name = c("C", "A", "B", "D", "C", "A", "B", "D"),
    strand = c("-", "+", "+", "-", "-", "+", "+", "-"),
    type = rep(c("gene", "exon"), each = 4),
    start = c(171, 90, 120, 170, 175, 95, 150, 195),
    end = c(185, 140, 170, 205, 180, 110, 162, 200)
  )
  plot <- ez_gene(
    annotation, "chr1:100-200", y = "pack", label_style = "simple"
  )
  layers <- ggplot2::ggplot_build(plot)$data
  # A and B overlap on the same strand; B and D share coordinate 170.
  expect_equal(as.numeric(layers[[1]]$y), rep(c(2, 1, 2, 1), 2))
  expect_equal(layers[[1]]$start[c(2, 6)], c(100, 100))
  expect_equal(layers[[1]]$end[4], 200)
  expect_equal(as.character(layers[[2]]$label), c("C", "A", "B", "D"))
  expect_equal(as.numeric(layers[[2]]$y), c(2.3, 1.3, 2.3, 1.3))
  expect_equal(layers[[2]]$colour, c("orange2", "green4", "green4", "orange2"))
})

test_that("packing includes the span between exons of genes without a body row", {
  annotation <- data.frame(
    seqnames = "chr1", strand = "+",
    model = c("outer", "inner", "outer", NA),
    type = c("exon", "gene", "exon", "transcript"),
    start = c(80, 140, 175, 90), end = c(120, 160, 240, 230)
  )
  plot <- ez_gene(
    annotation, "chr1:100-200", gene_id = "model", y = "pack",
    label = "model", label_style = "simple", max_labels = 1
  )
  layers <- ggplot2::ggplot_build(plot)$data
  expect_equal(as.numeric(layers[[1]]$y), c(1, 1, 2, 1))
  expect_equal(layers[[1]]$start[1], 100)
  expect_equal(layers[[1]]$end[1], 200)
  expect_equal(as.character(layers[[2]]$label), "outer")

  annotation$model[1] <- NA
  expect_error(
    ez_gene(annotation, "chr1:100-200", gene_id = "model", y = "pack"),
    "requires a non-missing gene ID in 'model'"
  )
})

test_that("packed genes without a visible body span transcripts and exons", {
  annotation <- data.frame(
    seqnames = "chr1", strand = "+",
    gene_id = c("outer", "outer", "inner", "inner", "right", NA),
    type = c("transcript", "exon", "gene", "transcript", "gene", "CDS"),
    start = c(80, 155, 120, 110, 175, 70),
    end = c(150, 185, 130, 250, 190, 260)
  )
  plot <- ez_gene(annotation, "chr1:100-200", y = "pack", label = NULL)
  layer <- ggplot2::ggplot_build(plot)$data[[1]]
  expect_setequal(layer$type, c("gene", "exon"))
  bodies <- layer[layer$type == "gene", ]
  bodies <- bodies[order(bodies$end), ]

  expect_equal(bodies$start, c(120, 100, 175))
  expect_equal(bodies$end, c(130, 185, 190))
  expect_false(bodies$y[1] == bodies$y[2])
  expect_equal(bodies$y[1], bodies$y[3])
})

test_that("transcript-only packed models keep their visible envelope", {
  annotation <- data.frame(
    seqnames = "chr1", strand = "-", gene_id = "g1",
    type = c("transcript", "transcript", "exon", "gene"),
    start = c(110, 150, 200, 220), end = c(130, 185, 210, 240)
  )
  plot <- ez_gene(annotation, "chr1:100-195", y = "pack", label = NULL)
  layer <- ggplot2::ggplot_build(plot)$data[[1]]

  expect_equal(layer$type, "gene")
  expect_equal(layer$start, 110)
  expect_equal(layer$end, 185)
})

test_that("packing preserves user columns that collide with the lane name", {
  annotation <- data.frame(
    seqnames = "chr1", strand = "+", type = "exon",
    .gene_lane = c("left", "right"), .gene_lane.1 = c("Left gene", "Right gene"),
    start = c(110, 160), end = c(130, 180)
  )
  plot <- ez_gene(
    annotation, "chr1:100-200", y = "pack", gene_id = ".gene_lane",
    label = ".gene_lane.1", label_style = "simple"
  )
  layers <- ggplot2::ggplot_build(plot)$data
  bodies <- layers[[1]][layers[[1]]$type == "gene", ]

  expect_equal(bodies$start, c(110, 160))
  expect_equal(bodies$end, c(130, 180))
  expect_equal(as.numeric(bodies$y), c(1, 1))
  expect_equal(as.character(layers[[2]]$label), c("Left gene", "Right gene"))
})
