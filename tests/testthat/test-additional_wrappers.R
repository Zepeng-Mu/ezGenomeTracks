# Tests for additional ez wrapper functions

test_that("ez_manhattan creates genome-wide Manhattan plots", {
  # Create test GWAS data with multiple chromosomes
  test_data <- data.frame(
    CHR = rep(1:3, each = 100),
    BP = rep(seq(1000, 10000, 1000), 30),
    P = sample(seq(1e-9, 1, length.out = 300)),
    SNP = paste0("rs", 1:300)
  )

  # Test basic Manhattan plot
  p1 <- ez_manhattan(test_data)
  expect_s3_class(p1, "ggplot")
  expect_true(length(p1$layers) > 0)

  # Test with custom parameters
  p2 <- ez_manhattan(
    test_data,
    chr = "CHR",
    bp = "BP",
    p = "P",
    colors = c("red", "blue"),
    size = 1
  )
  expect_s3_class(p2, "ggplot")
  expect_true(length(p2$layers) > 0)

  # Test with highlighting
  highlight_data <- test_data[test_data$P < 1e-5, ]
  p3 <- ez_manhattan(test_data, highlight_snps = highlight_data)
  expect_s3_class(p3, "ggplot")
  expect_true(length(p3$layers) > 0)

  # Test with threshold line
  p4 <- ez_manhattan(test_data, threshold_p = 5e-8)
  expect_s3_class(p4, "ggplot")
  expect_true(length(p4$layers) > 0)
})

test_that("ez_manhattan preserves integer positions across all 22 chromosomes", {
  test_data <- data.frame(
    CHR = rep(1:22, each = 2),
    BP = rep(c(100000000L, 200000000L), 22),
    pval_nominal = rep(c(0.1, 0.01), 22),
    variant_id = paste0("rs", 1:44)
  )
  highlight_data <- data.frame(
    CHR = 22L,
    BP = 200000000L,
    P = 0.01
  )
  expected_bp <- rep((0:21) * 200000000, each = 2) + test_data$BP

  expect_no_warning(
    plot <- ez_manhattan(
      test_data,
      chr = "CHR",
      bp = "BP",
      p = "pval_nominal",
      snp = "variant_id",
      highlight_snps = highlight_data
    )
  )
  expect_equal(plot$layers[[1]]$data$BP, expected_bp)
  expect_equal(plot$layers[[2]]$data$BP, 4400000000)
  expect_equal(test_data$BP, rep(c(100000000L, 200000000L), 22))

  expect_no_warning(built <- ggplot2::ggplot_build(plot))
  expect_equal(built$data[[1]]$x, expected_bp)
  expect_equal(nrow(built$data[[1]]), nrow(test_data))
  x_axis <- built$layout$panel_params[[1]]$x
  expect_equal(as.character(x_axis$get_labels()), as.character(1:22))
  expect_equal(x_axis$get_breaks(), (0:21) * 200000000 + 150000000)
  expect_no_warning(ggplot2::ggplotGrob(plot))
})

test_that("ez_manhattan errors on single-chromosome data", {
  # Single chromosome data should error
  single_chr_data <- data.frame(
    CHR = rep(1, 91),
    BP = seq(1000, 10000, 100),
    P = runif(91, 1e-6, 1)
  )

  expect_error(
    ez_manhattan(single_chr_data),
    "requires data from multiple chromosomes"
  )
})

test_that("ez_manhattan deprecated region/gene redirect to ez_locusZoom", {
  test_data <- data.frame(
    CHR = rep(3, 50),
    BP = seq(1000, 50000, length.out = 50),
    P = runif(50, 1e-6, 1),
    SNP = paste0("rs", 1:50)
  )

  # Using deprecated region parameter should warn and work
  expect_warning(
    p <- ez_manhattan(test_data, region = "chr3:1000-50000"),
    "deprecated"
  )
  expect_s3_class(p, "ggplot")
})

test_that("ez_feature creates feature tracks from data frames", {
  # Create test peak data
  test_data <- data.frame(
    seqnames = "chr1",
    start = c(1000, 2000, 3000),
    end = c(1500, 2500, 3500),
    score = c(0.5, 0.8, 0.3)
  )

  # Test basic feature plot
  p1 <- ez_feature(test_data, "chr1:1000-4000")
  expect_s3_class(p1, "ggplot")
  expect_true(length(p1$layers) > 0)

  # Test with score coloring
  p2 <- ez_feature(test_data, "chr1:1000-4000", use_score = TRUE)
  expect_s3_class(p2, "ggplot")
  expect_true(length(p2$layers) > 0)

  # Test with custom parameters
  p3 <- ez_feature(test_data, "chr1:1000-4000",
                   color = "red", fill = "blue", alpha = 0.8, height = 0.5)
  expect_s3_class(p3, "ggplot")
  expect_true(length(p3$layers) > 0)

  # Test error handling
  expect_error(ez_feature("not_a_dataframe", "chr1:1000-4000"))
})

test_that("ez_link creates interaction tracks from data frames", {
  # Create test interaction data
  test_data <- data.frame(
    seqnames1 = "chr1",
    start1 = c(1000, 2000, 3000),
    end1 = c(1100, 2100, 3100),
    seqnames2 = "chr1",
    start2 = c(5000, 6000, 7000),
    end2 = c(5100, 6100, 7100),
    score = c(0.5, 0.8, 0.3)
  )

  # Test basic link plot
  p1 <- ez_link(test_data, "chr1:1000-8000")
  expect_s3_class(p1, "ggplot")
  expect_true(length(p1$layers) > 0)

  # Test with score coloring
  p2 <- ez_link(test_data, "chr1:1000-8000", use_score = TRUE)
  expect_s3_class(p2, "ggplot")
  expect_true(length(p2$layers) > 0)

  # Test with custom parameters
  p3 <- ez_link(test_data, "chr1:1000-8000",
               curvature = 0.3, colors = "red", size = 1, alpha = 0.8)
  expect_s3_class(p3, "ggplot")
  expect_true(length(p3$layers) > 0)

  # Test error handling
  expect_error(ez_link("not_a_dataframe", "chr1:1000-8000"))
})

test_that("ez_hic creates Hi-C tracks from data frames", {
  # Create test Hi-C data
  test_data <- data.frame(
    pos1 = rep(seq(1000, 5000, 1000), 5),
    pos2 = rep(seq(1000, 5000, 1000), each = 5),
    count = runif(25, 0, 100)
  )

  # Test basic Hi-C plot
  p1 <- ez_hic(test_data, "chr1:1000-5000")
  expect_s3_class(p1, "ggplot")
  expect_true(length(p1$layers) > 0)

  # Test with custom parameters
  p2 <- ez_hic(test_data, "chr1:1000-5000",
               resolution = 5000, transform = "identity",
               palette = "bwr")
  expect_s3_class(p2, "ggplot")
  expect_true(length(p2$layers) > 0)

  # Test error handling
  expect_error(ez_hic("not_a_dataframe", "chr1:1000-5000"))
})

test_that("ez_coverage handles complex input scenarios", {
  # Test with grouping
  test_data <- data.frame(
    seqnames = "chr1",
    start = rep(seq(1000, 2000, 100), 2),
    end = rep(seq(1100, 2100, 100), 2),
    score = rnorm(22),
    sample = rep(c("Sample1", "Sample2"), each = 11)
  )

  # Test with grouping
  p1 <- ez_coverage(test_data, "chr1:1000-2000", group_var = "sample")
  expect_s3_class(p1, "ggplot")
  expect_true(length(p1$layers) > 0)

  # Test with multiple tracks (list input)
  track_list <- list(
    "Track1" = test_data[test_data$sample == "Sample1", ],
    "Track2" = test_data[test_data$sample == "Sample2", ]
  )

  p2 <- ez_coverage(track_list, "chr1:1000-2000")
  expect_s3_class(p2, "ggplot")
  expect_true(length(p2$layers) > 0)

  # Test with different visualization types
  p3 <- ez_coverage(test_data, "chr1:1000-2000", type = "line")
  expect_s3_class(p3, "ggplot")
  expect_true(length(p3$layers) > 0)

  p4 <- ez_coverage(test_data, "chr1:1000-2000", type = "heatmap")
  expect_s3_class(p4, "ggplot")
  expect_true(length(p4$layers) > 0)

  # Test with binning
  p5 <- ez_coverage(test_data, "chr1:1000-2000", bin_width = 50L)
  expect_s3_class(p5, "ggplot")
  expect_true(length(p5$layers) > 0)

  # Test with custom colors
  p6 <- ez_coverage(test_data, "chr1:1000-2000", group_var = "sample",
                  colors = c("red", "blue"))
  expect_s3_class(p6, "ggplot")
  expect_true(length(p6$layers) > 0)

  # Test error handling
  expect_error(ez_coverage(test_data, "chr1:1000-2000", alpha = 2)) # Invalid alpha
  expect_error(ez_coverage(test_data, "chr1:1000-2000", type = "invalid")) # Invalid type
})

test_that("ez_gene handles different input types", {
  # Test with data frame
  test_data <- data.frame(
    seqnames = "chr1",
    start = c(1000, 1200, 1400),
    end = c(1100, 1300, 1500),
    strand = c("+", "+", "-"),
    gene_id = c("gene1", "gene1", "gene2"),
    gene_name = c("Gene1", "Gene1", "Gene2"),
    type = c("gene", "exon", "gene")
  )

  p1 <- ez_gene(test_data, "chr1:1000-2000")
  expect_s3_class(p1, "ggplot")
  expect_true(length(p1$layers) > 0)

  # Test with custom parameters
  p2 <- ez_gene(test_data, "chr1:1000-2000",
                exon_height = 0.5, intron_width = 0.2,
                exon_color = "red", exon_fill = "blue")
  expect_s3_class(p2, "ggplot")
  expect_true(length(p2$layers) > 0)

  # Test error handling
  expect_error(ez_gene("not_a_dataframe", "chr1:1000-2000"))
})
