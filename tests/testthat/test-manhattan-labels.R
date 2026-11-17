test_that("geom_manhattan labels selected SNPs at transformed point coordinates", {
  skip_if_not_installed("ggrepel")

  test_data <- data.frame(
    CHR = rep(1:3, each = 2),
    BP = rep(c(1000, 2000), 3),
    P = c(0.1, 0.01, 0.2, 0.02, 0.3, 0.03),
    SNP = paste0("rs", 1:6),
    display_name = paste0("variant ", 1:6)
  )

  plot <- ggplot2::ggplot(test_data) +
    geom_manhattan(
      data = test_data,
      chr = "CHR",
      bp = "BP",
      p = "P",
      snp = "SNP",
      label = "display_name",
      label_snps = c("rs3", "rs6")
    )

  label_layer <- plot$layers[[length(plot$layers)]]
  expect_s3_class(label_layer$geom, "GeomTextRepel")
  expect_equal(label_layer$data$SNP, c("rs3", "rs6"))
  expect_equal(label_layer$data$BP, c(3000, 6000))
  expect_equal(label_layer$data$.label_text, c("variant 3", "variant 6"))
})

test_that("ez_manhattan forwards selected SNP labels", {
  skip_if_not_installed("ggrepel")

  test_data <- data.frame(
    CHR = rep(1:2, each = 2),
    BP = rep(c(1000, 2000), 2),
    P = c(0.1, 0.01, 0.2, 0.02),
    SNP = paste0("rs", 1:4),
    display_name = paste0("variant ", 1:4)
  )

  plot <- ez_manhattan(
    test_data,
    label = "display_name",
    label_snps = "rs2"
  )

  label_layer <- plot$layers[[length(plot$layers)]]
  expect_s3_class(label_layer$geom, "GeomTextRepel")
  expect_equal(label_layer$data$SNP, "rs2")
  expect_equal(label_layer$data$.label_text, "variant 2")
  built <- ggplot2::ggplot_build(plot)
  built_label <- built$data[[length(built$data)]]
  expect_equal(built_label$x, 2000)
  expect_equal(built_label$y, 2)
  built_point <- built$data[[1]]
  matching_point <- built_point[built_point$x == built_label$x, ]
  expect_equal(built_label$colour, matching_point$colour)
})

test_that("labels follow the effective fixed point color", {
  skip_if_not_installed("ggrepel")

  test_data <- data.frame(
    CHR = c(1, 2),
    BP = c(1000, 2000),
    P = c(0.1, 0.01),
    SNP = c("rs1", "rs2"),
    display_name = c("variant 1", "variant 2")
  )

  plot <- ggplot2::ggplot(test_data) +
    geom_manhattan(
      data = test_data,
      mapping = ggplot2::aes(colour = display_name),
      chr = "CHR",
      bp = "BP",
      p = "P",
      snp = "SNP",
      label = "display_name",
      label_snps = "rs1"
    )
  built <- ggplot2::ggplot_build(plot)
  built_point <- built$data[[1]]
  built_label <- built$data[[length(built$data)]]

  expect_equal(unique(built_point$colour), "grey50")
  expect_equal(built_label$colour, "grey50")
})

test_that("SNP labels require both a label column and selected SNP IDs", {
  test_data <- data.frame(
    CHR = c(1, 2),
    BP = c(1000, 2000),
    P = c(0.1, 0.01),
    SNP = c("rs1", "rs2"),
    display_name = c("variant 1", "variant 2")
  )

  expect_error(
    geom_manhattan(data = test_data, label = "display_name"),
    "Both 'label' and 'label_snps'"
  )
})
