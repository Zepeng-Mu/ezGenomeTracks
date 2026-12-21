test_that("ez_manhattan alternates colors for a custom chromosome column", {
  gwas <- data.frame(
    CHROM = factor(c("3", "1", "2")),
    GENPOS = c(300, 100, 200),
    ID = c("rs3", "rs1", "rs2"),
    LOG10P = c(8, 2, 4)
  )

  plot <- ez_manhattan(
    gwas, chr = "CHROM", bp = "GENPOS", p = "LOG10P", snp = "ID",
    logp = FALSE, colors = c("grey", "skyblue"), threshold_p = -log10(5e-8)
  )
  built <- ggplot2::ggplot_build(plot)

  expect_s3_class(plot$layers[[1]]$geom, "GeomPoint")
  expect_equal(built$data[[1]]$colour, c("grey", "skyblue", "grey"))
  expect_equal(built$data[[1]]$y, c(2, 4, 8))
  expect_equal(built$data[[2]]$yintercept, -log10(5e-8))
})

manhattan_test_raster <- function(plot) {
  gtable <- ggplot2::ggplotGrob(plot)
  panel <- gtable$grobs[[which(gtable$layout$name == "panel")]]
  rasters <- Filter(function(child) inherits(child, "rastergrob"), panel$children)
  expect_length(rasters, 1)
  rasters[[1]]$raster
}

test_that("scattermore rasterizes only the main SNP layer", {
  skip_if_not_installed("scattermore")

  gwas <- data.frame(
    CHR = c(1, 1, 2),
    BP = c(100, 200, 150),
    P = c(0.1, 0.01, 1e-8),
    SNP = c("rs1", "rs2", "rs3")
  )

  alpha <- c(0.25, 0.5, 0.75)
  plot <- ez_manhattan(
    gwas, scattermore = TRUE, pixels = c(320, 160),
    lead_snp = "rs3", threshold_p = 5e-8, alpha = alpha
  )
  built <- ggplot2::ggplot_build(plot)
  expect_equal(built$data[[1]]$colour, c("grey", "grey", "skyblue"))
  expect_equal(built$data[[1]]$x, c(100, 200, 350))
  expect_equal(built$data[[1]]$alpha, alpha)
  expect_s3_class(plot$layers[[2]]$geom, "GeomHline")
  expect_s3_class(plot$layers[[3]]$geom, "GeomPoint")
  expect_equal(built$data[[3]]$x, 350)
  expect_false(is.data.frame(plot$layers[[1]]$constructor$data))
  expect_false(is.numeric(plot$layers[[1]]$constructor$alpha))

  withr::local_pdf(NULL)
  expect_equal(dim(manhattan_test_raster(plot)), c(160, 320))
})

test_that("scattermore renders zero p-values at the top of the panel", {
  skip_if_not_installed("scattermore")
  withr::local_pdf(NULL)

  gwas <- data.frame(CHR = c(1, 1, 2), BP = c(100, 200, 150), P = c(0.1, 0.01, 0))
  raster <- manhattan_test_raster(ez_manhattan(
    gwas, scattermore = TRUE, pixels = c(64, 32), colors = c("red", "blue")
  ))
  visible <- raster != "#00000000"
  expect_equal(sum(visible), nrow(gwas))
  expect_equal(as.vector(raster[1, visible[1, ]]), "#0000FFFF")

  gwas$P <- 0
  raster <- manhattan_test_raster(ez_manhattan(
    gwas, scattermore = TRUE, pixels = c(64, 32)
  ))
  expect_equal(sum(raster[1, ] != "#00000000"), nrow(gwas))
})

test_that("scattermore preserves embedded alpha and honors explicit overrides", {
  skip_if_not_installed("scattermore")
  withr::local_pdf(NULL)

  gwas <- data.frame(CHR = c(1, 1, 2), BP = c(100, 200, 150), P = c(0.1, 0.01, 0.001))
  original_geom <- scattermore::geom_scattermore()$geom
  original_alpha <- original_geom$default_aes$alpha
  original_non_missing <- original_geom$non_missing_aes
  get_alpha <- function(...) {
    raster <- manhattan_test_raster(ez_manhattan(
      gwas, scattermore = TRUE, pixels = c(64, 32), colors = rep("#FF000080", 2), ...
    ))
    alpha <- grDevices::col2rgb(as.vector(raster), alpha = TRUE)["alpha", ]
    alpha[alpha > 0]
  }

  expect_equal(get_alpha(), rep(128L, nrow(gwas)))
  expect_equal(get_alpha(alpha = NA), rep(128L, nrow(gwas)))
  opacity <- get_alpha(alpha = 0.25)
  expect_length(opacity, nrow(gwas))
  expect_true(all(abs(opacity / 255 - 0.25) <= 1 / 255))
  expect_identical(original_geom$default_aes$alpha, original_alpha)
  expect_identical(original_geom$non_missing_aes, original_non_missing)
})

test_that("scattermore is used for each Manhattan track", {
  skip_if_not_installed("scattermore")

  first <- data.frame(CHR = 1:2, BP = c(100, 200), P = c(0.1, 0.01))
  second <- transform(first, P = rev(P))
  plot <- suppressMessages(ez_manhattan(
    list(first = first, second = second), scattermore = TRUE
  ))

  expect_length(plot$layers, 2)
  expect_s3_class(plot$layers[[1]]$geom, "GeomScattermore")
  expect_s3_class(plot$layers[[2]]$geom, "GeomScattermore")
})

test_that("the deprecated regional redirect forwards scattermore settings", {
  skip_if_not_installed("scattermore")
  withr::local_pdf(NULL)

  gwas <- data.frame(CHR = 1, BP = c(100, 200), P = c(0.1, 0.01))
  expect_warning(
    plot <- ez_manhattan(
      gwas, region = "chr1:1-300", scattermore = TRUE, pixels = c(80, 40),
      pointsize = 2, interpolate = TRUE
    ),
    "deprecated"
  )

  expect_equal(dim(manhattan_test_raster(plot)), c(40, 80))
  expect_equal(plot$layers[[1]]$geom_params$pointsize, 2)
  expect_true(plot$layers[[1]]$geom_params$interpolate)
})

test_that("scattermore requires a single TRUE or FALSE", {
  gwas <- data.frame(CHR = 1:2, BP = c(100, 200), P = c(0.1, 0.01))
  expect_error(ez_manhattan(gwas, scattermore = NA), "must be TRUE or FALSE")
})
