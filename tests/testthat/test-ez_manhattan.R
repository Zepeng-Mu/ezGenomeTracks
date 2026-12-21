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

  expect_equal(built$data[[1]]$colour, c("grey", "skyblue", "grey"))
  expect_equal(built$data[[1]]$y, c(2, 4, 8))
  expect_equal(built$data[[2]]$yintercept, -log10(5e-8))
})
