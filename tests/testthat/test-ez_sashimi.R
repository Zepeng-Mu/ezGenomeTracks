test_that("sashimi limits fit up and down arcs independently across tracks", {
  withr::local_options(lifecycle_verbosity = "quiet")
  coverage <- data.frame(
    seqnames = "chr1", start = 1:1000, end = 2:1001, score = 10
  )
  junctions <- data.frame(
    seqnames = "chr1", start = c(100, 110, 600),
    end = c(400, 900, 950), score = c(1, 10, 2)
  )

  for (height_factor in c(0.05, 0.2)) {
    p <- ez_sashimi(
      list(A = coverage, B = transform(coverage, score = 5)),
      list(A = junctions, B = junctions),
      region = "chr1:1-1000", height_factor = height_factor,
      colors = c("purple", "orange")
    )
    bounds <- c(-0.75 * 790 * height_factor, 10 + 0.75 * 350 * height_factor)
    padding <- diff(bounds) * 0.05
    expected <- bounds + c(-padding, padding)
    panels <- ggplot2::ggplot_build(p)$layout$panel_params

    expect_equal(p$coordinates$limits$y, expected)
    for (panel in panels) {
      expect_equal(panel$y.range, expected)
    }
  }
})

test_that("sashimi bounds include unequal-endpoint Bezier extrema", {
  withr::local_options(lifecycle_verbosity = "quiet")
  coverage <- data.frame(
    seqnames = "chr1", start = c(1, 201), end = c(200, 1000),
    score = c(10, 30)
  )
  junctions <- data.frame(
    seqnames = "chr1", start = 100, end = 900, score = 1
  )
  p <- ez_sashimi(
    coverage, junctions, region = "chr1:1-1000",
    junction_direction = "up", height_factor = 0.05
  )

  # Independently sample the cubic with control points 10, 50, 70, 30.
  t <- seq(0, 1, length.out = 100001)
  y <- (1 - t)^3 * 10 + 3 * (1 - t)^2 * t * 50 +
    3 * (1 - t) * t^2 * 70 + t^3 * 30
  upper <- max(y)
  expected <- c(-0.05 * upper, 1.05 * upper)
  expect_equal(p$coordinates$limits$y, expected, tolerance = 1e-7)
  expect_gt(upper, 30)

  expect_s3_class(ggplot2::ggplotGrob(p), "gtable")
})

test_that("sashimi extrema handle decreasing endpoints and downward curves", {
  for (endpoints in list(c(10, 30), c(30, 10), c(20, 20), c(20, 20 + 1e-12))) {
    for (h in c(-40, 0, 40)) {
      t <- seq(0, 1, length.out = 100001)
      y <- (1 - t)^3 * endpoints[1] +
        3 * (1 - t)^2 * t * (endpoints[1] + h) +
        3 * (1 - t) * t^2 * (endpoints[2] + h) +
        t^3 * endpoints[2]
      expect_equal(
        .sashimi_arc_range(endpoints[1], endpoints[2], h),
        range(y), tolerance = 1e-7
      )
    }
  }
})

test_that("coverage-only and zero-height sashimi plots have finite tight bounds", {
  coverage <- data.frame(
    seqnames = "chr1", start = 1, end = 1000, score = 10
  )
  junctions <- data.frame(
    seqnames = "chr1", start = 100, end = 900, score = 1
  )
  for (j in list(junctions[0, ], junctions)) {
    p <- ez_sashimi(
      coverage, j, region = "chr1:1-1000", height_factor = 0,
      show_labels = FALSE
    )
    expect_equal(p$coordinates$limits$y, c(-0.5, 10.5))
  }

  p <- ez_sashimi(
    transform(coverage, score = 0), junctions[0, ], region = "chr1:1-1000"
  )
  expect_true(all(is.finite(ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y.range)))
  expect_gt(diff(p$coordinates$limits$y), 0)
})
