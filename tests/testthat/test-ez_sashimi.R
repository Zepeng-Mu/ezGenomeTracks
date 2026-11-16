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

test_that("automatic heights compress lengths and use the viewport safeguard", {
  coverage <- data.frame(score = 100)
  junctions <- data.frame(
    start1 = 1, start2 = 1 + c(100, 500, 2000, 8000)
  )
  expect_equal(
    .resolve_sashimi_arc_heights(coverage, junctions, "chr1:1-8001", "auto"),
    c(10, 12.5, 25, 50)
  )
  expect_equal(
    .resolve_sashimi_arc_heights(
      coverage, data.frame(start1 = 1, start2 = 501), "chr1:1-8001", "auto"
    ),
    25
  )

  heights <- .resolve_sashimi_arc_heights(
    coverage, junctions, "chr1:1-8001", 0.05
  )
  expect_equal(heights, c(5, 25, 100, 400))
  expect_equal(
    .resolve_sashimi_arc_heights(
      coverage, transform(junctions, start1 = start1 * 10, start2 = start2 * 10),
      "chr1:10-80010", "auto"
    ),
    c(10, 12.5, 25, 50)
  )
})

test_that("automatic clusters respect nested overlaps and disjoint groups", {
  junctions <- data.frame(
    start1 = c(100, 200, 800, 2000),
    start2 = c(900, 300, 1600, 2300)
  )
  expected <- 50 * sqrt(c(800, 100, 800, 300) / c(1500, 1500, 1500, 600))
  expect_equal(
    .resolve_sashimi_arc_heights(
      data.frame(score = 100), junctions, "chr1:1-2401", "auto"
    ),
    expected
  )
  shuffled <- junctions[c(4, 2, 1, 3, 1), ]
  expect_equal(
    .resolve_sashimi_arc_heights(
      data.frame(score = 100), shuffled, "chr1:1-2401", "auto"
    ),
    expected[c(4, 2, 1, 3, 1)]
  )
})

test_that("automatic curves, labels and limits share pooled heights", {
  withr::local_options(lifecycle_verbosity = "quiet")
  coverage <- data.frame(seqnames = "chr1", start = 1, end = 2001, score = 100)
  junctions <- data.frame(seqnames = "chr1", start = 100, end = 900, score = 1)
  extra <- transform(junctions, start = 800, end = 1700, score = 2)
  p <- ez_sashimi(
    list(A = coverage, B = transform(coverage, score = 10)),
    list(A = junctions, B = rbind(junctions, extra)),
    region = "chr1:1-2001", junction_direction = "up",
    colors = c("purple", "orange")
  )
  built <- ggplot2::ggplot_build(p)
  is_link <- vapply(p$layers, function(layer) inherits(layer$geom, "GeomLink"), logical(1))
  links <- do.call(rbind, built$data[is_link])
  expected <- 50 * sqrt(800 / 1600)
  expect_equal(links$arc_height[links$x == 100], rep(expected, 2))
  expect_equal(links$arc_height[links$x == 800], 37.5)

  labels <- built$data[[length(built$data)]]
  expect_equal(
    labels$y[labels$x == 500],
    c(100, 10) + 0.75 * expected
  )
  upper <- 100 + 0.75 * expected
  expect_equal(p$coordinates$limits$y, c(-0.05 * upper, 1.05 * upper))
  expect_s3_class(ggplot2::ggplotGrob(p), "gtable")

  numeric_plot <- ez_sashimi(
    coverage, junctions, region = "chr1:1-2001", height_factor = 0.05
  )
  expect_equal(ggplot2::ggplot_build(numeric_plot)$data[[2]]$arc_height, 40)
})

test_that("automatic heights handle absent coverage and zero-length junctions", {
  coverage <- data.frame(seqnames = "chr1", start = 1, end = 1001, score = 0)
  junctions <- data.frame(seqnames = "chr1", start = 100, end = 900, score = 1)
  p <- ez_sashimi(
    coverage, junctions, region = "chr1:1-1001", show_labels = FALSE
  )
  built <- ggplot2::ggplot_build(p)
  expect_equal(built$data[[2]]$arc_height, 0.5)
  expect_true(all(is.finite(built$layout$panel_params[[1]]$y.range)))
  expect_equal(
    .resolve_sashimi_arc_heights(
      coverage[0, ], data.frame(start1 = 100, start2 = 900),
      "chr1:1-1001", "auto"
    ),
    0.5
  )
  expect_equal(
    .resolve_sashimi_arc_heights(
      coverage, data.frame(start1 = 100, start2 = 100), "chr1:1-1001", "auto"
    ),
    0
  )

  for (invalid in list("AUTO", NA_real_, Inf, -1, c(0.1, 0.2))) {
    expect_error(
      ez_sashimi(
        coverage, junctions, region = "chr1:1-1001", height_factor = invalid
      ),
      "height_factor"
    )
  }
})

test_that("explicit link heights override factors while preserving default links", {
  data <- data.frame(
    start1 = c(100, 300), end1 = c(100, 300),
    start2 = c(500, 1000), end2 = c(500, 1000), height = c(3, 6),
    arc_height = c(999, 999)
  )
  base <- ggplot2::ggplot(data, ggplot2::aes(
    start1 = start1, end1 = end1, start2 = start2, end2 = end2
  ))
  numeric <- base + geom_link(height_factor = 0.1, direction = "down")
  expect_equal(ggplot2::ggplot_build(numeric)$data[[1]]$arc_height, c(-40, -70))
  explicit <- base + geom_link(
    ggplot2::aes(arc_height = height), height_factor = 0.1, direction = "down"
  )
  expect_equal(ggplot2::ggplot_build(explicit)$data[[1]]$arc_height, c(-3, -6))
  invalid <- base + geom_link(ggplot2::aes(arc_height = -height))
  expect_error(ggplot2::ggplot_build(invalid), "arc_height must be non-negative")
})
