test_that("startup banner includes package information and can be suppressed", {
  attach <- getFromNamespace(".onAttach", "ezGenomeTracks")
  message <- capture.output(attach(NULL, "ezGenomeTracks"), type = "message")
  text <- paste(message, collapse = "\n")

  expect_match(text, paste0("ezGenomeTracks v", utils::packageVersion("ezGenomeTracks")), fixed = TRUE)
  expect_match(text, "https://github.com/Zepeng-Mu/ezGenomeTracks", fixed = TRUE)
  expect_match(text, "citation('ezGenomeTracks')", fixed = TRUE)
  expect_gt(length(message), 5)
  expect_length(
    capture.output(suppressPackageStartupMessages(attach(NULL, "ezGenomeTracks")), type = "message"),
    0
  )
})

test_that("startup banner uses color only when supported", {
  attach <- getFromNamespace(".onAttach", "ezGenomeTracks")
  withr::local_options(list(cli.num_colors = 1))
  plain <- capture.output(attach(NULL, "ezGenomeTracks"), type = "message")
  expect_false(any(grepl("\033", plain, fixed = TRUE)))
  expect_true(any(grepl(if (l10n_info()[["UTF-8"]]) "\u2593" else "#", plain, fixed = TRUE)))
  expect_true(any(grepl(if (l10n_info()[["UTF-8"]]) "\u2591" else ".", plain, fixed = TRUE)))

  withr::local_options(list(cli.num_colors = 16777216))
  colored <- capture.output(attach(NULL, "ezGenomeTracks"), type = "message")
  expect_true(any(grepl("\033[38;2;34;120;194m", colored, fixed = TRUE)))
})

test_that("startup banner respects NO_COLOR", {
  attach <- getFromNamespace(".onAttach", "ezGenomeTracks")
  withr::local_options(list(cli.num_colors = NULL, crayon.enabled = NULL))
  withr::local_envvar(c(NO_COLOR = "1", R_CLI_NUM_COLORS = NA))
  message <- capture.output(attach(NULL, "ezGenomeTracks"), type = "message")
  expect_false(any(grepl("\033", message, fixed = TRUE)))
})
