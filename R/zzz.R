# Package startup functions

#' @importFrom utils packageVersion
.onAttach <- function(libname, pkgname) {
  version <- utils::packageVersion(pkgname)

  banner <- c(
    "##### #####  ###  ##### #   #  ###  #   # ##### ##### ####   ###   ###  #   #  ####",
    "#..... ..#..# ... #.....##  #.# ..# ## ##.#..... .#...#...# # ..# # ... #. # .# ....",
    "####... #...#. ##.####..#.# #.#. .#.#.# #.####... #...####..#####.#. ...### . .###...",
    "#....  # . .#.. #.#.... #..##.#.. #.#...#.#....   #.. #..#. #...#.#..   #..# .  ..#",
    "#####.#####  ### .#####.#.. #..### .#.. #.#####.  #.. #...#.#...#..###  #...# ####..",
    " ..... .....  ... ...... ..  .. ... ...  .......   ..  ..  . ..  .. ...  ..  . .... .",
    "  ..... .....  ...  ..... .   .  ...  .   . .....   .   .   . .   .  ...  .   . ...."
  )

  if (l10n_info()[["UTF-8"]]) {
    banner <- gsub("#", "\u2593", banner, fixed = TRUE)
    banner <- gsub(".", "\u2591", banner, fixed = TRUE)
  }
  colors <- cli::num_ansi_colors("message")
  if (colors >= 256) {
    banner <- cli::make_ansi_style("#2278c2", colors = colors)(banner)
  }

  msg <- c(
    banner,
    "",
    paste0("ezGenomeTracks v", version),
    "Easy and flexible genomic track visualization",
    "GitHub: https://github.com/Zepeng-Mu/ezGenomeTracks",
    "Citation: citation('ezGenomeTracks')"
  )

  packageStartupMessage(paste(msg, collapse = "\n"))
}

#' @importFrom utils packageVersion
.onLoad <- function(libname, pkgname) {
  # Any package initialization code can go here
  # This function runs before .onAttach
  invisible()
}

# Register global variables used in non-standard evaluation to appease R CMD check
# Includes variables used in aes() mappings across all package functions and geoms
utils::globalVariables(c(
  ".data", "y", "strand", "start", "end",
  "type", "label_x", "label_y", "start1", "start2", "score", "score_transformed",
  "y_start", "y_end", "arc_direction", "arc_span", "arc_peak", "label_vjust",
  "resolution", "log_transform", "low", "high", "pos1", "pos2", "count", "track",
  "strand_color", "xstart", "xend"
))
