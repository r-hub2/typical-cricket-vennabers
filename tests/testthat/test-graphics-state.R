# Every plot function leaves the graphics state of the caller: a grid of
# panels restores all of par(), a single panel changes only the coordinates
# that later calls such as points() need.
truth <- c(0, 1, 0, 1, 1, 0, 1, 1)
probability <- c(.1, .2, .3, .4, .4, .6, .7, .9)
fold <- rep(c("a", "b"), 4)
classes <- factor(c("x", "y", "z", "x", "y", "z", "x", "y"))
class_matrix <- cbind(x = c(.6, .2, .1, .5, .3, .2, .4, .1), y = c(.3, .5, .2, .2, .4, .3, .3, .7),
                      z = c(.1, .3, .7, .3, .3, .5, .3, .2))
values <- c(3, -1, 2.5, 10, 0, 4, 6, 1)
predictions <- c(2, 0, 2.5, 7, -4, 3, 5, 2)
both <- c("map", "width")

grids <- list(
  "multiclass calibration_plot()" = function(...) calibration_plot(classes, class_matrix, ...),
  "multiclass corp_plot()" = function(...) corp_plot(classes, class_matrix, band = "none", ...),
  "plot() of a binary fit" = function(...) plot(venn_abers(truth, probability), both, ...),
  "plot() of a Cross fit" = function(...) plot(cross_venn_abers(truth, probability, fold), both, ...),
  "plot() of a multiclass fit" = function(...) plot(venn_abers(classes, class_matrix), ...),
  "plot() of a regression fit" = function(...) plot(venn_abers_regression(values, predictions), both, ...),
  "plot() of a Cross regression fit" = function(...) {
    plot(cross_venn_abers_regression(values, predictions, fold), both, ...)
  },
  "regression_plot()" = function(...) regression_plot(values, predictions, c("observed", "residual"), ...)
)
singles <- list(
  "calibration_plot()" = function(...) calibration_plot(truth, probability, ...),
  "corp_plot()" = function(...) corp_plot(truth, probability, band = "none", ...),
  "corp_decomposition_plot()" = function(...) corp_decomposition_plot(truth, probability, ...),
  "multiclass corp_decomposition_plot()" = function(...) corp_decomposition_plot(classes, class_matrix, ...),
  "plot() of one diagram" = function(...) plot(venn_abers(truth, probability), ...),
  "plot() of one regression diagram" = function(...) plot(venn_abers_regression(values, predictions), ...),
  "regression_plot() of one diagram" = function(...) regression_plot(values, predictions, ...)
)
callers <- list(
  fresh = function() NULL,
  options = function() graphics::par(mar = c(3, 3, 1, 1), oma = c(1, 1, 1, 1), cex = .7, mex = 1.2, las = 1),
  "log axes" = function() graphics::plot(1:9, log = "xy"),
  figure = function() {
    graphics::par(fig = c(0, .5, 0, 1))
    graphics::plot(1:3)
  },
  layout = function() {
    graphics::par(mfrow = c(2, 2), cex = .9)
    graphics::plot(1:9)
  }
)

# par() before and after `draw`.
state <- function(caller, draw) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  caller()
  before <- graphics::par(no.readonly = TRUE)
  draw()
  after <- graphics::par(no.readonly = TRUE)
  list(before = before, after = after)
}
expect_kept <- function(state, except, label) {
  kept <- setdiff(names(state$before), except)
  testthat::expect_equal(state$after[kept], state$before[kept], label = label)
}

testthat::test_that("a grid of panels restores the whole graphics state, also after an error", {
  for (plot in names(grids)) for (caller in names(callers)) {
    # A grid takes a new page, so a caller's own grid starts over after it.
    position <- if (caller == "layout") c("mfg", "fig")
    label <- paste0("par() after ", plot, " from ", caller)
    expect_kept(state(callers[[caller]], grids[[plot]]), position, label)
    failing <- function() testthat::expect_error(grids[[plot]](ylim = "bad"), "'ylim'", fixed = TRUE)
    expect_kept(state(callers[[caller]], failing), position, paste(label, "with an error"))
  }
})

testthat::test_that("a single panel changes only the plot coordinates", {
  coordinates <- c("usr", "xaxp", "yaxp", "xlog", "ylog")
  for (plot in names(singles)) for (caller in names(callers)) {
    position <- if (caller == "layout") c("mfg", "fig")
    label <- paste0("par() after ", plot, " from ", caller)
    expect_kept(state(callers[[caller]], singles[[plot]]), c(coordinates, position), label)
    failing <- function() testthat::expect_error(singles[[plot]](ylim = "bad"), "'ylim'", fixed = TRUE)
    expect_kept(state(callers[[caller]], failing), c(coordinates, position), paste(label, "with an error"))
  }
})

# par() reports some settings only from the next plot on, so what counts for
# them is that plot: it looks as if the grid had never been drawn.
testthat::test_that("the next plot after a grid looks as it would without the grid", {
  pending <- list(
    cex = function() graphics::par(cex = .7),
    "mar, then cex" = function() graphics::par(mar = c(3, 3, 1, 1), cex = .7),
    "mai, then cex" = function() graphics::par(mai = rep(.5, 4), cex = .7),
    "oma, then cex" = function() graphics::par(oma = c(1, 2, 1, 2), cex = .6),
    pty = function() graphics::par(pty = "s"),
    plt = function() graphics::par(plt = c(.2, .8, .2, .8)),
    xlog = function() graphics::par(xlog = TRUE),
    "cex after a plot" = function() {
      graphics::plot(1)
      graphics::par(cex = .7)
    }
  )
  later <- list(nothing = function() NULL, cex = function() graphics::par(cex = 1.3),
                oma = function() graphics::par(oma = rep(2, 4)))
  callers <- c(callers[c("fresh", "options", "log axes", "figure")], pending)
  for (caller in names(callers)) for (change in names(later)) {
    following <- function() {
      later[[change]]()
      graphics::plot(1:3)
    }
    untouched <- state(callers[[caller]], following)$after
    for (plot in names(grids)) {
      label <- paste0("the plot after ", plot, " from ", caller, ", then ", change)
      testthat::expect_no_warning(after_grid <- state(callers[[caller]], function() {
        grids[[plot]]()
        following()
      })$after)
      testthat::expect_equal(after_grid, untouched, label = label)
    }
  }
})

testthat::test_that("the next plot after a grid starts a new page", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  graphics::par(mfrow = c(1, 2))
  graphics::plot(1)
  regression_plot(values, predictions, c("observed", "residual"))
  graphics::plot(1)
  testthat::expect_identical(graphics::par("mfg"), c(1L, 1L, 1L, 2L))
  # A pending overlay is used up by the grid, as by any plot.
  graphics::par(mfrow = c(1, 1))
  graphics::plot(1)
  graphics::par(new = TRUE)
  regression_plot(values, predictions, c("observed", "residual"))
  testthat::expect_false(graphics::par("new"))
})

# The margins do not fit, so par("pin") is negative and cannot be set.
testthat::test_that("a device too small for a grid reports only the drawing error", {
  grDevices::pdf(NULL, width = 1, height = 1)
  on.exit(grDevices::dev.off())
  for (plot in names(grids)) testthat::expect_error(grids[[plot]](), "figure margins too large", fixed = TRUE)
})
