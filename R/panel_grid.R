# Calls `draw(columns)` in a nearly square grid of `panels`, filled row by
# row, with `diagrams` rows for each row of panels. A single panel uses the
# current layout and leaves its coordinates for later calls such as points();
# a larger grid restores the graphics state, also after errors.
.with_panel_grid <- function(panels, draw, diagrams = 1L) {
  rows <- ceiling(sqrt(panels))
  columns <- ceiling(panels / rows)
  if (panels * diagrams > 1L) {
    old <- .save_par()
    on.exit(.restore_par(old))
    graphics::par(mfrow = c(rows * diagrams, columns))
  }
  draw(columns)
}

# After par(cex = ) or par(pty = ), par() reports the old margins and plot
# region until the next plot. Setting `mex` to its own value updates them.
.save_par <- function() {
  graphics::par(mex = graphics::par("mex"))
  graphics::par(no.readonly = TRUE)
}

# Restores a state from .save_par(), which par(old) alone does not: setting
# `mfrow` resets `cex` and `mex`, and through them the margins. So these come
# first, with `mex` last to update the margins, and only what still differs
# follows: setting even an unchanged `plt` would keep it fixed under a later
# `cex`, `mex` or `oma`. `fin` and `pin` follow from `fig` and `plt`, and a
# negative `pin` cannot be set, nor the empty coordinates of a log axis before
# its first plot. The grid took a new page and used up a pending `new`, so
# the next plot starts a new page, from the first panel of a caller's grid.
.restore_par <- function(old) {
  graphics::par(old[c("mfrow", "cex", if (all(old$mfrow == 1L)) "fig", "mex")])
  now <- graphics::par(no.readonly = TRUE)
  changed <- names(old)[!mapply(identical, old, now[names(old)])]
  empty <- any(old$usr[c(1L, 3L)] == old$usr[c(2L, 4L)])
  skipped <- c("mfcol", "mfg", "fig", "fin", "pin", "new", if (empty) c("usr", "xaxp", "yaxp"))
  graphics::par(old[setdiff(changed, skipped)])
}
