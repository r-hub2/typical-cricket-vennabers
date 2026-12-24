testthat::test_that("binary-pav-oracle", {
library(vennabers)

# Independent oracle for the binary IVAP kernel, written from the definition and
# without package internals. For a test score, add it to the calibration set
# once labelled 0 and once labelled 1, fit weighted PAV with tied scores pooled
# into one block, and read the fitted value at the test score: labelled 0 gives
# `lower`, labelled 1 gives `upper`. With 0/1 labels every block sum and weight
# is an integer below 2^53, so the pooling comparisons are exact and the only
# rounding is the final division.
pav_at <- function(score, label, new, new_label) {
  score <- c(score, new)
  label <- c(label, new_label)
  keys <- sort(unique(score))
  block <- match(score, keys)
  sums <- vapply(seq_along(keys), function(i) sum(label[block == i]), 0)
  weights <- vapply(seq_along(keys), function(i) sum(block == i), 0)
  # Stack PAV: merge while the previous block's mean exceeds the current one's.
  stack_sum <- stack_weight <- numeric(0)
  stack_last <- integer(0)
  for (i in seq_along(keys)) {
    s <- sums[i]
    w <- weights[i]
    while (length(stack_sum) &&
           stack_sum[length(stack_sum)] * w > s * stack_weight[length(stack_sum)]) {
      top <- length(stack_sum)
      s <- s + stack_sum[top]
      w <- w + stack_weight[top]
      stack_sum <- stack_sum[-top]
      stack_weight <- stack_weight[-top]
      stack_last <- stack_last[-top]
    }
    stack_sum <- c(stack_sum, s)
    stack_weight <- c(stack_weight, w)
    stack_last <- c(stack_last, i)
  }
  at <- which(stack_last >= match(new, keys))[1L]
  stack_sum[at] / stack_weight[at]
}
oracle <- function(score, label, newdata) {
  cbind(lower = vapply(newdata, function(new) pav_at(score, label, new, 0), 0),
        upper = vapply(newdata, function(new) pav_at(score, label, new, 1), 0))
}

# Neighbouring doubles of a positive normal x, by exact powers of two.
exponent <- function(x) {
  e <- floor(log2(x))
  e - (2^e > x) + (2^(e + 1) <= x)
}
next_up <- function(x) if (x == 0) 2^-1074 else x + 2^(exponent(x) - 52)
next_down <- function(x) {
  e <- exponent(x)
  x - 2^(e - 52 - (x == 2^e))
}
test_scores <- function(score) {
  knots <- sort(unique(score))
  beside <- c(vapply(knots, next_up, 0), vapply(knots[knots > 0], next_down, 0))
  outside <- c(0, 1, knots[1L] / 2, (knots[length(knots)] + 1) / 2)
  candidates <- c(knots, beside, outside, stats::runif(3))
  unique(candidates[candidates >= 0 & candidates <= 1])
}

grid <- c(0, .1, .2, .25, 1 / 3, .5, .7, .9, 1)
set.seed(20261223)
cases <- 0L
worst <- 0
for (replicate in 1:400) {
  n <- if (replicate <= 300) sample(1:5, 1) else sample(6:12, 1)
  shape <- replicate %% 4
  score <- switch(shape + 1,
    sample(grid, n, replace = TRUE),                  # ties from a small grid
    rep(sample(grid, 1), n),                          # constant scores
    sample(grid, n, replace = TRUE),
    stats::runif(n))                                  # distinct scores
  label <- switch(replicate %% 5 + 1,
    rep(0, n), rep(1, n),                             # single-class sets
    stats::rbinom(n, 1, .5), stats::rbinom(n, 1, .5), stats::rbinom(n, 1, .5))
  newdata <- test_scores(score)
  actual <- as.matrix(predict(venn_abers(label, score), newdata)[c("lower", "upper")])
  wanted <- oracle(score, label, newdata)
  error <- max(abs(actual - wanted))
  if (!(error <= 1e-12)) {
    stop(sprintf("PAV oracle mismatch %.3g: score = c(%s), label = c(%s)", error,
                 paste(sprintf("%a", score), collapse = ", "), paste(label, collapse = ", ")))
  }
  worst <- max(worst, error)
  cases <- cases + 1L
}
stopifnot(cases == 400L, worst <= 1e-12)

# An exact Log or Brier point of 1/2 goes to the event class (#141). The lower
# bound is 1 minus a reversed upper scan, so 1 - lower + upper is exactly
# 2 * upper. The reference's Log point is 0x1.fffffffffffffp-2 here (class 0).
tie <- venn_abers(c(0, 1), c(.2, .2))
tie_prediction <- predict(tie, .2)
stopifnot(max(abs(as.matrix(tie_prediction[c("lower", "upper")]) - oracle(c(.2, .2), c(0, 1), .2))) <= 1e-12)
stopifnot(
  identical(tie_prediction$probability, .5),
  identical(predict(tie, .2, type = "class"), TRUE)
)
stopifnot(
  identical(predict(tie, .2, loss = "brier")$probability, .5),
  identical(predict(tie, .2, loss = "brier", type = "class"), TRUE)
)

# IVAR at an exact zero-weight case (#146): the same oracle on the moderated
# truths puts the bounds at a and b, both merger weights vanish, and the point
# is the exact midpoint. Truth (0, 0, 2, 2) with m = 1 gives a = 0, b = 2; the
# lower truths are clipped to [a, 2nd largest] and the upper truths to
# [2nd smallest, b], here both unchanged.
ivar_truth <- c(0, 0, 2, 2)
ivar_score <- c(.1, .2, .3, .4)
ivar <- venn_abers_regression(ivar_truth, ivar_score)
ivar_prediction <- predict(ivar, .25)
stopifnot(
  identical(pav_at(ivar_score, ivar_truth, .25, 0), 0),
  identical(pav_at(ivar_score, ivar_truth, .25, 2), 2),
  identical(ivar_prediction, data.frame(prediction = 1, lower = 0, upper = 2))
)

testthat::expect_true(TRUE)
})
