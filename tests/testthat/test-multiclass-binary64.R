testthat::test_that("multiclass-binary64", {
library(vennabers)
source(system.file("examples", "assertions.R", package = "vennabers"), local = TRUE)

# Multiclass pair scores, one-vs-rest normalization and one-vs-one coupling add
# binary64 values from left to right, as the reference's NumPy row sums do for
# up to seven columns. rowSums() adds in 80-bit long double on x86_64, so its
# last bit can differ, and a pair score one ulp off can cross a calibration knot.
pair_probability <- vennabers:::.pair_probability
pair <- function(x, y) matrix(c(x, y), 1, dimnames = list(NULL, c("a", "b")))

# Pair mass 1/2 + (2^-54 + 2^-65). Binary64 rounds the sum up to 1/2 + 2^-53;
# long double keeps 1/2 + 2^-54, which then rounds to binary64 as a tie to 1/2.
small <- 0x1p-54 + 0x1p-65
total <- 0x1.0000000000001p-1
assert_conditions(identical(0.5 + small, total), identical(small + 0.5, total),
                  identical(pair_probability(pair(0.5, small), c("a", "b")), small / total),
                  identical(pair_probability(pair(small, 0.5), c("a", "b")), 0.5 / total),
                  !identical(small / total, small / 0.5), !identical(0.5 / total, 1))
# A zero pair mass keeps the event probability 1/2 (PARITY: D).
stopifnot(identical(pair_probability(pair(0, 0), c("a", "b")), 0.5))

# The final matrices equal a binary64 left-to-right recomputation from the
# binary details bit for bit.
left_to_right <- function(x) {
  total <- 0
  for (j in seq_len(ncol(x))) total <- total + x[, j]
  total
}
couple <- function(points, pairs, classes) {
  value <- matrix(2 - length(classes), nrow(points), length(classes), dimnames = list(NULL, classes))
  for (i in seq_along(pairs)) {
    value[, pairs[[i]][1L]] <- value[, pairs[[i]][1L]] + 1 / (1 - points[, i])
    value[, pairs[[i]][2L]] <- value[, pairs[[i]][2L]] + 1 / points[, i]
  }
  value <- 1 / value
  value / left_to_right(value)
}

set.seed(124)
for (k in 3:6) {
  classes <- letters[seq_len(k)]
  truth <- factor(rep(classes, length.out = 60), levels = classes)
  # Magnitudes far apart make binary64 and long double sums differ often.
  p <- matrix(runif(60 * k) * 10^-sample(0:9, 60 * k, TRUE), ncol = k)
  p <- p / left_to_right(p)
  colnames(p) <- classes
  x <- p[sample(60, 25), , drop = FALSE]
  for (method in c("ovo", "ovr")) {
    details <- predict(venn_abers(truth, p, method = method), x, type = "details")
    if (method == "ovr") {
      points <- matrix(details$classes$probability, nrow(x))
      expected <- points / left_to_right(points)
    } else {
      points <- matrix(details$pairs$probability, nrow(x))
      expected <- couple(points, utils::combn(classes, 2L, simplify = FALSE), classes)
    }
    stopifnot(identical(unname(details$prediction), unname(expected)))
  }
}

  testthat::expect_true(TRUE)
})
