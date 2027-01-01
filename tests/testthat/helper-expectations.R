# Expectations shared by the test files. Their names must differ from every
# testthat function, and no test file may define a helper again
# (test-helpers.R).

# Expects `expr` to stop with a message that contains `text` literally.
# testthat::expect_error() raises an error with another message again, which ends
# the block; here it is a failure that names both messages. Warnings pass
# through: a call known to warn needs its own suppressWarnings(). Returns the
# condition invisibly.
expect_error_text <- function(expr, text, info = NULL) {
  label <- rlang::as_label(substitute(expr))
  error <- tryCatch({ force(expr); NULL }, error = identity)
  found <- if (is.null(error)) "it did not stop" else paste0("it stopped with \"", conditionMessage(error), "\"")
  testthat::expect(!is.null(error) && grepl(text, conditionMessage(error), fixed = TRUE),
    paste0(label, " must stop with \"", text, "\", but ", found), info = info)
  invisible(error)
}

# Expects two numeric vectors or matrices of the same shape, all values finite,
# within the core tolerances of inst/PARITY.md: 1e-10 for classification; for
# regression, with `scale` (its `s`), 1e-10 * scale + 1e-10 * abs(expected).
expect_close <- function(actual, expected, scale = NULL, info = NULL) {
  problem <- if (!identical(dim(actual), dim(expected)) || length(actual) != length(expected)) {
    "the shapes differ"
  } else if (!all(is.finite(actual)) || !all(is.finite(expected))) {
    "a value is not finite"
  } else {
    difference <- abs(actual - expected)
    tolerance <- if (is.null(scale)) 1e-10 else 1e-10 * scale + 1e-10 * abs(expected)
    if (!all(difference <= tolerance)) {
      sprintf("%d of %d values differ by more than the tolerance, at most by %g",
        sum(difference > tolerance), length(difference), max(difference))
    }
  }
  testthat::expect(is.null(problem), paste0(rlang::as_label(substitute(actual)), " is not close to ",
    rlang::as_label(substitute(expected)), ": ", problem), info = info)
  invisible(actual)
}
