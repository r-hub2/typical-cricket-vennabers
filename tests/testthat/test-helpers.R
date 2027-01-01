# Names of the functions a file defines at any level.
defined_functions <- function(file) {
  tokens <- utils::getParseData(parse(file, keep.source = TRUE))
  tokens <- tokens[tokens$terminal & tokens$token != "COMMENT", ]
  following <- function(k) c(tokens$token[-seq_len(k)], rep("", k))
  unique(tokens$text[tokens$token == "SYMBOL" & following(1L) %in% c("LEFT_ASSIGN", "EQ_ASSIGN") &
    following(2L) %in% c("FUNCTION", "'\\\\'")])
}
# Names a helper file assigns at its top level.
helper_names <- function(file) {
  unlist(lapply(as.list(parse(file)), function(e) {
    if (is.call(e) && identical(e[[1L]], quote(`<-`)) && is.name(e[[2L]])) as.character(e[[2L]])
  }))
}
sources_helper <- function(file) {
  if (!any(grepl("helper-", readLines(file), fixed = TRUE))) return(FALSE)
  data <- utils::getParseData(parse(file, keep.source = TRUE), includeText = TRUE)
  any(grepl("^(sys[.])?source\\(.*helper-", data$text[data$token == "expr"]))
}
# Functions a test file must not define: the shared helpers, their former local
# names, and anything that hides a testthat function.
redefined_functions <- function(file, helpers) {
  intersect(defined_functions(file), c(helpers, "error", "close", getNamespaceExports("testthat")))
}

testthat::test_that("shared helpers live in helper files only", {
  helper_files <- list.files(testthat::test_path(), "^helper-.*[.]R$", full.names = TRUE)
  test_files <- list.files(testthat::test_path(), "^test-.*[.]R$", full.names = TRUE)
  helpers <- unlist(lapply(helper_files, helper_names))
  testthat::expect_true(all(c("expect_error_text", "expect_close", "run_vennabers_process") %in% helpers))
  testthat::expect_identical(helpers[duplicated(helpers)], character())
  testthat::expect_identical(intersect(helpers, getNamespaceExports("testthat")), character())
  redefined <- unlist(lapply(stats::setNames(test_files, basename(test_files)), redefined_functions, helpers = helpers))
  testthat::expect_identical(paste(names(redefined), redefined), character())
  files <- c(helper_files, test_files)
  testthat::expect_identical(basename(files[vapply(files, sources_helper, NA)]), character())
})

testthat::test_that("the check of the helper files recognises each violation", {
  file <- tempfile(fileext = ".R")
  on.exit(unlink(file), add = TRUE)
  writeLines(c("test_that('x', {", "  expect_error <- function(expr, text) NULL", "  close <- function(x, y) NULL",
    "  error <- tryCatch(stop('x'), error = identity)", "  shared <- \\(x) x", "})"), file)
  testthat::expect_identical(redefined_functions(file, "shared"), c("expect_error", "close", "shared"))
  testthat::expect_false(sources_helper(file))
  writeLines("source(\"helper-helpers.R\", local = TRUE)", file)
  testthat::expect_true(sources_helper(file))
})

testthat::test_that("expect_error_text() requires an error with the literal text", {
  testthat::expect_success(expect_error_text(stop("`m` must be [1]"), "must be [1]"))
  testthat::expect_failure(expect_error_text(stop("`m` must be 1"), "must be [1]"), "stopped with \"`m` must be 1\"", fixed = TRUE)
  testthat::expect_failure(expect_error_text(NULL, "must be"), "did not stop")
  testthat::expect_identical(conditionMessage(expect_error_text(stop("whole message"), "whole")), "whole message")
  testthat::expect_warning(expect_error_text({ warning("not hidden"); stop("a") }, "a"), "not hidden")
})

testthat::test_that("expect_close() applies the core tolerances and rejects shapes and missing values", {
  testthat::expect_success(expect_close(c(0, 1), c(5e-11, 1)))
  testthat::expect_failure(expect_close(c(0, 1), c(2e-10, 1)), "1 of 2 values")
  # Without a scale the tolerance has no relative part.
  testthat::expect_failure(expect_close(1e6, 1e6 + 1e-6))
  testthat::expect_success(expect_close(1e6, 1e6 + 1e-6, scale = 1))
  testthat::expect_success(expect_close(0, 5e-8, scale = 1e3))
  testthat::expect_failure(expect_close(0, 2e-10, scale = 1))
  testthat::expect_failure(expect_close(matrix(0, 1, 2), c(0, 0)), "shapes")
  testthat::expect_failure(expect_close(0, c(0, 0)), "shapes")
  testthat::expect_failure(expect_close(c(0, NA), c(0, 0)), "finite")
  testthat::expect_failure(expect_close(Inf, Inf, scale = 1), "finite")
  testthat::expect_success(expect_close(numeric(), numeric()))
})
