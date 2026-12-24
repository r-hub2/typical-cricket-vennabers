testthat::test_that("linear Tailor survives native evaluation and fresh R without learning", {
  skip_if_no_integration("tailor", "probably", "tune", "yardstick")
  example <- new.env()
  sys.source(system.file("examples", "tailor-regression-holdout.R", package = "vennabers"), example)
  snapshot <- function(fit, new, schema) lapply(c(0L, 1L, 7L), function(n) {
    x <- new[seq_len(n), , drop = FALSE]
    native <- list(prediction = predict(fit, x), details = venn_abers_details(fit, x))
    list(native = native, decoded = lapply(native, venn_abers_decode, schema = schema))
  })
  records <- lapply(example$cases, function(r) {
    r$expected <- snapshot(r$fit, r$new, r$schema)
    r
  })
  testthat::expect_length(records, 2L)
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved), add = TRUE)
  saveRDS(records, saved)
  run_vennabers_process(c(
    "loadNamespace('workflows'); loadNamespace('tailor')",
    "guard <- function(...) stop('Unexpected learning')",
    "registerS3method('fit', 'workflow', guard, envir=asNamespace('generics'))",
    "registerS3method('fit', 'tailor', guard, envir=asNamespace('generics'))",
    "trace('prep.recipe', where=asNamespace('recipes'), tracer=quote(stop('Unexpected learning')), print=FALSE)",
    paste0("snapshot <- ", paste(deparse(snapshot), collapse = "\n")),
    paste0("records <- readRDS(", deparse(saved), ")"),
    "for (r in records) stopifnot(identical(r$expected, snapshot(r$fit, r$new, r$schema)))"
  ))
})
