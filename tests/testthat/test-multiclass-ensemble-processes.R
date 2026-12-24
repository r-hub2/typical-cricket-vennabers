testthat::test_that("multiclass ensembles survive native evaluation and fresh R without learning", {
  skip_if_no_integration("tailor", "probably", "nnet", "tune", "yardstick")
  example <- new.env()
  sys.source(system.file("examples", "multiclass-ensemble.R", package = "vennabers"), example)
  snapshot <- function(fit, new, schema) lapply(c("log", "brier"), function(loss) {
    lapply(c(0L, 1L, 7L), function(n) {
      x <- new[seq_len(n), , drop = FALSE]
      native <- list(prob = predict(fit, x, type = "prob", loss = loss),
        class = predict(fit, x, type = "class", loss = loss), details = venn_abers_details(fit, x, loss = loss))
      list(native = native, decoded = lapply(native, venn_abers_decode, schema = schema))
    })
  })
  records <- lapply(example$cases, function(r) {
    details <- venn_abers_details(r$fit, r$new)
    decoded <- venn_abers_decode(details, r$schema)
    for (id in names(details$postprocessing)) {
      native <- details$postprocessing[[id]]$inner_folds
      restored <- decoded$postprocessing[[id]]$inner_folds
      testthat::expect_identical(names(native), names(restored))
      for (j in names(native)) {
        testthat::expect_identical(native[[j]]$inner_fold, restored[[j]]$inner_fold)
        testthat::expect_identical(native[[j]]$schema, r$schema)
        testthat::expect_identical(restored[[j]]$classes, r$schema$class_levels)
        testthat::expect_identical(native[[j]]$B, restored[[j]]$B)
        testthat::expect_identical(native[[j]]$P, restored[[j]]$P)
      }
    }
    r$expected <- snapshot(r$fit, r$new, r$schema)
    r
  })
  testthat::expect_length(records, 12L)
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved), add = TRUE)
  # Start with multinomial prediction before any binary pair loads Tailor.
  records <- records[order(vapply(records, function(r) length(r$schema$class_levels) == 2L, logical(1)))]
  saveRDS(records, saved)
  run_vennabers_process(c(
    "loadNamespace('workflows')",
    "guard <- function(...) stop('Unexpected learning')",
    "registerS3method('fit', 'workflow', guard, envir=asNamespace('generics'))",
    "registerS3method('fit', 'tailor', guard, envir=asNamespace('generics'))",
    "trace('prep.recipe', where=asNamespace('recipes'), tracer=quote(stop('Unexpected learning')), print=FALSE)",
    paste0("snapshot <- ", paste(deparse(snapshot), collapse = "\n")),
    paste0("records <- readRDS(", deparse(saved), ")"),
    "for (r in records) stopifnot(identical(r$expected, snapshot(r$fit, r$new, r$schema)))"
  ))
})
