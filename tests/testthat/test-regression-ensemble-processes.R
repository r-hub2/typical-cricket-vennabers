testthat::test_that("numeric ensembles survive native evaluation and fresh R without learning", {
  skip_if_no_integration("tailor", "probably", "tune", "yardstick")
  example <- new.env()
  sys.source(system.file("examples", "regression-ensemble.R", package = "vennabers"), example)
  testthat::expect_length(example$cases, 4L)
  records <- lapply(example$cases, function(r) {
    native <- venn_abers_details(r$fit, r$new)
    decoded <- venn_abers_decode(native, r$schema)
    for (id in names(native$postprocessing)) for (j in names(native$postprocessing[[id]]$inner_folds)) {
      left <- native$postprocessing[[id]]$inner_folds[[j]]
      right <- decoded$postprocessing[[id]]$inner_folds[[j]]
      testthat::expect_identical(left$inner_fold, right$inner_fold)
      testthat::expect_identical(left$schema, r$schema)
      testthat::expect_identical(left$B, right$B)
      testthat::expect_identical(left$P, right$P)
      testthat::expect_identical(left$input, "numeric")
      testthat::expect_identical(left$format_version, 1L)
    }
    r$expected <- numeric_replay_snapshot(r$fit, r$new, r$schema)
    r
  })
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved), add = TRUE)
  saveRDS(records, saved)
  run_vennabers_process(c(
    "loadNamespace('workflows')",
    "block_calls(c(workflows = 'fit.workflow', recipes = 'prep.recipe', tailor = 'fit.tailor', stats = 'isoreg',",
    "  vennabers = '.venn_abers_regression', rsample = 'initial_split', rsample = 'vfold_cv'))",
    paste0("snapshot <- ", paste(deparse(numeric_replay_snapshot), collapse = "\n")),
    paste0("records <- readRDS(", deparse(saved), ")"),
    "for (r in records) stopifnot(identical(r$expected, snapshot(r$fit, r$new, r$schema)))"
  ))
})
