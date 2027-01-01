testthat::test_that("linear Tailor survives native evaluation and fresh R without learning", {
  skip_if_no_integration("tailor", "probably", "tune", "yardstick")
  example <- new.env()
  sys.source(system.file("examples", "tailor-regression-holdout.R", package = "vennabers"), example)
  records <- lapply(example$cases, function(r) {
    r$expected <- numeric_replay_snapshot(r$fit, r$new, r$schema)
    r
  })
  testthat::expect_length(records, 2L)
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved), add = TRUE)
  saveRDS(records, saved)
  run_vennabers_process(c(
    "loadNamespace('workflows'); loadNamespace('tailor')",
    "block_calls(c(workflows = 'fit.workflow', recipes = 'prep.recipe', tailor = 'fit.tailor',",
    "  vennabers = '.venn_abers_regression', rsample = 'initial_split', rsample = 'vfold_cv'))",
    paste0("snapshot <- ", paste(deparse(numeric_replay_snapshot), collapse = "\n")),
    paste0("records <- readRDS(", deparse(saved), ")"),
    "for (r in records) stopifnot(identical(r$expected, snapshot(r$fit, r$new, r$schema)))"
  ))
})
