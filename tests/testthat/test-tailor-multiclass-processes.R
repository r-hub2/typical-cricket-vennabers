testthat::test_that("multiclass Tailor survives native evaluation and fresh R without learning", {
  skip_if_no_integration("tailor", "probably", "nnet", "tune", "yardstick")
  example <- new.env()
  sys.source(system.file("examples", "tailor-multiclass-holdout.R", package = "vennabers"), example)
  records <- lapply(example$cases, function(r) {
    r$expected <- class_replay_snapshot(r$fit, r$new, r$schema)
    r
  })
  testthat::expect_length(records, 12L)
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved), add = TRUE)
  saveRDS(records, saved)
  run_vennabers_process(c(
    "loadNamespace('workflows'); loadNamespace('tailor')",
    "block_calls(c(workflows = 'fit.workflow', recipes = 'prep.recipe', tailor = 'fit.tailor',",
    "  vennabers = 'venn_abers', rsample = 'initial_split', rsample = 'vfold_cv'))",
    paste0("snapshot <- ", paste(deparse(class_replay_snapshot), collapse = "\n")),
    paste0("records <- readRDS(", deparse(saved), ")"),
    "for (r in records) stopifnot(identical(r$expected, snapshot(r$fit, r$new, r$schema)))"
  ))
})
