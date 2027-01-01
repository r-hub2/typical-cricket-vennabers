testthat::test_that("multiclass ensembles survive native evaluation and fresh R without learning", {
  skip_if_no_integration("tailor", "probably", "nnet", "tune", "yardstick")
  example <- new.env()
  sys.source(system.file("examples", "multiclass-ensemble.R", package = "vennabers"), example)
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
    r$expected <- class_replay_snapshot(r$fit, r$new, r$schema)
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
    "block_calls(c(workflows = 'fit.workflow', recipes = 'prep.recipe', tailor = 'fit.tailor',",
    "  vennabers = 'venn_abers', rsample = 'initial_split', rsample = 'vfold_cv'))",
    paste0("snapshot <- ", paste(deparse(class_replay_snapshot), collapse = "\n")),
    paste0("records <- readRDS(", deparse(saved), ")"),
    "for (r in records) stopifnot(identical(r$expected, snapshot(r$fit, r$new, r$schema)))"
  ))
})
