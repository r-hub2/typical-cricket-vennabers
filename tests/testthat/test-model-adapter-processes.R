testthat::test_that("adapter fits restore in fresh processes and replay on outer workers", {
  skip_if_no_integration("nnet", "tune", "yardstick")
  # The example's factories bind helpers and settings locally, as a user script would.
  example <- new.env(parent = globalenv())
  sys.source(system.file("examples", "model-adapter.R", package = "vennabers"), example)
  testthat::expect_named(example$examples, c("binary", "multiclass", "regression", "search"))
  snapshot <- function(fit, new, schema = NULL) lapply(c(0L, 1L, 7L), function(n) {
    batch <- new[seq_len(n), , drop = FALSE]
    regression <- workflows::extract_fit_engine(fit)$parameters$requested$mode == "regression"
    list(prediction = predict(fit, batch), probability = if (!regression) predict(fit, batch, type = "prob"),
         details = venn_abers_details(fit, batch))
  })
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved), add = TRUE)
  for (case in names(example$examples)) {
    e <- example$examples[[case]]
    # Fresh process with only vennabers attached: no learning, every output identical.
    saveRDS(list(fit = e$fit, new = e$new, expected = snapshot(e$fit, e$new), snapshot = snapshot), saved)
    run_vennabers_process(c(paste0("s <- readRDS(", deparse(saved), ")"),
      "block_calls(c(workflows = 'fit.workflow', recipes = 'prep.recipe', vennabers = 'venn_abers', vennabers = '.venn_abers_regression',",
      "  rsample = 'initial_split', rsample = 'vfold_cv', tune = 'tune_grid'))",
      "stopifnot(identical(s$snapshot(s$fit, s$new), s$expected))"), info = case)
    if (!packages_available("future")) next
    # Two multisession workers refit the calibrated adapter workflow per outer fold.
    outer <- withr::with_seed(93, rsample::vfold_cv(e$data, v = 2))
    metrics <- if (case == "regression") "yardstick::metric_set(yardstick::rmse)" else "yardstick::metric_set(yardstick::mn_log_loss)"
    saveRDS(list(snapshot = snapshot, replay = list(model = e$model, outer = outer, new = e$new, schema = NULL)), saved)
    run_guarded_replay(saved, metrics, c("vennabers", "recipes", "nnet"), info = case,
      blocked = c(workflows = "fit.workflow", recipes = "prep.recipe", tailor = "fit.tailor", stats = "isoreg",
        vennabers = "venn_abers", vennabers = ".venn_abers_regression", rsample = "initial_split", rsample = "vfold_cv",
        tune = "tune_grid", tune = "tune_bayes"))
  }
  skip_if_no_packages("future")
})
