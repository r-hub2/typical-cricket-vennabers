library(vennabers)
source(system.file("examples", "assertions.R", package = "vennabers"), local = TRUE)

testthat::test_that("full-multiclass-processes", {
  skip_if_no_integration("nnet")
  example <- new.env()
  sys.source(system.file("examples", "full-multiclass-workflow.R", package = "vennabers"), example)
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved), add = TRUE)
  workers <- packages_available("tune", "yardstick", "future")
  for (case in example$examples) {
    schema <- case$schema
    fit <- case$fit
    new <- case$assessment[setdiff(names(case$assessment), schema$encoded_outcome)]
    native <- venn_abers_details(fit, new)
    decoded <- venn_abers_decode(native, schema)
    assert_conditions(identical(colnames(decoded$probability), schema$class_levels),
      all(decoded$details$model_training == "shared"), all(decoded$details$prediction_model == "full"),
      all(decoded$details$model_source == "Full1"),
      identical(decoded$details$fold, native$details$fold),
      all(decoded$details$event_class %in% schema$class_levels),
      identical(attr(native, "vennabers_schema"), schema))
    if (schema$classification == "ovo") stopifnot(all(decoded$details$event_class == decoded$details$class_2)) else
      stopifnot(all(decoded$details$event_class == decoded$details$class))
    foreign <- venn_abers_schema(data.frame(x = 1:6, truth = factor(rep(c("a", "b", "c"), 2))), "truth",
      classification = schema$classification)
    expect_error_text(venn_abers_decode(native, foreign), "Object is bound to a different schema.")
    stopifnot(identical(native, venn_abers_details(fit, new[rev(names(new))])))
    wrong_levels <- case$assessment
    wrong_levels[[schema$encoded_outcome]] <- factor(wrong_levels[[schema$encoded_outcome]], levels = rev(unname(schema$classes)))
    wrong_schema <- new
    attr(wrong_schema, "vennabers_schema") <- foreign
    wrong_columns <- "New data must contain the schema's encoded predictor columns and no others"
    for (rejected in list(
      list(wrong_levels, "Encoded outcome must be a factor with class order and ordered status matching the schema"),
      list(wrong_schema, "Object is bound to a different schema."),
      list(new[-1L], wrong_columns), list(setNames(new, c("unknown", names(new)[2L])), wrong_columns))) {
      expect_error_text(predict(fit, rejected[[1L]], type = "prob"), rejected[[2L]])
      expect_error_text(venn_abers_details(fit, rejected[[1L]]), rejected[[2L]])
    }
    expect_error_text(calibrated_workflow(case$base, schema$encoded_outcome, schema = schema,
      classification = if (schema$classification == "ovo") "ovr" else "ovo", prediction_model = "full"),
      "Outcome, classification and event_level must agree with `schema`.")
    saveRDS(list(fit = fit, schema = schema, new = new, snapshot = class_replay_snapshot,
      expected = class_replay_snapshot(fit, new, schema), replay = if (workers) list(model = case$model,
        outer = case$outer, evaluation = case$evaluation, schema = schema, new = new)), saved)
    run_vennabers_process(c(
      paste0('s <- readRDS(', deparse(saved), ')'),
      "unblock <- block_calls(c(workflows = 'fit.workflow', recipes = 'prep.recipe', vennabers = 'venn_abers',",
      "  rsample = 'initial_split', rsample = 'vfold_cv'))",
      'stopifnot(identical(s$expected, s$snapshot(s$fit, s$new, s$schema)),',
      '  identical(names(workflows::extract_fit_engine(s$fit)$models), "Full1"))',
      if (workers) c("unblock()", worker_replay("yardstick::metric_set(yardstick::brier_class, yardstick::mn_log_loss)",
        c("vennabers", "stats", "nnet")))
    ))
  }

  skip_if_no_packages("tune", "yardstick", "future")
  testthat::expect_true(TRUE)
})
