library(vennabers)
source(system.file("examples", "assertions.R", package = "vennabers"), local = TRUE)

for (example_name in c("pairwise-inductive.R", "pairwise-cross.R")) testthat::test_that(paste("pairwise-processes", example_name), {
  skip_if_no_integration()
  example <- new.env()
  sys.source(system.file("examples", example_name, package = "vennabers"), example)
  objects <- as.list(example)
  engine <- function(x) tryCatch(workflows::extract_fit_engine(x), error = function(...) NULL)
  fits <- function(mode) Filter(function(x) {
    state <- engine(x)
    inherits(x, "workflow") && !is.null(state) &&
      identical(state$parameters$requested$model_training, "pairwise") &&
      identical(state$parameters$requested$prediction_model, mode)
  }, objects)
  for (mode in c("matched", "full")) {
    fit <- fits(mode)[[1L]]
    state <- engine(fit)
    schema <- state$schema
    assessment <- Filter(function(x) is.data.frame(x) && schema$encoded_outcome %in% names(x), objects)[[1L]]
    new <- assessment[setdiff(names(assessment), schema$encoded_outcome)]
    native <- venn_abers_details(fit, new)
    decoded <- venn_abers_decode(native, schema)
    assert_conditions(identical(colnames(decoded$probability), schema$class_levels),
      all(decoded$details$model_training == "pairwise"), all(decoded$details$prediction_model == mode),
      identical(decoded$details$model_source, native$details$model_source),
      identical(decoded$details$pair_id, native$details$pair_id),
      identical(decoded$details$fold, native$details$fold),
      all(decoded$details$event_class == decoded$details$class_2),
      all(decoded$details$event_class %in% schema$class_levels),
      identical(attr(native, "vennabers_schema"), schema))
    state <- workflows::extract_fit_engine(fit)
    stopifnot(identical(state$schema, schema))
    for (component in state$pair_models) for (model in component$models) {
      mold <- workflows::extract_mold(model)
      stopifnot(nlevels(mold$outcomes[[1L]]) == 2L,
        identical(levels(mold$outcomes[[1L]]), component$class_levels))
    }
    wrong <- new
    attr(wrong, "vennabers_schema") <- venn_abers_schema(iris, "Species", classification = "ovo")
    expect_error_text(predict(fit, wrong, type = "prob"), "Object is bound to a different schema.")
    expect_error_text(venn_abers_details(fit, wrong), "Object is bound to a different schema.")
    expect_error_text(venn_abers_decode(native, attr(wrong, "vennabers_schema")), "Object is bound to a different schema.")
    saved <- tempfile(fileext = ".rds")
    on.exit(unlink(saved), add = TRUE)
    workers <- !is.null(objects$outer) && packages_available("tune", "yardstick", "future")
    saveRDS(list(fit = fit, schema = schema, new = new, snapshot = class_replay_snapshot,
      expected = class_replay_snapshot(fit, new, schema), replay = if (workers) list(
        model = objects[[if (mode == "full") "full_model" else "model"]], outer = objects$outer,
        evaluation = if (mode == "matched") objects$result, schema = schema, new = new)), saved)
    run_vennabers_process(c(
      paste0('s <- readRDS(', deparse(saved), ')'),
      "unblock <- block_calls(c(workflows = 'fit.workflow', recipes = 'prep.recipe', vennabers = 'venn_abers',",
      "  rsample = 'initial_split', rsample = 'vfold_cv'))",
      'stopifnot(identical(s$expected, s$snapshot(s$fit, s$new, s$schema)))',
      if (workers) c("unblock()", worker_replay("yardstick::metric_set(yardstick::brier_class, yardstick::mn_log_loss)",
        c("vennabers", "stats")))
    ))
  }

  skip_if_no_packages("tune", "yardstick", "future")
  testthat::expect_true(TRUE)
})
