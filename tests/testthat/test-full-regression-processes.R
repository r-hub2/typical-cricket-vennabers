library(vennabers)
source(system.file("examples", "assertions.R", package = "vennabers"), local = TRUE)

testthat::test_that("full-regression-processes", {
  skip_if_no_integration()
  example <- new.env()
  sys.source(system.file("examples", "full-regression-workflow.R", package = "vennabers"), example)
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved), add = TRUE)
  workers <- packages_available("tune", "yardstick", "future")
  for (method in c("inductive", "cross")) for (outcome in c(".pred", ".row", "id")) {
    case <- example$examples[[method]]
    raw <- example$data; names(raw)[3L] <- outcome
    schema <- venn_abers_schema(raw, outcome)
    encoded <- venn_abers_encode(raw, schema)
    options <- workflows::extract_fit_engine(case$fit)$parameters$requested
    base <- workflows::update_recipe(case$base,
      recipes::recipe(reformulate(names(encoded)[1:2], schema$encoded_outcome), encoded[1:90, ]) |>
        recipes::step_normalize(recipes::all_numeric_predictors()))
    model <- calibrated_workflow(base, schema$encoded_outcome, schema = schema,
      method = method, prediction_model = "full", m = 2, seed = 42, splits = options$splits)
    fit <- generics::fit(model, encoded[1:90, ])
    new <- encoded[91:120, setdiff(names(encoded), schema$encoded_outcome)]
    native <- venn_abers_details(fit, new)
    decoded <- venn_abers_decode(native, schema)
    assert_conditions(identical(decoded$outcome, outcome), identical(decoded$prediction, native$prediction$.pred),
      identical(decoded$details, native$details), all(decoded$details$model_source == "Full1"),
      identical(attr(native, "vennabers_schema"), schema))
    if (method == "cross") stopifnot(identical(decoded$aggregate, native$aggregate))
    stopifnot(identical(native, venn_abers_details(fit, new[rev(names(new))])))
    rows <- native$prediction
    rows[[schema$encoded_outcome]] <- encoded[[schema$encoded_outcome]][91:120]
    rows$.row <- 91:120; rows$id <- "Assessment"; rows$.config <- "pre0_mod0_post0"
    decoded_rows <- venn_abers_decode(rows, schema)
    stopifnot(identical(decoded_rows$truth, raw[[outcome]][91:120]),
      identical(decoded_rows$identity$.row, 91:120), identical(decoded_rows$outcome, outcome))
    foreign <- venn_abers_schema(data.frame(x = 1:6, other = as.double(1:6)), "other")
    expect_error_text(venn_abers_decode(native, foreign), "Object is bound to a different schema.")
    bad <- new; attr(bad, "vennabers_schema") <- foreign
    wrong_columns <- "New data must contain the schema's encoded predictor columns and no others"
    for (rejected in list(list(bad, "Object is bound to a different schema."), list(new[-1L], wrong_columns),
                          list(setNames(new, c("unknown", names(new)[2L])), wrong_columns))) {
      expect_error_text(predict(fit, rejected[[1L]]), rejected[[2L]])
      expect_error_text(venn_abers_details(fit, rejected[[1L]]), rejected[[2L]])
    }
    # The shipped evaluation belongs to the example's own outcome name.
    replay <- workers && outcome == ".pred"
    saveRDS(list(fit = fit, new = new, schema = schema, snapshot = numeric_replay_snapshot,
      expected = numeric_replay_snapshot(fit, new, schema), replay = if (replay) list(model = case$model, outer = case$outer,
        evaluation = case$evaluation, schema = case$schema,
        new = case$assessment[setdiff(names(case$assessment), case$schema$encoded_outcome)])), saved)
    run_vennabers_process(c(
      paste0('s <- readRDS(', deparse(saved), ')'),
      "unblock <- block_calls(c(workflows = 'fit.workflow', recipes = 'prep.recipe', vennabers = '.venn_abers_regression',",
      "  rsample = 'initial_split', rsample = 'vfold_cv'))",
      'stopifnot(identical(s$expected, s$snapshot(s$fit, s$new, s$schema)),',
      '  identical(names(workflows::extract_fit_engine(s$fit)$models), "Full1"))',
      if (replay) c("unblock()", worker_replay("yardstick::metric_set(yardstick::rmse, yardstick::mae)",
        c("vennabers", "stats")))
    ))
  }

  skip_if_no_packages("tune", "yardstick", "future")
  testthat::expect_true(TRUE)
})
