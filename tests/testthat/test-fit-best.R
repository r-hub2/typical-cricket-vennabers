# tune finalizes every workflow before fit_best() fits it, also one without
# parameters. A calibrated workflow offers none, because its own searches run
# inside fit(). So it must come back unchanged and fit as it is.

# With a seed, fit() on the same rows is the same fit. glm warns about the
# non-integer successes of weighted rows.
expect_best_is_fit <- function(spec, data, new, info) {
  testthat::expect_identical(tune::finalize_workflow(spec, list()), spec, info = info)
  resampled <- withr::with_seed(3, suppressWarnings(tune::fit_resamples(spec, rsample::vfold_cv(data, v = 2),
    control = tune::control_resamples(save_workflow = TRUE))))
  best <- suppressWarnings(tune::fit_best(resampled))
  fit <- suppressWarnings(generics::fit(spec, data))
  testthat::expect_identical(venn_abers_details(best, new), venn_abers_details(fit, new), info = info)
  type <- if (workflows::extract_spec_parsnip(spec)$mode == "regression") "numeric" else "prob"
  testthat::expect_identical(stats::predict(best, new, type = type), stats::predict(fit, new, type = type), info = info)
  invisible(best)
}

testthat::test_that("fit_best() fits a calibrated workflow as fit() does", {
  skip_if_no_integration("tune")
  data <- weighted_data()[c("x", "z", "truth")]
  number <- transform(data, truth = x + cos(z))
  for (method in c("inductive", "cross")) {
    expect_best_is_fit(calibrated_workflow(unweighted_base(), "truth", method = method, seed = 1),
      data, data[1:7, 1:2], info = method)
    expect_best_is_fit(calibrated_workflow(unweighted_base(parsnip::linear_reg()), "truth", method = method, seed = 1),
      number, number[1:7, 1:2], info = paste(method, "regression"))
  }
})

testthat::test_that("update() changes nothing in a calibrated workflow and says where to do it", {
  skip_if_no_integration("tune")
  spec <- workflows::extract_spec_parsnip(calibrated_workflow(unweighted_base(), "truth", seed = 1))
  testthat::expect_identical(stats::update(spec), spec)
  # An option of the constructor, the base workflow, and an argument without a name.
  for (change in list(list(calibration_prop = .4), list(base_workflow = unweighted_base()), list(.4))) {
    expect_error_text(do.call(stats::update, c(list(spec), change)),
      "The model of a calibrated workflow has no parameters to update; build a new workflow with calibrated_workflow().",
      info = paste("argument", names(change)))
  }
})

testthat::test_that("fit_best() keeps the searches, the case weights and the schema", {
  skip_if_no_integration("tune")
  data <- weighted_data()
  plain <- data[names(data) != "w"]
  tuned <- workflows::workflow() |> workflows::add_model(parsnip::logistic_reg(engine = "glm")) |>
    workflows::add_recipe(recipes::step_poly(recipes::recipe(truth ~ ., plain), x, degree = tune::tune("size")))
  schema <- venn_abers_schema(plain, "truth")
  encoded <- venn_abers_encode(plain, schema)
  named <- unweighted_base(formula = stats::reformulate(".", schema$encoded_outcome))
  for (method in c("inductive", "cross")) {
    specify <- function(base, outcome, ...) do.call(calibrated_workflow,
      c(list(base, outcome, ..., method = method, seed = 1), if (method == "cross") list(v = 2L)))
    specs <- list(
      tuning = specify(tuned, "truth", tuning = list(strategy = "two_stage", model = size_search("grid"))),
      schema = specify(named, schema$encoded_outcome, schema = schema))
    for (case in names(specs)) {
      rows <- if (case == "schema") encoded else plain
      new <- rows[1:7, 1:2]
      best <- expect_best_is_fit(specs[[case]], rows, new, info = paste(method, case))
      weighted <- expect_best_is_fit(workflows::add_case_weights(specs[[case]], w), cbind(rows, data["w"]), new,
        info = paste(method, case, "weighted"))
      # The weights matter here.
      testthat::expect_false(identical(venn_abers_details(weighted, new), venn_abers_details(best, new)), info = paste(method, case))
      if (case == "tuning") testthat::expect_length(venn_abers_tuning(best)$models, if (method == "cross") 2L else 1L)
    }
  }
})
