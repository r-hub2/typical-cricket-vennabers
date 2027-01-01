# A base workflow with its own case weights is an error (ADR 0005): in 1.0.0
# the weights silently reached the source model and the weight column became
# an outer predictor, so predict() failed without it. Frozen adoption keeps the
# weights of the user's own earlier fit; its calibrator learns unweighted.
# A base recipe built from data with a weight column carries it in the role
# "case_weights" even without add_case_weights(). That works only if the outer
# workflow names the column (test-case-weights.R); otherwise some steps would
# learn weighted while the engine does not, so fit() stops.

weights_data <- function(weights = hardhat::importance_weights, n = 80L) {
  truth <- factor(rep(c("yes", "no", "no", "yes"), length.out = n), levels = c("yes", "no"))
  data.frame(x = sin(1:n) + as.integer(truth) / 2, z = cos(1:n * 1.7),
             w = weights(rep(1:4, length.out = n)), truth = truth)
}

# With the default formula, a weight column in data gets its role from recipes.
recipe_base <- function(data, formula = truth ~ .) {
  workflows::workflow() |>
    workflows::add_recipe(recipes::recipe(formula, data) |> recipes::step_normalize(x, z)) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
}

weighted_base <- function(preprocessor = "formula", data = weights_data()) {
  base <- if (preprocessor == "formula") {
    workflows::workflow() |>
      workflows::add_formula(truth ~ x + z) |>
      workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  } else {
    recipe_base(data)
  }
  workflows::add_case_weights(base, w)
}

case_weights_error <- "base workflow must not carry case weights"
recipe_weights_error <- "base recipe carries the case-weight column"

testthat::test_that("calibrated_workflow() rejects a base workflow with case weights at construction", {
  skip_if_no_integration()
  for (weights in list(hardhat::importance_weights, hardhat::frequency_weights)) {
    data <- weights_data(weights)
    for (preprocessor in c("formula", "recipe")) {
      base <- weighted_base(preprocessor, data)
      for (method in c("inductive", "cross")) {
        testthat::expect_error(calibrated_workflow(base, "truth", method = method), case_weights_error,
                               fixed = TRUE, info = paste(preprocessor, method))
      }
    }
  }
})

testthat::test_that("a base recipe with a case-weight column stops at fit() without weights outside", {
  skip_if_no_integration()
  for (weights in list(hardhat::importance_weights, hardhat::frequency_weights)) {
    data <- weights_data(weights)
    for (method in c("inductive", "cross")) {
      spec <- calibrated_workflow(recipe_base(data), "truth", method = method)
      message <- conditionMessage(expect_error_text(generics::fit(spec, data), recipe_weights_error, info = method))
      # The error names the column and both ways out; recipes cannot change this role.
      testthat::expect_match(message, sQuote("w"), fixed = TRUE)
      testthat::expect_match(message, "`workflows::add_case_weights()`", fixed = TRUE)
      testthat::expect_match(message, "from data without this column", fixed = TRUE)
    }
  }
  # Removing the column in a step does not help: the raw recipe still requires it.
  dropped <- workflows::update_recipe(recipe_base(data), recipes::recipe(truth ~ ., data) |> recipes::step_rm(w))
  expect_error_text(generics::fit(calibrated_workflow(dropped, "truth"), data), recipe_weights_error)
})

testthat::test_that("base recipes without a case-weight column behave as before", {
  skip_if_no_integration()
  data <- weights_data()
  # The formula leaves the weight column out, although the data has it.
  unweighted <- recipe_base(data, truth ~ x + z)
  # With `predictors`, prediction needs no weight column either (documented way out).
  fitted <- generics::fit(calibrated_workflow(unweighted, "truth", predictors = c("x", "z"), seed = 1), data)
  testthat::expect_identical(dim(predict(fitted, data[c("x", "z")], type = "prob")), c(80L, 2L))
  # A plain numeric column called w is an ordinary predictor.
  data$w <- as.numeric(data$w)
  fitted <- generics::fit(calibrated_workflow(recipe_base(data), "truth", seed = 1), data)
  source <- workflows::extract_fit_engine(workflows::extract_fit_engine(fitted)$models[[1L]])
  testthat::expect_true("w" %in% names(stats::coef(source)))
  testthat::expect_identical(dim(predict(fitted, data[c("x", "z", "w")], type = "prob")), c(80L, 2L))
})

testthat::test_that("tuned and saved specifications reject a base workflow with case weights", {
  skip_if_no_integration("tune")
  data <- weights_data()
  tuned <- workflows::workflow() |>
    workflows::add_recipe(recipes::recipe(truth ~ ., data) |>
      recipes::step_poly(x, degree = tune::tune("degree"))) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm")) |>
    workflows::add_case_weights(w)
  resamples <- function(d) rsample::vfold_cv(d, v = 2, strata = truth, pool = 0)
  tuning <- list(strategy = "two_stage",
                 model = list(method = "grid", grid = data.frame(degree = 1:2), resamples = resamples))
  for (method in c("inductive", "cross")) {
    testthat::expect_error(calibrated_workflow(tuned, "truth", method = method, seed = 41, tuning = tuning),
                           case_weights_error, fixed = TRUE, info = method)
  }
  # Without add_case_weights() the recipe still carries the column.
  tuned_unweighted <- workflows::remove_case_weights(tuned)
  expect_error_text(generics::fit(calibrated_workflow(tuned_unweighted, "truth", seed = 41, tuning = tuning), data),
                    recipe_weights_error)
  # The same tuned workflow is accepted once its recipe is built without the column.
  accepted <- workflows::update_recipe(tuned_unweighted, recipes::recipe(truth ~ x + z, data) |>
    recipes::step_poly(x, degree = tune::tune("degree")))
  testthat::expect_s3_class(calibrated_workflow(accepted, "truth", seed = 41, tuning = tuning), "workflow")

  # A specification saved before this check reaches the same error at fit().
  unweighted <- workflows::remove_case_weights(weighted_base())
  # Rebuild the engine of a current specification around the weighted base.
  current <- calibrated_workflow(unweighted, "truth", seed = 1)
  saved_1_0_0 <- function(weighted) {
    model <- workflows::extract_spec_parsnip(current)
    # set_engine() captures its arguments lazily, so pass bound values.
    parameters <- rlang::eval_tidy(model$eng_args$parameters)
    force(weighted)
    model <- parsnip::set_engine(model, "inductive", base_workflow = weighted, outcome = "truth",
                                 parameters = parameters)
    workflows::update_model(current, model)
  }
  testthat::expect_error(generics::fit(saved_1_0_0(weighted_base()), data), case_weights_error, fixed = TRUE)
  testthat::expect_error(generics::fit(saved_1_0_0(recipe_base(data)), data), recipe_weights_error, fixed = TRUE)
  # Without case weights the same specification fits; w is then an ordinary column.
  testthat::expect_s3_class(generics::fit(calibrated_workflow(unweighted, "truth", seed = 1), data), "workflow")
})

testthat::test_that("calibrate_workflow() adopts a fitted weighted workflow and learns unweighted", {
  skip_if_no_integration()
  data <- weights_data()
  # The recipe carries the weight column.
  for (preprocessor in c("formula", "recipe")) {
    earlier <- generics::fit(weighted_base(preprocessor), data[1:40, ])
    new_data <- data[61:80, c("x", "z")]
    calibrated <- calibrate_workflow(earlier, data[41:60, c("x", "z", "truth")], "truth")
    probabilities <- predict(calibrated, new_data, type = "prob")
    testthat::expect_identical(dim(probabilities), c(20L, 2L), info = preprocessor)
    testthat::expect_equal(rowSums(probabilities), rep(1, 20), info = preprocessor)
    # Weights on the calibration rows do not enter the calibrator.
    with_weights <- calibrate_workflow(earlier, data[41:60, ], "truth")
    testthat::expect_identical(predict(with_weights, new_data, type = "prob"), probabilities, info = preprocessor)
  }
})
