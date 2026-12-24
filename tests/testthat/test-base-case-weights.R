# A base workflow with its own case weights is an error (ADR 0005): in 1.0.0
# the weights silently reached the source model and the weight column became
# an outer predictor, so predict() failed without it. Frozen adoption keeps the
# weights of the user's own earlier fit; its calibrator learns unweighted.

weights_data <- function(weights = hardhat::importance_weights, n = 80L) {
  truth <- factor(rep(c("yes", "no", "no", "yes"), length.out = n), levels = c("yes", "no"))
  data.frame(x = sin(1:n) + as.integer(truth) / 2, z = cos(1:n * 1.7),
             w = weights(rep(1:4, length.out = n)), truth = truth)
}

weighted_base <- function(preprocessor = "formula", data = weights_data()) {
  base <- workflows::workflow()
  base <- if (preprocessor == "formula") {
    workflows::add_formula(base, truth ~ x + z)
  } else {
    workflows::add_recipe(base, recipes::recipe(truth ~ ., data) |> recipes::step_normalize(x, z))
  }
  base |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm")) |>
    workflows::add_case_weights(w)
}

case_weights_error <- "base workflow must not carry case weights"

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
  # The same tuned workflow without case weights is accepted.
  testthat::expect_s3_class(
    calibrated_workflow(workflows::remove_case_weights(tuned), "truth", seed = 41, tuning = tuning), "workflow")

  # A specification saved before this check reaches the same error at fit().
  unweighted <- workflows::remove_case_weights(weighted_base())
  # Rebuild the engine of a current specification around the weighted base.
  current <- calibrated_workflow(unweighted, "truth", seed = 1)
  model <- workflows::extract_spec_parsnip(current)
  # set_engine() captures its arguments lazily, so pass bound values.
  parameters <- rlang::eval_tidy(model$eng_args$parameters)
  weighted <- weighted_base()
  model <- parsnip::set_engine(model, "inductive", base_workflow = weighted, outcome = "truth",
                               parameters = parameters)
  saved_1_0_0 <- workflows::update_model(current, model)
  testthat::expect_error(generics::fit(saved_1_0_0, data), case_weights_error, fixed = TRUE)
  # Without case weights the same specification fits; w is then an ordinary column.
  testthat::expect_s3_class(generics::fit(calibrated_workflow(unweighted, "truth", seed = 1), data), "workflow")
})

testthat::test_that("calibrate_workflow() adopts a fitted weighted workflow and learns unweighted", {
  skip_if_no_integration()
  data <- weights_data()
  earlier <- generics::fit(weighted_base(), data[1:40, ])
  new_data <- data[61:80, c("x", "z")]
  calibrated <- calibrate_workflow(earlier, data[41:60, c("x", "z", "truth")], "truth")
  probabilities <- predict(calibrated, new_data, type = "prob")
  testthat::expect_identical(dim(probabilities), c(20L, 2L))
  testthat::expect_equal(rowSums(probabilities), rep(1, 20))
  # Weights on the calibration rows do not enter the calibrator.
  with_weights <- calibrate_workflow(earlier, data[41:60, ], "truth")
  testthat::expect_identical(predict(with_weights, new_data, type = "prob"), probabilities)
})
