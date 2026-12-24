testthat::test_that("sigmoid and isotonic compositions delegate hardhat extractors to their workflow", {
  skip_if_no_integration()
  d <- data.frame(x = sin(1:160), truth = factor(rep(c("a", "b", "b", "a"), 40)))
  base <- workflows::workflow() |> workflows::add_recipe(
    recipes::recipe(truth ~ x, d) |> recipes::step_normalize(x)) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  va <- function(data) rsample::make_splits(list(analysis = 1:120, assessment = 121:160), data)
  holdout <- function(data) rsample::make_splits(list(analysis = 1:80, assessment = 81:120), data)
  post <- list(method = "sigmoid", strategy = "holdout", sigmoid_input = "probability", splits = holdout)
  fit <- generics::fit(calibrated_workflow(base, "truth", splits = va, postprocessing = post), d)
  sigmoid <- workflows::extract_fit_engine(fit)$models$Inductive1
  testthat::expect_s3_class(sigmoid, "vennabers_sigmoid")
  testthat::expect_identical(workflows::extract_fit_parsnip(sigmoid), workflows::extract_fit_parsnip(sigmoid$workflow))
  testthat::expect_identical(workflows::extract_fit_engine(sigmoid), workflows::extract_fit_engine(sigmoid$workflow))
  testthat::expect_identical(workflows::extract_preprocessor(sigmoid), workflows::extract_preprocessor(sigmoid$workflow))
  testthat::expect_s3_class(workflows::extract_fit_engine(sigmoid), "glm")
  learned <- workflows::extract_recipe(sigmoid)
  testthat::expect_true(recipes::fully_trained(learned))
  testthat::expect_equal(learned$steps[[1L]]$means[["x"]], mean(d$x[1:80]))
  testthat::expect_false(recipes::fully_trained(workflows::extract_recipe(sigmoid, estimated = FALSE)))
  testthat::expect_error(workflows::extract_tailor(sigmoid),
    "^extract_tailor\\(\\): a sigmoid composition has no Tailor; .*`\\$coefficients`")
  testthat::expect_error(workflows::extract_postprocessor(sigmoid),
    "^extract_postprocessor\\(\\): a sigmoid composition has no Tailor; .*`\\$coefficients`")

  r <- data.frame(x = c(1:6, 0, 0, 1, 2, 3, 4, 1:8), truth = c(1:6, 10, 0, 1, 8, 6, 7, 1:8))
  numeric <- workflows::workflow() |> workflows::add_formula(truth ~ x) |>
    workflows::add_model(parsnip::linear_reg(engine = "lm"))
  post <- list(method = "isotonic_numeric", strategy = "holdout", splits = function(data)
    rsample::make_splits(list(analysis = 1:6, assessment = 7:12), data))
  fit <- generics::fit(calibrated_workflow(numeric, "truth", postprocessing = post,
    splits = function(data) rsample::make_splits(list(analysis = 1:12, assessment = 13:20), data)), r)
  isotonic <- workflows::extract_fit_engine(fit)$models$Inductive1
  testthat::expect_s3_class(isotonic, "vennabers_isotonic_workflow")
  testthat::expect_identical(workflows::extract_fit_parsnip(isotonic), workflows::extract_fit_parsnip(isotonic$workflow))
  testthat::expect_equal(stats::coef(workflows::extract_fit_engine(isotonic)), stats::coef(stats::lm(truth ~ x, r[1:6, ])))
  testthat::expect_identical(workflows::extract_preprocessor(isotonic), workflows::extract_preprocessor(isotonic$workflow))
  testthat::expect_error(workflows::extract_recipe(isotonic), "must have a recipe preprocessor", fixed = TRUE)
  testthat::expect_error(workflows::extract_tailor(isotonic),
    "^extract_tailor\\(\\): a isotonic_numeric composition has no Tailor; .*`\\$isotonic`")
  testthat::expect_error(workflows::extract_postprocessor(isotonic),
    "^extract_postprocessor\\(\\): a isotonic_numeric composition has no Tailor; .*`\\$isotonic`")
})

testthat::test_that("inner ensembles stop every hardhat extractor and name the inner workflows", {
  skip_if_no_integration("tailor", "probably")
  d <- data.frame(x = sin(1:160), truth = factor(rep(c("a", "b", "b", "a"), 40)))
  base <- workflows::workflow() |> workflows::add_formula(truth ~ x) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  extractors <- c("extract_fit_engine", "extract_fit_parsnip", "extract_recipe",
    "extract_preprocessor", "extract_tailor", "extract_postprocessor")
  for (method in c("tailor_logistic", "sigmoid")) {
    post <- list(method = method, strategy = "ensemble", v = 3L)
    if (method == "sigmoid") post$sigmoid_input <- "probability"
    fit <- generics::fit(calibrated_workflow(base, "truth", seed = 24, postprocessing = post), d)
    ensemble <- workflows::extract_fit_engine(fit)$models$Inductive1
    testthat::expect_s3_class(ensemble, "vennabers_ensemble")
    for (extractor in extractors) {
      testthat::expect_error(getExportedValue("workflows", extractor)(ensemble),
        paste0("^", extractor, "\\(\\) returns one object, but this ", method,
          " inner ensemble holds 3 compositions \\(", paste(ensemble$inner_folds, collapse = ", "),
          "\\)\\. Apply it to `\\$models\\[\\[j\\]\\]` or `\\$models\\[\\[j\\]\\]\\$workflow`"))
    }
    # The named paths work: each member delegates, and its workflow is a fitted workflow.
    member <- ensemble$models[[1L]]
    testthat::expect_identical(workflows::extract_fit_parsnip(member), workflows::extract_fit_parsnip(member$workflow))
    testthat::expect_s3_class(workflows::extract_fit_engine(member$workflow), "glm")
  }
})
