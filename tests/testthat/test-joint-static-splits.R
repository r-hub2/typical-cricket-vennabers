# Joint model candidates are calibrated workflows refitted on resample data, so
# a static plan made for the full data cannot bind to them.

joint_static_data <- function(n = 240L) {
  withr::with_seed(12, {
    x <- rnorm(n, sd = 1.5)
    truth <- factor(ifelse(stats::runif(n) < stats::plogis(x - .4 * x^2 + .5), "yes", "no"), levels = c("no", "yes"))
    data.frame(x = x, truth = truth)
  })
}

joint_static_base <- function(data) {
  recipe <- recipes::recipe(truth ~ x, data = data) |>
    recipes::step_poly(x, degree = tune::tune("degree"))
  workflows::workflow() |> workflows::add_recipe(recipe) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
}

joint_static_tuning <- function(strategy = "joint") {
  list(strategy = strategy, model = list(method = "grid", grid = data.frame(degree = c(1L, 2L)),
    resamples = function(d) rsample::vfold_cv(d, v = 2)))
}

testthat::test_that("joint model selection rejects a static splits plan at construction", {
  skip_if_no_integration("tune")
  d <- joint_static_data()
  base <- joint_static_base(d)
  message <- paste("Joint model selection requires a local `splits` provider function or NULL.",
                   "Wrap the plan in a function of the data, e.g. `function(data) rsample::vfold_cv(data, v = 3)`,",
                   "or leave `splits` NULL and use `v` or `calibration_prop`.")
  testthat::expect_error(calibrated_workflow(base, "truth", method = "cross",
    splits = rsample::vfold_cv(d, v = 3), tuning = joint_static_tuning()), message, fixed = TRUE)
  testthat::expect_error(calibrated_workflow(base, "truth", method = "inductive",
    splits = rsample::initial_split(d, prop = .5), tuning = joint_static_tuning()), message, fixed = TRUE)
})

testthat::test_that("static plans keep their earlier tuning rejections", {
  skip_if_no_integration("tune")
  d <- joint_static_data()
  base <- joint_static_base(d)
  both <- joint_static_tuning()
  both$selection_prop <- .3
  both$calibration <- list(method = "grid", grid = data.frame(va_loss = c("log", "brier")),
    resamples = function(d) rsample::vfold_cv(d, v = 2))
  testthat::expect_error(calibrated_workflow(base, "truth", method = "cross", loss = tune::tune("va_loss"),
    splits = rsample::vfold_cv(d, v = 3), tuning = both),
    "Calibration grid selection requires a local `splits` provider function or NULL.", fixed = TRUE)
  iris_data <- iris
  names(iris_data)[5L] <- "truth"
  recipe <- recipes::recipe(truth ~ Sepal.Length, data = iris_data) |>
    recipes::step_poly(Sepal.Length, degree = tune::tune("degree"))
  multiclass <- workflows::workflow() |> workflows::add_recipe(recipe) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  pair_plans <- list(pair_1 = rsample::vfold_cv(iris_data[1:100, ], v = 3))
  pairwise <- joint_static_tuning()
  pairwise$joint_resamples <- pairwise$model$resamples
  pairwise$model$resamples <- NULL
  testthat::expect_error(calibrated_workflow(multiclass, "truth", classification = "ovo",
    model_training = "pairwise", method = "cross", splits = pair_plans, tuning = pairwise),
    "Pairwise joint model selection requires local pair plan providers, not fixed plans.", fixed = TRUE)
})

# Sizes of the base model fits, leaving out the calibrated candidates themselves.
record_base_fit_sizes <- function(env = parent.frame()) {
  audit <- new.env()
  audit$sizes <- integer()
  fit_method <- getS3method("fit", "workflow", envir = asNamespace("generics"))
  registerS3method("fit", "workflow", function(object, data, ...) {
    if (!inherits(workflows::extract_spec_parsnip(object), c("vennabers", "vennabers_grid"))) {
      audit$sizes <- c(audit$sizes, nrow(data))
    }
    fit_method(object, data, ...)
  }, envir = asNamespace("generics"))
  withr::defer(registerS3method("fit", "workflow", fit_method, envir = asNamespace("generics")), envir = env)
  audit
}

testthat::test_that("joint model candidates use the user's splits provider", {
  skip_if_no_integration("tune")
  d <- joint_static_data()
  base <- joint_static_base(d)
  audit <- record_base_fit_sizes()
  # Cross, 240 rows: 3 provider folds train on 160 rows. Each fold selects its
  # model locally on 2 resamples of 80 rows, where 2 candidates each fit the
  # provider's 3 folds on 53 or 54 rows. The default v = 5 would give 75 to 79
  # and 192.
  fitted <- generics::fit(calibrated_workflow(base, "truth", method = "cross", seed = 1,
    splits = function(data) rsample::vfold_cv(data, v = 3), tuning = joint_static_tuning()), d)
  testthat::expect_identical(as.vector(table(audit$sizes)), c(24L, 12L, 3L))
  testthat::expect_identical(sort(unique(audit$sizes)), c(53L, 54L, 160L))
  testthat::expect_true(all(is.finite(as.matrix(predict(fitted, d, type = "prob")))))
  # Inductive, 240 rows: a 50/50 provider holdout trains on 120 rows. 2 resamples
  # of 60 rows, where 2 candidates each train on a 50/50 holdout of 30 rows. The
  # default calibration_prop = .2 would give 76 and 192 rows.
  audit$sizes <- integer()
  fitted <- generics::fit(calibrated_workflow(base, "truth", method = "inductive", seed = 1,
    splits = function(data) rsample::initial_split(data, prop = .5), tuning = joint_static_tuning()), d)
  testthat::expect_identical(audit$sizes[order(audit$sizes)], c(30L, 30L, 30L, 30L, 120L))
  testthat::expect_true(all(is.finite(as.matrix(predict(fitted, d, type = "prob")))))
})

testthat::test_that("static splits still fit with two-stage model tuning", {
  skip_if_no_integration("tune")
  d <- joint_static_data()
  base <- joint_static_base(d)
  fitted <- generics::fit(calibrated_workflow(base, "truth", method = "cross", seed = 1,
    splits = rsample::vfold_cv(d, v = 3), tuning = joint_static_tuning("two_stage")), d)
  testthat::expect_setequal(names(venn_abers_tuning(fitted)$models), c("Fold1", "Fold2", "Fold3"))
  fitted <- generics::fit(calibrated_workflow(base, "truth", method = "inductive", seed = 1,
    splits = rsample::initial_split(d, prop = .5), tuning = joint_static_tuning("two_stage")), d)
  testthat::expect_identical(names(venn_abers_tuning(fitted)$models), "Inductive1")
})
