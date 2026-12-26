# Resamples may be prepared on data with more columns than the calibrated
# workflow selects. The extra column here is the outcome itself, so a search
# that hands it to its candidates scores another model than the one fitted: all
# tree depths then tie and the first wins, while deeper trees suit x and z.

prepared_data <- function() withr::with_seed(32, {
  x <- stats::rnorm(240)
  z <- stats::rnorm(240)
  truth <- factor(ifelse(stats::runif(240) < stats::plogis(3 * x - 3 * z), "yes", "no"), levels = c("no", "yes"))
  data.frame(leak = as.integer(truth), x, z, truth)
})
prepared_selected <- c("x", "z", "truth")

prepared_folds <- function(data, columns) {
  withr::with_seed(8, rsample::vfold_cv(data[columns], v = 2, strata = truth, pool = 0))
}

# `grid` is the Grid search's candidates, `param` the Bayes search's parameter.
prepared_search <- function(method, resamples, grid, param) {
  search <- if (method == "grid") list(method = "grid", grid = grid) else
    list(method = "bayes", initial = 2L, iter = 1L, param_info = dials::parameters(param),
      control = tune::control_bayes(seed = 4, save_pred = TRUE, no_improve = 2L))
  search$resamples <- resamples
  search
}

prepared_model_search <- function(method, resamples = NULL) {
  prepared_search(method, resamples, data.frame(depth = 1:3), dials::new_quant_param(
    type = "integer", range = c(1L, 4L), inclusive = c(TRUE, TRUE), label = c(depth = "Depth")))
}

prepared_loss_search <- function(method, resamples) {
  prepared_search(method, resamples, data.frame(va_loss = c("log", "brier")), dials::new_qual_param(
    type = "character", values = c("log", "brier"), label = c(va_loss = "Loss")))
}

prepared_fit <- function(data, tuning, depth = tune::tune("depth"), ...) {
  base <- workflows::workflow() |> workflows::add_formula(truth ~ .) |>
    workflows::add_model(rlang::inject(parsnip::decision_tree(mode = "classification", engine = "rpart",
      tree_depth = !!depth, min_n = 20)))
  suppressWarnings(generics::fit(calibrated_workflow(base, "truth",
    predictors = setdiff(prepared_selected, "truth"), tuning = tuning, seed = 5, ...), data))
}

# `build(columns)` fits with the resample plan prepared on those columns.
expect_extra_columns_ignored <- function(data, build, record, info) {
  everything <- build(names(data))
  selected <- build(prepared_selected)
  parts <- c("chosen", "selected", "candidates", "scores", "report_metrics", "steps")
  testthat::expect_true(any(record(selected)$candidates$status == "eligible"), info = info)
  testthat::expect_identical(record(everything)[parts], record(selected)[parts], info = info)
  testthat::expect_identical(predict(everything, data, type = "prob"),
    predict(selected, data, type = "prob"), info = info)
}

testthat::test_that("model resamples prepared on all columns search like those on the selected ones", {
  skip_if_no_integration("tune", "rpart")
  data <- prepared_data()
  split <- withr::with_seed(4, rsample::initial_split(data, prop = .7))
  for (method in c("grid", "bayes")) expect_extra_columns_ignored(data, function(columns) {
    prepared_fit(data, list(strategy = "two_stage",
      model = prepared_model_search(method, prepared_folds(rsample::training(split), columns))),
      method = "inductive", splits = split)
  }, function(fitted) venn_abers_tuning(fitted)$models$Inductive1, method)
})

testthat::test_that("calibration resamples prepared on all columns search like those on the selected ones", {
  skip_if_no_integration("tune", "rpart")
  data <- prepared_data()
  roles <- withr::with_seed(4, rsample::initial_split(data, prop = .5))
  for (method in c("grid", "bayes")) expect_extra_columns_ignored(data, function(columns) {
    prepared_fit(data, list(strategy = "two_stage", selection_split = roles,
      calibration = prepared_loss_search(method, prepared_folds(rsample::testing(roles), columns))),
      depth = 3L, method = "inductive", loss = tune::tune("va_loss"))
  }, function(fitted) venn_abers_tuning(fitted)$calibration, method)
})

testthat::test_that("joint_resamples prepared on all columns search like those on the selected ones", {
  skip_if_no_integration("tune", "rpart")
  data <- prepared_data()
  folds <- function(data) rsample::vfold_cv(data, v = 2, strata = truth, pool = 0)
  for (method in c("grid", "bayes")) expect_extra_columns_ignored(data, function(columns) {
    prepared_fit(data, list(strategy = "joint",
      model = prepared_model_search(method, if (method == "bayes") folds),
      joint_resamples = prepared_folds(data, columns)),
      classification = "ovo", model_training = "pairwise")
  }, function(fitted) venn_abers_tuning(fitted)$joint, method)
})

testthat::test_that("extra columns of the resamples do not break a search with a schema", {
  skip_if_no_integration("tune", "rpart")
  data <- prepared_data()[prepared_selected]
  schema <- venn_abers_schema(data, "truth")
  encoded <- venn_abers_encode(data, schema)
  outcome <- schema$columns[["truth"]]
  base <- workflows::workflow(stats::reformulate(".", outcome),
    parsnip::decision_tree(mode = "classification", engine = "rpart", min_n = 20))
  record <- function(extra) {
    folds <- function(data) {
      if (extra) data$leak <- as.integer(data[[outcome]])
      rsample::vfold_cv(data, v = 2)
    }
    fitted <- suppressWarnings(generics::fit(calibrated_workflow(base, outcome, schema = schema,
      method = "inductive", loss = tune::tune("va_loss"), seed = 5, tuning = list(strategy = "two_stage",
        selection_prop = .5, calibration = prepared_loss_search("grid", folds))), encoded))
    venn_abers_tuning(fitted)$calibration[c("chosen", "candidates", "scores")]
  }
  plain <- record(FALSE)
  testthat::expect_identical(plain$candidates$status, c("eligible", "eligible"))
  testthat::expect_identical(record(TRUE), plain)
})

testthat::test_that("only unselected columns leave a prepared plan", {
  skip_if_no_integration("tune")
  data <- prepared_data()
  plan <- function(rset) vennabers:::.tuning_resamples(rset, data[prepared_selected], "model")
  # Without extra columns the plan stays as it is, in its own column order.
  for (columns in list(prepared_selected, rev(prepared_selected))) {
    folds <- prepared_folds(data, columns)
    testthat::expect_identical(plan(folds)$rset, folds)
  }
  folds <- prepared_folds(data, rev(names(data)))
  kept <- plan(folds)
  expected <- prepared_folds(data, rev(prepared_selected))
  testthat::expect_identical(lapply(kept$rset$splits, `[[`, "data"), lapply(expected$splits, `[[`, "data"))
  testthat::expect_identical(kept$positions, plan(expected)$positions)
  # tune reads the class, the fingerprint and the arguments of the plan.
  described <- names(attributes(folds))
  testthat::expect_identical(attributes(kept$rset)[described], attributes(folds))
})
