# The Venn-Abers steps of a tailor under tune, which holds back C from each
# analysis set itself, and in processes that never attached tailor or vennabers.

# A formula made here would keep this file's environment and, through it, a
# reference to vennabers. A saved workflow would then load vennabers by itself,
# and the last two tests would prove nothing.
component_workflow <- function(model, adjusted) {
  workflows::workflow() |> workflows::add_formula(stats::as.formula("truth ~ u + v", env = globalenv())) |>
    workflows::add_model(model) |> workflows::add_tailor(adjusted)
}
# No column is called x: augment() of a last_fit() in tune 2.1.0 would take it
# for its own argument.
resampling_data <- function(classes, n = 240L) {
  withr::with_seed(186, {
    data <- data.frame(u = rnorm(n), v = rnorm(n))
    data$truth <- factor(classes[1L + findInterval(data$u + rnorm(n), c(-.4, .5)[seq_len(length(classes) - 1L)])], levels = classes)
    data
  })
}
numeric_resampling_data <- function(n = 240L) withr::with_seed(187, {
  data <- data.frame(u = rnorm(n), v = rnorm(n))
  data$truth <- data$u^2 + data$u + rnorm(n, sd = .5)
  data
})
logistic <- function() parsnip::logistic_reg(engine = "glm")
linear <- function() parsnip::linear_reg(engine = "lm")
probabilities_of <- function(p, classes) unname(as.matrix(as.data.frame(p)[paste0(".pred_", classes)]))

testthat::test_that("resampling works when every metric needs probabilities only", {
  skip_if_no_integration("tailor", "tune", "yardstick")
  data <- resampling_data(c("yes", "no"))
  folds <- withr::with_seed(2, rsample::vfold_cv(data, v = 3))
  model <- component_workflow(logistic(), adjust_venn_abers_probability(tailor::tailor()))
  for (metric in list(yardstick::roc_auc, yardstick::brier_class)) {
    result <- withr::with_seed(3, tune::fit_resamples(model, folds, metrics = yardstick::metric_set(metric),
      control = tune::control_resamples(save_pred = TRUE)))
    testthat::expect_identical(nrow(tune::collect_notes(result)), 0L)
    testthat::expect_identical(tune::collect_metrics(result)$n, 3L)
    found <- tune::collect_predictions(result)
    testthat::expect_identical(sort(found$.row), seq_len(nrow(data)))
    testthat::expect_identical(is.na(found$.pred_class), rep(FALSE, nrow(data)))
  }
})

testthat::test_that("augment() and summarised predictions of last_fit() are the calibrated predictions by default", {
  skip_if_no_integration("tailor", "tune", "yardstick")
  data <- resampling_data(c("yes", "no"))
  split <- withr::with_seed(4, rsample::initial_split(data))
  result <- withr::with_seed(5, tune::last_fit(
    component_workflow(logistic(), adjust_venn_abers_probability(tailor::tailor())), split))
  new <- rsample::testing(split)
  final <- tune::extract_workflow(result)
  expected <- predict(final, new, type = "prob")
  # The calibration changes this model, so a raw prediction would be noticed.
  raw <- predict(workflows::extract_fit_parsnip(final), new, type = "prob")
  testthat::expect_true(max(abs(raw$.pred_yes - expected$.pred_yes)) > .01)
  summarised <- tune::collect_predictions(result, summarize = TRUE)
  # The summary is sorted by its groups, not by row.
  summarised <- summarised[match(rsample::complement(split), summarised$.row), ]
  for (found in list(generics::augment(result), summarised)) {
    testthat::expect_equal(probabilities_of(found, c("yes", "no")), probabilities_of(expected, c("yes", "no")), tolerance = 1e-12)
    testthat::expect_identical(as.character(found$.pred_class), ifelse(expected$.pred_yes >= .5, "yes", "no"))
  }
})

testthat::test_that("augment() and collect_predictions() of a regression carry correct bounds, also summarised", {
  skip_if_no_integration("tailor", "tune", "yardstick")
  data <- numeric_resampling_data()
  model <- component_workflow(linear(), adjust_venn_abers_numeric(tailor::tailor(), epsilon = .1))
  columns <- c(".pred", ".pred_va_lower", ".pred_va_upper")
  split <- withr::with_seed(4, rsample::initial_split(data))
  result <- withr::with_seed(5, tune::last_fit(model, split))
  new <- rsample::testing(split)
  expected <- generics::augment(tune::extract_workflow(result), new)[columns]
  # The calibration changes this model, so a raw prediction would be noticed.
  raw <- predict(workflows::extract_fit_parsnip(tune::extract_workflow(result)), new)
  testthat::expect_true(max(abs(raw$.pred - expected$.pred)) > .1)
  rows <- rsample::complement(split)
  for (summarize in c(FALSE, TRUE)) {
    found <- tune::collect_predictions(result, summarize = summarize)
    testthat::expect_identical(found[match(rows, found$.row), columns], expected, info = summarize)
  }
  # augment() returns the assessment rows in the order of the original data.
  testthat::expect_identical(generics::augment(result)[order(order(rows)), columns], expected)

  # With repeats, a row has several predictions and the summary is their mean.
  folds <- withr::with_seed(2, rsample::vfold_cv(data, v = 3, repeats = 2))
  resampled <- withr::with_seed(3, tune::fit_resamples(model, folds, control = tune::control_resamples(save_pred = TRUE)))
  testthat::expect_identical(nrow(tune::collect_notes(resampled)), 0L)
  single <- as.data.frame(tune::collect_predictions(resampled))
  testthat::expect_identical(nrow(single), 2L * nrow(data))
  testthat::expect_true(all(single$.pred_va_lower <= single$.pred & single$.pred <= single$.pred_va_upper))
  testthat::expect_true(any(single$.pred_va_lower < single$.pred_va_upper))
  means <- vapply(columns, function(column) as.vector(tapply(single[[column]], single$.row, mean)), numeric(nrow(data)))
  # The summary is sorted by its groups, not by row.
  summarised <- tune::collect_predictions(resampled, summarize = TRUE)
  testthat::expect_identical(sort(summarised$.row), seq_len(nrow(data)))
  summarised <- summarised[order(summarised$.row), ]
  testthat::expect_equal(as.matrix(summarised[columns]), means, tolerance = 1e-12)
  testthat::expect_equal(as.matrix(generics::augment(resampled)[columns]), means, tolerance = 1e-12)
})

testthat::test_that("a class missing from the rows tune holds back fails that resample and names the class", {
  skip_if_no_integration("tailor", "tune", "yardstick")
  data <- resampling_data(c("a", "b", "c"))
  folds <- withr::with_seed(6, rsample::vfold_cv(data, v = 3))
  # Without a row of class c in the analysis set, C has none either. The null
  # model still predicts a probability for the class, unlike most engines.
  analysis <- folds$splits[[1L]]$in_id
  folds$splits[[1L]]$in_id <- analysis[data$truth[analysis] != "c"]
  shares <- parsnip::null_model(mode = "classification", engine = "parsnip")
  result <- suppressWarnings(suppressMessages(withr::with_seed(7, tune::fit_resamples(
    component_workflow(shares, adjust_venn_abers_probability(tailor::tailor(), method = "ovr")), folds,
    metrics = yardstick::metric_set(yardstick::brier_class)))))
  notes <- tune::collect_notes(result)
  failed <- notes[notes$type == "error", ]
  testthat::expect_identical(failed$id, folds$id[1L])
  testthat::expect_match(failed$note, paste0("must be observed in the calibration set; missing: ", sQuote("c")), fixed = TRUE)
  testthat::expect_identical(tune::collect_metrics(result)$n, 2L)
})

testthat::test_that("future workers give the predictions of a sequential run", {
  skip_if_no_integration("tailor", "tune", "yardstick", "future")
  data <- resampling_data(c("yes", "no"))
  model <- component_workflow(logistic(), adjust_venn_abers_probability(tailor::tailor(), loss = "brier"))
  folds <- withr::with_seed(8, rsample::vfold_cv(data, v = 3))
  path <- withr::local_tempfile(fileext = ".rds")
  # In the environment of this file, the function would carry vennabers to the workers.
  snapshot <- function(workflow, new, schema) stats::predict(workflow, new, type = "prob")
  environment(snapshot) <- globalenv()
  saveRDS(list(replay = list(model = model, outer = folds, new = data[c("u", "v")]), snapshot = snapshot), path)
  # Both packages are loaded here, as after building the workflow, but not
  # attached: the workers learn of vennabers from required_pkgs() of the step.
  run_vennabers_process(c("loadNamespace('tailor'); loadNamespace('vennabers')", paste0("s <- readRDS(", deparse(path), ")"),
    worker_replay("yardstick::metric_set(yardstick::roc_auc, yardstick::accuracy)", character())), attach = FALSE)
})

testthat::test_that("a saved workflow predicts in a new session with only workflows attached", {
  skip_if_no_integration("tailor", "rpart")
  records <- list()
  for (classes in list(c("yes", "no"), c("a", "b", "c"))) {
    data <- resampling_data(classes)
    model <- if (length(classes) == 2L) logistic() else parsnip::decision_tree(mode = "classification", engine = "rpart")
    fit <- generics::fit(component_workflow(model, adjust_venn_abers_probability(tailor::tailor())),
      data[1:120, ], data_calibration = data[121:200, ])
    new <- data[201:240, c("u", "v")]
    records[[length(records) + 1L]] <- list(fit = fit, new = new, prob = predict(fit, new, type = "prob"), class = predict(fit, new))
  }
  # One file and process each: the first restored fit would load the packages for the next.
  for (record in records) {
    path <- withr::local_tempfile(fileext = ".rds")
    saveRDS(record, path)
    run_vennabers_process(c(
      "library(workflows)",
      "stopifnot(!isNamespaceLoaded('tailor'), !isNamespaceLoaded('vennabers'))",
      paste0("s <- readRDS(", deparse(path), ")"),
      "stopifnot(identical(predict(s$fit, s$new, type = 'prob'), s$prob), identical(predict(s$fit, s$new), s$class))",
      "stopifnot(!any(c('package:tailor', 'package:vennabers') %in% search()))"), attach = FALSE)
  }
})

testthat::test_that("the numeric step gives the same predictions in future workers and in a new session", {
  skip_if_no_integration("tailor", "tune", "yardstick", "future", "probably")
  data <- numeric_resampling_data()
  new <- data[201:240, c("u", "v")]
  # The range step behind it needs probably, which its own methods load.
  model <- component_workflow(linear(), adjust_venn_abers_numeric(tailor::tailor(), m = 2) |>
    tailor::adjust_numeric_range(lower_limit = 0))
  folds <- withr::with_seed(8, rsample::vfold_cv(data, v = 3))
  path <- withr::local_tempfile(fileext = ".rds")
  snapshot <- function(workflow, new, schema) stats::predict(workflow, new)
  environment(snapshot) <- globalenv()
  saveRDS(list(replay = list(model = model, outer = folds, new = new), snapshot = snapshot), path)
  run_vennabers_process(c("loadNamespace('tailor'); loadNamespace('vennabers')", paste0("s <- readRDS(", deparse(path), ")"),
    worker_replay("yardstick::metric_set(yardstick::rmse)", character())), attach = FALSE)

  fit <- generics::fit(model, data[1:120, ], data_calibration = data[121:200, ])
  saveRDS(list(fit = fit, new = new, numeric = predict(fit, new), augmented = generics::augment(fit, new)), path)
  run_vennabers_process(c(
    "library(workflows)",
    "stopifnot(!isNamespaceLoaded('tailor'), !isNamespaceLoaded('vennabers'))",
    paste0("s <- readRDS(", deparse(path), ")"),
    "stopifnot(identical(predict(s$fit, s$new), s$numeric), identical(generics::augment(s$fit, s$new), s$augmented))",
    "stopifnot('.pred_va_lower' %in% names(s$augmented))",
    "stopifnot(!any(c('package:tailor', 'package:vennabers') %in% search()))"), attach = FALSE)
})
