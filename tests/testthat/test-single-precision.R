# Engines such as xgboost compute class probabilities in single precision
# (#170). Read as doubles, their rows miss one by up to about 1e-7. These tests
# round to float32 themselves and need no such engine.

float32 <- function(p) {
  p[] <- readBin(writeBin(as.vector(p), raw(), size = 4L), "double", length(p), size = 4L)
  p
}

# The largest distance of a row sum from one.
row_gap <- function(p) max(abs(rowSums(p) - 1))

single_data <- function(n = 240L) withr::with_seed(170, {
  d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
  d$truth <- factor(c("a", "b", "c")[1L + (d$x + stats::rnorm(n) > -.5) + (d$x + stats::rnorm(n) > .5)],
                    levels = c("a", "b", "c"))
  d
})

# Class centroids with a softmax; `edit` changes the returned matrix.
single_softmax <- function(edit) model_adapter("classification",
  fit = function(x, y) list(levels = levels(y), centers = rowsum(as.matrix(x), y) / as.vector(table(y))),
  predict = function(object, new_data) {
    x <- as.matrix(new_data)
    p <- exp(-vapply(object$levels, function(k) rowSums(sweep(x, 2L, object$centers[k, ])^2), numeric(nrow(x))))
    p <- matrix(p, nrow(x), dimnames = list(NULL, object$levels))
    edit(p / rowSums(p), new_data)
  })

single_edit <- function(p, new_data) float32(p)

single_base <- function(data, edit = single_edit, ...) {
  recipe <- recipes::recipe(truth ~ x + z, data)
  if (...length()) recipe <- recipes::step_poly(recipe, x, ...)
  workflows::workflow() |> workflows::add_recipe(recipe) |> workflows::add_model(single_softmax(edit))
}

single_matrix <- function(workflow, data) {
  p <- as.matrix(predict(workflow, data, type = "prob"))
  colnames(p) <- sub("^\\.pred_", "", colnames(p))
  p
}

testthat::test_that("the manual calibrators and scores accept float32 class matrices", {
  d <- single_data()
  exact <- exp(-outer(d$x, c(a = -1, b = 0, c = 1), function(x, m) (x - m)^2))
  p <- float32(exact / rowSums(exact))
  testthat::expect_gt(row_gap(p), 1e-8)
  testthat::expect_lt(row_gap(p), 1e-6)
  normalized <- p / (p[, 1L] + p[, 2L] + p[, 3L])
  fold <- rep(1:3, 80)
  for (method in c("ovo", "ovr")) {
    fit <- venn_abers(d$truth, p, method = method)
    testthat::expect_equal(predict(fit, p), predict(venn_abers(d$truth, normalized, method = method), normalized),
                           tolerance = 1e-10, info = method)
    cross <- cross_venn_abers(d$truth, p, fold, method = method)
    newdata <- stats::setNames(list(p, p, p), 1:3)
    expected <- predict(cross_venn_abers(d$truth, normalized, fold, method = method), lapply(newdata, function(x) normalized))
    testthat::expect_equal(predict(cross, newdata), expected, tolerance = 1e-10, info = method)
  }
  testthat::expect_equal(brier_score(d$truth, p), brier_score(d$truth, normalized), tolerance = 1e-10)
  testthat::expect_equal(log_loss(d$truth, p), log_loss(d$truth, normalized), tolerance = 1e-10)
})

testthat::test_that("one tolerance of 1e-6 decides in every place", {
  classes <- c("a", "b", "c")
  truth <- factor(rep(classes, 4), levels = classes)
  p <- matrix(c(.5, .25, .25, .25, .5, .25, .25, .25, .5), 3L, dimnames = list(NULL, classes))[rep(1:3, 4), ]
  score <- function(p) vennabers:::.tuning_score(yardstick::brier_class,
    stats::setNames(as.data.frame(p), paste0(".pred_", classes)), truth, "truth", classes, "first", "ovo")
  validate <- function(p) vennabers:::.validate_base_probabilities(
    stats::setNames(as.data.frame(p), paste0(".pred_", classes)), nrow(p), classes, "Fold1")
  adapter <- function(p) vennabers:::.predict_fit.vennabers_adapter_fit(
    list(mode = "classification", class_levels = classes, state = p, predict = function(object, new_data) object),
    data.frame(x = seq_len(nrow(p))))
  shifted <- function(by) { p[c(2L, 7L), ] <- p[c(2L, 7L), ] * (1 + by); p }
  for (by in c(-9e-7, 9e-7)) {
    testthat::expect_no_error(venn_abers(truth, shifted(by)))
    testthat::expect_no_error(validate(shifted(by)))
  }
  fit <- venn_abers(truth, p)
  for (by in c(-1.1e-6, 1.1e-6)) {
    testthat::expect_error(venn_abers(truth, shifted(by)), "`probability` row sums must be within 1e-6 of one.", fixed = TRUE)
    testthat::expect_error(predict(fit, shifted(by)), "`newdata` row sums must be within 1e-6 of one.", fixed = TRUE)
    testthat::expect_error(validate(shifted(by)), "rows 2, 7 outside [0, 1], nonfinite or not summing to 1.", fixed = TRUE)
  }
  skip_if_no_integration("yardstick")
  for (by in c(-9e-7, 9e-7)) {
    testthat::expect_no_error(adapter(shifted(by)))
    testthat::expect_equal(score(shifted(by)), score(p), tolerance = 1e-5)
  }
  for (by in c(-1.1e-6, 1.1e-6)) {
    testthat::expect_error(adapter(shifted(by)), "sum to 1 in every row; invalid in rows 2, 7.", fixed = TRUE)
    testthat::expect_error(score(shifted(by)), "finite class probabilities", fixed = TRUE)
  }
})

testthat::test_that("trained and frozen workflows accept float32 probabilities", {
  skip_if_no_integration()
  d <- single_data()
  new <- d[1:20, c("x", "z")]
  base <- single_base(d)
  frozen <- generics::fit(base, d[1:120, ])
  raw <- single_matrix(frozen, d[121:240, ])
  testthat::expect_gt(row_gap(raw), 1e-8)
  for (classification in c("ovo", "ovr")) {
    for (method in c("inductive", "cross")) for (mode in c("matched", "full")) {
      fit <- generics::fit(calibrated_workflow(base, "truth", classification = classification, method = method,
                                               prediction_model = mode, seed = 1), d)
      # The source models hand over the unrounded float32 rows; the matrix core normalizes them.
      state <- workflows::extract_fit_engine(fit)
      testthat::expect_gt(row_gap(single_matrix(state$models[[1L]], d)), 1e-8)
      result <- predict(fit, new, type = "prob")
      testthat::expect_lt(row_gap(result), 1e-12)
    }
    adopted <- calibrate_workflow(frozen, d[121:240, ], "truth", classification = classification)
    core <- venn_abers(d$truth[121:240], raw, method = classification)
    testthat::expect_equal(as.matrix(predict(adopted, new, type = "prob")), predict(core, single_matrix(frozen, new)),
                           tolerance = 1e-10, ignore_attr = TRUE, info = classification)
  }
})

testthat::test_that("a workflow row outside the tolerance still stops and is named", {
  skip_if_no_integration()
  d <- single_data()
  # Values above 4 trigger the fault, so the fit itself is valid.
  fit <- generics::fit(calibrated_workflow(single_base(d, function(p, new_data) {
    p <- float32(p)
    far <- which(new_data$x > 4)
    p[far, ] <- p[far, ] * (1 - 2e-6)
    p
  }), "truth", classification = "ovo", seed = 1), d)
  testthat::expect_error(predict(fit, data.frame(x = c(0, 5, 1, 6), z = 0), type = "prob"),
                         "^Inductive1 base workflow probability prediction .*; invalid in rows 2, 4\\.$")
})

testthat::test_that("tuning scores float32 candidates", {
  skip_if_no_integration("tune", "yardstick")
  d <- single_data()
  resamples <- function(data) rsample::vfold_cv(data, v = 2)
  base <- single_base(d, degree = tune::tune("degree"))
  for (strategy in c("two_stage", "joint")) {
    model <- list(method = "grid", grid = data.frame(degree = 1:2), resamples = resamples,
                  primary_metric = yardstick::brier_class)
    fit <- generics::fit(calibrated_workflow(base, "truth", classification = "ovr", seed = 1,
                                             tuning = list(strategy = strategy, model = model)), d)
    candidates <- venn_abers_tuning(fit)$models[[1L]]$candidates
    testthat::expect_identical(candidates$status, c("eligible", "eligible"), info = strategy)
    testthat::expect_true(all(is.finite(candidates$estimate)), info = strategy)
  }
  calibration <- list(method = "grid", grid = data.frame(va_loss = c("log", "brier")), resamples = resamples)
  fit <- generics::fit(calibrated_workflow(single_base(d), "truth", classification = "ovo", loss = tune::tune("va_loss"),
    seed = 1, tuning = list(strategy = "two_stage", calibration = calibration, selection_prop = .5)), d)
  testthat::expect_identical(venn_abers_tuning(fit)$calibration$candidates$status, c("eligible", "eligible"))
})
