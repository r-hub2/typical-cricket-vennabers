# adjust_venn_abers_numeric() is a step of a tailor (ADR 0003). The expected
# values come from venn_abers_regression() on the same predictions; a tailor
# hands its steps the calibration set C.

fit_numeric_step <- function(adjusted, data) {
  generics::fit(adjusted, data, outcome = c(truth), estimate = c(.pred))
}
moderations <- list(default = list(), m = list(m = 1), m_large = list(m = 7), epsilon = list(epsilon = .2))

testthat::test_that("a numeric step returns the values of venn_abers_regression() for every m and epsilon", {
  skip_if_no_integration("tailor")
  data <- numeric_predictions()
  C <- data[1:60, ]
  new <- data[61:90, ]
  seen <- list()
  for (name in names(moderations)) {
    step <- do.call(adjust_venn_abers_numeric, c(list(tailor::tailor()), moderations[[name]]))
    found <- predict(fit_numeric_step(step, C), new)
    expected <- predict(do.call(venn_abers_regression, c(list(C$truth, C$.pred), moderations[[name]])), new$.pred)
    testthat::expect_identical(names(found), c("truth", ".pred", ".pred_va_lower", ".pred_va_upper"), info = name)
    testthat::expect_identical(found$truth, new$truth, info = name)
    testthat::expect_identical(found$.pred, expected$prediction, info = name)
    testthat::expect_identical(found$.pred_va_lower, expected$lower, info = name)
    testthat::expect_identical(found$.pred_va_upper, expected$upper, info = name)
    seen[[name]] <- found$.pred
  }
  # An option that did not arrive would give the default values.
  testthat::expect_false(identical(seen$default, seen$m_large))
  testthat::expect_false(identical(seen$default, seen$epsilon))
})

testthat::test_that("invalid options stop when the step is added, as in venn_abers_regression()", {
  skip_if_no_integration("tailor")
  add <- function(...) adjust_venn_abers_numeric(tailor::tailor(), ...)
  expect_error_text(add(m = 1, epsilon = .1), "Supply only one of `m` and `epsilon`.")
  expect_error_text(add(m = 1.5), "`m` must be one positive whole number.")
  expect_error_text(add(m = NULL), "`m` must be one positive whole number.")
  expect_error_text(add(m = hardhat::tune()), "`m` must be one positive whole number.")
  expect_error_text(add(epsilon = 1), "`epsilon` must be one number strictly between 0 and 1.")
  expect_error_text(add(epsilon = NULL), "`epsilon` must be one number strictly between 0 and 1.")
  expect_error_text(add(bounds = FALSE), "unsupported argument: bounds")
  expect_error_text(adjust_venn_abers_numeric(data.frame()), "`x` must be a tailor")
})

testthat::test_that("one row, no rows and rows without a prediction keep columns, types and all other rows", {
  skip_if_no_integration("tailor")
  data <- numeric_predictions()
  C <- data[1:60, ]
  new <- data[61:90, ]
  step <- adjust_venn_abers_numeric(tailor::tailor())
  fitted <- fit_numeric_step(step, C)
  all_rows <- predict(fitted, new)
  testthat::expect_identical(predict(fitted, new[7L, ]), all_rows[7L, ])
  testthat::expect_identical(predict(fitted, new[0L, ]), all_rows[0L, ])
  incomplete <- new
  incomplete$.pred[c(2L, 5L)] <- NA
  found <- predict(fitted, incomplete)
  testthat::expect_identical(found[-c(2L, 5L), ], all_rows[-c(2L, 5L), ])
  testthat::expect_true(all(is.na(found[c(2L, 5L), c(".pred", ".pred_va_lower", ".pred_va_upper")])))
  testthat::expect_identical(lapply(predict(fitted, incomplete[c(2L, 5L), ]), class), lapply(all_rows, class))
  # In C, a row without a prediction is dropped, with the warning calibrate_workflow() gives.
  gap <- C
  gap$.pred[c(3L, 9L)] <- NA
  testthat::expect_warning(dropped <- fit_numeric_step(step, gap),
    "Dropped 2 of 60 calibration rows with a missing base prediction (rows 3, 9)", fixed = TRUE)
  testthat::expect_identical(predict(dropped, new), predict(fit_numeric_step(step, C[-c(3L, 9L), ]), new))
})

testthat::test_that("a calibration set the kernel cannot use stops with the reason", {
  skip_if_no_integration("tailor")
  step <- adjust_venn_abers_numeric(tailor::tailor())
  data <- numeric_predictions()
  expect_error_text(fit_numeric_step(step, data[1:2, ]), "at least three calibration observations are required")
  expect_error_text(fit_numeric_step(adjust_venn_abers_numeric(tailor::tailor(), m = 10), data[1:20, ]), "1 <= m <= floor((k - 1) / 2)")
  unknown <- data
  unknown$truth[4L] <- NA
  expect_error_text(fit_numeric_step(step, unknown), "must be nonmissing; it has 1 missing value (row 4)")
  none <- data
  none$.pred <- NA_real_
  expect_error_text(fit_numeric_step(step, none), "missing prediction for all 90 calibration rows")
  infinite <- data
  infinite$.pred[5L] <- Inf
  expect_error_text(fit_numeric_step(step, infinite), "finite values; row 5 infinite.")
  expect_error_text(predict(fit_numeric_step(step, data), infinite), "finite values; row 5 infinite.")
})

testthat::test_that("the estimate keeps its name and cannot be a column the step adds", {
  skip_if_no_integration("tailor")
  data <- numeric_predictions()
  step <- adjust_venn_abers_numeric(tailor::tailor())
  expected <- predict(fit_numeric_step(step, data), data)
  # modeldata names the prediction differently.
  other <- stats::setNames(data, c("solubility", "prediction"))
  found <- predict(generics::fit(step, other, outcome = c(solubility), estimate = c(prediction)), other)
  testthat::expect_identical(names(found), c("solubility", "prediction", ".pred_va_lower", ".pred_va_upper"))
  testthat::expect_identical(unname(as.list(found)), unname(as.list(expected)))
  taken <- stats::setNames(data, c("truth", ".pred_va_lower"))
  expect_error_text(generics::fit(step, taken, outcome = c(truth), estimate = c(.pred_va_lower)), "adds the column `.pred_va_lower`")
})

testthat::test_that("the numeric step takes its place in a tailor like a step of tailor's own", {
  skip_if_no_integration("tailor", "probably")
  ours <- adjust_venn_abers_numeric(tailor::tailor())
  theirs <- tailor::adjust_numeric_calibration(tailor::tailor(), method = "linear")
  testthat::expect_identical(class(ours), class(theirs))
  testthat::expect_identical(unclass(ours)[c("type", "columns", "ptype")], unclass(theirs)[c("type", "columns", "ptype")])
  fields <- c("inputs", "outputs", "trained", "requires_fit")
  testthat::expect_identical(names(ours$adjustments[[1L]]), names(theirs$adjustments[[1L]]))
  testthat::expect_identical(unclass(ours$adjustments[[1L]])[fields], unclass(theirs$adjustments[[1L]])[fields])
  testthat::expect_true(tailor::tailor_requires_fit(ours))
  testthat::expect_true(tailor::tailor_fully_trained(fit_numeric_step(ours, numeric_predictions())))
  testthat::expect_identical(generics::required_pkgs(ours), c("tailor", "vennabers"))
  # Nothing can be tuned, and a tuned step behind it is still found.
  testthat::expect_identical(nrow(generics::tunable(ours)), 0L)
  testthat::expect_identical(nrow(generics::tune_args(ours)), 0L)
  tuned <- tailor::adjust_numeric_range(ours, lower_limit = hardhat::tune())
  testthat::expect_identical(generics::tune_args(tuned)$name, "lower_limit")
})

testthat::test_that("print() names the numeric calibration and says that it is unweighted", {
  skip_if_no_integration("tailor")
  step <- adjust_venn_abers_numeric(tailor::tailor())
  text <- function(x) paste(testthat::capture_messages(print(x)), collapse = "")
  testthat::expect_match(text(step), "numeric predictions with Venn-Abers (Inductive, unweighted)", fixed = TRUE)
  testthat::expect_no_match(text(step), "[trained]", fixed = TRUE)
  testthat::expect_match(text(fit_numeric_step(step, numeric_predictions())), "unweighted). [trained]", fixed = TRUE)
  workflow <- workflows::add_tailor(workflows::workflow(), step)
  testthat::expect_true(any(grepl("Venn-Abers (Inductive, unweighted)", utils::capture.output(print(workflow)), fixed = TRUE)))
})

testthat::test_that("a later range step limits the prediction and leaves the bounds unchanged", {
  skip_if_no_integration("tailor", "probably")
  data <- numeric_predictions()
  C <- data[1:60, ]
  new <- data[61:90, ]
  step <- adjust_venn_abers_numeric(tailor::tailor())
  calibrated <- predict(fit_numeric_step(step, C), new)
  limits <- stats::quantile(calibrated$.pred, c(.3, .7), names = FALSE)
  limited <- predict(fit_numeric_step(tailor::adjust_numeric_range(step, limits[1L], limits[2L]), C), new)
  testthat::expect_identical(limited$.pred, pmin(pmax(calibrated$.pred, limits[1L]), limits[2L]))
  bounds <- c(".pred_va_lower", ".pred_va_upper")
  testthat::expect_identical(limited[bounds], calibrated[bounds])
  # The help says that a limited prediction can leave its bounds.
  testthat::expect_true(any(limited$.pred < limited$.pred_va_lower | limited$.pred > limited$.pred_va_upper))
})

testthat::test_that("a second numeric calibration in the same tailor is refused with the way to do it", {
  skip_if_no_integration("tailor", "probably")
  pointer <- "A tailor with adjust_venn_abers_numeric() cannot hold a second calibration"
  built_in <- function(x) tailor::adjust_numeric_calibration(x, method = "isotonic")
  step <- adjust_venn_abers_numeric(tailor::tailor())
  before <- expect_error_text(adjust_venn_abers_numeric(built_in(tailor::tailor())), pointer)
  testthat::expect_match(conditionMessage(before), "calibrated_workflow(postprocessing = )", fixed = TRUE)
  expect_error_text(adjust_venn_abers_numeric(step), pointer)
  # A range between the two does not hide the first calibration.
  expect_error_text(adjust_venn_abers_numeric(tailor::adjust_numeric_range(step, lower_limit = 0)), pointer)
  # tailor adds its own step without asking ours, so the fit refuses it.
  expect_error_text(fit_numeric_step(built_in(step), numeric_predictions()), pointer)
})

testthat::test_that("a wrong mode and a wrong order stop when the numeric step is added", {
  skip_if_no_integration("tailor", "probably")
  classification <- list(
    calibration = tailor::adjust_probability_calibration(tailor::tailor(), method = "isotonic"),
    venn_abers = adjust_venn_abers_probability(tailor::tailor()),
    threshold = tailor::adjust_probability_threshold(tailor::tailor(), .3),
    zone = tailor::adjust_equivocal_zone(tailor::tailor()))
  for (step in names(classification)) {
    expect_error_text(adjust_venn_abers_numeric(classification[[step]]), "numeric predictions, but the tailor already adjusts class", info = step)
  }
  expect_error_text(adjust_venn_abers_numeric(tailor::adjust_numeric_range(tailor::tailor(), lower_limit = 0)),
    "before adjust_numeric_range()")
  adjusted <- adjust_venn_abers_numeric(tailor::tailor())
  expect_error_text(adjust_venn_abers_probability(adjusted), "class probabilities, but the tailor already adjusts numeric")
  testthat::expect_error(tailor::adjust_probability_calibration(adjusted, method = "isotonic"), "incompatible")
  testthat::expect_error(tailor::adjust_probability_threshold(adjusted, .3), "different prediction types")
  classifier <- workflows::workflow() |> workflows::add_formula(am ~ wt) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  testthat::expect_error(workflows::add_tailor(classifier, adjusted), "classification")
})

testthat::test_that("a regression workflow calibrates on data_calibration and calibrate_workflow() refuses to do it again", {
  skip_if_no_integration("tailor")
  set.seed(187)
  data <- data.frame(u = rnorm(180), v = rnorm(180))
  data$truth <- data$u^2 + data$u + rnorm(180, sd = .3)
  plain <- workflows::workflow() |> workflows::add_formula(truth ~ u + v) |>
    workflows::add_model(parsnip::linear_reg(engine = "lm"))
  model <- generics::fit(plain, data[1:90, ])
  fitted <- generics::fit(workflows::add_tailor(plain, adjust_venn_abers_numeric(tailor::tailor(), epsilon = .1)),
    data[1:90, ], data_calibration = data[91:140, ])
  new <- data[141:180, ]
  kernel <- venn_abers_regression(data$truth[91:140], predict(model, data[91:140, ])$.pred, epsilon = .1)
  expected <- predict(kernel, predict(model, new)$.pred)
  testthat::expect_identical(predict(fitted, new), tibble::tibble(.pred = expected$prediction))
  # workflows keeps further columns for augment() only.
  augmented <- generics::augment(fitted, new)
  testthat::expect_identical(augmented$.pred, expected$prediction)
  testthat::expect_identical(augmented$.pred_va_lower, expected$lower)
  testthat::expect_identical(augmented$.pred_va_upper, expected$upper)
  refused <- expect_error_text(calibrate_workflow(fitted, new, "truth"), "already Venn-Abers calibrated")
  testthat::expect_match(conditionMessage(refused), "adjust_venn_abers_numeric()", fixed = TRUE)
  expect_error_text(calibrated_workflow(workflows::add_tailor(plain, adjust_venn_abers_numeric(tailor::tailor())), "truth"),
    "Additional workflow postprocessors")
})
