# adjust_venn_abers_probability() is a step of a tailor (ADR 0003). The expected
# values come from venn_abers() on the same predictions; a tailor hands its
# steps the calibration set C.

fit_component <- function(adjusted, data) {
  classes <- levels(data$truth)
  generics::fit(adjusted, data, outcome = c(truth), estimate = c(.pred_class),
    probabilities = tidyselect::all_of(paste0(".pred_", classes)))
}

testthat::test_that("a binary step returns the values of venn_abers() for every loss and precision", {
  skip_if_no_integration("tailor")
  # The first level is the event, also when it is not the first one in the alphabet.
  data <- component_predictions(c("yes", "no"))
  C <- data[1:60, ]
  new <- data[61:90, ]
  for (loss in c("log", "brier")) for (precision in list(NULL, 1, 2)) {
    info <- paste(loss, format(precision))
    fitted <- fit_component(adjust_venn_abers_probability(tailor::tailor(), loss = loss, precision = precision), C)
    found <- predict(fitted, new)
    kernel <- venn_abers(C$truth == "yes", C$.pred_yes, precision = precision)
    expected <- predict(kernel, new$.pred_yes, loss = loss)
    testthat::expect_identical(names(found), names(new), info = info)
    testthat::expect_identical(found$.pred_yes, expected$probability, info = info)
    testthat::expect_identical(found$.pred_no, 1 - expected$probability, info = info)
    testthat::expect_identical(found$.pred_class,
      factor(ifelse(expected$probability >= .5, "yes", "no"), levels = c("yes", "no")), info = info)
    testthat::expect_identical(found$truth, new$truth, info = info)
  }
})

testthat::test_that("a multiclass step returns the values of venn_abers() for every method, loss and precision", {
  skip_if_no_integration("tailor")
  classes <- c("c", "a", "b")
  data <- component_predictions(classes)
  C <- data[1:60, ]
  new <- data[61:90, ]
  fits <- list(ovo = list(), ovo = list(method = "ovo"), ovr = list(method = "ovr"))
  for (i in seq_along(fits)) for (loss in c("log", "brier")) for (precision in list(NULL, 1)) {
    method <- names(fits)[i]
    info <- paste(method, i, loss, format(precision))
    step <- do.call(adjust_venn_abers_probability, c(list(tailor::tailor(), loss = loss, precision = precision), fits[[i]]))
    found <- predict(fit_component(step, C), new)
    kernel <- venn_abers(C$truth, class_matrix(C, classes), precision = precision, method = method)
    testthat::expect_identical(class_matrix(found, classes),
      predict(kernel, class_matrix(new, classes), loss = loss), info = info)
    testthat::expect_identical(found$.pred_class,
      predict(kernel, class_matrix(new, classes), loss = loss, type = "class"), info = info)
    testthat::expect_identical(names(found), names(new), info = info)
  }
})

testthat::test_that("`bounds = TRUE` adds the Venn-Abers values of the event and changes nothing else", {
  skip_if_no_integration("tailor")
  data <- component_predictions(c("yes", "no"))
  C <- data[1:60, ]
  new <- data[61:90, ]
  plain <- predict(fit_component(adjust_venn_abers_probability(tailor::tailor()), C), new)
  found <- predict(fit_component(adjust_venn_abers_probability(tailor::tailor(), bounds = TRUE), C), new)
  expected <- predict(venn_abers(C$truth == "yes", C$.pred_yes), new$.pred_yes)
  testthat::expect_identical(names(found), c(names(new), ".pred_va_lower", ".pred_va_upper"))
  testthat::expect_identical(found$.pred_va_lower, expected$lower)
  testthat::expect_identical(found$.pred_va_upper, expected$upper)
  testthat::expect_identical(found[names(plain)], plain)
})

testthat::test_that("options that do not fit the outcome stop instead of being ignored", {
  skip_if_no_integration("tailor")
  binary <- component_predictions(c("yes", "no"))
  multiclass <- component_predictions(c("a", "b", "c"))
  expect_error_text(fit_component(adjust_venn_abers_probability(tailor::tailor(), method = "ovo"), binary),
    "`method` requires an outcome with at least three classes")
  expect_error_text(fit_component(adjust_venn_abers_probability(tailor::tailor(), bounds = TRUE), multiclass),
    "`bounds = TRUE` requires a binary outcome")
  # The level would share its probability column with a bound.
  taken <- component_predictions(c("va_lower", "other"))
  expect_error_text(fit_component(adjust_venn_abers_probability(tailor::tailor(), bounds = TRUE), taken), "`.pred_va_lower`")
  testthat::expect_no_error(fit_component(adjust_venn_abers_probability(tailor::tailor()), taken))

  add <- function(...) adjust_venn_abers_probability(tailor::tailor(), ...)
  expect_error_text(add(method = "ova"), "`method` must be one of: ovo, ovr.")
  expect_error_text(add(loss = "logloss"), "`loss` must be one of: log, brier.")
  expect_error_text(add(precision = .5), "`precision` must be NULL or one finite numeric whole number.")
  expect_error_text(add(bounds = NA), "`bounds` must be TRUE or FALSE.")
  expect_error_text(add(event_level = "second"), "unsupported argument: event_level")
  expect_error_text(adjust_venn_abers_probability(data.frame()), "`x` must be a tailor")
})

testthat::test_that("one row, no rows and rows without a prediction keep columns, types and all other rows", {
  skip_if_no_integration("tailor")
  for (classes in list(c("yes", "no"), c("a", "b", "c"))) {
    binary <- length(classes) == 2L
    data <- component_predictions(classes)
    C <- data[1:60, ]
    new <- data[61:90, ]
    fitted <- fit_component(adjust_venn_abers_probability(tailor::tailor(), bounds = binary), C)
    all_rows <- predict(fitted, new)
    info <- toString(classes)
    testthat::expect_identical(predict(fitted, new[7L, ]), all_rows[7L, ], info = info)
    testthat::expect_identical(predict(fitted, new[0L, ]), all_rows[0L, ], info = info)
    incomplete <- new
    incomplete[c(2L, 5L), paste0(".pred_", classes)] <- NA_real_
    incomplete$.pred_class[c(2L, 5L)] <- NA
    found <- predict(fitted, incomplete)
    testthat::expect_identical(found[-c(2L, 5L), ], all_rows[-c(2L, 5L), ], info = info)
    testthat::expect_true(all(is.na(found[c(2L, 5L), setdiff(names(found), "truth")])), info = info)
    testthat::expect_identical(lapply(found, class), lapply(all_rows, class), info = info)
    nothing <- predict(fitted, incomplete[c(2L, 5L), ])
    testthat::expect_identical(lapply(nothing, class), lapply(all_rows, class), info = info)
    # In C, a row without a prediction is dropped, with the warning calibrate_workflow() gives.
    gap <- C
    gap[c(3L, 9L), paste0(".pred_", classes)] <- NA_real_
    testthat::expect_warning(dropped <- fit_component(adjust_venn_abers_probability(tailor::tailor(), bounds = binary), gap),
      "Dropped 2 of 60 calibration rows with a missing base prediction (rows 3, 9)", fixed = TRUE, info = info)
    testthat::expect_identical(predict(dropped, new),
      predict(fit_component(adjust_venn_abers_probability(tailor::tailor(), bounds = binary), C[-c(3L, 9L), ]), new), info = info)
  }
})

testthat::test_that("a calibration set the kernel cannot use stops with the reason", {
  skip_if_no_integration("tailor")
  step <- adjust_venn_abers_probability(tailor::tailor())
  data <- component_predictions(c("a", "b", "c"))
  expect_error_text(fit_component(step, data[data$truth != "b", ]),
    paste0("Every class in `truth` must be observed in the calibration set; missing: ", sQuote("b")))
  unknown <- data
  unknown$truth[4L] <- NA
  expect_error_text(fit_component(step, unknown), "must be nonmissing; it has 1 missing value (row 4)")
  none <- data
  none[paste0(".pred_", c("a", "b", "c"))] <- NA_real_
  expect_error_text(fit_component(step, none), "missing prediction for all 90 calibration rows")
  invalid <- data
  invalid$.pred_a[5L] <- 1.5
  expect_error_text(fit_component(step, invalid), "row 5 outside [0, 1], nonfinite or not summing to 1.")
  fitted <- fit_component(step, data)
  expect_error_text(predict(fitted, invalid), "row 5 outside [0, 1], nonfinite or not summing to 1.")
  # A binary calibration set may hold one class only, as for venn_abers().
  single <- component_predictions(c("yes", "no"))
  C <- single[single$truth == "yes", ]
  testthat::expect_identical(predict(fit_component(step, C), single)$.pred_yes,
    predict(venn_abers(rep(TRUE, nrow(C)), C$.pred_yes), single$.pred_yes)$probability)
})

testthat::test_that("probability columns are matched to the classes by name", {
  skip_if_no_integration("tailor")
  step <- adjust_venn_abers_probability(tailor::tailor())
  data <- component_predictions(c("a", "b", "c"))
  expected <- predict(fit_component(step, data), data)
  turned <- generics::fit(step, data, outcome = c(truth), estimate = c(.pred_class), probabilities = c(.pred_c, .pred_a, .pred_b))
  testthat::expect_identical(predict(turned, data), expected)
  # yardstick and probably data sets name the columns by the level alone.
  bare <- stats::setNames(data, sub("^[.]pred_(?!class)", "", names(data), perl = TRUE))
  found <- predict(generics::fit(step, bare, outcome = c(truth), estimate = c(.pred_class), probabilities = c(a, b, c)), bare)
  testthat::expect_identical(names(found), names(bare))
  testthat::expect_identical(unname(as.list(found)), unname(as.list(expected)))
  other <- stats::setNames(data, sub("^[.]pred_a$", "first", names(data)))
  expect_error_text(generics::fit(step, other, outcome = c(truth), estimate = c(.pred_class),
    probabilities = c(first, .pred_b, .pred_c)), "needs one probability column per class")
  expect_error_text(generics::fit(step, data, outcome = c(truth), estimate = c(.pred_class)),
    "needs one probability column per class")
})

testthat::test_that("an ordered outcome keeps an ordered class prediction", {
  skip_if_no_integration("tailor")
  data <- component_predictions(c("low", "mid", "high"))
  data$truth <- factor(data$truth, levels = levels(data$truth), ordered = TRUE)
  data$.pred_class <- factor(data$.pred_class, levels = levels(data$truth), ordered = TRUE)
  found <- predict(fit_component(adjust_venn_abers_probability(tailor::tailor()), data), data)
  testthat::expect_identical(class(found$.pred_class), c("ordered", "factor"))
  testthat::expect_identical(levels(found$.pred_class), c("low", "mid", "high"))
})

testthat::test_that("the step takes its place in a tailor like a step of tailor's own", {
  skip_if_no_integration("tailor", "probably")
  ours <- adjust_venn_abers_probability(tailor::tailor())
  theirs <- tailor::adjust_probability_calibration(tailor::tailor(), method = "isotonic")
  testthat::expect_identical(class(ours), class(theirs))
  testthat::expect_identical(unclass(ours)[c("type", "columns", "ptype")], unclass(theirs)[c("type", "columns", "ptype")])
  testthat::expect_identical(names(ours$adjustments[[1L]]), names(theirs$adjustments[[1L]]))
  testthat::expect_true(tailor::tailor_requires_fit(ours))
  testthat::expect_false(tailor::tailor_fully_trained(ours))
  testthat::expect_true(tailor::tailor_fully_trained(fit_component(ours, component_predictions(c("yes", "no")))))
  testthat::expect_identical(generics::required_pkgs(ours), c("tailor", "vennabers"))
  # Nothing can be tuned, and a tuned step behind it is still found.
  testthat::expect_identical(nrow(generics::tunable(ours)), 0L)
  testthat::expect_identical(nrow(generics::tune_args(ours)), 0L)
  tuned <- tailor::adjust_probability_threshold(ours, threshold = hardhat::tune())
  testthat::expect_identical(generics::tune_args(tuned)$name, "threshold")
})

testthat::test_that("print() names the calibration and says that it is unweighted", {
  skip_if_no_integration("tailor")
  step <- adjust_venn_abers_probability(tailor::tailor())
  text <- function(x) paste(testthat::capture_messages(print(x)), collapse = "")
  testthat::expect_match(text(step), "Venn-Abers (Inductive, unweighted)", fixed = TRUE)
  testthat::expect_no_match(text(step), "[trained]", fixed = TRUE)
  testthat::expect_match(text(fit_component(step, component_predictions(c("yes", "no")))), "unweighted). [trained]", fixed = TRUE)
  # workflows prints the messages of the tailor itself.
  workflow <- workflows::add_tailor(workflows::workflow(), step)
  testthat::expect_true(any(grepl("Venn-Abers (Inductive, unweighted)", utils::capture.output(print(workflow)), fixed = TRUE)))
})

testthat::test_that("threshold and equivocal zone act on the calibrated probabilities", {
  skip_if_no_integration("tailor", "probably")
  data <- component_predictions(c("yes", "no"))
  C <- data[1:60, ]
  new <- data[61:90, ]
  step <- adjust_venn_abers_probability(tailor::tailor(), bounds = TRUE)
  calibrated <- predict(fit_component(step, C), new)
  others <- setdiff(names(calibrated), ".pred_class")
  thresholded <- predict(fit_component(tailor::adjust_probability_threshold(step, .3), C), new)
  testthat::expect_identical(thresholded[others], calibrated[others])
  testthat::expect_identical(as.character(thresholded$.pred_class), ifelse(calibrated$.pred_yes >= .3, "yes", "no"))
  zoned <- predict(fit_component(tailor::adjust_equivocal_zone(step, value = .15), C), new)
  testthat::expect_identical(zoned[others], calibrated[others])
  testthat::expect_identical(zoned$.pred_class,
    probably::make_two_class_pred(calibrated$.pred_yes, levels = c("yes", "no"), threshold = .5, buffer = .15))
  testthat::expect_true(any(probably::is_equivocal(zoned$.pred_class)))
})

testthat::test_that("a second calibration in the same tailor is refused with the way to do it", {
  skip_if_no_integration("tailor", "probably")
  pointer <- "calibrated_workflow(postprocessing = )"
  built_in <- function(x) tailor::adjust_probability_calibration(x, method = "isotonic")
  expect_error_text(adjust_venn_abers_probability(built_in(tailor::tailor())), pointer)
  expect_error_text(adjust_venn_abers_probability(adjust_venn_abers_probability(tailor::tailor())), pointer)
  # tailor adds its own step without asking ours, so the fit refuses it.
  for (classes in list(c("yes", "no"), c("a", "b", "c"))) {
    expect_error_text(fit_component(built_in(adjust_venn_abers_probability(tailor::tailor())), component_predictions(classes)),
      pointer)
  }
})

testthat::test_that("a wrong mode and a wrong order stop when the step is added", {
  skip_if_no_integration("tailor", "probably")
  numeric <- list(
    range = tailor::adjust_numeric_range(tailor::tailor(), lower_limit = 0),
    calibration = tailor::adjust_numeric_calibration(tailor::tailor(), method = "linear"))
  for (step in names(numeric)) {
    expect_error_text(adjust_venn_abers_probability(numeric[[step]]), "class probabilities, but the tailor already adjusts numeric", info = step)
  }
  hard <- list(
    threshold = tailor::adjust_probability_threshold(tailor::tailor(), .3),
    zone = tailor::adjust_equivocal_zone(tailor::tailor()))
  for (step in names(hard)) {
    expect_error_text(adjust_venn_abers_probability(hard[[step]]), "before adjust_probability_threshold() and adjust_equivocal_zone()", info = step)
  }
  adjusted <- adjust_venn_abers_probability(tailor::tailor())
  testthat::expect_error(tailor::adjust_numeric_calibration(adjusted, method = "linear"), "incompatible")
  regression <- workflows::workflow() |> workflows::add_formula(mpg ~ wt) |>
    workflows::add_model(parsnip::linear_reg(engine = "lm"))
  testthat::expect_error(workflows::add_tailor(regression, adjusted), "regression")
})

testthat::test_that("a workflow calibrates on data_calibration and calibrate_workflow() refuses to do it again", {
  skip_if_no_integration("tailor")
  set.seed(186)
  data <- data.frame(x = rnorm(180), z = rnorm(180))
  data$truth <- factor(ifelse(runif(180) < stats::plogis(data$x), "yes", "no"), levels = c("yes", "no"))
  plain <- workflows::workflow() |> workflows::add_formula(truth ~ x + z) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  model <- generics::fit(plain, data[1:90, ])
  fitted <- generics::fit(workflows::add_tailor(plain, adjust_venn_abers_probability(tailor::tailor(), bounds = TRUE)),
    data[1:90, ], data_calibration = data[91:140, ])
  new <- data[141:180, ]
  kernel <- venn_abers(data$truth[91:140] == "yes", predict(model, data[91:140, ], type = "prob")$.pred_yes)
  expected <- predict(kernel, predict(model, new, type = "prob")$.pred_yes)
  testthat::expect_identical(predict(fitted, new, type = "prob"),
    tibble::tibble(.pred_yes = expected$probability, .pred_no = 1 - expected$probability))
  # workflows keeps further columns for augment() only.
  augmented <- generics::augment(fitted, new)
  testthat::expect_identical(augmented$.pred_va_lower, expected$lower)
  testthat::expect_identical(augmented$.pred_va_upper, expected$upper)
  refused <- expect_error_text(calibrate_workflow(fitted, new, "truth"), "already Venn-Abers calibrated")
  testthat::expect_match(conditionMessage(refused), "adjust_venn_abers_probability()", fixed = TRUE)
  expect_error_text(calibrated_workflow(workflows::add_tailor(plain, adjust_venn_abers_probability(tailor::tailor())), "truth"),
    "Additional workflow postprocessors")
})
