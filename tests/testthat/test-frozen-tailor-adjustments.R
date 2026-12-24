testthat::test_that("frozen-tailor-adjustments", {
library(vennabers)

skip_if_no_integration("tailor", "probably")

set.seed(135)
data <- data.frame(x = rnorm(300), z = rnorm(300))
data$truth <- factor(ifelse(runif(300) < plogis(data$x), "yes", "no"), levels = c("yes", "no"))
data$y <- 5 + data$x / 2 + rnorm(300, sd = .3)
training <- data[1:100, ]
post_rows <- data[101:160, ]
calibration <- data[161:240, ]
new <- data[241:300, c("x", "z")]

classifier <- workflows::workflow() |> workflows::add_formula(truth ~ x + z) |>
  workflows::add_model(parsnip::logistic_reg(engine = "glm"))
regressor <- workflows::workflow() |> workflows::add_formula(y ~ x + z) |>
  workflows::add_model(parsnip::linear_reg(engine = "lm"))
adopt <- function(base, post, outcome) {
  # Pass P rows only to a Tailor that learns; workflows warns otherwise.
  fitted <- if (tailor::tailor_requires_fit(post))
    generics::fit(workflows::add_tailor(base, post), training, data_calibration = post_rows) else
    generics::fit(workflows::add_tailor(base, post), training)
  calibrate_workflow(fitted, calibration, outcome)
}
refused <- function(base, post, outcome, named) {
  testthat::expect_error(adopt(base, post, outcome), named, fixed = TRUE)
  testthat::expect_error(adopt(base, post, outcome), "Venn-Abers replaces", fixed = TRUE)
}

# Output-acting adjustments would be silently replaced by Venn-Abers: refuse them by name.
refused(classifier, tailor::tailor() |> tailor::adjust_probability_threshold(threshold = .3),
        "truth", "adjust_probability_threshold()")
refused(classifier, tailor::tailor() |> tailor::adjust_equivocal_zone(value = .1),
        "truth", "adjust_equivocal_zone()")
refused(regressor, tailor::tailor() |> tailor::adjust_numeric_range(lower_limit = 4.5, upper_limit = 5.5),
        "y", "adjust_numeric_range()")
refused(regressor, tailor::tailor() |> tailor::adjust_predictions_custom(.pred = .pred * 2),
        "y", "adjust_predictions_custom()")
# A calibration step does not excuse an output-acting step after it; all offenders are named.
mixed <- tailor::tailor() |> tailor::adjust_probability_calibration(method = "logistic", smooth = FALSE) |>
  tailor::adjust_probability_threshold(threshold = .3) |> tailor::adjust_equivocal_zone(value = .1)
refused(classifier, mixed, "truth", "adjust_probability_threshold(), adjust_equivocal_zone()")

# Calibration adjustments only shape the input score and stay accepted; the
# calibrator is fitted on the workflow's own (postprocessed) prediction.
probability <- tailor::tailor() |> tailor::adjust_probability_calibration(method = "logistic", smooth = FALSE)
fitted <- generics::fit(workflows::add_tailor(classifier, probability), training, data_calibration = post_rows)
frozen <- calibrate_workflow(fitted, calibration, "truth")
manual <- venn_abers(calibration$truth == "yes", predict(fitted, calibration, type = "prob")$.pred_yes)
testthat::expect_lte(max(abs(predict(frozen, new)$.pred_yes -
                             predict(manual, predict(fitted, new, type = "prob")$.pred_yes)$probability)), 1e-10)

numeric <- tailor::tailor() |> tailor::adjust_numeric_calibration(method = "linear", smooth = FALSE)
frozen <- adopt(regressor, numeric, "y")
testthat::expect_s3_class(frozen, "vennabers_frozen")
testthat::expect_true(all(is.finite(predict(frozen, new)$.pred)))
})
