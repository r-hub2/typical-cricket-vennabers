# Venn-Abers as a step of a tailor and as a calibration of probably. Run with an
# installed vennabers and the optional packages below. The model learns on the
# training rows, the calibrator on the calibration rows, and the assessment rows
# reach neither.
if (all(vapply(c("vennabers", "tailor", "probably", "tune", "yardstick", "workflows",
                 "parsnip", "rsample", "withr"),
               requireNamespace, logical(1), quietly = TRUE))) local({
  d <- withr::with_seed(1, {
    d <- data.frame(u = rnorm(900), v = rnorm(900))
    d$truth <- factor(ifelse(runif(900) < plogis(d$u - d$v - 1), "yes", "no"),
                      levels = c("yes", "no"))
    d$amount <- exp(d$u) + rnorm(900, sd = .3)
    d
  })
  training <- d[1:400, ]
  calibration <- d[401:600, ]
  assessment <- d[601:900, ]

  # Class probabilities. The event is the first factor level. The threshold acts
  # on the calibrated probability. bounds = TRUE adds the two Venn-Abers
  # probabilities, which are not a confidence interval.
  base <- workflows::workflow() |>
    workflows::add_formula(truth ~ u + v) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  post <- tailor::tailor() |>
    vennabers::adjust_venn_abers_probability(bounds = TRUE) |>
    tailor::adjust_probability_threshold(.3)
  fitted <- generics::fit(workflows::add_tailor(base, post), training,
                          data_calibration = calibration)
  found <- generics::augment(fitted, assessment)
  stopifnot(identical(found$.pred_class == "yes", found$.pred_yes >= .3))

  # The manual functions give the same values on the predictions of the model.
  uncalibrated <- generics::fit(base, training)
  score <- function(rows) predict(uncalibrated, rows, type = "prob")
  manual <- predict(vennabers::venn_abers(calibration$truth == "yes", score(calibration)$.pred_yes),
                    score(assessment)$.pred_yes)
  stopifnot(identical(found$.pred_yes, manual$probability),
            identical(found$.pred_va_lower, manual$lower),
            identical(found$.pred_va_upper, manual$upper))

  # So does probably, for predictions in a data frame. Every row counts once:
  # expand a table of counts to one row per observation before this step.
  estimated <- vennabers::cal_estimate_venn_abers(cbind(calibration["truth"], score(calibration)), truth)
  applied <- probably::cal_apply(score(assessment), estimated)
  stopifnot(identical(applied$.pred_yes, manual$probability))

  # Calibration can make a good model worse, as here, where the logistic model is
  # the true one. Compare both by proper scores on rows that trained neither. tune holds the calibration set back from each
  # analysis set. Without bounds: tune would summarize their columns as if they
  # were class probabilities.
  folds <- withr::with_seed(2, rsample::vfold_cv(d, v = 5, strata = truth))
  proper <- yardstick::metric_set(yardstick::mn_log_loss, yardstick::brier_class)
  step <- vennabers::adjust_venn_abers_probability(tailor::tailor())
  compared <- lapply(list(uncalibrated = base, calibrated = workflows::add_tailor(base, step)),
    function(workflow) {
      result <- withr::with_seed(3, tune::fit_resamples(workflow, folds, metrics = proper))
      stopifnot(nrow(tune::collect_notes(result)) == 0L)
      tune::collect_metrics(result)[c(".metric", "mean", "std_err")]
    })
  print(compared)

  # Numeric predictions always carry their bounds. A later range step limits the
  # prediction and leaves the bounds as they are.
  regression <- workflows::workflow() |>
    workflows::add_formula(amount ~ u) |>
    workflows::add_model(parsnip::linear_reg(engine = "lm"))
  range <- tailor::tailor() |>
    vennabers::adjust_venn_abers_numeric(epsilon = .1) |>
    tailor::adjust_numeric_range(lower_limit = 0)
  fitted <- generics::fit(workflows::add_tailor(regression, range), training,
                          data_calibration = calibration)
  found <- generics::augment(fitted, assessment["u"])
  center <- generics::fit(regression, training)
  manual <- predict(vennabers::venn_abers_regression(calibration$amount, predict(center, calibration)$.pred,
                                                     epsilon = .1), predict(center, assessment)$.pred)
  stopifnot(identical(found$.pred, pmax(manual$prediction, 0)),
            identical(found$.pred_va_lower, manual$lower),
            identical(found$.pred_va_upper, manual$upper))
  # The straight line is a poor model of these data, and calibration helps.
  mse <- function(p) mean((assessment$amount - p)^2)
  print(c(uncalibrated = mse(predict(center, assessment)$.pred), calibrated = mse(found$.pred)))
})
