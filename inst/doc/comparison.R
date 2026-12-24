## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", error = FALSE,
                      fig.width = 7, fig.height = 7)

## ----library------------------------------------------------------------------
library(vennabers)

## ----data---------------------------------------------------------------------
simulate <- function(event_probability, seed) {
  set.seed(seed)
  sizes <- c(training = 500, calibration = 300, assessment = 2000)
  x <- rnorm(sum(sizes))
  data <- data.frame(x = x, truth = runif(sum(sizes)) < event_probability(x))
  split(data, factor(rep(names(sizes), sizes), levels = names(sizes)))
}
data <- simulate(function(x) plogis(x^3), seed = 49)
sapply(data, nrow)

## ----calibrate----------------------------------------------------------------
calibrate <- function(data) {
  model <- glm(truth ~ x, data = data$training, family = binomial())
  score <- predict(model, data$calibration, type = "response")
  new_score <- predict(model, data$assessment, type = "response")
  truth <- data$calibration$truth

  platt <- glm(truth ~ qlogis(score), family = binomial())
  platt_probability <- plogis(coef(platt)[[1]] +
                                coef(platt)[[2]] * qlogis(new_score))

  o <- order(score)
  isotonic <- stats::isoreg(score[o], truth[o])
  isotonic_map <- stats::approxfun(score[o], isotonic$yf, method = "constant",
                                   rule = 2, ties = mean)

  venn_abers_probability <- predict(venn_abers(truth, score),
                                    new_score)$probability

  list(truth = data$assessment$truth,
       probability = list(Uncalibrated = new_score,
                          Platt = platt_probability,
                          Isotonic = isotonic_map(new_score),
                          `Venn-Abers` = venn_abers_probability))
}
result <- calibrate(data)

## ----scores-------------------------------------------------------------------
score_methods <- function(result) {
  t(sapply(result$probability, function(probability) {
    c(log_loss = log_loss(result$truth, probability),
      brier_score = brier_score(result$truth, probability),
      at_0_or_1 = sum(probability %in% c(0, 1)))
  }))
}
scores <- score_methods(result)
knitr::kable(scores, digits = 4)

## ----corp, fig.cap="CORP reliability diagrams on the assessment set."---------
old <- par(mfrow = c(2, 2))
curves <- list()
for (method in names(result$probability)) {
  curves[[method]] <- corp_plot(result$truth, result$probability[[method]],
                                seed = 1, main = method)
}
par(old)

## ----extremes-----------------------------------------------------------------
isotonic <- result$probability$Isotonic
extreme <- isotonic %in% c(0, 1)
table(probability = isotonic[extreme], event = result$truth[extreme])

## ----check-results, include=FALSE---------------------------------------------
# The statements about the results. Each tolerance turns a word such as
# "close" into a number.
local({
  # Data section: the misspecified scores rank correctly, but are too extreme
  # near x = 0 and not extreme enough for large |x|.
  x <- data$assessment$x
  score <- result$probability$Uncalibrated
  more_extreme <- abs(score - 0.5) > abs(plogis(x^3) - 0.5)
  stopifnot(identical(order(score), order(x)),
            all(more_extreme[abs(x) < 0.5]), !any(more_extreme[abs(x) > 1.5]))

  log_loss <- scores[, "log_loss"]
  brier <- scores[, "brier_score"]
  # Over the assessment observations: the share where the curve is outside the
  # band, and its mean distance from the diagonal.
  outside <- sapply(curves, function(curve) {
    off <- curve$estimate < curve$band_lower | curve$estimate > curve$band_upper
    weighted.mean(off %in% TRUE, curve$count)
  })
  distance <- sapply(curves, function(curve) {
    weighted.mean(abs(curve$estimate - curve$probability), curve$count)
  })
  # Miscalibration part of the Brier score.
  miscalibration <- sapply(result$probability, function(probability) {
    corp_decomposition_plot(result$truth, probability)$mcb
  })

  # Isotonic: few distinct values, some cases at 0 or 1 with the other outcome.
  stopifnot(length(unique(isotonic)) <= 15,
            any(isotonic[extreme] != result$truth[extreme]))

  # Uncalibrated: far from the diagonal, several crossings, outside the band.
  side <- sign(curves$Uncalibrated$estimate - curves$Uncalibrated$probability)
  stopifnot(distance[["Uncalibrated"]] > 0.05,
            sum(diff(side[side != 0]) != 0) >= 3,
            outside[["Uncalibrated"]] > 0.5)

  # Platt: hardly a change, no better Brier score.
  stopifnot(
    abs(log_loss[["Platt"]] - log_loss[["Uncalibrated"]]) < 0.005,
    abs(miscalibration[["Platt"]] - miscalibration[["Uncalibrated"]]) < 0.001,
    brier[["Platt"]] >= brier[["Uncalibrated"]]
  )

  # Isotonic: most miscalibration removed, low Brier score, places off the
  # band, infinite log loss.
  stopifnot(
    miscalibration[["Isotonic"]] < miscalibration[["Uncalibrated"]] / 2,
    brier[["Isotonic"]] < min(brier[c("Uncalibrated", "Platt")]),
    outside[["Isotonic"]] > 0.2,
    log_loss[["Isotonic"]] == Inf
  )

  # Venn-Abers: most miscalibration removed, about as close to the diagonal as
  # isotonic and also off the band, never 0 or 1, lowest log loss, Brier score
  # close to the isotonic one.
  stopifnot(
    miscalibration[["Venn-Abers"]] < miscalibration[["Uncalibrated"]] / 2,
    distance[["Venn-Abers"]] < 0.05,
    abs(distance[["Venn-Abers"]] - distance[["Isotonic"]]) < 0.01,
    outside[["Venn-Abers"]] > 0.2,
    scores["Venn-Abers", "at_0_or_1"] == 0,
    names(which.min(log_loss)) == "Venn-Abers",
    abs(brier[["Venn-Abers"]] - brier[["Isotonic"]]) < 0.001
  )
})

## ----contrast-----------------------------------------------------------------
contrast <- score_methods(calibrate(simulate(function(x) plogis(0.3 + 1.5 * x),
                                             seed = 49)))
knitr::kable(contrast, digits = 4)

## ----check-contrast, include=FALSE--------------------------------------------
# The statements above; "slightly" is less than 0.005 in both scores.
local({
  score <- contrast[, c("log_loss", "brier_score")]
  loss <- score["Venn-Abers", ] - score["Uncalibrated", ]
  stopifnot(apply(score, 2, which.min) == match("Platt", rownames(score)),
            loss > 0, loss < 0.005,
            contrast["Isotonic", "at_0_or_1"] > 0)
})

