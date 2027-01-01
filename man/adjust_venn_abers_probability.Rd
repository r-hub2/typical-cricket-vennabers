\name{adjust_venn_abers_probability}
\alias{adjust_venn_abers_probability}
\title{Calibrate Class Probabilities in a Tailor with Venn-Abers}
\description{
Adds an Inductive Venn-Abers calibrator to a \pkg{tailor} postprocessor, beside
tailor's own adjustments. It works wherever a tailor does: in a workflow with
\code{workflows::add_tailor()}, and in \pkg{tune} functions such as
\code{fit_resamples()}, \code{tune_grid()} and \code{last_fit()}. Its values are
identical to \code{\link{venn_abers}} on the same predictions.

A tailor sees predictions, never the model, so Cross calibration and a full
model are not possible here; use \code{\link{calibrated_workflow}} for them.
}
\usage{
adjust_venn_abers_probability(x, ..., method = "ovo", loss = "log",
  precision = NULL, bounds = FALSE)
}
\arguments{
\item{x}{A tailor, as \code{tailor::tailor()} returns it.}
\item{...}{Must be empty; the options need their full names.}
\item{method}{Exactly \code{"ovo"} (default) or \code{"ovr"}, for an outcome with
at least three classes. An explicit value stops the fit if the outcome is binary.}
\item{loss}{Exactly \code{"log"} (default) or \code{"brier"}, the rule that merges
the lower and upper Venn-Abers value into one probability; see
\code{\link{predict.venn_abers}}.}
\item{precision}{\code{NULL} (default) or one whole number: the decimal places to
which the probabilities of the calibration set are rounded, as in
\code{\link{venn_abers}}.}
\item{bounds}{\code{TRUE} adds the lower and upper Venn-Abers value of the event
as columns \code{.pred_va_lower} and \code{.pred_va_upper}, for a binary outcome
only. Read \sQuote{Bounds and tune} first.}
}
\value{
The tailor \code{x} with an untrained adjustment of class
\code{"venn_abers_probability_calibration"} at its end. After the fit, the tailor
replaces the class probabilities by the calibrated ones and sets the predicted
class anew: for a binary outcome the event at a probability of at least 0.5,
otherwise the first level among the highest probabilities. A row without a
prediction stays \code{NA}.
}
\details{
The event of a binary outcome is always its first factor level, as for
\code{tailor::adjust_probability_threshold()} and
\code{tailor::adjust_equivocal_zone()}. Both may follow this adjustment and then
act on the calibrated probabilities; before it they are an error.

The adjustment learns on the calibration set: the rows given to \code{fit()} as
\code{data_calibration}, which must not have trained the model. In resampling,
tune splits them off each analysis set itself. With ten folds that is a tenth of
the analysis set, about 9 \% of the data. The final fit can have a much larger
calibration set than the resamples that assess it. Every class must be observed
there if the outcome has three or more classes; a resample without one fails and
its note names the class. Rows without a prediction are dropped with a warning.

All calibrations of a tailor learn on the same rows, so a second one, before or
after this adjustment, is an error. To calibrate a postprocessed model, use
\code{\link{calibrated_workflow}(postprocessing = )}, which holds out separate
rows for each. \code{\link{calibrate_workflow}} refuses a workflow that already
contains this adjustment. A workflow made by \code{\link{calibrated_workflow}} is
calibrated already; adding this adjustment to it calibrates a second time, without
a message.

Calibration can make a good model worse, above all with a small calibration set.
Compare the calibrated with the uncalibrated model by a proper score, such as
\code{\link{log_loss}} or \code{\link{brier_score}}, on rows that trained neither.

The adjustment needs \pkg{tailor}, but not \pkg{probably}. A fitted workflow that
was saved with \code{saveRDS()} predicts in a new session in which only
\pkg{workflows} is attached; tailor and vennabers must be installed there.
}
\section{Case weights and sampling}{
Case weights of the workflow affect the model only. The adjustment never sees
them and learns unweighted; \code{print()} says so.

Every calibration row counts once. A table with one row per cell and a column of
counts therefore gives wrong probabilities, without an error: expand it to one row
per observation first. To oversample a rare class, use a step in the recipe of the
workflow, which leaves the calibration set as it is.

The calibrated probabilities refer to cases that are sampled like the calibration
rows, not to the population behind survey weights or a case-control design. Class
weights lose most of their effect on decisions at a probability of 0.5, because
the calibration restores the class frequencies of its rows. Use
\code{tailor::adjust_probability_threshold()} after this adjustment to find more
cases of a rare class.
}
\section{Bounds and tune}{
The bounds are two probabilities, one for each label the new case can have. They are
not a confidence interval.

tune 2.1.0 takes every column that starts with \code{.pred} for a class
probability when it summarizes predictions. With \code{bounds = TRUE},
\code{augment()} on the result of \code{last_fit()} or \code{fit_resamples()} and
\code{collect_predictions(summarize = TRUE)} therefore return wrong
probabilities and classes, without a warning. Correct are
\code{collect_metrics()}, \code{collect_predictions()} without \code{summarize},
and \code{augment()} on a fitted workflow. \code{predict()} on a workflow never
returns the bounds.
}
\section{Multiclass}{
The validity statement of Venn-Abers prediction holds for each binary subproblem,
not for the coupled or normalized class probabilities. The independent evidence
is weak, too: in the benchmark of Berta et al. (2026), one-vs-rest Venn-Abers
helped image classifiers, but did not improve multiclass models for tabular data
on average. One-vs-one was not part of it. Compare the calibrated with the
uncalibrated model by a proper score, such as \code{\link{log_loss}} or
\code{\link{brier_score}}, on rows that trained neither.
}
\references{
Berta, E., Holzmüller, D., Bach, F. and Jordan, M. I. (2026). CalArena: A
Large-Scale Post-Hoc Calibration Benchmark.
\doi{10.48550/arXiv.2605.30188}
}
\seealso{
\code{\link{adjust_venn_abers_numeric}} for numeric predictions,
\code{\link{cal_estimate_venn_abers}} for the same calibration in \pkg{probably},
\code{\link{calibrated_workflow}} and \code{\link{calibrate_workflow}} for
calibration outside a tailor, \code{\link{venn_abers}} for the calibrator itself,
and \code{vignette("method", package = "vennabers")} for the theory.
}
\examples{
packages <- c("tailor", "workflows", "parsnip")
if (all(vapply(packages, requireNamespace, logical(1), quietly = TRUE))) {
  set.seed(1)
  d <- data.frame(u = rnorm(300))
  d$truth <- factor(ifelse(runif(300) < plogis(2 * d$u), "yes", "no"), levels = c("yes", "no"))
  post <- tailor::tailor() |>
    adjust_venn_abers_probability(bounds = TRUE) |>
    tailor::adjust_probability_threshold(0.4)
  model <- workflows::workflow() |>
    workflows::add_formula(truth ~ u) |>
    workflows::add_model(parsnip::logistic_reg()) |>
    workflows::add_tailor(post)
  fitted <- generics::fit(model, d[1:150, ], data_calibration = d[151:250, ])
  predict(fitted, d[251:255, ], type = "prob")
  generics::augment(fitted, d[251:255, ])
}
}
