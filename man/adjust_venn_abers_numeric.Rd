\name{adjust_venn_abers_numeric}
\alias{adjust_venn_abers_numeric}
\title{Calibrate Numeric Predictions in a Tailor with Venn-Abers}
\description{
Adds an Inductive Venn-Abers regressor (IVAR) to a \pkg{tailor} postprocessor,
beside tailor's own adjustments. It works wherever a tailor does: in a workflow
with \code{workflows::add_tailor()}, and in \pkg{tune} functions such as
\code{fit_resamples()}, \code{tune_grid()} and \code{last_fit()}. Its values are
identical to \code{\link{venn_abers_regression}} on the same predictions.

A tailor sees predictions, never the model, so Cross calibration and a full
model are not possible here; use \code{\link{calibrated_workflow}} for them.
}
\usage{
adjust_venn_abers_numeric(x, ..., m = 1, epsilon = NULL)
}
\arguments{
\item{x}{A tailor, as \code{tailor::tailor()} returns it.}
\item{...}{Must be empty; the options need their full names.}
\item{m}{One whole number, the moderation of \code{\link{venn_abers_regression}},
with \eqn{1 \le m \le \lfloor(k-1)/2\rfloor} for \eqn{k} calibration rows. The
default is 1. The upper limit is checked at the fit, when \eqn{k} is known.}
\item{epsilon}{Alternatively, one number strictly between 0 and 1. The fit then
uses \eqn{m=\lfloor\epsilon(k+1)/2\rfloor}. Supplying both \code{m} and
\code{epsilon} is an error.}
}
\value{
The tailor \code{x} with an untrained adjustment of class
\code{"venn_abers_numeric_calibration"} at its end. After the fit, the tailor
replaces the numeric prediction by the calibrated one and always adds its lower
and upper bound as columns \code{.pred_va_lower} and \code{.pred_va_upper}. A row
without a prediction stays \code{NA} in all three.
}
\details{
The bounds concern a regularized conditional expectation. They are not confidence
or prediction intervals for individual outcomes; see
\code{\link{venn_abers_regression}}.

\code{augment()} and \code{collect_predictions()}, also with
\code{summarize = TRUE}, return the bounds beside the prediction. If a row was
predicted several times, its summary holds the means. \code{predict()} on a
workflow returns only \code{.pred}.

The adjustment learns on the calibration set: the rows given to \code{fit()} as
\code{data_calibration}, which must not have trained the model. In resampling,
tune splits them off each analysis set itself. With ten folds that is a tenth of
the analysis set, about 9 \% of the data. The final fit can have a much larger
calibration set than the resamples that assess it. A fixed \code{m} moderates a
small calibration set more than a large one; \code{epsilon} keeps the level about
the same. At least three calibration rows are needed. Rows without a prediction
are dropped with a warning.

\code{tailor::adjust_numeric_range()} may follow this adjustment; before it, it is
an error. It limits the prediction and leaves the bounds unchanged, so a limited
prediction can lie outside them and the bounds can lie outside the range.

All calibrations of a tailor learn on the same rows, so a second one, before or
after this adjustment, is an error. To calibrate a postprocessed model, use
\code{\link{calibrated_workflow}(postprocessing = )}, which holds out separate
rows for each. \code{\link{calibrate_workflow}} refuses a workflow that already
contains this adjustment. A workflow made by \code{\link{calibrated_workflow}} is
calibrated already; adding this adjustment to it calibrates a second time, without
a message.

Calibration can make a good model worse, above all with a small calibration set.
Compare the calibrated with the uncalibrated model by the mean squared error, on
rows that trained neither.

If the new data contain the outcome, \code{augment()} on a fitted workflow also
returns \code{.resid}. In workflows 1.3.0 this is the residual of the model
before any adjustment of a tailor, not of the calibrated prediction. Subtract
\code{.pred} from the outcome instead.

The adjustment needs \pkg{tailor}, but not \pkg{probably}. A fitted workflow that
was saved with \code{saveRDS()} predicts in a new session in which only
\pkg{workflows} is attached; tailor and vennabers must be installed there.
}
\section{Case weights and sampling}{
Case weights of the workflow affect the model only. The adjustment never sees
them and learns unweighted; \code{print()} says so.

Every calibration row counts once. A table with one row per cell and a column of
counts therefore gives wrong predictions, without an error: expand it to one row
per observation first.

The calibrated predictions refer to cases that are sampled like the calibration
rows, not to the population behind survey weights.
}
\seealso{
\code{\link{adjust_venn_abers_probability}} for class probabilities,
\code{\link{cal_estimate_venn_abers}} for the same calibration in \pkg{probably},
\code{\link{calibrated_workflow}} and \code{\link{calibrate_workflow}} for
calibration outside a tailor, \code{\link{venn_abers_regression}} for the
calibrator itself, and \code{vignette("method", package = "vennabers")} for the
theory.
}
\examples{
packages <- c("tailor", "probably", "workflows", "parsnip")
if (all(vapply(packages, requireNamespace, logical(1), quietly = TRUE))) {
  set.seed(1)
  d <- data.frame(u = rnorm(300))
  d$y <- exp(d$u) + rnorm(300, sd = 0.3)
  post <- tailor::tailor() |>
    adjust_venn_abers_numeric(epsilon = 0.1) |>
    tailor::adjust_numeric_range(lower_limit = 0)
  model <- workflows::workflow() |>
    workflows::add_formula(y ~ u) |>
    workflows::add_model(parsnip::linear_reg()) |>
    workflows::add_tailor(post)
  fitted <- generics::fit(model, d[1:150, ], data_calibration = d[151:250, ])
  predict(fitted, d[251:255, ])
  generics::augment(fitted, d[251:255, "u", drop = FALSE])
}
}
