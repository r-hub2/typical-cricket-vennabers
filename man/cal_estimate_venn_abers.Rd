\name{cal_estimate_venn_abers}
\alias{cal_estimate_venn_abers}
\title{Calibrate a Data Frame of Predictions with Venn-Abers for probably}
\description{
Learns an Inductive Venn-Abers calibration from a data frame of predictions,
beside the \code{cal_estimate_*()} functions of \pkg{probably}.
\code{probably::cal_apply()} applies it to new predictions. It covers binary and
multiclass outcomes (one-vs-one and one-vs-rest) and regression.

The values are identical to \code{\link{venn_abers}} and
\code{\link{venn_abers_regression}} on the same predictions, and to the steps
\code{\link{adjust_venn_abers_probability}} and
\code{\link{adjust_venn_abers_numeric}} of a tailor.
}
\usage{
cal_estimate_venn_abers(.data, truth = NULL, estimate = NULL, ...,
  method = "ovo", loss = "log", precision = NULL, bounds = FALSE,
  m = 1, epsilon = NULL)
}
\arguments{
\item{.data}{A data frame with the outcome and the predictions of the
calibration set: rows that did not train the model. Grouped data, tune results
and predictions of several configurations (\code{.config}) are an error; see
\sQuote{Details}.}
\item{truth}{The column of the outcome, selected as in \pkg{tidyselect}. A factor
gives a calibration of class probabilities, a numeric column one of numeric
predictions.}
\item{estimate}{The columns of the predictions, selected as in \pkg{tidyselect}:
one probability column per class, or one numeric prediction. Selected columns
that are not numeric do not count. Columns called \code{.pred_<class>} or
\code{<class>} are matched to the classes by name, others in the order of the
factor levels. The default takes the columns \code{.pred_<class>} of all classes,
or \code{.pred}.}
\item{...}{Must be empty; the options need their full names.}
\item{method}{Exactly \code{"ovo"} (default) or \code{"ovr"}, for an outcome with
at least three classes. An explicit value is an error if the outcome is binary.}
\item{loss}{Exactly \code{"log"} (default) or \code{"brier"}, the rule that merges
the lower and upper Venn-Abers value into one probability; see
\code{\link{predict.venn_abers}}.}
\item{precision}{\code{NULL} (default) or one whole number: the decimal places to
which the probabilities of the calibration set are rounded, as in
\code{\link{venn_abers}}.}
\item{bounds}{\code{TRUE} makes \code{cal_apply()} add the lower and upper
Venn-Abers value of the event as columns \code{.pred_va_lower} and
\code{.pred_va_upper}, for a binary outcome only. They are two probabilities, one for
each label the new case can have, and not a confidence interval.}
\item{m, epsilon}{The moderation of \code{\link{venn_abers_regression}}, for a
numeric outcome only: \code{m} is one whole number with
\eqn{1 \le m \le \lfloor(k-1)/2\rfloor} for \eqn{k} calibration rows, default 1.
Alternatively, \code{epsilon} is one number strictly between 0 and 1 and gives
\eqn{m=\lfloor\epsilon(k+1)/2\rfloor}. Supplying both is an error.}
}
\value{
A calibration of class \code{"cal_estimate_venn_abers"}, which is also a
\code{"cal_object"} of \pkg{probably}. \code{probably::cal_apply(new, object)}
returns the data frame \code{new} with calibrated predictions in the same
columns. For a numeric outcome it always adds the lower and upper bound of the
prediction as columns \code{.pred_va_lower} and \code{.pred_va_upper}. A row
without a prediction stays \code{NA}. \code{print()} shows the method, the number
of rows it has learned from and the columns.
}
\details{
The event of a binary outcome is always its first factor level.

\code{cal_apply()} changes the predicted class only if \code{pred_class} names its
column, for example \code{pred_class = .pred_class}. This holds for every
calibration of \pkg{probably}.

An option that applies only to the other kind of outcome is an error, not
ignored. Every class must be observed in \code{.data} if the outcome has three or
more classes; a numeric outcome needs at least three rows. Rows without a
prediction are dropped with a warning.

One calibration learns from all rows of \code{.data}. There is no \code{.by}: call
the function for the rows of each group. For tune results, pass the data frame
that \code{tune::collect_predictions()} returns, with the rows of one
\code{.config}. \code{probably::cal_validate_*()} accepts only the calibrations of
\pkg{probably} itself.

The bounds of a numeric prediction concern a regularized conditional expectation.
They are not confidence or prediction intervals for individual outcomes; see
\code{\link{venn_abers_regression}}.

Calibration can make a good model worse, above all with a small calibration set.
Compare the calibrated with the uncalibrated model by a proper score, such as
\code{\link{log_loss}} or \code{\link{brier_score}}, or by the mean squared error,
on rows that trained neither.

The function needs \pkg{probably}, but not \pkg{tailor}. A calibration that was
saved with \code{saveRDS()} works in a new session in which only \pkg{probably} is
attached; vennabers must be installed there.
}
\section{Case weights and sampling}{
The calibration learns unweighted, which \code{print()} says: a data frame of
predictions does not show whether the model was fitted with case weights.

Every calibration row counts once. A table with one row per cell and a column of
counts therefore gives wrong predictions, without an error: expand it to one row
per observation first. Do not oversample a class in \code{.data} either.

The calibrated predictions refer to cases that are sampled like the calibration
rows, not to the population behind survey weights or a case-control design. Class
weights lose most of their effect on decisions at a probability of 0.5, because
the calibration restores the class frequencies of its rows. Use a smaller
threshold to find more cases of a rare class.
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
\code{\link{adjust_venn_abers_probability}} and
\code{\link{adjust_venn_abers_numeric}} for the same calibrations in a tailor,
\code{\link{calibrated_workflow}} and \code{\link{calibrate_workflow}} for
calibration in a workflow, \code{\link{venn_abers}} and
\code{\link{venn_abers_regression}} for the calibrators themselves, and
\code{vignette("method", package = "vennabers")} for the theory.
}
\examples{
packages <- c("probably", "rlang", "tibble", "tidyselect")
if (all(vapply(packages, requireNamespace, logical(1), quietly = TRUE))) {
  set.seed(1)
  u <- rnorm(300)
  score <- plogis(3 * u)
  d <- data.frame(
    truth = factor(ifelse(runif(300) < plogis(u), "yes", "no"), levels = c("yes", "no")),
    .pred_yes = score, .pred_no = 1 - score,
    .pred_class = factor(ifelse(score >= 0.5, "yes", "no"), levels = c("yes", "no")))
  calibration <- cal_estimate_venn_abers(d[1:200, ], truth, bounds = TRUE)
  calibration
  calibrated <- probably::cal_apply(d[201:300, ], calibration, pred_class = .pred_class)
  head(calibrated)

  # A numeric outcome selects Venn-Abers regression.
  r <- data.frame(y = exp(u) + rnorm(300, sd = 0.3), .pred = 1 + u)
  calibration <- cal_estimate_venn_abers(r[1:200, ], y, epsilon = 0.1)
  head(probably::cal_apply(r[201:300, ], calibration))
}
}
