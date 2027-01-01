\name{model_adapter}
\alias{model_adapter}
\title{Own Fit and Predict Functions as a Workflow Model}
\description{Turn a pair of your own functions into an unfitted parsnip model
specification for \code{workflows} and \code{\link{calibrated_workflow}}. You
do not register a parsnip engine. The workflow keeps preprocessing, data
roles, calibration splits and calibration, and calls your functions on each
local training and prediction step.}
\usage{
model_adapter(mode, fit, predict)
}
\arguments{
\item{mode}{\code{"classification"} or \code{"regression"}.}
\item{fit}{A \code{function(x, y)} that trains a fresh model. \code{x} is a base
data frame of the predictors after the workflow's preprocessing, for the local
training rows only. \code{y} is the matching outcome: a factor with all stored
levels for classification, or a numeric vector for regression. Return any
object that holds everything \code{predict} needs. To use case weights, give
the function a third argument: \code{function(x, y, weights = NULL)}. See
\sQuote{Case weights}.}
\item{predict}{A \code{function(object, new_data)}. \code{object} is the value
returned by \code{fit}. \code{new_data} is a base data frame with the same
preprocessing applied. For classification, return a numeric matrix with one
column per level of \code{y}, named by the original class names. Binary
classification also needs both columns. Rows must keep the input order. Values
must be finite, in [0, 1] and sum to one within 1e-6 in every row. For
regression, return a plain numeric vector with one finite value per row.
Return \code{NA} for a row that the model cannot predict.}
}
\value{An unfitted \code{parsnip} model specification of class
\code{vennabers_adapter} with engine \code{"callbacks"}, or
\code{"callbacks_with_weights"} if \code{fit} has an argument \code{weights}.
Add it to a workflow
with \code{workflows::add_model()}. After fitting,
\code{workflows::extract_fit_engine()} returns a \code{vennabers_adapter_fit}
whose \code{state} element is the object your \code{fit} returned.}
\section{Lifecycle}{
Every local fit calls \code{fit} once, on the rows of that fit, after the
workflow learned its preprocessing on the same rows: each Inductive or Cross
source model, the full-model refit of \code{prediction_model = "full"}, and
each analysis set of an outer resample. Calibration rows never reach
\code{fit}. A fitted adapter workflow is an ordinary fitted workflow and can be
adopted frozen with \code{\link{calibrate_workflow}}.

Supported tasks are binary classification, shared multiclass OvO/OvR and
regression, with Inductive or Cross calibration, matched or full prediction
models and outer resampling. For shared multiclass, the callbacks must learn
and predict all local classes. Encodings and transformations belong in the
workflow; the adapter does not guess model-specific preprocessing.

The existing compositions work unchanged:
\itemize{
\item \code{model_training = "pairwise"}: a binary callback is fitted on each
class pair's rows, with \code{y} holding that pair's two original levels.
This does not make it a shared multiclass model.
\item \code{postprocessing}: \code{fit} learns on B only, for a holdout and for
every inner ensemble member; P and C never reach it. Sigmoid on
probabilities, Tailor logistic and multinomial on class probabilities, and
Tailor linear or numeric isotonic on regression predictions keep their task,
method and convergence rules.
\item \code{tuning}: Grid and Bayes searches tune calibration and declared
recipe parameters, each local search fitting fresh callbacks.
}

The callbacks receive no additional data or tuning parameters.
Bind fixed model options inside the functions. An adapter has no \code{tune()}
parameters: a search grid column for it is rejected, and so is
\code{update()} with any argument. \code{postprocessing$sigmoid_input = "glm_link"}
requires the native GLM engine, also when a callback calls \code{stats::glm()}.
}
\section{Case weights}{
Declare the weights as for every other engine, with
\code{workflows::add_case_weights()} on the calibrated workflow; see
\sQuote{Case weights} in \code{\link{calibrated_workflow}}. A \code{fit} with an
argument named \code{weights} then receives a plain numeric vector with one
weight per row of \code{x}, in each local fit the weights of its own rows.
Weights may be zero. The vector has no weight class, so it can go straight into
a model function. What the weights do is up to your function: the package cannot
check that it uses them.

A weighted \code{fit()} stops if \code{fit} has no argument \code{weights}, before
any callback runs. \code{...} does not count, because a function could take the
weights there without using them. The error comes at \code{fit()} and not from
\code{model_adapter()}, because the weights are declared later. In a workflow
without \code{calibrated_workflow()} parsnip stops instead, in its own words.

Without case weights \code{fit} is called with \code{x} and \code{y} only, so
\code{weights} needs a default such as \code{NULL} if the function should serve
both cases. A \code{function(x, y)} works as before.
}
\section{Predictions and errors}{
Class probability columns are aligned to the stored class order by name, never
by position, and returned as \code{.pred_<class>}. Class predictions of a plain
adapter workflow take the first maximum in level order. Calibrated workflows
apply their own class rules. Regression returns \code{.pred}. Empty
\code{new_data} returns an empty result without calling \code{predict}.

Malformed output is an error, never repaired: a non-matrix or unnamed result,
missing, duplicate or unknown class columns, a wrong row count, or invalid
probabilities. For regression, a matrix, a wrong length or infinite values
are errors. Invalid values name their rows. Rows with \code{NA} are missing
predictions, handled as in \sQuote{Missing and unusable inputs} of
\code{\link{calibrated_workflow}}. Errors from your functions start with
\code{model_adapter() `fit` callback:} or
\code{model_adapter() `predict` callback:}. Calibrated workflows add the fold
or refit, for example \code{Inductive1}, \code{Fold2} or \code{Full1}, and the
class pair (\code{pair_2 Fold1}) or inner postprocessing fold
(\code{Inductive1 / Fold2 sigmoid}).
}
\section{Reproducibility and saving}{
The local \code{seed} of \code{\link{calibrated_workflow}} also applies to
callbacks that use R's random number generator. Callbacks must seed other
native generators themselves.

A saved fit stores the functions themselves, not their names. To use it in a
fresh R process, define the functions in a factory that binds their helpers
and fixed settings locally, and call package functions as \code{pkg::fun}.
Values looked up later in the global environment, or state shared and changed
between fits, are not supported. Models whose state needs their own save and
restore procedure, such as external pointers, are not covered.
}
\examples{
packages <- c("parsnip", "workflows", "recipes", "rsample", "withr")
if (all(vapply(packages, requireNamespace, logical(1), quietly = TRUE))) {
  glm_adapter <- model_adapter("classification",
    fit = function(x, y) list(classes = levels(y),
      model = stats::glm(y ~ ., data = cbind(x, y = y), family = stats::binomial())),
    predict = function(object, new_data) {
      p <- stats::predict(object$model, new_data, type = "response")
      matrix(c(1 - p, p), ncol = 2L, dimnames = list(NULL, object$classes))
    })
  development <- data.frame(
    x = sin(1:80) + rep(c(1, 0, 0, 1), 20),
    truth = factor(rep(c("yes", "no", "no", "yes"), 20), levels = c("yes", "no"))
  )
  base <- workflows::workflow() |>
    workflows::add_formula(truth ~ x) |>
    workflows::add_model(glm_adapter)
  fitted <- generics::fit(calibrated_workflow(base, outcome = "truth", seed = 42), development)
  predict(fitted, data.frame(x = c(-0.5, 0.5)), type = "prob")
}
}
\seealso{\file{model-adapter.R} in \link{vennabers_examples} for GLM, multinomial
and linear regression adapters with saved fits, pairwise OvO, Sigmoid
postprocessing and a grid search.

\code{\link{calibrated_workflow}}, \code{\link{calibrate_workflow}},
\code{\link{workflow_training}}.
}
