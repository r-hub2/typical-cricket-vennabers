# Venn-Abers as a step of a tailor (ADR 0003). The step sees predictions and the
# outcome, never the model: it is Inductive, and its calibration set C is the
# `data_calibration` of a workflow fit or the rows tune holds back.

# The class of each step and the function that adds it.
.venn_abers_steps <- c(venn_abers_probability_calibration = "adjust_venn_abers_probability()",
                       venn_abers_numeric_calibration = "adjust_venn_abers_numeric()")

#' @export
adjust_venn_abers_probability <- function(x, ..., method = "ovo", loss = "log", precision = NULL, bounds = FALSE) {
  .validate_dots(...)
  .require_optional(.tailor_versions["tailor"], "adjust_venn_abers_probability()")
  if (!inherits(x, "tailor")) stop("`x` must be a tailor, as tailor::tailor() returns it.", call. = FALSE)
  .validate_choice(method, c("ovo", "ovr"), "method")
  .validate_choice(loss, c("log", "brier"), "loss")
  .validate_precision(precision)
  if (!isTRUE(bounds) && !isFALSE(bounds)) stop("`bounds` must be TRUE or FALSE.", call. = FALSE)
  layout <- .tailor_layout(x)
  if (layout$type == "regression") {
    stop("adjust_venn_abers_probability() calibrates class probabilities, but the tailor already adjusts numeric predictions.",
         call. = FALSE)
  }
  .refuse_second_calibration(layout$adjustments, "venn_abers_probability_calibration", 0L)
  if (any(vapply(layout$adjustments, .adjustment_output, "") == "class")) {
    stop("Add adjust_venn_abers_probability() before adjust_probability_threshold() and adjust_equivocal_zone(), ",
         "which act on its probabilities.", call. = FALSE)
  }
  # The outcome is unknown until the fit, so only an explicit method is stored.
  arguments <- list(method = if (!missing(method)) method, loss = loss, precision = precision, bounds = bounds)
  # tune 2.1.0 predicts the class, which every tailor needs, for a metric set of
  # probability metrics only if a step declares "everything" as its input.
  step <- .new_adjustment("venn_abers_probability_calibration", inputs = "everything",
                          outputs = "probability_class", arguments = arguments)
  .append_adjustment(x, step, "binary")
}

#' @exportS3Method generics::fit
fit.venn_abers_probability_calibration <- function(object, data, tailor = NULL, ...) {
  # tailor adds a calibration behind this step without asking it.
  .refuse_second_calibration(.tailor_layout(tailor)$adjustments, class(object)[1L], 1L)
  columns <- .tailor_columns(tailor)
  classes <- .validate_truth(data[[columns$outcome]], columns$outcome, "multiclass", "classification")
  probabilities <- .named_class_columns(columns$probabilities, classes)
  if (is.null(probabilities)) .stop_class_columns(columns$probabilities, classes)
  calibrator <- .learn_probabilities(data, columns$outcome, probabilities, .adjustment_arguments(object))
  .trained_adjustment(object, list(fit = calibrator, probabilities = probabilities,
                                   namespaces = .component_namespaces(tailor::tailor)))
}

#' @export
predict.venn_abers_probability_calibration <- function(object, new_data, tailor, ...) {
  probabilities <- .adjustment_results(object)$probabilities
  new_data <- .calibrate_probabilities(new_data, .adjustment_fit(object), probabilities, .adjustment_arguments(object))
  estimate <- .tailor_columns(tailor)$estimate
  new_data[[estimate]] <- .decide_class(new_data, probabilities, ordered = is.ordered(new_data[[estimate]]))
  new_data
}

# message(), not cat(): workflows collects the messages of a tailor it prints.
#' @export
print.venn_abers_probability_calibration <- function(x, ...) {
  message("* Calibrate classification probabilities with Venn-Abers (Inductive, unweighted).",
          if (.adjustment_trained(x)) " [trained]")
  invisible(x)
}

# tune and workflows load these packages before they fit or predict.
#' @exportS3Method generics::required_pkgs
required_pkgs.venn_abers_probability_calibration <- function(x, ...) c("tailor", "vennabers")

# Nothing to tune; a tailor without steps shows the empty table tailor expects.
#' @exportS3Method generics::tunable
tunable.venn_abers_probability_calibration <- function(x, ...) generics::tunable(tailor::tailor())

#' @export
adjust_venn_abers_numeric <- function(x, ..., m = 1, epsilon = NULL) {
  .validate_dots(...)
  .require_optional(.tailor_versions["tailor"], "adjust_venn_abers_numeric()")
  if (!inherits(x, "tailor")) stop("`x` must be a tailor, as tailor::tailor() returns it.", call. = FALSE)
  # As in venn_abers_regression(), an explicit option counts as given even when NULL.
  given <- c(m = !missing(m), epsilon = !missing(epsilon))
  .validate_moderation(m, epsilon, given)
  layout <- .tailor_layout(x)
  if (layout$type %in% c("binary", "multiclass")) {
    stop("adjust_venn_abers_numeric() calibrates numeric predictions, but the tailor already adjusts class predictions.",
         call. = FALSE)
  }
  .refuse_second_calibration(layout$adjustments, "venn_abers_numeric_calibration", 0L)
  if (any(vapply(layout$adjustments, .adjustment_output, "") == "numeric")) {
    stop("Add adjust_venn_abers_numeric() before adjust_numeric_range(), which limits its predictions.", call. = FALSE)
  }
  arguments <- list(m = if (given[["m"]]) m, epsilon = if (given[["epsilon"]]) epsilon)
  step <- .new_adjustment("venn_abers_numeric_calibration", inputs = "numeric", outputs = "numeric", arguments = arguments)
  .append_adjustment(x, step, "regression")
}

#' @exportS3Method generics::fit
fit.venn_abers_numeric_calibration <- function(object, data, tailor = NULL, ...) {
  .refuse_second_calibration(.tailor_layout(tailor)$adjustments, class(object)[1L], 1L)
  columns <- .tailor_columns(tailor)
  .validate_truth(data[[columns$outcome]], columns$outcome, mode = "regression")
  calibrator <- .learn_numbers(data, columns$outcome, columns$estimate, .adjustment_arguments(object))
  .trained_adjustment(object, list(fit = calibrator, namespaces = .component_namespaces(tailor::tailor)))
}

#' @export
predict.venn_abers_numeric_calibration <- function(object, new_data, tailor, ...) {
  .calibrate_numbers(new_data, .adjustment_fit(object), .tailor_columns(tailor)$estimate)
}

#' @export
print.venn_abers_numeric_calibration <- function(x, ...) {
  message("* Calibrate numeric predictions with Venn-Abers (Inductive, unweighted).",
          if (.adjustment_trained(x)) " [trained]")
  invisible(x)
}

#' @exportS3Method generics::required_pkgs
required_pkgs.venn_abers_numeric_calibration <- function(x, ...) c("tailor", "vennabers")

#' @exportS3Method generics::tunable
tunable.venn_abers_numeric_calibration <- function(x, ...) generics::tunable(tailor::tailor())

# All calibrations of a tailor learn on the same rows, so C would not be held
# out for the second one. `kind` is the class of the step that asks, `allowed`
# counts it.
.refuse_second_calibration <- function(adjustments, kind, allowed) {
  kinds <- vapply(adjustments, function(step) class(step)[1L], "")
  # tailor recognizes calibrations by the same ending.
  if (sum(endsWith(kinds, "calibration")) <= allowed) return(invisible())
  stop("A tailor with ", .venn_abers_steps[[kind]], " cannot hold a second calibration: both would learn on the same rows. ",
       "To calibrate a postprocessed model, use calibrated_workflow(postprocessing = ), which holds out separate rows.",
       call. = FALSE)
}
