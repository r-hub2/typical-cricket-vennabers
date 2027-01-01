# Never change the adjustments or learned engines of a supplied Tailor.
.configure_tailor_workflow <- function(workflow, method) {
  canonical <- if (method == "linear") tailor::tailor() |>
    tailor::adjust_numeric_calibration(method = method, smooth = FALSE) else
    tailor::tailor() |> tailor::adjust_probability_calibration(method = method, smooth = FALSE)
  post <- tryCatch(workflows::extract_postprocessor(workflow), error = function(e) NULL)
  if (is.null(post)) return(workflows::add_tailor(workflow, canonical))
  canonical <- .tailor_layout(canonical)
  post <- if (inherits(post, "tailor")) .tailor_layout(post)
  if (is.null(post) || length(post$adjustments) != 1L ||
      !identical(post$type, canonical$type) || !is.null(post$columns) || ncol(post$ptype)) {
    stop("Postprocessing requires exactly one untrained canonical Tailor ", method, " step with smooth=FALSE.", call. = FALSE)
  }
  step <- post$adjustments[[1L]]
  expected <- canonical$adjustments[[1L]]
  arguments <- .adjustment_arguments(step)
  canonical_order <- names(.adjustment_arguments(expected))
  if (!setequal(names(arguments), canonical_order)) {
    stop("Postprocessing Tailor arguments must be exactly method='", method, "', smooth=FALSE.", call. = FALSE)
  }
  # Normalize only a comparison copy; preserve the supplied Tailor unchanged.
  step$arguments <- arguments[canonical_order]
  if (!identical(step, expected)) stop("Postprocessing Tailor step must match the untrained canonical ", method, " step.", call. = FALSE)
  workflow
}

.tailor_input <- function(workflow, data, classes) {
  numeric <- is.null(classes)
  prediction <- stats::predict(workflow, data, type = if (numeric) "numeric" else "prob")
  if (numeric) {
    if (!is.data.frame(prediction) || !identical(names(prediction), ".pred") || nrow(prediction) != nrow(data)) {
      stop("Tailor numeric input requires one .pred value per row.", call. = FALSE)
    }
    prediction$.pred <- .validate_base_numeric(prediction$.pred, "Tailor numeric input", row.names(data))
  } else {
    prediction <- .validate_base_probabilities(prediction, nrow(data), classes, "Tailor input", row.names(data))
    prediction <- prediction[paste0(".pred_", classes)]
    prediction$.pred_class <- .class_decision(prediction, classes)
    prediction <- prediction[c(".pred_class", paste0(".pred_", classes))]
  }
  prediction
}

# The rank and coefficients P has learned. Stops unless exactly the requested
# method was learned and converged: Tailor itself accepts a failed fit.
.tailor_fit_info <- function(post, method, classes, size) {
  adjustments <- if (inherits(post, "tailor")) .tailor_layout(post)$adjustments
  if (length(adjustments) != 1L || !tailor::tailor_fully_trained(post)) {
    stop("P has no learned ", method, " state; failed fits and switches to none are not allowed.", call. = FALSE)
  }
  step <- adjustments[[1L]]
  fit <- .adjustment_fit(step)
  estimates <- if (inherits(fit, paste0("cal_estimate_", method))) .calibration_estimates(fit)
  if (!identical(.adjustment_arguments(step)$method, method) || length(estimates) != 1L || !is.list(estimates[[1L]])) {
    stop("P has no learned ", method, " state; failed fits, switches to none and an unsupported state of tailor ",
         utils::packageVersion("tailor"), " or probably ", utils::packageVersion("probably"),
         " are not allowed.", call. = FALSE)
  }
  estimate <- .calibration_model(estimates[[1L]])
  rank <- if (method == "linear") 2L else length(classes)
  if (!inherits(estimate, if (method == "multinomial") "multinom" else "glm") ||
      !identical(estimate$rank, rank) || size <= rank) {
    stop("P requires full design rank ", rank, " and more rows than rank.", call. = FALSE)
  }
  converged <- if (method == "multinomial") isTRUE(estimate$convergence == 0L) else isTRUE(estimate$converged)
  coefficients <- stats::coef(estimate)
  if (!converged || !length(coefficients) || !all(is.finite(coefficients))) {
    stop("P ", method, " fit did not converge to finite coefficients.", call. = FALSE)
  }
  list(rank = rank, coefficients = coefficients)
}

# `weights` belong to the rows of `data` (B); Tailor learns on P without weights.
.fit_tailor_workflow <- function(workflow, data, data_calibration, domain, method, context, weights = NULL) {
  post <- workflows::extract_postprocessor(workflow)
  base <- .fit_base_model(.without_postprocessor(workflow), data, NULL, weights)
  prediction <- .tailor_input(base, data_calibration, domain$classes)
  prediction[[domain$outcome]] <- data_calibration[[domain$outcome]]
  prediction <- prediction[.usable_P(prediction[startsWith(names(prediction), ".pred")], data_calibration, domain,
                                     paste0("tailor_", method)), , drop = FALSE]
  numeric <- is.null(domain$classes)
  fitted <- generics::fit(post, prediction, outcome = tidyselect::all_of(domain$outcome),
    estimate = tidyselect::all_of(if (numeric) ".pred" else ".pred_class"),
    probabilities = tidyselect::all_of(if (numeric) character() else paste0(".pred_", domain$classes)))
  info <- .tailor_fit_info(fitted, method, domain$classes, nrow(prediction))
  model <- structure(list(workflow = base, tailor = fitted, specification = post,
    method = method, classes = domain$classes, context = context), class = "vennabers_tailor_workflow")
  c(list(model = model), info)
}

#' @export
predict.vennabers_tailor_workflow <- function(object, new_data, type = if (is.null(object$classes)) "numeric" else "class", ...) {
  .validate_dots(...)
  numeric <- is.null(object$classes)
  .validate_choice(type, if (numeric) "numeric" else c("prob", "class"), "type")
  columns <- if (numeric) ".pred" else if (type == "class") ".pred_class" else paste0(".pred_", object$classes)
  if (!nrow(new_data)) {
    result <- if (numeric) data.frame(.pred = numeric()) else
      as.data.frame(stats::setNames(rep(list(numeric()), length(object$classes)), paste0(".pred_", object$classes)))
    if (!numeric) result$.pred_class <- factor(character(), levels = object$classes)
    return(tibble::as_tibble(result[columns]))
  }
  tryCatch({
    prediction <- .tailor_input(object$workflow, new_data, object$classes)
    # Tailor only sees rows with a base prediction; the others stay NA.
    usable <- !.missing_rows(prediction)
    filled <- prediction
    if (!any(usable)) return(filled[columns])
    prediction <- prediction[usable, , drop = FALSE]
    # probably expects a matrix, but nnet drops dimensions for one row. Pad
    # only the prediction batch; invoke the base workflow and Tailor once each.
    if (object$method == "multinomial" && nrow(prediction) == 1L) prediction <- prediction[c(1L, 1L), , drop = FALSE]
    result <- stats::predict(object$tailor, prediction)
    if (!is.data.frame(result) || nrow(result) != nrow(prediction)) {
      stop("Tailor output requires one prediction per input row.", call. = FALSE)
    }
    result <- result[seq_len(sum(usable)), , drop = FALSE]
    if (numeric) .validate_regression_vector(result$.pred, "Tailor numeric output") else
      .validate_base_probabilities(result[paste0(".pred_", object$classes)], sum(usable), object$classes, "Tailor output",
                                   row.names(new_data)[usable], missing_ok = FALSE)
    if (all(usable)) return(result[columns])
    filled <- filled[columns]
    filled[usable, ] <- result[columns]
    filled
  }, error = function(e) stop(object$context, ": ", conditionMessage(e), call. = FALSE))
}

#' @exportS3Method hardhat::extract_fit_engine
extract_fit_engine.vennabers_tailor_workflow <- function(x, ...) workflows::extract_fit_engine(x$workflow, ...)

#' @exportS3Method hardhat::extract_fit_parsnip
extract_fit_parsnip.vennabers_tailor_workflow <- function(x, ...) workflows::extract_fit_parsnip(x$workflow, ...)

#' @exportS3Method hardhat::extract_recipe
extract_recipe.vennabers_tailor_workflow <- function(x, ...) workflows::extract_recipe(x$workflow, ...)

#' @exportS3Method hardhat::extract_preprocessor
extract_preprocessor.vennabers_tailor_workflow <- function(x, ...) workflows::extract_preprocessor(x$workflow, ...)

#' @exportS3Method hardhat::extract_tailor
extract_tailor.vennabers_tailor_workflow <- function(x, ..., estimated = TRUE) {
  .validate_dots(...)
  if (!is.logical(estimated) || length(estimated) != 1L || is.na(estimated)) stop("`estimated` must be TRUE or FALSE.", call. = FALSE)
  if (estimated) x$tailor else x$specification
}

#' @exportS3Method hardhat::extract_postprocessor
extract_postprocessor.vennabers_tailor_workflow <- function(x, ..., estimated = FALSE) {
  extract_tailor.vennabers_tailor_workflow(x, ..., estimated = estimated)
}
