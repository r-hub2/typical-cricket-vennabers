# `sources` maps every fold slot to the model it predicts with, so full-model
# reuse is just a repeated lookup instead of a `full` branch.
.source_predictions <- function(models, sources, new_data, predict_one, empty_one) {
  by_model <- lapply(names(models), function(id) {
    if (nrow(new_data)) predict_one(models[[id]], id) else empty_one()
  })
  names(by_model) <- names(models)
  stats::setNames(by_model[sources], names(sources))
}

.base_probability <- function(model, data, classes, event, id = "Inductive1") {
  p <- tryCatch(stats::predict(model, data, type = "prob"),
                error = function(e) stop(id, " base workflow probability prediction for original classes ",
                  paste(sQuote(classes), collapse = ", "), " and input columns ",
                  paste(sQuote(names(data)), collapse = ", "), ": ", conditionMessage(e), call. = FALSE))
  p <- .validate_base_probabilities(p, nrow(data), classes, id, row.names(data))
  if (!is.null(event)) return(as.double(p[[paste0(".pred_", event)]]))
  p <- as.matrix(p[paste0(".pred_", classes)])
  colnames(p) <- classes
  # The matrix core normalizes once; repeating it can perturb tied scores.
  p
}

# Rows without a usable base value: an NA predictor or a novel level that the
# engine turned into NA. NaN counts too, since R does not guarantee which of the
# two an arithmetic on NA returns.
.missing_rows <- function(p) if (is.null(dim(p))) is.na(p) else rowSums(is.na(p)) > 0

.row_list <- function(rows, shown = 5L) {
  paste0(if (length(rows) == 1L) "row " else "rows ", paste(utils::head(rows, shown), collapse = ", "),
         if (length(rows) > shown) paste(" and", length(rows) - shown, "more"))
}

# Numbers of an engine without the attributes it puts on them: predict.glm()
# marks the doubtful rows of a rank-deficient fit in "non-estim". Classed values
# and matrices are no plain numbers and stay as they are for the caller's check.
.plain_values <- function(x) if (is.object(x) || !is.null(dim(x)) || is.vector(x)) x else as.vector(x)

# Returns `p` with every missing row set to NA in all columns; any other invalid
# value stops and names its rows. `rows` labels them.
.validate_base_probabilities <- function(p, n, classes, id, rows = seq_len(n), missing_ok = TRUE) {
  .validate_names(names(p), paste(id, "base probability column"))
  expected <- paste0(".pred_", classes)
  if (is.data.frame(p) && nrow(p) != n) {
    stop(id, " base workflow probability prediction returned ", nrow(p),
         " rows for ", n, " input rows.", call. = FALSE)
  }
  if (is.data.frame(p)) p[] <- lapply(p, .plain_values)
  requirement <- paste0(id, " base workflow must return finite probabilities for original classes ",
    paste(sQuote(classes), collapse = ", "), " in columns ", paste(sQuote(expected), collapse = ", "))
  if (!is.data.frame(p) || !setequal(names(p), expected) ||
      !all(vapply(p, function(x) is.vector(x) && (is.numeric(x) || all(is.na(x))), logical(1)))) {
    stop(requirement, ".", call. = FALSE)
  }
  missing <- .missing_rows(p)
  bad <- .invalid_probability_rows(p) | (missing & !missing_ok)
  if (any(bad)) {
    stop(requirement, "; ", .row_list(rows[bad]),
         " outside [0, 1], nonfinite or not summing to 1.", call. = FALSE)
  }
  if (any(missing)) p[missing, ] <- NA_real_
  p
}

.invalid_probability_rows <- function(p) {
  p <- as.matrix(p)
  !.missing_rows(p) & (rowSums(!is.finite(p) | p < 0 | p > 1) > 0 | !.is_unit_total(.row_totals(p)))
}

.base_numeric <- function(model, data, id) {
  p <- tryCatch(stats::predict(model, data, type = "numeric"),
                error = function(e) stop(id, " base workflow numeric prediction: ", conditionMessage(e), call. = FALSE))
  if (!is.data.frame(p) || !identical(names(p), ".pred") || nrow(p) != nrow(data)) {
    stop(id, " base workflow must return one .pred column with one value per row.", call. = FALSE)
  }
  .validate_base_numeric(p$.pred, paste(id, "base regression prediction"), row.names(data))
}

# Missing values pass; infinite ones stop and name their rows.
.validate_base_numeric <- function(x, label, rows = seq_along(x)) {
  x <- .plain_values(x)
  if (!is.vector(x) || !(is.numeric(x) || is.logical(x) && all(is.na(x)))) {
    stop("`", label, "` must be a numeric vector of finite values.", call. = FALSE)
  }
  bad <- is.infinite(x)
  if (any(bad)) {
    stop("`", label, "` must be a numeric vector of finite values; ", .row_list(rows[bad]), " infinite.", call. = FALSE)
  }
  as.double(x)
}

# The rows a calibrator or postprocessor can learn from. `rows` labels the
# predictions; without any usable row there is nothing to learn.
.usable_rows <- function(p, label, role = "calibration") {
  usable <- !.missing_rows(p)
  if (length(usable) && !any(usable)) {
    stop(label, " base workflow returned a missing prediction for all ", length(usable), " ", role, " rows. ",
         .missing_cause, call. = FALSE)
  }
  usable
}

.missing_cause <- paste("Usual causes are missing predictor values and factor levels absent from the training rows;",
                        "impute them in the base workflow's recipe or remove the rows.")

.warn_dropped <- function(rows, total, role = "calibration", label = NULL) {
  rows <- sort(utils::type.convert(as.character(rows), as.is = TRUE))
  warning(if (!is.null(label)) paste0(label, ": "), "Dropped ", length(rows), " of ", total, " ", role,
          " rows with a missing base prediction (", .row_list(rows), "). ", .missing_cause, call. = FALSE)
}

.integration_prediction <- function(object, new_data, include_details = FALSE) {
  requested <- object$parameters$requested
  post <- requested$postprocessing
  if (!is.null(post) && post$method %in% c("tailor_logistic", "tailor_multinomial", "tailor_linear") &&
      !requireNamespace("tailor", quietly = TRUE)) {
    stop("Postprocessing prediction requires optional package 'tailor'.", call. = FALSE)
  }
  if (inherits(object, "vennabers_frozen")) .load_frozen_tailor(object$models[[1L]], "Frozen workflow prediction")
  pairwise <- identical(requested$model_training, "pairwise")
  if (pairwise) .validate_pair_components(object)
  parts <- lapply(.fit_components(object), function(part) .predict_component(object, part, new_data, include_details))
  result <- if (pairwise) .couple_pairs(object, parts) else parts[[1L]]
  if (include_details) result$details <- tibble::as_tibble(result$details)
  result
}

# The read-side view of a fit as its components, matching .fit_domains(): a
# shared fit is its own single component, a pairwise fit stores one per class
# pair. Both shapes are saved since v0.9.0.
.fit_components <- function(state) {
  if (identical(state$parameters$requested$model_training, "pairwise")) state$pair_models else list(state)
}

# One component's calibrated prediction from its own source models; a pair
# component is binary over its two classes and checks each model's pair.
.predict_component <- function(object, part, new_data, include_details) {
  requested <- object$parameters$requested
  # Errors name rows by their position in `new_data`.
  attr(new_data, "row.names") <- .set_row_names(nrow(new_data))
  pair <- !is.null(part$pair_id)
  task <- if (pair) .binary_task() else .task_for(requested)
  classes <- part$class_levels
  event <- part$event_class
  p <- .source_predictions(part$models, part$sources, new_data, function(model, id) {
    if (pair) .validate_pair_model(model, classes, .domain_label(part, id))
    task$pred(model, new_data, .domain_label(part, id), classes, event)
  }, function() task$empty(classes))
  # A row missing from any source has no calibrated value. It is scored on a
  # valid placeholder, so shapes and all other rows are untouched, then blanked.
  missing <- Reduce(`|`, lapply(p, .missing_rows))
  if (any(missing)) p <- lapply(p, function(x) {
    if (is.matrix(x)) x[missing, ] <- 1 / ncol(x) else x[missing] <- .5
    x
  })
  result <- task$predict(part$calibrator, p, include_details, classes, event, object$loss)
  if (any(missing)) result <- .blank_rows(result, which(missing))
  if (!include_details) return(result)
  details <- result$details
  if (!is.null(requested$model_training)) {
    details$model_training <- rep(requested$model_training, nrow(details))
  }
  mode <- requested$prediction_model
  if (!is.null(mode)) {
    details$prediction_model <- rep(mode, nrow(details))
    details$model_source <- unname(part$sources[details$fold])
    if (!is.null(result$aggregate)) {
      result$aggregate$prediction_model <- rep(mode, nrow(new_data))
      result$aggregate$model_source <- rep(list(names(part$models)), nrow(new_data))
    }
  }
  result$details <- if (pair) .pair_details(part, details, mode) else details
  result
}

.blank_rows <- function(result, rows) {
  result$prediction[rows, ] <- NA_real_
  for (table in intersect(c("details", "aggregate"), names(result))) {
    values <- intersect(c("prediction", "lower", "upper", "probability"), names(result[[table]]))
    result[[table]][result[[table]]$row %in% rows, values] <- NA_real_
  }
  result
}

#' @export
print.vennabers_fit <- function(x, ...) {
  settings <- x$parameters$requested
  cat("Venn-Abers", settings$method, "calibrated predictor\n")
  if (!is.null(settings$model_training)) cat("Model training:", settings$model_training, "\n")
  if (!is.null(settings$prediction_model)) {
    cat("Prediction model:", settings$prediction_model,
        if (settings$prediction_model == "full") "(full-model transfer)" else "", "\n")
  }
  components <- .fit_components(x)
  source_fits <- sum(vapply(components, function(part) {
    if (is.null(part$postprocessing)) length(part$folds) + as.integer(identical(settings$prediction_model, "full")) else
      sum(vapply(part$postprocessing, `[[`, 1L, "observed_base_fits"))
  }, 1L))
  retained <- sum(vapply(components, function(part) sum(vapply(part$models, function(model) {
    if (inherits(model, "vennabers_ensemble")) length(model$models) else 1L
  }, 1L)), 1L))
  calibration_rows <- sum(vapply(components, function(part) {
    sum(vapply(part$calibration, function(values) length(values$row), 1L))
  }, 0))
  cat("Base fits:", source_fits, "\n")
  cat("Models per nonempty prediction:", retained, "\n")
  cat("Stored calibration rows:", calibration_rows, "(held-out truth and model predictions)\n")
  if (!is.null(x$case_weights)) {
    cat("case weights: model fits only; calibrated for rows as sampled\n")
    cat("Calibration rows with case weight zero:", x$case_weights$zero_calibration_rows, "\n")
  }
  # Only size-requested plans store U; older fits and calibration_prop plans have none.
  for (part in components) {
    sized <- part$folds$Inductive1
    if (!is.null(sized$unassigned)) {
      cat(c(part$pair_id, "Inductive rows: training"), length(sized$analysis), "| calibration", length(sized$assessment),
          "| unassigned", length(sized$unassigned), "\n")
    }
  }
  for (part in components) for (fold in names(part$sources)) {
    cat(" ", part$pair_id, fold, "->", part$pair_id, part$sources[[fold]], "\n")
  }
  invisible(x)
}

# A fit's predictions in parsnip's shape: `.pred` for regression, otherwise
# one `.pred_<class>` column per stored class in their order.
.predict_fit <- function(object, new_data) UseMethod(".predict_fit")

.predict_fit.vennabers_fit <- function(object, new_data) .integration_prediction(object, new_data)$prediction

#' @export
predict_vennabers_numeric <- function(object, new_data) .predict_fit(object, new_data)$.pred

#' @export
predict_vennabers_prob <- function(object, new_data) .predict_fit(object, new_data)

#' @export
predict_vennabers_class <- function(object, new_data) {
  .class_decision(.predict_fit(object, new_data), object$class_levels, object$event_class)
}

#' @export
predict._vennabers_fit <- function(object, new_data, type = NULL, opts = list(), ..., loss = NULL) {
  .validate_dots(...)
  if (!is.null(object$fit$schema)) .schema_encoded_data(new_data, object$fit$schema)
  if (!missing(loss)) object$fit <- .with_loss(object$fit, loss)
  if (!is.null(type)) .validate_choice(type,
    if (object$fit$parameters$requested$mode == "regression") "numeric" else c("prob", "class"), "type")
  .bind_schema(parsnip::predict.model_fit(object, new_data, type = type, opts = opts), object$fit$schema)
}

# A prediction-time loss replaces the fitted one; regression has none.
.with_loss <- function(state, loss) {
  if (state$parameters$requested$mode == "regression") {
    stop("Regression does not accept `loss`.", call. = FALSE)
  }
  .validate_choice(loss, c("log", "brier"), "loss")
  state$loss <- loss
  state
}

#' @export
venn_abers_details <- function(object, new_data, ..., loss = NULL) {
  .validate_dots(...)
  .integration_packages()
  frozen <- inherits(object, "vennabers_frozen")
  state <- if (frozen) object else workflows::extract_fit_engine(object)
  if (!inherits(state, "vennabers_fit")) {
    stop("`object` must be a fitted calibrated_workflow() or calibrate_workflow().", call. = FALSE)
  }
  if (!frozen && !is.null(state$schema)) {
    .schema_encoded_data(new_data, state$schema, weights = .case_weight_column(object, new_data))
  }
  if (!missing(loss)) state <- .with_loss(state, loss)
  predictors <- if (frozen) .frozen_data(state, new_data) else
    hardhat::forge(new_data, blueprint = workflows::extract_mold(object)$blueprint)$predictors
  result <- .integration_prediction(state, predictors, include_details = TRUE)
  # Postprocessing records are keyed by their source model, prefixed "<pair_id>/" in a pair.
  components <- .fit_components(state)
  key <- function(part, id) paste(c(part$pair_id, id), collapse = "/")
  postprocessing <- do.call(c, unname(lapply(components, function(part) {
    if (is.null(part$postprocessing)) return(NULL)
    stats::setNames(part$postprocessing, vapply(names(part$postprocessing), key, "", part = part, USE.NAMES = FALSE))
  })))
  if (!is.null(postprocessing)) {
    result$postprocessing <- postprocessing
    # Each detail row reads the record of its component's source for its fold.
    owners <- result$details[["pair_id"]]
    if (is.null(owners)) owners <- rep(1L, nrow(result$details))
    ids <- vapply(seq_along(owners), function(r) {
      part <- components[[owners[[r]]]]
      key(part, part$sources[[result$details$fold[[r]]]])
    }, "")
    result$details$postprocessing_method <- rep(state$parameters$requested$postprocessing$method, length(ids))
    result$details$postprocessing_input <- vapply(ids, function(id) postprocessing[[id]]$input, "")
    # Ensemble records keep their pairs under inner_folds, as saved since v0.9.0.
    if (state$parameters$requested$postprocessing$strategy == "ensemble") {
      result$details$inner_fold <- lapply(ids, function(id) names(postprocessing[[id]]$inner_folds))
      for (size in c("B_size", "P_size")) result$details[[size]] <- lapply(ids, function(id) {
        vapply(postprocessing[[id]]$inner_folds, `[[`, 1L, size)
      })
    } else {
      result$details$inner_fold <- rep("Holdout1", length(ids))
      result$details$B_size <- vapply(ids, function(id) postprocessing[[id]]$B_size, 1L)
      result$details$P_size <- vapply(ids, function(id) postprocessing[[id]]$P_size, 1L)
    }
  }
  result$prediction <- .bind_schema(result$prediction, state$schema)
  .bind_schema(result, state$schema)
}
