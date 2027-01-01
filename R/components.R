# What the steps of a tailor (tailor_component.R) and the calibration of
# probably (probably_component.R) share (ADR 0003). Both see a data frame of
# predictions and the outcome, never the model: they are Inductive, and their
# calibration set C is the data they learn from.

.bound_columns <- c(lower = ".pred_va_lower", upper = ".pred_va_upper")

.component_label <- "Venn-Abers calibration"

# `probabilities` names the column of each class, in the order of the levels.
# `arguments` holds method (NULL unless given), loss, precision and bounds.
# The outcome is validated before, since its levels decide on the columns.
.learn_probabilities <- function(data, outcome, probabilities, arguments) {
  classes <- names(probabilities)
  binary <- length(classes) == 2L
  if (binary && !is.null(arguments$method)) {
    stop("`method` requires an outcome with at least three classes; ", sQuote(outcome), " has two.", call. = FALSE)
  }
  if (!binary && arguments$bounds) {
    stop("`bounds = TRUE` requires a binary outcome; ", sQuote(outcome), " has ", length(classes), " classes.", call. = FALSE)
  }
  taken <- intersect(probabilities, .bound_columns)
  if (arguments$bounds && length(taken)) {
    stop("`bounds = TRUE` adds the column `", taken[1L], "`, which already holds the probability of a class; ",
         "rename the class.", call. = FALSE)
  }
  p <- .component_input(data, probabilities)
  usable <- .usable_rows(p, .component_label)
  if (!all(usable)) .warn_dropped(which(!usable), length(usable))
  truth <- data[[outcome]][usable]
  p <- p[usable, , drop = FALSE]
  # The event is the first level, as for the threshold and equivocal zone of tailor.
  if (binary) return(venn_abers(truth == classes[1L], unname(p[, 1L]), precision = arguments$precision))
  venn_abers(truth, p, precision = arguments$precision, method = if (is.null(arguments$method)) "ovo" else arguments$method)
}

# Replaces the probability columns of `data` and adds the bounds, if asked for.
.calibrate_probabilities <- function(data, calibrator, probabilities, arguments) {
  classes <- names(probabilities)
  binary <- length(classes) == 2L
  p <- .component_input(data, probabilities)
  usable <- !.missing_rows(p)
  # A row without a prediction stays without one.
  sides <- matrix(NA_real_, nrow(p), 2L, dimnames = list(NULL, names(.bound_columns)))
  if (any(usable)) {
    input <- p[usable, , drop = FALSE]
    values <- stats::predict(calibrator, if (binary) unname(input[, 1L]) else input, loss = arguments$loss)
    p[usable, ] <- if (binary) cbind(values$probability, 1 - values$probability) else values
    if (arguments$bounds) sides[usable, ] <- cbind(values$lower, values$upper)
  }
  for (j in seq_along(classes)) data[[probabilities[[j]]]] <- unname(p[, j])
  if (arguments$bounds) for (side in names(.bound_columns)) data[[.bound_columns[[side]]]] <- unname(sides[, side])
  data
}

# The class decision on calibrated probability columns; NA without a prediction.
.decide_class <- function(data, probabilities, ordered) {
  classes <- names(probabilities)
  p <- as.matrix(as.data.frame(data)[probabilities])
  usable <- !.missing_rows(p)
  decision <- rep(NA_integer_, nrow(p))
  if (any(usable)) {
    decision[usable] <- as.integer(.class_decision(p[usable, , drop = FALSE], classes, if (length(classes) == 2L) classes[1L]))
  }
  factor(classes[decision], levels = classes, ordered = ordered)
}

# `arguments` holds m and epsilon, NULL unless given.
.learn_numbers <- function(data, outcome, estimate, arguments) {
  if (estimate %in% .bound_columns) {
    stop("The ", .component_label, " adds the column `", estimate, "`, which already holds the prediction; ",
         "rename it.", call. = FALSE)
  }
  prediction <- .numeric_input(data, estimate)
  usable <- .usable_rows(prediction, .component_label)
  if (!all(usable)) .warn_dropped(which(!usable), length(usable))
  .venn_abers_regression(data[[outcome]][usable], prediction[usable], arguments$m, arguments$epsilon)
}

# Replaces the prediction column of `data` and always adds the bounds.
.calibrate_numbers <- function(data, calibrator, estimate) {
  prediction <- .numeric_input(data, estimate)
  usable <- !.missing_rows(prediction)
  # A row without a prediction stays without one.
  values <- matrix(NA_real_, length(prediction), 3L, dimnames = list(NULL, c("prediction", names(.bound_columns))))
  if (any(usable)) values[usable, ] <- as.matrix(stats::predict(calibrator, prediction[usable]))
  data[[estimate]] <- unname(values[, "prediction"])
  for (side in names(.bound_columns)) data[[.bound_columns[[side]]]] <- unname(values[, side])
  data
}

# The probability columns called `.pred_<class>`, as parsnip and tune name them,
# or by the class alone. NULL if `given` are not these columns.
.named_class_columns <- function(given, classes) {
  for (columns in list(paste0(".pred_", classes), classes)) {
    if (setequal(given, columns)) return(stats::setNames(columns, classes))
  }
}

.stop_class_columns <- function(given, classes) {
  stop("The ", .component_label, " needs one probability column per class, ",
       paste(sQuote(paste0(".pred_", classes)), collapse = ", "),
       "; received ", if (length(given)) paste(sQuote(given), collapse = ", ") else "none", ".", call. = FALSE)
}

.require_columns <- function(data, columns) {
  absent <- setdiff(columns, names(data))
  if (length(absent)) {
    stop("The ", .component_label, " needs the column", if (length(absent) > 1L) "s", " ",
         paste(sQuote(absent), collapse = ", "), ", which the data do not have.", call. = FALSE)
  }
}

# One column per class; a row without a complete prediction is NA throughout.
.component_input <- function(data, columns) {
  .require_columns(data, columns)
  classes <- names(columns)
  p <- as.data.frame(data)[columns]
  names(p) <- paste0(".pred_", classes)
  p <- as.matrix(.validate_base_probabilities(p, nrow(p), classes, .component_label))
  storage.mode(p) <- "double"
  dimnames(p) <- list(NULL, classes)
  p
}

.numeric_input <- function(data, column) {
  .require_columns(data, column)
  .validate_base_numeric(data[[column]], paste(.component_label, "base regression prediction"))
}

# The methods of vennabers and of the package that calls them are found only if
# both are loaded, and a restored object loads neither. A function from a
# namespace is saved as a reference to it, so readRDS() loads the two.
.component_namespaces <- function(caller) list(caller, venn_abers)
