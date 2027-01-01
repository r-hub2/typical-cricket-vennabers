# Venn-Abers as a calibration of probably (ADR 0003). probably::cal_apply()
# finds it through a method for probably's unexported generic cal_adjust().

#' @export
cal_estimate_venn_abers <- function(.data, truth = NULL, estimate = NULL, ..., method = "ovo", loss = "log",
                                    precision = NULL, bounds = FALSE, m = 1, epsilon = NULL) {
  .require_optional(c(.tailor_versions["probably"], .integration_versions[c("rlang", "tibble", "tidyselect")]),
                    "cal_estimate_venn_abers()")
  # Without evaluating `...`: `.by` holds the bare name of a column.
  if (...length()) .refuse_calibration_arguments(...names())
  .validate_calibration_data(.data)
  # As in venn_abers_regression(), an explicit option counts as given even when NULL.
  given <- c(method = !missing(method), loss = !missing(loss), precision = !missing(precision),
             bounds = !missing(bounds), m = !missing(m), epsilon = !missing(epsilon))
  outcome <- .selected_columns(rlang::enquo(truth), .data)
  if (length(outcome) != 1L) {
    stop("`truth` must select exactly one column; it selects ",
         if (length(outcome)) paste(sQuote(outcome), collapse = ", ") else "none", ".", call. = FALSE)
  }
  numeric <- !is.factor(.data[[outcome]])
  if (numeric && !is.numeric(.data[[outcome]])) {
    stop("`truth` must select a factor or a numeric column; ", sQuote(outcome), " is of class ",
         sQuote(class(.data[[outcome]])[1L]), ".", call. = FALSE)
  }
  .refuse_foreign_options(given, outcome, numeric)
  classes <- .validate_truth(.data[[outcome]], outcome, "multiclass", if (numeric) "regression" else "classification")
  estimate <- rlang::enquo(estimate)
  # The columns that parsnip and tune create are the default.
  columns <- if (rlang::quo_is_null(estimate)) {
    intersect(if (numeric) ".pred" else paste0(".pred_", classes), names(.data))
  } else {
    Filter(function(column) is.numeric(.data[[column]]), setdiff(.selected_columns(estimate, .data), outcome))
  }
  if (numeric) {
    .validate_moderation(m, epsilon, given[c("m", "epsilon")])
    if (length(columns) != 1L) {
      stop("`estimate` must select exactly one numeric column, the prediction, for a numeric outcome; it selects ",
           if (length(columns)) paste(sQuote(columns), collapse = ", ") else "none", ".", call. = FALSE)
    }
    arguments <- list(m = if (given[["m"]]) m, epsilon = if (given[["epsilon"]]) epsilon)
    calibrator <- .learn_numbers(.data, outcome, columns, arguments)
  } else {
    .validate_choice(method, c("ovo", "ovr"), "method")
    .validate_choice(loss, c("log", "brier"), "loss")
    .validate_precision(precision)
    if (!isTRUE(bounds) && !isFALSE(bounds)) stop("`bounds` must be TRUE or FALSE.", call. = FALSE)
    columns <- .ordered_class_columns(columns, classes)
    arguments <- list(method = if (given[["method"]]) method, loss = loss, precision = precision, bounds = bounds)
    calibrator <- .learn_probabilities(.data, outcome, columns, arguments)
  }
  coupling <- if (length(classes) > 2L) if (method == "ovr") ", one-vs-rest" else ", one-vs-one"
  .new_calibration("cal_estimate_venn_abers", .data, outcome, unname(columns),
                   method = paste0("Venn-Abers", coupling, " (Inductive, unweighted)"), fit = calibrator,
                   component = list(columns = columns, arguments = arguments,
                                    namespaces = .component_namespaces(probably::cal_apply)))
}

# probably sets the class anew itself if cal_apply() names its column.
#' @exportS3Method probably::cal_adjust
cal_adjust.cal_estimate_venn_abers <- function(object, .data, pred_class) {
  calibrator <- .calibration_model(.calibration_estimates(object)[[1L]])
  component <- object$component
  if (inherits(object, "cal_regression")) return(.calibrate_numbers(.data, calibrator, component$columns))
  .calibrate_probabilities(.data, calibrator, component$columns, component$arguments)
}

#' @exportS3Method generics::required_pkgs
required_pkgs.cal_estimate_venn_abers <- function(x, ...) c("probably", "vennabers")

.refuse_calibration_arguments <- function(names) {
  if (".by" %in% names) {
    stop("`.by` is not supported: one calibration learns from all rows. ",
         "Call cal_estimate_venn_abers() for the rows of each group instead.", call. = FALSE)
  }
  if ("parameters" %in% names) {
    stop("`parameters` is not supported: it selects among tune results, and cal_estimate_venn_abers() takes a data frame only.",
         call. = FALSE)
  }
  named <- names[nzchar(names)]
  stop("`...` must be empty", if (length(named)) paste0("; unsupported argument: ", paste(named, collapse = ", ")),
       ". Select several columns with `estimate = c()` and give the options by their full names.", call. = FALSE)
}

.validate_calibration_data <- function(data) {
  if (inherits(data, "tune_results")) {
    stop("cal_estimate_venn_abers() does not take tune results. Pass the data frame that tune::collect_predictions() ",
         "returns for them, with the rows of one `.config`.", call. = FALSE)
  }
  if (!is.data.frame(data)) stop("`.data` must be a data frame of predictions.", call. = FALSE)
  if (inherits(data, "grouped_df")) {
    stop("cal_estimate_venn_abers() does not take grouped data: one calibration learns from all rows. ",
         "Use dplyr::ungroup(), or call it for the rows of each group.", call. = FALSE)
  }
  configurations <- length(unique(data[[".config"]]))
  if (configurations > 1L) {
    stop("`.data` holds the predictions of ", configurations, " configurations (`.config`), which are different models. ",
         "Keep the rows of one.", call. = FALSE)
  }
}

.selected_columns <- function(selection, data) {
  names(data)[tidyselect::eval_select(selection, data, allow_rename = FALSE)]
}

# An option for the other kind of outcome would have no effect.
.refuse_foreign_options <- function(given, outcome, numeric) {
  foreign <- intersect(names(given)[given], if (numeric) c("method", "loss", "precision", "bounds") else c("m", "epsilon"))
  if (length(foreign)) {
    stop("`", foreign[1L], "` applies to ", if (numeric) "class probabilities" else "numeric predictions",
         ", but the outcome ", sQuote(outcome), " is ", if (numeric) "numeric" else "a factor", ".", call. = FALSE)
  }
}

# Columns that name their class are matched by name. probably takes any others
# in the order of the levels; a column that names another class shows that this
# order was not meant.
.ordered_class_columns <- function(given, classes) {
  columns <- .named_class_columns(given, classes)
  if (!is.null(columns)) return(columns)
  position <- match(sub("^[.]pred_", "", given), classes)
  if (length(given) != length(classes) || any(position != seq_along(given), na.rm = TRUE)) .stop_class_columns(given, classes)
  stats::setNames(given, classes)
}
