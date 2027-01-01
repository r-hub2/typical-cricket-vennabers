# Case weights are declared on the outer workflow and reach only the fits of
# preprocessing and base model (ADR 0005). `weights` holds one plain number per
# development row, or is NULL. parsnip strips the class: importance weights
# arrive as doubles and frequency weights as integers. They stay a vector beside
# the rows and are cut like them; only .fit_base_model() makes them a column.
.validate_case_weights <- function(weights, base_workflow, columns, parameters) {
  .require_recipe_weights(.recipe_weight_column(base_workflow), columns, declared = !is.null(weights))
  if (is.null(weights)) return(invisible(NULL))
  if (is.integer(weights)) {
    stop("`frequency_weights()` are not supported: calibration counts every row once, whatever its weight. ",
         "Expand the data to one row per observation, or use `importance_weights()` if the weights ",
         "only express how strongly a row influences the model fit.", call. = FALSE)
  }
  invalid <- which(!is.finite(weights) | weights < 0)
  if (length(invalid)) {
    stop("Case weights must be finite and not negative; invalid in ", .row_list(invalid), ".", call. = FALSE)
  }
  spec <- workflows::extract_spec_parsnip(base_workflow)
  # Weights join a workflow after model_adapter() built its model, so only the
  # fit can tell that the callback has no place for them.
  if (inherits(spec, "vennabers_adapter") && !.takes_weights(rlang::eval_tidy(spec$eng_args$parameters)$fit)) {
    stop("The `fit` callback of model_adapter() has no argument `weights`, so it cannot use case weights. ",
         "Define it as `function(x, y, weights = NULL)` (`...` does not count), or fit without the weights.", call. = FALSE)
  }
  if (!parsnip::case_weights_allowed(spec)) {
    stop("Engine ", sQuote(spec$engine), " of ", class(spec)[1L], "() does not support case weights. ",
         "Choose another engine, or fit without the weights.", call. = FALSE)
  }
  # tune_bayes() passes the parameters by their IDs, next to the weights of parsnip.
  for (search in parameters$requested$tuning[c("model", "calibration")]) if (identical(search$method, "bayes") && "weights" %in% search$ids) {
    stop("A Bayes search with case weights cannot tune a parameter with the ID `weights`; choose another ID.", call. = FALSE)
  }
  invisible(NULL)
}

# calibrate_workflow() has no declaration that names a weight column, so the
# class of a column decides.
.weight_class_columns <- function(data) names(data)[vapply(data, hardhat::is_case_weights, NA)]

.refuse_calibration_counts <- function(data) {
  counts <- names(data)[vapply(data, hardhat::is_frequency_weights, NA)]
  if (!length(counts)) return(invisible(NULL))
  stop("`data_calibration` has `frequency_weights()` in column ", sQuote(counts[1L]),
       ", but calibration counts every row once, whatever its weight. Expand the data to one row per observation, ",
       "or use `importance_weights()` if the weights only expressed how strongly a row influenced the model fit; ",
       "calibration ignores those.", call. = FALSE)
}

# The column a base recipe knows as its case weights, or NULL. recipes assigns
# the role by itself and allows one such column.
.recipe_weight_column <- function(workflow) {
  pre <- workflows::extract_preprocessor(workflow)
  if (!inherits(pre, "recipe")) return(NULL)
  variables <- .recipe_variables(pre)
  column <- variables$variable[variables$role %in% "case_weights"]
  if (length(column)) column
}

# The outer workflow must name the weight column of the base recipe. The engine
# receives only the weights, not the name of their column. But workflows takes
# the named column out of the data before it selects outcome and predictors, so
# a recipe column still among `columns` is not the named one. A recipe column
# that the data do not have at all cannot be told from the named one; the
# declared weights then take its place.
.require_recipe_weights <- function(column, columns, declared = TRUE) {
  if (is.null(column) || declared && !column %in% columns) return(invisible(NULL))
  stop("The base recipe carries the case-weight column ", sQuote(column),
       ", but the calibrated workflow does not name it. Add it there with `workflows::add_case_weights()`, ",
       "or build the recipe from data without this column.", call. = FALSE)
}

# The training rows of every fold are checked before the first fit. A full model
# learns on all of these rows and more, so it needs no check of its own. With
# postprocessing only B of these rows trains the base model, also in the full
# model, and .plan_postprocessing() checks every B.
.require_weighted_classes <- function(folds, domain) {
  for (id in names(folds)) .require_weighted_rows(folds[[id]]$analysis, paste("The base training set of", id), domain)
}

# `rows` are positions in the domain, `label` names them in the error.
.require_weighted_rows <- function(rows, label, domain) {
  if (is.null(domain$weights)) return(invisible(NULL))
  counted <- domain$y[rows][domain$weights[rows] > 0]
  if (!length(counted)) stop(label, " has no row with a positive case weight.", call. = FALSE)
  # Regression has no classes.
  absent <- domain$classes[tabulate(counted, nbins = length(domain$classes)) == 0L]
  if (length(absent)) {
    stop(label, " has no row of class ", paste(sQuote(absent), collapse = ", "),
         " with a positive case weight.", call. = FALSE)
  }
}

# What a weighted fit stores for print(). Like the stored calibration rows, a
# row of the data counts once in every component that calibrates with it.
.case_weights_note <- function(components, weights) {
  zero <- vapply(components, function(part) {
    rows <- unlist(lapply(part$calibration, `[[`, "row"), use.names = FALSE)
    if (!is.null(part$pair_id)) rows <- part$rows[rows]
    sum(weights[rows] == 0)
  }, 1L)
  list(zero_calibration_rows = sum(zero))
}

# A name for the weight column of a private copy, beside the columns it has.
.free_weight_column <- function(columns) utils::tail(make.unique(c(columns, "..case_weights")), 1L)

.name_weights <- function(workflow, column) {
  if (is.null(column)) workflow else rlang::inject(workflows::add_case_weights(workflow, !!column))
}

# A private copy of the base workflow and its training data with the weights as
# a column. workflows takes the column out before a formula or a variable
# selection sees it. A recipe has to know the column, in its own role.
.with_case_weights <- function(workflow, data, weights) {
  column <- .recipe_weight_column(workflow)
  if (is.null(column)) {
    column <- .free_weight_column(names(data))
    pre <- workflows::extract_preprocessor(workflow)
    if (inherits(pre, "recipe")) {
      workflow <- workflows::update_recipe(workflow, .recipe_with_weights(pre, column),
                                           blueprint = .recipe_blueprint(workflow))
    }
  }
  data[[column]] <- hardhat::importance_weights(weights)
  list(workflow = .name_weights(workflow, column), data = data)
}
