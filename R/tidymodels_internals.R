# Upstream internals (ADR 0003). Every access to an undocumented part of a
# tidymodels package lives here, one section per package, and checks the layout
# it expects. A changed layout stops with the package, its version and the
# missing element; `$` would return NULL and the change could pass unnoticed.
# What a help page of the package documents is public and is read where it is
# needed: the elements of a mold, of model_spec and model_fit objects, the
# columns of tune results, the direction of a metric.

.layout_error <- function(package, object, element, kind = "") {
  stop("Unsupported ", package, " ", utils::packageVersion(package), ": ", object, " has no `", element,
       "`", kind, ". Update vennabers, or install a version of ", package, " that it supports.", call. = FALSE)
}

.upstream_element <- function(x, element, package, object) {
  if (!element %in% names(x)) .layout_error(package, object, element)
  x[[element]]
}

# tune ------------------------------------------------------------------------

.tune_env <- function() {
  env <- get0("tune_env", envir = asNamespace("tune"), inherits = FALSE)
  if (!is.environment(env)) .layout_error("tune", "its namespace", "tune_env")
  for (element in c("progress_env", "progress_catalog", "progress_active", "progress_started")) {
    .upstream_element(env, element, "tune", "its progress state")
  }
  env
}

# An empty progress state for the calling function; the outer one returns when
# that function ends (see .inner_search()).
.local_tune_progress <- function(.frame = parent.frame()) {
  rlang::local_bindings(progress_env = NULL, progress_catalog = NULL,
    progress_active = FALSE, progress_started = FALSE, .env = .tune_env(), .frame = .frame)
}

# yardstick -------------------------------------------------------------------

# yardstick caches in tune's progress state which columns a metric selected,
# under the name of the first one. Nested binary searches must not reuse or
# overwrite multiclass selections, so a search starts with an empty cache.
.local_yardstick_cache <- function(.frame = parent.frame()) {
  env <- .tune_env()
  .check_yardstick_cache(env)
  rlang::local_bindings(known_selections = NULL, .env = env, .frame = .frame)
}

# `known_selections` exists only while tune scores, so its layout cannot be
# looked up. Check instead that clearing it works: after a multiclass metric,
# a binary one must select its own column.
.check_yardstick_cache <- function(env) {
  rlang::local_bindings(progress_active = TRUE, progress_env = environment(), known_selections = NULL, .env = env)
  uniform_loss <- function(k) {
    columns <- paste0(".pred_", seq_len(k))
    data <- stats::setNames(data.frame(factor(seq_len(k)), matrix(1 / k, k, k)), c("truth", columns))
    selected <- rlang::syms(if (k == 2L) columns[1L] else columns)
    rlang::inject(yardstick::mn_log_loss(data, truth = !!rlang::sym("truth"), !!!selected))$.estimate
  }
  uniform_loss(3L)
  env$known_selections <- NULL
  loss <- tryCatch(uniform_loss(2L), error = function(e) NULL)
  if (!isTRUE(all.equal(loss, log(2)))) .layout_error("yardstick", "its column cache", "known_selections")
}

.metric_set_metrics <- function(metrics) {
  .upstream_element(attributes(metrics), "metrics", "yardstick", "a metric set")
}

# workflows -------------------------------------------------------------------

# workflows exports no case-weights getter; its public remove_case_weights()
# warns when the workflow has none. An empty workflow shows how that warning
# reads in the installed version. Only the same warnings count as absence, so
# an unexpected one rejects the workflow instead of letting weights through.
# Formatting the warning is slow, and resampling asks several times per fold, so
# the last one is kept. Its text also depends on the colours and width of the
# console: a different text is compared again, never taken for case weights.
.absent_weights <- new.env(parent = emptyenv())
.has_case_weights <- function(workflow) {
  removal_warnings <- function(workflow) {
    messages <- character()
    withCallingHandlers(workflows::remove_case_weights(workflow), warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    messages
  }
  remove <- workflows::remove_case_weights
  found <- removal_warnings(workflow)
  if (length(found) && identical(found, .absent_weights$warnings) &&
      identical(remove, .absent_weights$remove)) return(FALSE)
  absent <- removal_warnings(workflows::workflow())
  if (!length(absent)) .layout_error("workflows", "remove_case_weights()", "no case weights", " warning")
  .absent_weights$warnings <- absent
  .absent_weights$remove <- remove
  !identical(found, absent)
}

# The column of `data` that add_case_weights() names, or none. The selection is
# stored as written. For a name that is no column, tidyselect would take a
# variable of the caller; any other selection fails on data without the column.
.case_weight_column <- function(workflow, data) {
  if (!.has_case_weights(workflow)) return(character())
  for (element in c("pre", "actions", "case_weights", "col")) {
    workflow <- .upstream_element(workflow, element, "workflows", "a workflow with case weights")
  }
  if (rlang::quo_is_symbol(workflow)) return(intersect(rlang::as_name(workflow), names(data)))
  tryCatch(names(tidyselect::eval_select(workflow, data)), error = function(e) character())
}

# The blueprint a recipe was added with; no extractor returns it before the fit.
.recipe_blueprint <- function(workflow) {
  for (element in c("pre", "actions", "recipe", "blueprint")) {
    workflow <- .upstream_element(workflow, element, "workflows", "a workflow with a recipe")
  }
  workflow
}

# The outcome selection of an add_variables() preprocessor.
.variables_outcomes <- function(variables) {
  .upstream_element(variables, "outcomes", "workflows", "a variables preprocessor")
}

# recipes ---------------------------------------------------------------------

.recipe_template <- function(recipe) .upstream_element(recipe, "template", "recipes", "a recipe")

.recipe_steps <- function(recipe) .upstream_element(recipe, "steps", "recipes", "a recipe")

# The original columns of a recipe with their roles.
.recipe_variables <- function(recipe) {
  info <- .upstream_element(recipe, "var_info", "recipes", "a recipe")
  for (column in c("variable", "role")) .upstream_element(info, column, "recipes", "the `var_info` of a recipe")
  info
}

# recipes has no public ptype setter. Change only the outcome domain; retain
# all steps, roles and blueprint options, without pre-learning them.
.recipe_with_outcome <- function(recipe, outcome, value) {
  template <- .recipe_template(recipe)[0L, , drop = FALSE]
  template[[outcome]] <- value
  recipe$template <- template
  # Recipes saved before recipes 1.1.0 have no ptype; the public getter then
  # returns NULL. Otherwise it must see the new outcome.
  if (!is.null(recipe$ptype)) recipe$ptype[[outcome]] <- value
  ptype <- recipes::recipes_ptype(recipe)
  if (!is.null(ptype) && !identical(ptype[[outcome]], value)) .layout_error("recipes", "a recipe", "ptype")
  recipe
}

# recipes adds no variable to an existing recipe. The row for a weight column is
# therefore taken from a recipe that has only this column.
.recipe_with_weights <- function(recipe, column) {
  weights <- hardhat::importance_weights(rep(1, nrow(.recipe_template(recipe))))
  only <- tibble::as_tibble(stats::setNames(list(hardhat::importance_weights(1)), column))
  row <- .recipe_variables(recipes::recipe(only))
  if (!identical(row$role, "case_weights")) .layout_error("recipes", "a recipe of a weight column", "case_weights", " role")
  for (table in c("var_info", "term_info")) {
    recipe[[table]] <- rbind(.upstream_element(recipe, table, "recipes", "a recipe"), row)
  }
  recipe$template[[column]] <- weights
  # As in .recipe_with_outcome(): recipes saved before recipes 1.1.0 have no ptype.
  if (!is.null(recipe$ptype)) recipe$ptype[[column]] <- weights[0L]
  ptype <- recipes::recipes_ptype(recipe)
  if (!is.null(ptype) && !column %in% names(ptype)) .layout_error("recipes", "a recipe", "ptype")
  recipe
}

# rsample ---------------------------------------------------------------------

# The data a split is bound to; rsample exports getters for its two parts only.
# An entry that is no split at all is left to the checks of the caller.
.split_data <- function(split) {
  if (inherits(split, "rsplit")) .upstream_element(split, "data", "rsample", "a split") else split$data
}

# tailor ----------------------------------------------------------------------

.tailor_layout <- function(tailor) {
  elements <- c("type", "adjustments", "columns", "ptype")
  stats::setNames(lapply(elements, .upstream_element, x = tailor, package = "tailor", object = "a tailor"), elements)
}

.adjustment_arguments <- function(adjustment) {
  .upstream_element(adjustment, "arguments", "tailor", "an adjustment")
}

# The calibration a trained adjustment has learned; tailor has no extractor.
.adjustment_fit <- function(adjustment) {
  .upstream_element(.adjustment_results(adjustment), "fit", "tailor", "a trained adjustment")
}

# "numeric", "probability_class", "class" or "everything".
.adjustment_output <- function(adjustment) {
  .upstream_element(adjustment, "outputs", "tailor", "an adjustment")
}

.adjustment_trained <- function(adjustment) {
  .upstream_element(adjustment, "trained", "tailor", "an adjustment")
}

.adjustment_results <- function(adjustment) {
  .upstream_element(adjustment, "results", "tailor", "an adjustment")
}

# The columns a tailor is fitted for, by role: outcome, estimate, probabilities.
# Absent class probabilities are no change of the layout.
.tailor_columns <- function(tailor) {
  columns <- .tailor_layout(tailor)$columns
  for (role in c("outcome", "estimate")) .upstream_element(columns, role, "tailor", "the columns of a fitted tailor")
  columns
}

# tailor does not export the constructor of its adjustments. A public adjustment
# without a fit shows the elements of the installed version; every element that
# tailor reads is set here, and a renamed one stops.
.new_adjustment <- function(class, inputs, outputs, arguments) {
  step <- .tailor_layout(tailor::adjust_predictions_custom(tailor::tailor()))$adjustments[[1L]]
  values <- list(inputs = inputs, outputs = outputs, arguments = arguments,
                 results = list(), trained = FALSE, requires_fit = TRUE)
  for (element in names(values)) .upstream_element(step, element, "tailor", "an adjustment")
  step[names(values)] <- values
  structure(step, class = c(class, "adjustment"))
}

.trained_adjustment <- function(adjustment, results) {
  adjustment$results <- results
  adjustment$trained <- TRUE
  adjustment
}

# Like the adjust_*() functions of tailor, sets the type and forgets the columns
# of an earlier fit. tailor checks the order of its own steps in a constructor
# it does not export, so the caller checks what stands before `step`.
.append_adjustment <- function(tailor, step, type) {
  layout <- .tailor_layout(tailor)
  if (identical(layout$type, "unknown")) tailor$type <- type
  tailor$adjustments <- c(layout$adjustments, list(step))
  tailor["columns"] <- list(NULL)
  tailor
}

# probably --------------------------------------------------------------------

# One entry per group of rows the calibration was learned for.
.calibration_estimates <- function(calibration) {
  .upstream_element(calibration, "estimates", "probably", "a calibration")
}

.calibration_model <- function(estimate) {
  .upstream_element(estimate, "estimate", "probably", "a calibration estimate")
}

# probably does not export the constructor of its calibrations. The public
# calibration that changes nothing shows the elements and classes of the
# installed version; every element that probably reads is set by it or here, and
# a renamed one stops. `component` is our own element.
.new_calibration <- function(class, data, outcome, columns, method, fit, component) {
  if (!is.function(get0("cal_adjust", asNamespace("probably"), inherits = FALSE))) {
    .layout_error("probably", "its namespace", "cal_adjust")
  }
  # probably 1.1.0 fails for one prediction column in a base data frame.
  calibration <- probably::cal_estimate_none(tibble::as_tibble(as.data.frame(data)[c(outcome, columns)]),
    truth = tidyselect::all_of(outcome), estimate = tidyselect::all_of(columns))
  for (element in c("type", "truth", "levels", "source_class")) .upstream_element(calibration, element, "probably", "a calibration")
  values <- list(method = method, rows = fit$observations, estimates = list(list(filter = NULL, estimate = fit)))
  for (element in names(values)) .upstream_element(calibration, element, "probably", "a calibration")
  calibration[names(values)] <- values
  kinds <- setdiff(class(calibration), "cal_estimate_none")
  if (!any(c("cal_binary", "cal_multi", "cal_regression") %in% kinds) || !"cal_object" %in% kinds) {
    .layout_error("probably", "a calibration", "cal_object", " class")
  }
  calibration$component <- component
  structure(calibration, class = c(class, kinds))
}

# parsnip ---------------------------------------------------------------------

# The fit functions registered for a model. `pkg` is optional in set_fit().
.registered_functions <- function(model) {
  fits <- .upstream_element(parsnip::get_fit(model), "value", "parsnip", "the fit registry")
  lapply(fits, function(fit) {
    func <- .upstream_element(fit, "func", "parsnip", "a registered fit")
    .upstream_element(func, "fun", "parsnip", "a registered fit function")
    func
  })
}

# Which registered fits of a model call a function of `package`.
.registered_by <- function(model, package) {
  vapply(.registered_functions(model), function(func) isTRUE(unname(func["pkg"]) == package), logical(1))
}

# parsnip refuses to change a registered fit, encoding or prediction and has no
# function to remove one. This removes those of every engine that `package`
# registered. All tables are read before the first is written, so a changed
# layout leaves the registry as it was.
.unregister_engines <- function(model, package) {
  tables <- paste0(model, c("_fit", "_encoding", "_predict"))
  entries <- lapply(tables, parsnip::get_from_env)
  # A model has no encodings until the first one is set.
  engines <- lapply(entries, function(entry) if (!is.null(entry)) {
    paste(.upstream_element(entry, "engine", "parsnip", "its model registry"),
          .upstream_element(entry, "mode", "parsnip", "its model registry"))
  })
  own <- engines[[1L]][.registered_by(model, package)]
  for (i in which(lengths(engines) > 0L)) {
    parsnip::set_env_val(tables[i], entries[[i]][!engines[[i]] %in% own, ])
  }
}

# The `family` argument, unevaluated, that a logistic GLM specification passes
# to its engine.
.engine_family <- function(spec) {
  method <- .upstream_element(parsnip::translate(spec), "method", "parsnip", "a translated specification")
  fit <- .upstream_element(method, "fit", "parsnip", "a translated specification")
  arguments <- .upstream_element(fit, "args", "parsnip", "a translated fit")
  .upstream_element(arguments, "family", "parsnip", "a translated GLM fit")
}

# Unlike set_engine(), keeps the other engine arguments.
.replace_engine_arguments <- function(spec, values) {
  .upstream_element(spec, "eng_args", "parsnip", "a model specification")
  spec$eng_args[names(values)] <- values
  spec
}
