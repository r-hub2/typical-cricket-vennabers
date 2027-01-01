# Minimum versions match DESCRIPTION Suggests; each optional path checks its own
# packages at the call that needs them and never installs anything.
.integration_versions <- c(parsnip = "1.6.0", workflows = "1.3.0", hardhat = "1.4.3",
                           rsample = "1.3.2", recipes = "1.4.0", rlang = "1.2.0",
                           tibble = "3.3.1", withr = "3.0.3", generics = "0.1.4",
                           tidyselect = "1.2.1")
.tuning_versions <- c(tune = "2.1.0", dials = "1.4.3", yardstick = "1.4.0")
.tailor_versions <- c(tailor = "0.1.0", probably = "1.1.0")

.require_optional <- function(versions, user) {
  for (package in names(versions)) {
    version <- versions[[package]]
    if (!requireNamespace(package, quietly = TRUE) || utils::packageVersion(package) < version) {
      stop(user, " requires optional package ", sQuote(package), " >= ", version,
           "; install or update it explicitly.", call. = FALSE)
    }
  }
  invisible(NULL)
}

.integration_packages <- function() .require_optional(.integration_versions, "Workflow integration")

.tuning_packages <- function() .require_optional(.tuning_versions, "Tuning")

# Sigmoid and numeric isotonic postprocessing need no optional package.
.postprocessing_versions <- function(post) {
  if (is.null(post) || post$method %in% c("sigmoid", "isotonic_numeric")) character() else .tailor_versions
}

.postprocessing_packages <- function(post) .require_optional(.postprocessing_versions(post), "Postprocessing")

# Remembers the fits this namespace registered, so repeated calls return early.
.registration <- new.env(parent = emptyenv())

# Parsnip's registry outlives this namespace: a reload or an update in the same
# session finds the model registered by an earlier load, whose fit functions
# name this package.
.owns_model <- function(model) any(.registered_by(model, "vennabers"))

# All package models share the data.frame fit interface, untouched predictors
# and the exported prediction entry points. parsnip hands case weights only to a
# fit that protects `weights`, and stops for the others; `weights` names the
# engines that take them. parsnip also refuses to change a registered value, so
# the entries of an earlier load, perhaps of another release, are removed first.
.register_model <- function(model, engines, fun, weights = character()) {
  if (model %in% parsnip::get_from_env("models")) {
    if (identical(.registration[[model]], parsnip::get_fit(model))) return(invisible(NULL))
    if (!.owns_model(model)) {
      stop("A foreign parsnip registration already owns model '", model, "'; it will not be overwritten.", call. = FALSE)
    }
    .unregister_engines(model, "vennabers")
  } else {
    parsnip::set_new_model(model)
  }
  for (mode in c("classification", "regression")) parsnip::set_model_mode(model, mode)
  for (mode in c("classification", "regression")) for (engine in engines) {
    parsnip::set_model_engine(model, mode, engine)
    parsnip::set_dependency(model, engine, pkg = "vennabers", mode = mode)
    parsnip::set_fit(model, mode, engine,
                     list(interface = "data.frame", protect = c("x", "y", if (engine %in% weights) "weights"),
                          func = c(pkg = "vennabers", fun = fun), defaults = list()))
    parsnip::set_encoding(model, mode, engine,
                          list(predictor_indicators = "none", compute_intercept = FALSE,
                               remove_intercept = FALSE, allow_sparse_x = FALSE))
    for (type in if (mode == "regression") "numeric" else c("prob", "class")) {
      parsnip::set_pred(model, mode, engine, type,
                        list(pre = NULL, post = NULL,
                             func = c(pkg = "vennabers", fun = paste0("predict_vennabers_", type)),
                             args = list(object = quote(object$fit), new_data = quote(new_data))))
    }
  }
  .registration[[model]] <- parsnip::get_fit(model)
  invisible(NULL)
}

.register_vennabers <- function() {
  if (utils::packageVersion("parsnip") < .integration_versions[["parsnip"]]) return(invisible(NULL))
  .register_model("vennabers", c("inductive", "cross"), "fit_vennabers", weights = c("inductive", "cross"))
  .register_model_adapter()
}

# A search with case weights uses its own engine, because parsnip reserves the
# argument `weights` in an engine that takes them. In the other one it stays free
# for a tune() ID of that name.
.proxy_engines <- c(plain = "proxy", weights = "proxy_with_weights")

.proxy_engine <- function(weight_column) .proxy_engines[[if (is.null(weight_column)) "plain" else "weights"]]

.register_grid_proxy <- function() {
  .register_model("vennabers_grid", unname(.proxy_engines), "fit_vennabers_proxy", weights = .proxy_engines[["weights"]])
}

# Callback adapters reuse the public fit entry point: their validated callbacks
# arrive as `parameters` (see model_adapter()). A callback with the formal
# `weights` gets its own engine: parsnip stores the registration in every fit,
# and that of a function(x, y) must stay as it was.
.adapter_engines <- c(plain = "callbacks", weights = "callbacks_with_weights")

.register_model_adapter <- function() {
  .register_model("vennabers_adapter", unname(.adapter_engines), "fit_vennabers", weights = .adapter_engines[["weights"]])
}

#' @export
update.vennabers_grid <- function(object, ..., fresh = FALSE) {
  .replace_engine_arguments(object, rlang::enquos(...))
}

# tune finalizes every model spec, also one without parameters. The searches of
# a calibrated workflow run inside fit(), so tune has nothing to fill in.
#' @export
update.vennabers <- function(object, ..., fresh = FALSE) {
  if (...length()) {
    stop("The model of a calibrated workflow has no parameters to update; ",
         "build a new workflow with calibrated_workflow().", call. = FALSE)
  }
  object
}

# Callback settings are fixed in the functions, so nothing may be replaced.
#' @export
update.vennabers_adapter <- function(object, ..., fresh = FALSE) {
  if (...length()) {
    stop("model_adapter() specs have no tunable or replaceable parameters; ",
         "bind fixed settings inside the `fit` and `predict` functions.", call. = FALSE)
  }
  object
}

.on_parsnip_load <- function(...) .register_vennabers()

# Hooks survive an unload. A hook defined in any vennabers namespace, also one of
# an earlier load or release, is replaced, so the current load keeps exactly one.
.is_own_hook <- function(hook) {
  is.function(hook) && !is.primitive(hook) &&
    identical(environmentName(topenv(environment(hook))), "vennabers")
}

.set_parsnip_hook <- function(hook) {
  event <- packageEvent("parsnip", "onLoad")
  setHook(event, c(Filter(Negate(.is_own_hook), getHook(event)), hook), "replace")
}

.onLoad <- function(libname, pkgname) {
  .set_parsnip_hook(.on_parsnip_load)
  if ("parsnip" %in% loadedNamespaces()) .register_vennabers()
}

# Without a new hook, setting the hook only removes this package's own.
.onUnload <- function(libpath) .set_parsnip_hook(NULL)
