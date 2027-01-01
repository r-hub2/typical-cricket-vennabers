testthat::test_that("a reloaded vennabers keeps its own parsnip registration", {
  skip_if_no_integration()
  # `load` loads vennabers itself, for example after parsnip.
  run <- function(load, ...) run_vennabers_process(c(load, ...), attach = FALSE)
  count_hooks <- 'hooks <- function() length(getHook(packageEvent("parsnip", "onLoad")))'
  reload_twice <- 'for (i in 1:2) { unloadNamespace("vennabers"); library(vennabers) }'
  fit_and_predict <- c(
    'data <- data.frame(x = sin(1:80), truth = factor(rep(c("yes", "no", "no", "yes"), 20)))',
    'base <- workflows::workflow() |> workflows::add_formula(truth ~ x) |> workflows::add_model(parsnip::logistic_reg(engine = "glm"))',
    'fit <- generics::fit(vennabers::calibrated_workflow(base, "truth", seed = 42), data)',
    'stopifnot(nrow(parsnip::get_fit("vennabers")) == 4L, identical(predict(fit, data, type = "prob"), vennabers::venn_abers_details(fit, data)$prediction))')
  # Parsnip loaded first: every reload finds the registration of an earlier load.
  run(c("library(parsnip)", "library(vennabers)"), count_hooks, "first <- hooks()",
      reload_twice, "stopifnot(hooks() == first)", fit_and_predict)
  # Parsnip loaded last: only the current load's hook registers the model.
  run("library(vennabers)", count_hooks, "first <- hooks()", reload_twice,
      'stopifnot(hooks() == first, !"parsnip" %in% loadedNamespaces())',
      'loadNamespace("parsnip")', fit_and_predict)
  # Another package's registration of the model name stays refused.
  run(c('loadNamespace("parsnip")',
        'parsnip::set_new_model("vennabers")',
        'parsnip::set_model_mode("vennabers", "classification")',
        'parsnip::set_model_engine("vennabers", "classification", "other")',
        'parsnip::set_fit("vennabers", "classification", "other", list(interface = "data.frame", protect = c("x", "y"), func = c(pkg = "otherpkg", fun = "fit_other"), defaults = list()))',
        'before <- parsnip::get_fit("vennabers")',
        'error <- tryCatch(loadNamespace("vennabers"), error = identity)'),
      'stopifnot(inherits(error, "error"), grepl("A foreign parsnip registration already owns model", conditionMessage(error), fixed = TRUE), identical(before, parsnip::get_fit("vennabers")))')
})

testthat::test_that("the package loads over the registration of vennabers 1.1.0", {
  skip_if_no_integration()
  # An update leaves the entries of the earlier release in parsnip's registry.
  # 1.1.0 registered its models without `weights`; parsnip refuses any change.
  registration_1_1_0 <- c(
    'loadNamespace("parsnip")',
    'register <- function(model, engines, fun, owner = "vennabers") {',
    '  if (!model %in% parsnip::get_from_env("models")) parsnip::set_new_model(model)',
    '  for (mode in c("classification", "regression")) for (engine in engines) {',
    '    parsnip::set_model_mode(model, mode)',
    '    parsnip::set_model_engine(model, mode, engine)',
    '    parsnip::set_dependency(model, engine, pkg = "vennabers", mode = mode)',
    '    parsnip::set_fit(model, mode, engine, list(interface = "data.frame", protect = c("x", "y"),',
    '      func = c(pkg = owner, fun = fun), defaults = list()))',
    '    parsnip::set_encoding(model, mode, engine, list(predictor_indicators = "none",',
    '      compute_intercept = FALSE, remove_intercept = FALSE, allow_sparse_x = FALSE))',
    '    for (type in if (mode == "regression") "numeric" else c("prob", "class")) {',
    '      parsnip::set_pred(model, mode, engine, type, list(pre = NULL, post = NULL,',
    '        func = c(pkg = owner, fun = paste0("predict_vennabers_", type)),',
    '        args = list(object = quote(object$fit), new_data = quote(new_data))))',
    '    }',
    '  }',
    '}',
    'register("vennabers", c("inductive", "cross"), "fit_vennabers")',
    'register("vennabers_adapter", "callbacks", "fit_vennabers")',
    'register("vennabers_grid", "proxy", "fit_vennabers_proxy")')
  run_vennabers_process(c(registration_1_1_0,
    # An engine that another package added to the model stays as it is.
    'register("vennabers", "other", "fit_other", owner = "otherpkg")',
    'others <- function() lapply(c("fit", "encoding", "predict"), function(part) {',
    '  entries <- parsnip::get_from_env(paste0("vennabers_", part))',
    '  entries[entries$engine == "other", ]',
    '})',
    'before <- others()',
    'library(vennabers)',
    'entries <- parsnip::get_fit("vennabers")',
    'stopifnot(identical(others(), before), !anyDuplicated(entries[c("engine", "mode")]), nrow(entries) == 6L)',
    'data <- data.frame(x = sin(1:80), truth = factor(rep(c("yes", "no", "no", "yes"), 20)))',
    'base <- workflows::workflow() |> workflows::add_formula(truth ~ x) |> workflows::add_model(parsnip::logistic_reg(engine = "glm"))',
    'spec <- calibrated_workflow(base, "truth", seed = 42)',
    'stopifnot(parsnip::case_weights_allowed(workflows::extract_spec_parsnip(spec)))',
    'fit <- generics::fit(spec, data)',
    'stopifnot(identical(predict(fit, data, type = "prob"), venn_abers_details(fit, data)$prediction))',
    # model_adapter() takes weights since 1.2 as well.
    'adapter <- model_adapter("classification", fit = function(x, y, weights) { stopifnot(is.double(weights)); levels(y) },',
    '  predict = function(object, new_data) matrix(.5, nrow(new_data), 2L, dimnames = list(NULL, object)))',
    'data$w <- hardhat::importance_weights(rep(c(1, 2), 40))',
    'spec <- calibrated_workflow(workflows::update_model(base, adapter), "truth", seed = 42)',
    'fit <- generics::fit(workflows::add_case_weights(spec, w), data)',
    'stopifnot(nrow(parsnip::get_fit("vennabers_adapter")) == 4L, nrow(predict(fit, data)) == 80L)'),
    attach = FALSE)
})
