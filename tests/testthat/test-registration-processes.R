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
