# vennabers reads a few undocumented parts of tidymodels packages (ADR 0003).
# When a release renames one, the public functions must stop and name the
# package, its version and the missing element. Without the check, `$` returns
# NULL and the change passes unnoticed or fails somewhere else. Each test gives
# a public function an upstream object as such a release would build it.

expect_layout_error <- function(expr, package, element) {
  literal <- function(...) paste0("\\Q", ..., "\\E")
  testthat::expect_error(expr, paste0(literal("Unsupported ", package, " ", utils::packageVersion(package), ": "),
    ".* has no ", literal("`", element, "`")), perl = TRUE, info = element)
}
rename_element <- function(x, from, to = paste0("new_", from)) {
  stopifnot(from %in% names(x))
  names(x)[names(x) == from] <- to
  x
}
# As rename_element(), for an element inside the element that `path` leads to.
rename_at <- function(x, path, from) {
  if (!length(path)) return(rename_element(x, from))
  x[[path[[1L]]]] <- rename_at(x[[path[[1L]]]], path[-1L], from)
  x
}

layout_data <- function() {
  data.frame(x = sin(1:120) + rep(c(1, 0, 0, 1), 30), z = cos(1:120),
             truth = factor(rep(c("a", "b", "b", "a"), 30)))
}
layout_base <- function(model = parsnip::logistic_reg(engine = "glm")) {
  workflows::workflow() |> workflows::add_formula(truth ~ x + z) |> workflows::add_model(model)
}
layout_recipe <- function(data = layout_data()) {
  recipes::recipe(truth ~ x + z, data) |> recipes::step_normalize(x)
}
# Both searches choose the degree of a recipe step.
layout_search <- function(method, ...) {
  base <- workflows::workflow() |>
    workflows::add_recipe(recipes::recipe(truth ~ x, layout_data()) |>
      recipes::step_poly(x, degree = tune::tune("degree"))) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  folds <- function(d) rsample::vfold_cv(d, v = 2L)
  model <- if (method == "grid") list(method = "grid", grid = data.frame(degree = 1:2), resamples = folds) else
    list(method = "bayes", initial = 2L, iter = 1L, param_info = dials::parameters(integer_param("degree", 2L)),
         resamples = folds)
  calibrated_workflow(base, "truth", seed = 1, tuning = list(strategy = "two_stage", model = c(model, list(...))))
}

testthat::test_that("a changed progress state of tune stops both searches", {
  skip_if_no_integration("tune")
  current <- utils::getFromNamespace("tune_env", "tune")
  elements <- c("progress_env", "progress_catalog", "progress_active", "progress_started")
  for (method in c("grid", "bayes")) for (element in elements) local({
    renamed <- list2env(rename_element(as.list(current), element))
    testthat::local_mocked_bindings(tune_env = renamed, .package = "tune")
    expect_layout_error(generics::fit(layout_search(method), layout_data()), "tune", element)
  })
  testthat::local_mocked_bindings(tune_env = NULL, .package = "tune")
  expect_layout_error(generics::fit(layout_search("grid"), layout_data()), "tune", "tune_env")
})

testthat::test_that("a yardstick column cache that a search cannot clear stops both searches", {
  skip_if_no_integration("tune")
  # A yardstick release may drop the functions mocked here without harm.
  testthat::skip_on_cran()
  # As if yardstick kept its cache outside tune's environment.
  cache <- new.env()
  testthat::local_mocked_bindings(
    is_known_selection = function(expr_name) expr_name %in% names(cache),
    get_known_selection = function(expr_name) cache[[expr_name]],
    set_known_selection = function(expr_name, out) assign(expr_name, out, envir = cache),
    .package = "yardstick")
  for (method in c("grid", "bayes")) {
    expect_layout_error(generics::fit(layout_search(method), layout_data()), "yardstick", "known_selections")
  }
  # A release without a cache is no problem.
  testthat::local_mocked_bindings(is_known_selection = function(expr_name) FALSE, .package = "yardstick")
  testthat::expect_s3_class(generics::fit(layout_search("grid"), layout_data()), "workflow")
})

testthat::test_that("a metric set without readable metrics is refused as report metrics", {
  skip_if_no_integration("tune")
  reports <- yardstick::metric_set(yardstick::brier_class, yardstick::accuracy)
  attributes(reports) <- rename_element(attributes(reports), "metrics")
  for (method in c("grid", "bayes")) {
    expect_layout_error(layout_search(method, report_metrics = reports), "yardstick", "metrics")
  }
})

testthat::test_that("case weights of a base workflow are found under any wording of workflows", {
  skip_if_no_integration()
  data <- layout_data()
  data$w <- hardhat::importance_weights(rep(1:4, 30))
  weighted <- workflows::add_case_weights(layout_base(), w)
  original <- workflows::remove_case_weights
  testthat::local_mocked_bindings(remove_case_weights = function(x) {
    withCallingHandlers(original(x), warning = function(w) {
      warning("Nothing to remove.", call. = FALSE)
      invokeRestart("muffleWarning")
    })
  }, .package = "workflows")
  testthat::expect_no_warning(accepted <- calibrated_workflow(layout_base(), "truth"))
  testthat::expect_s3_class(accepted, "workflow")
  expect_error_text(calibrated_workflow(weighted, "truth"), "base workflow must not carry case weights")
  # A release without the warning leaves no way to tell the two apart.
  testthat::local_mocked_bindings(remove_case_weights = function(x) suppressWarnings(original(x)), .package = "workflows")
  for (base in list(layout_base(), weighted)) {
    expect_layout_error(calibrated_workflow(base, "truth"), "workflows", "no case weights")
  }
})

testthat::test_that("the warning of a workflow without case weights is read once and compared again when it changes", {
  skip_if_no_integration()
  data <- layout_data()
  data$w <- hardhat::importance_weights(rep(1:4, 30))
  weighted <- workflows::add_case_weights(layout_base(), w)
  original <- workflows::remove_case_weights
  empty <- 0L
  testthat::local_mocked_bindings(remove_case_weights = function(x) {
    if (!length(x$pre$actions)) empty <<- empty + 1L
    original(x)
  }, .package = "workflows")
  for (i in 1:3) calibrated_workflow(layout_base(), "truth")
  testthat::expect_identical(empty, 1L)
  # cli formats the warning for the console, so its text can change in a session.
  for (options in list(list(cli.num_colors = 1L), list(cli.num_colors = 256L), list(cli.num_colors = 1L, cli.width = 20L))) {
    withr::with_options(options, {
      testthat::expect_s3_class(calibrated_workflow(layout_base(), "truth"), "workflow")
      expect_error_text(calibrated_workflow(weighted, "truth"), "base workflow must not carry case weights")
    })
  }
})

testthat::test_that("changed workflow actions stop the fit that reads them", {
  skip_if_no_integration()
  data <- layout_data()
  variables <- workflows::workflow() |> workflows::add_variables(truth, c(x, z)) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  variables <- rename_at(variables, list("pre", "actions", "variables", "variables"), "outcomes")
  expect_layout_error(generics::fit(calibrated_workflow(variables, "truth", seed = 1), data), "workflows", "outcomes")

  # Without its blueprint, the recipe of a class pair would silently get the default one.
  data$truth <- factor(rep(c("a", "b", "c"), 40))
  pairwise <- workflows::workflow() |> workflows::add_recipe(layout_recipe(data)) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  fit_pairs <- function(base) generics::fit(calibrated_workflow(base, "truth", classification = "ovo",
    model_training = "pairwise", seed = 1), data)
  expect_layout_error(fit_pairs(rename_at(pairwise, list("pre", "actions", "recipe"), "blueprint")),
    "workflows", "blueprint")
})

testthat::test_that("a schema fit whose weight column cannot be read stops at prediction", {
  skip_if_no_integration("tune")
  data <- layout_data()
  schema <- venn_abers_schema(data, "truth")
  data <- venn_abers_encode(data, schema)
  data$w <- hardhat::importance_weights(rep(1:4, 30))
  base <- workflows::workflow() |> workflows::add_formula(vaV0003 ~ vaV0001 + vaV0002) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  spec <- workflows::add_case_weights(calibrated_workflow(base, "vaV0003", schema = schema, seed = 1), w)
  fitted <- generics::fit(spec, data)
  path <- list("pre", "actions", "case_weights")
  expect_layout_error(predict(rename_at(fitted, path, "col"), data, type = "prob"), "workflows", "col")
  expect_layout_error(venn_abers_details(rename_at(fitted, path, "col"), data), "workflows", "col")
  expect_layout_error(tune::outcome_names(rename_at(spec, path, "col"), data = data), "workflows", "col")
})

testthat::test_that("a base recipe with a changed layout is refused at construction", {
  skip_if_no_integration()
  base <- function(recipe) workflows::workflow() |> workflows::add_recipe(recipe) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  recipe <- layout_recipe()
  for (element in c("var_info", "steps", "template")) {
    expect_layout_error(calibrated_workflow(base(rename_element(recipe, element)), "truth"), "recipes", element)
  }
  for (column in c("variable", "role")) {
    expect_layout_error(calibrated_workflow(base(rename_at(recipe, list("var_info"), column)), "truth"), "recipes", column)
  }
})

testthat::test_that("a frozen recipe with a changed layout is refused", {
  skip_if_no_integration()
  data <- layout_data()
  schema <- venn_abers_schema(data, "truth")
  encoded <- venn_abers_encode(data, schema)
  outcome <- unname(schema$columns["truth"])
  recipe <- recipes::recipe(encoded) |>
    recipes::update_role(-tidyselect::all_of(outcome), new_role = "predictor") |>
    recipes::update_role(tidyselect::all_of(outcome), new_role = "outcome")
  fitted <- workflows::workflow() |> workflows::add_recipe(recipe) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm")) |>
    generics::fit(encoded[1:60, ])
  adopt <- function(workflow) calibrate_workflow(workflow, encoded[61:120, ], outcome, schema = schema)
  testthat::expect_s3_class(adopt(fitted), "vennabers_frozen")
  for (element in c("template", "var_info")) {
    expect_layout_error(adopt(rename_at(fitted, list("pre", "actions", "recipe", "recipe"), element)), "recipes", element)
  }
})

testthat::test_that("a class pair stops when its classes do not reach the prototype of the recipe", {
  skip_if_no_integration()
  data <- layout_data()
  data$truth <- factor(rep(c("a", "b", "c"), 40))
  spec <- function(recipe) calibrated_workflow(workflows::workflow() |> workflows::add_recipe(recipe) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm")), "truth", classification = "ovo",
    model_training = "pairwise", seed = 1)
  # A recipe saved before recipes 1.1.0 has no prototype, and none is needed.
  old <- layout_recipe(data)
  old$ptype <- NULL
  testthat::expect_s3_class(generics::fit(spec(old), data), "workflow")
  # A release that stores the prototype elsewhere has a getter that finds it.
  renamed <- rename_element(layout_recipe(data), "ptype")
  testthat::local_mocked_bindings(recipes_ptype = function(x, ...) x$new_ptype, .package = "recipes")
  expect_layout_error(generics::fit(spec(renamed), data), "recipes", "ptype")
})

testthat::test_that("a split with a changed layout stops every use of its data", {
  skip_if_no_integration("tune")
  data <- layout_data()
  split <- rename_element(positional_va(data), "data")
  expect_layout_error(generics::fit(calibrated_workflow(layout_base(), "truth", splits = split), data), "rsample", "data")
  expect_layout_error(local_calibration_splits(list(split), names(data)), "rsample", "data")
  folds <- rsample::vfold_cv(data[c("x", "truth")], v = 2L)
  folds$splits <- lapply(folds$splits, rename_element, "data")
  spec <- calibrated_workflow(layout_base(), "truth", seed = 1,
    postprocessing = list(method = "sigmoid", sigmoid_input = "probability", strategy = "ensemble", splits = function(d) folds))
  expect_layout_error(generics::fit(spec, data), "rsample", "data")
})

testthat::test_that("a supplied Tailor with a changed layout is refused at construction", {
  skip_if_no_integration("tailor", "probably")
  post <- list(method = "tailor_logistic", strategy = "holdout", prop = .3)
  canonical <- tailor::tailor() |> tailor::adjust_probability_calibration(method = "logistic", smooth = FALSE)
  supplied <- workflows::add_tailor(layout_base(), canonical)
  tailor <- list("post", "actions", "tailor", "tailor")
  configure <- function(path, element) {
    calibrated_workflow(rename_at(supplied, path, element), "truth", postprocessing = post)
  }
  for (element in c("type", "adjustments", "columns", "ptype")) {
    expect_layout_error(configure(tailor, element), "tailor", element)
  }
  expect_layout_error(configure(c(tailor, "adjustments", 1L), "arguments"), "tailor", "arguments")
})

testthat::test_that("a learned Tailor state with a changed layout stops the fit", {
  skip_if_no_integration("tailor", "probably")
  spec <- calibrated_workflow(layout_base(), "truth", seed = 1,
    postprocessing = list(method = "tailor_logistic", strategy = "holdout", prop = .3))
  original <- utils::getS3method("fit", "tailor", envir = asNamespace("tailor"))
  on.exit(registerS3method("fit", "tailor", original, envir = asNamespace("generics")), add = TRUE)
  # Where the renamed element lies in the fitted Tailor.
  step <- list("adjustments", 1L)
  learned <- c(step, "results", "fit")
  paths <- list(adjustments = list(), arguments = step, results = step, fit = c(step, "results"),
    estimates = learned, estimate = c(learned, "estimates", 1L))
  for (element in names(paths)) {
    registerS3method("fit", "tailor", function(object, ...) {
      rename_at(original(object, ...), paths[[element]], element)
    }, envir = asNamespace("generics"))
    expect_layout_error(generics::fit(spec, layout_data()),
      if (startsWith(element, "estimate")) "probably" else "tailor", element)
  }
})

testthat::test_that("a frozen Tailor with a changed layout does not hide its adjustments", {
  skip_if_no_integration("tailor")
  data <- layout_data()
  threshold <- tailor::tailor() |> tailor::adjust_probability_threshold(threshold = .3)
  fitted <- generics::fit(workflows::add_tailor(layout_base(), threshold), data[1:60, ])
  renamed <- rename_at(fitted, list("post", "actions", "tailor", "tailor"), "adjustments")
  # Without the check this threshold would be dropped silently.
  expect_layout_error(calibrate_workflow(renamed, data[61:120, ], "truth"), "tailor", "adjustments")
})

testthat::test_that("a Venn-Abers step stops when tailor builds or reads its steps differently", {
  skip_if_no_integration("tailor")
  p <- stats::plogis(sin(1:60))
  data <- tibble::tibble(truth = factor(rep(c("a", "b", "b"), 20)), .pred_class = truth, .pred_a = p, .pred_b = 1 - p)
  fit_step <- function(x) generics::fit(x, data, outcome = c(truth), estimate = c(.pred_class), probabilities = c(.pred_a, .pred_b))
  for (element in c("type", "adjustments", "columns", "ptype")) {
    expect_layout_error(adjust_venn_abers_probability(rename_element(tailor::tailor(), element)), "tailor", element)
  }
  custom <- tailor::adjust_predictions_custom(tailor::tailor(), .pred_a = .pred_a)
  expect_layout_error(adjust_venn_abers_probability(rename_at(custom, list("adjustments", 1L), "outputs")), "tailor", "outputs")
  # Without this check, a renamed `requires_fit` would let workflows skip C.
  original <- tailor::adjust_predictions_custom
  for (element in c("inputs", "outputs", "arguments", "results", "trained", "requires_fit")) local({
    testthat::local_mocked_bindings(adjust_predictions_custom = function(...) {
      rename_at(original(...), list("adjustments", 1L), element)
    }, .package = "tailor")
    expect_layout_error(adjust_venn_abers_probability(tailor::tailor()), "tailor", element)
  })
  added <- adjust_venn_abers_probability(custom)
  expect_layout_error(fit_step(rename_at(added, list("adjustments", 2L), "arguments")), "tailor", "arguments")
  fitted <- fit_step(added)
  for (element in c("arguments", "results")) {
    expect_layout_error(predict(rename_at(fitted, list("adjustments", 2L), element), data), "tailor", element)
  }
  expect_layout_error(predict(rename_at(fitted, list("columns"), "estimate"), data), "tailor", "estimate")

  # The numeric step shares these readers; the last loop shows that it uses them.
  numeric <- tibble::tibble(truth = sin(1:60), .pred = cos(1:60))
  fit_numeric <- function(x) generics::fit(x, numeric, outcome = c(truth), estimate = c(.pred))
  for (element in c("type", "adjustments", "columns", "ptype")) {
    expect_layout_error(adjust_venn_abers_numeric(rename_element(tailor::tailor(), element)), "tailor", element)
  }
  expect_layout_error(adjust_venn_abers_numeric(rename_at(custom, list("adjustments", 1L), "outputs")), "tailor", "outputs")
  step <- adjust_venn_abers_numeric(tailor::tailor())
  expect_layout_error(fit_numeric(rename_at(step, list("adjustments", 1L), "arguments")), "tailor", "arguments")
  expect_layout_error(predict(rename_at(fit_numeric(step), list("adjustments", 1L), "results"), numeric), "tailor", "results")
  expect_layout_error(predict(rename_at(fit_numeric(step), list("columns"), "estimate"), numeric), "tailor", "estimate")
})

testthat::test_that("a Venn-Abers calibration stops when probably builds or reads calibrations differently", {
  skip_if_no_integration("probably")
  p <- stats::plogis(sin(1:60))
  cases <- list(classes = data.frame(truth = factor(rep(c("a", "b", "b"), 20)), .pred_a = p, .pred_b = 1 - p),
    numbers = data.frame(truth = sin(1:60), .pred = cos(1:60)))
  original <- probably::cal_estimate_none
  mock <- function(changed) testthat::local_mocked_bindings(cal_estimate_none = function(...) changed(original(...)),
    .package = "probably", .env = parent.frame())
  for (case in names(cases)) {
    data <- cases[[case]]
    for (element in c("type", "method", "truth", "levels", "rows", "source_class", "estimates")) local({
      mock(function(calibration) rename_element(calibration, element))
      expect_layout_error(cal_estimate_venn_abers(data, truth), "probably", element)
    })
    # cal_adjust() and print() would dispatch on another class.
    local({
      mock(function(calibration) structure(calibration, class = c("cal_estimate_none", "calibration")))
      expect_layout_error(cal_estimate_venn_abers(data, truth), "probably", "cal_object")
    })
    fitted <- cal_estimate_venn_abers(data, truth)
    expect_layout_error(probably::cal_apply(data, rename_element(fitted, "estimates")), "probably", "estimates")
    expect_layout_error(probably::cal_apply(data, rename_at(fitted, list("estimates", 1L), "estimate")), "probably", "estimate")
  }
  # Without its generic, probably would never call the method of vennabers.
  local({
    present <- base::get0
    testthat::local_mocked_bindings(get0 = function(x, ...) if (!identical(x, "cal_adjust")) present(x, ...), .package = "base")
    expect_layout_error(cal_estimate_venn_abers(cases$classes, truth), "probably", "cal_adjust")
  })
})

testthat::test_that("a changed parsnip registry is not taken for a foreign registration", {
  skip_if_no_integration()
  original <- parsnip::get_fit
  mock <- function(changed) testthat::local_mocked_bindings(get_fit = function(model) changed(original(model)),
    .package = "parsnip", .env = parent.frame())
  in_functions <- function(path, element) function(fits) {
    fits$value <- lapply(fits$value, rename_at, path, element)
    fits
  }
  cases <- list(value = function(fits) rename_element(fits, "value"), func = in_functions(list(), "func"),
    fun = in_functions(list("func"), "fun"))
  for (element in names(cases)) local({
    mock(cases[[element]])
    expect_layout_error(calibrated_workflow(layout_base(), "truth"), "parsnip", element)
  })
})

testthat::test_that("a changed parsnip registry stops the replacement of an earlier registration", {
  skip_if_no_integration()
  original <- parsnip::get_from_env
  tables <- paste0("vennabers", c("_fit", "_encoding", "_predict"))
  registered <- lapply(tables, original)
  # As after an update in the same session: the entries differ from the known ones.
  parsnip::set_env_val("vennabers_fit", registered[[1L]][-1L, ])
  before <- lapply(tables, original)
  for (table in tables) for (column in c("engine", "mode")) local({
    testthat::local_mocked_bindings(get_from_env = function(items) {
      if (identical(items, table)) rename_element(original(items), column) else original(items)
    }, .package = "parsnip")
    expect_layout_error(calibrated_workflow(layout_base(), "truth"), "parsnip", column)
    # Nothing was removed before the error.
    testthat::expect_identical(lapply(tables, original), before)
  })
  # With the known layout the registration is completed again.
  testthat::expect_s3_class(calibrated_workflow(layout_base(), "truth"), "workflow")
  testthat::expect_setequal(paste(parsnip::get_fit("vennabers")$engine, parsnip::get_fit("vennabers")$mode),
    paste(registered[[1L]]$engine, registered[[1L]]$mode))
})

testthat::test_that("a changed parsnip translation stops the check of the GLM family", {
  skip_if_no_integration()
  original <- parsnip::translate
  paths <- list(method = list(), fit = list("method"), args = list("method", "fit"), family = list("method", "fit", "args"))
  for (element in names(paths)) local({
    testthat::local_mocked_bindings(translate = function(x, ...) rename_at(original(x, ...), paths[[element]], element),
      .package = "parsnip")
    expect_layout_error(calibrated_workflow(layout_base(), "truth",
      postprocessing = list(method = "sigmoid", sigmoid_input = "glm_link", strategy = "holdout", prop = .3)),
      "parsnip", element)
  })
})

testthat::test_that("a changed model specification stops the search that sets its parameters", {
  skip_if_no_integration("tune")
  original <- parsnip::new_model_spec
  testthat::local_mocked_bindings(new_model_spec = function(cls, ...) {
    spec <- original(cls, ...)
    if (cls == "vennabers_grid") rename_element(spec, "eng_args") else spec
  }, .package = "parsnip")
  expect_layout_error(generics::fit(layout_search("bayes"), layout_data()), "parsnip", "eng_args")
  # tune finalizes a proxy with update().
  proxy <- parsnip::new_model_spec("vennabers_grid", args = list(), eng_args = NULL, mode = "classification",
    method = NULL, engine = "proxy")
  expect_layout_error(stats::update(proxy, candidate_id = "model_001"), "parsnip", "eng_args")
})

testthat::test_that("a base recipe that does not take the case weights stops", {
  skip_if_no_integration()
  data <- layout_data()
  data$w <- hardhat::importance_weights(rep(1:3, 40))
  fit_recipe <- function(recipe) {
    base <- workflows::workflow() |> workflows::add_recipe(recipe) |>
      workflows::add_model(parsnip::logistic_reg(engine = "glm"))
    generics::fit(workflows::add_case_weights(calibrated_workflow(base, "truth", seed = 1), w), data)
  }
  expect_layout_error(fit_recipe(rename_element(layout_recipe(data), "term_info")), "recipes", "term_info")
  # A recipe saved before recipes 1.1.0 has no prototype, and none is needed.
  old <- layout_recipe(data)
  old$ptype <- NULL
  testthat::expect_s3_class(fit_recipe(old), "workflow")
  renamed <- rename_element(layout_recipe(data), "ptype")
  testthat::local_mocked_bindings(recipes_ptype = function(x, ...) x$new_ptype, .package = "recipes")
  expect_layout_error(fit_recipe(renamed), "recipes", "ptype")
})
