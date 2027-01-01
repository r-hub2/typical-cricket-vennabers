# Case weights together with a schema (ADR 0005). The weight column joins the
# data after encoding and is no part of the schema. Only the calibrated workflow
# knows its name, so every check of the encoded columns has to ask it.

# Names that need a schema. Weights of zero and of very different size.
named_data <- function(task, n = 90L) {
  x <- sin(1:n)
  z <- cos(1:n * 1.7)
  noise <- cos(1:n * 2.3)
  truth <- switch(task,
    regression = x + z / 2 + cos(1:n) / 3,
    binary = factor(ifelse(x + noise > 0, ".pred_yes", "a b"), levels = c("a b", ".pred_yes")),
    factor(c("a b", ".pred_yes", "class")[1L + (x + noise > -.3) + (x + noise + z > .4)], levels = c("a b", ".pred_yes", "class")))
  stats::setNames(data.frame(x, z, truth), c("vaV0002", "a b", ".pred_class"))
}
row_weights <- hardhat::importance_weights(rep(c(0, 1, 2, 5, .5), 18))

# What venn_abers_encode() has to produce, written out without it.
encoded_by_hand <- function(data) {
  names(data) <- c("vaV0001", "vaV0002", "vaV0003")
  if (is.factor(data$vaV0003)) levels(data$vaV0003) <- c("vaL0001", "vaL0002", "vaL0003")[seq_along(levels(data$vaV0003))]
  data
}
with_weights <- function(data) {
  data$w <- row_weights
  data
}

schema_tasks <- function() {
  tree <- parsnip::decision_tree(mode = "classification", engine = "rpart", min_n = 5)
  logistic <- parsnip::logistic_reg(engine = "glm")
  list(
    binary = list(model = logistic),
    ovo = list(model = tree, classification = "ovo"),
    ovr = list(model = tree, classification = "ovr"),
    pairwise = list(model = logistic, classification = "ovo", model_training = "pairwise"),
    regression = list(model = parsnip::linear_reg(engine = "lm")))
}
# The three kinds of preprocessor. `data` is encoded; with the weight column in
# it, the recipe knows that column.
schema_base <- function(model, data, kind = "formula") {
  flow <- workflows::add_model(workflows::workflow(), model)
  switch(kind,
    formula = workflows::add_formula(flow, vaV0003 ~ .),
    variables = workflows::add_variables(flow, vaV0003, c(vaV0001, vaV0002)),
    recipe = workflows::add_recipe(flow, recipes::recipe(vaV0003 ~ ., data) |>
      recipes::step_normalize(recipes::all_numeric_predictors())))
}
# glm warns about non-integer successes.
fit_quietly <- function(...) suppressWarnings(generics::fit(...))
resample_quietly <- function(spec, folds, ...) {
  withr::with_seed(4, suppressMessages(suppressWarnings(tune::fit_resamples(spec, folds, ...,
    control = tune::control_resamples(save_pred = TRUE)))))
}
learned_state <- function(fitted) workflows::extract_fit_engine(fitted)
learned_sources <- function(state) {
  models <- if (is.null(state$pair_models)) state$models else unlist(lapply(state$pair_models, `[[`, "models"), recursive = FALSE)
  lapply(unname(models), function(model) {
    engine <- workflows::extract_fit_engine(model)
    if (inherits(engine, "rpart")) engine$frame else stats::coef(engine)
  })
}
# The outputs carry the schema as an attribute; the values must agree.
values_of <- function(x) {
  attr(x, "vennabers_schema") <- NULL
  if (is.list(x) && !is.data.frame(x)) x <- lapply(x, function(part) if (is.data.frame(part)) values_of(part) else part)
  x
}
# A weighted binary specification with its schema, data and plain data.
weighted_schema_case <- function(kind = "formula", ...) {
  original <- named_data("binary")
  schema <- venn_abers_schema(original, ".pred_class")
  plain <- venn_abers_encode(original, schema)
  data <- with_weights(plain)
  base <- schema_base(parsnip::logistic_reg(engine = "glm"), if (kind == "own") data else plain,
    if (kind == "own") "recipe" else kind)
  spec <- calibrated_workflow(base, schema$encoded_outcome, schema = schema, seed = 1, ...)
  list(original = original, schema = schema, plain = plain, data = data, base = base, unweighted = spec,
    spec = workflows::add_case_weights(spec, w))
}

testthat::test_that("a weighted fit with a schema equals the fit on data encoded by hand", {
  skip_if_no_integration("rpart")
  tasks <- schema_tasks()
  for (task in names(tasks)) {
    original <- named_data(task)
    options <- tasks[[task]][-1L]
    schema <- do.call(venn_abers_schema, c(list(original, ".pred_class"), options["classification" == names(options)]))
    encoded <- with_weights(venn_abers_encode(original, schema))
    by_hand <- with_weights(encoded_by_hand(original))
    # The weight column is no part of the schema.
    testthat::expect_named(schema$columns, names(original))
    new <- encoded_by_hand(original)[c(1:4, 41:44), 1:2]
    for (method in c("inductive", "cross")) for (model in c("matched", "full")) {
      label <- paste(task, method, model)
      arguments <- c(options, list(method = method, prediction_model = model, seed = 1), if (method == "cross") list(v = 3))
      specify <- function(data, ...) {
        base <- schema_base(tasks[[task]]$model, encoded_by_hand(original), if (method == "cross") "recipe" else "formula")
        do.call(calibrated_workflow, c(list(base, "vaV0003", ...), arguments))
      }
      fitted <- fit_quietly(workflows::add_case_weights(specify(schema = schema), w), encoded)
      reference <- fit_quietly(workflows::add_case_weights(specify(), w), by_hand)
      state <- learned_state(fitted)
      expected <- learned_state(reference)
      testthat::expect_identical(state$schema, schema, info = label)
      same <- intersect(c("folds", "sources", "calibration", "calibrator", "case_weights", "predictors", "columns",
        "class_levels", "event_class"), names(expected))
      testthat::expect_true("case_weights" %in% same, info = label)
      testthat::expect_identical(unclass(state)[same], unclass(expected)[same], info = label)
      testthat::expect_identical(learned_sources(state), learned_sources(expected), info = label)
      testthat::expect_identical(values_of(predict(fitted, new)), predict(reference, new), info = label)
      testthat::expect_identical(values_of(venn_abers_details(fitted, new)), venn_abers_details(reference, new), info = label)
      # The weights matter here.
      unweighted <- fit_quietly(specify(schema = schema), encoded[names(encoded) != "w"])
      testthat::expect_false(identical(learned_sources(learned_state(unweighted)), learned_sources(state)), info = label)
    }
  }
})

testthat::test_that("postprocessing with weights and a schema equals the fit on data encoded by hand", {
  skip_if_no_integration("tune", "tailor", "probably", "nnet", "rpart")
  sigmoid <- list(method = "sigmoid", sigmoid_input = "probability")
  posts <- list(binary = sigmoid, ovo = list(method = "tailor_multinomial"), ovr = list(method = "tailor_multinomial"),
    pairwise = list(method = "tailor_logistic"), regression = list(method = "isotonic_numeric"))
  procedures <- list(list(method = "inductive", inner = list(strategy = "ensemble", v = 2)),
    list(method = "cross", v = 2, prediction_model = "full", inner = list(strategy = "holdout", prop = .4)))
  tasks <- schema_tasks()
  # The records of B, P and the postprocessor, also inside the details, name the schema.
  no_schema <- function(x) {
    if (!is.list(x) || is.data.frame(x)) return(x)
    x$schema <- NULL
    lapply(x, no_schema)
  }
  records <- function(state) no_schema(if (is.null(state$pair_models)) state$postprocessing else lapply(state$pair_models, `[[`, "postprocessing"))
  for (task in names(tasks)) for (procedure in procedures) {
    label <- paste(task, procedure$method)
    # Enough rows for all classes in every B and P.
    original <- named_data(task, 270L)
    options <- tasks[[task]][-1L]
    schema <- do.call(venn_abers_schema, c(list(original, ".pred_class"), options["classification" == names(options)]))
    encoded <- venn_abers_encode(original, schema)
    by_hand <- encoded_by_hand(original)
    encoded$w <- by_hand$w <- hardhat::importance_weights(rep(as.double(row_weights), 3))
    specify <- function(...) do.call(calibrated_workflow, c(
      list(schema_base(tasks[[task]]$model, by_hand), "vaV0003", ..., postprocessing = c(posts[[task]], procedure$inner), seed = 1),
      options, procedure[names(procedure) != "inner"]))
    fitted <- fit_quietly(workflows::add_case_weights(specify(schema = schema), w), encoded)
    reference <- fit_quietly(workflows::add_case_weights(specify(), w), by_hand)
    testthat::expect_identical(records(learned_state(fitted)), records(learned_state(reference)), info = label)
    testthat::expect_identical(learned_state(fitted)$case_weights, learned_state(reference)$case_weights, info = label)
    new <- by_hand[c(1:4, 41:44), ]
    type <- if (task == "regression") "numeric" else "prob"
    testthat::expect_identical(values_of(predict(fitted, by_hand, type = type)), predict(reference, by_hand, type = type), info = label)
    testthat::expect_identical(no_schema(values_of(venn_abers_details(fitted, new))), no_schema(venn_abers_details(reference, new)), info = label)
    # The weights matter here.
    unweighted <- fit_quietly(specify(schema = schema), encoded[names(encoded) != "w"])
    testthat::expect_false(identical(predict(unweighted, by_hand[1:2], type = type), predict(fitted, by_hand[1:2], type = type)), info = label)
  }
  # Outer resampling takes the same path.
  case <- weighted_schema_case(postprocessing = c(sigmoid, strategy = "holdout", prop = .4))
  folds <- withr::with_seed(2, rsample::vfold_cv(case$data, v = 2))
  outer <- resample_quietly(case$spec, folds)
  testthat::expect_false(any(tune::collect_notes(outer)$type == "error"))
  found <- tune::collect_predictions(outer)
  first <- predict(fit_quietly(case$spec, rsample::analysis(folds$splits[[1L]])), rsample::assessment(folds$splits[[1L]]), type = "prob")
  testthat::expect_identical(found$.pred_vaL0001[found$id == "Fold1"], first$.pred_vaL0001)
})

testthat::test_that("predictions accept new data with and without the weight column", {
  skip_if_no_integration()
  for (kind in c("formula", "variables", "recipe", "own")) {
    case <- weighted_schema_case(kind)
    fitted <- fit_quietly(case$spec, case$data)
    new <- case$plain[1:6, 1:2]
    weighted <- case$data[1:6, c("vaV0001", "w", "vaV0002")]
    for (type in c("prob", "class")) {
      expected <- predict(fitted, new, type = type)
      testthat::expect_identical(predict(fitted, weighted, type = type), expected, info = kind)
      # With the truth, as an assessment set has it.
      testthat::expect_identical(predict(fitted, case$data[1:6, ], type = type), expected, info = kind)
      testthat::expect_identical(predict(fitted, case$plain[1:6, ], type = type), expected, info = kind)
    }
    testthat::expect_identical(predict(fitted, weighted[0L, ], type = "prob"), predict(fitted, new[0L, ], type = "prob"), info = kind)
    testthat::expect_identical(predict(fitted, weighted, type = "prob", loss = "brier"),
      predict(fitted, new, type = "prob", loss = "brier"), info = kind)
    testthat::expect_identical(venn_abers_details(fitted, weighted), venn_abers_details(fitted, new), info = kind)
    augmented <- generics::augment(fitted, case$data[1:6, ])
    testthat::expect_identical(augmented$.pred_vaL0001, predict(fitted, new, type = "prob")$.pred_vaL0001, info = kind)
  }
})

testthat::test_that("the weight column is found however add_case_weights() selects it", {
  skip_if_no_integration("tune")
  case <- weighted_schema_case()
  expected <- predict(fit_quietly(case$spec, case$data), case$plain, type = "prob")
  folds <- withr::with_seed(2, rsample::vfold_cv(case$data, v = 2))
  column <- "w"
  for (spec in list(workflows::add_case_weights(case$unweighted, "w"),
                    workflows::add_case_weights(case$unweighted, tidyselect::all_of(column)),
                    workflows::add_case_weights(case$unweighted, tidyselect::where(hardhat::is_case_weights)),
                    # Position 4 is no column of data without weights.
                    workflows::add_case_weights(case$unweighted, 4))) {
    fitted <- fit_quietly(spec, case$data)
    testthat::expect_identical(predict(fitted, case$data, type = "prob"), expected)
    testthat::expect_identical(predict(fitted, case$plain, type = "prob"), expected)
    outer <- resample_quietly(spec, folds)
    testthat::expect_true(all(is.finite(tune::collect_metrics(outer)$mean)))
  }
})

testthat::test_that("a variable with the name of the weight column does not stand in for it", {
  skip_if_no_integration()
  withr::local_options(lifecycle_verbosity = "warning")
  case <- weighted_schema_case()
  # tidyselect would read a name that is no column as this variable, here as positions.
  w <- c(1, 2, 3, 4)
  fitted <- fit_quietly(workflows::add_case_weights(case$unweighted, w), case$data)
  testthat::expect_no_warning(predict(fitted, case$plain, type = "prob"))
  testthat::expect_no_warning(predict(fitted, case$data, type = "prob"))
  extra <- case$plain
  extra$v <- 1:90
  expect_error_text(predict(fitted, extra, type = "prob"), "New data must contain the schema's encoded predictor columns")
})

testthat::test_that("every other extra column is still an error", {
  skip_if_no_integration("tune")
  case <- weighted_schema_case()
  fitted <- fit_quietly(case$spec, case$data)
  unweighted <- generics::fit(case$unweighted, case$plain)
  columns <- "Data must contain the schema's encoded columns"
  new_columns <- "New data must contain the schema's encoded predictor columns"
  # A second weight column is not the declared one.
  for (extra in list(1:90, hardhat::importance_weights(1:90))) {
    data <- case$data
    data$v <- extra
    expect_error_text(generics::fit(case$spec, data), columns)
    expect_error_text(predict(fitted, data, type = "prob"), new_columns)
    expect_error_text(venn_abers_details(fitted, data), new_columns)
    folds <- withr::with_seed(2, rsample::vfold_cv(data, v = 2))
    expect_error_text(resample_quietly(case$spec, folds), columns)
  }
  # Without add_case_weights() the weight column is such a column too.
  expect_error_text(generics::fit(case$unweighted, case$data), columns)
  expect_error_text(predict(unweighted, case$data, type = "prob"), new_columns)
  expect_error_text(venn_abers_details(unweighted, case$data), new_columns)
  # A schema column stays required, also next to the weight column.
  expect_error_text(predict(fitted, case$data[c("vaV0001", "w")], type = "prob"), new_columns)
  expect_error_text(predict(fitted, as.matrix(case$plain[1:2]), type = "prob"), "`data` must be a data frame.")
  # A schema built from data with the weights makes them a predictor, which the outer workflow then takes away.
  original <- with_weights(case$original)
  schema <- venn_abers_schema(original, ".pred_class")
  spec <- calibrated_workflow(schema_base(parsnip::logistic_reg(engine = "glm"), case$plain), "vaV0003", schema = schema, seed = 1)
  error <- expect_error_text(generics::fit(workflows::add_case_weights(spec, vaV0004), venn_abers_encode(original, schema)), columns)
  testthat::expect_match(conditionMessage(error), "Case weights are no part of the schema", fixed = TRUE)
})

testthat::test_that("the schema binding is checked with weights as without", {
  skip_if_no_integration("tune")
  case <- weighted_schema_case()
  fitted <- fit_quietly(case$spec, case$data)
  foreign <- case$data
  attr(foreign, "vennabers_schema") <- venn_abers_schema(case$original, ".pred_class", event_level = "second")
  message <- "Object is bound to a different schema."
  expect_error_text(generics::fit(case$spec, foreign), message)
  expect_error_text(predict(fitted, foreign, type = "prob"), message)
  expect_error_text(venn_abers_details(fitted, foreign), message)
  split <- rsample::make_splits(list(analysis = 1:60, assessment = 61:90), foreign)
  expect_error_text(resample_quietly(case$spec, rsample::manual_rset(list(split), "one")), message)
})

testthat::test_that("outer resampling and last_fit() equal separate weighted fits", {
  skip_if_no_integration("tune", "yardstick", "rpart")
  tasks <- schema_tasks()
  for (task in names(tasks)) for (tibbles in c(FALSE, TRUE)) {
    original <- named_data(task)
    options <- tasks[[task]][-1L]
    schema <- do.call(venn_abers_schema, c(list(original, ".pred_class"), options["classification" == names(options)]))
    data <- with_weights(venn_abers_encode(original, schema))
    if (tibbles) data <- tibble::as_tibble(data)
    base <- schema_base(tasks[[task]]$model, encoded_by_hand(original))
    spec <- do.call(calibrated_workflow, c(list(base, "vaV0003", schema = schema, seed = 1), options)) |>
      workflows::add_case_weights(w)
    metrics <- if (task == "regression") yardstick::metric_set(yardstick::rmse) else yardstick::metric_set(yardstick::brier_class)
    predictions <- function(result) as.data.frame(tune::collect_predictions(result))
    numbers <- if (task == "regression") ".pred" else paste0(".pred_", schema$classes)
    expected <- function(split) {
      fitted <- fit_quietly(spec, rsample::analysis(split))
      as.data.frame(values_of(predict(fitted, rsample::assessment(split), type = if (task == "regression") "numeric" else "prob")))
    }
    folds <- withr::with_seed(2, rsample::vfold_cv(data, v = 2))
    outer <- resample_quietly(spec, folds, metrics = metrics)
    testthat::expect_false(any(tune::collect_notes(outer)$type == "error"), info = task)
    found <- predictions(outer)
    for (i in 1:2) {
      rows <- found[found$id == folds$id[i], numbers, drop = FALSE]
      testthat::expect_equal(rows, expected(folds$splits[[i]]), tolerance = 0, ignore_attr = "row.names", info = task)
    }
    split <- withr::with_seed(3, rsample::initial_split(data))
    last <- withr::with_seed(4, suppressMessages(suppressWarnings(tune::last_fit(spec, split, metrics = metrics))))
    testthat::expect_equal(predictions(last)[numbers], expected(split), tolerance = 0, ignore_attr = "row.names", info = task)
  }
})

testthat::test_that("a base recipe that knows the weight column works with a schema and in resampling", {
  skip_if_no_integration("tune")
  own <- weighted_schema_case("own")
  other <- weighted_schema_case("recipe")
  fitted <- fit_quietly(own$spec, own$data)
  testthat::expect_identical(learned_sources(learned_state(fitted)), learned_sources(learned_state(fit_quietly(other$spec, other$data))))
  folds <- withr::with_seed(2, rsample::vfold_cv(own$data, v = 2))
  resample <- function(spec, folds) {
    outer <- resample_quietly(spec, folds)
    testthat::expect_false(any(tune::collect_notes(outer)$type == "error"))
    tune::collect_predictions(outer)
  }
  testthat::expect_identical(resample(own$spec, folds), resample(other$spec, folds))
  # Without a schema tune reads the same selection.
  direct <- calibrated_workflow(own$base, "vaV0003", seed = 1)
  testthat::expect_identical(resample(workflows::add_case_weights(direct, w), folds)$.pred_vaL0001, resample(own$spec, folds)$.pred_vaL0001)
  # The calibrated workflow has to name the column of the recipe.
  message <- paste("The base recipe carries the case-weight column", sQuote("w"))
  expect_error_text(generics::fit(own$unweighted, own$data), message)
  expect_error_text(resample_quietly(own$unweighted, folds), message)
  expect_error_text(resample_quietly(direct, folds), message)
  # Any other column of the recipe that the schema does not have is an error at construction.
  data <- own$data
  data$v <- 1:90
  expect_error_text(calibrated_workflow(schema_base(parsnip::logistic_reg(engine = "glm"), data, "recipe"), "vaV0003", schema = own$schema),
    "Data must contain the schema's encoded columns")
})

testthat::test_that("split plans made from data with the weight column bind to the encoded rows", {
  skip_if_no_integration()
  case <- weighted_schema_case()
  split <- rsample::make_splits(list(analysis = 90:21, assessment = 1:20), case$data)
  prepared <- local_calibration_splits(list(split), names(case$plain))
  for (plan in list(split, prepared, function(data) rsample::make_splits(list(analysis = 90:21, assessment = 1:20), data))) {
    spec <- calibrated_workflow(case$base, "vaV0003", schema = case$schema, splits = plan)
    fitted <- fit_quietly(workflows::add_case_weights(spec, w), case$data)
    state <- learned_state(fitted)
    testthat::expect_identical(state$folds$Inductive1$analysis, 90:21)
    testthat::expect_identical(unname(workflows::extract_fit_engine(state$models[[1L]])$prior.weights), as.double(row_weights)[90:21])
  }
})

testthat::test_that("a fresh process resamples and predicts with weights and a schema", {
  skip_if_no_integration("tune")
  case <- weighted_schema_case()
  # Neither the formula nor the selection may load vennabers by its environment.
  formula <- stats::as.formula("vaV0003 ~ vaV0001 + vaV0002", env = globalenv())
  base <- workflows::workflow() |> workflows::add_model(parsnip::logistic_reg(engine = "glm")) |> workflows::add_formula(formula)
  spec <- calibrated_workflow(base, "vaV0003", schema = case$schema, seed = 1)
  spec <- rlang::inject(workflows::add_case_weights(spec, !!rlang::new_quosure(quote(w), globalenv())))
  folds <- withr::with_seed(2, rsample::vfold_cv(case$data, v = 2))
  fitted <- fit_quietly(spec, case$data)
  saved <- withr::local_tempfile(fileext = ".rds")
  saveRDS(list(spec = spec, folds = folds, fitted = fitted, data = case$data, resampled = tune::collect_predictions(resample_quietly(spec, folds)),
    predicted = predict(fitted, case$data, type = "prob")), saved)
  run_vennabers_process(attach = FALSE, c(
    paste0("s <- readRDS(", deparse(saved), ")"),
    "library(workflows)",
    "stopifnot(identical(predict(s$fitted, s$data, type = 'prob'), s$predicted))",
    "outer <- withr::with_seed(4, suppressMessages(suppressWarnings(tune::fit_resamples(s$spec, s$folds,",
    "  control = tune::control_resamples(save_pred = TRUE)))))",
    "stopifnot(identical(tune::collect_predictions(outer), s$resampled))"))
})
