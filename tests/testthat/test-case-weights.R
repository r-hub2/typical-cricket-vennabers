# Case weights are declared on the outer workflow with add_case_weights() and
# reach only the fits of preprocessing and base model (ADR 0005). Every weight
# is checked before the first of these fits.

testthat::test_that("frequency weights are refused with both ways out", {
  skip_if_no_integration()
  data <- weighted_data(hardhat::frequency_weights(rep(1:4, 20)))
  for (method in c("inductive", "cross")) {
    message <- conditionMessage(testthat::expect_error(fit_weighted(data, method = method), info = method))
    testthat::expect_match(message, "frequency_weights()", fixed = TRUE)
    testthat::expect_match(message, "one row per observation", fixed = TRUE)
    testthat::expect_match(message, "importance_weights()", fixed = TRUE)
  }
})

testthat::test_that("negative, missing and infinite weights are rejected with their rows", {
  skip_if_no_integration()
  # importance_weights() refuses negative values, but its constructor does not.
  for (value in c(-1, NA, NaN, Inf, -Inf)) {
    w <- rep(1, 80)
    w[c(3, 7)] <- value
    data <- weighted_data(hardhat::new_importance_weights(w))
    expect_error_text(fit_weighted(data), "Case weights must be finite and not negative; invalid in rows 3, 7.",
                      info = format(value))
  }
})

testthat::test_that("an engine without weight support is named before the first fit", {
  skip_if_no_integration()
  fits <- 0L
  register_reference_engine("va_unweighted_reference", "classification",
    fit = function(x, y) { fits <<- fits + 1L; levels(y) },
    predict = function(object, new_data) stats::setNames(data.frame(rep(.5, nrow(new_data)), .5), paste0(".pred_", object)),
    type = "prob")
  spec <- parsnip::new_model_spec("va_unweighted_reference", args = list(), eng_args = NULL,
    mode = "classification", method = NULL, engine = "reference")
  base <- unweighted_base(spec)
  data <- weighted_data()
  for (method in c("inductive", "cross")) {
    expect_error_text(fit_weighted(data, base = base, method = method),
      paste("Engine", sQuote("reference"), "of va_unweighted_reference() does not support case weights"), info = method)
  }
  testthat::expect_identical(fits, 0L)
  # The same specification fits without weights.
  testthat::expect_s3_class(generics::fit(calibrated_workflow(base, "truth", seed = 1), data[c("x", "z", "truth")]), "workflow")
  testthat::expect_identical(fits, 1L)
})

# Inductive binary ------------------------------------------------------------

# glm warns about non-integer successes; the weights here are whole numbers.
source_of <- function(fitted) workflows::extract_fit_engine(state_of(fitted)$models[[1L]])
# Calibration and training rows of the only split.
rows_of <- function(fitted) state_of(fitted)$folds$Inductive1[c("analysis", "assessment")]

# One base workflow per kind of preprocessor. None of them names the weights.
weighted_bases <- function(data) {
  model <- parsnip::logistic_reg(engine = "glm")
  plain <- data[setdiff(names(data), "w")]
  list(formula = unweighted_base(), dot = unweighted_base(formula = truth ~ .),
    variables = workflows::workflow() |> workflows::add_variables(truth, tidyselect::everything()) |> workflows::add_model(model),
    recipe = workflows::workflow() |> workflows::add_recipe(recipes::recipe(truth ~ ., plain)) |> workflows::add_model(model))
}

testthat::test_that("the base model learns weighted and the calibrator does not", {
  skip_if_no_integration()
  data <- weighted_data(hardhat::importance_weights(rep(c(0, 1, 2, 5), 20)))
  plain <- data[c("x", "z", "truth")]
  new <- data.frame(x = seq(-1, 2, length.out = 9), z = seq(1, -1, length.out = 9))
  bases <- weighted_bases(data)
  for (name in names(bases)) {
    fitted <- fit_weighted(data, base = bases[[name]])
    rows <- rows_of(fitted)
    w <- as.double(data$w)
    expected <- stats::glm(truth ~ x + z, stats::binomial(), plain[rows$analysis, ], weights = w[rows$analysis])
    testthat::expect_equal(stats::coef(source_of(fitted)), stats::coef(expected), tolerance = 1e-12, info = name)
    # The weights matter here, and the split is the one of the unweighted fit.
    unweighted <- generics::fit(calibrated_workflow(bases[[name]], "truth", seed = 1), plain)
    testthat::expect_identical(rows, rows_of(unweighted), info = name)
    testthat::expect_gt(max(abs(stats::coef(source_of(fitted)) - stats::coef(source_of(unweighted)))), .01)
    # glm models the second level; the event is the first one.
    event <- function(d) 1 - stats::predict(expected, d, type = "response")
    held <- plain[rows$assessment, ]
    calibrator <- venn_abers(held$truth == "yes", unname(event(held)))
    expect_close(predict(fitted, new, type = "prob")$.pred_yes, predict(calibrator, unname(event(new)))$probability, info = name)
    # The weight column is no predictor, so it may be absent or present.
    testthat::expect_identical(predict(fitted, cbind(new, w = hardhat::importance_weights(1:9)), type = "prob"),
      predict(fitted, new, type = "prob"), info = name)
    testthat::expect_identical(state_of(fitted)$predictors, c("x", "z"), info = name)
  }
})

testthat::test_that("equal weights change nothing but the note", {
  skip_if_no_integration()
  data <- weighted_data(hardhat::importance_weights(rep(1, 80)))
  weighted <- state_of(fit_weighted(data))
  unweighted <- state_of(generics::fit(calibrated_workflow(unweighted_base(), "truth", seed = 1), data[c("x", "z", "truth")]))
  testthat::expect_identical(setdiff(names(weighted), names(unweighted)), "case_weights")
  same <- setdiff(names(unweighted), "models")
  testthat::expect_identical(unclass(weighted)[same], unclass(unweighted)[same])
})

testthat::test_that("size plans, own splits and chosen predictors cut the weights to their rows", {
  skip_if_no_integration()
  data <- weighted_data(hardhat::importance_weights(1:80 %% 7 + .5))
  check <- function(...) {
    fitted <- suppressWarnings(fit_weighted(data, ...))
    used <- rows_of(fitted)$analysis
    testthat::expect_identical(unname(source_of(fitted)$prior.weights), as.double(data$w)[used])
    fitted
  }
  sized <- check(training_size = 30, calibration_size = 20)
  testthat::expect_length(rows_of(sized)$analysis, 30L)
  # Rows in another order than the data.
  own <- check(splits = function(d) rsample::make_splits(list(analysis = 70:11, assessment = c(1:10, 71:80)), d))
  testthat::expect_identical(rows_of(own)$analysis, 70:11)
  chosen <- check(predictors = "x", base = unweighted_base(formula = truth ~ .))
  testthat::expect_named(stats::coef(source_of(chosen)), c("(Intercept)", "x"))
  # Row names and a column that takes the name of the private weight column.
  data$..case_weights <- cos(1:80)
  row.names(data) <- paste0("r", 80:1)
  taken <- check(base = unweighted_base(formula = truth ~ .))
  testthat::expect_true("..case_weights" %in% gsub("`", "", names(stats::coef(source_of(taken)))))
})

testthat::test_that("recipe steps that learn from weights get them", {
  skip_if_no_integration()
  data <- weighted_data(hardhat::frequency_weights(rep(1:4, 20)))
  data$w <- hardhat::importance_weights(as.double(data$w))
  # Rows dropped by a step take their weights with them.
  recipe <- recipes::recipe(truth ~ x + z, data) |> recipes::step_filter(x > 0, skip = TRUE)
  base <- workflows::update_recipe(weighted_bases(data)$recipe, recipe, blueprint = hardhat::default_recipe_blueprint(allow_novel_levels = TRUE))
  fitted <- fit_weighted(data, base = base)
  used <- rows_of(fitted)$analysis
  used <- used[data$x[used] > 0]
  testthat::expect_identical(unname(source_of(fitted)$prior.weights), as.double(data$w)[used])
  model <- state_of(fitted)$models[[1L]]
  testthat::expect_true(workflows::extract_mold(model)$blueprint$allow_novel_levels)
  # The steps saw the column with its own role, not as a predictor.
  info <- workflows::extract_recipe(model)$var_info
  testthat::expect_identical(info$role[info$variable == "..case_weights"], "case_weights")
})

testthat::test_that("a base recipe with a weight column needs the same column outside", {
  skip_if_no_integration()
  data <- weighted_data()
  base <- workflows::workflow() |> workflows::add_recipe(recipes::recipe(truth ~ ., data)) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  fitted <- fit_weighted(data, base = base)
  testthat::expect_identical(stats::coef(source_of(fitted)), stats::coef(source_of(fit_weighted(data))))
  new <- data[1:5, c("x", "z")]
  testthat::expect_identical(predict(fitted, new, type = "prob"), predict(fit_weighted(data), new, type = "prob"))
  testthat::expect_identical(predict(fitted, data[1:5, ], type = "prob"), predict(fitted, new, type = "prob"))

  message <- paste("The base recipe carries the case-weight column", sQuote("w"))
  data$v <- hardhat::importance_weights(rep(2, 80))
  other <- function(...) generics::fit(workflows::add_case_weights(calibrated_workflow(base, "truth", ..., seed = 1), v), data)
  expect_error_text(other(), message)
  expect_error_text(other(predictors = c("x", "z")), message)
  expect_error_text(generics::fit(calibrated_workflow(base, "truth", seed = 1), data), message)
  expect_error_text(generics::fit(calibrated_workflow(base, "truth", predictors = c("x", "z"), seed = 1), data), message)
  # Also when the data have no such column, and with postprocessing.
  sigmoid <- list(method = "sigmoid", sigmoid_input = "probability", strategy = "holdout", prop = .3)
  expect_error_text(generics::fit(calibrated_workflow(base, "truth", postprocessing = sigmoid, seed = 1), data[c("x", "z", "truth")]), message)
})

testthat::test_that("every class needs positive weight in the base training set", {
  skip_if_no_integration()
  data <- weighted_data(hardhat::importance_weights(rep(c(0, 1, 2, 0), 20)))
  for (fits in list(unweighted_base(), weighted_bases(data)$recipe)) {
    expect_error_text(fit_weighted(data, base = fits), paste("has no row of class", sQuote("yes"), "with a positive case weight"))
  }
  # One row of the class is enough in B, but it does not count in C.
  plan <- function(d) rsample::make_splits(list(analysis = 1:60, assessment = 61:80), d)
  one <- function(row) { w <- rep(c(0, 1, 2, 0), 20); w[row] <- 1; weighted_data(hardhat::importance_weights(w)) }
  testthat::expect_s3_class(suppressWarnings(fit_weighted(one(1L), splits = plan)), "workflow")
  expect_error_text(fit_weighted(one(61L), splits = plan), sQuote("yes"))
})

testthat::test_that("print() states the case weights of a weighted fit only", {
  skip_if_no_integration()
  data <- weighted_data(hardhat::importance_weights(c(rep(c(0, 1:3, 2), 12), rep(c(0, 1), 10))))
  plan <- function(d) rsample::make_splits(list(analysis = 1:60, assessment = 61:80), d)
  weighted <- state_of(fit_weighted(data, splits = plan))
  shown <- trimws(utils::capture.output(print(weighted)))
  testthat::expect_true("case weights: model fits only; calibrated for rows as sampled" %in% shown)
  # The 12 rows with weight zero in the training set do not count.
  testthat::expect_true("Calibration rows with case weight zero: 10" %in% shown)
  unweighted <- state_of(generics::fit(calibrated_workflow(unweighted_base(), "truth", splits = plan, seed = 1), data[c("x", "z", "truth")]))
  testthat::expect_false("case_weights" %in% names(unweighted))
  testthat::expect_identical(trimws(utils::capture.output(print(unweighted))), shown[!grepl("case weight", shown)])
})

testthat::test_that("a saved weighted fit predicts and prints as before", {
  skip_if_no_integration()
  data <- weighted_data()
  fitted <- fit_weighted(data)
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(fitted, path)
  restored <- readRDS(path)
  testthat::expect_identical(predict(restored, data, type = "prob"), predict(fitted, data, type = "prob"))
  testthat::expect_identical(venn_abers_details(restored, data), venn_abers_details(fitted, data))
  testthat::expect_identical(utils::capture.output(print(state_of(restored))), utils::capture.output(print(state_of(fitted))))
})

testthat::test_that("weighted fits run in outer resampling and last_fit()", {
  skip_if_no_integration("tune")
  data <- weighted_data()
  spec <- workflows::add_case_weights(calibrated_workflow(unweighted_base(), "truth", seed = 1), w)
  folds <- withr::with_seed(2, rsample::vfold_cv(data, v = 3, strata = truth))
  metrics <- yardstick::metric_set(yardstick::brier_class)
  outer <- tune::fit_resamples(spec, folds, metrics = metrics,
    control = tune::control_resamples(save_pred = TRUE, extract = source_of))
  testthat::expect_identical(nrow(tune::collect_notes(outer)), 0L)
  found <- tune::collect_predictions(outer)
  for (i in seq_len(nrow(folds))) {
    split <- folds$splits[[i]]
    fitted <- generics::fit(spec, rsample::analysis(split))
    testthat::expect_identical(stats::coef(outer$.extracts[[i]]$.extracts[[1L]]), stats::coef(source_of(fitted)))
    testthat::expect_identical(found$.pred_yes[found$id == folds$id[i]], predict(fitted, rsample::assessment(split), type = "prob")$.pred_yes)
  }
  split <- withr::with_seed(3, rsample::initial_split(data, strata = truth))
  last <- tune::last_fit(spec, split, metrics = metrics)
  fitted <- generics::fit(spec, rsample::training(split))
  testthat::expect_identical(tune::collect_predictions(last)$.pred_yes, predict(fitted, rsample::testing(split), type = "prob")$.pred_yes)
})

# Every other local fit -------------------------------------------------------

# One shared component, or one per class pair with its rows of the data.
parts_of <- function(state, n) if (is.null(state$pair_models)) list(c(unclass(state), list(rows = seq_len(n)))) else state$pair_models

testthat::test_that("every local fit gets exactly the weights of its rows", {
  skip_if_no_integration()
  tasks <- audit_tasks()
  for (task in names(tasks)) {
    data <- audit_data(tasks[[task]]$truth)
    plain <- data[setdiff(names(data), "w")]
    audit <- weight_audit(if (task == "regression") "regression" else "classification")
    # The recipe does not know the weights; pairwise training also retargets it.
    bases <- list(formula = unweighted_base(audit$spec, truth ~ .),
      recipe = workflows::workflow() |> workflows::add_model(audit$spec) |>
        workflows::add_recipe(recipes::recipe(truth ~ ., plain) |> recipes::step_center(x)))
    for (method in c("inductive", "cross")) for (model in c("matched", "full")) for (base in names(bases)) {
      label <- paste(task, method, model, base)
      arguments <- c(list(bases[[base]], "truth", method = method, prediction_model = model, seed = 1),
        tasks[[task]][-1L], if (method == "cross") list(v = 3))
      spec <- do.call(calibrated_workflow, arguments)
      audit$fits <- list()
      fitted <- generics::fit(workflows::add_case_weights(spec, w), data)
      fits <- audit$fits
      state <- state_of(fitted)

      # Sources of every component first, then the full models on all local rows.
      parts <- parts_of(state, nrow(data))
      expected <- unlist(lapply(parts, function(part) lapply(part$folds, function(fold) part$rows[fold$analysis])), recursive = FALSE)
      if (model == "full") expected <- c(expected, lapply(parts, `[[`, "rows"))
      components <- if (task == "pairwise") 3L else 1L
      testthat::expect_length(fits, components * ((if (method == "cross") 3L else 1L) + (model == "full")))
      testthat::expect_identical(lapply(fits, `[[`, "id"), lapply(unname(expected), function(rows) data$id[rows]), info = label)
      for (one in fits) {
        rows <- match(one$id, data$id)
        testthat::expect_identical(one$weights, as.double(data$w)[rows], info = label)
        testthat::expect_identical(as.character(one$y), as.character(data$truth)[rows], info = label)
      }

      # Without weights: the same fits, scores, calibrators and predictions.
      audit$fits <- list()
      unweighted <- generics::fit(spec, plain)
      testthat::expect_identical(lapply(audit$fits, `[`, c("id", "y")), lapply(fits, `[`, c("id", "y")), info = label)
      testthat::expect_true(all(vapply(audit$fits, function(one) is.null(one$weights), NA)), info = label)
      reference <- state_of(unweighted)
      testthat::expect_identical(setdiff(names(state), names(reference)), "case_weights", info = label)
      for (part in seq_along(parts)) {
        same <- c("folds", "sources", "calibration", "calibrator")
        testthat::expect_identical(parts[[part]][same], parts_of(reference, nrow(data))[[part]][same], info = label)
      }
      new <- plain[c(1:5, 40:45), c("id", "x")]
      testthat::expect_identical(predict(fitted, new), predict(unweighted, new), info = label)
      testthat::expect_identical(venn_abers_details(fitted, new), venn_abers_details(unweighted, new), info = label)
    }
  }
})

testthat::test_that("real engines learn weighted in folds, pairs and the full model", {
  skip_if_no_integration("rpart")
  data <- weighted_data(hardhat::importance_weights(rep(c(0, 1, 2, 5, 1), 16)))
  data$class <- factor(ifelse(data$truth == "yes", "a", ifelse(data$z > 0, "b", "c")))
  w <- as.double(data$w)
  new <- data.frame(x = seq(-1, 2, length.out = 9), z = seq(1, -1, length.out = 9))
  event <- function(model, d) unname(1 - stats::predict(model, d, type = "response"))
  logistic <- function(formula, rows, d = data) {
    d$w <- w
    suppressWarnings(stats::glm(formula, stats::binomial(), d[rows, ], weights = w))
  }
  coefficients <- function(state) lapply(unname(state$models), function(model) stats::coef(workflows::extract_fit_engine(model)))
  expect_coefficients <- function(state, models, info) {
    testthat::expect_equal(coefficients(state), lapply(unname(models), stats::coef), tolerance = 1e-10, info = info)
  }

  # Cross with a full model: folds calibrate, the full model predicts.
  for (model in c("matched", "full")) {
    fitted <- fit_weighted(data, method = "cross", v = 4, prediction_model = model, predictors = c("x", "z"))
    state <- state_of(fitted)
    sources <- lapply(state$folds, function(fold) logistic(truth ~ x + z, fold$analysis))
    full <- logistic(truth ~ x + z, seq_len(nrow(data)))
    expect_coefficients(state, if (model == "full") list(full) else sources, model)
    held <- lapply(state$folds, `[[`, "assessment")
    scores <- unlist(Map(function(source, rows) event(source, data[rows, ]), sources, held), use.names = FALSE)
    calibrator <- cross_venn_abers(data$truth[unlist(held)] == "yes", scores, rep(names(held), lengths(held)))
    points <- vapply(if (model == "full") stats::setNames(rep(list(full), 4), names(held)) else sources, event, numeric(9), d = new)
    expect_close(predict(fitted, new, type = "prob")$.pred_yes, predict(calibrator, points)$probability, info = model)
  }

  # Regression.
  base <- unweighted_base(parsnip::linear_reg(engine = "lm"), z ~ x)
  fitted <- fit_weighted(data, base = base, outcome = "z", predictors = "x")
  state <- state_of(fitted)
  rows <- rows_of(fitted)
  linear <- stats::lm(z ~ x, data.frame(x = data$x, z = data$z, w = w)[rows$analysis, ], weights = w)
  expect_coefficients(state, list(linear), "regression")
  calibrator <- venn_abers_regression(data$z[rows$assessment], unname(stats::predict(linear, data[rows$assessment, ])))
  expect_close(predict(fitted, new)$.pred, predict(calibrator, unname(stats::predict(linear, new)))$prediction)

  # Shared multiclass. rpart is the engine, as parsnip hands multinom_reg() with nnet no weights.
  tree <- unweighted_base(parsnip::decision_tree(mode = "classification", engine = "rpart", min_n = 5), class ~ x + z)
  for (classification in c("ovo", "ovr")) {
    fitted <- fit_weighted(data, base = tree, outcome = "class", classification = classification, predictors = c("x", "z"))
    rows <- rows_of(fitted)
    local <- data[rows$analysis, ]
    local$w <- as.double(local$w)
    direct <- rpart::rpart(class ~ x + z, local, weights = w, control = rpart::rpart.control(minsplit = 5))
    testthat::expect_identical(source_of(fitted)$frame$wt, direct$frame$wt, info = classification)
    calibrator <- venn_abers(data$class[rows$assessment], stats::predict(direct, data[rows$assessment, ]), method = classification)
    expected <- predict(calibrator, stats::predict(direct, new))
    expect_close(unname(as.matrix(predict(fitted, new, type = "prob"))), unname(as.matrix(expected)), info = classification)
  }

  # Pairwise: every pair learns from the weights of its own rows.
  fitted <- suppressWarnings(fit_weighted(data, base = unweighted_base(formula = class ~ x + z), outcome = "class", classification = "ovo",
    model_training = "pairwise", method = "cross", v = 2, prediction_model = "full", predictors = c("x", "z")))
  for (part in state_of(fitted)$pair_models) {
    pair <- data
    pair$class <- factor(pair$class, levels = part$class_levels)
    expect_coefficients(part, list(logistic(class ~ x + z, part$rows, pair)), part$pair_id)
  }
})

testthat::test_that("the class rule holds in every fold and class pair before the first fit", {
  skip_if_no_integration()
  audit <- weight_audit("classification")
  base <- unweighted_base(audit$spec, truth ~ .)
  refused <- function(truth, w, text, ...) {
    data <- audit_data(truth)
    data$w <- hardhat::importance_weights(w)
    audit$fits <- list()
    message <- conditionMessage(expect_error_text(fit_weighted(data, base = base, ...), text))
    testthat::expect_length(audit$fits, 0L)
    message
  }
  # One positive row of the class: only the fold that holds it out lacks the class.
  truth <- audit_tasks()$binary$truth
  data <- audit_data(truth)
  data$w <- hardhat::importance_weights(1)
  folds <- state_of(fit_weighted(data, base = base, method = "cross", v = 3))$folds
  for (id in names(folds)) for (model in c("matched", "full")) {
    held <- folds[[id]]$assessment
    lonely <- ifelse(truth == "yes", 0, 1)
    lonely[held[truth[held] == "yes"][1L]] <- 1
    refused(truth, lonely, paste("The base training set of", id, "has no row of class", sQuote("yes"), "with a positive case weight"),
      method = "cross", v = 3, prediction_model = model)
  }

  truth <- three_classes()
  without <- function(class) ifelse(truth == class, 0, 1)
  for (method in c("inductive", "cross")) for (classification in c("ovo", "ovr")) {
    refused(truth, without("b"), paste("has no row of class", sQuote("b")), method = method, classification = classification)
  }
  # The pairs are a-b, a-c and b-c. The first one is sound, but is not fitted either.
  for (method in c("inductive", "cross")) {
    message <- refused(truth, without("c"), paste("has no row of class", sQuote("c")), method = method,
      classification = "ovo", model_training = "pairwise")
    testthat::expect_match(message, "pair_2", fixed = TRUE)
  }
})

testthat::test_that("a regression training set needs a positive weight", {
  skip_if_no_integration()
  audit <- weight_audit("regression")
  base <- unweighted_base(audit$spec, truth ~ .)
  data <- audit_data(audit_tasks()$regression$truth)
  plan <- function(d) rsample::make_splits(list(analysis = 1:60, assessment = 61:90), d)
  data$w <- hardhat::importance_weights(rep(0:1, c(60, 30)))
  expect_error_text(fit_weighted(data, base = base, splits = plan), "The base training set of Inductive1 has no row with a positive case weight.")
  testthat::expect_length(audit$fits, 0L)
  data$w <- hardhat::importance_weights(rep(c(0, 1, 0), c(59, 1, 30)))
  testthat::expect_s3_class(fit_weighted(data, base = base, splits = plan), "workflow")
})

testthat::test_that("print() counts the calibration rows with weight zero like the stored ones", {
  skip_if_no_integration()
  count <- function(state) {
    shown <- utils::capture.output(print(state))
    testthat::expect_true("case weights: model fits only; calibrated for rows as sampled" %in% trimws(shown))
    shown <- shown[grepl("^(Stored calibration rows|Calibration rows with case weight zero):", shown)]
    as.integer(gsub("[^0-9]", "", shown))
  }
  audit <- weight_audit("classification")
  base <- unweighted_base(audit$spec, truth ~ .)
  data <- audit_data(three_classes())
  testthat::expect_identical(sum(as.double(data$w) == 0), 10L)
  # Cross calibrates every row once, and pairwise once in each of its class pairs.
  testthat::expect_identical(count(state_of(fit_weighted(data, base = base, method = "cross", classification = "ovo"))), c(90L, 10L))
  testthat::expect_identical(count(state_of(fit_weighted(data, base = base, method = "cross", classification = "ovo",
    model_training = "pairwise"))), c(180L, 20L))
  # An Inductive pair counts only its own calibration rows.
  state <- state_of(fit_weighted(data, base = base, classification = "ovo", model_training = "pairwise"))
  held <- unlist(lapply(state$pair_models, function(part) part$rows[part$folds$Inductive1$assessment]))
  testthat::expect_identical(count(state), c(length(held), sum(as.double(data$w)[held] == 0)))
})

testthat::test_that("pairwise training takes a base recipe with the weight column", {
  skip_if_no_integration()
  audit <- weight_audit("classification")
  data <- audit_data(three_classes())
  own <- workflows::workflow() |> workflows::add_model(audit$spec) |> workflows::add_recipe(recipes::recipe(truth ~ ., data))
  fitted <- fit_weighted(data, base = own, classification = "ovo", model_training = "pairwise", prediction_model = "full")
  testthat::expect_length(audit$fits, 6L)
  for (one in audit$fits) testthat::expect_identical(one$weights, as.double(data$w)[match(one$id, data$id)])
  without <- fit_weighted(data, base = unweighted_base(audit$spec, truth ~ .), classification = "ovo", model_training = "pairwise", prediction_model = "full")
  new <- data[1:7, c("id", "x")]
  testthat::expect_identical(predict(fitted, new, type = "prob"), predict(without, new, type = "prob"))
})

# Base fits under postprocessing ----------------------------------------------

# B and P of every inner pair as rows of the data: for each component its folds,
# then the full models.
postprocessing_roles <- function(parts) {
  pairs <- function(part, ids) {
    unlist(lapply(unname(part$postprocessing[ids]), function(one) {
      inner <- if (one$strategy == "ensemble") unname(one$inner_folds) else list(one)
      lapply(inner, function(pair) lapply(pair[c("B", "P")], function(rows) part$rows[rows]))
    }), recursive = FALSE)
  }
  unlist(c(lapply(unname(parts), function(part) pairs(part, names(part$folds))),
    lapply(unname(parts), function(part) pairs(part, setdiff(names(part$postprocessing), names(part$folds))))), recursive = FALSE)
}

testthat::test_that("base fits under postprocessing get the weights of B, and the postprocessor none", {
  skip_if_no_integration("tailor", "probably", "nnet")
  tasks <- audit_tasks()
  sigmoid <- list(method = "sigmoid", sigmoid_input = "probability")
  posts <- list(binary = list(sigmoid, list(method = "tailor_logistic")), ovo = list(list(method = "tailor_multinomial")),
    ovr = list(list(method = "tailor_multinomial")), pairwise = list(sigmoid, list(method = "tailor_logistic")),
    regression = list(list(method = "isotonic_numeric"), list(method = "tailor_linear")))
  # Matched and full models take the same path in both methods.
  procedures <- list(list(method = "inductive"), list(method = "cross", v = 2, prediction_model = "full"))
  for (task in names(tasks)) {
    data <- audit_data(rep(tasks[[task]]$truth, 2))
    plain <- data[setdiff(names(data), "w")]
    w <- as.double(data$w)
    audit <- weight_audit(if (task == "regression") "regression" else "classification")
    base <- unweighted_base(audit$spec, truth ~ .)
    for (post in posts[[task]]) for (inner in list(list(strategy = "holdout", prop = .4), list(strategy = "ensemble", v = 2))) {
      for (procedure in procedures) {
        label <- paste(task, post$method, inner$strategy, procedure$method)
        spec <- do.call(calibrated_workflow, c(list(base, "truth", postprocessing = c(post, inner), seed = 1), tasks[[task]][-1L], procedure))
        audit$fits <- list()
        fitted <- generics::fit(workflows::add_case_weights(spec, w), data)
        fits <- audit$fits
        state <- state_of(fitted)
        parts <- parts_of(state, nrow(data))

        roles <- postprocessing_roles(parts)
        members <- if (inner$strategy == "ensemble") 2L else 1L
        folds <- if (procedure$method == "cross") 3L else 1L
        testthat::expect_length(roles, length(parts) * folds * members)
        testthat::expect_identical(lapply(fits, `[[`, "id"), lapply(roles, function(role) data$id[role$B]), info = label)
        testthat::expect_identical(lapply(fits, `[[`, "weights"), lapply(roles, function(role) w[role$B]), info = label)
        # P keeps its rows with weight zero.
        testthat::expect_true(any(w[unlist(lapply(roles, `[[`, "P"))] == 0), info = label)

        # The engine predicts the same with and without weights, so the
        # postprocessor and the calibrator must not differ.
        audit$fits <- list()
        unweighted <- generics::fit(spec, plain)
        testthat::expect_identical(lapply(audit$fits, `[`, c("id", "y")), lapply(fits, `[`, c("id", "y")), info = label)
        testthat::expect_true(all(vapply(audit$fits, function(one) is.null(one$weights), NA)), info = label)
        reference <- state_of(unweighted)
        testthat::expect_identical(setdiff(names(state), names(reference)), "case_weights", info = label)
        for (part in seq_along(parts)) {
          same <- c("folds", "sources", "calibration", "calibrator", "postprocessing")
          testthat::expect_identical(parts[[part]][same], parts_of(reference, nrow(data))[[part]][same], info = label)
        }
        new <- plain[c(1:5, 40:45), c("id", "x")]
        testthat::expect_identical(predict(fitted, new), predict(unweighted, new), info = label)
        testthat::expect_identical(venn_abers_details(fitted, new), venn_abers_details(unweighted, new), info = label)
      }
    }
  }
})

testthat::test_that("postprocessors of real weighted base models equal direct unweighted ones", {
  skip_if_no_integration("tailor", "probably")
  data <- weighted_data(hardhat::importance_weights(rep(c(0, 1, 2, 5, 1), 16)))
  w <- as.double(data$w)
  yes <- data$truth == "yes"
  # The base model learns weighted on B and predicts P; glm models the second class, "no".
  on_P <- function(pair, formula, family) {
    local <- cbind(data[c("x", "z", "truth")], w = w)
    base <- suppressWarnings(stats::glm(formula, family, local[pair$B, ], weights = w))
    list(base = base, link = unname(stats::predict(base, local[pair$P, ])))
  }
  expect_same <- function(found, expected, info, tolerance = 1e-8) {
    testthat::expect_equal(unname(found), unname(expected), tolerance = tolerance, info = info)
  }
  for (inner in list(list(strategy = "holdout", prop = .4), list(strategy = "ensemble", v = 2))) {
    fit_post <- function(..., base = unweighted_base(), outcome = "truth") {
      fitted <- suppressWarnings(fit_weighted(data, base = base, outcome = outcome, predictors = c("x", "z", "truth")[c("x", "z", "truth") != outcome],
        postprocessing = c(list(...), inner)))
      state <- state_of(fitted)
      record <- state$postprocessing$Inductive1
      model <- state$models$Inductive1
      if (inner$strategy == "holdout") list(list(pair = record, model = model)) else
        Map(function(pair, model) list(pair = pair, model = model), record$inner_folds, model$models)
    }
    engine <- function(one) stats::coef(workflows::extract_fit_engine(one$model$workflow))

    for (one in fit_post(method = "tailor_logistic")) {
      direct <- on_P(one$pair, truth ~ x + z, stats::binomial())
      expect_same(engine(one), stats::coef(direct$base), "tailor_logistic base")
      platt <- stats::glm(yes[one$pair$P] ~ stats::plogis(-direct$link), stats::binomial())
      expect_same(abs(one$pair$coefficients), abs(stats::coef(platt)), "tailor_logistic")
    }
    for (one in fit_post(method = "sigmoid", sigmoid_input = "glm_link")) {
      direct <- on_P(one$pair, truth ~ x + z, stats::binomial())
      expect_same(engine(one), stats::coef(direct$base), "sigmoid base")
      no <- !yes[one$pair$P]
      target <- ifelse(no, (sum(no) + 1) / (sum(no) + 2), 1 / (sum(!no) + 2))
      platt <- stats::glm(target ~ direct$link, stats::quasibinomial())
      expect_same(one$pair$coefficients, -rev(stats::coef(platt)), "sigmoid", tolerance = 1e-4)
    }
    linear <- unweighted_base(parsnip::linear_reg(engine = "lm"), z ~ x)
    for (one in fit_post(method = "tailor_linear", base = linear, outcome = "z")) {
      direct <- on_P(one$pair, z ~ x, stats::gaussian())
      expect_same(engine(one), stats::coef(direct$base), "tailor_linear base")
      expect_same(one$pair$coefficients, stats::coef(stats::lm(data$z[one$pair$P] ~ direct$link)), "tailor_linear")
    }
    for (one in fit_post(method = "isotonic_numeric", base = linear, outcome = "z")) {
      direct <- on_P(one$pair, z ~ x, stats::gaussian())
      expect_same(engine(one), stats::coef(direct$base), "isotonic_numeric base")
      expect_same(one$model$isotonic$y, stats::isoreg(direct$link, data$z[one$pair$P])$yf, "isotonic_numeric")
    }
  }
})

testthat::test_that("the weight rule holds in every B, not only in B and P together", {
  skip_if_no_integration()
  # The 60 rows of B and P start at row 31. P is their first or their second half.
  va <- function(d) rsample::make_splits(list(analysis = 31:90, assessment = 1:30), d)
  halves <- function(d) lapply(list(1:30, 31:60), function(P) rsample::make_splits(list(analysis = setdiff(1:60, P), assessment = P), d))
  holdout <- list(strategy = "holdout", splits = function(d) halves(d)[[2L]])
  ensemble <- list(strategy = "ensemble", splits = function(d) rsample::manual_rset(halves(d), c("one", "two")))
  audit <- weight_audit("classification")
  refused <- function(w, text, post, truth = audit_tasks()$binary$truth, before = 0L, ...) {
    data <- audit_data(truth)
    data$w <- hardhat::importance_weights(w)
    audit$fits <- list()
    expect_error_text(fit_weighted(data, base = unweighted_base(audit$spec, truth ~ .), postprocessing = post, ...), text)
    testthat::expect_length(audit$fits, before)
  }
  truth <- audit_tasks()$binary$truth
  only <- function(rows) ifelse(truth == "yes" & !seq_along(truth) %in% rows, 0, 1)
  absent <- paste("has no row of class", sQuote("yes"), "with a positive case weight.")
  sigmoid <- list(method = "sigmoid", sigmoid_input = "probability")
  refused(only(61:90), paste("Inductive1 / Holdout1 sigmoid B/P plan: B (30 rows)", absent), c(sigmoid, holdout), splits = va)
  refused(only(31:60), paste("Inductive1 / one sigmoid B/P plan: B (30 rows)", absent), c(sigmoid, ensemble), splits = va)
  refused(only(61:90), paste("Inductive1 / two sigmoid B/P plan: B (30 rows)", absent), c(sigmoid, ensemble), splits = va)
  # P and C learn without weights, so a class may weigh nothing there.
  data <- audit_data(truth)
  data$w <- hardhat::importance_weights(only(31:60))
  testthat::expect_s3_class(fit_weighted(data, base = unweighted_base(audit$spec, truth ~ .), postprocessing = c(sigmoid, holdout), splits = va), "workflow")

  # The full model draws its B after the source fits, so its check comes then.
  late <- list(strategy = "holdout", splits = function(d) {
    P <- 31:60
    rsample::make_splits(list(analysis = setdiff(seq_len(nrow(d)), P), assessment = P), d)
  })
  refused(only(31:60), paste("Full1 / Holdout1 sigmoid B/P plan: B (60 rows)", absent), c(sigmoid, late), splits = va,
    prediction_model = "full", before = 1L)

  # A class pair names itself. Class c weighs something only in P of pair_2.
  truth <- three_classes()
  plan <- function(d) rsample::make_splits(list(analysis = 21:60, assessment = 1:20), d)
  inner <- list(strategy = "holdout", splits = function(d) rsample::make_splits(list(analysis = 1:20, assessment = 21:40), d))
  a_c <- which(truth != "b")
  w <- ifelse(truth == "c" & !seq_along(truth) %in% a_c[41:60], 0, 1)
  refused(w, paste("pair_2 Inductive1 / Holdout1 sigmoid B/P plan: B (20 rows) has no row of class", sQuote("c")), c(sigmoid, inner),
    truth = truth, splits = plan, classification = "ovo", model_training = "pairwise")

  audit <- weight_audit("regression")
  refused(rep(c(1, 0, 1), each = 30), "Inductive1 / Holdout1 isotonic_numeric B/P plan: B (30 rows) has no row with a positive case weight.",
    c(method = "isotonic_numeric", holdout), truth = audit_tasks()$regression$truth, splits = va)
})

testthat::test_that("weighted postprocessing takes recipes with weights and a base workflow with its own Tailor", {
  skip_if_no_integration("tailor", "probably")
  data <- weighted_data(hardhat::importance_weights(rep(1:4, 20)))
  new <- data[1:9, c("x", "z")]
  post <- list(method = "tailor_logistic", strategy = "ensemble", v = 2)
  model <- parsnip::logistic_reg(engine = "glm")
  own <- workflows::workflow() |> workflows::add_recipe(recipes::recipe(truth ~ ., data)) |> workflows::add_model(model)
  tailored <- workflows::add_tailor(unweighted_base(), tailor::tailor() |>
    tailor::adjust_probability_calibration(method = "logistic", smooth = FALSE))
  expected <- fit_weighted(data, postprocessing = post)
  prediction <- predict(expected, new, type = "prob")
  for (base in c(weighted_bases(data), list(own = own, tailored = tailored))) {
    fitted <- fit_weighted(data, base = base, postprocessing = post)
    testthat::expect_identical(predict(fitted, new, type = "prob"), prediction)
    testthat::expect_identical(predict(fitted, data[1:9, ], type = "prob"), prediction)
  }
  unweighted <- generics::fit(calibrated_workflow(unweighted_base(), "truth", postprocessing = post, seed = 1), data[c("x", "z", "truth")])
  testthat::expect_gt(max(abs(predict(unweighted, new, type = "prob")$.pred_yes - prediction$.pred_yes)), 1e-3)

  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(expected, path)
  restored <- readRDS(path)
  testthat::expect_identical(predict(restored, new, type = "prob"), prediction)
  shown <- utils::capture.output(print(state_of(restored)))
  testthat::expect_true("case weights: model fits only; calibrated for rows as sampled" %in% trimws(shown))
})
