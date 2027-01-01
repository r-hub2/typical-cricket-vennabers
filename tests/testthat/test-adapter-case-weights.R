# Case weights with model_adapter() (ADR 0005): the `fit` callback gets the
# weights of its training rows as plain numbers, if it has the formal `weights`.
# The postprocessor and the calibrator learn unweighted.

# Callbacks that record the rows and the weights of every fit. The column `id`
# names a row. The predictions depend on the learned rows but not on their
# weights, so a weighted and an unweighted fit calibrate the same scores.
audited_adapter <- function(mode) {
  audit <- new.env()
  audit$fits <- list()
  record <- function(x, y, weights) {
    given <- !missing(weights)
    audit$fits[[length(audit$fits) + 1L]] <- c(list(id = x$id, y = as.character(y)), if (given) list(weights = weights))
    list(levels = levels(y), centre = mean(x$id))
  }
  number <- function(object, new_data) sin(new_data$id) + object$centre / 1000
  prob <- function(object, new_data) {
    score <- vapply(seq_along(object$levels), function(i) exp(sin(new_data$id * i + object$centre)), numeric(nrow(new_data)))
    score <- matrix(score, nrow(new_data), dimnames = list(NULL, object$levels))
    score / rowSums(score)
  }
  audit$spec <- model_adapter(mode, record, if (mode == "regression") number else prob)
  audit
}
# No two positive weights are equal, and no weight is its row number.
adapter_data <- function(truth) {
  n <- length(truth)
  w <- sqrt(seq_len(n)) * ifelse(seq_len(n) %% 9 == 0, 0, 1)
  data.frame(id = 1000 + rev(seq_len(n)), x = cos(seq_len(n)), w = hardhat::importance_weights(w), truth = truth)
}
adapter_tasks <- function(n = 90) {
  three <- factor(rep(c("a", "b", "c", "a", "c", "b"), length.out = n))
  list(binary = list(truth = factor(rep(c("yes", "no", "no"), length.out = n), levels = c("yes", "no"))),
    ovo = list(truth = three, classification = "ovo"),
    ovr = list(truth = three, classification = "ovr"),
    pairwise = list(truth = three, classification = "ovo", model_training = "pairwise"),
    regression = list(truth = sin(seq_len(n)) + seq_len(n) / 50))
}
formula_base <- function(spec, formula = truth ~ .) {
  workflows::workflow() |> workflows::add_formula(formula) |> workflows::add_model(spec)
}
engine_state <- function(fitted) workflows::extract_fit_engine(fitted)
components_of <- function(state, n) {
  if (is.null(state$pair_models)) list(c(unclass(state), list(rows = seq_len(n)))) else state$pair_models
}

testthat::test_that("the fit callback gets the plain weights of its rows in every local fit", {
  skip_if_no_integration()
  tasks <- adapter_tasks()
  for (task in names(tasks)) {
    data <- adapter_data(tasks[[task]]$truth)
    plain <- data[setdiff(names(data), "w")]
    audit <- audited_adapter(if (task == "regression") "regression" else "classification")
    for (method in c("inductive", "cross")) for (model in c("matched", "full")) {
      label <- paste(task, method, model)
      spec <- do.call(calibrated_workflow, c(list(formula_base(audit$spec), "truth", method = method, prediction_model = model, seed = 1),
        tasks[[task]][-1L], if (method == "cross") list(v = 3)))
      audit$fits <- list()
      fitted <- generics::fit(workflows::add_case_weights(spec, w), data)
      fits <- audit$fits
      state <- engine_state(fitted)
      # Sources of every component first, then the full models on all local rows.
      parts <- components_of(state, nrow(data))
      expected <- unlist(lapply(unname(parts), function(part) lapply(unname(part$folds), function(fold) part$rows[fold$analysis])), recursive = FALSE)
      if (model == "full") expected <- c(expected, lapply(unname(parts), `[[`, "rows"))
      testthat::expect_identical(fits, lapply(expected, function(rows) {
        list(id = data$id[rows], y = as.character(data$truth)[rows], weights = as.double(data$w)[rows])
      }), info = label)

      # Without weights the callback is called with x and y only, on the same
      # rows. Scores, calibrators and predictions are the same.
      audit$fits <- list()
      unweighted <- generics::fit(spec, plain)
      testthat::expect_identical(audit$fits, lapply(fits, `[`, c("id", "y")), info = label)
      for (i in seq_along(parts)) {
        same <- c("folds", "sources", "calibration", "calibrator")
        testthat::expect_identical(parts[[i]][same], components_of(engine_state(unweighted), nrow(data))[[i]][same], info = label)
      }
      testthat::expect_identical(venn_abers_details(fitted, plain), venn_abers_details(unweighted, plain), info = label)
    }
  }
})

testthat::test_that("a fit callback without the formal `weights` stops a weighted fit before any callback runs", {
  skip_if_no_integration("tune")
  data <- adapter_data(adapter_tasks()$binary$truth)
  called <- 0L
  count <- function() called <<- called + 1L
  half <- function(object, new_data) matrix(.5, nrow(new_data), 2L, dimnames = list(NULL, object))
  callbacks <- list(plain = function(x, y) { count(); levels(y) },
    # `...` would take the weights without a sign that the callback uses them.
    dots = function(x, y, ...) { count(); levels(y) },
    # R would match neither to `weights`.
    similar = function(x, y, weight, weights_used = TRUE) { count(); levels(y) })
  for (name in names(callbacks)) {
    base <- formula_base(model_adapter("classification", callbacks[[name]], half))
    for (method in c("inductive", "cross")) {
      # The construction cannot know that weights will follow.
      spec <- calibrated_workflow(base, "truth", method = method, seed = 1)
      error <- expect_error_text(generics::fit(workflows::add_case_weights(spec, w), data), "has no argument `weights`", info = name)
      testthat::expect_match(conditionMessage(error), "function(x, y, weights = NULL)", fixed = TRUE)
      testthat::expect_match(conditionMessage(error), "`...` does not count", fixed = TRUE)
    }
    # Alone in a workflow the adapter stops as well, with the words of parsnip.
    testthat::expect_error(generics::fit(workflows::add_case_weights(base, w), data), info = name)
    testthat::expect_identical(called, 0L, info = name)
    # An outer resampling records the error of every fit instead of a result.
    folds <- withr::with_seed(2, rsample::vfold_cv(data, v = 2))
    outer <- withr::with_seed(4, suppressMessages(suppressWarnings(tune::fit_resamples(workflows::add_case_weights(spec, w), folds))))
    testthat::expect_match(tune::collect_notes(outer)$note, "has no argument `weights`", fixed = TRUE)
    testthat::expect_identical(called, 0L, info = name)
    # Without weights the same callbacks work.
    fitted <- generics::fit(calibrated_workflow(base, "truth", seed = 1), data[c("id", "x", "truth")])
    testthat::expect_identical(called, 1L, info = name)
    testthat::expect_identical(dim(predict(fitted, data[1:3, c("id", "x")], type = "prob")), c(3L, 2L), info = name)
    called <- 0L
  }
})

testthat::test_that("only a callback with the formal `weights` is registered to take them", {
  skip_if_no_integration()
  half <- function(object, new_data) matrix(.5, nrow(new_data), 2L, dimnames = list(NULL, object))
  plain <- model_adapter("classification", function(x, y, ...) levels(y), half)
  aware <- model_adapter("classification", function(x, y, weights) levels(y), half)
  testthat::expect_identical(c(plain$engine, aware$engine), c("callbacks", "callbacks_with_weights"))
  testthat::expect_identical(c(parsnip::case_weights_allowed(plain), parsnip::case_weights_allowed(aware)), c(FALSE, TRUE))
  # parsnip stores the registration in the fit. For a function(x, y) it is that
  # of 1.1.0, so its fits have no new field.
  data <- adapter_data(adapter_tasks()$binary$truth)[c("id", "x", "truth")]
  stored <- workflows::extract_fit_parsnip(generics::fit(formula_base(plain), data))$spec$method$fit
  testthat::expect_identical(stored$protect, c("x", "y"))
  testthat::expect_named(stored$args, c("x", "y", "parameters"))
})

testthat::test_that("postprocessor and Tailor component learn unweighted behind a weighted adapter", {
  skip_if_no_integration("tailor", "probably")
  tasks <- adapter_tasks(180)
  posts <- list(binary = list(method = "tailor_logistic", strategy = "ensemble", v = 2),
    regression = list(method = "isotonic_numeric", strategy = "holdout", prop = .4))
  for (task in names(posts)) {
    data <- adapter_data(tasks[[task]]$truth)
    plain <- data[setdiff(names(data), "w")]
    row_weights <- as.double(data$w)
    audit <- audited_adapter(if (task == "regression") "regression" else "classification")
    learned_with <- function(fits) {
      # Every fit has the weights of its rows, and not all rows.
      for (one in fits) testthat::expect_identical(one$weights, row_weights[match(one$id, data$id)], info = task)
      testthat::expect_true(all(lengths(lapply(fits, `[[`, "id")) < nrow(data)), info = task)
    }
    spec <- calibrated_workflow(formula_base(audit$spec), "truth", postprocessing = posts[[task]], seed = 1)
    audit$fits <- list()
    fitted <- generics::fit(workflows::add_case_weights(spec, w), data)
    testthat::expect_length(audit$fits, if (task == "regression") 1L else 2L)
    learned_with(audit$fits)
    unweighted <- generics::fit(spec, plain)
    same <- c("folds", "calibration", "calibrator", "postprocessing")
    testthat::expect_identical(unclass(engine_state(fitted))[same], unclass(engine_state(unweighted))[same], info = task)

    # The component in a plain workflow with a calibration set of its own.
    component <- if (task == "regression") adjust_venn_abers_numeric(tailor::tailor()) else adjust_venn_abers_probability(tailor::tailor())
    flow <- workflows::add_tailor(formula_base(audit$spec), component)
    audit$fits <- list()
    weighted <- generics::fit(workflows::add_case_weights(flow, w), data[1:100, ], data_calibration = data[101:180, ])
    testthat::expect_length(audit$fits, 1L)
    learned_with(audit$fits)
    reference <- generics::fit(flow, plain[1:100, ], data_calibration = plain[101:180, ])
    type <- if (task == "regression") "numeric" else "prob"
    testthat::expect_identical(predict(weighted, plain, type = type), predict(reference, plain, type = type), info = task)
  }
})

testthat::test_that("a weighted glm adapter equals the native engine", {
  skip_if_no_integration("tune")
  glm_adapter <- model_adapter("classification",
    fit = function(x, y, weights = NULL) list(classes = levels(y),
      model = stats::glm.fit(cbind(1, as.matrix(x)), as.integer(y) - 1L, weights, family = stats::binomial())),
    predict = function(object, new_data) {
      p <- stats::plogis(drop(cbind(1, as.matrix(new_data)) %*% object$model$coefficients))
      matrix(c(1 - p, p), ncol = 2L, dimnames = list(NULL, object$classes))
    })
  data <- adapter_data(adapter_tasks()$binary$truth)
  data$id <- sin(data$id)
  data$w <- hardhat::importance_weights(rep(c(1, 4, 0, 2, 2), 18))
  # This recipe knows the weight column.
  recipe <- function(spec) workflows::workflow() |> workflows::add_model(spec) |>
    workflows::add_recipe(recipes::recipe(truth ~ ., data) |> recipes::step_normalize(id, x))
  fit_with <- function(base, ...) {
    generics::fit(workflows::add_case_weights(calibrated_workflow(base, "truth", seed = 1, ...), w), data)
  }
  native <- parsnip::logistic_reg(engine = "glm")
  for (kind in c("formula", "recipe")) for (arguments in list(list(), list(method = "cross", v = 3, prediction_model = "full"))) {
    base <- if (kind == "formula") formula_base else recipe
    adapted <- do.call(fit_with, c(list(base(glm_adapter)), arguments))
    expected <- do.call(fit_with, c(list(base(native)), arguments))
    testthat::expect_equal(venn_abers_details(adapted, data), venn_abers_details(expected, data), tolerance = 1e-8, info = kind)
    # The weights matter here.
    plain <- generics::fit(do.call(calibrated_workflow, c(list(formula_base(glm_adapter), "truth", seed = 1), arguments)), data[names(data) != "w"])
    testthat::expect_gt(max(abs(predict(plain, data, type = "prob")$.pred_yes - predict(adapted, data, type = "prob")$.pred_yes)), .01)
  }
  # Outer resampling and a saved fit.
  spec <- workflows::add_case_weights(calibrated_workflow(formula_base(glm_adapter), "truth", seed = 1), w)
  folds <- withr::with_seed(2, rsample::vfold_cv(data, v = 2))
  outer <- withr::with_seed(4, tune::fit_resamples(spec, folds, control = tune::control_resamples(save_pred = TRUE)))
  found <- tune::collect_predictions(outer)
  first <- generics::fit(spec, rsample::analysis(folds$splits[[1L]]))
  testthat::expect_identical(found$.pred_yes[found$id == "Fold1"], predict(first, rsample::assessment(folds$splits[[1L]]), type = "prob")$.pred_yes)
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(first, path)
  testthat::expect_identical(predict(readRDS(path), data, type = "prob"), predict(first, data, type = "prob"))
})
