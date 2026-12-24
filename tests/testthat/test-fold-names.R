# A fold name is only a label: which settings a model trains with depends on
# its role, and the full model never takes the name of a caller's fold.

# The same stratified two-fold plan under any pair of fold names.
named_folds <- function(ids) function(d) {
  rsample::manual_rset(rsample::vfold_cv(d, v = 2L, strata = truth, pool = 0)$splits, ids)
}

iris_pair <- function() {
  data <- droplevels(iris[iris$Species != "virginica", c("Sepal.Length", "Species")])
  names(data)[2L] <- "truth"
  data
}

tuned_base <- function(data) {
  workflows::workflow() |>
    workflows::add_recipe(recipes::recipe(truth ~ Sepal.Length, data) |>
      recipes::step_poly(Sepal.Length, degree = tune::tune("degree"))) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
}

# Fold names in both positions, and the full-model name each plan leaves free.
name_cases <- list(
  list(ids = c("One", "Two"), full = "Full1"),
  list(ids = c("Full1", "Two"), full = "Full1.1"),
  list(ids = c("One", "Full1"), full = "Full1.1"),
  list(ids = c("Full1", "Full1.1"), full = "Full1.2"))

# Names, sources, selected settings and predictions of a fit, shared or of its single pair.
stored_view <- function(fitted, data) {
  state <- workflows::extract_fit_engine(fitted)
  part <- if (is.null(state$pair_models)) state else state$pair_models$pair_1
  records <- if (!is.null(state$tuning)) {
    models <- venn_abers_tuning(fitted)$models
    lapply(if (is.null(state$pair_models)) models else models$pair_1, `[`, c("chosen", "selected", "fold_id"))
  }
  list(models = names(part$models), sources = part$sources, tuning_sources = state$tuning$sources,
    records = records, details = venn_abers_details(fitted, data), prediction = predict(fitted, data, type = "prob"))
}

expect_round_trip <- function(fitted, data, info) {
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(fitted, path)
  testthat::expect_identical(stored_view(readRDS(path), data), stored_view(fitted, data), info = info)
}

testthat::test_that("fold names leave a jointly tuned pairwise full fit unchanged", {
  skip_if_no_integration("tune", "yardstick", "dials")
  data <- iris_pair()
  degrees <- c(1L, 2L)
  config <- list(strategy = "joint", model = list(method = "grid", grid = data.frame(degree = degrees)),
    joint_resamples = function(d) rsample::vfold_cv(d, v = 2L, strata = truth, pool = 0))
  runs <- lapply(name_cases, function(case) {
    fitted <- suppressWarnings(generics::fit(calibrated_workflow(tuned_base(data), "truth",
      classification = "ovo", model_training = "pairwise", method = "cross",
      splits = named_folds(case$ids), prediction_model = "full", tuning = config, seed = 1), data))
    list(fitted = fitted, tuning = venn_abers_tuning(fitted),
         part = workflows::extract_fit_engine(fitted)$pair_models$pair_1)
  })
  plain <- runs[[1L]]
  # Source and full model must differ in their settings, or a mix-up stays hidden.
  testthat::expect_identical(plain$tuning$joint$chosen, "joint_0003")
  testthat::expect_identical(plain$tuning$joint$selected$pairs$pair_1,
    list(source = list(degree = 1L), full = list(degree = 2L)))
  for (k in seq_along(runs)) {
    case <- name_cases[[k]]
    run <- runs[[k]]
    joint <- run$tuning$joint
    info <- paste(case$ids, collapse = "/")
    testthat::expect_identical(predict(run$fitted, data, type = "prob"),
      predict(plain$fitted, data, type = "prob"), info = info)
    for (part in c("candidates", "chosen", "selected", "scores")) {
      testthat::expect_identical(joint[[part]], plain$tuning$joint[[part]], info = paste(info, part))
    }
    testthat::expect_identical(tune::collect_predictions(joint$native),
      tune::collect_predictions(plain$tuning$joint$native), info = info)

    # One record per caller fold plus the full model, each with its role's settings.
    expect_records <- function(records, source, full, chosen, info) {
      testthat::expect_named(records, c(case$ids, case$full), info = info)
      testthat::expect_identical(lapply(records, `[[`, "selected"),
        stats::setNames(list(list(degree = source), list(degree = source), list(degree = full)),
          c(case$ids, case$full)), info = info)
      testthat::expect_identical(vapply(records, `[[`, "", "fold_id", USE.NAMES = FALSE),
        c(case$ids, case$full), info = info)
      testthat::expect_identical(vapply(records, `[[`, "", "chosen", USE.NAMES = FALSE), rep(chosen, 3L), info = info)
    }
    expect_records(run$tuning$models$pair_1, 1L, 2L, "joint_0003", info)
    # The cached candidate fits read the settings of every Cartesian candidate.
    for (j in seq_len(nrow(joint$grid))) {
      id <- joint$candidates$id[j]
      for (resample in names(joint$resamples)) {
        expect_records(joint$decisions[[id]][[resample]]$pair_1, degrees[joint$grid$..pair_1_source[j]],
          degrees[joint$grid$..pair_1_full[j]], id, paste(info, id, resample))
      }
    }

    # C values come from a degree-1 model on their fold's complement only.
    part <- run$part
    testthat::expect_named(part$calibration, case$ids, info = info)
    for (id in case$ids) {
      fold <- part$folds[[id]]
      testthat::expect_length(intersect(fold$analysis, fold$assessment), 0L)
      source <- suppressWarnings(generics::fit(
        tune::finalize_workflow(tuned_base(data), list(degree = 1L)), data[fold$analysis, ]))
      testthat::expect_equal(part$calibration[[id]]$probability,
        predict(source, data[fold$assessment, ], type = "prob")$.pred_versicolor, tolerance = 1e-12, info = paste(info, id))
    }
    # The full model is a degree-2 fit on all rows of F.
    testthat::expect_named(part$models, case$full, info = info)
    full <- suppressWarnings(generics::fit(tune::finalize_workflow(tuned_base(data), list(degree = 2L)), data))
    testthat::expect_identical(nrow(workflows::extract_mold(part$models[[1L]])$predictors), nrow(data), info = info)
    testthat::expect_equal(predict(part$models[[1L]], data, type = "prob"),
      predict(full, data, type = "prob"), tolerance = 1e-12, info = info)

    sources <- stats::setNames(rep(case$full, 2L), case$ids)
    testthat::expect_identical(part$sources, sources, info = info)
    testthat::expect_identical(run$tuning$sources$pair_1, sources, info = info)
    details <- venn_abers_details(run$fitted, data)$details
    testthat::expect_identical(unique(details$model_source), paste0("pair_1/", case$full), info = info)
    testthat::expect_identical(unique(details$fold), case$ids, info = info)
    expect_round_trip(run$fitted, data, info)
  }
})

testthat::test_that("fold names leave joint calibration tuning unchanged and the full model on F without S", {
  skip_if_no_integration("tune", "yardstick", "dials")
  data <- iris_pair()
  config <- list(strategy = "joint", selection_prop = .4,
    model = list(method = "grid", grid = data.frame(degree = c(1L, 2L))),
    calibration = list(method = "grid", grid = data.frame(va_loss = c("log", "brier")),
      resamples = function(d) rsample::vfold_cv(d, v = 2L, strata = truth, pool = 0)))
  runs <- lapply(name_cases, function(case) suppressWarnings(generics::fit(calibrated_workflow(tuned_base(data),
    "truth", classification = "ovo", model_training = "pairwise", method = "cross", splits = named_folds(case$ids),
    prediction_model = "full", loss = tune::tune("va_loss"), tuning = config, seed = 1), data)))
  for (k in seq_along(runs)) {
    case <- name_cases[[k]]
    info <- paste(case$ids, collapse = "/")
    tuning <- venn_abers_tuning(runs[[k]])
    part <- workflows::extract_fit_engine(runs[[k]])$pair_models$pair_1
    testthat::expect_identical(tuning$joint$scores, venn_abers_tuning(runs[[1L]])$joint$scores, info = info)
    testthat::expect_identical(predict(runs[[k]], data, type = "prob"), predict(runs[[1L]], data, type = "prob"), info = info)
    testthat::expect_named(tuning$models$pair_1, c(case$ids, case$full), info = info)
    final <- tuning$joint$final_rows
    testthat::expect_lt(length(final), nrow(data))
    testthat::expect_length(intersect(final, tuning$joint$selection_rows), 0L)
    selected <- tuning$joint$selected$pairs$pair_1$full
    full <- suppressWarnings(generics::fit(tune::finalize_workflow(tuned_base(data), selected), data[final, ]))
    testthat::expect_equal(predict(part$models[[case$full]], data, type = "prob"),
      predict(full, data, type = "prob"), tolerance = 1e-12, info = info)
  }
})

testthat::test_that("untuned and locally tuned full fits name the full model beside a fold called Full1", {
  skip_if_no_integration("tune", "yardstick", "dials")
  data <- iris_pair()
  fixed <- workflows::workflow() |> workflows::add_formula(truth ~ Sepal.Length) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  search <- list(strategy = "joint", model = list(method = "grid", grid = data.frame(degree = c(1L, 2L)),
    resamples = function(d) rsample::vfold_cv(d, v = 2L, strata = truth, pool = 0)))
  scenarios <- list(
    shared = list(base = fixed, args = list()),
    shared_tuned = list(base = tuned_base(data), args = list(tuning = search)),
    pairwise = list(base = fixed, args = list(classification = "ovo", model_training = "pairwise")),
    pairwise_tuned = list(base = tuned_base(data), args = list(classification = "ovo", model_training = "pairwise",
      tuning = utils::modifyList(search, list(strategy = "two_stage")))))
  for (scenario in names(scenarios)) {
    setup <- scenarios[[scenario]]
    pairwise <- identical(setup$args$model_training, "pairwise")
    runs <- lapply(name_cases, function(case) suppressWarnings(generics::fit(do.call(calibrated_workflow,
      c(list(setup$base, "truth", method = "cross", splits = named_folds(case$ids),
        prediction_model = "full", seed = 1), setup$args), quote = TRUE), data)))
    selected <- function(fitted) {
      models <- venn_abers_tuning(fitted)$models
      if (pairwise) models$pair_1 else models
    }
    for (k in seq_along(runs)) {
      case <- name_cases[[k]]
      fitted <- runs[[k]]
      info <- paste(scenario, paste(case$ids, collapse = "/"))
      testthat::expect_identical(predict(fitted, data, type = "prob"), predict(runs[[1L]], data, type = "prob"), info = info)
      state <- workflows::extract_fit_engine(fitted)
      part <- if (pairwise) state$pair_models$pair_1 else state
      testthat::expect_named(part$models, case$full, info = info)
      testthat::expect_identical(part$sources, stats::setNames(rep(case$full, 2L), case$ids), info = info)
      details <- venn_abers_details(fitted, data)$details
      testthat::expect_identical(unique(details$model_source),
        if (pairwise) paste0("pair_1/", case$full) else case$full, info = info)
      printed <- utils::capture.output(print(state))
      testthat::expect_true(all(vapply(case$ids, function(id) {
        any(grepl(paste0(" ", id, " -> ", if (pairwise) "pair_1 ", case$full, " "), printed, fixed = TRUE))
      }, TRUE)), info = info)
      if (!is.null(setup$args$tuning)) {
        records <- selected(fitted)
        testthat::expect_named(records, c(case$ids, case$full), info = info)
        testthat::expect_identical(unname(lapply(records, `[[`, "scores")),
          unname(lapply(selected(runs[[1L]]), `[[`, "scores")), info = info)
        testthat::expect_identical(unname(lapply(records, `[[`, "selected")),
          unname(lapply(selected(runs[[1L]]), `[[`, "selected")), info = info)
      }
      expect_round_trip(fitted, data, info)
    }
  }
})
