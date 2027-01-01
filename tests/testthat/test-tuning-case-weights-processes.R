# A weighted search inside an outer resampling gives the same result serially
# and on two fresh workers.

weighted_replay_snapshot <- function(fit, new, schema = NULL) {
  tuning <- vennabers::venn_abers_tuning(fit)
  selection <- function(x) c(x[c("chosen", "selected", "candidates", "scores", "resamples", "steps", "notes", "stop_reason", "cost")],
    list(predictions = tune::collect_predictions(x$native)))
  list(prediction = predict(fit, new, type = "prob"), details = vennabers::venn_abers_details(fit, new),
    # Pairs of a joint Grid hold their choice only; the search itself is in `joint`.
    models = if (is.null(tuning$joint)) lapply(tuning$models, selection) else
      lapply(tuning$models, lapply, function(x) x[c("chosen", "selected", "pair_id")]),
    joint = if (!is.null(tuning$joint)) selection(tuning$joint),
    calibration = if (!is.null(tuning$calibration)) selection(tuning$calibration),
    note = workflows::extract_fit_engine(fit)$case_weights)
}
environment(weighted_replay_snapshot) <- globalenv() # see helper-snapshots.R

check_weighted_replay <- function(method, strategy, pairwise = FALSE) {
  skip_if_no_integration("tune", "yardstick", "future")
  # Enough rows for all classes with positive weight in every nested training set.
  data <- if (pairwise) tuned_pair_data(900) else tuned_data(900)[c("x", "z", "truth", "w")]
  outcome <- names(data)[3L]
  recipe <- recipes::recipe(stats::as.formula(paste(outcome, "~ x + z"), env = globalenv()), data[1:3])
  base <- workflows::workflow() |> workflows::add_model(parsnip::logistic_reg(engine = "glm")) |>
    workflows::add_recipe(recipes::step_poly(recipe, x, degree = tune::tune("size")))
  model <- if (pairwise) pairwise_search(method, strategy)$model else size_search(method)
  tuning <- list(strategy = strategy, model = model, calibration = option_search("grid", "loss"), selection_prop = .4)
  spec <- do.call(calibrated_workflow, c(list(base, outcome, loss = quote(tune::tune("option")), tuning = tuning, seed = 3),
    if (pairwise) list(classification = "ovo", model_training = "pairwise")), quote = TRUE) |> workflows::add_case_weights(w)
  outer <- withr::with_seed(82, rsample::vfold_cv(data, v = 2))
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved), add = TRUE)
  saveRDS(list(snapshot = weighted_replay_snapshot, replay = list(model = spec, outer = outer, new = data[1:7, 1:2], schema = NULL)), saved)
  # glm warns about non-integer successes and extreme probabilities, which tune keeps as notes.
  replay <- sub("nrow(tune::collect_notes(parallel)) == 0L", "all(grepl('non-integer #successes|numerically 0 or 1', tune::collect_notes(parallel)$note))",
    worker_replay("yardstick::metric_set(yardstick::mn_log_loss)", "vennabers"), fixed = TRUE)
  run_vennabers_process(c(paste0("s <- readRDS(", deparse(saved), ")"), replay,
    "stopifnot(all(vapply(found, function(x) is.list(s$snapshot(x$workflow, r$new)$note), NA)))"), info = paste(method, strategy))
}

testthat::test_that("a weighted Grid search is the same serially and with two outer workers", check_weighted_replay("grid", "joint"))
testthat::test_that("a weighted Bayes search is the same serially and with two outer workers", check_weighted_replay("bayes", "two_stage"))
testthat::test_that("a weighted pairwise joint Grid is the same serially and with two outer workers", check_weighted_replay("grid", "joint", pairwise = TRUE))
