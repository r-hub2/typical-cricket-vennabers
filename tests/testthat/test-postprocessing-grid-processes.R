testthat::test_that("tuned postprocessing examples evaluate natively and predict from RDS in fresh R without learning", {
  skip_if_no_integration("tailor", "probably", "tune", "yardstick", "nnet")
  example <- new.env()
  sys.source(system.file("examples", "postprocessing-grid.R", package = "vennabers"), example)
  testthat::expect_named(example$cases, c("binary_sigmoid_ensemble", "pairwise_tailor_joint",
    "ovr_multinomial_options", "regression_isotonic_joint", "regression_linear_ensemble"))
  records <- lapply(example$cases, function(r) {
    r$expected <- tuned_replay_snapshot(r$fit, r$new)
    r
  })
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved), add = TRUE)
  saveRDS(records, saved)
  run_vennabers_process(c(
    "loadNamespace('workflows')",
    "block_calls(c(workflows = 'fit.workflow', recipes = 'prep.recipe', tailor = 'fit.tailor',",
    "  stats = 'optim', stats = 'glm.fit', stats = 'isoreg', vennabers = 'venn_abers', vennabers = '.venn_abers_regression',",
    "  rsample = 'initial_split', rsample = 'vfold_cv', tune = 'tune_grid', tune = 'tune_bayes'))",
    paste0("snapshot <- ", paste(deparse(tuned_replay_snapshot), collapse = "\n")),
    paste0("records <- readRDS(", deparse(saved), ")"),
    "for (r in records) stopifnot(identical(r$expected, snapshot(r$fit, r$new)))"
  ))
})

testthat::test_that("outer parallel workers reproduce sequential tuned postprocessing", {
  skip_if_no_integration("tailor", "probably", "tune", "yardstick", "future")
  run_vennabers_process(c(
    "Sys.setenv(OMP_NUM_THREADS = '1', OPENBLAS_NUM_THREADS = '1', MKL_NUM_THREADS = '1')",
    "d <- withr::with_seed(8, { x <- stats::rnorm(600, sd = 1.5); data.frame(x = x,",
    "  truth = factor(ifelse(stats::runif(600) < stats::plogis(x - .4 * x^2 + .5), 'yes', 'no'))) })",
    "base <- workflows::workflow() |> workflows::add_recipe(recipes::recipe(truth ~ x, d) |>",
    "  recipes::step_poly(x, degree = tune::tune('degree'))) |> workflows::add_model(parsnip::logistic_reg(engine = 'glm'))",
    "stratified <- function(x) rsample::vfold_cv(x, v = 2, strata = truth, pool = 0)",
    "model <- vennabers::calibrated_workflow(base, 'truth', method = 'cross', v = 2, prediction_model = 'full', seed = 3,",
    "  tuning = list(strategy = 'joint', model = list(method = 'grid', grid = data.frame(degree = 1:2), resamples = stratified)),",
    "  postprocessing = list(method = 'sigmoid', sigmoid_input = 'probability', strategy = 'holdout', prop = .3))",
    "outer <- withr::with_seed(31, rsample::vfold_cv(d, v = 3))",
    "control <- tune::control_resamples(save_pred = TRUE, extract = vennabers::venn_abers_tuning, parallel_over = 'resamples', pkgs = c('vennabers', 'stats'))",
    "run <- function() withr::with_seed(303, tune::fit_resamples(model, outer, metrics = yardstick::metric_set(yardstick::mn_log_loss), control = control))",
    "serial <- run()",
    "future::plan(future::multisession, workers = 2)",
    "parallel <- run()",
    "future::plan(future::sequential)",
    "stopifnot(nrow(tune::collect_notes(serial)) == 0L)",
    "stopifnot(nrow(tune::collect_notes(parallel)) == 0L)",
    "stopifnot(identical(tune::collect_predictions(serial), tune::collect_predictions(parallel)))",
    "choices <- function(r) lapply(tune::collect_extracts(r)$.extracts, function(t) lapply(t$models, function(p) lapply(p, `[[`, 'chosen')))",
    "stopifnot(length(unlist(choices(parallel))) == 9L)",
    "stopifnot(identical(choices(serial), choices(parallel)))"
  ))
})

testthat::test_that("postprocessed Grid ensembles preserve complete searches and costs on outer workers", {
  skip_if_no_integration("tune", "yardstick", "future", "rpart", "tailor", "probably")
  # Nested joint ensembles need B large enough for a nonconstant tree and
  # full-rank Tailor P; a small constant-tree fixture correctly fails instead.
  data <- withr::with_seed(81, {
    x <- rnorm(1920)
    data.frame(x = x, truth = 3 * x + rnorm(1920, sd = .5))
  })
  base <- workflows::workflow() |> workflows::add_recipe(recipes::recipe(truth ~ x, data) |>
    recipes::step_normalize(x) |> recipes::step_poly(x, degree = tune::tune("degree"))) |>
    workflows::add_model(parsnip::decision_tree(tree_depth = tune::tune("depth"), min_n = 10) |>
      parsnip::set_mode("regression") |> parsnip::set_engine("rpart"))
  outer <- withr::with_seed(82, rsample::vfold_cv(data, v = 2, repeats = 2))
  saved <- tempfile(fileext = ".rds")
  on.exit(unlink(saved), add = TRUE)
  for (method in c("isotonic_numeric", "tailor_linear")) for (strategy in c("joint", "two_stage")) {
    model <- calibrated_workflow(base, "truth", method = "cross", v = 2, prediction_model = "full", seed = 31,
      tuning = list(strategy = strategy, model = list(method = "grid", grid = data.frame(degree = 1:2, depth = 1:2),
        resamples = function(d) rsample::vfold_cv(d, v = 2))),
      postprocessing = list(method = method, strategy = "ensemble", v = 2))
    saveRDS(list(snapshot = postprocessing_replay_snapshot, replay = list(model = model, outer = outer, new = data[1:7, ], schema = NULL)), saved)
    run_guarded_replay(saved, "yardstick::metric_set(yardstick::rmse)", c("vennabers", "rpart", "probably"),
      blocked = c(workflows = "fit.workflow", recipes = "prep.recipe", tailor = "fit.tailor", stats = "isoreg",
        vennabers = "venn_abers", vennabers = ".venn_abers_regression", rsample = "initial_split", rsample = "vfold_cv",
        tune = "tune_grid", tune = "tune_bayes"),
      info = paste(method, strategy))
  }
})
