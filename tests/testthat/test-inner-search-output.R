# Inner searches keep tune's console output and progress state to themselves.
# tune prints its issue catalog only outside testthat, and a dynamic terminal
# draws the summary bar directly instead of through message(), so these tests
# unset TESTTHAT and turn on cli's dynamic mode.

# A binary GLM adapter that fails for the degree-3 candidate: its errors are
# notes of the inner search only, and the selected candidate fits cleanly.
inner_failure_workflow <- function(data, tuning) {
  adapter <- model_adapter("classification",
    fit = function(x, y) {
      if (ncol(x) > 3L) stop("inner-only failure")
      list(model = stats::glm(y ~ ., data = cbind(x, y = y), family = stats::binomial()),
           classes = levels(y))
    },
    predict = function(object, new_data) {
      p <- stats::predict(object$model, new_data, type = "response")
      matrix(c(1 - p, p), ncol = 2L, dimnames = list(NULL, object$classes))
    })
  base <- workflows::workflow() |>
    workflows::add_recipe(recipes::recipe(truth ~ x + z, data) |>
      recipes::step_poly(x, degree = tune::tune("degree"))) |>
    workflows::add_model(adapter)
  calibrated_workflow(base, "truth", seed = 3, tuning = tuning)
}

inner_failure_data <- function() {
  data.frame(x = sin(1:120) + rep(c(1, 0, 0, 1), 30), z = cos(1:120),
             truth = factor(rep(c("a", "b", "a", "b"), 30)))
}

# Everything the expression writes to stdout or stderr, as lines.
console_lines <- function(expr) {
  withr::local_envvar(TESTTHAT = NA)
  withr::local_options(cli.dynamic = TRUE, cli.num_colors = 1L)
  messages <- character()
  output <- utils::capture.output(messages <- utils::capture.output(expr, type = "message"))
  c(output, messages)
}

testthat::test_that("inner searches print nothing during outer resampling", {
  skip_if_no_integration("tune", "yardstick", "dials", "recipes")
  data <- inner_failure_data()
  folds <- function(d) rsample::vfold_cv(d, v = 2L)
  degree <- dials::parameters(dials::new_quant_param(type = "integer", range = c(1L, 3L),
    inclusive = c(TRUE, TRUE), label = c(degree = "Degree")))
  # Bayes runs first: a leaked summary bar would mask a later case's output.
  searches <- list(
    bayes = list(method = "bayes", initial = 3L, iter = 1L, param_info = degree, resamples = folds),
    grid = list(method = "grid", grid = data.frame(degree = c(1L, 3L)), resamples = folds))
  for (method in names(searches)) {
    spec <- inner_failure_workflow(data, list(strategy = "joint", model = searches[[method]]))
    lines <- console_lines(evaluation <- tune::fit_resamples(spec, folds(data),
      control = tune::control_resamples(allow_par = FALSE,
        extract = function(w) venn_abers_tuning(w)$models[[1L]]$native)))
    testthat::expect_identical(lines, character(), info = method)
    testthat::expect_equal(nrow(tune::collect_notes(evaluation)), 0L, info = method)
    # The inner notes are kept where the documentation says.
    inner <- evaluation$.extracts[[1L]]$.extracts[[1L]]
    testthat::expect_true(any(grepl("inner-only failure", tune::collect_notes(inner)$note)),
                          info = method)
  }
})

testthat::test_that("inner searches print nothing inside a plain fit", {
  skip_if_no_integration("tune", "yardstick", "dials", "recipes")
  data <- inner_failure_data()
  spec <- inner_failure_workflow(data, list(strategy = "joint",
    model = list(method = "grid", grid = data.frame(degree = c(1L, 3L)),
                 resamples = function(d) rsample::vfold_cv(d, v = 2L))))
  lines <- console_lines(fitted <- generics::fit(spec, data))
  testthat::expect_identical(lines, character())
  testthat::expect_true(any(grepl("inner-only failure",
    tune::collect_notes(venn_abers_tuning(fitted)$models[[1L]]$native)$note)))
})

testthat::test_that("a verbose control lets tune's output through", {
  skip_if_no_integration("tune", "yardstick", "dials", "recipes")
  data <- inner_failure_data()
  folds <- function(d) rsample::vfold_cv(d, v = 2L)
  grid <- inner_failure_workflow(data, list(strategy = "joint",
    model = list(method = "grid", grid = data.frame(degree = c(1L, 3L)), resamples = folds,
                 control = tune::control_grid(save_pred = TRUE, verbose = TRUE))))
  lines <- console_lines(generics::fit(grid, data))
  testthat::expect_true(any(grepl("Fold1", lines)))
  testthat::expect_true(any(grepl("inner-only failure", lines)))
  degree <- dials::parameters(dials::new_quant_param(type = "integer", range = c(1L, 2L),
    inclusive = c(TRUE, TRUE), label = c(degree = "Degree")))
  bayes <- inner_failure_workflow(data, list(strategy = "joint",
    model = list(method = "bayes", initial = 2L, iter = 1L, param_info = degree, resamples = folds,
                 control = tune::control_bayes(seed = 4, save_pred = TRUE, verbose_iter = TRUE))))
  lines <- console_lines(generics::fit(bayes, data))
  testthat::expect_true(any(grepl("Iteration 1", lines)))
})

testthat::test_that("an inner search restores tune's shared progress state", {
  skip_if_no_integration("tune")
  tune_env <- utils::getFromNamespace("tune_env", "tune")
  outer <- list(progress_env = new.env(), progress_catalog = data.frame(note = "outer"),
                progress_active = TRUE, progress_started = TRUE)
  rlang::local_bindings(!!!outer, .env = tune_env)
  seen <- vennabers:::.inner_search({
    seen <- rlang::env_get_list(tune_env, names(outer))
    rlang::env_bind(tune_env, progress_catalog = NULL, progress_active = FALSE)
    seen
  })
  testthat::expect_null(seen$progress_catalog)
  testthat::expect_false(seen$progress_active)
  testthat::expect_identical(rlang::env_get_list(tune_env, names(outer)), outer)
})
