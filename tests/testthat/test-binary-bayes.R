testthat::test_that("binary Bayes selection records strict, reproducible steps", {
  skip_if_no_integration("tune")
  data <- data.frame(x = sin(seq_len(100) / 7),
                     truth = factor(rep(c("yes", "no"), 50)))
  base <- workflows::workflow() |>
    workflows::add_recipe(recipes::recipe(truth ~ x, data) |>
      recipes::step_poly(x, degree = tune::tune("degree"))) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  params <- dials::parameters(dials::new_quant_param(
    type = "integer", range = c(1L, 4L), inclusive = c(TRUE, TRUE),
    label = c(degree = "Degree")))
  search <- list(method = "bayes", initial = 2L, iter = 2L, param_info = params,
    resamples = function(d) rsample::vfold_cv(d, v = 2, strata = truth, pool = 0),
    control = tune::control_bayes(seed = 4, save_pred = TRUE, no_improve = 2L))
  config <- list(strategy = "two_stage", model = search)
  first <- generics::fit(calibrated_workflow(base, "truth", tuning = config, seed = 7), data)
  second <- generics::fit(calibrated_workflow(base, "truth", tuning = config, seed = 7), data)
  choices <- venn_abers_tuning(first)$models$Inductive1
  testthat::expect_true(choices$chosen %in% choices$candidates$id)
  testthat::expect_true(all(choices$candidates$status %in% c("eligible", "excluded")))
  testthat::expect_true(choices$stop_reason %in% c("budget", "no_improve", "time_limit", "repeated_candidate"))
  testthat::expect_identical(choices$selected, venn_abers_tuning(second)$models$Inductive1$selected)
  testthat::expect_true(length(choices$steps) >= 1L)
  search$control <- tune::control_bayes(seed = 4, save_pred = TRUE, uncertain = 1)
  testthat::expect_error(calibrated_workflow(base, "truth",
    tuning = list(strategy = "two_stage", model = search)), "Bayes control needs save_pred = TRUE, uncertain = Inf", fixed = TRUE)
})

testthat::test_that("Bayes search without control saves predictions and draws its seed under seed=", {
  skip_if_no_integration("tune")
  data <- data.frame(x = sin(seq_len(100) / 7),
                     truth = factor(rep(c("yes", "no"), 50)))
  base <- workflows::workflow() |>
    workflows::add_recipe(recipes::recipe(truth ~ x, data) |>
      recipes::step_poly(x, degree = tune::tune("degree"))) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  params <- dials::parameters(dials::new_quant_param(
    type = "integer", range = c(1L, 4L), inclusive = c(TRUE, TRUE),
    label = c(degree = "Degree")))
  search <- list(method = "bayes", initial = 2L, iter = 2L, param_info = params,
    resamples = function(d) rsample::vfold_cv(d, v = 2, strata = truth, pool = 0))
  config <- list(strategy = "two_stage", model = search)
  control <- function(spec) rlang::eval_tidy(workflows::extract_spec_parsnip(spec)$eng_args$parameters)$requested$tuning$model$control
  build <- function(global, seed) {
    set.seed(global)
    spec <- calibrated_workflow(base, "truth", tuning = config, seed = seed)
    list(control = control(spec), after = stats::runif(1))
  }
  first <- build(1, 7)
  second <- build(2, 7)
  testthat::expect_s3_class(first$control, "control_bayes")
  testthat::expect_true(first$control$save_pred)
  testthat::expect_identical(first$control$seed, second$control$seed)
  # The draw happens in a local seed scope: the caller's random stream is untouched.
  testthat::expect_identical(first$after, withr::with_seed(1, stats::runif(1)))
  testthat::expect_false(identical(build(1, 8)$control$seed, first$control$seed))
  # The draw uses R's default RNG kind, whatever kind the caller set, and
  # restores the caller's kind.
  kind <- RNGkind()
  RNGkind("L'Ecuyer-CMRG")
  lecuyer <- build(1, 7)$control$seed
  testthat::expect_identical(RNGkind()[[1L]], "L'Ecuyer-CMRG")
  RNGkind(kind[[1L]], kind[[2L]], kind[[3L]])
  testthat::expect_identical(lecuyer, first$control$seed)
  # seed = NULL keeps tune's own draw from the caller's random stream.
  testthat::expect_identical(build(1, NULL)$control$seed, build(1, NULL)$control$seed)
  testthat::expect_false(identical(build(1, NULL)$control$seed, build(2, NULL)$control$seed))
  testthat::expect_no_error(generics::fit(calibrated_workflow(base, "truth", tuning = config, seed = 7), data))
  # A control the user supplies is still checked.
  search$control <- tune::control_bayes(seed = 4)
  testthat::expect_error(calibrated_workflow(base, "truth",
    tuning = list(strategy = "two_stage", model = search), seed = 7),
      "Bayes control needs save_pred = TRUE, uncertain = Inf", fixed = TRUE)
})

testthat::test_that("the same seed= gives the same default-control Bayes search in fresh sessions", {
  skip_if_no_integration("tune")
  run <- function(global) {
    saved <- tempfile(fileext = ".rds")
    on.exit(unlink(saved), add = TRUE)
    run_vennabers_process(c(
      paste0("set.seed(", global, ")"),
      "data <- data.frame(x = sin(seq_len(100) / 7), truth = factor(rep(c('yes', 'no'), 50)))",
      "base <- workflows::workflow() |> workflows::add_recipe(recipes::recipe(truth ~ x, data) |>",
      "  recipes::step_poly(x, degree = tune::tune('degree'))) |> workflows::add_model(parsnip::logistic_reg(engine = 'glm'))",
      "params <- dials::parameters(dials::new_quant_param(type = 'integer', range = c(1L, 4L),",
      "  inclusive = c(TRUE, TRUE), label = c(degree = 'Degree')))",
      "search <- list(method = 'bayes', initial = 2L, iter = 2L, param_info = params,",
      "  resamples = function(d) rsample::vfold_cv(d, v = 2, strata = truth, pool = 0))",
      "spec <- calibrated_workflow(base, 'truth', tuning = list(strategy = 'two_stage', model = search), seed = 7)",
      "fit <- generics::fit(spec, data)",
      "choices <- venn_abers_tuning(fit)$models$Inductive1",
      paste0("saveRDS(list(choices = choices[c('chosen', 'selected', 'candidates', 'steps', 'stop_reason')],",
        " prediction = predict(fit, data, type = 'prob')), ", deparse(saved), ")")
    ), info = paste("global seed", global))
    readRDS(saved)
  }
  first <- run(1)
  second <- run(2)
  testthat::expect_identical(first, second)
})
