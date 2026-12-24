library(vennabers)

testthat::test_that("seed-rng-kind", {
  skip_if_no_integration("tune", "yardstick")
  # Runs `code` under another RNG kind and restores the session's kind after.
  under_kind <- function(kind, code) {
    old <- RNGkind()
    on.exit(suppressWarnings(RNGkind(old[[1L]], old[[2L]], old[[3L]])))
    suppressWarnings(RNGkind(kind[[1L]], kind[[2L]], kind[[3L]]))
    code
  }
  prob <- function(fit, rows) predict(fit, rows, type = "prob")
  d <- withr::with_seed(5, data.frame(x = stats::rnorm(150)))
  d$truth <- factor(withr::with_seed(6, ifelse(stats::runif(150) < stats::plogis(d$x), "yes", "no")),
                    levels = c("yes", "no"))
  base <- workflows::workflow() |> workflows::add_formula(truth ~ x) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  recipe <- recipes::recipe(truth ~ x, data = d) |>
    recipes::step_poly(x, degree = tune::tune("degree"))
  tuned_base <- workflows::workflow() |> workflows::add_recipe(recipe) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  folds <- function(data) rsample::vfold_cv(data, v = 2, strata = truth, pool = 0)
  config <- list(strategy = "joint", selection_prop = .3,
    model = list(method = "grid", grid = data.frame(degree = c(1L, 2L)), resamples = folds,
                 primary_metric = yardstick::brier_class),
    calibration = list(method = "grid", grid = data.frame(va_loss = c("log", "brier")),
                       resamples = folds, primary_metric = yardstick::brier_class))
  specs <- list(
    cross = calibrated_workflow(base, "truth", seed = 19, method = "cross", v = 3),
    tuned = calibrated_workflow(tuned_base, "truth", seed = 31, loss = tune::tune("va_loss"), tuning = config))
  outer <- withr::with_seed(2, rsample::vfold_cv(d, v = 2))

  # tune runs each resample under L'Ecuyer-CMRG: a fold fit still equals fit()
  # on the same analysis rows with the same seed, also its local plan and choice.
  for (name in names(specs)) {
    spec <- specs[[name]]
    ev <- suppressMessages(tune::fit_resamples(spec, outer,
      control = tune::control_resamples(extract = identity)))
    for (i in seq_along(outer$splits)) {
      an <- rsample::analysis(outer$splits[[i]])
      te <- rsample::assessment(outer$splits[[i]])
      inside <- ev$.extracts[[i]]$.extracts[[1L]]
      direct <- generics::fit(spec, an)
      stopifnot(identical(prob(inside, te), prob(direct, te)),
                identical(workflows::extract_fit_engine(inside)$folds,
                          workflows::extract_fit_engine(direct)$folds))
      if (name == "tuned") stopifnot(identical(venn_abers_tuning(inside)$calibration$selection_rows,
                                               venn_abers_tuning(direct)$calibration$selection_rows),
                                     identical(venn_abers_tuning(inside)$calibration$selected,
                                               venn_abers_tuning(direct)$calibration$selected))
    }
  }

  # A non-default caller RNG kind gives the same fit, and the caller's random
  # state and RNG kind come back unchanged, also after an error.
  reference <- lapply(specs, function(spec) prob(generics::fit(spec, d), d))
  kinds <- list(c("L'Ecuyer-CMRG", "Inversion", "Rejection"),
                c("Wichmann-Hill", "Box-Muller", "Rounding"))
  for (kind in kinds) under_kind(kind, {
    set.seed(8)
    state <- .Random.seed
    caller <- RNGkind()
    for (name in names(specs)) {
      stopifnot(identical(prob(generics::fit(specs[[name]], d), d), reference[[name]]),
                identical(.Random.seed, state), identical(RNGkind(), caller))
    }
    bad <- d
    bad$truth[] <- "yes"
    testthat::expect_error(generics::fit(specs$cross, bad),
      "Outcome 'truth' must contain all classes in the development data.", fixed = TRUE)
    stopifnot(identical(.Random.seed, state), identical(RNGkind(), caller))
    # Without a stored .Random.seed the kind is restored and none is left behind.
    rm(".Random.seed", envir = globalenv())
    stopifnot(identical(prob(generics::fit(specs$cross, d), d), reference$cross),
              !exists(".Random.seed", envir = globalenv(), inherits = FALSE),
              identical(RNGkind(), caller))
    set.seed(8)
  })

  # The band replicates of corp_plot(seed = ) are independent of the caller's kind.
  truth <- d$truth == "yes"
  probability <- stats::plogis(d$x)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  band <- corp_plot(truth, probability, replicates = 99, seed = 3)
  for (kind in kinds) under_kind(kind, {
    set.seed(9)
    state <- .Random.seed
    stopifnot(identical(corp_plot(truth, probability, replicates = 99, seed = 3), band),
              identical(.Random.seed, state))
  })

  testthat::expect_true(TRUE)
})
