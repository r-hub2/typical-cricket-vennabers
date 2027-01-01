# fit() checks the base workflow once, before the first base fit. Its searches
# only set the values of tuned parameters, so their candidates are not checked
# again: one check takes 9 to 28 ms, and a search can have hundreds of candidates.

searched_base <- function(audit, data) {
  workflows::workflow() |> workflows::add_model(audit$spec) |>
    workflows::add_recipe(recipes::step_poly(recipes::recipe(truth ~ ., data), x, degree = tune::tune("size")))
}

testthat::test_that("the number of checks in a fit does not depend on its searches", {
  skip_if_no_integration("tune")
  checks <- 0L
  check <- .validate_base_workflow
  testthat::local_mocked_bindings(.validate_base_workflow = function(...) {
    checks <<- checks + 1L
    check(...)
  }, .package = "vennabers")
  shared <- function(strategy, ...) list(strategy = strategy, model = size_search(...))
  with_loss <- function(tuning, method) c(tuning, list(selection_prop = .5, calibration = option_search(method, "loss")))
  loss <- quote(tune::tune("option"))
  cases <- list(
    "two candidates" = list("binary", shared("joint", "grid")),
    "four candidates" = list("binary", shared("joint", "grid", candidates = 4)),
    "two stages" = list("binary", shared("two_stage", "grid")),
    "Bayes" = list("binary", shared("joint", "bayes")),
    "folds and a full model" = list("binary", shared("joint", "grid"), method = "cross", v = 3, prediction_model = "full"),
    "calibration search" = list("binary", with_loss(shared("joint", "grid"), "grid"), loss = loss),
    "class pairs, Cartesian grid" = list("pairwise", pairwise_search("grid", "joint")),
    "class pairs, two stages" = list("pairwise", pairwise_search("grid", "two_stage")),
    "class pairs, Bayes" = list("pairwise", pairwise_search("bayes", "joint")),
    "postprocessing" = list("regression", shared("joint", "grid"),
      postprocessing = list(method = "isotonic_numeric", strategy = "ensemble", v = 2)))
  base_fits <- integer()
  for (case in names(cases)) {
    task <- audit_tasks()[[cases[[case]][[1L]]]]
    data <- audit_data(task$truth)[c("id", "x", "truth")]
    audit <- weight_audit(if (is.factor(task$truth)) "classification" else "regression")
    spec <- do.call(calibrated_workflow, c(list(searched_base(audit, data), "truth", tuning = cases[[case]][[2L]], seed = 1),
      cases[[case]][-(1:2)], task[-1L]), quote = TRUE)
    checks <- 0L
    fitted <- suppressWarnings(generics::fit(spec, data))
    testthat::expect_identical(checks, 1L, info = case)
    base_fits[case] <- venn_abers_tuning(fitted)$cost$observed_base_fits
    testthat::expect_length(audit$fits, base_fits[[case]])
  }
  # The cases do differ in the number of candidates.
  testthat::expect_gt(base_fits[["four candidates"]], base_fits[["two candidates"]])
})

testthat::test_that("a base workflow changed after construction stops before the first base fit", {
  skip_if_no_integration("tune")
  data <- audit_data(audit_tasks()$binary$truth)[c("id", "x", "truth")]
  audit <- weight_audit("classification")
  tuned <- searched_base(audit, data)
  recipe <- workflows::extract_preprocessor(tuned)
  fixed <- workflows::update_recipe(tuned, recipes::step_poly(recipes::recipe(truth ~ ., data), x, degree = 2L))
  # calibrated_workflow() refuses such a base workflow, so replace it in a finished
  # specification, as a script or an older release could have saved it.
  with_base <- function(spec, base) {
    workflows::update_model(spec, .replace_engine_arguments(workflows::extract_spec_parsnip(spec),
      list(base_workflow = rlang::new_quosure(base, emptyenv()))))
  }
  # workflows refuses these three itself, but not in a workflow that holds them already.
  without_mode <- without_engine <- tuned
  without_mode$fit$actions$model$spec$mode <- "unknown"
  without_engine$fit$actions$model$spec["engine"] <- list(NULL)
  prepped <- fixed
  prepped$pre$actions$recipe$recipe <- recipes::prep(workflows::extract_preprocessor(fixed))
  unresolved <- "Resolve all tune() placeholders before calibration."
  invalid <- list(
    fitted = list(generics::fit(fixed, data), "`workflow` is already fitted."),
    weights = list(workflows::add_case_weights(tuned, id), "The base workflow must not carry case weights."),
    mode = list(without_mode, "The base workflow model mode must be classification or regression."),
    engine = list(without_engine, "Configure the base workflow model engine before calibration."),
    prepped = list(prepped, "The base workflow recipe is already prepped/trained."),
    recipe = list(workflows::update_recipe(tuned, recipes::recipe(x ~ ., data)), "Base recipe outcome must be 'truth'."),
    formula = list(workflows::add_formula(workflows::remove_recipe(tuned), x ~ id),
      "Base formula outcome must be the raw column 'truth'."),
    # Neither placeholder is one that a search resolves.
    another = list(workflows::update_recipe(tuned, recipes::step_poly(recipes::recipe(truth ~ ., data), x, degree = tune::tune("other"))), unresolved),
    additional = list(workflows::update_recipe(tuned, recipes::step_poly(recipe, id, degree = tune::tune("other"))), unresolved))
  if (packages_available("tailor")) invalid$postprocessor <- list(
    workflows::add_tailor(tuned, tailor::adjust_probability_threshold(tailor::tailor(), .5)),
    "Additional workflow postprocessors require an explicit matching `postprocessing` request.")
  calibration <- list(selection_prop = .5, calibration = option_search("grid", "loss"))
  loss <- quote(tune::tune("option"))
  searches <- list(
    none = list(fixed),
    joint = list(tuned, tuning = list(strategy = "joint", model = size_search("grid"))),
    bayes = list(tuned, tuning = list(strategy = "joint", model = size_search("bayes"))),
    two_stage = list(tuned, tuning = list(strategy = "two_stage", model = size_search("grid"))),
    calibration = list(fixed, tuning = c(strategy = "joint", calibration), loss = loss),
    both = list(tuned, tuning = c(list(strategy = "joint", model = size_search("grid")), calibration), loss = loss))
  for (search in names(searches)) {
    spec <- do.call(calibrated_workflow, c(searches[[search]], outcome = "truth", seed = 1), quote = TRUE)
    # The replacement itself changes nothing.
    testthat::expect_s3_class(suppressWarnings(generics::fit(with_base(spec, searches[[search]][[1L]]), data)), "workflow")
    for (case in names(invalid)) {
      audit$fits <- list()
      error <- testthat::expect_error(generics::fit(with_base(spec, invalid[[case]][[1L]]), data), info = paste(search, case))
      testthat::expect_true(startsWith(conditionMessage(error), invalid[[case]][[2L]]), info = paste(search, case, conditionMessage(error)))
      testthat::expect_length(audit$fits, 0L)
    }
  }
  skip_if_no_packages("tailor") # records that the postprocessor case is missing
})
