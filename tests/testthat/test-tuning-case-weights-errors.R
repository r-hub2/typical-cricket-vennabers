# What a search with case weights refuses, and how its errors read.

# With first_rows() rows 1 to 80 of 120 train and the rest calibrates. The
# resamples A and B take the halves of these 80 rows in turn, and a nested fit
# trains on two thirds.
halves <- function(d) {
  half <- seq_len(nrow(d) / 2)
  rsample::manual_rset(list(rsample::make_splits(list(analysis = half, assessment = half + length(half)), d),
    rsample::make_splits(list(analysis = half + length(half), assessment = half), d)), c("A", "B"))
}
# Only the rows in `weighted` of class "yes" have a positive weight.
search_with_zeros <- function(audit, weighted, method, strategy, truth = audit_tasks(120)$binary$truth, ...) {
  data <- audit_data(truth)
  absent <- if (is.factor(truth)) truth == "yes" else TRUE
  data$w <- hardhat::importance_weights(ifelse(absent & !seq_along(truth) %in% weighted, 0, 1))
  search <- size_search(method)
  search$resamples <- halves
  audited_search(audit, data, list(strategy = strategy, model = search), splits = first_rows, compare = FALSE, ...)
}

testthat::test_that("a class without positive weight in a resample stops before the first fit", {
  skip_if_no_integration("tune")
  audit <- weight_audit("classification")
  numeric <- weight_audit("regression")
  for (method in c("grid", "bayes")) for (strategy in c("two_stage", "joint")) {
    label <- paste(method, strategy)
    expect_error_text(search_with_zeros(audit, 1:40, method, strategy),
      paste0("The training set of model resample ", sQuote("B"), " has no row of class ", sQuote("yes"), " with a positive case weight."), info = label)
    testthat::expect_length(audit$fits, 0L)
    expect_error_text(search_with_zeros(numeric, 41:80, method, strategy, truth = audit_tasks(120)$regression$truth),
      paste0("The training set of model resample ", sQuote("A"), " has no row with a positive case weight."), info = label)
    testthat::expect_length(numeric$fits, 0L)
  }
})

testthat::test_that("a class without positive weight in a nested training set is named with its resample", {
  skip_if_no_integration("tune")
  audit <- weight_audit("classification")
  # In resample B only rows that the nested fit calibrates with have weight.
  found <- function(method) conditionMessage(testthat::expect_error(search_with_zeros(audit, c(1:20, 70:80), method, "joint")))
  reason <- paste0("B: The base training set of Inductive1 has no row of class ", sQuote("yes"), " with a positive case weight.")
  testthat::expect_identical(found("grid"), paste("No eligible model grid candidate:", reason))
  testthat::expect_identical(found("bayes"), paste("Bayes needs at least 2 complete initial model candidates; found 0:", reason))
})

testthat::test_that("a pairwise joint Grid names the resample and the pair without positive weight", {
  skip_if_no_integration("tune")
  audit <- weight_audit("classification")
  # Only the rows in `weighted` of class "a" have a positive weight.
  run <- function(weighted) {
    data <- audit_data(three_classes(360))
    data$w <- hardhat::importance_weights(ifelse(data$truth == "a" & !seq_len(360) %in% weighted, 0, 1))
    tuning <- replace(pairwise_search("grid", "joint"), "joint_resamples", list(halves))
    audited_search(audit, data, tuning, classification = "ovo", model_training = "pairwise", splits = first_rows, compare = FALSE)
  }
  expect_error_text(run(1:180), paste0("The training set of joint resample ", sQuote("B"), " has no row of class ", sQuote("a"), " with a positive case weight."))
  testthat::expect_length(audit$fits, 0L)
  # In resample B only rows that the pairs calibrate with have weight.
  error <- testthat::expect_error(run(c(1:180, 340:360)))
  testthat::expect_identical(conditionMessage(error), paste0("No eligible joint grid candidate: B: pair_1 Inductive1: ",
    "The base training set of Inductive1 has no row of class ", sQuote("a"), " with a positive case weight."))
  # Resample A was fitted: two settings for each of the three pairs.
  testthat::expect_length(audit$fits, 6L)
})

testthat::test_that("a tune() ID may be called weights, except in a Bayes search with case weights", {
  skip_if_no_integration("tune")
  data <- tuned_data()[c("x", "z", "truth", "w")]
  run <- function(id, method, weighted) {
    base <- workflows::workflow() |> workflows::add_model(parsnip::logistic_reg(engine = "glm")) |>
      workflows::add_recipe(rlang::inject(recipes::step_poly(recipes::recipe(truth ~ x + z, data), x, degree = tune::tune(!!id))))
    search <- size_search(method)
    # Resample providers see the selected columns only.
    folds <- search$resamples
    search$resamples <- function(d) { testthat::expect_named(d, c("x", "z", "truth")); folds(d) }
    if (method == "grid") names(search$grid) <- id else search$param_info$id <- id
    spec <- calibrated_workflow(base, "truth", tuning = list(strategy = "two_stage", model = search), seed = 1)
    fitted <- suppressWarnings(if (weighted) generics::fit(workflows::add_case_weights(spec, w), data) else generics::fit(spec, data[1:3]))
    names(venn_abers_tuning(fitted)$models$Inductive1$selected)
  }
  # `w` and `weight` would match an argument `weights` in part.
  for (method in c("grid", "bayes")) for (weighted in c(FALSE, TRUE)) for (id in c("w", "weight", "weights")) {
    if (method == "bayes" && weighted && id == "weights") next
    testthat::expect_identical(run(id, method, weighted), id, info = paste(method, weighted, id))
  }
  expect_error_text(run("weights", "bayes", TRUE), "A Bayes search with case weights cannot tune a parameter with the ID `weights`; choose another ID.")
})
