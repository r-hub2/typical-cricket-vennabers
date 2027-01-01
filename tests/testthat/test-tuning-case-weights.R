# Case weights in the inner searches of shared models: every candidate learns
# with the weights of its own rows, and its score counts every row once.

# The binary, multiclass and numeric outcomes with a base workflow that tunes `size`.
tuned_task <- function(task, size = quote(tune::tune("size"))) {
  outcome <- switch(task, binary = "truth", regression = "y", "class")
  data <- tuned_data()[c("x", "z", outcome, "w")]
  polynomial <- function(model) workflows::workflow() |> workflows::add_model(model) |>
    workflows::add_recipe(rlang::inject(recipes::step_poly(recipes::recipe(stats::reformulate("x + z", outcome), data[1:3]), x, degree = !!size)))
  base <- switch(task, binary = polynomial(parsnip::logistic_reg(engine = "glm")),
    regression = polynomial(parsnip::linear_reg(engine = "lm")),
    unweighted_base(rlang::inject(parsnip::decision_tree(mode = "classification", engine = "rpart", tree_depth = !!size, min_n = 10)),
      class ~ x + z))
  list(data = data, outcome = outcome, base = base,
    options = if (task %in% c("ovo", "ovr")) list(classification = task) else list())
}
fit_tuned <- function(task, tuning, weighted = TRUE, ...) {
  spec <- do.call(calibrated_workflow, c(list(task$base, task$outcome, tuning = tuning, seed = 3, ...), task$options), quote = TRUE)
  # glm warns about non-integer successes.
  suppressWarnings(if (weighted) generics::fit(workflows::add_case_weights(spec, w), task$data) else
    generics::fit(spec, task$data[names(task$data) != "w"]))
}
log_loss <- function(p, truth) -mean(log(p[cbind(seq_along(truth), as.integer(truth))]))
rmse_of <- function(p, truth) sqrt(mean((p - truth)^2))

# The score of one candidate on one resample, without vennabers and tidymodels.
score_by_hand <- function(task, data, size, rows) {
  data$w <- as.double(data$w)
  train <- data[rows$analysis, ]
  test <- data[rows$assessment, ]
  if (task == "regression") return(rmse_of(stats::predict(stats::lm(y ~ poly(x, size) + z, train, weights = w), test), test$y))
  if (task == "binary") {
    # glm models the second level.
    no <- stats::predict(suppressWarnings(stats::glm(truth ~ poly(x, size) + z, stats::binomial(), train, weights = w)), test, type = "response")
    return(log_loss(cbind(1 - no, no), test$truth))
  }
  tree <- rpart::rpart(class ~ x + z, train, weights = w, control = rpart::rpart.control(minsplit = 10, maxdepth = size))
  p <- stats::predict(tree, test)
  # yardstick's clip of a probability of zero.
  log_loss(pmin(pmax(p, .Machine$double.eps), 1 - .Machine$double.eps), test$class)
}
candidate_sizes <- function(search) if (is.null(search$grid)) search$candidates$size else search$grid$size

testthat::test_that("two_stage scores are those of weighted models outside the package", {
  skip_if_no_integration("tune", "rpart")
  for (task in c("binary", "ovo", "ovr", "regression")) for (method in c("grid", "bayes")) {
    label <- paste(task, method)
    case <- tuned_task(task)
    fitted <- fit_tuned(case, list(strategy = "two_stage", model = size_search(method, 3, 2)))
    search <- venn_abers_tuning(fitted)$models$Inductive1
    local <- case$data[state_of(fitted)$folds$Inductive1$analysis, ]
    expected <- lapply(candidate_sizes(search), function(size)
      vapply(search$resamples, function(rows) score_by_hand(task, local, size, rows), 0))
    testthat::expect_gte(length(expected), 3L)
    testthat::expect_equal(unname(search$scores), expected, tolerance = 1e-7, info = label)
    # The weights matter: without them the same rows give other scores.
    plain <- fit_tuned(case, list(strategy = "two_stage", model = size_search("grid", 3)), weighted = FALSE)
    testthat::expect_gt(max(abs(unlist(venn_abers_tuning(plain)$models$Inductive1$scores) - unlist(expected[1:3]))), 1e-3)
  }
})

testthat::test_that("joint scores are those of fixed calibrated fits with the same weights", {
  skip_if_no_integration("tune", "rpart")
  for (task in c("binary", "ovo", "ovr", "regression")) for (method in c("grid", "bayes")) {
    label <- paste(task, method)
    case <- tuned_task(task)
    fitted <- fit_tuned(case, list(strategy = "joint", model = size_search(method, 3, 2)))
    search <- venn_abers_tuning(fitted)$models$Inductive1
    local <- case$data[state_of(fitted)$folds$Inductive1$analysis, ]
    truth <- local[[case$outcome]]
    expected <- lapply(candidate_sizes(search), function(size) vapply(search$resamples, function(rows) {
      fixed <- tuned_task(task, size)
      fixed$data <- local[rows$analysis, ]
      p <- predict(fit_tuned(fixed, NULL), local[rows$assessment, c("x", "z")], type = if (task == "regression") "numeric" else "prob")
      if (task == "regression") rmse_of(p$.pred, truth[rows$assessment]) else log_loss(as.matrix(p), truth[rows$assessment])
    }, 0))
    testthat::expect_gte(length(expected), 3L)
    testthat::expect_equal(unname(search$scores), expected, tolerance = 1e-9, info = label)
  }
})
