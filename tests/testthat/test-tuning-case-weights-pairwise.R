# Case weights in the pairwise searches: every score equals a calculation with
# weighted glm fits, isotonic regression and pairwise coupling outside the package.

# Built on first use, after a test has checked for the optional packages.
delayedAssign("three", tuned_pair_data(360))

fit_pairs <- function(tuning, data = three, weighted = TRUE, ...) {
  base <- workflows::workflow() |> workflows::add_model(parsnip::logistic_reg(engine = "glm")) |>
    workflows::add_recipe(recipes::step_poly(recipes::recipe(class ~ x + z, data[1:3]), x, degree = tune::tune("size")))
  spec <- calibrated_workflow(base, "class", classification = "ovo", model_training = "pairwise", splits = first_rows,
    tuning = tuning, seed = 3, ...)
  # glm warns about non-integer successes.
  suppressWarnings(if (weighted) generics::fit(workflows::add_case_weights(spec, w), data) else generics::fit(spec, data[1:3]))
}

# The probability of the second class of a pair from a weighted glm.
glm_scores <- function(train, test, pair, size) {
  train$second <- as.integer(train$class == pair[2L])
  train$weight <- as.double(train$w)
  model <- suppressWarnings(stats::glm(second ~ poly(x, size) + z, stats::binomial(), train, weights = weight))
  unname(stats::predict(model, test, type = "response"))
}
# The Venn-Abers point under log loss: each new score joins with both labels.
venn_abers_points <- function(score, second, new) vapply(new, function(s) {
  p <- vapply(0:1, function(label) {
    curve <- stats::isoreg(c(score, s), c(second, label))
    curve$yf[if (curve$isOrd) length(curve$y) else match(length(curve$y), curve$ord)]
  }, 0)
  p[2L] / (1 - p[1L] + p[2L])
}, 0)
# A pair model trains on the first rows of its pair, calibrates on the rest and
# scores the test rows itself, or leaves that to a full model on all pair rows.
pair_points <- function(train, test, pair, size, full = NULL) {
  local <- train[train$class %in% pair, ]
  first <- seq_len(nrow(local) * 2 / 3)
  score <- glm_scores(local[first, ], local[-first, ], pair, size)
  new <- if (is.null(full)) glm_scores(local[first, ], test, pair, size) else glm_scores(local, test, pair, full)
  venn_abers_points(score, local$class[-first] == pair[2L], new)
}
clip <- function(p) pmin(pmax(p, .Machine$double.eps), 1 - .Machine$double.eps)
pairs <- list(pair_1 = c("a", "b"), pair_2 = c("a", "c"), pair_3 = c("b", "c"))
# Coupling after Price et al.: 1 / (sum of 1 / P(class | pair) - (classes - 2)).
coupled_loss <- function(points, truth) {
  inverse <- cbind(a = 1 / (1 - points$pair_1) + 1 / (1 - points$pair_2), b = 1 / points$pair_1 + 1 / (1 - points$pair_3),
    c = 1 / points$pair_2 + 1 / points$pair_3)
  p <- 1 / (inverse - 1)
  p <- p / rowSums(p)
  -mean(log(clip(p[cbind(seq_along(truth), as.integer(truth))])))
}
pair_loss <- function(p, truth, pair) -mean(log(clip(ifelse(truth == pair[2L], p, 1 - p))))

# The scores of a joint Grid by hand, with one fit per pair and setting.
grid_scores <- function(search, data, full = FALSE) lapply(seq_len(nrow(search$grid)), function(i) {
  vapply(search$resamples, function(rows) {
    test <- data[rows$assessment, ]
    coupled_loss(lapply(stats::setNames(nm = names(pairs)), function(id) pair_points(data[rows$analysis, ], test, pairs[[id]],
      search$grid[[paste0("..", id, "_source")]][i], if (full) search$grid[[paste0("..", id, "_full")]][i])), test$class)
  }, 0)
})

testthat::test_that("joint Grid scores are those of weighted, calibrated and coupled pairs outside the package", {
  skip_if_no_integration("tune")
  # The matched grid has fewer combinations and is part of the next test.
  search <- venn_abers_tuning(fit_pairs(pairwise_search("grid", "joint"), prediction_model = "full"))$joint
  testthat::expect_length(search$scores, 64L)
  testthat::expect_equal(unname(search$scores), grid_scores(search, three, full = TRUE), tolerance = 1e-7)
})

testthat::test_that("joint Grid scores equal rows with different weights as different training sets", {
  skip_if_no_integration("tune")
  # The second half repeats the rows of the first with other weights, so both
  # resamples train on equal data.
  half <- three[1:240, ]
  data <- rbind(half, half)
  data$w[241:480] <- hardhat::importance_weights(rev(as.double(half$w)) + .5)
  twice <- function(d) rsample::manual_rset(list(rsample::make_splits(list(analysis = 1:240, assessment = 241:480), d),
    rsample::make_splits(list(analysis = 241:480, assessment = 1:240), d)), c("A", "B"))
  tuning <- replace(pairwise_search("grid", "joint"), "joint_resamples", list(twice))
  search <- venn_abers_tuning(fit_pairs(tuning, data))$joint
  expected <- grid_scores(search, data)
  # The weights matter here, so a mix-up of the two training sets shows.
  testthat::expect_gt(max(abs(vapply(expected, diff, 0))), 1e-2)
  testthat::expect_equal(unname(search$scores), expected, tolerance = 1e-7)
  # Two settings of three pairs in two resamples; every other fit is reused.
  testthat::expect_identical(search$cost$observed_base_fits, 12L)
  testthat::expect_identical(search$budget$reused_base_fits, 36L)
  # Without weights the training sets are the same, and so are their fits.
  testthat::expect_identical(venn_abers_tuning(fit_pairs(tuning, data, weighted = FALSE))$joint$cost$observed_base_fits, 6L)
})

# The scores of a search inside a pair by hand. `rows` are the pair's rows it saw.
expect_pair_scores <- function(search, rows, pair, strategy, info) {
  expected <- lapply(search$candidates$size, function(size) vapply(search$resamples, function(part) {
    train <- rows[part$analysis, ]
    test <- rows[part$assessment, ]
    pair_loss(if (strategy == "joint") pair_points(train, test, pair, size) else glm_scores(train, test, pair, size), test$class, pair)
  }, 0))
  testthat::expect_equal(unname(search$scores), expected, tolerance = 1e-7, info = info)
  # On a tie the earlier candidate wins.
  testthat::expect_identical(search$selected$size, search$candidates$size[which.min(vapply(search$scores, mean, 0))], info = info)
}
training_rows <- function(data, pair) {
  local <- data[data$class %in% pair, ]
  local[seq_len(nrow(local) * 2 / 3), ]
}

testthat::test_that("the scores of a search inside a pair are those of weighted models of this pair", {
  skip_if_no_integration("tune")
  for (method in c("grid", "bayes")) {
    models <- venn_abers_tuning(fit_pairs(pairwise_search(method, "two_stage")))$models
    if (method == "grid") for (id in names(pairs)) models[[id]]$Inductive1$candidates$size <- models[[id]]$Inductive1$grid$size
    for (id in names(pairs)) expect_pair_scores(models[[id]]$Inductive1, training_rows(three, pairs[[id]]), pairs[[id]], "two_stage", paste(method, id))
  }
})

testthat::test_that("joint Bayes scores the pairs it chose with weights inside the resample", {
  skip_if_no_integration("tune")
  tuning <- venn_abers_tuning(fit_pairs(pairwise_search("bayes", "joint")))
  rows <- tuning$joint$resamples[[1L]]
  train <- three[rows$analysis, ]
  test <- three[rows$assessment, ]
  chosen <- tuning$joint$decisions[[1L]][[1L]]
  for (id in names(pairs)) {
    expect_pair_scores(chosen[[id]]$Inductive1, training_rows(train, pairs[[id]]), pairs[[id]], "joint", paste("resample", id))
    expect_pair_scores(tuning$models[[id]]$Inductive1, training_rows(three, pairs[[id]]), pairs[[id]], "joint", id)
  }
  points <- lapply(stats::setNames(nm = names(pairs)), function(id) pair_points(train, test, pairs[[id]], chosen[[id]]$Inductive1$selected$size))
  testthat::expect_equal(tuning$joint$scores[[1L]][[1L]], coupled_loss(points, test$class), tolerance = 1e-7)
})
