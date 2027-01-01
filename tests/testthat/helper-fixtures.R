# Data, plans and reference calculations that several test files use. A one-line
# plan or data set stays in the test that chooses it.

# A parity fixture from extdata; every column but `text_columns` is numeric.
read_fixture <- function(name, text_columns) {
  fixture <- read.csv(file.path("extdata", name), colClasses = "character")
  for (column in setdiff(names(fixture), text_columns)) fixture[[column]] <- as.numeric(fixture[[column]])
  fixture
}

# Class probabilities of a fitted workflow as a matrix with the class names as
# column names, in the order of `classes` where given.
probability_matrix <- function(model, data, classes = NULL) {
  p <- predict(model, data, type = "prob")
  if (!is.null(classes)) p <- p[paste0(".pred_", classes)]
  p <- as.matrix(p)
  colnames(p) <- sub("^\\.pred_", "", colnames(p))
  p
}

# Class predictions as parsnip names them, with ties and with rows at 0 and 1,
# and an outcome that depends on them. For the components of tailor and probably.
component_predictions <- function(classes, n = 90L) {
  raw <- vapply(seq_along(classes), function(j) round(exp(sin(seq_len(n) * (j + .3)) + cos(j * seq_len(n) / 7)), 1), numeric(n))
  raw[1:3, ] <- diag(length(classes))[rep_len(seq_along(classes), 3L), ]
  p <- raw / rowSums(raw)
  truth <- classes[1L + (seq_len(n) * 7L + (p[, 1L] < .4)) %% length(classes)]
  data <- data.frame(truth = factor(truth, levels = classes),
    .pred_class = factor(classes[max.col(p, "first")], levels = classes), p)
  names(data)[-(1:2)] <- paste0(".pred_", classes)
  tibble::as_tibble(data)
}
# The probability columns of a data frame of predictions as a matrix for venn_abers().
class_matrix <- function(data, classes) {
  p <- as.matrix(as.data.frame(data)[paste0(".pred_", classes)])
  dimnames(p) <- list(NULL, classes)
  p
}

# Tied, negative and positive numeric predictions, and outcomes beyond their range.
numeric_predictions <- function(n = 90L) {
  prediction <- round(3 * sin(seq_len(n) * 1.3) + cos(seq_len(n) / 7), 1)
  tibble::tibble(truth = prediction^2 / 2 + prediction + 2 * sin(seq_len(n) * 7.7), .pred = prediction)
}

# One-vs-one coupling written down independently of the package. Column j of
# `q` is the probability of the second class of pair j.
couple_reference <- function(q, classes) {
  pairs <- combn(classes, 2, simplify = FALSE)
  p <- vapply(classes, function(cl) {
    relevant <- which(vapply(pairs, function(pair) cl %in% pair, logical(1)))
    odds <- lapply(relevant, function(j) {
      prob <- if (cl == pairs[[j]][2L]) q[, j] else 1 - q[, j]
      (1 - prob) / prob
    })
    1 / (1 + Reduce(`+`, odds))
  }, numeric(nrow(q)))
  p <- matrix(p, nrow(q), length(classes))
  p / rowSums(p)
}

# Binary data whose truth is quadratic in x, with a workflow that tunes the
# polynomial degree.
polynomial_binary_data <- function(n) {
  withr::with_seed(11, {
    x <- rnorm(n, sd = 1.5)
    truth <- factor(ifelse(stats::runif(n) < stats::plogis(x - .4 * x^2 + .5), "yes", "no"), levels = c("no", "yes"))
    data.frame(row_id = seq_len(n), x = x, truth = truth)
  })
}
polynomial_tuned_base <- function(data, engine = parsnip::logistic_reg(engine = "glm")) {
  recipe <- recipes::recipe(truth ~ ., data = data) |>
    recipes::update_role(row_id, new_role = "id") |>
    recipes::step_poly(x, degree = tune::tune("degree"))
  workflows::workflow() |> workflows::add_recipe(recipe) |> workflows::add_model(engine)
}
flip_truth <- function(data, rows) {
  data$truth[rows] <- ifelse(data$truth[rows] == "yes", "no", "yes")
  data
}

# Positional plans keep every role fixed when target values are mutated.
positional_va <- function(data) {
  n <- nrow(data)
  rsample::make_splits(list(analysis = seq_len(n - n %/% 4L), assessment = seq.int(n - n %/% 4L + 1L, n)), data)
}
positional_holdout <- function(data) {
  n <- nrow(data)
  rsample::make_splits(list(analysis = seq_len(n - n %/% 3L), assessment = seq.int(n - n %/% 3L + 1L, n)), data)
}
positional_ensemble <- function(data) {
  n <- nrow(data)
  half <- list(seq_len(n %/% 2L), seq.int(n %/% 2L + 1L, n))
  rsample::manual_rset(lapply(half, function(P)
    rsample::make_splits(list(analysis = setdiff(seq_len(n), P), assessment = P), data)), c("first", "second"))
}
unstratified_selection <- function(d) rsample::vfold_cv(d, v = 2)
stratified_selection <- function(d) rsample::vfold_cv(d, v = 2, strata = truth, pool = 0)

# An integer tuning parameter from 1 to `upper`.
integer_param <- function(id, upper) dials::new_quant_param(type = "integer", range = c(1L, upper),
  inclusive = c(TRUE, TRUE), label = stats::setNames(id, id))

# Numeric data without randomness, with a workflow that normalizes for lm.
sine_regression_data <- function() data.frame(x = sin(1:96), z = cos((1:96) / 4),
  truth = 10 + 3 * sin(1:96) + cos(1:96) + sin((1:96) / 4))
sine_regression_base <- function(d) workflows::workflow() |>
  workflows::add_recipe(recipes::recipe(truth ~ ., d) |> recipes::step_normalize(recipes::all_numeric_predictors())) |>
  workflows::add_model(parsnip::linear_reg(engine = "lm"))
environment(sine_regression_base) <- globalenv() # a saved recipe keeps the environment of its formula
