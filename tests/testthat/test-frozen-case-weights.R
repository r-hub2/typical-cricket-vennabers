# Case weights and calibrate_workflow() (ADR 0005). Weights of the user's own
# earlier fit stay in that fit. A weight column in the calibration data has no
# effect: frequency weights are refused, because every row counts once, and
# importance weights are ignored and noted. Nothing names the column here, so
# its class tells what it is.

frozen_data <- function(task = "binary", weights = hardhat::importance_weights, n = 120L) {
  x <- sin(1:n)
  z <- cos(1:n * 1.7)
  noise <- cos(1:n * 2.3)
  truth <- switch(task,
    regression = x + z / 2 + cos(1:n) / 3,
    binary = factor(ifelse(x + noise > 0, "yes", "no"), levels = c("yes", "no")),
    factor(c("a", "b", "c")[1L + (x + noise > -.3) + (x + noise + z > .4)]))
  data.frame(x, z, w = weights(rep(c(1, 4, 0, 2, 2, 5), length.out = n)), truth)
}
frozen_tasks <- function() {
  tree <- parsnip::decision_tree(mode = "classification", engine = "rpart", min_n = 5)
  list(binary = list(model = parsnip::logistic_reg(engine = "glm")),
    ovo = list(model = tree, classification = "ovo"),
    ovr = list(model = tree, classification = "ovr"),
    regression = list(model = parsnip::linear_reg(engine = "lm")))
}
frozen_base <- function(model, outcome = "truth", recipe_data = NULL) {
  flow <- workflows::add_model(workflows::workflow(), model)
  formula <- stats::reformulate(".", outcome)
  if (is.null(recipe_data)) return(workflows::add_formula(flow, formula))
  workflows::add_recipe(flow, recipes::recipe(formula, recipe_data) |> recipes::step_normalize(recipes::all_numeric_predictors()))
}
# glm warns about non-integer successes.
train <- function(...) suppressWarnings(generics::fit(...))
adopt <- function(fitted, data, options = list(), outcome = "truth") {
  do.call(calibrate_workflow, c(list(fitted, data, outcome), options))
}
shown <- function(x) trimws(utils::capture.output(print(x)))
ignored_note <- function(column) paste0("case weights: column ", sQuote(column), " of the calibration data ignored; calibrated for rows as sampled")
# The same data without the binding to a schema.
unbound <- function(data) {
  attr(data, "vennabers_schema") <- NULL
  data
}

testthat::test_that("frequency weights in the calibration data are refused with both ways out", {
  skip_if_no_integration("rpart")
  tasks <- frozen_tasks()
  for (task in names(tasks)) {
    data <- frozen_data(task)
    counts <- frozen_data(task, hardhat::frequency_weights)
    options <- tasks[[task]][-1L]
    for (trained in c("unweighted", "importance", "frequency")) {
      label <- paste(task, trained)
      rows <- if (trained == "frequency") counts[1:60, ] else data[1:60, ]
      base <- frozen_base(tasks[[task]]$model)
      # A workflow trained with weights of either class stays accepted.
      earlier <- if (trained == "unweighted") train(base, rows[names(rows) != "w"]) else train(workflows::add_case_weights(base, w), rows)
      testthat::expect_s3_class(adopt(earlier, data[61:120, c("x", "z", "truth")], options), "vennabers_frozen")
      error <- expect_error_text(adopt(earlier, counts[61:120, ], options), "`frequency_weights()`", info = label)
      testthat::expect_match(conditionMessage(error), sQuote("w"), fixed = TRUE)
      testthat::expect_match(conditionMessage(error), "one row per observation", fixed = TRUE)
      testthat::expect_match(conditionMessage(error), "`importance_weights()`", fixed = TRUE)
      # New data to predict are not calibrated on; a count there changes nothing.
      fitted <- adopt(earlier, data[61:120, c("x", "z", "truth")], options)
      testthat::expect_identical(predict(fitted, counts), predict(fitted, data[c("x", "z")]), info = label)
    }
  }
})

testthat::test_that("importance weights in the calibration data change nothing but the note", {
  skip_if_no_integration("rpart")
  tasks <- frozen_tasks()
  for (task in names(tasks)) for (kind in c("formula", "recipe")) {
    label <- paste(task, kind)
    data <- frozen_data(task)
    options <- tasks[[task]][-1L]
    earlier <- train(workflows::add_case_weights(frozen_base(tasks[[task]]$model, recipe_data = if (kind == "recipe") data), w), data[1:60, ])
    plain <- adopt(earlier, data[61:120, c("x", "z", "truth")], options)
    # The column has any name and place; `w` as a plain number is no weight.
    rows <- data[61:120, c("w", "x", "z", "truth")]
    names(rows)[1L] <- "my weights"
    noted <- adopt(earlier, rows, options)
    testthat::expect_identical(setdiff(names(noted), names(plain)), "case_weights", info = label)
    testthat::expect_identical(unclass(noted)[names(plain)], unclass(plain), info = label)
    testthat::expect_identical(predict(noted, data), predict(plain, data), info = label)
    testthat::expect_identical(venn_abers_details(noted, data), venn_abers_details(plain, data), info = label)
    testthat::expect_true(ignored_note("my weights") %in% shown(noted), info = label)
    # Without a weight column print() is that of 1.1.0.
    testthat::expect_identical(shown(plain), setdiff(shown(noted), ignored_note("my weights")), info = label)
    rows[[1L]] <- as.double(rows[[1L]])
    testthat::expect_identical(adopt(earlier, rows, options), plain, info = label)
  }
})

testthat::test_that("a weight column that the frozen workflow learned as a predictor is not noted as ignored", {
  skip_if_no_integration()
  data <- frozen_data()
  # Without add_case_weights() a formula with a dot takes the column as a number.
  earlier <- train(frozen_base(parsnip::logistic_reg(engine = "glm")), data[1:60, ])
  fitted <- adopt(earlier, data[61:120, ])
  testthat::expect_identical(fitted$predictors, c("x", "z", "w"))
  testthat::expect_false("case_weights" %in% names(fitted))
  testthat::expect_no_match(shown(fitted), "case weights")
  # Other weight columns are, all of them.
  rows <- data[61:120, ]
  rows$v <- rows$w
  testthat::expect_true(ignored_note("v") %in% shown(adopt(earlier, rows)))
  rows$u <- rows$w
  testthat::expect_true(paste0("case weights: columns ", sQuote("v"), ", ", sQuote("u"),
    " of the calibration data ignored; calibrated for rows as sampled") %in% shown(adopt(earlier, rows)))
})

testthat::test_that("a weighted workflow with a schema is adopted, and the weight column is no part of the schema", {
  skip_if_no_integration("rpart")
  tasks <- frozen_tasks()
  for (task in names(tasks)) for (kind in c("formula", "variables", "recipe")) {
    label <- paste(task, kind)
    data <- frozen_data(task)
    # Names that need a schema.
    original <- stats::setNames(data[c("x", "z", "truth")], c("vaV0002", "a b", ".pred_class"))
    options <- tasks[[task]][-1L]
    schema <- do.call(venn_abers_schema, c(list(original, ".pred_class"), options))
    encoded <- venn_abers_encode(original, schema)
    weighted <- encoded
    weighted$w <- data$w
    base <- if (kind == "variables") {
      workflows::workflow() |> workflows::add_variables(vaV0003, tidyselect::everything()) |> workflows::add_model(tasks[[task]]$model)
    } else frozen_base(tasks[[task]]$model, "vaV0003", if (kind == "recipe") weighted)
    earlier <- train(workflows::add_case_weights(base, w), weighted[1:60, ])
    plain <- adopt(earlier, encoded[61:120, ], c(list(schema = schema)), "vaV0003")
    noted <- adopt(earlier, weighted[61:120, c(4L, 3L, 1L, 2L)], c(list(schema = schema)), "vaV0003")
    testthat::expect_identical(setdiff(names(noted), names(plain)), "case_weights", info = label)
    testthat::expect_identical(unclass(noted)[names(plain)], unclass(plain), info = label)
    testthat::expect_true(ignored_note("w") %in% shown(noted), info = label)
    # Without the schema the same steps learn the same.
    base <- if (kind == "recipe") frozen_base(tasks[[task]]$model, "vaV0003", unbound(weighted)) else base
    direct <- train(workflows::add_case_weights(base, w), unbound(weighted)[1:60, ])
    direct <- adopt(direct, unbound(encoded)[61:120, ], options, "vaV0003")
    testthat::expect_identical(plain$calibrator, direct$calibrator, info = label)
    # New data may have the column or not, under any name.
    renamed <- stats::setNames(weighted, c(names(encoded), "other weights"))
    for (new in list(weighted, weighted[c("w", "vaV0002", "vaV0001")], renamed)) {
      testthat::expect_identical(predict(noted, new), predict(plain, encoded), info = label)
      testthat::expect_identical(venn_abers_details(noted, new), venn_abers_details(plain, encoded), info = label)
    }
  }
})

testthat::test_that("with a schema every other extra column is still an error", {
  skip_if_no_integration()
  data <- frozen_data()
  original <- stats::setNames(data[c("x", "z", "truth")], c("vaV0002", "a b", ".pred_class"))
  schema <- venn_abers_schema(original, ".pred_class")
  encoded <- venn_abers_encode(original, schema)
  weighted <- encoded
  weighted$w <- data$w
  counts <- encoded
  counts$w <- frozen_data(weights = hardhat::frequency_weights)$w
  number <- encoded
  number$w <- as.double(data$w)
  earlier <- train(workflows::add_case_weights(frozen_base(parsnip::logistic_reg(engine = "glm"), "vaV0003"), w), weighted[1:60, ])
  adopt_encoded <- function(rows) calibrate_workflow(earlier, rows[61:120, ], "vaV0003", schema = schema)
  fitted <- adopt_encoded(weighted)
  expect_error_text(adopt_encoded(counts), "`data_calibration` has `frequency_weights()`")
  # A plain number is no weight column, whatever its name.
  expect_error_text(adopt_encoded(number), "Data must contain the schema's encoded columns")
  expect_error_text(predict(fitted, number), "New data must contain the schema's encoded predictor columns")
  expect_error_text(venn_abers_details(fitted, number), "New data must contain the schema's encoded predictor columns")
  expect_error_text(adopt_encoded(weighted[c("vaV0001", "vaV0003", "w")]), "Data must contain the schema's encoded columns")
  expect_error_text(predict(fitted, weighted[c("vaV0001", "w")]), "New data must contain the schema's encoded predictor columns")
  # A recipe with a column that the schema does not know is still refused.
  extra <- weighted
  extra$v <- 1:120
  other <- train(workflows::add_case_weights(frozen_base(parsnip::logistic_reg(engine = "glm"), "vaV0003", extra), w), extra[1:60, ])
  expect_error_text(calibrate_workflow(other, weighted[61:120, ], "vaV0003", schema = schema), "must agree with `schema`")
})

testthat::test_that("a schema that encoded the weight column keeps its frozen fits", {
  skip_if_no_integration()
  # 1.1.0 accepted this: the recipe knows the column, and the schema does too.
  original <- stats::setNames(frozen_data(), c("a b", "class", "weight", ".pred_class"))
  schema <- venn_abers_schema(original, ".pred_class")
  encoded <- venn_abers_encode(original, schema)
  earlier <- train(workflows::add_case_weights(frozen_base(parsnip::logistic_reg(engine = "glm"), "vaV0004", encoded), vaV0003), encoded[1:60, ])
  fitted <- calibrate_workflow(earlier, encoded[61:120, ], "vaV0004", schema = schema)
  held <- encoded[61:120, ]
  testthat::expect_identical(fitted$calibrator, venn_abers(held$vaV0004 == "vaL0001", predict(earlier, held, type = "prob")$.pred_vaL0001))
  testthat::expect_identical(dim(predict(fitted, encoded[1:3, ])), c(3L, 2L))
  # Without add_case_weights() the column is a predictor and must reach the model.
  learned <- train(frozen_base(parsnip::logistic_reg(engine = "glm"), "vaV0004"), encoded[1:60, ])
  fitted <- calibrate_workflow(learned, held, "vaV0004", schema = schema)
  testthat::expect_identical(fitted$predictors, c("vaV0001", "vaV0002", "vaV0003"))
  testthat::expect_identical(fitted$calibrator, venn_abers(held$vaV0004 == "vaL0001", predict(learned, held, type = "prob")$.pred_vaL0001))
  testthat::expect_false("case_weights" %in% names(fitted))
})
