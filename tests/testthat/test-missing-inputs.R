# Missing and unusable inputs (#134): rows without a base prediction come back
# as NA, are dropped from calibration with a warning, and never decide by their
# split whether a fit succeeds. Every other invalid base value names its rows.

missing_data <- function(n = 160L, missing = c(3L, 60:75)) {
  withr::with_seed(7, {
    d <- data.frame(x = stats::rnorm(n), z = stats::rnorm(n))
    noise <- stats::rnorm(n)
    d$binary <- factor(ifelse(d$x + noise > 0, "yes", "no"), levels = c("yes", "no"))
    d$multi <- factor(c("a", "b", "c")[1L + (d$x + noise > -.5) + (d$x + noise > .5)], levels = c("a", "b", "c"))
    d$number <- d$x + noise
  })
  d$x[missing] <- NA
  d
}

# Class centroids: a probability model that returns NA for NA predictors.
missing_softmax <- function(edit = function(p, new_data) p) model_adapter("classification",
  fit = function(x, y) list(levels = levels(y), centers = tapply(x$x, y, mean, na.rm = TRUE), rows = nrow(x)),
  predict = function(object, new_data) {
    p <- exp(-outer(new_data$x, as.vector(object$centers), function(x, m) (x - m)^2))
    p <- p / rowSums(p)
    dimnames(p) <- list(NULL, object$levels)
    edit(p, new_data)
  })

missing_base <- function(outcome, spec = switch(outcome, binary = parsnip::logistic_reg(),
                                                multi = missing_softmax(), number = parsnip::linear_reg())) {
  workflows::workflow() |> workflows::add_formula(stats::reformulate(c("x", "z"), outcome)) |>
    workflows::add_model(spec)
}

missing_fit <- function(outcome, data, ..., spec = NULL, seed = 1) {
  base <- if (is.null(spec)) missing_base(outcome) else missing_base(outcome, spec)
  generics::fit(calibrated_workflow(base, outcome, predictors = c("x", "z"), ..., seed = seed), data)
}

missing_state <- function(fit) if (inherits(fit, "workflow")) workflows::extract_fit_engine(fit) else fit

# Row 2 of `new` has no base prediction; rows 1 and 3 must equal their own predictions.
expect_missing_row <- function(fit, info = NULL) {
  new <- data.frame(x = c(-.4, NA, .9), z = c(.2, .1, -.3))
  regression <- is.null(missing_state(fit)$class_levels)
  for (type in if (regression) "numeric" else c("prob", "class")) {
    all_rows <- as.data.frame(predict(fit, new, type = type))
    testthat::expect_identical(rowSums(is.na(all_rows)), c(0, ncol(all_rows), 0), info = info)
    testthat::expect_equal(all_rows[c(1L, 3L), , drop = FALSE],
      as.data.frame(predict(fit, new[c(1L, 3L), ], type = type)), tolerance = 0, ignore_attr = TRUE, info = info)
  }
  testthat::expect_true(all(is.na(predict(fit, new[2L, ]))), info = info)
  full <- venn_abers_details(fit, new)
  part <- venn_abers_details(fit, new[c(1L, 3L), ])
  testthat::expect_identical(full$prediction, predict(fit, new, type = if (regression) "numeric" else "prob"), info = info)
  for (table in intersect(c("details", "aggregate"), names(full))) {
    columns <- intersect(c("prediction", "lower", "upper", "probability"), names(full[[table]]))
    gone <- full[[table]]$row == 2L
    testthat::expect_true(any(gone) && all(is.na(full[[table]][gone, columns])), info = info)
    # Identity columns stay complete, also on the missing row.
    testthat::expect_false(anyNA(full[[table]][setdiff(names(full[[table]]), columns)]), info = info)
    testthat::expect_equal(as.data.frame(full[[table]][!gone, columns]), as.data.frame(part[[table]][columns]),
      tolerance = 0, ignore_attr = TRUE, info = info)
  }
}

testthat::test_that("rows without a base prediction come back as NA from every trainable fit", {
  skip_if_no_integration()
  d <- missing_data(missing = integer())
  cases <- list(list("binary"), list("multi", classification = "ovo"), list("multi", classification = "ovr"),
                list("multi", classification = "ovo", model_training = "pairwise"), list("number"))
  for (case in cases) for (method in c("inductive", "cross")) for (mode in c("matched", "full")) {
    args <- c(list(case[[1L]], d, method = method, prediction_model = mode), case[-1L], if (method == "cross") list(v = 3))
    expect_missing_row(do.call(missing_fit, args), paste(unlist(case), method, mode, collapse = " "))
  }
})

testthat::test_that("rows without a base prediction come back as NA from every frozen fit", {
  skip_if_no_integration()
  d <- missing_data(missing = integer())
  for (case in list(list("binary"), list("multi", classification = "ovo"), list("multi", classification = "ovr"), list("number"))) {
    frozen <- generics::fit(missing_base(case[[1L]]), d[1:80, ])
    expect_missing_row(do.call(calibrate_workflow, c(list(frozen, d[81:160, ], case[[1L]]), case[-1L])),
                       paste(unlist(case), collapse = " "))
  }
})

testthat::test_that("a row that only one source model cannot predict is missing as a whole", {
  skip_if_no_integration()
  d <- missing_data(missing = integer())
  switch <- new.env()
  switch$hide <- FALSE
  plan <- rsample::manual_rset(list(rsample::make_splits(list(analysis = 101:160, assessment = 1:100), d[c("x", "z", "binary")]),
                                    rsample::make_splits(list(analysis = 1:100, assessment = 101:160), d[c("x", "z", "binary")])),
                               c("Fold1", "Fold2"))
  spec <- model_adapter("classification",
    fit = function(x, y) list(levels = levels(y), rows = nrow(x), switch = switch),
    predict = function(object, new_data) {
      p <- stats::plogis(new_data$x)
      # Only the model of Fold1, trained on 60 rows, loses the second row.
      if (object$switch$hide && object$rows == 60L) p[2L] <- NA
      matrix(c(p, 1 - p), ncol = 2L, dimnames = list(NULL, object$levels))
    })
  fit <- missing_fit("binary", d, method = "cross", splits = plan, spec = spec)
  new <- data.frame(x = c(-1, 0, 1), z = 0)
  before <- venn_abers_details(fit, new)
  switch$hide <- TRUE
  after <- venn_abers_details(fit, new)
  testthat::expect_identical(is.na(after$prediction$.pred_yes), c(FALSE, TRUE, FALSE))
  testthat::expect_identical(after$prediction[c(1L, 3L), ], before$prediction[c(1L, 3L), ])
  testthat::expect_true(all(is.na(after$details[after$details$row == 2L, c("lower", "upper", "probability")])))
})

testthat::test_that("a novel factor level that the engine turns into NA does not reject the batch", {
  skip_if_no_integration()
  d <- missing_data(missing = integer())
  d$x <- factor(ifelse(d$x > 0, "high", "low"))
  for (fit in list(missing_fit("binary", d), calibrate_workflow(generics::fit(missing_base("binary"), d), d, "binary"))) {
    p <- suppressWarnings(predict(fit, data.frame(x = factor(c("high", "new", "low")), z = 0), type = "prob"))
    testthat::expect_identical(is.na(p$.pred_yes), c(FALSE, TRUE, FALSE))
  }
})

testthat::test_that("the split does not decide whether data with missing predictors can be fitted", {
  skip_if_no_integration()
  d <- missing_data()
  gone <- which(is.na(d$x))
  for (outcome in c("binary", "multi", "number")) for (method in c("inductive", "cross")) for (seed in 1:6) {
    args <- list(outcome, d, method = method, seed = seed)
    if (outcome == "multi") args$classification <- "ovo"
    if (outcome == "number") args$epsilon <- .2
    warnings <- testthat::capture_warnings(fit <- do.call(missing_fit, args))
    info <- paste(outcome, method, seed)
    state <- missing_state(fit)
    held <- unlist(lapply(state$folds, `[[`, "assessment"))
    used <- unlist(lapply(state$calibration, `[[`, "row"))
    lost <- intersect(held, gone)
    testthat::expect_setequal(used, setdiff(held, gone))
    testthat::expect_length(warnings, if (length(lost)) 1L else 0L)
    if (length(lost)) testthat::expect_match(warnings,
      paste0("Dropped ", length(lost), " of ", length(held), " calibration rows with a missing base prediction"), info = info)
    # Regression moderation follows the rows that calibrate.
    if (outcome == "number") {
      k <- lengths(lapply(state$calibration, `[[`, "row"))
      testthat::expect_equal(state$parameters$effective$epsilon, 2 * floor(.2 * (k + 1) / 2) / (k + 1), info = info)
    }
    testthat::expect_false(anyNA(predict(fit, data.frame(x = c(-1, 1), z = 0))), info = info)
  }
})

testthat::test_that("dropping calibration rows equals calibrating without them", {
  skip_if_no_integration()
  d <- missing_data()
  gone <- is.na(d$x)
  for (case in list(list("binary"), list("multi", classification = "ovo"), list("multi", classification = "ovr"), list("number", epsilon = .2))) {
    frozen <- generics::fit(missing_base(case[[1L]]), d)
    adopt <- function(data) do.call(calibrate_workflow, c(list(frozen, data, case[[1L]]), case[-1L]))
    testthat::expect_warning(fit <- adopt(d), "Dropped 17 of 160 calibration rows .* \\(rows 3, 60, 61, 62, 63 and 12 more\\)")
    clean <- adopt(d[!gone, ])
    testthat::expect_identical(fit[c("calibrator", "calibration_size", "parameters")],
                               clean[c("calibrator", "calibration_size", "parameters")])
  }
  # The pair of a pairwise fit is named, with rows of the complete data.
  testthat::expect_warning(testthat::expect_warning(testthat::expect_warning(
    missing_fit("multi", d, classification = "ovo", model_training = "pairwise", method = "cross", v = 3),
    "pair_1: Dropped"), "pair_2: Dropped"), "pair_3: Dropped")
})

testthat::test_that("too few usable calibration rows stop with the reason", {
  skip_if_no_integration()
  d <- missing_data(missing = integer())
  fixed <- function(assessment, outcome) rsample::make_splits(
    list(analysis = setdiff(1:160, assessment), assessment = assessment), d[c("x", "z", outcome)])
  d$x[1:20] <- NA
  testthat::expect_error(missing_fit("binary", d, splits = fixed(1:20, "binary")),
                         "^Inductive1 base workflow returned a missing prediction for all 20 calibration rows\\. .*impute")
  testthat::expect_error(calibrate_workflow(generics::fit(missing_base("binary"), d), d[1:20, ], "binary"),
                         "missing prediction for all 20 calibration rows", fixed = TRUE)
  testthat::expect_error(suppressWarnings(missing_fit("number", d, splits = fixed(1:22, "number"))),
                         "After dropping 20 calibration rows with a missing base prediction: Inductive1 calibration size 2", fixed = TRUE)
  # Only class "a" keeps rows: the shared OvO and the pair domain both name it.
  held <- c(1:20, utils::head(which(d$multi == "a" & seq_len(160) > 20), 5L))
  testthat::expect_error(suppressWarnings(missing_fit("multi", d, classification = "ovo", splits = fixed(held, "multi"))),
                         "After dropping 20 calibration rows with a missing base prediction: Every class in `truth` must be observed in the calibration set; missing: 'b', 'c'.", fixed = TRUE)
  one_class <- function(data) {
    # Calibrate on every missing row and five rows of the pair's first class.
    first <- which(!is.na(data$x) & data$multi == levels(data$multi)[1L])
    held <- c(which(is.na(data$x)), utils::head(first, 5L))
    rsample::make_splits(list(analysis = setdiff(seq_len(nrow(data)), held), assessment = held), data)
  }
  testthat::expect_error(suppressWarnings(missing_fit("multi", d, classification = "ovo", model_training = "pairwise", splits = one_class)),
                         "^pair_1: After dropping [0-9]+ calibration rows .*: Both pair classes must occur in assessment")
})

testthat::test_that("missing outcomes are rejected before any split or fit", {
  skip_if_no_integration()
  d <- missing_data(missing = integer())
  fits <- 0L
  count <- function(mode) model_adapter(mode, fit = function(x, y) fits <<- fits + 1L, predict = function(object, new_data) NULL)
  for (outcome in c("binary", "multi", "number")) {
    base <- missing_base(outcome)
    args <- if (outcome == "multi") list(classification = "ovo")
    model <- do.call(calibrated_workflow, c(list(missing_base(outcome, count(if (outcome == "number") "regression" else "classification")),
                                                 outcome, seed = 1), args))
    frozen <- generics::fit(base, d)
    bad <- d
    bad[c(3L, 90L), outcome] <- NA
    message <- paste0("Outcome '", outcome, "' must be nonmissing; it has 2 missing values (rows 3, 90). Remove these rows")
    testthat::expect_error(generics::fit(model, bad), message, fixed = TRUE)
    testthat::expect_error(do.call(calibrate_workflow, c(list(frozen, bad, outcome), args)), message, fixed = TRUE)
  }
  testthat::expect_identical(fits, 0L)
})

testthat::test_that("other invalid base predictions stop and name their rows", {
  skip_if_no_integration()
  d <- missing_data(missing = integer())
  new <- data.frame(x = c(0, 5, NA, 6), z = 0)
  # Values above 4 trigger the fault, so the fit itself is valid.
  far <- function(value) function(p, new_data) { p[which(new_data$x > 4), 1L] <- value; p }
  for (value in c(1.5, Inf, -.1, .9)) {
    fit <- missing_fit("binary", d, spec = missing_softmax(far(value)))
    testthat::expect_error(predict(fit, new, type = "prob"),
      "^Inductive1 base workflow probability prediction .*; invalid in rows 2, 4\\.$")
    testthat::expect_error(venn_abers_details(fit, new),
      "^Inductive1 base workflow probability prediction .*; invalid in rows 2, 4\\.$")
  }
  number <- model_adapter("regression", fit = function(x, y) mean(y),
    predict = function(object, new_data) ifelse(new_data$x > 4, Inf, object + new_data$x))
  testthat::expect_error(predict(missing_fit("number", d, spec = number), new),
    "^Inductive1 base workflow numeric prediction: .*, infinite in rows 2, 4\\.$")
  # The package's own boundary, for engines without a checked adapter.
  p <- data.frame(.pred_yes = c(.2, NA, 1.2, .5), .pred_no = c(.8, .4, -.2, .4))
  check <- function(p, ...) vennabers:::.validate_base_probabilities(p, nrow(p), c("yes", "no"), "Fold1", ...)
  testthat::expect_error(check(p), "^Fold1 base workflow must return finite probabilities .*; rows 3, 4 outside")
  testthat::expect_error(check(p, c("9", "10", "11", "12")),
    "^Fold1 base workflow must return finite probabilities .*; rows 11, 12 outside")
  # A partly missing row is missing as a whole.
  testthat::expect_identical(check(p[1:2, ]), data.frame(.pred_yes = c(.2, NA), .pred_no = c(.8, NA)))
  testthat::expect_error(check(p[1:2, ], missing_ok = FALSE),
    "^Fold1 base workflow must return finite probabilities .*; row 2 outside")
  testthat::expect_error(vennabers:::.validate_base_numeric(c(1, NA, -Inf), "Fold1 prediction"),
    "`Fold1 prediction` must be a numeric vector of finite values; row 3 infinite.", fixed = TRUE)
})

testthat::test_that("a full model that cannot predict stops the fit", {
  skip_if_no_integration()
  d <- missing_data(missing = integer())
  broken <- model_adapter("classification", fit = function(x, y) list(levels = levels(y), rows = nrow(x)),
    predict = function(object, new_data) {
      p <- if (object$rows == 160L) rep(NA_real_, nrow(new_data)) else stats::plogis(new_data$x)
      matrix(c(p, 1 - p), ncol = 2L, dimnames = list(NULL, object$levels))
    })
  testthat::expect_error(missing_fit("binary", d, prediction_model = "full", spec = broken),
                         "^Full1 base workflow must return a finite prediction for row [0-9]+,")
  # A missing first row says nothing about the full model.
  d$x[1L] <- NA
  testthat::expect_no_error(suppressWarnings(missing_fit("binary", d, prediction_model = "full")))
})

testthat::test_that("postprocessors learn without missing P rows and pass missing rows on", {
  skip_if_no_integration("tailor", "probably", "nnet")
  d <- missing_data(n = 240L)
  cases <- list(list("binary", "sigmoid", sigmoid_input = "probability"), list("binary", "sigmoid", sigmoid_input = "glm_link"),
                list("binary", "sigmoid", sigmoid_input = "probability_logit"),
                list("binary", "tailor_logistic"), list("multi", "tailor_multinomial"),
                list("number", "tailor_linear"), list("number", "isotonic_numeric"))
  for (case in cases) for (strategy in c("holdout", "ensemble")) {
    post <- c(list(method = case[[2L]], strategy = strategy), if (strategy == "holdout") list(prop = .4) else list(v = 2), case[-(1:2)])
    args <- list(case[[1L]], d, postprocessing = post, prediction_model = "full")
    if (case[[1L]] == "multi") args$classification <- "ovr"
    info <- paste(case[[2L]], strategy)
    warnings <- testthat::capture_warnings(fit <- do.call(missing_fit, args))
    testthat::expect_true(any(grepl("P rows with a missing base prediction", warnings)), info = info)
    expect_missing_row(fit, info)
  }
})

testthat::test_that("a postprocessor names P when its usable rows are too few", {
  skip_if_no_integration()
  d <- missing_data(missing = integer())
  d$x[81:119] <- NA
  plan <- function(data) rsample::make_splits(list(analysis = c(1:80, 121:nrow(data)), assessment = 81:120), data)
  outer <- rsample::make_splits(list(analysis = 1:150, assessment = 151:160), d[c("x", "z", "number")])
  testthat::expect_error(suppressWarnings(missing_fit("number", d, splits = outer,
    postprocessing = list(method = "isotonic_numeric", strategy = "holdout", splits = plan))),
      "P has 1 rows; requires at least 2", fixed = TRUE)
})

testthat::test_that("tuning scores candidates on the rows they can predict", {
  skip_if_no_integration("tune", "dials", "yardstick")
  d <- missing_data(n = 240L)
  search <- list(method = "grid", grid = data.frame(loss = c("log", "brier")), primary_metric = yardstick::brier_class,
                 resamples = function(data) rsample::vfold_cv(data, v = 2))
  model <- calibrated_workflow(missing_base("binary"), "binary", predictors = c("x", "z"), loss = tune::tune("loss"), seed = 1,
    tuning = list(strategy = "two_stage", calibration = search, selection_prop = .5))
  fit <- suppressWarnings(generics::fit(model, d))
  candidates <- venn_abers_tuning(fit)$calibration$candidates
  testthat::expect_identical(candidates$status, c("eligible", "eligible"))
  testthat::expect_true(all(is.finite(candidates$estimate)))
  score <- function(p, truth = factor(c("yes", "no", "yes"), levels = c("yes", "no")))
    vennabers:::.tuning_score(yardstick::brier_class, data.frame(.pred_yes = p, .pred_no = 1 - p), truth, "truth", levels(truth), "first", "binary")
  testthat::expect_equal(score(c(.8, .4, NA)), score(c(.8, .4), factor(c("yes", "no"), levels = c("yes", "no"))))
  testthat::expect_error(score(rep(NA_real_, 3)), "finite class probabilities", fixed = TRUE)
})

testthat::test_that("schemas decode predictions with missing rows", {
  skip_if_no_integration()
  d <- missing_data(missing = integer())
  for (outcome in c("binary", "number")) {
    original <- d[c("x", "z", outcome)]
    schema <- if (outcome == "binary") venn_abers_schema(original, outcome, classification = "binary", event_level = "first") else
      venn_abers_schema(original, outcome)
    encoded <- venn_abers_encode(original, schema)
    base <- workflows::workflow() |> workflows::add_recipe(recipes::recipe(stats::reformulate(".", schema$encoded_outcome), encoded)) |>
      workflows::add_model(if (outcome == "binary") parsnip::logistic_reg() else parsnip::linear_reg())
    fit <- generics::fit(calibrated_workflow(base, schema$encoded_outcome, schema = schema, seed = 1), encoded)
    new <- venn_abers_encode(data.frame(x = c(0, NA), z = 0), schema)
    decoded <- venn_abers_decode(predict(fit, new, type = if (outcome == "binary") "prob" else "numeric"), schema)
    values <- if (outcome == "binary") decoded$probability[, 1L] else decoded$prediction
    testthat::expect_identical(is.na(unname(values)), c(FALSE, TRUE))
    testthat::expect_true(is.na(venn_abers_decode(venn_abers_details(fit, new), schema)$details$lower[2L]))
  }
})

# A factor level that no training row had (#208): the glm is rank-deficient and
# marks such predictions in an attribute "non-estim", which is no reason to stop.

rare_level_data <- function() withr::with_seed(208, {
  d <- data.frame(x = stats::rnorm(200), g = factor(sample(c("a", "b"), 200, TRUE), levels = c("a", "b", "rare")))
  d$truth <- factor(ifelse(stats::runif(200) < stats::plogis(d$x), "yes", "no"), levels = c("yes", "no"))
  d$number <- d$x + as.integer(d$g == "b")
  d$g[190] <- "rare"
  d
})
rare_level_new <- data.frame(x = c(-1, .3, .3), g = factor(c("a", "rare", "a"), levels = c("a", "b", "rare")))
rare_level_base <- function() {
  workflows::workflow() |> workflows::add_formula(truth ~ x + g) |> workflows::add_model(parsnip::logistic_reg())
}
# The event probabilities of a plain workflow, without the attribute.
rare_level_scores <- function(model, rows) as.vector(suppressWarnings(predict(model, rows, type = "prob"))$.pred_yes)

testthat::test_that("an Inductive glm calibrates a factor level that no training row had", {
  skip_if_no_integration()
  d <- rare_level_data()
  split <- rsample::make_splits(list(analysis = 1:140, assessment = 141:200), d)
  testthat::expect_warning(fit <- generics::fit(calibrated_workflow(rare_level_base(), "truth",
    predictors = c("x", "g"), splits = split), d), "rank-deficient")
  model <- generics::fit(rare_level_base(), d[1:140, ])
  manual <- venn_abers(d$truth[141:200] == "yes", rare_level_scores(model, d[141:200, ]))
  expected <- predict(manual, rare_level_scores(model, rare_level_new))$probability
  testthat::expect_warning(found <- predict(fit, rare_level_new, type = "prob"), "rank-deficient")
  testthat::expect_identical(found$.pred_yes, expected)
})

# The same model without the constant dummy column, hence with full rank.
full_rank_base <- function() {
  recipe <- recipes::recipe(truth ~ x + g, rare_level_data()) |> recipes::step_dummy(g) |>
    recipes::step_zv(recipes::all_predictors())
  workflows::workflow() |> workflows::add_recipe(recipe) |> workflows::add_model(parsnip::logistic_reg())
}

testthat::test_that("every path calibrates a rank-deficient glm like the full-rank one", {
  skip_if_no_integration("tailor", "probably")
  d <- rare_level_data()
  split <- rsample::make_splits(list(analysis = 1:140, assessment = 141:200), d)
  trained <- function(...) function(base) {
    generics::fit(calibrated_workflow(base, "truth", predictors = c("x", "g"), seed = 1, ...), d)
  }
  holdout <- function(method, ...) trained(splits = split,
    postprocessing = list(method = method, strategy = "holdout", prop = .3, ...))
  paths <- list(
    cross = trained(method = "cross", v = 3), full = trained(splits = split, prediction_model = "full"),
    sigmoid = holdout("sigmoid", sigmoid_input = "probability"),
    sigmoid_link = holdout("sigmoid", sigmoid_input = "glm_link"), tailor_logistic = holdout("tailor_logistic"),
    frozen = function(base) calibrate_workflow(generics::fit(base, d[1:140, ]), d[141:200, ], "truth"),
    tailor_step = function(base) {
      step <- adjust_venn_abers_probability(tailor::tailor())
      generics::fit(workflows::add_tailor(base, step), d[1:140, ], data_calibration = d[141:200, ])
    })
  for (path in names(paths)) {
    messages <- character()
    found <- withCallingHandlers(lapply(list(rare_level_base(), full_rank_base()), function(base) {
      predict(paths[[path]](base), rare_level_new, type = "prob")
    }), warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    testthat::expect_false(anyNA(found[[1L]]), info = path)
    testthat::expect_equal(found[[1L]], found[[2L]], tolerance = 1e-10, info = path)
    testthat::expect_null(attributes(found[[1L]]$.pred_yes), info = path)
    # The user still learns of the rank deficiency.
    testthat::expect_true(any(grepl("rank-deficient", messages, fixed = TRUE)), info = path)
  }
})

testthat::test_that("base values that are no plain numbers still stop", {
  p <- data.frame(.pred_yes = c(.2, .4), .pred_no = c(.8, .6))
  check <- function(p) vennabers:::.validate_base_probabilities(p, 2L, c("yes", "no"), "Fold1")
  marked <- p
  attr(marked$.pred_yes, "non-estim") <- c("1" = 1L)
  testthat::expect_identical(check(marked), p)
  columns <- list(factor = factor(c(.2, .4)), text = structure(c("0.2", "0.4"), note = "x"), list = list(.2, .4),
                  matrix = matrix(c(.2, .4)), classed = structure(c(.2, .4), class = "score"))
  for (kind in names(columns)) {
    bad <- p
    bad$.pred_yes <- columns[[kind]]
    testthat::expect_error(check(bad), "^Fold1 base workflow must return finite probabilities", info = kind)
    testthat::expect_error(vennabers:::.validate_base_numeric(columns[[kind]], "Fold1 prediction"),
      "must be a numeric vector of finite values", info = kind)
  }
})
