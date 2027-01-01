# A details request scores each source once, an ordinary prediction builds no
# detail table, and neither changes a value.

# The task predictions of 1.1.0, kept as the identical() oracle (ADR 0002):
# they score every source again for the details and always request the details
# of a shared multiclass calibrator.
previous_fold_details <- function(calibrator, points, ...) {
  calibrators <- if (is.null(calibrator$folds)) stats::setNames(list(calibrator), names(points)) else
    calibrator$calibrators
  do.call(rbind, lapply(names(calibrators), function(id) {
    n <- length(points[[id]])
    data.frame(row = seq_len(n), fold = rep(id, n), stats::predict(calibrators[[id]], points[[id]], ...))
  }))
}

previous_newdata <- function(calibrator, points, stack) {
  if (is.null(calibrator$folds)) points[[1L]] else stack(points)
}

previous_predict <- list(
  binary = function(calibrator, points, details, classes, event, loss) {
    probability <- stats::predict(calibrator, previous_newdata(calibrator, points, function(p) do.call(cbind, p)),
                                  loss = loss)$probability
    probabilities <- lapply(classes, function(cl) if (cl == event) probability else 1 - probability)
    names(probabilities) <- paste0(".pred_", classes)
    result <- list(prediction = tibble::as_tibble(probabilities, .name_repair = "minimal"))
    if (!details) return(result)
    folds <- previous_fold_details(calibrator, points, loss = loss)
    folds$event_class <- rep(event, nrow(folds))
    result$details <- folds[c("row", "fold", "event_class", "lower", "upper", "probability")]
    result
  },
  multiclass = function(calibrator, points, details, classes, event, loss) {
    result <- stats::predict(calibrator, previous_newdata(calibrator, points, identity), loss = loss, type = "details")
    prediction <- result$prediction
    colnames(prediction) <- paste0(".pred_", classes)
    prediction <- tibble::as_tibble(prediction, .name_repair = "minimal")
    if (!details) return(list(prediction = prediction))
    method <- if (identical(calibrator$method, "ovr")) "ovr" else "ovo"
    details <- if (method == "ovo") result$pairs else result$classes
    names(details)[names(details) == "non_event"] <- "class_1"
    names(details)[names(details) == "event"] <- if (method == "ovo") "class_2" else "class"
    if (is.null(details$fold)) details$fold <- rep(names(points), nrow(details))
    details$method <- rep(method, nrow(details))
    details$event_class <- if (method == "ovo") details$class_2 else details$class
    identity <- if (method == "ovo") c("class_1", "class_2") else "class"
    list(prediction = prediction,
         details = details[c("row", "fold", "method", "event_class", identity, "lower", "upper", "probability")])
  },
  regression = function(calibrator, points, details, classes, event, loss) {
    calibrated <- stats::predict(calibrator, previous_newdata(calibrator, points, function(p) do.call(cbind, p)))
    result <- list(prediction = tibble::tibble(.pred = as.double(calibrated$prediction)))
    if (!details) return(result)
    result$details <- previous_fold_details(calibrator, points)
    if (!is.null(calibrator$folds)) {
      result$aggregate <- tibble::tibble(row = seq_len(nrow(calibrated)), lower = calibrated$lower,
                                         upper = calibrated$upper)
    }
    result
  })

with_previous_tasks <- function(expr) {
  replace <- function(task, predict) {
    task$predict <- predict
    function() task
  }
  testthat::with_mocked_bindings(expr,
    .binary_task = replace(vennabers:::.binary_task(), previous_predict$binary),
    .multiclass_task = replace(vennabers:::.multiclass_task(), previous_predict$multiclass),
    .regression_task = replace(vennabers:::.regression_task(), previous_predict$regression),
    .package = "vennabers")
}

# Value of `expr` with the number of scoring calls on single binary or
# regression calibrators and of predictions that return a detail table.
count_scoring <- function(expr) {
  scores <- tables <- 0L
  counted <- function(method) {
    force(method)
    function(object, ...) {
      single <- is.null(object$classes) && is.null(object$folds)
      scores <<- scores + single
      value <- method(object, ...)
      tables <<- tables + (is.list(value) && !is.data.frame(value))
      value
    }
  }
  methods <- c("predict.venn_abers", "predict.cross_venn_abers",
               "predict.venn_abers_regression", "predict.cross_venn_abers_regression")
  testthat::local_mocked_bindings(
    !!!stats::setNames(lapply(methods, function(name) counted(get(name, asNamespace("vennabers")))), methods),
    .package = "vennabers")
  value <- force(expr)
  list(value = value, scores = scores, tables = tables)
}

# Caller-named folds whose order is not alphabetical.
fold_ids <- c("zeta", "alpha", "mid")
named_splits <- function(d) {
  held <- split(seq_len(nrow(d)), rep_len(1:3, nrow(d)))
  rsample::manual_rset(lapply(held, function(h) {
    rsample::make_splits(list(analysis = setdiff(seq_len(nrow(d)), h), assessment = h), d)
  }), fold_ids)
}

# Bitwise comparison: also tells 0 from -0.
expect_bitwise <- function(actual, expected, info) {
  testthat::expect_true(identical(actual, expected, num.eq = FALSE, single.NA = FALSE), info = info)
}

# One fit per workflow path; `count` is the number of scoring calls one request needs.
scoring_fits <- function(model) {
  # The truth block length keeps every class in every fold of each pair.
  data <- data.frame(row_id = 1:72, x = sin(1:72) + rep(c(0, .4, .8), each = 3, length.out = 72),
    truth = factor(rep(c("c", "a", "b"), each = 3, length.out = 72), levels = c("c", "a", "b")))
  binary <- data
  binary$truth <- factor(ifelse(data$truth == "a", "yes", "no"), levels = c("yes", "no"))
  numeric <- data.frame(row_id = data$row_id, x = data$x, truth = 2 * data$x + cos(3 * data$row_id))
  reference <- pairwise_reference(model)
  linear <- workflows::workflow() |> workflows::add_formula(truth ~ x) |>
    workflows::add_model(parsnip::linear_reg(engine = "lm"))
  fit_case <- function(kind, data, base, count, method, ...) {
    splits <- if (method == "cross") list(splits = named_splits) else list(seed = 7)
    spec <- do.call(calibrated_workflow, c(list(base, "truth", method = method, ...), splits))
    list(fit = generics::fit(spec, data), new = data[7:1, setdiff(names(data), "truth")], kind = kind,
         cross = method == "cross", types = if (kind == "regression") "numeric" else c("prob", "class"),
         count = count * if (method == "cross") 3L else 1L)
  }
  cases <- list()
  for (method in c("inductive", "cross")) {
    add <- function(kind, ...) {
      cases[[paste(kind, prediction_model, method)]] <<- fit_case(kind, ..., method = method,
        prediction_model = prediction_model)
    }
    for (prediction_model in c("matched", "full")) {
      add("binary", binary, reference$make_base(binary), 1L)
      add("regression", numeric, linear, 1L)
      add("pairwise", data, reference$make_base(data), 3L, classification = "ovo", model_training = "pairwise")
      for (shared in c("ovo", "ovr")) {
        add(paste("shared", shared), data, reference$make_base(data), 3L, classification = shared)
      }
    }
  }
  cases
}

testthat::test_that("details score each source once and predictions build no detail table", {
  skip_if_no_integration()
  cases <- scoring_fits("va_scoring_counts")
  testthat::expect_identical(vapply(cases, `[[`, 1L, "count")[c("binary matched cross", "regression matched cross",
    "pairwise matched cross", "pairwise full cross", "binary matched inductive", "regression matched inductive")],
    c("binary matched cross" = 3L, "regression matched cross" = 3L, "pairwise matched cross" = 9L,
      "pairwise full cross" = 9L, "binary matched inductive" = 1L, "regression matched inductive" = 1L))
  for (name in names(cases)) for (n in c(0L, 1L, 7L)) {
    case <- cases[[name]]
    info <- paste(name, n)
    new <- case$new[seq_len(n), , drop = FALSE]
    details <- count_scoring(venn_abers_details(case$fit, new))
    testthat::expect_identical(details$scores, case$count, info = info)
    # The counter sees the tables that ordinary predictions must not build.
    if (startsWith(case$kind, "shared")) testthat::expect_gt(details$tables, 0L)
    for (type in case$types) {
      ordinary <- count_scoring(predict(case$fit, new, type = type))
      testthat::expect_identical(nrow(ordinary$value), n, info = info)
      testthat::expect_identical(ordinary$scores, case$count, info = paste(info, type))
      testthat::expect_identical(ordinary$tables, 0L, info = paste(info, type))
    }
  }
})

testthat::test_that("predictions and details are identical to the previous implementation", {
  skip_if_no_integration()
  cases <- scoring_fits("va_scoring_values")
  columns <- c("row", "fold", "lower", "upper")
  identity <- list(binary = "event_class", regression = NULL,
    pairwise = c("pair_id", "method", "event_class", "class_1", "class_2", "model_training"),
    "shared ovo" = c("method", "event_class", "class_1", "class_2"), "shared ovr" = c("method", "event_class", "class"))
  for (name in names(cases)) for (n in c(0L, 1L, 7L)) {
    case <- cases[[name]]
    new <- case$new[seq_len(n), , drop = FALSE]
    regression <- case$kind == "regression"
    for (loss in if (regression) "none" else c("log", "brier")) {
      info <- paste(name, n, loss)
      arguments <- c(list(case$fit, new), if (!regression) list(loss = loss))
      actual <- do.call(venn_abers_details, arguments)
      predict_all <- function() lapply(case$types, function(type) {
        do.call(predict, c(arguments, type = type))
      })
      predicted <- predict_all()
      expect_bitwise(actual, with_previous_tasks(do.call(venn_abers_details, arguments)), info = info)
      expect_bitwise(predicted, with_previous_tasks(predict_all()), info = info)
      expect_bitwise(actual$prediction, predicted[[1L]], info = info)

      ids <- if (case$cross) fold_ids else "Inductive1"
      problems <- if (case$kind %in% c("binary", "regression")) 1L else 3L
      testthat::expect_identical(actual$details$row, rep(seq_len(n), length(ids) * problems), info = info)
      testthat::expect_identical(actual$details$fold, rep(rep(ids, each = n), problems), info = info)
      value <- if (regression) "prediction" else "probability"
      testthat::expect_true(all(c(columns, value, identity[[case$kind]]) %in% names(actual$details)), info = info)
      testthat::expect_identical(!is.null(actual$aggregate), regression && case$cross, info = info)
    }
  }
})
