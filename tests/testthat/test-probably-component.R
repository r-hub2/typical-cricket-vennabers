# cal_estimate_venn_abers() is a calibration for probably (ADR 0003). The
# expected values come from the kernels and from the steps of a tailor on the
# same predictions; the data frame of predictions is the calibration set C.

# The same calibration as the step of a tailor.
by_tailor <- function(data, new, ...) {
  if (is.factor(data$truth)) {
    fitted <- generics::fit(adjust_venn_abers_probability(tailor::tailor(), ...), data, outcome = c(truth),
      estimate = c(.pred_class), probabilities = tidyselect::all_of(paste0(".pred_", levels(data$truth))))
  } else {
    fitted <- generics::fit(adjust_venn_abers_numeric(tailor::tailor(), ...), data, outcome = c(truth), estimate = c(.pred))
  }
  predict(fitted, new)
}

testthat::test_that("cal_apply() returns the values of venn_abers() and of the tailor step for every option", {
  skip_if_no_integration("tailor", "probably")
  # The first level is the event, also when it is not the first one in the alphabet.
  for (classes in list(c("yes", "no"), c("c", "a", "b"))) {
    binary <- length(classes) == 2L
    data <- component_predictions(classes)
    C <- data[1:60, ]
    new <- data[61:90, ]
    methods <- if (binary) list(list()) else list(list(), list(method = "ovo"), list(method = "ovr"))
    seen <- list()
    for (given in methods) for (loss in c("log", "brier")) for (precision in list(NULL, 1)) for (bounds in unique(c(FALSE, binary))) {
      options <- c(given, list(loss = loss, precision = precision, bounds = bounds))
      info <- paste(toString(classes), deparse1(options))
      calibration <- do.call(cal_estimate_venn_abers, c(list(C, quote(truth)), options))
      found <- probably::cal_apply(new, calibration)
      kernel <- if (binary) venn_abers(C$truth == "yes", C$.pred_yes, precision = precision) else
        do.call(venn_abers, c(list(C$truth, class_matrix(C, classes), precision = precision), given))
      values <- predict(kernel, if (binary) new$.pred_yes else class_matrix(new, classes), loss = loss)
      expected <- if (binary) cbind(yes = values$probability, no = 1 - values$probability) else values
      testthat::expect_identical(class_matrix(found, classes), expected, info = info)
      if (bounds) testthat::expect_identical(as.list(found[c(".pred_va_lower", ".pred_va_upper")]),
        list(.pred_va_lower = values$lower, .pred_va_upper = values$upper), info = info)
      # Without `pred_class` probably leaves the class prediction as it was.
      testthat::expect_identical(names(found), c(names(new), if (bounds) c(".pred_va_lower", ".pred_va_upper")), info = info)
      testthat::expect_identical(found[c("truth", ".pred_class")], new[c("truth", ".pred_class")], info = info)

      # With it, the result is that of the step; probably moves the class to the end.
      decided <- probably::cal_apply(new, calibration, pred_class = .pred_class)
      step <- do.call(by_tailor, c(list(C, new), options))
      testthat::expect_setequal(names(decided), names(step))
      testthat::expect_identical(decided[names(step)], step, info = info)
      seen[[length(seen) + 1L]] <- expected
    }
    # An option that did not arrive would repeat an earlier result.
    testthat::expect_identical(length(unique(seen)), if (binary) 4L else 8L)
  }
})

testthat::test_that("cal_apply() returns the values of venn_abers_regression() and of the tailor step", {
  skip_if_no_integration("tailor", "probably")
  data <- numeric_predictions()
  C <- data[1:60, ]
  new <- data[61:90, ]
  seen <- list()
  for (options in list(list(), list(m = 7), list(epsilon = .4))) {
    info <- deparse1(options)
    found <- probably::cal_apply(new, do.call(cal_estimate_venn_abers, c(list(C, quote(truth)), options)))
    expected <- predict(do.call(venn_abers_regression, c(list(C$truth, C$.pred), options)), new$.pred)
    testthat::expect_identical(found, tibble::tibble(truth = new$truth, .pred = expected$prediction,
      .pred_va_lower = expected$lower, .pred_va_upper = expected$upper), info = info)
    testthat::expect_identical(found, do.call(by_tailor, c(list(C, new), options)), info = info)
    seen[[info]] <- found
  }
  testthat::expect_identical(length(unique(seen)), 3L)
})

testthat::test_that("`truth` and `estimate` are selected as in the other calibrations of probably", {
  skip_if_no_integration("probably")
  data <- component_predictions(c("yes", "no"))
  expected <- probably::cal_apply(data, cal_estimate_venn_abers(data, truth))
  outcome <- "truth"
  columns <- c(".pred_yes", ".pred_no")
  same <- list(
    helper = cal_estimate_venn_abers(data, truth, tidyselect::starts_with(".pred_")),
    bare = cal_estimate_venn_abers(data, truth, c(.pred_yes, .pred_no)),
    # Columns that carry the class in their name need no order.
    turned = cal_estimate_venn_abers(data, truth, c(.pred_no, .pred_yes)),
    strings = cal_estimate_venn_abers(data, "truth", c(".pred_yes", ".pred_no")),
    variables = cal_estimate_venn_abers(data, tidyselect::all_of(outcome), tidyselect::all_of(columns)),
    position = cal_estimate_venn_abers(data, 1, 3:4),
    predicate = cal_estimate_venn_abers(data, tidyselect::where(is.factor) & !.pred_class, tidyselect::where(is.numeric)),
    # As in probably, columns that are not numeric do not count.
    everything = cal_estimate_venn_abers(data, truth, tidyselect::everything()))
  for (case in names(same)) testthat::expect_identical(probably::cal_apply(data, same[[case]]), expected, info = case)

  # The columns may carry other names, in the order of the levels as in probably.
  other <- stats::setNames(data, c("obs", "hard", "p1", "p2"))
  for (calibration in list(cal_estimate_venn_abers(other, obs, c(p1, p2)), cal_estimate_venn_abers(other, obs, tidyselect::matches("^p")))) {
    testthat::expect_identical(probably::cal_apply(other, calibration), stats::setNames(expected, names(other)))
  }
  bare <- stats::setNames(data, c("truth", "class", "yes", "no"))
  testthat::expect_identical(probably::cal_apply(bare, cal_estimate_venn_abers(bare, truth, c(no, yes))),
    stats::setNames(expected, names(bare)))
  # A function can pass its own arguments on.
  wrapper <- function(d, y, p) cal_estimate_venn_abers(d, {{ y }}, {{ p }})
  testthat::expect_identical(probably::cal_apply(data, wrapper(data, truth, c(.pred_yes, .pred_no))), expected)

  # The default ignores other numeric columns, also those of an earlier calibration.
  bounded <- probably::cal_apply(data, cal_estimate_venn_abers(data, truth, bounds = TRUE))
  testthat::expect_no_error(cal_estimate_venn_abers(bounded, truth))
  numeric <- numeric_predictions()
  twice <- probably::cal_apply(numeric, cal_estimate_venn_abers(numeric, truth))
  testthat::expect_no_error(cal_estimate_venn_abers(twice, truth))
  named <- stats::setNames(numeric, c("y", "guess"))
  testthat::expect_identical(unname(as.list(probably::cal_apply(named, cal_estimate_venn_abers(named, y, guess)))),
    unname(as.list(twice)))
})

testthat::test_that("a selection that does not fit the outcome stops with the reason", {
  skip_if_no_integration("probably")
  data <- component_predictions(c("a", "b", "c"))
  numeric <- cbind(numeric_predictions(), second = 1)
  expect_error_text(cal_estimate_venn_abers(data), "`truth` must select exactly one column; it selects none.")
  expect_error_text(cal_estimate_venn_abers(data, c(truth, .pred_class)), "`truth` must select exactly one column; it selects")
  testthat::expect_error(cal_estimate_venn_abers(data, absent), "absent")
  testthat::expect_error(cal_estimate_venn_abers(data, truth, c(p = .pred_a, .pred_b, .pred_c)), "rename")
  expect_error_text(cal_estimate_venn_abers(data, truth, c(.pred_a, .pred_b)), "one probability column per class")
  expect_error_text(cal_estimate_venn_abers(data[c("truth", ".pred_a")], truth), "one probability column per class")
  expect_error_text(cal_estimate_venn_abers(data, truth, .pred_class), "one probability column per class")
  # By position, column a would become the probability of class b.
  mixed <- stats::setNames(data, sub("^[.]pred_c$", "last", names(data)))
  expect_error_text(cal_estimate_venn_abers(mixed, truth, c(last, .pred_a, .pred_b)), "one probability column per class")
  testthat::expect_no_error(cal_estimate_venn_abers(mixed, truth, c(.pred_a, .pred_b, last)))
  expect_error_text(cal_estimate_venn_abers(numeric, truth, c(.pred, second)), "`estimate` must select exactly one numeric column")
  expect_error_text(cal_estimate_venn_abers(numeric["truth"], truth), "`estimate` must select exactly one numeric column")
  text <- transform(as.data.frame(data), truth = as.character(truth))
  expect_error_text(cal_estimate_venn_abers(text, truth), "`truth` must select a factor or a numeric column")
})

testthat::test_that("options that do not fit the outcome stop instead of being ignored", {
  skip_if_no_integration("probably")
  binary <- component_predictions(c("yes", "no"))
  multiclass <- component_predictions(c("a", "b", "c"))
  numeric <- numeric_predictions()
  expect_error_text(cal_estimate_venn_abers(binary, truth, method = "ovo"), "`method` requires an outcome with at least three classes")
  expect_error_text(cal_estimate_venn_abers(multiclass, truth, bounds = TRUE), "`bounds = TRUE` requires a binary outcome")
  # The level would share its probability column with a bound.
  taken <- component_predictions(c("va_lower", "other"))
  expect_error_text(cal_estimate_venn_abers(taken, truth, bounds = TRUE), "`.pred_va_lower`")
  testthat::expect_no_error(cal_estimate_venn_abers(taken, truth))
  bound <- stats::setNames(numeric, c("truth", ".pred_va_upper"))
  expect_error_text(cal_estimate_venn_abers(bound, truth, .pred_va_upper), "`.pred_va_upper`")

  # Also a value that is the default.
  classes_only <- list(method = "ovo", loss = "log", precision = NULL, bounds = FALSE)
  for (option in names(classes_only)) {
    expect_error_text(do.call(cal_estimate_venn_abers, c(list(numeric, quote(truth)), classes_only[option])),
      paste0("`", option, "` applies to class probabilities, but the outcome ", sQuote("truth"), " is numeric."), info = option)
  }
  for (option in c("m", "epsilon")) {
    expect_error_text(do.call(cal_estimate_venn_abers, c(list(binary, quote(truth)), stats::setNames(list(1), option))),
      paste0("`", option, "` applies to numeric predictions, but the outcome ", sQuote("truth"), " is a factor."), info = option)
  }
  expect_error_text(cal_estimate_venn_abers(multiclass, truth, method = "ova"), "`method` must be one of: ovo, ovr.")
  expect_error_text(cal_estimate_venn_abers(binary, truth, loss = "logloss"), "`loss` must be one of: log, brier.")
  expect_error_text(cal_estimate_venn_abers(binary, truth, precision = .5), "`precision` must be NULL or one finite numeric whole number.")
  expect_error_text(cal_estimate_venn_abers(binary, truth, bounds = NA), "`bounds` must be TRUE or FALSE.")
  expect_error_text(cal_estimate_venn_abers(numeric, truth, m = 0), "`m` must be one positive whole number.")
  expect_error_text(cal_estimate_venn_abers(numeric, truth, m = NULL), "`m` must be one positive whole number.")
  expect_error_text(cal_estimate_venn_abers(numeric, truth, epsilon = 1), "`epsilon` must be one number strictly between 0 and 1.")
  expect_error_text(cal_estimate_venn_abers(numeric, truth, m = 1, epsilon = .1), "Supply only one of `m` and `epsilon`.")
  expect_error_text(cal_estimate_venn_abers(numeric[1:2, ], truth), "at least three calibration observations")
})

testthat::test_that("groups, tune results and several configurations are refused with the way to do it", {
  skip_if_no_integration("probably", "tune", "yardstick")
  data <- component_predictions(c("yes", "no"))
  data$group <- rep(c("u", "v"), 45L)
  # `group` is no object here: the argument must not be evaluated.
  expect_error_text(cal_estimate_venn_abers(data, truth, .by = group), "`.by` is not supported")
  expect_error_text(cal_estimate_venn_abers(data, truth, .by = "group"), "`.by` is not supported")
  # Built by hand: dplyr is no dependency of vennabers.
  grouped <- structure(data, class = c("grouped_df", class(data)))
  expect_error_text(cal_estimate_venn_abers(grouped, truth), "dplyr::ungroup()")
  expect_error_text(cal_estimate_venn_abers(data, truth, parameters = data.frame(penalty = 1)), "`parameters` is not supported")
  # yardstick takes the probability columns one by one; here they are one argument.
  expect_error_text(cal_estimate_venn_abers(data, truth, .pred_yes, .pred_no), "Select several columns with `estimate = c()`")
  expect_error_text(cal_estimate_venn_abers(data, truth, event_level = "second"), "unsupported argument: event_level")

  data$.config <- rep(c("pre0_mod1_post0", "pre0_mod2_post0"), each = 45L)
  expect_error_text(cal_estimate_venn_abers(data, truth), "2 configurations (`.config`)")
  one <- data[data$.config == "pre0_mod1_post0", ]
  testthat::expect_identical(probably::cal_apply(one, cal_estimate_venn_abers(one, truth))$.pred_yes,
    predict(venn_abers(one$truth == "yes", one$.pred_yes), one$.pred_yes)$probability)

  for (wrong in list(NULL, as.matrix(1:3), list(truth = 1))) {
    expect_error_text(cal_estimate_venn_abers(wrong, truth), "`.data` must be a data frame of predictions")
  }
  frame <- withr::with_seed(188, data.frame(u = rnorm(120), v = rnorm(120)))
  frame$truth <- factor(ifelse(frame$u + sin(1:120) > 0, "yes", "no"), levels = c("yes", "no"))
  resamples <- withr::with_seed(1, rsample::vfold_cv(frame, v = 2))
  model <- workflows::workflow() |> workflows::add_formula(truth ~ u) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  result <- withr::with_seed(2, tune::fit_resamples(model, resamples, control = tune::control_resamples(save_pred = TRUE)))
  expect_error_text(cal_estimate_venn_abers(result, truth), "tune::collect_predictions()")
  # The way the message names works.
  collected <- tune::collect_predictions(result)
  testthat::expect_identical(probably::cal_apply(collected, cal_estimate_venn_abers(collected, truth))$.pred_yes,
    predict(venn_abers(collected$truth == "yes", collected$.pred_yes), collected$.pred_yes)$probability)
})

testthat::test_that("rows without a prediction, single rows and no rows keep columns, types and all other rows", {
  skip_if_no_integration("probably")
  for (classes in list(c("yes", "no"), c("a", "b", "c"), NULL)) {
    data <- if (is.null(classes)) numeric_predictions() else component_predictions(classes)
    columns <- if (is.null(classes)) ".pred" else paste0(".pred_", classes)
    options <- if (length(classes) == 2L) list(bounds = TRUE)
    estimate <- function(d) do.call(cal_estimate_venn_abers, c(list(d, quote(truth)), options))
    C <- data[1:60, ]
    new <- data[61:90, ]
    info <- toString(classes)
    calibration <- estimate(C)
    apply <- function(d) if (is.null(classes)) probably::cal_apply(d, calibration) else
      probably::cal_apply(d, calibration, pred_class = .pred_class)
    all_rows <- apply(new)
    testthat::expect_identical(apply(new[7L, ]), all_rows[7L, ], info = info)
    testthat::expect_identical(apply(new[0L, ]), all_rows[0L, ], info = info)
    incomplete <- new
    incomplete[c(2L, 5L), columns] <- NA_real_
    found <- apply(incomplete)
    testthat::expect_identical(found[-c(2L, 5L), ], all_rows[-c(2L, 5L), ], info = info)
    testthat::expect_true(all(is.na(found[c(2L, 5L), setdiff(names(found), "truth")])), info = info)
    # In C, a row without a prediction is dropped, with the warning calibrate_workflow() gives.
    gap <- C
    gap[c(3L, 9L), columns] <- NA_real_
    testthat::expect_warning(dropped <- estimate(gap),
      "Dropped 2 of 60 calibration rows with a missing base prediction (rows 3, 9)", fixed = TRUE, info = info)
    testthat::expect_identical(dropped, estimate(C[-c(3L, 9L), ]), info = info)
    # A base data frame stays one and keeps its row names.
    frame <- as.data.frame(new)
    row.names(frame) <- paste0("row", seq_len(nrow(frame)))
    plain <- apply(frame)
    testthat::expect_identical(class(plain), "data.frame", info = info)
    testthat::expect_identical(row.names(plain), row.names(frame), info = info)
    testthat::expect_identical(unname(as.list(plain)), unname(as.list(all_rows)), info = info)
    expect_error_text(apply(new[setdiff(names(new), columns[1L])]), paste0("needs the column ", sQuote(columns[1L])), info = info)
  }
})

testthat::test_that("a calibration set the kernel cannot use stops with the reason", {
  skip_if_no_integration("probably")
  data <- component_predictions(c("a", "b", "c"))
  expect_error_text(cal_estimate_venn_abers(data[data$truth != "b", ], truth),
    paste0("Every class in `truth` must be observed in the calibration set; missing: ", sQuote("b")))
  unknown <- data
  unknown$truth[4L] <- NA
  expect_error_text(cal_estimate_venn_abers(unknown, truth), "must be nonmissing; it has 1 missing value (row 4)")
  invalid <- data
  invalid$.pred_a[5L] <- 1.5
  expect_error_text(cal_estimate_venn_abers(invalid, truth), "row 5 outside [0, 1], nonfinite or not summing to 1.")
  expect_error_text(probably::cal_apply(invalid, cal_estimate_venn_abers(data, truth)), "row 5 outside [0, 1]")
  numeric <- numeric_predictions()
  numeric$.pred[6L] <- Inf
  expect_error_text(cal_estimate_venn_abers(numeric, truth), "row 6 infinite")
})

testthat::test_that("the calibration has the elements and classes of probably's own", {
  skip_if_no_integration("probably")
  cases <- list(cal_binary = component_predictions(c("yes", "no")), cal_multi = component_predictions(c("a", "b", "c")),
    cal_regression = numeric_predictions())
  for (class in names(cases)) {
    data <- cases[[class]]
    ours <- cal_estimate_venn_abers(data, truth)
    theirs <- probably::cal_estimate_none(data, truth)
    testthat::expect_identical(class(ours), c("cal_estimate_venn_abers", class, "cal_object"))
    testthat::expect_identical(class(ours)[-1L], class(theirs)[-1L])
    testthat::expect_true(all(names(theirs) %in% names(ours)))
    same <- c("type", "truth", "levels", "rows", "source_class")
    testthat::expect_identical(unclass(ours)[same], unclass(theirs)[same], info = class)
    testthat::expect_identical(generics::required_pkgs(ours), c("probably", "vennabers"))
  }
})

testthat::test_that("print() names the calibration, its columns and that it is unweighted", {
  skip_if_no_integration("probably")
  # cli writes messages.
  text <- function(x) gsub("\\s+", " ", paste(c(testthat::capture_messages(value <- withVisible(print(x)))), collapse = " "))
  multiclass <- component_predictions(c("a", "b", "c"))
  cases <- list(
    list(text(cal_estimate_venn_abers(component_predictions(c("yes", "no")), truth)),
         c("Probability Calibration", "Method: Venn-Abers (Inductive, unweighted)", "Data points: 90", "`.pred_yes` ==> yes")),
    list(text(cal_estimate_venn_abers(multiclass, truth)),
         c("Method: Venn-Abers, one-vs-one (Inductive, unweighted)", "Type: Multiclass", "`.pred_c` ==> c")),
    list(text(cal_estimate_venn_abers(multiclass, truth, method = "ovr")), "Method: Venn-Abers, one-vs-rest (Inductive, unweighted)"),
    list(text(cal_estimate_venn_abers(numeric_predictions(), truth)),
         c("Regression Calibration", "Method: Venn-Abers (Inductive, unweighted)", "Estimate variable: `.pred`")))
  for (case in cases) for (part in case[[2L]]) testthat::expect_match(case[[1L]], part, fixed = TRUE)
})

testthat::test_that("the plots of probably draw the calibrated predictions", {
  skip_if_no_integration("probably", "mgcv")
  grDevices::pdf(NULL)
  withr::defer(grDevices::dev.off())
  draw <- function(plot) {
    testthat::expect_s3_class(plot, "ggplot")
    testthat::expect_no_error(suppressWarnings(suppressMessages(print(plot))))
  }
  for (classes in list(c("yes", "no"), c("a", "b", "c"))) {
    data <- component_predictions(classes)
    calibrated <- probably::cal_apply(data, cal_estimate_venn_abers(data, truth), pred_class = .pred_class)
    for (plot in list(probably::cal_plot_breaks, probably::cal_plot_windowed, probably::cal_plot_logistic)) {
      draw(suppressWarnings(plot(calibrated, truth)))
    }
  }
  data <- numeric_predictions()
  draw(probably::cal_plot_regression(probably::cal_apply(data, cal_estimate_venn_abers(data, truth)), truth, .pred))
})

testthat::test_that("the example of the tailor steps and of this calibration runs without a warning", {
  skip_if_no_integration("tailor", "probably", "tune", "yardstick")
  # The script stops by itself if a value differs from the manual functions.
  testthat::expect_no_warning(output <- utils::capture.output(shipped_example("tailor-venn-abers.R")))
  testthat::expect_match(output, "mn_log_loss", fixed = TRUE, all = FALSE)
})
