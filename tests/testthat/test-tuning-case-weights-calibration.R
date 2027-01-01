# Case weights in the calibration search with its S/F split, alone and together
# with a model search.

testthat::test_that("a calibration search and the final fit cut the weights at the S/F split", {
  skip_if_no_integration("tune")
  tasks <- audit_tasks(240)
  for (task in c("binary", "ovr", "regression")) for (method in c("grid", "bayes")) for (strategy in c("fixed", "two_stage", "joint")) {
    label <- paste(task, method, strategy)
    data <- audit_data(tasks[[task]]$truth)
    audit <- weight_audit(if (task == "regression") "regression" else "classification")
    option <- if (task == "regression") "epsilon" else "loss"
    tuning <- list(strategy = if (strategy == "fixed") "joint" else strategy, calibration = option_search(method, option), selection_prop = .6)
    if (strategy != "fixed") tuning$model <- size_search(method)
    found <- do.call(expect_audited, c(list(audit, data, tuning), stats::setNames(list(quote(tune::tune("option"))), option),
      tasks[[task]][-1L], if (strategy == "fixed") list(size = 2L), calibration_prop = .4, info = label, compare = strategy == "fixed"), quote = TRUE)
    # The search learns on S, the final fit on F, and print() counts the zero weights of F.
    state <- state_of(found$weighted$fitted)
    roles <- venn_abers_tuning(found$weighted$fitted)$calibration$roles
    last <- found$weighted$fits[[length(found$weighted$fits)]]
    testthat::expect_identical(last$id, data$id[roles$analysis][state$folds$Inductive1$analysis], info = label)
    testthat::expect_true(all(found$weighted$fits[[1L]]$id %in% data$id[roles$assessment]), info = label)
    testthat::expect_identical(state$case_weights$zero_calibration_rows,
      sum(as.double(data$w)[roles$analysis][state$folds$Inductive1$assessment] == 0), info = label)
  }
})
