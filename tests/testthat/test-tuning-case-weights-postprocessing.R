# Case weights in the model searches under postprocessing.

testthat::test_that("a search under postprocessing gets the weights of its B", {
  skip_if_no_integration("tune", "tailor", "probably")
  tasks <- audit_tasks(300)
  sigmoid <- list(method = "sigmoid", sigmoid_input = "probability", strategy = "holdout", prop = .3)
  cases <- list(
    list("binary", sigmoid), list("binary", list(method = "tailor_logistic", strategy = "ensemble", v = 2)),
    list("ovo", list(method = "tailor_multinomial", strategy = "holdout", prop = .3)),
    list("regression", list(method = "tailor_linear", strategy = "holdout", prop = .3)),
    list("regression", list(method = "isotonic_numeric", strategy = "ensemble", v = 2)))
  for (case in cases) for (method in c("grid", "bayes")) for (strategy in c("two_stage", "joint")) {
    task <- case[[1L]]
    data <- audit_data(tasks[[task]]$truth)
    audit <- weight_audit(if (task == "regression") "regression" else "classification")
    do.call(expect_audited, c(list(audit, data, list(strategy = strategy, model = size_search(method)), postprocessing = case[[2L]]),
      tasks[[task]][-1L], info = paste(task, case[[2L]]$method, method, strategy), compare = method == "grid"))
  }
})
