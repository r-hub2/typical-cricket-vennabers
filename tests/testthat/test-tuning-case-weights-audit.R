# An engine that records its rows and weights shows that every fit of a search
# with case weights gets exactly the weights of its rows, and never the column.

testthat::test_that("every fit of a model search gets exactly the weights of its rows", {
  skip_if_no_integration("tune")
  tasks <- audit_tasks(240)
  for (task in c("binary", "ovo", "ovr", "regression")) {
    data <- audit_data(tasks[[task]]$truth)
    audit <- weight_audit(if (task == "regression") "regression" else "classification")
    for (method in c("grid", "bayes")) for (strategy in c("two_stage", "joint")) for (path in c("matched", "full")) {
      # The cross fit with a full model has every kind of source fit.
      paths <- if (path == "matched") list(method = "inductive") else list(method = "cross", v = 2, prediction_model = "full")
      do.call(expect_audited, c(list(audit, data, list(strategy = strategy, model = size_search(method))), paths, tasks[[task]][-1L],
        info = paste(task, method, strategy, path), compare = path == "matched"))
    }
  }
})
