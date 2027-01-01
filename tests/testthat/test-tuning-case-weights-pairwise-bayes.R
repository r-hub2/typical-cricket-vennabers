# An engine that records its rows and weights shows that every fit of a pairwise
# Bayes search with case weights gets exactly the weights of its rows.

testthat::test_that("every fit of a pairwise Bayes search gets exactly the weights of its rows", {
  skip_if_no_integration("tune")
  audit <- weight_audit("classification")
  three <- audit_data(three_classes(240))
  # The nested joint searches of the larger combinations run for one pair.
  two <- audit_data(factor(rep(c("a", "b", "b"), length.out = 160)))
  for (strategy in c("two_stage", "joint")) for (split in c("inductive", "cross")) for (path in c("matched", "full")) {
    small <- split == "inductive" && path == "matched"
    expect_audited_pairs(audit, if (strategy == "joint" && !small) two else three, pairwise_search("bayes", strategy), split,
      prediction_model = path, compare = small && strategy == "two_stage", info = paste(strategy, split, path))
  }
})

testthat::test_that("a pairwise calibration search by Bayes and the final fit cut the weights at the S/F split", {
  skip_if_no_integration("tune")
  for (strategy in c("fixed", "joint")) expect_audited_pair_calibration("bayes", strategy, compare = FALSE)
})

testthat::test_that("a pairwise Bayes search under postprocessing gets the weights of its B", {
  skip_if_no_integration("tune", "tailor", "probably")
  audit <- weight_audit("classification")
  sigmoid <- list(method = "sigmoid", sigmoid_input = "probability", strategy = "holdout", prop = .3)
  for (strategy in c("two_stage", "joint"))
    expect_audited_pairs(audit, audit_data(three_classes(450)), pairwise_search("bayes", strategy), postprocessing = sigmoid,
      compare = FALSE, info = strategy)
})
