# An engine that records its rows and weights shows that every fit of a pairwise
# Grid search with case weights gets exactly the weights of its rows. All else,
# also the number of reused pair fits, is as without weights.

testthat::test_that("every fit of a pairwise Grid search gets exactly the weights of its rows", {
  skip_if_no_integration("tune")
  audit <- weight_audit("classification")
  three <- audit_data(three_classes(240))
  two <- audit_data(factor(rep(c("a", "b", "b"), length.out = 160)))
  for (strategy in c("two_stage", "joint")) for (split in c("inductive", "cross")) for (path in c("matched", "full")) {
    ends <- paste(split, path) %in% c("inductive matched", "cross full")
    # A full model squares the number of combinations, so one of the two uses one pair.
    data <- if (strategy == "joint" && split == "inductive" && path == "full") two else three
    found <- expect_audited_pairs(audit, data, pairwise_search("grid", strategy), split, prediction_model = path,
      compare = strategy == "joint" && ends, info = paste(strategy, split, path))
    # The combinations share the fits of two settings per pair and source.
    if (strategy == "joint") testthat::expect_gt(venn_abers_tuning(found$weighted$fitted)$joint$budget$reused_base_fits, 0L)
  }
})

testthat::test_that("a pairwise calibration Grid and the final fit cut the weights at the S/F split", {
  skip_if_no_integration("tune")
  for (strategy in c("fixed", "two_stage", "joint")) expect_audited_pair_calibration("grid", strategy, compare = strategy == "joint")
})

testthat::test_that("a pairwise Grid search under postprocessing gets the weights of its B", {
  skip_if_no_integration("tune", "tailor", "probably")
  audit <- weight_audit("classification")
  data <- audit_data(three_classes(450))
  sigmoid <- list(method = "sigmoid", sigmoid_input = "probability", strategy = "holdout", prop = .3)
  for (strategy in c("two_stage", "joint")) {
    # Here the joint Grid also searches inside every pair.
    tuning <- pairwise_search("grid", strategy)
    tuning$model <- size_search("grid")
    expect_audited_pairs(audit, data, tuning, postprocessing = sigmoid, compare = strategy == "two_stage", info = strategy)
  }
})
