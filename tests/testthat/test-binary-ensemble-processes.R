testthat::test_that("Binary ensembles produce complete native outer results", {
  skip_if_no_integration("tune", "yardstick", "tailor", "probably")
  source(system.file("examples", "binary-ensemble.R", package = "vennabers"), local = new.env())
  testthat::expect_true(TRUE)
})

testthat::test_that("Ensemble schemas and full predictive state survive fresh R without learning", {
  skip_if_no_integration("tailor", "probably")
  original <- data.frame(x = sin(1:160), truth = factor(rep(c("a b", "a.b", "a.b", "a b"), 40)))
  names(original) <- c("input value", ".pred_class")
  schema <- venn_abers_schema(original, ".pred_class", event_level = "second")
  d <- venn_abers_encode(original, schema)
  outcome <- schema$encoded_outcome
  base <- workflows::workflow() |> workflows::add_formula(reformulate(setdiff(names(d), outcome), outcome)) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  records <- list()
  for (kind in c("tailor_logistic", "probability", "glm_link")) for (method in c("inductive", "cross")) {
    post <- list(method = if (kind == "tailor_logistic") kind else "sigmoid", strategy = "ensemble", v = 3L)
    if (kind != "tailor_logistic") post$sigmoid_input <- kind
    fit <- generics::fit(calibrated_workflow(base, outcome, schema = schema, method = method, seed = 24,
      postprocessing = post), d)
    new <- d[setdiff(names(d), outcome)]
    details <- venn_abers_details(fit, new)
    decoded <- venn_abers_decode(details, schema)
    testthat::expect_identical(colnames(decoded$probability), levels(original[[schema$outcome]]))
    testthat::expect_identical(decoded$postprocessing[[1]]$inner_folds[[1]]$classes, schema$class_levels)
    testthat::expect_identical(decoded$postprocessing[[1]]$inner_folds[[1]]$columns, names(original))
    testthat::expect_identical(details$postprocessing[[1]]$inner_folds[[1]]$schema, schema)
    if (kind != "tailor_logistic") testthat::expect_identical(decoded$postprocessing[[1]]$inner_folds[[1]]$sigmoid_class, schema$class_levels[2])
    records[[paste(kind, method)]] <- list(fit = fit, new = new, expected = class_outputs(fit, new))
  }
  rds <- tempfile(fileext = ".rds")
  on.exit(unlink(rds), add = TRUE)
  saveRDS(records, rds)
  run_vennabers_process(c(
    "loadNamespace('workflows')",
    "block_calls(c(workflows = 'fit.workflow', recipes = 'prep.recipe', tailor = 'fit.tailor', stats = 'optim', stats = 'glm.fit',",
    "  vennabers = 'venn_abers', rsample = 'initial_split', rsample = 'vfold_cv'))",
    paste0("outputs <- ", paste(deparse(class_outputs), collapse = "\n")),
    paste0("records <- readRDS(", deparse(rds), ")"),
    "for (r in records) stopifnot(identical(r$expected, outputs(r$fit, r$new)))"
  ))
})
