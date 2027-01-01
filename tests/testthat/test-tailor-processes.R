testthat::test_that("Tailor holdouts produce complete native outer results", {
  skip_if_no_integration("tailor", "probably", "tune", "yardstick")
  source(system.file("examples", "tailor-holdout.R", package = "vennabers"), local = new.env())
  testthat::expect_true(TRUE)
})

testthat::test_that("Tailor schemas and full predictive state survive fresh R without learning", {
  skip_if_no_integration("tailor", "probably")
  original <- data.frame(x = sin(1:160), truth = factor(rep(c("a b", "a.b", "a.b", "a b"), 40)))
  names(original) <- c("input value", ".pred_class")
  schema <- venn_abers_schema(original, ".pred_class", event_level = "second")
  d <- venn_abers_encode(original, schema)
  outcome <- schema$encoded_outcome
  base <- workflows::workflow() |> workflows::add_formula(reformulate(setdiff(names(d), outcome), outcome)) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  records <- list()
  for (method in c("inductive", "cross")) {
    fit <- generics::fit(calibrated_workflow(base, outcome, schema = schema, method = method, seed = 24,
      postprocessing = list(method = "tailor_logistic", strategy = "holdout", prop = .3)), d)
    new <- d[setdiff(names(d), outcome)]
    details <- venn_abers_details(fit, new)
    decoded <- venn_abers_decode(details, schema)
    testthat::expect_identical(colnames(decoded$probability), levels(original[[schema$outcome]]))
    testthat::expect_identical(decoded$postprocessing[[1]]$classes, schema$class_levels)
    testthat::expect_identical(decoded$postprocessing[[1]]$columns, names(original))
    testthat::expect_identical(details$postprocessing[[1]]$schema, schema)
    testthat::expect_true(all(c("tailor", "probably") %in% names(workflows::extract_fit_engine(fit)$versions)))
    records[[method]] <- list(fit = fit, new = new, expected = class_outputs(fit, new))
  }
  rds <- tempfile(fileext = ".rds")
  on.exit(unlink(rds), add = TRUE)
  saveRDS(records, rds)
  run_vennabers_process(c(
    "loadNamespace('workflows'); loadNamespace('tailor')",
    "block_calls(c(workflows = 'fit.workflow', tailor = 'fit.tailor', stats = 'glm.fit',",
    "  vennabers = 'venn_abers', rsample = 'initial_split', rsample = 'vfold_cv'))",
    paste0("outputs <- ", paste(deparse(class_outputs), collapse = "\n")),
    paste0("records <- readRDS(", deparse(rds), ")"),
    "for (r in records) stopifnot(identical(r$expected, outputs(r$fit, r$new)))"
  ))
})
