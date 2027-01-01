library(vennabers)

# readRDS() restores a Tailor without loading tailor, so predict() and tidy()
# find no method for it. Each call below runs in its own process: the first one
# that loads tailor would hide the fault from the next.
testthat::test_that("a restored frozen workflow loads tailor for its own postprocessor", {
  skip_if_no_integration("tailor", "probably", "nnet")
  set.seed(830)
  d <- data.frame(x = rnorm(240), z = rnorm(240))
  outcomes <- list(
    binary = factor(ifelse(runif(240) < stats::plogis(d$x), "yes", "no")),
    multiclass = factor(rep(c("a", "b", "c"), 80)),
    regression = d$x + cos(1:240))
  models <- list(
    binary = parsnip::logistic_reg(engine = "glm"),
    multiclass = parsnip::set_engine(parsnip::multinom_reg(penalty = .1), "nnet", trace = FALSE),
    regression = parsnip::linear_reg(engine = "lm"))
  adjust <- list(
    binary = function(x) tailor::adjust_probability_calibration(x, method = "logistic", smooth = FALSE),
    multiclass = function(x) tailor::adjust_probability_calibration(x, method = "multinomial", smooth = FALSE),
    regression = function(x) tailor::adjust_numeric_calibration(x, method = "linear", smooth = FALSE))
  calls <- c(
    predict = "predict(s$fit, s$new)",
    details = "venn_abers_details(s$fit, s$new)",
    calibrate = "predict(do.call(calibrate_workflow, c(list(s$trained, s$calibration, 'truth'), s$options)), s$new)")
  for (task in names(outcomes)) {
    d$truth <- outcomes[[task]]
    base <- workflows::workflow() |> workflows::add_formula(truth ~ x + z) |>
      workflows::add_model(models[[task]]) |> workflows::add_tailor(adjust[[task]](tailor::tailor()))
    trained <- generics::fit(base, d[1:80, ], data_calibration = d[81:120, ])
    options <- if (task == "multiclass") list(classification = "ovo") else list()
    fit <- do.call(calibrate_workflow, c(list(trained, d[121:200, ], "truth"), options))
    new <- d[201:240, c("x", "z")]
    path <- withr::local_tempfile(fileext = ".rds")
    saveRDS(list(fit = fit, trained = trained, calibration = d[121:200, ], options = options, new = new,
      expected = list(predict = predict(fit, new), details = venn_abers_details(fit, new),
                      calibrate = predict(fit, new))), path)
    for (call in names(calls)) run_vennabers_process(c(
      paste0("s <- readRDS(", deparse(path), ")"),
      "stopifnot(!isNamespaceLoaded('tailor'))",
      paste0("stopifnot(identical(", calls[[call]], ", s$expected[[", deparse(call), "]]))")), info = paste(task, call))
  }
})
