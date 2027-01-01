# A saved Venn-Abers calibration of probably in a process that never attached
# vennabers: the object itself has to load the package with its methods.

testthat::test_that("a saved calibration works in a new session with only probably attached", {
  skip_if_no_integration("probably")
  score <- stats::plogis(sin(1:60) * 2)
  classes <- data.frame(truth = factor(ifelse(cos(1:60) + sin(1:60) > 0, "yes", "no"), levels = c("yes", "no")),
    .pred_yes = score, .pred_no = 1 - score)
  numbers <- data.frame(truth = cos(1:60), .pred = sin(1:60))
  records <- list(
    classes = list(calibration = cal_estimate_venn_abers(classes, truth, bounds = TRUE), new = classes),
    numbers = list(calibration = cal_estimate_venn_abers(numbers, truth, epsilon = .2), new = numbers))
  # One file and process each: the first restored object would load vennabers for the next.
  for (name in names(records)) {
    record <- records[[name]]
    record$expected <- probably::cal_apply(record$new, record$calibration)
    path <- withr::local_tempfile(fileext = ".rds")
    saveRDS(record, path)
    run_vennabers_process(c(
      "library(probably)",
      "stopifnot(!isNamespaceLoaded('vennabers'))",
      paste0("s <- readRDS(", deparse(path), ")"),
      "stopifnot(identical(cal_apply(s$new, s$calibration), s$expected))",
      "print(s$calibration)",
      "stopifnot(!'package:vennabers' %in% search())"), attach = FALSE)
    # print() needs the methods of probably, which need not be attached either.
    run_vennabers_process(c(
      paste0("s <- readRDS(", deparse(path), ")"),
      "text <- character()",
      "withCallingHandlers(print(s$calibration), message = function(m) text <<- c(text, conditionMessage(m)))",
      "stopifnot(any(grepl('Inductive, unweighted', text, fixed = TRUE)))"), attach = FALSE)
  }
})
