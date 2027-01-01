testthat::test_that("a fresh process and its future worker load the vennabers under test", {
  # Every function of the loaded namespace, as source text without srcrefs.
  fingerprint <- function() {
    ns <- asNamespace("vennabers")
    # The radix method sorts alike in every locale; the processes can differ in theirs.
    names <- sort(Filter(function(name) is.function(get(name, ns)), ls(ns, all.names = TRUE)), method = "radix")
    list(version = format(packageVersion("vennabers")),
         functions = vapply(names, function(name) paste(deparse(get(name, ns)), collapse = "\n"), ""))
  }
  worker <- packages_available("future")
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  run_vennabers_process(c(
    paste0("fingerprint <- ", paste(deparse(fingerprint), collapse = "\n")),
    "found <- list(process = fingerprint())",
    if (worker) c("future::plan(future::multisession, workers = 1)",
      "found$worker <- future::value(future::future(fingerprint(), packages = 'vennabers', seed = NULL))",
      "future::plan(future::sequential)"),
    paste0("saveRDS(found, ", deparse(path), ")")))
  found <- readRDS(path)
  expected <- fingerprint()
  testthat::expect_identical(found$process, expected)
  skip_if_no_packages("future")
  testthat::expect_identical(found$worker, expected)
})

testthat::test_that("a fresh process reports its failure output and receives its arguments", {
  testthat::expect_failure(run_vennabers_process("stop('marker 114')", info = "context 114"),
    "context 114.*status 1.*marker 114")
  testthat::expect_success(run_vennabers_process(
    "stopifnot(identical(commandArgs(TRUE), c('a b', 'c')), 'package:vennabers' %in% search())", args = c("a b", "c")))
  # Unattached, vennabers still resolves to the copy under test, even past base R's own library.
  testthat::expect_success(run_vennabers_process(c(
    "stopifnot(!'vennabers' %in% loadedNamespaces())",
    # .libPaths() keeps .Library where it was passed and appends the site library.
    "paths <- c(.Library, .Library.site)",
    paste0("stopifnot(identical(.libPaths(), unique(normalizePath(c(", deparse(vennabers_test_library()),
      ", paths[dir.exists(paths)]), winslash = '/'))))"),
    "loadNamespace('vennabers')"), libraries = .Library, attach = FALSE))
})

testthat::test_that("block_calls() stops functions and S3 methods whenever they were called or loaded", {
  skip_if_no_integration("tailor")
  run_vennabers_process(c(
    "outcome <- function(expr) tryCatch({ expr; 'ran' }, error = conditionMessage)",
    "calls <- list(",
    "  fit.workflow = function() generics::fit(workflows::workflow() |> workflows::add_formula(mpg ~ wt) |>",
    "    workflows::add_model(parsnip::linear_reg()), mtcars),",
    "  prep.recipe = function() recipes::prep(recipes::recipe(mpg ~ wt, mtcars)),",
    "  glm.fit = function() stats::glm(am ~ wt, binomial, mtcars),",
    "  .venn_abers_regression = function() venn_abers_regression(mtcars$mpg, mtcars$wt),",
    "  fit.tailor = function() generics::fit(tailor::tailor() |> tailor::adjust_numeric_range(0), mtcars, mpg, wt))",
    "packages <- c('workflows', 'recipes', 'stats', 'vennabers', 'tailor')",
    # R looks a method up once, at its first dispatch, and a package registers its methods when it loads.
    "stopifnot(outcome(calls$fit.workflow()) == 'ran', !isNamespaceLoaded('tailor'))",
    "unblock <- block_calls(setNames(names(calls), packages))",
    "stopifnot(!isNamespaceLoaded('tailor'))",
    "blocked <- vapply(calls, function(call) outcome(call()), '')",
    "stopifnot(identical(unname(blocked), paste0('Blocked call of ', packages, '::', names(calls), '()')))",
    "unblock()",
    "stopifnot(vapply(calls, function(call) outcome(call()), '') == 'ran')"))
  run_vennabers_process(c("block_calls(c(tailor = 'fit.tailor'))()", "loadNamespace('tailor')",
    "stopifnot(!inherits(asNamespace('tailor')$fit.tailor, 'traceable'))"))
})

testthat::test_that("a blocked call fails the fresh process, and a misspelt one cannot pass unnoticed", {
  testthat::expect_failure(run_vennabers_process(c("block_calls(c(stats = 'optim'))",
    "stats::optim(1, function(x) x^2, method = 'BFGS')")), "Blocked call of stats::optim()", fixed = TRUE)
  expect_error_text(block_calls(c(stats = "optimm")), "stats has no function optimm")
  expect_error_text(block_calls("optim"), "must name the package of each function")
  skip_if_no_packages("tailor")
  testthat::expect_failure(run_vennabers_process("block_calls(c(tailor = 'fit.taylor'))"),
    "tailor has no function fit.taylor", fixed = TRUE)
})

testthat::test_that("every fresh test process goes through run_vennabers_process()", {
  files <- setdiff(list.files(testthat::test_path(), "[.]R$"), "helper-helpers.R")
  launches <- vapply(files, function(file) {
    any(grepl("R[.]home[(]|\\bsystem2?[(]", readLines(testthat::test_path(file))))
  }, logical(1))
  testthat::expect_identical(files[launches], character())
})

testthat::test_that("the scripts of fresh processes block calls through block_calls() only", {
  files <- list.files(testthat::test_path(), "[.]R$", full.names = TRUE)
  scripted <- vapply(files, function(file) {
    data <- utils::getParseData(parse(file, keep.source = TRUE), includeText = TRUE)
    any(grepl("\\b(un)?trace[(]|registerS3method[(]", data$text[data$token == "STR_CONST"]))
  }, NA)
  testthat::expect_identical(basename(files[scripted]), character())
})
