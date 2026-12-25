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

testthat::test_that("every fresh test process goes through run_vennabers_process()", {
  files <- setdiff(list.files(testthat::test_path(), "[.]R$"), "helper-helpers.R")
  launches <- vapply(files, function(file) {
    any(grepl("R[.]home[(]|\\bsystem2?[(]", readLines(testthat::test_path(file))))
  }, logical(1))
  testthat::expect_identical(files[launches], character())
})
