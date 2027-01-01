# Registers `fit` and `predict` as a parsnip engine. parsnip looks an engine's
# functions up by name, which would need them in the global environment. The
# engine therefore names rlang::exec() and holds the two functions as arguments.
# A model that exists already is extended, and an engine registered before is
# replaced, so a test file can run again in the same session.
# With `weights`, parsnip passes case weights to the argument `weights` of `fit`.
register_reference_engine <- function(model, mode, fit, predict, type, engine = "reference", weights = FALSE) {
  if (!model %in% parsnip::get_from_env("models")) parsnip::set_new_model(model)
  parsnip::set_model_mode(model, mode)
  parsnip::set_model_engine(model, mode, engine)
  for (part in paste0(model, c("_fit", "_predict"))) {
    known <- parsnip::get_from_env(part)
    parsnip::set_env_val(part, known[!(known$engine == engine & known$mode == mode), ])
  }
  exec <- c(pkg = "rlang", fun = "exec")
  parsnip::set_fit(model, mode, engine,
    list(interface = "data.frame", protect = c("x", "y", if (weights) "weights"), func = exec, defaults = list(.fn = fit)))
  parsnip::set_encoding(model, mode, engine,
    list(predictor_indicators = "none", compute_intercept = FALSE, remove_intercept = FALSE, allow_sparse_x = FALSE))
  parsnip::set_pred(model, mode, engine, type,
    list(pre = NULL, post = NULL, func = exec,
      args = list(.fn = predict, object = quote(object$fit), new_data = quote(new_data))))
}

pairwise_reference <- function(model = "va_pair_reference") {
  audit <- new.env()
  audit$fits <- audit$predictions <- list()
  pair_fit <- function(x, y, fail_size = integer(), bad = FALSE) {
    audit$fits[[length(audit$fits) + 1L]] <- list(x = x, y = y)
    if (nrow(x) %in% fail_size) stop("planned pair failure")
    list(x = x, y = y, levels = levels(y), bad = bad, draw = runif(1))
  }
  pair_prob <- function(object, new_data) {
    stopifnot(nrow(new_data) > 0L)
    audit$predictions[[length(audit$predictions) + 1L]] <- new_data$row_id
    p <- vapply(seq_along(object$levels), function(i) {
      exp(sin(new_data$row_id / (i + 1)) + mean(object$x$x[object$y == object$levels[i]]))
    }, numeric(nrow(new_data)))
    p <- matrix(p, nrow(new_data), length(object$levels))
    p <- as.data.frame(p / rowSums(p))
    names(p) <- paste0(".pred_", object$levels)
    if (object$bad) p[[1L]] <- NA_real_
    p[rev(seq_along(p))]
  }
  register_reference_engine(model, "classification", pair_fit, pair_prob, "prob")
  spec <- parsnip::new_model_spec(model, args = list(), eng_args = NULL,
    mode = "classification", method = NULL, engine = "reference")
  make_base <- function(data) workflows::workflow() |> workflows::add_recipe(
    recipes::recipe(truth ~ ., data) |> recipes::step_impute_median(x) |> recipes::step_normalize(x)) |>
    workflows::add_model(spec)
  pair_data <- function(data) setNames(lapply(combn(levels(data$truth), 2, simplify = FALSE), function(pair) {
    local <- data[data$truth %in% pair, , drop = FALSE]
    local$truth <- factor(local$truth, levels = pair)
    local
  }), paste0("pair_", seq_len(choose(nlevels(data$truth), 2))))
  list(audit = audit, pair_fit = pair_fit, pair_prob = pair_prob, spec = spec,
       make_base = make_base, pair_data = pair_data)
}

# Fresh-process script lines for a script holding `s$replay` and `s$snapshot`:
# two multisession workers, each a process other than the script's own, must
# rebuild the saved outer evaluation (or a sequential run of it) and every state.
worker_replay <- function(metrics, packages) c(
  'Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")',
  'r <- s$replay',
  paste0('control <- function(extract) tune::control_resamples(save_pred = TRUE, extract = extract, parallel_over = "resamples", pkgs = ',
    paste(deparse(packages), collapse = ""), ')'),
  paste0('run <- function(extract = identity) withr::with_seed(43, tune::fit_resamples(r$model, r$outer, metrics = ', metrics,
    ', control = control(extract)))'),
  'reference <- if (is.null(r$evaluation)) run() else r$evaluation',
  'future::plan(future::multisession, workers = 2)',
  'parallel <- run(function(x) list(workflow = x, pid = Sys.getpid()))',
  'future::plan(future::sequential)',
  'found <- tune::collect_extracts(parallel)$.extracts; expected <- tune::collect_extracts(reference)$.extracts',
  'pids <- vapply(found, function(x) x$pid, 0L)',
  'stopifnot(nrow(tune::collect_notes(parallel)) == 0L, length(found) == nrow(r$outer), length(expected) == length(found),',
  '  !any(pids == Sys.getpid()), length(unique(pids)) == 2L,',
  '  identical(tune::collect_predictions(parallel), tune::collect_predictions(reference)),',
  '  identical(tune::collect_metrics(parallel), tune::collect_metrics(reference)))',
  'for (i in seq_along(found)) stopifnot(identical(s$snapshot(found[[i]]$workflow, r$new, r$schema), s$snapshot(expected[[i]], r$new, r$schema)))')

# Minimum version DESCRIPTION Suggests declares for an optional package, or NULL.
declared_minimum <- function(package) {
  suggests <- trimws(strsplit(utils::packageDescription("vennabers")$Suggests, ",")[[1L]])
  entry <- suggests[sub("[[:space:]]*[(].*", "", suggests) == package]
  if (length(entry) && grepl(">=", entry)) sub(".*>=[[:space:]]*([^)[:space:]]+).*", "\\1", entry)
}

# Skips unless every named optional package is installed at its declared
# minimum. A missing or outdated package must skip: an `if` would report a pass
# and hide it from the "any skip fails" gate in tools/verify.R.
# "tune" also stands for what it imports and a tuning configuration checks.
skip_if_no_packages <- function(...) {
  packages <- c(...)
  if ("tune" %in% packages) packages <- c(packages, "dials", "yardstick", "tailor")
  for (package in unique(packages)) testthat::skip_if_not_installed(package, minimum_version = declared_minimum(package))
  invisible(NULL)
}

# As skip_if_no_packages(), for every package calibrated_workflow() requires
# plus those named in `...` (for example "tune" or "nnet").
skip_if_no_integration <- function(...) {
  skip_if_no_packages(names(vennabers:::.integration_versions), ...)
}

# For a test that still checks something useful without some optional packages.
# It must end with the matching skip, so that the reduced run is recorded.
packages_available <- function(...) {
  tryCatch({ skip_if_no_packages(...); TRUE }, skip = function(condition) FALSE)
}

# Library holding the vennabers under test. An installed copy (R CMD check,
# tools/verify.R) is used where it lies. A source tree loaded by
# devtools::test() is installed once per source state into a session library:
# fresh processes then test the source, never another installed copy.
vennabers_test_library <- function() {
  root <- normalizePath(getNamespaceInfo(asNamespace("vennabers"), "path"), winslash = "/")
  if (file.exists(file.path(root, "Meta", "package.rds"))) return(dirname(root))
  files <- c(file.path(root, c("DESCRIPTION", "NAMESPACE")), list.files(file.path(root, c("R", "inst", "src", "data")),
    recursive = TRUE, full.names = TRUE, all.files = TRUE))
  source_hash <- tools::md5sum(bytes = charToRaw(paste(files, tools::md5sum(files), collapse = "\n")))
  test_library <- file.path(tempdir(), paste0("vennabers-under-test-", source_hash))
  if (!dir.exists(test_library)) {
    staging <- tempfile("vennabers-install-")
    log <- tempfile(fileext = ".log")
    on.exit(unlink(c(staging, log), recursive = TRUE), add = TRUE)
    dir.create(staging)
    status <- system2(file.path(R.home("bin"), "R"), c("CMD", "INSTALL", "--no-docs",
      paste0("--library=", shQuote(staging)), shQuote(root)), stdout = log, stderr = log)
    if (status != 0L || !file.rename(staging, test_library)) {
      stop("Could not install the vennabers source at ", root, " for fresh-process tests:\n",
        paste(readLines(log), collapse = "\n"), call. = FALSE)
    }
  }
  normalizePath(test_library, winslash = "/")
}

# Makes every later call of the functions in `calls` stop with an error, for
# example c(workflows = "fit.workflow", stats = "optim"), and returns the
# function that lifts the block. It works in the test session and in the code
# of run_vennabers_process(). A name must be the function that really runs:
# workflows fit regression calibrators with .venn_abers_regression(), not with
# the exported venn_abers_regression().
# trace() alone would miss an S3 method that was dispatched before, so a method
# is also registered again. A package that is not loaded yet stays so. Its
# functions are blocked when it loads, because loading registers its methods anew.
# A caller that catches errors can still hide the stop: vennabers' Bayes search
# records it as a failed step, and probably tries smooth fits with try().
block_calls <- function(calls) {
  packages <- unique(names(calls))
  if (!length(packages) || !all(nzchar(packages))) stop("`calls` must name the package of each function.", call. = FALSE)
  for (i in seq_along(calls)) {
    # Reads the names from the installed package, without loading it.
    known <- if (isNamespaceLoaded(names(calls)[i])) ls(asNamespace(names(calls)[i]), all.names = TRUE) else
      names(readRDS(system.file("R", paste0(names(calls)[i], ".rdx"), package = names(calls)[i], mustWork = TRUE))$variables)
    if (!calls[[i]] %in% known) stop(names(calls)[i], " has no function ", calls[[i]], call. = FALSE)
  }
  active <- TRUE
  set <- function(package, block) {
    namespace <- asNamespace(package)
    methods <- getNamespaceInfo(namespace, "S3methods")
    for (name in calls[names(calls) == package]) {
      suppressMessages(if (block) {
        message <- paste0("Blocked call of ", package, "::", name, "()")
        trace(name, where = namespace, tracer = bquote(stop(.(message), call. = FALSE)), print = FALSE)
      } else untrace(name, where = namespace))
      method <- methods[methods[, 3L] == name, , drop = FALSE]
      if (nrow(method)) registerS3method(method[1L, 1L], method[1L, 2L], name, envir = namespace)
    }
  }
  for (package in packages) local({
    package <- package
    if (isNamespaceLoaded(package)) set(package, TRUE) else
      setHook(packageEvent(package, "onLoad"), function(...) if (active) set(package, TRUE))
  })
  invisible(function() {
    if (active) for (package in packages) if (isNamespaceLoaded(package)) set(package, FALSE)
    active <<- FALSE
  })
}

# Runs `code` in a fresh `Rscript --vanilla` that puts vennabers_test_library()
# ahead of `libraries`, stops unless vennabers resolves to the copy under test
# there, and attaches it unless `attach = FALSE`. `code` can call
# block_calls(). Future multisession workers inherit these library paths.
# `args` reach commandArgs(TRUE). Expects exit status 0, reporting `info` and
# the process output otherwise; returns the output lines invisibly.
run_vennabers_process <- function(code, args = character(), libraries = .libPaths(), attach = TRUE, info = NULL) {
  test_library <- vennabers_test_library()
  version <- format(packageVersion("vennabers", lib.loc = test_library))
  script <- tempfile(fileext = ".R"); log <- tempfile(fileext = ".log")
  on.exit(unlink(c(script, log)), add = TRUE)
  writeLines(c(
    paste0(".libPaths(", paste(deparse(unique(c(test_library, libraries))), collapse = ""), ")"),
    "found <- normalizePath(dirname(find.package('vennabers')), winslash = '/')",
    paste0("if (!identical(found, ", deparse(test_library), ") ||"),
    paste0("    !identical(format(packageVersion('vennabers')), ", deparse(version), ")) {"),
    "  stop('Fresh process would load vennabers ', packageVersion('vennabers'), ' from ', found,",
    paste0("    ', not the copy under test: ', ", deparse(version), ", ' in ', ", deparse(test_library),
      ", call. = FALSE)"),
    "}",
    "rm(found)",
    if (attach) "library(vennabers)",
    paste0("block_calls <- ", paste(deparse(block_calls), collapse = "\n")),
    code), script)
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(script), shQuote(args)),
    stdout = log, stderr = log)
  output <- readLines(log)
  testthat::expect(identical(status, 0L), paste(c(info[nzchar(info)], paste("Fresh process exited with status", status),
    output), collapse = "\n"))
  invisible(output)
}

# Environment of an example shipped in inst/examples, run below the global
# environment as a user would. Running one can take many seconds, so the blocks
# of a test file share a single run of it.
shipped_example <- local({
  loaded <- list()
  function(file) {
    if (is.null(loaded[[file]])) {
      example <- new.env(parent = globalenv())
      sys.source(system.file("examples", file, package = "vennabers"), example)
      loaded[[file]] <<- example
    }
    loaded[[file]]
  }
})

# The condition that must reject each corruption of an outer result, for the
# audits of native and of schema-encoded predictions. They repeat the conditions
# written in calibrated-resampling.R and check-encoded-evaluation.R in inst/examples.
outer_audit_rejection <- c(
  missing = "nrow(actual) == nrow(expected)", duplicate = "!anyDuplicated(actual)",
  config = "identical(actual, expected)", metric = "nrow(actual) == nrow(expected)",
  `repeat` = "identical(actual, expected)", truth = "identical(p$truth, truth)")
encoded_audit_rejection <- c(
  missing = "nrow(actual) == nrow(expected)", duplicate = "!anyDuplicated(actual)",
  config = "nrow(merge(actual, expected, by = names(expected))) == nrow(expected)",
  metric = "nrow(metrics) == 2L * nrow(outer)", truth = "!anyNA(decoded$truth)")
