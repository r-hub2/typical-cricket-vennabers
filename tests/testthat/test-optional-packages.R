# Optional integration packages are checked at the call that needs them, with
# the minimum versions declared in DESCRIPTION Suggests (declared_minimum()).
integration <- c("parsnip", "workflows", "hardhat", "rsample", "recipes", "rlang",
                 "tibble", "withr", "generics", "tidyselect")

# Simulates an installed but outdated optional package without touching the library.
local_outdated <- function(package, env = parent.frame()) {
  original <- utils::packageVersion
  testthat::local_mocked_bindings(packageVersion = function(pkg, ...) {
    if (identical(pkg, package)) package_version("0.0.1") else original(pkg, ...)
  }, .package = "utils", .env = env)
}

testthat::test_that("tuning names an outdated tune, dials or yardstick at construction and fit", {
  skip_if_no_integration("tune", "dials", "yardstick")
  data <- data.frame(x = rep(seq(-2, 2, length.out = 20), 3),
                     truth = factor(rep(c("yes", "no", "yes"), each = 20)))
  base <- workflows::workflow() |>
    workflows::add_recipe(recipes::recipe(truth ~ x, data = data) |>
      recipes::step_poly(x, degree = tune::tune("degree"))) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  config <- list(strategy = "two_stage", model = list(
    method = "grid", grid = data.frame(degree = c(1L, 2L)),
    resamples = function(d) rsample::vfold_cv(d, v = 2)))
  spec <- calibrated_workflow(base, "truth", seed = 42, tuning = config)
  for (package in c("tune", "dials", "yardstick")) local({
    minimum <- declared_minimum(package)
    testthat::expect_length(minimum, 1L)
    expected <- paste0("Tuning requires optional package ", sQuote(package), " >= ", minimum)
    local_outdated(package)
    testthat::expect_error(calibrated_workflow(base, "truth", seed = 42, tuning = config),
                           expected, fixed = TRUE)
    testthat::expect_error(generics::fit(spec, data), expected, fixed = TRUE)
  })
  # Without tuning, an outdated tuning package is irrelevant.
  fixed <- workflows::update_recipe(base, recipes::recipe(truth ~ x, data = data))
  local_outdated("tune")
  testthat::expect_s3_class(generics::fit(calibrated_workflow(fixed, "truth", seed = 42), data), "workflow")
})

testthat::test_that("workflow entry points name an outdated integration package", {
  skip_if_no_integration()
  data <- data.frame(x = sin(1:80), truth = factor(rep(c("yes", "no", "no", "yes"), 20)))
  base <- workflows::workflow() |> workflows::add_formula(truth ~ x) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  earlier <- generics::fit(base, data[1:40, ])
  split <- rsample::initial_split(data)
  expected <- function(package) paste0("Workflow integration requires optional package ", sQuote(package),
                                       " >= ", declared_minimum(package))
  for (package in integration) local({
    testthat::expect_length(declared_minimum(package), 1L)
    local_outdated(package)
    testthat::expect_error(calibrated_workflow(base, "truth"), expected(package), fixed = TRUE)
  })
  # The same check guards the other entry points.
  local_outdated("parsnip")
  testthat::expect_error(calibrate_workflow(earlier, data[41:60, ], "truth"), expected("parsnip"), fixed = TRUE)
  testthat::expect_error(local_calibration_splits(split, c("x", "truth")), expected("parsnip"), fixed = TRUE)
})

testthat::test_that("Tailor postprocessing names an outdated tailor or probably; Sigmoid needs neither", {
  skip_if_no_integration("tailor", "probably")
  data <- data.frame(x = sin(seq_len(160)), truth = factor(rep(c("yes", "no", "no", "yes"), 40)))
  base <- workflows::workflow() |> workflows::add_formula(truth ~ x) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  tailor_post <- list(method = "tailor_logistic", strategy = "holdout", prop = .3)
  sigmoid_post <- list(method = "sigmoid", strategy = "holdout", prop = .3, sigmoid_input = "probability")
  spec <- calibrated_workflow(base, "truth", seed = 1, postprocessing = tailor_post)
  for (package in c("tailor", "probably")) local({
    minimum <- declared_minimum(package)
    testthat::expect_length(minimum, 1L)
    expected <- paste0("Postprocessing requires optional package ", sQuote(package), " >= ", minimum)
    local_outdated(package)
    testthat::expect_error(calibrated_workflow(base, "truth", postprocessing = tailor_post), expected, fixed = TRUE)
    testthat::expect_error(generics::fit(spec, data), expected, fixed = TRUE)
    fitted <- generics::fit(calibrated_workflow(base, "truth", seed = 1, postprocessing = sigmoid_post), data)
    testthat::expect_identical(nrow(predict(fitted, data[1:3, "x", drop = FALSE], type = "prob")), 3L)
  })
})

testthat::test_that("a frozen workflow with a Tailor names a missing tailor; one without needs none", {
  skip_if_no_integration("tailor", "probably")
  data <- data.frame(x = sin(seq_len(160)), truth = factor(rep(c("yes", "no", "no", "yes"), 40)))
  plain <- workflows::workflow() |> workflows::add_formula(truth ~ x) |>
    workflows::add_model(parsnip::logistic_reg(engine = "glm"))
  adjusted <- workflows::add_tailor(plain, tailor::tailor() |>
    tailor::adjust_probability_calibration(method = "logistic", smooth = FALSE))
  trained <- generics::fit(adjusted, data[1:60, ], data_calibration = data[61:100, ])
  frozen <- calibrate_workflow(trained, data[101:160, ], "truth")
  frozen_plain <- calibrate_workflow(generics::fit(plain, data[1:60, ]), data[101:160, ], "truth")
  original <- base::requireNamespace
  testthat::local_mocked_bindings(requireNamespace = function(package, ...) {
    !identical(package, "tailor") && original(package, ...)
  }, .package = "base")
  expected <- function(user) paste0(user, " requires optional package ", sQuote("tailor"), " >= ", declared_minimum("tailor"))
  new <- data[1:3, "x", drop = FALSE]
  testthat::expect_error(predict(frozen, new), expected("Frozen workflow prediction"), fixed = TRUE)
  testthat::expect_error(venn_abers_details(frozen, new), expected("Frozen workflow prediction"), fixed = TRUE)
  testthat::expect_error(calibrate_workflow(trained, data[101:160, ], "truth"),
                         expected("Frozen workflow postprocessor"), fixed = TRUE)
  testthat::expect_identical(nrow(predict(frozen_plain, new)), 3L)
})

testthat::test_that("adjust_venn_abers_probability() needs tailor and works without probably", {
  skip_if_no_integration("tailor")
  data <- tibble::tibble(truth = factor(rep(c("yes", "no"), 20)), .pred_class = truth,
                         .pred_no = stats::plogis(sin(1:40)), .pred_yes = 1 - .pred_no)
  original <- base::requireNamespace
  without <- function(absent) testthat::local_mocked_bindings(requireNamespace = function(package, ...) {
    !identical(package, absent) && original(package, ...)
  }, .package = "base", .env = parent.frame())
  local({
    without("probably")
    fitted <- generics::fit(adjust_venn_abers_probability(tailor::tailor()), data, outcome = c(truth),
      estimate = c(.pred_class), probabilities = c(.pred_no, .pred_yes))
    testthat::expect_identical(nrow(predict(fitted, data)), 40L)
  })
  expected <- paste0("adjust_venn_abers_probability() requires optional package ", sQuote("tailor"), " >= ", declared_minimum("tailor"))
  local({
    without("tailor")
    testthat::expect_error(adjust_venn_abers_probability(NULL), expected, fixed = TRUE)
  })
  local_outdated("tailor")
  testthat::expect_error(adjust_venn_abers_probability(tailor::tailor()), expected, fixed = TRUE)
})

testthat::test_that("adjust_venn_abers_numeric() needs tailor and works without probably", {
  skip_if_no_integration("tailor")
  data <- tibble::tibble(truth = sin(1:40), .pred = cos(1:40))
  original <- base::requireNamespace
  without <- function(absent) testthat::local_mocked_bindings(requireNamespace = function(package, ...) {
    !identical(package, absent) && original(package, ...)
  }, .package = "base", .env = parent.frame())
  local({
    without("probably")
    fitted <- generics::fit(adjust_venn_abers_numeric(tailor::tailor()), data, outcome = c(truth), estimate = c(.pred))
    testthat::expect_identical(nrow(predict(fitted, data)), 40L)
  })
  expected <- paste0("adjust_venn_abers_numeric() requires optional package ", sQuote("tailor"), " >= ", declared_minimum("tailor"))
  local({
    without("tailor")
    testthat::expect_error(adjust_venn_abers_numeric(NULL), expected, fixed = TRUE)
  })
  local_outdated("tailor")
  testthat::expect_error(adjust_venn_abers_numeric(tailor::tailor()), expected, fixed = TRUE)
})

testthat::test_that("cal_estimate_venn_abers() needs probably and works without tailor", {
  skip_if_no_integration("probably")
  data <- data.frame(truth = sin(1:40), .pred = cos(1:40))
  original <- base::requireNamespace
  without <- function(absent) testthat::local_mocked_bindings(requireNamespace = function(package, ...) {
    !identical(package, absent) && original(package, ...)
  }, .package = "base", .env = parent.frame())
  local({
    without("tailor")
    testthat::expect_identical(nrow(probably::cal_apply(data, cal_estimate_venn_abers(data, truth))), 40L)
  })
  expected <- paste0("cal_estimate_venn_abers() requires optional package ", sQuote("probably"), " >= ", declared_minimum("probably"))
  local({
    without("probably")
    testthat::expect_error(cal_estimate_venn_abers(data, truth), expected, fixed = TRUE)
  })
  local_outdated("probably")
  testthat::expect_error(cal_estimate_venn_abers(data, truth), expected, fixed = TRUE)
})

testthat::test_that("skip_if_no_integration() skips below a declared minimum and runs otherwise", {
  for (pkg in c(integration, "tune", "dials", "yardstick", "tailor")) testthat::skip_if_not_installed(pkg, declared_minimum(pkg))
  # In the full environment the shared test guard must not skip.
  testthat::expect_no_condition(skip_if_no_integration("tune"), class = "skip")
  for (package in c("recipes", "tidyselect", "tune", "dials", "yardstick", "tailor")) local({
    local_outdated(package)
    testthat::expect_condition(skip_if_no_integration("tune"), declared_minimum(package), class = "skip")
  })
  local_outdated("tune")
  testthat::expect_no_condition(skip_if_no_integration(), class = "skip")
})

testthat::test_that("test guards skip missing and outdated packages by their DESCRIPTION minimum", {
  testthat::expect_null(declared_minimum("nnet"))
  testthat::expect_identical(declared_minimum("future"), "1.67.0")
  testthat::expect_condition(skip_if_no_packages("vennabersAbsent"), "vennabersAbsent", class = "skip")
  testthat::expect_false(packages_available("vennabersAbsent"))
  testthat::expect_true(packages_available("stats"))
  skip_if_no_packages("future")
  local_outdated("future")
  testthat::expect_condition(skip_if_no_packages("future"), declared_minimum("future"), class = "skip")
  testthat::expect_false(packages_available("stats", "future"))
})

# The core CI job installs rlang and withr as dependencies of its check tools,
# so running the core there cannot show that it needs them. This walk of the
# call graph can: from `roots` it lists the functions with `pkg::name` of an
# optional package before a top-level call to .integration_packages(), or to
# .require_optional() for an entry point that needs fewer packages. A guard
# inside a condition does not count. Names in strings, as in
# getFromNamespace(), stay unseen.
unguarded_optional <- function(functions, roots) {
  base <- tools::standard_package_names()$base
  guarded_code <- function(f) {
    statements <- if (is.call(body(f)) && identical(body(f)[[1L]], quote(`{`))) as.list(body(f))[-1L] else list(body(f))
    guard <- match(TRUE, vapply(statements, function(statement) identical(statement, quote(.integration_packages())) ||
      is.call(statement) && identical(statement[[1L]], quote(.require_optional)), logical(1)))
    as.call(c(quote(`{`), unname(as.list(formals(f))), if (is.na(guard)) statements else statements[seq_len(guard - 1L)]))
  }
  # Packages in `pkg::name` and `pkg:::name`, and the methods behind UseMethod().
  collect <- function(code) {
    if (!is.call(code) && !is.pairlist(code)) return(NULL)
    if (is.call(code) && (identical(code[[1L]], quote(`::`)) || identical(code[[1L]], quote(`:::`)))) {
      return(list(packages = as.character(code[[2L]])))
    }
    found <- if (is.call(code) && identical(code[[1L]], quote(UseMethod))) list(list(generics = code[[2L]]))
    found <- c(found, lapply(as.list(code), function(part) if (!identical(part, quote(expr = ))) collect(part)))
    list(packages = unlist(lapply(found, `[[`, "packages")), generics = unlist(lapply(found, `[[`, "generics")))
  }
  reached <- queue <- intersect(roots, names(functions))
  result <- character()
  while (length(queue)) {
    name <- queue[[1L]]
    code <- guarded_code(functions[[name]])
    found <- collect(code)
    packages <- setdiff(found$packages, base)
    if (length(packages)) result[[name]] <- toString(sort(packages))
    methods <- unlist(lapply(found$generics, function(g) names(functions)[startsWith(names(functions), paste0(g, "."))]))
    called <- setdiff(intersect(c(all.names(code), methods), names(functions)), reached)
    reached <- c(reached, called)
    queue <- c(queue[-1L], called)
  }
  result
}

testthat::test_that("unguarded_optional() finds direct, indirect, early and conditional uses", {
  functions <- list(
    direct = function(x) rlang::is_call(x),
    indirect = function(x) lapply(x, helper),
    helper = function(x) withr:::defer(x),
    default = function(x = withr::defer()) x,
    early = function(x) { rlang::sym(x); .integration_packages(); tune::tune() },
    conditional = function(x) { if (x) .integration_packages(); rlang::sym(x) },
    guarded = function(x) { .integration_packages(); helper(x) },
    guarded_by_name = function(x) { .require_optional(c(withr = "3.0.3"), "guarded_by_name()"); helper(x) },
    dispatch = function(x) UseMethod("dispatch"),
    dispatch.thing = function(x) rlang::sym(x),
    base = function(x, ...) stats::median(x[, 1L], ...))
  found <- function(root) unguarded_optional(functions, root)
  testthat::expect_identical(found("direct"), c(direct = "rlang"))
  testthat::expect_identical(found("indirect"), c(helper = "withr"))
  testthat::expect_identical(found("default"), c(default = "withr"))
  testthat::expect_identical(found("early"), c(early = "rlang"))
  testthat::expect_identical(found("conditional"), c(conditional = "rlang"))
  testthat::expect_identical(found("dispatch"), c(dispatch.thing = "rlang"))
  testthat::expect_identical(found(c("guarded", "guarded_by_name", "base")), character())
})

testthat::test_that("the core names no optional package without a guard", {
  testthat::skip_on_covr()  # covr rewrites the function bodies.
  namespace <- asNamespace("vennabers")
  functions <- Filter(is.function, mget(ls(namespace, all.names = TRUE), namespace))
  # The load hooks register the models only when parsnip is loaded.
  functions <- functions[names(functions) != ".register_vennabers"]
  # Only parsnip or tune calls these, or they take a workflow fit. Everything
  # else, also a new export or method, counts as core.
  workflow_only <- c("fit_vennabers", "fit_vennabers_proxy", "predict_vennabers_class", "predict_vennabers_numeric",
                     "predict_vennabers_prob", "venn_abers_tuning", "predict._vennabers_fit",
                     "predict.vennabers_ensemble", "predict.vennabers_isotonic_workflow",
                     "predict.vennabers_tailor_workflow", "predict.vennabers_workflow", "update.vennabers_grid")
  # Columns: generic, class, method name, package of a delayed registration.
  methods <- getNamespaceInfo(namespace, "S3methods")
  # Methods on generics of an optional package run only with that package.
  delayed <- !is.na(methods[, 4L])
  entries <- c(".onLoad", ".onUnload", getNamespaceExports(namespace), methods[!delayed, 3L])
  testthat::expect_identical(setdiff(workflow_only, entries), character())
  testthat::expect_identical(unguarded_optional(functions, setdiff(entries, workflow_only)), character())
})

testthat::test_that("tests skip through the shared guards and never on another file's objects", {
  # requireNamespace() turns a missing package into a pass, a skip without a
  # minimum turns an outdated one into a failure, and exists() finds globals
  # that other test files define.
  files <- setdiff(list.files(testthat::test_path(), "[.]R$"), c("helper-helpers.R", "test-optional-packages.R"))
  gated <- vapply(files, function(file) {
    any(grepl("requireNamespace|skip_if_not_installed|\\bexists[(][\"'][^.]", readLines(testthat::test_path(file))))
  }, logical(1))
  testthat::expect_identical(files[gated], character())
  # A block that runs a reduced variant must record it with a later skip.
  unrecorded <- vapply(files, function(file) {
    lines <- readLines(testthat::test_path(file))
    reduced <- grep("packages_available[(]", lines)
    ends <- grep("^[}][)]", lines)
    skips <- grep("^  skip_if_no_packages[(]", lines)
    any(vapply(reduced, function(line) !any(skips > line & skips < min(ends[ends > line])), logical(1)))
  }, logical(1))
  testthat::expect_identical(files[unrecorded], character())
})
