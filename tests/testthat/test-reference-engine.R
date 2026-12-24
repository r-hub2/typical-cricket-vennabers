# Contract of register_reference_engine(): the engine carries its own functions,
# so registering needs no object in the global environment and can be repeated.
constant_engine <- function(value, model = "va_engine_contract", mode = "regression", engine = "reference") {
  register_reference_engine(model, mode, function(x, y, shift = 0) list(value = value + shift),
    function(object, new_data) rep(object$value, nrow(new_data)), "numeric", engine)
  parsnip::new_model_spec(model, args = list(), eng_args = NULL, mode = mode, method = NULL, engine = engine)
}
engine_prediction <- function(spec) {
  data <- data.frame(x = 1:3, y = c(1, 2, 4))
  predict(parsnip::fit_xy(spec, data["x"], data$y), data)$.pred
}

testthat::test_that("a reference engine leaves the global environment as it was", {
  skip_if_no_integration()
  before <- ls(globalenv(), all.names = TRUE)
  testthat::expect_identical(engine_prediction(constant_engine(1)), rep(1, 3))
  testthat::expect_setequal(setdiff(ls(globalenv(), all.names = TRUE), ".Random.seed"), setdiff(before, ".Random.seed"))
})

testthat::test_that("registering a reference engine again replaces its functions", {
  skip_if_no_integration()
  constant_engine(1)
  testthat::expect_identical(engine_prediction(constant_engine(2)), rep(2, 3))
  testthat::expect_identical(nrow(parsnip::get_from_env("va_engine_contract_fit")), 1L)
  testthat::expect_identical(nrow(parsnip::get_from_env("va_engine_contract_predict")), 1L)
})

testthat::test_that("a reference engine leaves the other engines of a parsnip model alone", {
  skip_if_no_integration()
  others <- function(part) {
    known <- parsnip::get_from_env(paste0("linear_reg_", part))
    known[known$engine != "va_engine_contract", ]
  }
  before <- lapply(c("fit", "predict", "encoding"), others)
  for (value in 1:2) spec <- constant_engine(value, "linear_reg", engine = "va_engine_contract")
  testthat::expect_identical(engine_prediction(spec), rep(2, 3))
  testthat::expect_identical(lapply(c("fit", "predict", "encoding"), others), before)
})

testthat::test_that("a reference engine receives its engine arguments and keeps its errors", {
  skip_if_no_integration()
  spec <- constant_engine(1)
  shift <- 4
  testthat::expect_identical(engine_prediction(parsnip::set_engine(spec, "reference", shift = shift)), rep(5, 3))
  register_reference_engine("va_engine_contract", "regression", function(x, y) stop("planned engine failure"),
    function(object, new_data) NULL, "numeric")
  testthat::expect_error(engine_prediction(spec), "planned engine failure", fixed = TRUE)
})

testthat::test_that("no test file, helper or shipped example sources or assigns into the global environment", {
  # source() evaluates in the global environment unless `local` is given. The
  # examples count as well, because tests run them in environments of their own.
  writes <- function(x) {
    if (!is.recursive(x)) return(character())
    found <- if (is.call(x)) {
      called <- paste(deparse(x[[1L]]), collapse = "")
      target <- as.list(x)[["envir"]]
      if ((called %in% c("source", "base::source") && is.null(as.list(x)[["local"]])) ||
          (called == "assign" && deparse(target)[1L] %in% c("globalenv()", ".GlobalEnv"))) {
        paste(deparse(x), collapse = " ")
      }
    }
    children <- as.list(x)
    c(found, unlist(lapply(seq_along(children), function(i) if (length(children[[i]])) writes(children[[i]]))))
  }
  files <- c(list.files(".", "^(helper|test)-.*[.]R$"),
    list.files(system.file("examples", package = "vennabers"), "[.]R$", full.names = TRUE))
  found <- lapply(stats::setNames(files, files), function(file) writes(parse(file, keep.source = FALSE)))
  testthat::expect_identical(names(Filter(length, found)), character())
})
