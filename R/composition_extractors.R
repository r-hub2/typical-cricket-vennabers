# Hardhat extractors on the package-owned compositions stored in
# `models[[id]]` (#144). Sigmoid and isotonic compositions hold one fitted
# workflow and delegate to it, as the Tailor composition does (R/tailor.R).
# Their learned P maps are not Tailors, so extract_tailor() and
# extract_postprocessor() stop and name the stored field instead.
# An inner ensemble holds one composition per inner pair; a hardhat extractor
# returns one object, so every extractor stops and names the inner path.

#' @exportS3Method hardhat::extract_fit_engine
extract_fit_engine.vennabers_sigmoid <- function(x, ...) workflows::extract_fit_engine(x$workflow, ...)

#' @exportS3Method hardhat::extract_fit_parsnip
extract_fit_parsnip.vennabers_sigmoid <- function(x, ...) workflows::extract_fit_parsnip(x$workflow, ...)

#' @exportS3Method hardhat::extract_recipe
extract_recipe.vennabers_sigmoid <- function(x, ...) workflows::extract_recipe(x$workflow, ...)

#' @exportS3Method hardhat::extract_preprocessor
extract_preprocessor.vennabers_sigmoid <- function(x, ...) workflows::extract_preprocessor(x$workflow, ...)

#' @exportS3Method hardhat::extract_tailor
extract_tailor.vennabers_sigmoid <- function(x, ...) .no_tailor_error("extract_tailor", "sigmoid", "$coefficients")

#' @exportS3Method hardhat::extract_postprocessor
extract_postprocessor.vennabers_sigmoid <- function(x, ...) .no_tailor_error("extract_postprocessor", "sigmoid", "$coefficients")

#' @exportS3Method hardhat::extract_fit_engine
extract_fit_engine.vennabers_isotonic_workflow <- function(x, ...) workflows::extract_fit_engine(x$workflow, ...)

#' @exportS3Method hardhat::extract_fit_parsnip
extract_fit_parsnip.vennabers_isotonic_workflow <- function(x, ...) workflows::extract_fit_parsnip(x$workflow, ...)

#' @exportS3Method hardhat::extract_recipe
extract_recipe.vennabers_isotonic_workflow <- function(x, ...) workflows::extract_recipe(x$workflow, ...)

#' @exportS3Method hardhat::extract_preprocessor
extract_preprocessor.vennabers_isotonic_workflow <- function(x, ...) workflows::extract_preprocessor(x$workflow, ...)

#' @exportS3Method hardhat::extract_tailor
extract_tailor.vennabers_isotonic_workflow <- function(x, ...) .no_tailor_error("extract_tailor", "isotonic_numeric", "$isotonic")

#' @exportS3Method hardhat::extract_postprocessor
extract_postprocessor.vennabers_isotonic_workflow <- function(x, ...) .no_tailor_error("extract_postprocessor", "isotonic_numeric", "$isotonic")

#' @exportS3Method hardhat::extract_fit_engine
extract_fit_engine.vennabers_ensemble <- function(x, ...) .ensemble_extractor_error(x, "extract_fit_engine")

#' @exportS3Method hardhat::extract_fit_parsnip
extract_fit_parsnip.vennabers_ensemble <- function(x, ...) .ensemble_extractor_error(x, "extract_fit_parsnip")

#' @exportS3Method hardhat::extract_recipe
extract_recipe.vennabers_ensemble <- function(x, ...) .ensemble_extractor_error(x, "extract_recipe")

#' @exportS3Method hardhat::extract_preprocessor
extract_preprocessor.vennabers_ensemble <- function(x, ...) .ensemble_extractor_error(x, "extract_preprocessor")

#' @exportS3Method hardhat::extract_tailor
extract_tailor.vennabers_ensemble <- function(x, ...) .ensemble_extractor_error(x, "extract_tailor")

#' @exportS3Method hardhat::extract_postprocessor
extract_postprocessor.vennabers_ensemble <- function(x, ...) .ensemble_extractor_error(x, "extract_postprocessor")

.no_tailor_error <- function(extractor, method, field) {
  stop(extractor, "(): a ", method, " composition has no Tailor; its learned P map is `",
    field, "`. Use extract_fit_engine(), extract_fit_parsnip() or extract_recipe() for its base workflow.",
    call. = FALSE)
}

.ensemble_extractor_error <- function(x, extractor) {
  stop(extractor, "() returns one object, but this ", x$method, " inner ensemble holds ",
    length(x$models), " compositions (", paste(x$inner_folds, collapse = ", "),
    "). Apply it to `$models[[j]]` or `$models[[j]]$workflow` for inner pair j.", call. = FALSE)
}
