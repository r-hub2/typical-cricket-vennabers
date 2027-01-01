# Complete outputs of a fit that a fresh process must reproduce. The test files
# save these functions or deparse them into a script, so each one uses exported
# functions only and no other helper. Their environment is the global one:
# devtools::test() keeps the helpers in the attached package environment, which
# a saved function would take along and a fresh process cannot restore.

# Classification: both losses for 0, 1 and all rows.
class_outputs <- function(fit, new) lapply(c("log", "brier"), function(loss) {
  lapply(c(0L, 1L, nrow(new)), function(n) {
    x <- new[seq_len(n), , drop = FALSE]
    list(prob = predict(fit, x, type = "prob", loss = loss),
         class = predict(fit, x, type = "class", loss = loss),
         details = vennabers::venn_abers_details(fit, x, loss = loss))
  })
})

# Classification with a schema: both losses for 0, 1 and 7 rows, also decoded.
class_replay_snapshot <- function(fit, new, schema) lapply(c("log", "brier"), function(loss) {
  lapply(c(0L, 1L, 7L), function(n) {
    x <- new[seq_len(n), , drop = FALSE]
    native <- list(prob = predict(fit, x, type = "prob", loss = loss),
      class = predict(fit, x, type = "class", loss = loss), details = vennabers::venn_abers_details(fit, x, loss = loss))
    list(native = native, decoded = lapply(native, vennabers::venn_abers_decode, schema = schema))
  })
})

# Regression with a schema: 0, 1 and 7 rows, also decoded.
numeric_replay_snapshot <- function(fit, new, schema) lapply(c(0L, 1L, 7L), function(n) {
  x <- new[seq_len(n), , drop = FALSE]
  native <- list(prediction = predict(fit, x), details = vennabers::venn_abers_details(fit, x))
  list(native = native, decoded = lapply(native, vennabers::venn_abers_decode, schema = schema))
})

# A tuned fit of either mode: 0, 1 and 7 rows with the search record.
tuned_replay_snapshot <- function(fit, new) lapply(c(0L, 1L, 7L), function(n) {
  batch <- new[seq_len(n), , drop = FALSE]
  regression <- identical(workflows::extract_fit_engine(fit)$parameters$requested$mode, "regression")
  list(prediction = predict(fit, batch, type = if (regression) "numeric" else "prob"),
    details = vennabers::venn_abers_details(fit, batch), tuning = vennabers::venn_abers_tuning(fit)[c("models", "calibration", "joint", "cost")])
})

environment(class_outputs) <- globalenv()
environment(class_replay_snapshot) <- globalenv()
environment(numeric_replay_snapshot) <- globalenv()
environment(tuned_replay_snapshot) <- globalenv()
