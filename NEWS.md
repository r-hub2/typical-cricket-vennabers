# vennabers 1.2.0

This release adds case weights for the base model of `calibrated_workflow()`
and Venn-Abers calibration as a step of a tailor and as a calibration for
probably. No argument or default changes: code written for 1.1.0 runs unchanged
and gives the same results, except for `calibrate_workflow()` with a
`hardhat::frequency_weights()` column in the calibration data, which is now an
error (see "New errors"). Fits saved with 1.0.0 or 1.1.0 predict as before.

## New features

- `adjust_venn_abers_probability()` calibrates class probabilities as a step of
  a tailor, for binary and multiclass outcomes (one-vs-one and one-vs-rest). It
  works in `workflows::add_tailor()` and in tune, and its values are identical
  to `venn_abers()` on the same predictions. It needs tailor, but not probably.
  `calibrate_workflow()` refuses a workflow that already contains the step.
- `adjust_venn_abers_numeric()` does the same for the numeric predictions of a
  regression, with the options `m` and `epsilon` of `venn_abers_regression()` and
  identical values. It always adds the bounds as `.pred_va_lower` and
  `.pred_va_upper`, which `augment()` and `collect_predictions()` return.
  `tailor::adjust_numeric_range()` may follow it and leaves the bounds unchanged.
- `cal_estimate_venn_abers()` is the same calibration for probably. It learns
  from a data frame of predictions, for binary, multiclass and numeric
  outcomes, and `probably::cal_apply()` applies it with the values of the two
  steps above. `truth` and `estimate` are selected as in the other
  `cal_estimate_*()` functions. Grouped data, `.by`, tune results and
  predictions of several configurations stop with an error. It needs probably,
  but not tailor.
- `calibrated_workflow() |> workflows::add_case_weights()` accepts
  `hardhat::importance_weights()`, for Inductive and Cross fits of binary,
  multiclass and regression outcomes, with pairwise training and with
  `prediction_model = "full"`. The weights reach only the fits of the
  preprocessing and the base model, each with the weights of its own rows. The
  split stays the same and the Venn-Abers calibrator counts every row once,
  which `print()` states. Weights may be zero, but every class needs a row with
  positive weight in every base training set. A base recipe built from data with
  a weight column works if the calibrated workflow names the same column.
  With `postprocessing`, the base model learns with the weights of its rows B
  and the postprocessor counts every row of P once. With a `schema`, the weight
  column is added after `venn_abers_encode()` and is no part of the schema; new
  data may have it or not. With `tuning`, every candidate of a Grid or Bayes
  search learns with the weights of its own rows, and the selection metrics count
  every assessment row once, as in tune. `frequency_weights()` and engines
  without weight support stop with an error.
- The `fit` function of a `model_adapter()` receives case weights as plain
  numbers if it has an argument `weights`, as in
  `function(x, y, weights = NULL)`. Without this argument a weighted `fit()`
  stops; `...` does not count. A `function(x, y)` works unchanged in fits
  without weights.
- `print()` of a `calibrate_workflow()` fit names a
  `hardhat::importance_weights()` column of the calibration data as ignored. It
  had no effect on the calibrator before either.
- Sigmoid postprocessing accepts a third input,
  `sigmoid_input = "probability_logit"`. It gives the calibrator the logit of
  the base workflow's probability instead of the probability itself, for every
  workflow that `"probability"` accepts. Probabilities of exactly 0 and 1 are
  valid: they are clipped by the double-precision machine epsilon first. This
  matches `CalibratedClassifierCV(method = "sigmoid")` of scikit-learn from
  1.10.0 on for classifiers with only `predict_proba`. `"probability"` and
  `"glm_link"` give the same results as before, and `sigmoid_input` still has no
  default.

## Fewer errors

- A `calibrate_workflow()` fit whose workflow contains a Tailor postprocessor
  now predicts after `readRDS()` in a new R session without `library(tailor)`.
  Before, `predict()` and `venn_abers_details()` stopped with "no applicable
  method for 'predict' applied to an object of class "tailor"".
  `calibrate_workflow()` failed in the same way on a fitted workflow restored
  with `readRDS()`. If tailor is not installed, the error now names it.
- `tune::finalize_workflow()` and `tune::fit_best()` work for a
  `calibrated_workflow()`, also in a workflow set. They stopped with "need an
  object with call component". `finalize_workflow()` returns the workflow
  unchanged, because its own searches run inside `fit()`, and `fit_best()` gives
  the same fit as `fit()` on the same rows.
- A `glm` base model now fits and predicts when a row has a factor level that no
  training row had. `fit()` and `predict()` stopped with "must return finite
  probabilities", although the probabilities were finite: `predict.glm()` marks
  such rows in an attribute, which the check took for an invalid value. One row
  with a rare level in the calibration set was enough. The probabilities are those
  of the base workflow, and R's warning about the rank-deficient fit remains.
- `calibrate_workflow()` with a `schema` accepts a workflow whose recipe knows
  the weight column of its own fit. The encoded calibration and prediction data
  may contain a column of case weights, which is no part of the schema.

## New errors

- `calibrate_workflow()` stops if the calibration data have a
  `hardhat::frequency_weights()` column. It used to ignore the counts, so that
  every row of a count table weighed the same and the calibrated probabilities
  were wrong. Expand the data to one row per observation. A workflow that was
  trained with frequency weights is still accepted.

## Performance

- `venn_abers_details()` scores each source once for binary and regression
  workflows and for pairwise multiclass workflows. It used to compute the
  prediction and then score every source again for the detail rows.
- `predict()` on a multiclass workflow with a shared model no longer builds
  the detail table that only `venn_abers_details()` returns. No result
  changes.
- `fit()` with `tuning` checks the base workflow once and no longer again for
  every candidate of a search. A joint Bayes search with pairwise training took
  about a fifth less time. No result changes. If the base workflow of a finished
  specification was replaced and has a `tune()` placeholder that no search
  resolves, `fit()` now says so before the first fit, in every kind of search.

## Compatibility with tidymodels

- vennabers reads a few undocumented parts of tune, yardstick, workflows,
  recipes, rsample, tailor, probably and parsnip. If a release changes one of
  them, the call that needs it now stops and names the package, its version
  and the missing element. Such a change could pass unnoticed before: a
  frozen workflow could have lost a Tailor threshold that
  `calibrate_workflow()` refuses, or report metrics could have vanished.
- `calibrated_workflow()` no longer depends on the wording of a warning of
  workflows to recognize a base workflow without case weights.

## Documentation

- `?calibrated_workflow` has a new section on choosing and interpreting case
  weights: which population the probabilities describe, why class weights
  hardly change decisions at 0.5 after calibration, where to oversample, and
  what the warning of `glm` about non-integer successes means. The workflow
  guide shows this for a rare class.
- The workflow guide explains the tailor steps and `cal_estimate_venn_abers()`,
  and the new example `tailor-venn-abers.R` runs them.
- `?calibrated_workflow`, `?calibrate_workflow` and the pages of the new
  functions now say that calibration can make a good model worse, and which
  combinations calibrate twice without a message.
- `?calibrated_workflow` now says what happens to a factor level that the fit
  data did not have, and that `nearest_neighbor()` with kknn stops for rows with
  missing predictors.
- `PARITY.md` lists case weights as an R extension of their own. General fit
  arguments and an external `eval_set` stay unsupported.

# vennabers 1.1.0

No function, argument or default changes: code written for 1.0.0 runs
unchanged and gives the same results, except for full-model fits with a Cross
fold named `Full1`, for tuned fits with a `seed`, for tuned fits whose
resamples carry columns the workflow does not select, for fits with a `seed`
inside `tune::fit_resamples()` or under a non-default RNG kind, for multiclass
fits on x86_64 (Linux, Windows and Intel Macs), and for base workflows with
case weights, which are now an error (see "Changed results"), and for `joint`
model tuning with a static `splits` plan, for frozen workflows whose Tailor
adjusts the final output, for numeric Cross fold IDs that differ but print
alike and for base recipes with a case-weight column, which now stop (see
"New errors"). Rows without a base prediction, which stopped `predict()` and
some fits, now come back as `NA` or are dropped from calibration (see "Fewer
errors").

## Changed results

- A Cross fold that your own `splits` name `Full1` is no longer mistaken for
  the full model of `prediction_model = "full"`. In 1.0.0 the source model of
  such a fold was trained with the settings meant for the full model, so
  candidate scores, the chosen candidate and the calibrated probabilities
  could be wrong. This affected pairwise one-vs-one fits that choose model or
  recipe settings by `joint` grid search without postprocessing. Fold names no
  longer influence any score, choice or probability. Refit such workflows: a
  fit saved with 1.0.0 keeps its wrongly trained source model.
- In every full fit without postprocessing, the full model now gets the next
  free name, `Full1.1` or `Full1.2` and so on, when a fold is already called
  `Full1`. Fits with postprocessing already did this. The new name appears in
  `sources`, in `model_source` of `venn_abers_details()`, in the names of the
  stored models and tuning records, and in printed fits. Before,
  `venn_abers_tuning()` lost the record of the fold called `Full1` in tuned
  fits. Apart from the fits named above, predictions are unchanged.
- Fits without a fold called `Full1`, including all fits with automatic folds,
  keep their results and names.
- A `seed` in `calibrated_workflow()` now draws under R's default RNG kind
  (Mersenne-Twister, Inversion, Rejection), whatever kind is set when the fit
  runs. tune runs each resample under L'Ecuyer-CMRG, so in 1.0.0 the same
  `seed` gave other local splits, selection rows and possibly another chosen
  candidate inside `tune::fit_resamples()` than `fit()` on the same analysis
  rows, and refitting a fold did not reproduce it. The same held for the
  candidate fits of the package's own tuning searches, which also run inside
  tune. Fold fits and candidate fits now equal `fit()` on their rows. Results
  with a `seed` change in three cases: outer resampling with
  `fit_resamples()`; tuned fits, whose candidate scores change and with them
  possibly the chosen candidate and the probabilities; and any fit in a
  session with a non-default RNG kind. Untuned direct fits in a session with
  the default kind are unchanged. The caller's random state and RNG kind are
  still restored afterwards. Fits with `seed = NULL` keep drawing from your
  stream and are unchanged. A `seed` in `corp_plot()` likewise draws its band
  replicates under the default kind.
- Tuning resamples prepared on data with more columns than
  `calibrated_workflow()` selects no longer pass the extra columns to the
  candidates. In 1.0.0 the inner search used them as predictors when the base
  workflow takes every column, as with `y ~ .` or `everything()`. It then
  scored another model than the one fitted, without a message: with an extra
  column that leaks the outcome, the scores were far too good and the chosen
  candidate could be wrong. This affected Grid and Bayes searches with the
  `resamples` of `tuning$model` or `tuning$calibration`, or with
  `joint_resamples`. The search now gives the same scores and choice as with
  resamples prepared on the selected columns alone. The fitted models never
  saw the extra columns, but their settings may have been chosen wrongly:
  refit such workflows. Base recipes and formulas that name their predictors
  were not affected, and results for resamples without extra columns are
  unchanged. With a `schema`, only `two_stage` model searches were affected in
  this way; calibration searches, `joint` model searches and `joint_resamples`
  stopped with "No eligible ... candidate" and now work.
- `calibrated_workflow()` now stops with "The base workflow must not carry
  case weights" when its base workflow has case weights from
  `workflows::add_case_weights()`. In 1.0.0 such a workflow fitted without a
  message: the weights silently reached the source models, and the weight
  column became a predictor of the calibrated workflow, so `predict()` failed
  without it (`The required column "w" is missing.` for a weight column `w`).
  Specifications saved with 1.0.0 stop with the same error at `fit()`. To
  calibrate a model trained with case weights, fit the workflow yourself and
  adopt it with `calibrate_workflow()`, which keeps accepting it; its
  Venn-Abers calibrator learns unweighted.
- Multiclass fits now add class probabilities in plain binary64 arithmetic,
  as the Python reference does. The one-vs-one pair score, the one-vs-rest
  normalization and the one-vs-one coupling summed rows with `rowSums()`,
  which adds in 80-bit `long double` on x86_64: Linux, Windows and Intel
  Macs. There the last bit could differ from the reference, and a pair score
  one bit off can fall on the other side of a calibration knot, which moves
  `lower`, `upper` and the probability by far more than the parity tolerance.
  On those platforms multiclass probabilities can change, mostly in the last
  bit. On macOS arm64, where `long double` is binary64, results are unchanged.

## New errors

- `calibrated_workflow()` now stops when `joint` model tuning
  (`tuning$model` with `strategy = "joint"`) meets a static `splits` plan, a
  Cross `rset` or an Inductive `rsplit`. Each joint candidate is a calibrated
  workflow refitted on resample data, which a plan made for the full data
  cannot partition. In 1.0.0 the candidates silently fell back to `v = 5` or
  `calibration_prop = 0.2`, so they were scored with a different split than
  the final fit used. This bug fix deliberately stops such code instead of
  scoring it wrongly. The one-line fix is to wrap the plan in a function of
  the data, which every candidate then applies to its own rows:
  `splits = function(data) rsample::vfold_cv(data, v = 3)` instead of
  `splits = rsample::vfold_cv(d, v = 3)`. Alternatively leave `splits` NULL
  and set `v` or `calibration_prop`. `two_stage` model tuning and untuned fits
  still accept static plans.
- `calibrate_workflow()` now stops when the fitted workflow's Tailor
  postprocessor contains an adjustment that acts on the final output:
  `adjust_probability_threshold()`, `adjust_equivocal_zone()`,
  `adjust_numeric_range()` or a custom prediction adjustment. Venn-Abers
  replaces that output, so in 1.0.0 such a workflow was accepted and the
  adjustment silently had no effect: class predictions used the 0.5 rule
  instead of the threshold, an equivocal zone turned into a plain factor, and
  calibrated regression predictions left the range. The error names the
  adjustment. Remove it and apply any threshold or range to the calibrated
  predictions. `adjust_probability_calibration()` and
  `adjust_numeric_calibration()` stay allowed, since they only shape the score
  Venn-Abers calibrates. `calibrated_workflow()` already rejected these
  workflows.
- `cross_venn_abers()` and `cross_venn_abers_regression()` now stop when
  numeric fold IDs differ but share a text form, such as `1e17` and
  `1e17 + 16`, which both print as `"1e+17"`. Fold IDs are stored as text
  with 15 significant digits, so in 1.0.0 such folds merged: with two IDs the
  fit failed with a misleading "at least two non-empty folds" error, and with
  more IDs two folds silently became one. The error names the shared label.
  Use character fold labels or whole numbers below `1e15`.
- `calibrated_workflow()` now stops when the base recipe has a column in the
  role `case_weights`. recipes assigns that role by itself when a recipe is
  built from data with a `hardhat::importance_weights()` or
  `hardhat::frequency_weights()` column, also without
  `workflows::add_case_weights()`. In 1.0.0 such a workflow fitted without a
  message, but inconsistently: with frequency weights,
  `recipes::step_normalize()` learned weighted while the model did not, and
  `predict()` failed without the weight column. The error names the column.
  Build the recipe from data without it, and also leave it out of the fit data
  or name the other columns in `predictors`; otherwise `predict()` still needs
  it. Specifications saved with 1.0.0 stop with the same error at `fit()`.
  `calibrate_workflow()` still accepts a workflow trained with case weights.

## Fewer errors

- `predict()` and `venn_abers_details()` now return `NA` for rows whose base
  prediction is missing, as parsnip does, and predict all other rows as usual.
  Typical causes are a missing predictor or a factor level that did not occur
  in training, which `glm` turns into `NA`. In 1.0.0 one such row rejected the
  whole batch with "base workflow must return finite probabilities", which
  blamed the model and named no row. This holds for binary, multiclass and
  regression fits, trained or adopted with `calibrate_workflow()`, with and
  without postprocessing, and for `model_adapter()` callbacks that return `NA`.
  Code that relied on the error should check the result with `anyNA()`.
  One engine is an exception: `parsnip::multinom_reg(engine = "nnet")` still
  stops with "subscript out of bounds" when every row of the batch has a
  missing predictor. The error comes from the nnet package.
- Fits no longer succeed or fail depending on the split when predictors are
  missing. In 1.0.0 `glm` silently dropped such rows from the training part,
  but the fit stopped when one landed in a calibration fold, so the same data
  could be fitted with one `seed` and not with another. Calibration rows
  without a base prediction are now dropped with a warning that gives their
  number, and so are the rows a postprocessor learns from. `calibrate_workflow()`
  does the same. The remaining rows must meet the usual calibration rules, and
  regression resolves `epsilon` on them. Tuning scores each candidate on the
  rows it can predict. To keep the rows, impute the predictors in the recipe.
- Multiclass probabilities from engines that compute in single precision, such
  as xgboost, are now accepted. Class rows may sum to within `1e-6` of one; in
  1.0.0 the limit was `1e-8`, which float32 rows exceed, so most rows of a
  multiclass xgboost model were rejected. The new limit holds for class matrices
  in `venn_abers()`, `cross_venn_abers()`, `brier_score()`, `log_loss()` and
  `calibration_plot()`, and wherever `calibrated_workflow()`,
  `calibrate_workflow()`, tuning, `model_adapter()` and `venn_abers_decode()`
  check class probabilities, including those of two classes. Multiclass rows
  are still divided by their sum before calibration, so the new limit changes
  no result of rows that were accepted before. A row further from one is still
  an error.
- Missing outcomes were and are rejected before any split. The error now says
  how many values are missing and in which rows. Base predictions that are
  infinite, outside [0, 1] or do not sum to one remain errors, and the message
  now names their rows. See "Missing and unusable inputs" in
  `?calibrated_workflow`.
- With `postprocessing`, a base engine that did not converge no longer stops
  the fit. In 1.0.0 a glm with `converged = FALSE`, or an nnet engine
  (`parsnip::mlp(engine = "nnet")`, `parsnip::multinom_reg(engine = "nnet")`)
  that reached its iteration limit, stopped every postprocessing composition
  with "B engine did not converge.", while the same workflow trained without
  postprocessing. Venn-Abers validity does not depend on a converged base
  engine, so neither path checks it now. Engine warnings are passed on as
  before: glm's "algorithm did not converge" carries the fold and B/P context
  under postprocessing. Fits that stopped in 1.0.0 now finish; fits that
  finished are unchanged. The convergence checks of the postprocessor P still
  stop the fit.
- The hardhat extractors `extract_fit_engine()`, `extract_fit_parsnip()`,
  `extract_recipe()` and `extract_preprocessor()` now work on Sigmoid and
  numeric isotonic compositions in `models`, as they already did on Tailor
  compositions: they return the fitted base workflow's engine, recipe or
  preprocessor. In 1.0.0 they stopped with "no applicable method", and you had
  to reach into `$workflow`. On an inner ensemble every extractor still stops,
  because it holds one composition per inner pair; the error now names
  `$models[[j]]` and `$models[[j]]$workflow`. `extract_tailor()` and
  `extract_postprocessor()` on a Sigmoid or isotonic composition name its
  learned map, `$coefficients` or `$isotonic`. See "Inspecting learned
  compositions" in `?workflow_postprocessing`.

## Performance

- `venn_abers()`, `cross_venn_abers()`, `venn_abers_regression()` and
  `cross_venn_abers_regression()` fit about two to five times faster when
  most calibration predictions are distinct, from about 10,000 calibration
  rows on: about two to three times for the regression calibrators and three
  to five times for binary and multiclass fits. The gain depends on the
  platform; it is largest where R function calls cost more, as on Linux
  x86_64. The isotonic scans compute their cross products inline, and binary
  fits count events per distinct probability from cumulative sums. Results
  are bitwise unchanged.
- `predict()` for `cross_venn_abers_regression()` fits, and regression
  postprocessing that averages an inner ensemble, now average the fold
  results for all rows at once instead of row by row. Results are bitwise
  unchanged; predictions are 25 to 85 times faster, depending on the number
  of folds. Large predictions need more memory: with one million rows and
  five folds, the peak process memory of `predict()` rises by 30 to 45
  percent, depending on the platform.
- `calibrated_workflow()` resampling and tuning at usual sizes (a few
  thousand rows) take about as long as before, because the model fit,
  preprocessing and tuning dominate the run time. Regression workflows with
  Cross calibration resample about a quarter faster through the faster
  `predict()`.
- Fits with 10,000 to 100,000 calibration rows can reach a higher peak
  process memory than in 1.0.0, up to about a third (about 10 to 40 MB). The
  faster scans create far fewer short-lived R objects, so R's garbage
  collector runs less often during the fit and collects unused memory later,
  up to R's vector heap trigger (64 MB at start-up in R 4.6; see `?Memory` and
  `R_VSIZE`). The memory a fit keeps is unchanged, and fits with a million or
  more rows peak no higher than in 1.0.0.

## Bug fixes

- A Bayes search without `control` no longer fails with "Bayes control needs
  save_pred = TRUE, ..." about a control you never passed. It now uses
  `tune::control_bayes(save_pred = TRUE)` and draws that control's seed under
  the constructor's `seed`, so `calibrated_workflow(..., seed = 42)` gives the
  same Bayes search in every session. With `seed = NULL`, tune draws the seed
  from your random stream, as before. A `control_bayes()` you supply is
  checked as before.
- The package's inner Grid and Bayes searches no longer print tune's progress
  output. Inside `tune::fit_resamples()` or `tune_*()`, inner searches added
  their notes to the outer run's "There were issues with some computations"
  summary, so the console reported issues that `tune::collect_notes()` on the
  outer result did not show. An inner Bayes search also reset the outer run's
  issue list, so the summary stopped matching the outer notes and outer
  issues were announced again. Each inner search now keeps its notes in its
  native result, read with
  `tune::collect_notes(venn_abers_tuning(fit)$calibration$native)` (or
  `$models[[fold]]$native`), and leaves the outer run's summary alone. A
  search `control` with `verbose = TRUE`, or `verbose_iter = TRUE` for Bayes,
  now prints tune's progress for that search; before, it was silenced too.
  The per-step `notes` of a Bayes search no longer pick up tune's console
  lines, such as the issue summary or "Optimization stopped prematurely"; a
  step without native notes now records the errors of its failed fits from
  the package's own fit log, the same in every terminal. Each step's outcome
  stays in `steps`. Scores, choices and predictions are unchanged.
- Loading vennabers again in a session where 'parsnip' is loaded no longer
  fails with "A foreign parsnip registration already owns model
  'vennabers'". This happened after `unloadNamespace("vennabers")`, after a
  second `pkgload::load_all()`, and when 1.0.0 was replaced by this release
  in a running session. vennabers now recognizes its own earlier
  registration and still refuses one by another package. Repeated loads no
  longer add another 'parsnip' load hook each time.
- `calibrated_workflow()` now stops at once when `prediction_model = "full"`
  meets a static `postprocessing$splits` plan, an `rsplit` or `rset`. The
  full composition plans its B/P split on all local rows, which a plan made
  for one source's rows cannot partition, so such a fit could never succeed.
  In 1.0.0 it failed only after every source composition had been trained,
  with "Split data binding does not match the local selected raw data". The
  error now names the fix: a provider function such as
  `splits = function(data) rsample::initial_split(data, prop = 0.75)`, or
  `prop` or `v`. Matched fits still accept static plans.
- `predict()` and `venn_abers_details()` on a fit with a `schema` no longer
  reject raw, unencoded data with "...encoded columns (truth is required for
  fit)". The truth column is never required at prediction time. The error now
  reads "New data must contain the schema's encoded predictor columns and no
  others; encode it with venn_abers_encode(new_data, schema)". At fit and
  calibration time it says that the encoded outcome is required and names
  `venn_abers_encode(data, schema)`.
- `corp_plot()` with `panel.first`, such as `panel.first = grid()`, now draws
  it on the new plot, under the uncertainty band. In 1.0.0 it was drawn on the
  previous plot, or stopped with "plot.new has not been called yet" when there
  was none, and the band could be missing while the legend still named it. For
  factor truth, `panel.first = quote(grid())` draws in every panel.
- Plots with several panels now restore your graphical parameters on exit,
  also after an error. In 1.0.0 `plot()` of a fit and `regression_plot()`
  restored only the panel grid, so your `cex` and the plot coordinates were
  changed afterwards; `calibration_plot()` and `corp_plot()` with factor truth
  lost `cex` and the margins that depend on it. The next plot always starts a
  new page, also in your own `par(mfrow = )` grid. To add to a diagram with
  `points()` or `abline()`, draw it alone, for example with
  `which = "width"`: a single panel keeps its coordinates, as before.

## Documentation

- The README overview, `?plot.venn_abers`, `?calibrated_workflow`,
  `?calibrate_workflow` and the diagnostics guide now say how to plot each
  workflow fit: `plot(fit)` for a `calibrate_workflow()` fit and
  `plot(workflows::extract_fit_engine(fit))` for a trained
  `calibrated_workflow()`. `plot()` on the trained workflow itself is a base R
  error, as before; vennabers adds no `plot()` method for workflows.
- `?venn_abers` has a new section "Large calibration sets": fit time grows
  linearly with the distinct calibration probabilities, and `precision`
  reduces them at the cost of changing the calibration itself. The regression
  calibrators refer to it.
- `?cross_venn_abers` and `?venn_abers_regression` no longer list regression
  calibration, package-managed training and splits, tidymodels integration or
  plots as unsupported; the package has had them since 1.0.0. The pages now
  name only the limits of the functions themselves.
- `?predict.venn_abers`, `?venn_abers_details`, `?calibrated_workflow` and
  `?cross_venn_abers` no longer call the pair of `lower` and `upper` an
  interval: it has no coverage guarantee. They now say "bounds", as the README
  and the method guide already did.
- `PARITY.md` has a new section "Counter-comparisons": the Venn-Abers
  procedures of MAPIE, calibrated-explanations and fast-ivap, and the CORP
  bands of reliabilitydiag, are compared with vennabers on identical arrays,
  with the versions last checked and every difference explained. These
  comparisons are not binding and make no parity statement.
- `PARITY.md` no longer claims numerical parity for regression Tailor linear
  and numeric isotonic postprocessing. Neither has a binding reference; both
  are R extensions checked against their R contract and hand-worked values.
  Their results do not change.
- `PARITY.md` now states correctly what the Python reference returns when both
  merger weights of Inductive regression vanish: NaN from 0/0, or, when
  roundoff leaves its weights nonzero, an endpoint or a roundoff-weighted mix.
  vennabers returns the midpoint of the bounds there, as before.
- `PARITY.md`, `?predict.venn_abers` and `?venn_abers_one_hot` now say that
  multiclass class ties are resolved on the computed binary64 probabilities:
  the first stored level among the bitwise-equal maxima. Classes tied as exact
  fractions can differ in the last bit after coupling or normalization, here
  and in the Python reference, and can then resolve to any of them. Class
  decisions do not change.
- `PARITY.md` now says where every parity fixture comes from. Each fixture
  family's generator is tracked in `tools/` of the source repository, every
  environment record in `tests/testthat/extdata` names its generator, reference
  commit and fixture hashes, and each generator, run in its recorded
  environment, reproduces its fixtures byte for byte. The randomized fixtures
  have a rebuilt generator and a record of their own; one captured Sigmoid
  input set has no generator and is pinned by its hash. No fixture changed.
  The package tests now check every fixture against its recorded hash.
- The regression method paper (Petej and Vovk, 2026) is now cited in its
  peer-reviewed version (COPA 2026, PMLR 329) in the Description and the
  method guide, and `citation("vennabers")` lists it. The README references now
  include it too.
- The method guide has a new section on choosing one-vs-one or one-vs-rest, and
  the workflow guide points out that `predict()` returns classes by default for
  a fitted `calibrated_workflow()` but probabilities for a
  `calibrate_workflow()` fit. For regression, the method guide now says that
  *there is* a calibrated selector between the bounds, not that any selector is.
- `?vennabers_examples` and the workflow examples now include
  `calibrated-resampling.R`, and the index names the two helper scripts it
  leaves out.

# vennabers 1.0.0

Initial CRAN release.

## Manual calibration

- `venn_abers()` fits an Inductive Venn-Abers predictor to calibration
  probabilities and labels from any binary model; `cross_venn_abers()` combines
  the predictors of matched cross-fitted models. `predict()` returns the lower
  and upper Venn-Abers probabilities, a regularized probability chosen by log
  loss or Brier score, and class decisions. Calibration probabilities can be
  rounded with `precision`.
- `brier_score()`, `log_loss()` and `calibration_plot()` assess held-out
  predictions.

## Multiclass

- `venn_abers()` and `cross_venn_abers()` accept factor truth and named
  probability matrices, with one-vs-one coupling (default) or one-vs-rest
  normalization. Class diagnostics are reconstructible from the stored binary
  subproblems.
- `venn_abers_one_hot()` represents existing class decisions as a 0/1 matrix.

## Regression

- `venn_abers_regression()` and `cross_venn_abers_regression()` calibrate
  real-valued predictions into a point with lower and upper bounds in target
  units, with moderation set by `m` or `epsilon`.

## Workflows

- With the optional 'tidymodels' packages installed, `calibrated_workflow()`
  trains a model and its Venn-Abers calibrator together: Inductive or Cross,
  binary, shared one-vs-one or one-vs-rest, pairwise one-vs-one and regression.
  Calibration splits are created locally (`calibration_prop`, or independent
  `training_size` and `calibration_size`), or given explicitly through
  `local_calibration_splits()`. `prediction_model = "full"` refits the model on
  all local rows while keeping the held-out calibrators.
- `calibrate_workflow()` adds a calibrator to an already fitted workflow
  without refitting it.
- `model_adapter()` turns your own fit and predict functions into a model for
  workflows. `venn_abers_schema()`, `venn_abers_encode()` and
  `venn_abers_decode()` keep original column names and class order.
  `venn_abers_details()` returns bounds, fold identities and source-model
  diagnostics.
- `calibrated_workflow()` specifications can be assessed by native outer
  resampling with `tune::fit_resamples()` and `tune::last_fit()`.

## Tuning

- `calibrated_workflow(tuning = ...)` selects model, recipe and calibration
  parameters by Grid or Bayes search, jointly or in two stages, inside each
  local fit. `venn_abers_tuning()` returns the stored search diagnostics.

## Postprocessing

- `calibrated_workflow(postprocessing = ...)` learns a postprocessor on rows of
  its own before the Venn-Abers calibrator: Sigmoid (Platt) scaling, Tailor
  logistic, multinomial or linear calibration, or numeric isotonic regression,
  as a single holdout or an inner ensemble.

## Graphics

- `plot()` methods draw the fitted calibration map or the Venn-Abers width of
  manual calibrators and workflow fits.
- `corp_plot()` draws CORP reliability diagrams with resampling bands,
  `corp_decomposition_plot()` splits the Brier score into miscalibration,
  discrimination and uncertainty, and `regression_plot()` shows held-out
  regression predictions. All graphics use base R.

## Documentation

- Guides on the method and its guarantees, manual calibration, workflows,
  tuning, diagnostics and a comparison with Platt and isotonic calibration,
  plus four collections of the installed examples (`browseVignettes("vennabers")`).
- `citation("vennabers")` lists the package and the method papers.

## Compatibility promise

- The user-facing functions listed in `help(package = "vennabers")`, their
  arguments and defaults, and the output formats their help pages document
  stay compatible throughout 1.x. Incompatible changes wait for 2.0.0; new
  options keep the previous behavior unless enabled explicitly. Documented bug
  fixes may still change numerical results, and NEWS names each one.
- The parsnip engine entry points `fit_vennabers()`, `fit_vennabers_proxy()`
  and `predict_vennabers_*()` are exported only for model registration; use
  `calibrated_workflow()` instead.
- The minimum R version is not part of this promise. Each release supports at
  least the previous R minor series and may raise the minimum, noted here.

## Development history

- Versions 0.1.0 to 0.9.0 were internal development stages and were never
  published. Their change log is kept in `tools/NEWS-development.md` in the
  source repository.
