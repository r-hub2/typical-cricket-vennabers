# Every seed scope the package opens for a fit, a seeded fit and each tuning
# candidate fit, and corp_plot()'s band use one fixed RNG kind, R's default
# since 3.6.0, whatever kind is set. tune runs each resample, also of the
# package's own searches, under L'Ecuyer-CMRG, so without it the same `seed`
# gave other splits and selections inside tune::fit_resamples() or a search
# than fit() on the same rows. Scopes nested in these keep the fixed kind.
.seed_kind <- c("Mersenne-Twister", "Inversion", "Rejection")

# Sets `seed` under .seed_kind until `envir` exits, then restores the caller's
# random state and RNG kind, also the absence of `.Random.seed`. Base R only:
# corp_plot() seeds its band without optional packages.
.local_seed <- function(seed, envir = parent.frame()) {
  kind <- RNGkind()
  state <- globalenv()[[".Random.seed"]]
  restore <- function() {
    suppressWarnings(RNGkind(kind[[1L]], kind[[2L]], kind[[3L]]))
    if (is.null(state)) rm(".Random.seed", envir = globalenv()) else
      assign(".Random.seed", state, envir = globalenv())
  }
  # on.exit() of the calling frame, before its earlier handlers.
  do.call(on.exit, list(as.call(list(restore)), add = TRUE, after = FALSE), envir = envir)
  set.seed(seed, kind = .seed_kind[[1L]], normal.kind = .seed_kind[[2L]], sample.kind = .seed_kind[[3L]])
  invisible()
}

# Evaluates `code` under .local_seed(seed).
.with_seed <- function(seed, code) {
  .local_seed(seed)
  code
}
