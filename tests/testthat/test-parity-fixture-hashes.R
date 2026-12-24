# Every parity fixture in extdata is pinned by the SHA-256 that its environment
# record (`*-environment.json`) carries (ADR 0004, ADR 0013). Inputs and
# expected values share each CSV, so a hand edit, or a regeneration against
# another reference release, changes both together and the parity tests alone
# would still pass. The fixture generators write the records with
# `json.dumps(indent = 2)`; the reader below relies on that layout instead of a
# JSON package.

extdata <- testthat::test_path("extdata")
records <- list.files(extdata, pattern = "-environment[.]json$", full.names = TRUE)

# The full-model generator writes `fixture_sha256` as one string for its one
# fixture. Any other record with a single-string hash fails the check.
single_fixture <- c("full-model-environment.json" = "full-model-reference.csv")

recorded_hashes <- function(record, field) {
  text <- paste(readLines(record, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  key <- paste0('"', field, '"\\s*:\\s*')
  map <- regmatches(text, regexpr(paste0(key, "\\{[^}]*\\}"), text, perl = TRUE))
  if (length(map) == 1L) {
    pairs <- regmatches(map, gregexpr('"[^"]+"\\s*:\\s*"[^"]*"', map, perl = TRUE))[[1L]]
    files <- sub('^"([^"]+)".*$', "\\1", pairs, perl = TRUE)
    return(stats::setNames(sub('^.*"([^"]*)"$', "\\1", pairs, perl = TRUE), files))
  }
  scalar <- regmatches(text, regexpr(paste0(key, '"[^"]*"'), text, perl = TRUE))
  if (length(scalar) == 1L) {
    return(stats::setNames(sub('^.*"([^"]*)"$', "\\1", scalar, perl = TRUE),
                           unname(single_fixture[basename(record)])))
  }
  character()
}

testthat::test_that("every parity fixture matches the SHA-256 its environment record carries", {
  # A lower bound guards against a broken glob.
  testthat::expect_gte(length(records), 9L)
  for (record in records) {
    fixtures <- recorded_hashes(record, "fixture_sha256")
    testthat::expect_gt(length(fixtures), 0L)
    recorded <- c(fixtures, recorded_hashes(record, "input_sha256"))
    testthat::expect_false(anyNA(names(recorded)), info = basename(record))
    recorded <- recorded[!is.na(names(recorded))]
    actual <- unname(tools::sha256sum(file.path(extdata, names(recorded))))
    for (i in seq_along(recorded)) {
      testthat::expect_identical(actual[[i]], recorded[[i]],
                                 info = paste(basename(record), names(recorded)[[i]]))
    }
  }
})

testthat::test_that("every CSV fixture in extdata has a recorded hash", {
  fixtures <- list.files(extdata, pattern = "[.]csv$")
  testthat::expect_gte(length(fixtures), 20L)
  pinned <- unique(unlist(lapply(records, function(record) names(recorded_hashes(record, "fixture_sha256")))))
  for (fixture in fixtures) testthat::expect_true(fixture %in% pinned, info = fixture)
})
