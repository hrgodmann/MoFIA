# Extended tests: the regression tests of the code reviews and the statistical audit, and the slowest of the other
# test files. They run locally and in GitHub Actions (which sets MOFIA_EXTENDED_TESTS=true), but not on CRAN, where
# the check must stay under 10 minutes (the first submission took 12 minutes on CRAN's Windows machine, December
# 2026). Called at the top of a test file, the skip skips the whole file.
skip_extended_on_cran <- function() {
  if (identical(Sys.getenv("MOFIA_EXTENDED_TESTS"), "true")) return(invisible(TRUE))
  testthat::skip_on_cran()
}
