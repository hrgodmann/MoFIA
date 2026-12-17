# Extended tests: the regression tests of the code reviews and the statistical audit. They run locally and in GitHub
# Actions (which sets MOFIA_EXTENDED_TESTS=true), but not on CRAN, where they took most of the test time (about 6 of
# 10 minutes on win-builder, December 2026). Called at the top of a test file, the skip skips the whole file.
skip_extended_on_cran <- function() {
  if (identical(Sys.getenv("MOFIA_EXTENDED_TESTS"), "true")) return(invisible(TRUE))
  testthat::skip_on_cran()
}
