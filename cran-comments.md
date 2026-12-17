## Resubmission

This is a resubmission of MoFIA 0.2.0, a new package. The incoming pretest of the
first submission reported "Overall checktime 12 min > 10 min" on Windows, mainly
from the tests (427 s). As suggested, the slowest test files now run only if the
environment variable MOFIA_EXTENDED_TESTS is set, which we set only in our GitHub
Actions checks; on CRAN they are skipped. This cuts the test time to about a
third (locally from 48 s to 15 s).

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.
* Possibly misspelled words in DESCRIPTION: Bentler, Hussong, Satorra.
  These are author names in the cited references.

## Test environments

* local: macOS 26.5.2 (aarch64-apple-darwin20), R 4.5.3
* win-builder: Windows Server 2022 x64, R-devel (2026-12-15 r91103 ucrt)
* GitHub Actions: ubuntu-latest (R release and R-devel), macos-latest (R release),
  windows-latest (R release)
