# The quadrature check (two independent reviews of 12 Dec 2026): the cases' changes between the fitted and the finer
# rule may not cancel, a rule halfway between guards against an error that the two rules share, each number of
# dimensions uses its full budget of rules (two dimensions up to 91 nodes), and a check that fails where no finer rule
# may be fitted leaves the fit unverified. The fixture's items are very discriminating (fixtures/ordinal_steep-
# provenance.txt). Reference maxima on fine rules (N = 400): without a pair -1347.5567636; with the negative pair
# (o1, o2), whose maximum is at its bound (the model without the pair), -1347.556641.

skip_extended_on_cran()                 # see helper-extended.R

steep_model <- function(...) {
  d <- utils::read.csv(test_path("fixtures", "ordinal_steep.csv"))
  suppressWarnings(mofia_model(d, items = paste0("o", 1:5), moderators = "Age", standardize = TRUE, ...))  # o3 recoded
}
# warnings of a fit, without the fixture's recoding note
fit_w <- function(...) {
  w <- character(0)
  f <- withCallingHandlers(mofia(...), warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  list(fit = f, warnings = w[!grepl("^Item codes", w)])
}

test_that("each number of dimensions uses its full budget of rules", {
  path <- function(q, D) {
    out <- q
    repeat { f <- MoFIA:::.nq_finer(q, D); out <- c(out, f); if (q >= MoFIA:::.nq_cap(D)) break; q <- f }
    out
  }
  expect_equal(path(31, 1), c(31, 61, 121, 241, 481))    # one dimension: unchanged
  expect_equal(path(15, 2), c(15, 23, 35, 53, 91, 137))  # two: the cap (91) is fitted, then checked against 137
  expect_equal(path(9, 3), c(9, 13, 25, 37))
  expect_equal(path(7, 4), c(7, 13, 19))
  expect_equal(path(100, 2), c(100, 150))                 # a rule chosen above the cap: a check only
})

test_that("changes of opposite sign across the cases do not pass the check", {
  r <- fit_w(steep_model(), nq = 23); f <- r$fit; chk <- f$quadrature_checks
  # on 23 nodes the total changes by less than the accuracy (the old check accepted it, 0.153 below the maximum and
  # without a warning), but the cases' changes add up to far more
  expect_lt(abs(chk$change[1]), .005); expect_gt(chk$abs_change[1], .05); expect_false(chk$passed[1])
  expect_gt(f$nq, 23); expect_true(f$converged); expect_true(utils::tail(chk$passed, 1)); expect_length(r$warnings, 0)
  expect_lt(abs(f$loglik - -1347.5567636), .005)
  # independent of the check: at the accepted fit, the Newton gain of the finer rule (with the fitted rule's
  # information) is below the accuracy, so the estimates are where the finer rule puts them
  last <- utils::tail(chk, 1); m <- f$model; nodes <- MoFIA:::.mofia_nodes(last$nq_finer, m$D)
  ad <- MoFIA:::.mofia_adapt(f$coefficients, m, f$link, nodes, f$adapt)
  g <- colSums(attr(MoFIA:::.mofia_ll(f$coefficients, m, f$link, nodes, scores = TRUE, adapt = ad), "scores"))
  V <- f$vcov$exact$ML; free <- is.finite(diag(V))
  expect_lt(drop(g[free] %*% V[free, free] %*% g[free]) / 2, .005)
})

test_that("an error that the fitted and the finer rule share is caught by the halfway rule", {
  # reviewer B's case: with three binary items the one-factor model reproduces the eight pattern proportions, so the
  # saturated log-likelihood is attainable. On 46 nodes the old check accepted a fit 0.021 above it (an inaccurate
  # value: no fit can exceed it); 46 and 91 nodes agree, 68 nodes do not
  n <- c(216, rep(12, 6), 216); d <- expand.grid(a = 0:1, b = 0:1, c = 0:1)[rep(1:8, n), ]
  f <- mofia(mofia_model(d, items = names(d)), nq = 46); chk <- f$quadrature_checks
  expect_lt(chk$abs_change[1], .005); expect_equal(chk$nq_mid[1], 68); expect_gt(abs(chk$change_mid[1]), .005)
  expect_false(chk$passed[1])
  expect_true(f$converged); expect_lt(abs(f$loglik - sum(n * log(n / sum(n)))), .005)
})

test_that("a fit started at or above the cap is checked", {
  f <- suppressWarnings(mofia(steep_model(), nq = 241))
  expect_equal(f$quadrature_checks$nq, 241); expect_equal(f$quadrature_checks$nq_finer, 481)
  expect_true(f$quadrature_checks$passed); expect_true(f$converged); expect_null(f$quadrature_failed)
})

test_that("a check that fails where no finer rule may be fitted leaves the fit unverified", {
  r <- fit_w(steep_model(), nq = 241, accuracy = 1e-9); f <- r$fit
  expect_false(f$converged); expect_true(f$quadrature_failed); expect_identical(f$status, "ok")
  expect_false(utils::tail(f$quadrature_checks$passed, 1))
  expect_length(r$warnings, 1)                 # the reason and the remedies, not "other starting values may help"
  expect_match(r$warnings, "quadrature check failed at its limit.*481 instead of 241.*nq = 481.*accuracy")
  g <- suppressWarnings(mofia(steep_model(threshold_moderation = "o1"), nq = 241))
  err <- tryCatch(mofia_lrt(f, g), error = function(e) e)
  expect_s3_class(err, "mofia_lrt_unavailable"); expect_identical(err$reason, "not_converged")
  # the remedy: with an attainable accuracy the same fit is verified
  expect_true(suppressWarnings(mofia(steep_model(), nq = 241, accuracy = 1e-6))$converged)
})

test_that("the fit of the reviews reaches its maximum; at the cap with an accuracy that 137 nodes do not confirm, its bound is not verified", {
  skip_on_cran()                               # about 3 minutes
  m <- steep_model(rescor = list(items = c("o1", "o2"), sign = -1))
  r <- fit_w(m); f <- r$fit; chk <- f$quadrature_checks
  # the old check accepted the fit on 23 nodes (-2LL 0.31 too high, without a warning): its total changed by 0.004
  # with 35 nodes, the cases' changes by 0.14
  k <- which(chk$nq == 23)
  expect_lt(abs(chk$change[k]), .005); expect_gt(chk$abs_change[k], .1); expect_false(chk$passed[k])
  expect_equal(f$nq, 91); expect_true(f$converged); expect_identical(f$rescor$status, "boundary")
  expect_length(r$warnings, 0); expect_lt(abs(f$loglik - -1347.556641), .005)
  # the same solution on the cap with accuracy 1e-5: 137 nodes change it by more, and no finer rule may be fitted
  r2 <- fit_w(m, nq = 91, accuracy = 1e-5, start = coef(f)); f2 <- r2$fit
  expect_identical(f2$coefficients[["psi[.rc1]"]], 0)
  expect_false(f2$converged); expect_true(f2$quadrature_failed); expect_identical(f2$rescor$status, "boundary_unverified")
  expect_length(r2$warnings, 1); expect_match(r2$warnings, "quadrature check failed at its limit.*137 instead of 91")
})
