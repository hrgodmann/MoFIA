# Boundary check with exact classification: one factor, three continuous items.
#
# For three items the maximum-likelihood solution of the one-factor model is known in closed form, whether it is
# proper or lies on the boundary (a Heywood case); see exact_three_items() in helper-properties.R. Every sample
# can therefore be classified exactly and the fit compared with the true maximum.
#
# The first two tests pass and guard the likelihood and the fit of clearly proper solutions. The others state
# what a fit at or near the boundary must report; they are skipped with known_issue() until the handling of
# boundary solutions is settled, and then serve as its acceptance checks.
#
# The simulation is small by default. For the full run and its outcome table:
#   Sys.setenv(MOFIA_BOUNDARY_SAMPLES = 300, MOFIA_KNOWN_ISSUES = "run")
#   testthat::test_file("tests/testthat/test-boundary-outcomes.R")
#   testthat::source_test_helpers("tests/testthat"); boundary_table(boundary_outcomes(5001:5300))

# Samples 5001, 5002, ... (60 by default), and sample 5272, whose proper solution was missed at revision 3527a12 on
# Linux x86-64. The fits are made once, when the first test that needs them runs.
boundary_seeds <- function(default = 60L) {
  n <- suppressWarnings(as.integer(Sys.getenv("MOFIA_BOUNDARY_SAMPLES", default)))
  union(5000L + seq_len(if (is.na(n) || n < 1L) default else n), 5272L)
}
boundary_cache <- new.env()
boundary_run <- function() {
  if (is.null(boundary_cache$out)) boundary_cache$out <- boundary_outcomes(boundary_seeds())
  boundary_cache$out
}
three_item_theta <- function(model, mean, lambda, psi) {
  it <- paste0("y", 1:3); th <- stats::setNames(numeric(nrow(model$par)), model$par$name)
  th[paste0("nu0[", it, "]")] <- mean; th[paste0("lambda0[", it, ",eta]")] <- lambda; th[paste0("omega0[", it, "]")] <- log(psi)
  th
}

test_that("the log-likelihood at a closed-form solution is the closed-form maximum", {
  skip_on_cran()
  it <- paste0("y", 1:3); seen <- c(interior = 0L, boundary = 0L)
  for (s in 5001:5012) {
    d <- boundary_sample(s); e <- exact_three_items(d); if (e$type == "other") next
    m <- mofia_model(d, items = it, continuous = it); seen[e$type] <- seen[e$type] + 1L
    sgn <- sign(c(1, e$S[1, 2], e$S[1, 3]))
    if (e$type == "interior") {
      th <- three_item_theta(m, e$mean, sgn * sqrt(e$lambda2), e$psi)
      expect_lt(abs(mofia_loglik(m, th) - e$loglik), 1e-8, label = sprintf("interior solution of sample %d", s))
    } else {                              # on the boundary: approach it with a residual variance of 1e-8 s_jj
      j <- e$item; psi <- e$psi; psi[j] <- 1e-8 * e$S[j, j]
      lam <- sqrt(e$lambda2) * sign(e$S[j, ]); lam[j] <- sqrt(e$S[j, j] - psi[j])
      th <- three_item_theta(m, e$mean, lam, psi)
      expect_lt(abs(mofia_loglik(m, th) - e$loglik), 1e-6, label = sprintf("boundary solution of sample %d", s))
    }
  }
  expect_gt(seen[["interior"]], 2L); expect_gt(seen[["boundary"]], 2L)   # both kinds were exercised
})

test_that("a clearly proper solution is found and reported as an ordinary fit", {
  skip_on_cran()
  it <- paste0("y", 1:3); done <- 0L
  for (s in 7001:7030) {                  # moderate loadings, n = 200: residual variances far from 0
    d <- boundary_sample(s, n = 200, lambda = c(0.8, 0.7, 0.6), resvar = c(0.36, 0.51, 0.64)); e <- exact_three_items(d)
    if (e$type != "interior" || e$min_rel_psi < 0.15) next
    f <- suppressWarnings(mofia(mofia_model(d, items = it, continuous = it))); done <- done + 1L
    expect_identical(f$converged, TRUE, label = sprintf("converged, sample %d", s))
    expect_identical(f$status, "ok", label = sprintf("status, sample %d", s))
    expect_length(f$heywood, 0)
    expect_lt(abs(f$loglik - e$loglik), 1e-6, label = sprintf("log-likelihood minus its closed form, sample %d", s))
    th <- coef(f)
    expect_lt(max(abs(th[paste0("lambda0[", it, ",eta]")]^2 / e$lambda2 - 1)), 1e-3, label = sprintf("loadings, sample %d", s))
    expect_lt(max(abs(exp(th[paste0("omega0[", it, "]")]) / e$psi - 1)), 1e-3, label = sprintf("residual variances, sample %d", s))
    expect_lt(max(abs(th[paste0("nu0[", it, "]")] - e$mean)), 1e-4, label = sprintf("intercepts, sample %d", s))
    if (done == 10L) break
  }
  expect_identical(done, 10L)
})

test_that("a proper solution near the boundary is found and is not called a Heywood case", {
  skip_on_cran()
  known_issue("S11", "from the default start an interior maximum near the boundary can be missed and reported as a Heywood case")
  out <- boundary_run(); int <- out[out$exact == "interior", ]
  bad <- int[!int$converged | int$status != "ok" | int$named | abs(int$shortfall) > 1e-5, ]
  expect_identical(nrow(bad), 0L, info = paste(utils::capture.output(print(bad, row.names = FALSE)), collapse = "\n"))
})

test_that("a solution on the boundary is named, converged and has standard errors for the other parameters", {
  skip_on_cran()
  known_issue("S5/S11", "Heywood cases end as singular, as not converged, or without the Heywood note")
  out <- boundary_run(); bnd <- out[out$exact == "boundary", ]
  expect_gt(nrow(bnd), 5L)
  bad <- bnd[!bnd$converged | bnd$status != "ok" | !bnd$named | !bnd$se | abs(bnd$shortfall) > 1e-4, ]
  expect_identical(nrow(bad), 0L, info = paste(utils::capture.output(print(bad, row.names = FALSE)), collapse = "\n"))
})
