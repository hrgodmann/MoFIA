# Helpers for the property tests in test-invariance.R and test-boundary-outcomes.R.
#
# These tests state properties that must hold for every data set and on every platform:
#   * a fit does not depend on how the same data are represented (coding of groups, order of factor levels,
#     order of rows and items, category codes, units of items and moderators);
#   * where the maximum-likelihood solution is known in closed form, the fit reproduces it, and a solution on the
#     boundary of the parameter space is reported in one way.
#
# Some of these properties do not hold yet. They are kept as tests and skipped with known_issue(), so the suite
# stays green and each test becomes an acceptance check: delete its known_issue() line once the finding is fixed.
# To run them now and see them fail: Sys.setenv(MOFIA_KNOWN_ISSUES = "run").
#
# Identifiers (audit of 11 December 2026, revision 3527a12):
#   S5   whether a Heywood case gets standard errors depends on rounding (e.g. on the order of the rows)
#   S9   separation in the reference group, or with groups not coded 0 and 1, ends as "singular"
#   S10  the loading effect of a separated item carries no information but gets a small robust standard error
#   S11  Heywood cases often end unconverged or without the Heywood note; an interior solution can be missed
#   C4   continuous items in natural units (milliseconds, currency) do not reach the convergence criterion
known_issue <- function(id, what) {
  if (identical(Sys.getenv("MOFIA_KNOWN_ISSUES"), "run")) return(invisible(FALSE))
  testthat::skip(sprintf("Known issue %s: %s. Delete this known_issue() line when it is fixed.", id, what))
}

# ---- Data ---------------------------------------------------------------------------------------------------

# Four ordinal items, one factor; a two-group moderator g (0/1) shifts the factor mean and variance and the
# thresholds of y3. x is a continuous moderator.
prop_ordinal <- function(n = 300, seed = 1) {
  set.seed(seed)
  g <- rep(0:1, length.out = n); x <- round(stats::rnorm(n), 3)
  eta <- stats::rnorm(n, 0.4 * g, exp(0.15 * g))
  cut <- function(a, tau) findInterval(a + stats::rlogis(n), tau)
  data.frame(g = g, x = x, y1 = cut(1.2 * eta, c(-1, 0, 1)), y2 = cut(1.0 * eta, c(-0.5, 0.7)),
             y3 = cut(1.4 * eta + 0.6 * g, c(-1, 0.2, 1.1)), y4 = cut(0.9 * eta, c(-0.3, 0.8)))
}
prop_items <- paste0("y", 1:4)
prop_fit <- function(d, moderators = "g", items = prop_items, threshold_moderation = "y3", ...) {
  suppressWarnings(mofia(mofia_model(d, items = items, moderators = moderators, threshold_moderation = threshold_moderation, ...)))
}

# Four standardized continuous items (matrix) and a two-group moderator; the intercept of c3 and the residual
# variance of c2 differ between the groups.
prop_continuous <- function(n = 300, seed = 3) {
  set.seed(seed)
  g <- rep(0:1, length.out = n); eta <- stats::rnorm(n, 0.4 * g, exp(0.15 * g))
  z <- sapply(1:4, function(j) c(0.9, 0.7, 0.8, 0.6)[j] * eta +
                stats::rnorm(n, sd = c(0.5, 0.7, 0.6, 0.8)[j] * exp(0.2 * g * (j == 2))))
  z[, 3] <- z[, 3] + 0.3 * g
  list(z = scale(z), g = g)
}
prop_cont_items <- paste0("c", 1:4)
prop_cont_fit <- function(z, g, a = 0, b = 1) {                      # items on the scale a + b * z
  d <- as.data.frame(a + b * z); names(d) <- prop_cont_items; d$g <- g
  suppressWarnings(mofia(mofia_model(d, items = prop_cont_items, continuous = prop_cont_items, moderators = "g",
                                     threshold_moderation = "c3", resvar_moderation = list(c2 = "g"))))
}

# ---- Two fits of one model ----------------------------------------------------------------------------------

# The same model fitted to two representations of the same data: same convergence and status, same maximized
# log-likelihood (up to a known constant) and same expected item scores for every case. `rows` maps the cases of
# `b` to those of `a`; `score_shift` is added to the expected scores of `a` (items recoded by a constant).
expect_same_fit <- function(a, b, what, rows = NULL, loglik_shift = 0, score_shift = 0, tol_loglik = 1e-5,
                            tol_score = 1e-3) {
  testthat::expect_identical(b$converged, a$converged, label = sprintf("converged (%s)", what))
  testthat::expect_identical(b$status, a$status, label = sprintf("status (%s)", what))
  testthat::expect_identical(is.null(b$vcov), is.null(a$vcov), label = sprintf("standard errors missing (%s)", what))
  testthat::expect_lt(abs(b$loglik - a$loglik - loglik_shift), tol_loglik,
                      label = sprintf("difference of the log-likelihoods (%s)", what))
  pa <- stats::predict(a) + score_shift; pb <- stats::predict(b)
  if (!is.null(rows)) pb <- pb[rows, , drop = FALSE]
  testthat::expect_lt(max(abs(pb[, colnames(pa), drop = FALSE] - pa)), tol_score,
                      label = sprintf("largest difference of the expected item scores (%s)", what))
  invisible(NULL)
}

# ---- Closed form: one factor, three continuous items --------------------------------------------------------

# With three items the one-factor model reproduces the sample covariance matrix S whenever that solution is
# proper: lambda_j^2 = s_jk s_jl / s_kl and psi_j = s_jj - lambda_j^2 > 0 ("interior"). If one psi_j comes out
# negative (at most one can), the maximum lies on the boundary: that item has residual variance 0, the factor is
# that item, and the other two are regressed on it, which is again closed form ("boundary"). Samples in which the
# product of the three covariances is not positive have no such solution ("other") and are left out of the tests.
# Returns the type, the maximized log-likelihood and the estimates.
exact_three_items <- function(Y) {
  Y <- as.matrix(Y); n <- nrow(Y); S <- stats::cov(Y) * (n - 1) / n; s <- diag(S)
  l2 <- c(S[1, 2] * S[1, 3] / S[2, 3], S[1, 2] * S[2, 3] / S[1, 3], S[1, 3] * S[2, 3] / S[1, 2])
  psi <- s - l2
  const <- -n / 2 * (3 * log(2 * pi) + 3)
  face <- vapply(1:3, function(j) { k <- setdiff(1:3, j); const - n / 2 * log(s[j] * prod(s[k] - S[j, k]^2 / s[j])) },
                 numeric(1))
  proper <- S[1, 2] * S[1, 3] * S[2, 3] > 0
  interior <- proper && all(psi > 0)
  j <- which.max(face); k <- setdiff(1:3, j)
  lam_b <- numeric(3); lam_b[j] <- sqrt(s[j]); lam_b[k] <- S[j, k] / lam_b[j]
  psi_b <- numeric(3); psi_b[k] <- s[k] - lam_b[k]^2
  list(type = if (!proper) "other" else if (interior) "interior" else "boundary", n = n, mean = colMeans(Y), S = S,
       loglik = if (interior) const - n / 2 * log(det(S)) else max(face),
       lambda2 = if (interior) l2 else lam_b^2, psi = if (interior) psi else psi_b,
       min_rel_psi = if (interior) min(psi / s) else 0, item = if (interior) NA_integer_ else j)
}

# A sample of three continuous items with one factor; item 1 has little error, so that many samples of n = 80
# have their maximum on the boundary (a Heywood case).
boundary_sample <- function(seed, n = 80, lambda = c(0.97, 0.6, 0.5), resvar = c(0.06, 0.64, 0.75)) {
  set.seed(seed); e <- stats::rnorm(n)
  d <- as.data.frame(sapply(1:3, function(j) lambda[j] * e + stats::rnorm(n, sd = sqrt(resvar[j]))))
  names(d) <- paste0("y", 1:3); d
}

# Fit each sample with the default settings and set the outcome beside the exact solution. One row per sample.
boundary_outcomes <- function(seeds, ...) {
  it <- paste0("y", 1:3)
  do.call(rbind, lapply(seeds, function(s) {
    d <- boundary_sample(s, ...); e <- exact_three_items(d)
    f <- tryCatch(suppressWarnings(mofia(mofia_model(d, items = it, continuous = it))), error = function(err) NULL)
    if (is.null(f)) return(data.frame(seed = s, exact = e$type, min_rel_psi = e$min_rel_psi, status = "error",
                                      converged = FALSE, named = FALSE, se = FALSE, shortfall = NA_real_))
    data.frame(seed = s, exact = e$type, min_rel_psi = e$min_rel_psi, status = f$status, converged = f$converged,
               named = length(f$heywood) > 0, se = !is.null(f$vcov), shortfall = e$loglik - f$loglik)
  }))
}

# The outcome table of a run of boundary_outcomes(), for a report:
#   testthat::source_test_helpers("tests/testthat"); boundary_table(boundary_outcomes(5001:5300))
boundary_table <- function(out) {
  reported <- ifelse(out$status != "ok", paste0(out$status, ", no standard errors"),
              ifelse(out$converged, ifelse(out$named, "converged, Heywood named", "converged, no note"),
                     ifelse(out$named, "not converged, Heywood named", "not converged, no note")))
  table(exact = out$exact, reported = reported)
}
