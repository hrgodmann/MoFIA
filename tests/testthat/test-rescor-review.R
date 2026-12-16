# Regression tests for the code review of 15 Dec 2026 of residual correlations with continuous members
# (findings F1-F4, F7, F8 and F10; tempAI/code-review-continuous-rescor-20261215/REVIEW.md).

skip_extended_on_cran()                 # see helper-extended.R

# continuous items y1..yp with an exact sample covariance V = diag(T) + l l' + a pair (y1, y2) of residual correlation
# rho, and centred means (the unrestricted Gaussian maximum is known)
exact_cov <- function(n, seed, l, Tv, rho12) {
  set.seed(seed); p <- length(l)
  R <- diag(Tv); R[1, 2] <- R[2, 1] <- rho12 * sqrt(Tv[1] * Tv[2]); V <- R + tcrossprod(l)
  X <- scale(matrix(stats::rnorm(n * p), n, p), scale = FALSE)
  d <- as.data.frame(X %*% solve(chol(crossprod(X) / n), chol(V))); names(d) <- paste0("y", seq_len(p))
  list(d = d, V = V)
}
quiet <- function(expr) suppressMessages(suppressWarnings(expr))

test_that("F1: a zero psi start that drives a pair member's T to 0 is restarted; the LR test uses the better fit", {
  # the reviewer's reproduction (reproduce.R): six continuous items, N = 60, true rho .85, correct sign
  set.seed(321); n <- 60; L <- c(.8, .6, .7, .75, .65, .7)
  R <- diag(1 - L^2); R[1, 2] <- R[2, 1] <- .85 * sqrt(R[1, 1] * R[2, 2])
  d <- as.data.frame(matrix(stats::rnorm(n * 6), n, 6) %*% chol(R + tcrossprod(L))); items <- paste0("y", 1:6); names(d) <- items
  rc <- list(items = items[1:2], sign = 1)
  m <- mofia_model(d, items = items, continuous = TRUE, rescor = rc)
  good <- mofia(m)
  bad <- quiet(mofia(m, start = c("psi[.rc1]" = 0)))
  expect_true(good$converged)
  expect_lt(abs(bad$loglik - good$loglik), 1e-4)            # the restart reaches the better maximum
  expect_true(bad$converged)
  expect_equal(bad$rescor$rho, good$rescor$rho, tolerance = 1e-4)
  # a mean slope that cannot improve the fit (an exactly orthogonal moderator): LR about 0, not 13
  d$x <- qr.resid(qr(cbind(1, as.matrix(d))), sin(seq_len(n)))
  full <- mofia(mofia_model(d, items = items, continuous = TRUE, rescor = rc, moderators = "x", var_moderation = FALSE))
  expect_lt(quiet(mofia_lrt(bad, full, scaled = FALSE))$LR[1], 1e-4)
})

test_that("F1: psi = 0 with a pair member's T near 0 is not reported as a verified boundary", {
  # the reviewer's check_joint case (trap.R, n = 60): a start at psi = 0 with T[y1] = 1e-14 and the no-pair loadings
  ex <- exact_cov(60, 135, c(.8, .6, .7, .75, .65, .7), 1 - c(.8, .6, .7, .75, .65, .7)^2, .85); d <- ex$d; V <- ex$V
  m <- mofia_model(d, items = names(d), continuous = TRUE, rescor = list(items = c("y1", "y2")))
  t <- stats::setNames(numeric(nrow(m$par)), m$par$name)
  t[m$par$block == "lambda0"] <- V[1, ]; t[m$par$block == "omega0"] <- log(pmax(1e-10, diag(V) - V[1, ]^2))
  t["omega0[y1]"] <- log(1e-14)
  good <- mofia(m)
  upper <- -60 / 2 * (6 * (log(2 * pi) + 1) + as.numeric(determinant(V)$modulus))   # the known Gaussian maximum
  expect_lt(abs(good$loglik - upper), 1e-6)
  f <- quiet(mofia(m, start = t))
  expect_false(identical(f$rescor$status, "boundary") && f$loglik < good$loglik - 1e-3)
  expect_lt(abs(f$loglik - good$loglik), 1e-4)
  expect_true(f$converged); expect_identical(f$rescor$status, "interior")
})

test_that("F1: a pair member that stays at T = 0 leaves the fit unverified; LR tests and anova() refuse it", {
  set.seed(5); n <- 200; eta <- stats::rnorm(n); d <- data.frame(y1 = eta, x = stats::rnorm(n))   # y1 without error
  for (j in 2:6) d[[paste0("y", j)]] <- c(.6, .7, .75, .65, .7)[j - 1] * eta + stats::rnorm(n, 0, .7)
  items <- paste0("y", 1:6); rc <- list(items = c("y1", "y2"), sign = 1)
  f0 <- quiet(mofia(mofia_model(d, items = items, continuous = TRUE, rescor = rc)))
  expect_false(f0$converged)
  expect_true(f0$rescor$status %in% c("unverified", "boundary_unverified"))
  f1 <- quiet(mofia(mofia_model(d, items = items, continuous = TRUE, rescor = rc, moderators = "x", var_moderation = FALSE)))
  expect_error(quiet(mofia_lrt(f0, f1)), class = "mofia_lrt_unavailable")
  e1 <- tryCatch(quiet(mofia_lrt(f0, f1)), mofia_lrt_unavailable = function(e) e)
  e2 <- tryCatch(quiet(anova(f0, f1)), mofia_lrt_unavailable = function(e) e)
  expect_identical(e1$reason, "pair_heywood"); expect_identical(e2$reason, "pair_heywood")   # re-review R7
})

test_that("F2: the Heywood check of a pair member uses its total residual variance", {
  # an exact Gaussian maximum with T1 = T2 = 1 and psi = 2e6 (diagnostic.R, case 1): no residual variance is near 0
  a <- c(1, .7, .85, 1.05, .95); p <- 2e6
  ex <- exact_cov(180, 582, a, rep(1, 5), p / (1 + p)); d <- ex$d
  m <- mofia_model(d, items = names(d), continuous = TRUE, rescor = list(items = c("y1", "y2")))
  t <- stats::setNames(numeric(nrow(m$par)), m$par$name)
  t["psi[.rc1]"] <- p; t[m$par$block == "lambda0"] <- a; t[m$par$block == "omega0"] <- 0
  expect_length(MoFIA:::.heywood_items(list(model = m, coefficients = t, link = "logit")), 0)
  # a non-pair item at T = 0 is still found
  t2 <- t; t2["omega0[y4]"] <- log(1e-12)
  expect_identical(as.vector(MoFIA:::.heywood_items(list(model = m, coefficients = t2, link = "logit"))), "y4")
})

test_that("F3: standard errors and statuses do not depend on a continuous item's units", {
  set.seed(50); n <- 300; x <- rep(-1:1, length.out = n); e <- .26 * x + exp(.08 * x) * stats::rnorm(n); u <- stats::rnorm(n)
  d <- data.frame(x = x, y1 = 1.3 + (.95 + .14 * x) * e + .08 * x + sqrt(.67 * exp(.3 * x)) * u,
                  y2 = -.3 + .83 * e + sqrt(1.37 * exp(-.25 * x)) * (-.35 * u + sqrt(1 - .35^2) * stats::rnorm(n)),
                  y3 = .8 * e + stats::rnorm(n, sd = .7), y4 = 1.1 * e + stats::rnorm(n, sd = .8), y5 = .77 * e + stats::rnorm(n, sd = .75))
  items <- paste0("y", 1:5)
  for (pair in c(TRUE, FALSE)) {
    spec <- function(dd) mofia_model(dd, items = items, moderators = "x", continuous = TRUE, resvar_moderation = c("y1", "y2"),
                                     loading_moderation = "y1", threshold_moderation = "y1",
                                     rescor = if (pair) list(items = c("y1", "y2"), sign = -1))
    a <- quiet(mofia(spec(d)))
    for (s in c(1e-5, 1e5)) {
      ds <- d; ds$y1 <- s * d$y1
      b <- quiet(mofia(spec(ds)))
      expect_identical(b$status, a$status); expect_identical(b$converged, a$converged)
      J <- ifelse(grepl("^(lambda0|lambda1|beta|nu0)\\[y1", names(coef(a))), s, 1)
      se_a <- sqrt(diag(vcov(a, "ML"))); se_b <- sqrt(diag(vcov(b, "ML"))) / J
      expect_lt(max(abs(se_b / se_a - 1)), 1e-3)
      if (pair) {
        expect_lt(abs(b$rescor$se / a$rescor$se - 1), 1e-3)
        expect_identical(b$rescor$poorly_determined, a$rescor$poorly_determined)
      }
    }
  }
})

test_that("F4: the .99 flag of a residual correlation describes the final estimate (both crossings)", {
  for (cs in list(list(p = 100, start = 98), list(p = 98, start = 100))) {
    a <- c(1, .15, .85, 1.05, .95)
    ex <- exact_cov(180, 584, a, rep(1, 5), cs$p / (1 + cs$p)); d <- ex$d
    m <- mofia_model(d, items = names(d), continuous = TRUE, rescor = list(items = c("y1", "y2")))
    t <- stats::setNames(numeric(nrow(m$par)), m$par$name)
    t["psi[.rc1]"] <- cs$start; t[m$par$block == "lambda0"] <- a; t[m$par$block == "omega0"] <- 0
    f <- quiet(mofia(m, start = t))
    # the case crosses .99 as intended: true psi 100 (rho .9901) and 98 (rho .9899)
    if (cs$p == 100) expect_gt(abs(f$rescor$rho), 0.99) else expect_lt(abs(f$rescor$rho), 0.99)
    flagged <- "residual_correlation" %in% f$extreme_estimates$kind
    expect_identical(flagged, abs(f$rescor$rho) > 0.99)
  }
})

test_that("F10: mofia_loglik() validates the link (partial matching as in mofia(); no silent probit)", {
  set.seed(9); n <- 200; eta <- stats::rnorm(n); r <- stats::rnorm(n)
  d <- data.frame(y1 = findInterval(eta + .5 * r + stats::rnorm(n), c(-1, 0, 1)), y2 = .8 * eta + .5 * r + stats::rnorm(n, 0, .6),
                  y3 = findInterval(eta + stats::rnorm(n), c(-1, 0, 1)), y4 = .7 * eta + stats::rnorm(n, 0, .7))
  m <- mofia_model(d, items = names(d), continuous = c("y2", "y4"), rescor = list(items = c("y1", "y2")))
  th <- MoFIA:::.mofia_start(m, "logit")
  expect_identical(mofia_loglik(m, th, link = "log", nq = 11), mofia_loglik(m, th, link = "logit", nq = 11))
  expect_error(mofia_loglik(m, th, link = "bogus", nq = 11))
})

test_that("F8: an unassessed boundary has poorly_determined NA, and print says why", {
  # a continuous pair fitted with the opposite sign ends at psi = 0; refitted from there with compute_se = FALSE
  set.seed(50); n <- 300; x <- rep(-1:1, length.out = n); e <- .26 * x + stats::rnorm(n); u <- stats::rnorm(n)
  d <- data.frame(x = x, y1 = e + .8 * u, y2 = .83 * e + .8 * (.35 * u + sqrt(1 - .35^2) * stats::rnorm(n)),
                  y3 = .8 * e + stats::rnorm(n, sd = .7), y4 = 1.1 * e + stats::rnorm(n, sd = .8))
  m <- mofia_model(d, items = paste0("y", 1:4), moderators = "x", continuous = TRUE, rescor = list(items = c("y1", "y2"), sign = -1))
  f <- quiet(mofia(m))
  expect_identical(f$rescor$status, "boundary"); expect_false(f$rescor$poorly_determined)
  g <- quiet(mofia(m, start = coef(f), compute_se = FALSE))
  expect_identical(g$rescor$status, "boundary_unverified")
  expect_true(is.na(mofia_rescor(g)$poorly_determined))
  expect_match(paste(capture.output(print(g)), collapse = " "), "compute_se = FALSE")
})

test_that("F7: a saddle at |rho| near 1 suggests a small positive psi start", {
  # the start study's continuous data set 1 at rho .85 (sim-start/sim.R): from psi = 0.2 the fit ends at a saddle there
  set.seed(1e5 * 1 + 1e3 * 85 + 1); n <- 500; x <- stats::rnorm(n); its <- paste0("y", 1:6)
  dummy <- data.frame(x = x); for (j in its) dummy[[j]] <- stats::rnorm(n)
  m <- mofia_model(dummy, items = its, moderators = "x", continuous = TRUE, rescor = list(items = c("y1", "y2"), sign = 1))
  ls <- c(.8, .6, .7, .75, .65, .7); th <- stats::setNames(numeric(nrow(m$par)), m$par$name); b <- m$par$block
  th[b == "lambda0"] <- ls; th[b == "omega0"] <- log(1 - ls^2); th[b == "gamma"] <- .3; th[b == "delta"] <- .3
  th[b == "psi"] <- .85 / .15
  sim <- mofia_simulate(m, th, newdata = data.frame(x = x), seed = 8)
  ms <- mofia_model(sim, items = its, moderators = "x", continuous = TRUE, rescor = list(items = c("y1", "y2"), sign = 1))
  w <- character(0)
  f <- withCallingHandlers(suppressMessages(mofia(ms, start = c("psi[.rc1]" = 0.2))),
                           warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_gt(abs(f$rescor$rho), 0.99)                     # the saddle that triggers the advice
  expect_true(any(grepl("small positive start", w)))
  g <- quiet(mofia(ms))
  expect_true(g$converged); expect_lt(abs(g$rescor$rho), 0.99)
})
