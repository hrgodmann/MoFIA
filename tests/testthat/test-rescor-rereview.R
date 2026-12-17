# Regression tests for the re-review of 15 Dec 2026 of residual correlations with continuous members
# (findings R1, R2, R5 and R6; tempAI/code-rereview-continuous-rescor-20261215/REVIEW.md). R3 and R7 are tested in
# test-rescor-continuous.R and test-rescor-review.R.

skip_extended_on_cran()                 # see helper-extended.R

quiet2 <- function(expr) suppressMessages(suppressWarnings(expr))
exact_rows <- function(n, V) {
  X <- scale(matrix(stats::rnorm(n * nrow(V)), n), scale = FALSE)
  X %*% solve(chol(crossprod(X) / n), chol(V))
}
# the re-review's data (reproduce_complete.R, reproduce_moderated.R): six continuous items, a negative pair (y1, y2),
# rows with exact sample covariances in every group (and missingness pattern), so that every observed item has mean 0
# in every group: a factor-mean slope in x cannot improve the Gaussian likelihood at any covariance
r1_data <- function(missing) {
  set.seed(136); its <- paste0("y", 1:6); l <- c(.8, .6, .7, .75, .65, .7)
  R <- diag(1 - l * l); R[1, 2] <- R[2, 1] <- .85 * sqrt(R[1, 1] * R[2, 2]); V <- R + tcrossprod(l)
  a <- V[1, ]; b <- diag(V) - a^2; b[1] <- .5
  Y <- exact_rows(80, V); Z <- exact_rows(20, tcrossprod(a) + diag(b))
  if (missing) { Z[, 2] <- NA; U <- exact_rows(8, tcrossprod(a) + diag(b)); U[, 1:2] <- NA; x <- rep(c(1, 0, .5), c(80, 20, 8)) }
  else { U <- exact_rows(20, V); x <- rep(c(1, 0, .99), c(80, 20, 20)) }
  d <- as.data.frame(rbind(Y, Z, U)); names(d) <- its; d$x <- x; d$y2 <- -d$y2; a[2] <- -a[2]
  list(d = d, a = a, b = b, its = its)
}

test_that("R1: T near 0 for a concentration of cases under a continuous moderator is not a verified boundary", {
  for (missing in c(FALSE, TRUE)) {
    r <- r1_data(missing); d <- r$d; its <- r$its
    mk <- function(extra = FALSE) mofia_model(d, items = its, continuous = TRUE, moderators = "x", mean_moderation = extra,
                                              var_moderation = FALSE, resvar_moderation = "y1",
                                              rescor = list(items = its[1:2], sign = -1))
    m <- mk()
    st <- stats::setNames(numeric(nrow(m$par)), m$par$name)
    st[m$par$block == "lambda0"] <- r$a; st[m$par$block == "omega0"] <- log(r$b); st["omega[y1,x]"] <- log(2e-16)
    f <- quiet2(mofia(m, start = st)); g <- quiet2(mofia(m)); h <- quiet2(mofia(mk(TRUE)))
    expect_true(g$converged)
    expect_false(identical(f$rescor$status, "boundary") && f$loglik < g$loglik - 1e-3)
    expect_lt(abs(f$loglik - g$loglik), 1e-4)                 # the supplied start reaches the maximum (restart)
    expect_true(f$converged)
    expect_lt(quiet2(mofia_lrt(f, h, scaled = FALSE))$LR[1], 1e-3)  # an exactly unhelpful slope: LR about 0, not 28-30
  }
})

test_that("R1: isolated tiny residual-variance shares at a genuine maximum are not flagged", {
  set.seed(77); n <- 300; x <- stats::rnorm(n); x[1:2] <- c(5.5, 6)   # two extreme moderator values
  eta <- stats::rnorm(n); z1 <- stats::rnorm(n); z2 <- .4 * z1 + sqrt(1 - .4^2) * stats::rnorm(n)
  d <- data.frame(x = x, y1 = .8 * eta + sqrt(exp(-.5 - 2.8 * x)) * z1, y2 = .7 * eta + .6 * z2,
                  y3 = .8 * eta + stats::rnorm(n, 0, .6), y4 = .7 * eta + stats::rnorm(n, 0, .6), y5 = .6 * eta + stats::rnorm(n, 0, .7))
  its <- paste0("y", 1:5)
  mk <- function(extra = FALSE) mofia_model(d, items = its, continuous = TRUE, moderators = "x", mean_moderation = extra,
                                            var_moderation = FALSE, resvar_moderation = "y1", rescor = list(items = c("y1", "y2")))
  f <- quiet2(mofia(mk()))
  # precondition: the fitted residual variance of y1 is a tiny share for the isolated extreme cases only
  ei <- MoFIA:::.engine_inputs(f$coefficients, f$model, f$link)
  share <- ei$TV[, 1] / (ei$TV[, 1] + coef(f)[["lambda0[y1,eta]"]]^2)
  expect_true(any(share < 1e-3)); expect_lt(mean(share < 1e-3), 0.02)
  expect_true(f$converged); expect_identical(f$status, "ok"); expect_identical(f$rescor$status, "interior")
  expect_null(f$pair_heywood)
  expect_s3_class(quiet2(mofia_lrt(f, quiet2(mofia(mk(TRUE))), scaled = FALSE)), "mofia_lrt")
})

test_that("R2: a candidate whose quadrature check failed does not win the restart ranking", {
  skip_on_cran()                                                     # about 10 s
  set.seed(137); n <- 95; l <- c(.8, .6, .7, .75, .65, .7)
  R <- diag(1 - l * l); R[1, 2] <- R[2, 1] <- .85 * sqrt(R[1, 1] * R[2, 2]); V <- R + tcrossprod(l)
  d <- as.data.frame(exact_rows(n, V)); its <- names(d) <- paste0("y", 1:6); d$y2 <- as.numeric(d$y2 > .1)
  m <- mofia_model(d, items = its, continuous = its[-2], rescor = list(items = its[1:2]))
  t <- stats::setNames(numeric(nrow(m$par)), m$par$name)
  t[m$par$block == "lambda0"] <- V[1, ]; t[m$par$block == "omega0"] <- log(pmax(1e-14, (diag(V) - V[1, ]^2)[-2]))
  t["lambda0[y2,eta]"] <- V[1, 2] / sqrt(1 - V[1, 2]^2); t[m$par$block == "tau"] <- .1 / sqrt(1 - V[1, 2]^2)
  f <- quiet2(mofia(m, link = "probit", nq = 3, start = t)); g <- quiet2(mofia(m, link = "probit", nq = 3))
  expect_false(isTRUE(f$quadrature_failed))
  expect_lt(abs(f$loglik - g$loglik), 0.01)                          # the default refit's maximum, not the failed -389
  pr <- f$optimizer$pair_restart
  expect_true(all(c("nq", "quadrature_failed", "selected") %in% names(pr)))
  expect_true(any(pr$quadrature_failed %in% TRUE & pr$run == "original"))
  expect_identical(pr$failure[pr$run == "original"], "quadrature check failed at the cap")   # not unfinished psi (S4)
  expect_false(pr$quadrature_failed[pr$selected])
})

test_that("R5: an unfinished interior fit has poorly_determined NA, and print says why", {
  set.seed(3); n <- 300; eta <- stats::rnorm(n); r <- stats::rnorm(n)
  d <- data.frame(y1 = eta + .6 * r + stats::rnorm(n, 0, .6), y2 = .9 * eta + .6 * r + stats::rnorm(n, 0, .6),
                  y3 = .8 * eta + stats::rnorm(n, 0, .7), y4 = .7 * eta + stats::rnorm(n, 0, .7))
  m <- mofia_model(d, items = names(d), continuous = TRUE, rescor = list(items = c("y1", "y2")))
  a <- quiet2(mofia(m))
  expect_true(a$converged); expect_false(a$rescor$poorly_determined)
  t <- coef(a); t["nu0[y1]"] <- t["nu0[y1]"] + .15
  f <- quiet2(mofia(m, start = t, control = list(iter.max = 0)))
  expect_false(f$converged); expect_identical(f$rescor$status, "interior")
  expect_true(is.na(mofia_rescor(f)$poorly_determined))
  expect_match(paste(capture.output(print(f)), collapse = " "), "not a verified maximum")
})

test_that("R6: restarts keep the original start table and mark the original run", {
  # the review's check_joint data (n = 60), started at psi = 0 with T[y1] = 1e-14, with two starts
  set.seed(135); n <- 60; l <- c(.8, .6, .7, .75, .65, .7)
  R <- diag(1 - l * l); R[1, 2] <- R[2, 1] <- .85 * sqrt(R[1, 1] * R[2, 2]); V <- R + tcrossprod(l)
  d <- as.data.frame(exact_rows(n, V)); names(d) <- paste0("y", 1:6)
  m <- mofia_model(d, items = names(d), continuous = TRUE, rescor = list(items = names(d)[1:2]))
  t <- stats::setNames(numeric(nrow(m$par)), m$par$name); t["psi[.rc1]"] <- 0
  t[m$par$block == "lambda0"] <- V[1, ]; t[m$par$block == "omega0"] <- log(pmax(1e-10, diag(V) - V[1, ]^2)); t["omega0[y1]"] <- log(1e-14)
  set.seed(1); f <- quiet2(mofia(m, start = t, starts = 2))
  expect_false(is.null(f$optimizer$pair_restart))
  expect_identical(nrow(f$starts), 2L)                              # the requested start table survives the restart
  expect_identical(f$optimizer$pair_restart$run[1], "original")
  expect_true(sum(f$optimizer$pair_restart$selected) == 1)
})
