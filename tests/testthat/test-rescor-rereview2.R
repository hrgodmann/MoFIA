# Regression tests for the second re-review of 15 Dec 2026 of residual correlations with continuous members
# (findings S1, S2, S4 and S5; tempAI/code-rereview2-continuous-rescor-20261215/REVIEW.md).

skip_extended_on_cran()                 # see helper-extended.R

quiet3 <- function(expr) suppressMessages(suppressWarnings(expr))
exact_rows3 <- function(n, V) {
  X <- scale(matrix(stats::rnorm(n * nrow(V)), n), scale = FALSE)
  X %*% solve(chol(crossprod(X) / n), chol(V))
}

# the review's replay (replay_simpler.R): uncentered Gaussian draws, a pair (y1, y2) with strong dependence at x = 1
# and .6, independent residuals at x = 0, y1's residual variance moderated by x
replay_data <- function(seed) {
  set.seed(seed); sg <- if (seed %% 2) -1 else 1; l <- c(.8, .6, .7, .75, .65, .7)
  R <- diag(1 - l * l); R[1, 2] <- R[2, 1] <- .85 * sqrt(R[1, 1] * R[2, 2]); V <- R + tcrossprod(l)
  a <- V[1, ]; b <- diag(V) - a^2; b[1] <- .5; W <- tcrossprod(a) + diag(b)
  gen <- function(k, M) matrix(stats::rnorm(k * 6), k) %*% chol(M)
  y <- rbind(gen(80, V), gen(20, W), gen(20, V)); y[, 2] <- sg * y[, 2]
  d <- as.data.frame(y); names(d) <- paste0("y", 1:6); d$x <- rep(c(1, 0, .60), c(80, 20, 20))
  list(d = d, sg = sg)
}

test_that("S1: a start from a simpler model (start = coef(simpler_fit)) does not leave the pair at an inferior zero", {
  for (seed in c(25412L, 25421L)) {        # with 80 tiny shares, and without any
    r <- replay_data(seed); d <- r$d; its <- paste0("y", 1:6)
    mk <- function(pair = TRUE, extra = FALSE)
      mofia_model(d, items = its, continuous = TRUE, moderators = "x", mean_moderation = extra, var_moderation = FALSE,
                  resvar_moderation = "y1", rescor = if (pair) list(items = its[1:2], sign = r$sg))
    m0 <- quiet3(mofia(mk(FALSE)))
    expect_true(m0$converged)
    expect_message(warm <- suppressWarnings(mofia(mk(), start = coef(m0))), "default start")
    ordinary <- quiet3(mofia(mk())); larger <- quiet3(mofia(mk(extra = TRUE)))
    expect_lt(abs(warm$loglik - ordinary$loglik), 1e-5)          # was 13.5 and 14.1 below
    expect_true(warm$converged)
    pr <- warm$optimizer$pair_restart
    expect_false(is.null(pr))
    expect_identical(pr$start[pr$selected], "default start")
    expect_lt(abs(quiet3(mofia_lrt(warm, larger, scaled = FALSE))$LR[1] -
                    quiet3(mofia_lrt(ordinary, larger, scaled = FALSE))$LR[1]), 1e-4)
  }
})

# the review's boundary and interior examples (reproduce_cold.R, reproduce_interior.R): exact group moments with every
# observed item mean 0 in every group, so a factor-mean slope in x cannot improve the Gaussian likelihood
cold_interior_data <- function(interior) {
  set.seed(if (interior) 302 else 136); l <- c(.8, .6, .7, .75, .65, .7)
  R <- diag(1 - l * l); R[1, 2] <- R[2, 1] <- (if (interior) .90 else .85) * sqrt(R[1, 1] * R[2, 2]); V <- R + tcrossprod(l)
  a <- V[1, ]; b <- diag(V) - a^2; b[1] <- .5
  n <- if (interior) c(56, 14, 16) else c(80, 20, 20)
  Y <- exact_rows3(n[1], V); Z <- exact_rows3(n[2], tcrossprod(a) + diag(b)); U <- exact_rows3(n[3], V)
  d <- as.data.frame(rbind(Y, Z, U)); names(d) <- paste0("y", 1:6)
  d$x <- rep(c(1, 0, if (interior) .5 else .6), n); d$y2 <- -d$y2
  d
}

test_that("S1: a start at psi = 0 is compared with the default start (boundary and near-zero interior)", {
  for (interior in c(FALSE, TRUE)) {
    d <- cold_interior_data(interior); its <- paste0("y", 1:6)
    mk <- function(extra = FALSE) mofia_model(d, items = its, continuous = TRUE, moderators = "x", mean_moderation = extra,
                                              var_moderation = FALSE, resvar_moderation = "y1",
                                              rescor = list(items = its[1:2], sign = -1))
    f <- quiet3(mofia(mk(), start = c("psi[.rc1]" = 0))); g <- quiet3(mofia(mk())); h <- quiet3(mofia(mk(TRUE)))
    expect_lt(abs(f$loglik - g$loglik), 1e-5)                   # was 12.6 (boundary) and 8.7 (interior) below
    expect_identical(f$rescor$status, "interior")
    expect_lt(quiet3(mofia_lrt(f, h, scaled = FALSE))$LR[1], 1e-3)   # was 25.2 and 17.3 for an exactly 0 effect
  }
})

test_that("S1: a genuine zero stays a verified boundary; default calls are not compared", {
  set.seed(41); n <- 400; eta <- stats::rnorm(n); x <- stats::rnorm(n)
  e1 <- stats::rnorm(n); e2 <- -.4 * e1 + sqrt(1 - .16) * stats::rnorm(n)        # residual correlation -.4
  d <- data.frame(x = x, y1 = .8 * eta + .6 * exp(.2 * x) * e1, y2 = .7 * eta + .6 * e2,
                  y3 = .8 * eta + stats::rnorm(n, 0, .6), y4 = .7 * eta + stats::rnorm(n, 0, .6))
  its <- paste0("y", 1:4)
  mk <- function(pair = TRUE, extra = FALSE)
    mofia_model(d, items = its, continuous = TRUE, moderators = "x", mean_moderation = extra, var_moderation = FALSE,
                resvar_moderation = "y1", rescor = if (pair) list(items = its[1:2], sign = 1))
  g <- quiet3(mofia(mk()))                                                      # declared +: the maximum is at psi = 0
  expect_identical(g$rescor$status, "boundary"); expect_true(g$converged)
  expect_null(g$optimizer$pair_restart)                                         # default call: no comparison
  m0 <- quiet3(mofia(mk(FALSE)))
  expect_message(f <- suppressWarnings(mofia(mk(), start = coef(m0))), "supplied start is kept")
  expect_identical(f$rescor$status, "boundary"); expect_true(f$converged)
  expect_lt(abs(f$loglik - g$loglik), 1e-6)
  pr <- f$optimizer$pair_restart
  expect_identical(pr$run, c("original", "retry")); expect_identical(pr$start, c("supplied start", "default start"))
  expect_identical(pr$selected, c(TRUE, FALSE))
  expect_s3_class(quiet3(mofia_lrt(f, quiet3(mofia(mk(extra = TRUE))), scaled = FALSE)), "mofia_lrt")
})

test_that("S1: valid tiny shares at a supplied start's interior maximum give no comparison and no flag", {
  # the review's cutoff control (extensions.R): one common moderated model attains the saturated Gaussian maximum in
  # every group, with y1's residual variance share at 1e-4 for the 80 cases at x = 1, rho = -.3
  set.seed(235); l <- c(.8, .6, .7, .75, .65, .7); its <- paste0("y", 1:6); groups <- c(0, .6, 1); N <- c(20, 20, 80)
  var0 <- 1 - l^2; slopes <- rep(0, 6); slopes[1] <- log((1e-4 / (1 - 1e-4)) * l[1]^2 / var0[1]); mx <- 0; yy <- list()
  for (i in 1:3) {
    R <- diag(var0 * exp(groups[i] * slopes)); R[1, 2] <- R[2, 1] <- -.3 * sqrt(R[1, 1] * R[2, 2])
    V <- R + tcrossprod(l); yy[[i]] <- exact_rows3(N[i], V)
    mx <- mx - N[i] / 2 * (6 * (log(2 * pi) + 1) + as.numeric(determinant(V)$modulus))
  }
  d <- as.data.frame(do.call(rbind, yy)); names(d) <- its; d$x <- rep(groups, N)
  m <- mofia_model(d, items = its, continuous = TRUE, moderators = "x", mean_moderation = FALSE, var_moderation = FALSE,
                   resvar_moderation = "y1", rescor = list(items = its[1:2], sign = -1))
  st <- stats::setNames(numeric(nrow(m$par)), m$par$name)
  st[m$par$block == "lambda0"] <- l; st[m$par$block == "omega0"] <- log(var0); st["omega[y1,x]"] <- slopes[1]
  st["psi[.rc1]"] <- .3 / .7
  f <- quiet3(mofia(m, start = st))
  expect_lt(abs(f$loglik - mx), 1e-6)
  expect_true(f$converged); expect_identical(f$rescor$status, "interior")
  expect_null(f$pair_heywood); expect_null(f$optimizer$pair_restart)
})

# two real candidates on different rules within the quadrature accuracy, ranked by .pair_restart with its retry and
# the finer-rule re-evaluation routed through a local environment (as in the review's rank_harness.R)
rank_with <- function(original, retry, mode = "ok", orig_failed = NULL) {
  r <- MoFIA:::.pair_restart; e <- new.env(parent = environment(r)); environment(r) <- e
  e$mofia <- function(...) retry
  e$.mofia_adapt <- function(th, spec, link, nodes, ad) {
    if (mode == "none") return(NULL)
    if (mode == "error") stop("forced adaptation error")
    a <- MoFIA:::.mofia_adapt(th, spec, link, nodes, ad)
    if (mode == "unsettled") attr(a, "converged") <- FALSE
    a
  }
  e$.mofia_ll <- function(...) {
    if (mode == "llerr") stop("forced likelihood error")
    if (mode == "nonfinite") return(-Inf)
    MoFIA:::.mofia_ll(...)
  }
  w <- character(0)
  out <- withCallingHandlers(suppressMessages(r(original, original$model, original$link, start = NULL,
                                                args = list(accuracy = .005),
                                                sus = list(members = "y1", probe = list(gain = 0)),
                                                orig_failed = orig_failed)),
                             warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  out$warnings <- w
  out
}
two_rules <- function() {
  set.seed(11); n <- 200; eta <- stats::rnorm(n); r <- stats::rnorm(n)
  d <- data.frame(y1 = .8 * eta + .5 * r + stats::rnorm(n, 0, .5),
                  y2 = as.numeric(.7 * eta + .5 * r + stats::rnorm(n, 0, .5) > 0),
                  y3 = .8 * eta + stats::rnorm(n, 0, .6), y4 = .7 * eta + stats::rnorm(n, 0, .6), y5 = .6 * eta + stats::rnorm(n, 0, .7))
  m <- mofia_model(d, items = names(d), continuous = c("y1", "y3", "y4", "y5"), rescor = list(items = c("y1", "y2")))
  list(a = quiet3(mofia(m, link = "probit", nq = 5, accuracy = NULL)), b = quiet3(mofia(m, link = "probit", nq = 7, accuracy = NULL)))
}

test_that("S2: a failed finer-rule re-evaluation falls back to 'no reliable comparison'", {
  ab <- two_rules(); a <- ab$a; b <- ab$b
  expect_lt(abs(a$loglik - b$loglik), .005)                    # precondition: the re-evaluation is triggered
  ok <- rank_with(a, b)                                         # control: both re-evaluated at 7 nodes
  expect_match(attr(ok$tried, "note"), "compared at 7 nodes")
  expect_true(all(is.finite(ok$tried$compared_loglik)))
  for (mode in c("none", "error", "llerr", "nonfinite", "unsettled")) {
    res <- tryCatch(rank_with(a, b, mode), error = function(e) e)
    expect_false(inherits(res, "error"), info = mode)
    if (inherits(res, "error")) next
    expect_null(res$fit, info = mode)                           # the original is kept
    expect_identical(res$tried$selected, c(TRUE, FALSE), info = mode)
    expect_match(attr(res$tried, "note"), "no reliable comparison", info = mode)
    expect_true(any(grepl("could not be compared reliably", res$warnings)), info = mode)
  }
})

test_that("S4: an unfinished psi optimization is not reported as a failed quadrature check", {
  ab <- two_rules()
  res <- rank_with(ab$a, ab$a, orig_failed = "optimization of psi unfinished")
  expect_identical(res$tried$failure[1], "optimization of psi unfinished")
  expect_false(res$tried$quadrature_failed[1])
  res <- rank_with(ab$a, ab$a, orig_failed = "quadrature check failed at the cap")
  expect_true(res$tried$quadrature_failed[1])
})

test_that("S5: without a refit, the pair-member warning does not call the fit a refit", {
  # the review's support.R: y2 is missing in the group x = 1, where T of y1 is 1e-8
  set.seed(200); n <- 65; u <- c(.8, .6, .7, .75, .65, .7); R <- diag(1 - u^2); rho <- .4
  gen <- function(T) {
    A <- R; A[1, 1] <- T; A[1, 2] <- A[2, 1] <- rho * sqrt(T * A[2, 2])
    X <- scale(matrix(stats::rnorm(n * 6), n), scale = FALSE)
    X %*% solve(chol(crossprod(X) / n), chol(A + tcrossprod(u)))
  }
  a <- gen(R[1, 1]); b <- gen(1e-8); b[, 2] <- NA
  d <- as.data.frame(rbind(a, b)); its <- names(d) <- paste0("y", 1:6); d$x <- rep(c(0, 1), each = n)
  m <- mofia_model(d, items = its, continuous = TRUE, moderators = "x", mean_moderation = FALSE, var_moderation = FALSE,
                   resvar_moderation = "y1", rescor = list(items = its[1:2]))
  t <- stats::setNames(numeric(nrow(m$par)), m$par$name); t["psi[.rc1]"] <- rho / (1 - rho); t[m$par$block == "lambda0"] <- u
  t[m$par$block == "omega0"] <- log(diag(R)); t["omega[y1,x]"] <- log(1e-8 / R[1, 1])
  w <- character(0)
  f <- withCallingHandlers(suppressMessages(mofia(m, start = t)),
                           warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  expect_false(f$converged); expect_identical(f$pair_heywood, "y1")   # unchanged: not verified
  expect_null(f$optimizer$pair_restart)
  expect_true(any(grepl("a member of the residual pair", w)))
  expect_false(any(grepl("within a refit", w)))
})
