# Residual correlations with a continuous member (continuous-continuous and mixed pairs): the continuous member keeps
# its total residual variance T as the parameter and loads on the residual factor with s sqrt(T / (v + psi)), so that
# rho = s psi / (v + psi) for every kind of pair (see .rescor_member).

skip_extended_on_cran()                 # see helper-extended.R

# one factor, items y1..y5 of the given types ("c" continuous, "o" ordinal, 4 categories), moderator x; the pair
# (y1, y2) has a residual dependence through r
sim_mixed <- function(types, N = 400, seed = 1, r_load = 0.6, miss = 0) {
  set.seed(seed); x <- stats::rnorm(N); eta <- 0.3 * x + stats::rnorm(N); r <- stats::rnorm(N)
  d <- data.frame(x = x)
  for (j in seq_along(types)) {
    lp <- c(1.2, 0.9, 0.8, 1, 0.7)[j] * eta + (if (j <= 2) r_load * r else 0)
    y <- if (types[j] == "c") lp + stats::rnorm(N, 0, 0.7) else findInterval(lp + stats::rnorm(N), c(-1, 0, 1))
    if (miss > 0) y[stats::runif(N) < miss] <- NA
    d[[paste0("y", j)]] <- y
  }
  d
}
mk_model <- function(d, types, sign = 1, ...)
  mofia_model(d, items = paste0("y", seq_along(types)), moderators = "x", continuous = paste0("y", which(types == "c")),
              rescor = list(items = c("y1", "y2"), sign = sign), ...)

test_that("a continuous item may be a member of the pair (replaces the not_categorical expectation in test-rescor.R)", {
  d <- sim_mixed(c("o", "c", "o", "o", "o"), N = 100)
  expect_identical(mk_model(d, c("o", "c", "o", "o", "o"))$rescor$items, c("y1", "y2"))
})

test_that("scores of a continuous or mixed pair are the exact derivatives (C++ and R engines, also at psi = 0)", {
  for (cs in list(list(types = c("c", "c", "c", "c", "c"), link = "logit"), list(types = c("o", "c", "o", "c", "o"), link = "probit"),
                  list(types = c("c", "o", "c", "o", "c"), link = "logit", sign = -1))) {
    d <- sim_mixed(cs$types, N = 150, miss = 0.1)
    m <- mk_model(d, cs$types, if (is.null(cs$sign)) 1 else cs$sign,
                  resvar_moderation = intersect(c("y1", "y2"), paste0("y", which(cs$types == "c"))), loading_moderation = "y1")
    nodes <- MoFIA:::.mofia_nodes(11, m$D)
    for (psi in c(0.5, 0)) {
      th <- MoFIA:::.mofia_start(m, cs$link); th[["psi[.rc1]"]] <- psi
      ad <- MoFIA:::.mofia_adapt(th, m, cs$link, nodes, NULL)
      ll <- function(t, engine = "cpp") MoFIA:::.mofia_ll(t, m, cs$link, nodes, scores = TRUE, adapt = ad, engine = engine)
      g <- colSums(attr(ll(th), "scores"))
      expect_equal(g, colSums(attr(ll(th, "R"), "scores")), tolerance = 1e-10)
      for (k in which(m$par$block %in% c("omega0", "omega", "psi"))) {
        h <- 1e-5; e <- replace(numeric(length(th)), k, h)
        fd <- if (psi == 0 && m$par$block[k] == "psi") (-3 * as.numeric(ll(th)) + 4 * as.numeric(ll(th + e)) - as.numeric(ll(th + 2 * e))) / (2 * h)
              else (as.numeric(ll(th + e)) - as.numeric(ll(th - e))) / (2 * h)
        expect_equal(unname(g[k]), fd, tolerance = 1e-5)
      }
    }
  }
})

test_that("a continuous pair: closed form, units, psi = 0 is the model without the pair", {
  types <- c("c", "c", "c", "c", "c"); d <- sim_mixed(types, N = 300, seed = 3)
  f1 <- suppressWarnings(mofia(mk_model(d, types)))
  expect_true(f1$converged); expect_identical(f1$rescor$status, "interior")
  expect_lt(abs(f1$loglik - MoFIA:::.cont_loglik(f1$coefficients, f1$model)), 1e-6)
  # rho is the correlation of the two residuals (closed-form covariance, first case)
  cf <- coef(f1); T1 <- exp(cf[["omega0[y1]"]]); T2 <- exp(cf[["omega0[y2]"]]); psi <- cf[["psi[.rc1]"]]
  ei <- MoFIA:::.engine_inputs(f1$coefficients, f1$model)
  a <- ei$LAM[1, c(1, 2) + 5 * (f1$model$rescor$factor - 1)]
  expect_equal(a[1] * a[2] * psi / sqrt(T1 * T2), f1$rescor$rho, tolerance = 1e-10)
  # the items' units do not change rho, psi or the fit (log-likelihood shifted by the Jacobian)
  d10 <- d; d10$y2 <- 10 * d$y2 + 5
  f10 <- suppressWarnings(mofia(mk_model(d10, types)))
  expect_equal(f10$rescor$rho, f1$rescor$rho, tolerance = 1e-5)
  expect_lt(abs(f10$loglik - (f1$loglik - nrow(d) * log(10))), 1e-6)
  expect_equal(coef(f10)[["omega0[y2]"]], cf[["omega0[y2]"]] + 2 * log(10), tolerance = 1e-5)
  # the opposite sign ends at the bound, with the log-likelihood of the model without the pair
  fn <- suppressWarnings(mofia(mk_model(d, types, sign = -1)))
  f0 <- suppressWarnings(mofia(mofia_model(d, items = paste0("y", 1:5), moderators = "x", continuous = TRUE)))
  expect_identical(fn$rescor$status, "boundary"); expect_lt(abs(fn$loglik - f0$loglik), 1e-6)
})

test_that("a mixed pair takes v from the link at evaluation time; simulation and prediction agree", {
  types <- c("o", "c", "o", "c", "o"); d <- sim_mixed(types, N = 300, seed = 5)
  f <- suppressWarnings(mofia(mk_model(d, types), link = "probit", nq = 11, accuracy = NULL, compute_se = FALSE))
  # a fresh model evaluated with the probit link reproduces the probit fit (the prototype used the logit v here)
  expect_lt(abs(mofia_loglik(mk_model(d, types), f$coefficients, link = "probit", nq = 11) - f$loglik), 1e-6)
  expect_equal(f$rescor$rho, f$coefficients[["psi[.rc1]"]] / (1 + f$coefficients[["psi[.rc1]"]]))
  # the simulated continuous member has total residual variance T, and the predicted category probabilities hold
  th <- f$coefficients; nd <- data.frame(x = rep(0.5, 40000))
  sim <- mofia_simulate(f, newdata = nd, seed = 2)
  eta <- attr(sim, "eta")[, "eta"]
  res2 <- sim$y2 - th[["nu0[y2]"]] - th[["lambda0[y2,eta]"]] * eta
  expect_equal(stats::var(res2), exp(th[["omega0[y2]"]]), tolerance = 0.03)
  # the sign: the continuous member's residual covaries with .rc1 as s sqrt(T / (v + psi)) psi (v = 1, probit); the
  # same parameters simulated with the opposite declared sign give the opposite covariance
  psi <- th[["psi[.rc1]"]]; a2 <- sqrt(exp(th[["omega0[y2]"]]) / (1 + psi))
  rc <- attr(sim, "eta")[, ".rc1"]
  expect_gt(stats::cov(res2, rc), 0); expect_equal(stats::cov(res2, rc), a2 * psi, tolerance = 0.05)
  simn <- mofia_simulate(mk_model(d, types, sign = -1), th, newdata = nd, link = "probit", seed = 2)
  resn <- simn$y2 - th[["nu0[y2]"]] - th[["lambda0[y2,eta]"]] * attr(simn, "eta")[, "eta"]
  expect_lt(stats::cov(resn, attr(simn, "eta")[, ".rc1"]), 0)
  # the categorical member (item i, loading +1 on .rc1 for either sign) rises with .rc1 in both simulations, and its
  # association with the continuous member's residual has the declared sign (re-review R3)
  y1p <- as.numeric(sim$y1); y1n <- as.numeric(simn$y1)
  expect_gt(stats::cov(y1p, rc), 0); expect_gt(stats::cov(y1n, attr(simn, "eta")[, ".rc1"]), 0)
  expect_gt(stats::cov(y1p, res2), 0); expect_lt(stats::cov(y1n, resn), 0)
  expect_equal(stats::cov(resn, attr(simn, "eta")[, ".rc1"]), -a2 * psi, tolerance = 0.05)
  p_sim <- as.numeric(table(factor(sim$y1, levels = 0:3))) / nrow(nd)
  p_pred <- predict(f, newdata = nd[1, , drop = FALSE], type = "prob")$y1[1, ]
  expect_equal(p_sim, unname(p_pred), tolerance = 0.03)
})

test_that("per-person scores at nonzero slopes match an independent Gaussian likelihood (both signs, psi > 0 and 0)", {
  types <- c("c", "c", "c", "c", "c"); d <- sim_mixed(types, N = 60, seed = 11, miss = 0.1)
  for (sg in c(1, -1)) for (psi in c(0.7, 0)) {
    m <- suppressWarnings(mk_model(d, types, sg, resvar_moderation = c("y1", "y2"), loading_moderation = "y1",
                                   threshold_moderation = "y2"))   # few complete quartets at N = 60 with missing values
    th <- stats::setNames(numeric(nrow(m$par)), m$par$name); b <- m$par$block
    th[b == "lambda0"] <- c(1.1, .9, .8, 1, .7); th[b == "omega0"] <- log(c(.5, .6, .4, .45, .5)); th[b == "nu0"] <- .1
    th[b == "lambda1"] <- .2; th[b == "beta"] <- -.15; th[b == "omega"] <- c(.3, -.25); th[b == "gamma"] <- .3
    th[b == "delta"] <- .2; th[b == "psi"] <- psi
    # independent: y_i ~ N(nu + lambda mu, lambda lambda' s^2 + Theta), residual covariance s psi / (1 + psi) sqrt(T1 T2)
    indep <- function(t) {
      g <- function(n) if (n %in% names(t)) t[[n]] else 0
      vapply(seq_len(nrow(d)), function(i) {
        x <- d$x[i]; its <- paste0("y", 1:5); y <- unlist(d[i, its]); o <- !is.na(y)
        lam <- sapply(its, function(j) g(sprintf("lambda0[%s,eta]", j)) + g(sprintf("lambda1[%s,eta,x]", j)) * x)
        mu <- sapply(its, function(j) g(sprintf("nu0[%s]", j)) + g(sprintf("beta[%s,x]", j)) * x) + lam * g("gamma[eta,x]") * x
        Tv <- sapply(its, function(j) exp(g(sprintf("omega0[%s]", j)) + g(sprintf("omega[%s,x]", j)) * x))
        S <- tcrossprod(lam) * exp(g("delta[eta,x]") * x) + diag(Tv)
        S[1, 2] <- S[2, 1] <- S[1, 2] + sg * t[["psi[.rc1]"]] / (1 + t[["psi[.rc1]"]]) * sqrt(Tv[1] * Tv[2])
        r <- (y - mu)[o]; S <- S[o, o, drop = FALSE]
        -0.5 * (sum(o) * log(2 * pi) + as.numeric(determinant(S)$modulus) + sum(r * solve(S, r)))
      }, 1)
    }
    nodes <- MoFIA:::.mofia_nodes(7, m$D); ad <- MoFIA:::.mofia_adapt(th, m, "logit", nodes)
    v <- MoFIA:::.mofia_ll(th, m, "logit", nodes, scores = TRUE, adapt = ad, per_person = TRUE)
    expect_lt(max(abs(as.numeric(v) - indep(th))), 1e-8)
    S <- attr(v, "scores"); h <- 1e-6
    for (k in seq_along(th)) {
      e <- replace(numeric(length(th)), k, h)
      fd <- if (names(th)[k] == "psi[.rc1]" && psi == 0) (indep(th + e) - indep(th)) / h else (indep(th + e) - indep(th - e)) / (2 * h)
      expect_lt(max(abs(S[, k] - fd)), if (names(th)[k] == "psi[.rc1]" && psi == 0) 1e-4 else 1e-6)
    }
  }
})

test_that("a binary-continuous pair: scores are exact (C++ and R engines, also at psi = 0) and fresh evaluations agree", {
  types <- c("o", "c", "o", "c", "o"); d <- sim_mixed(types, N = 200, seed = 13); d$y1 <- as.integer(d$y1 >= 2)
  m <- mk_model(d, types, resvar_moderation = "y2", loading_moderation = "y2")
  for (link in c("logit", "probit")) for (psi in c(0.6, 0)) {
    th <- MoFIA:::.mofia_start(m, link); th[["psi[.rc1]"]] <- psi; th[grepl("^omega\\[|^lambda1", names(th))] <- 0.2
    nodes <- MoFIA:::.mofia_nodes(15, m$D); ad <- MoFIA:::.mofia_adapt(th, m, link, nodes)
    ll <- function(t, engine = "cpp") MoFIA:::.mofia_ll(t, m, link, nodes, scores = TRUE, adapt = ad, engine = engine)
    g <- colSums(attr(ll(th), "scores"))
    expect_lt(max(abs(g - colSums(attr(ll(th, "R"), "scores")))), 1e-8)
    for (k in which(m$par$block %in% c("omega0", "omega", "lambda1", "psi"))) {
      h <- 1e-5; e <- replace(numeric(length(th)), k, h)
      fd <- if (psi == 0 && m$par$block[k] == "psi") (-3 * as.numeric(ll(th)) + 4 * as.numeric(ll(th + e)) - as.numeric(ll(th + 2 * e))) / (2 * h)
            else (as.numeric(ll(th + e)) - as.numeric(ll(th - e))) / (2 * h)
      expect_lt(abs(unname(g[k]) - fd), 1e-4)
    }
  }
  f <- suppressWarnings(mofia(m, link = "probit", nq = 15, accuracy = NULL))
  expect_true(f$converged)
  expect_lt(abs(mofia_loglik(mk_model(d, types, resvar_moderation = "y2", loading_moderation = "y2"), coef(f), link = "probit", nq = 15) - f$loglik), 1e-6)
})

test_that("two factors: a continuous pair on one factor matches the closed form and lavaan", {
  set.seed(21); n <- 400; F <- matrix(stats::rnorm(2 * n), n) %*% chol(matrix(c(1, .4, .4, 1), 2)); r <- stats::rnorm(n)
  d <- data.frame(y1 = .8 * F[, 1] + .5 * r + stats::rnorm(n, 0, .5), y2 = .7 * F[, 1] + .5 * r + stats::rnorm(n, 0, .5),
                  y3 = .8 * F[, 1] + stats::rnorm(n, 0, .6), y4 = .6 * F[, 1] + stats::rnorm(n, 0, .6),
                  y5 = .8 * F[, 2] + stats::rnorm(n, 0, .6), y6 = .7 * F[, 2] + stats::rnorm(n, 0, .6), y7 = .6 * F[, 2] + stats::rnorm(n, 0, .6))
  m <- mofia_model(d, loadings = list(f1 = paste0("y", 1:4), f2 = paste0("y", 5:7)), continuous = TRUE,
                   rescor = list(items = c("y1", "y2"), sign = 1))
  f <- mofia(m)
  expect_true(f$converged); expect_identical(f$rescor$status, "interior")
  expect_lt(abs(f$loglik - MoFIA:::.cont_loglik(f$coefficients, f$model)), 1e-6)
  skip_if_not_installed("lavaan")
  L <- lavaan::sem("f1 =~ y1 + y2 + y3 + y4\nf2 =~ y5 + y6 + y7\ny1 ~~ y2", data = d, std.lv = TRUE, meanstructure = TRUE)
  expect_lt(abs(f$loglik - unname(lavaan::fitMeasures(L, "logl"))), 1e-4)
  ss <- lavaan::standardizedSolution(L); k <- ss$lhs == "y1" & ss$op == "~~" & ss$rhs == "y2"
  expect_lt(abs(f$rescor$rho - ss$est.std[k]), 1e-3)
})
