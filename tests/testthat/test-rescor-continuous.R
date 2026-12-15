# Residual correlations with a continuous member (continuous-continuous and mixed pairs): the continuous member keeps
# its total residual variance T as the parameter and loads on the residual factor with s sqrt(T / (v + psi)), so that
# rho = s psi / (v + psi) for every kind of pair (see .rescor_member).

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
  expect_equal(f1$loglik, MoFIA:::.cont_loglik(f1$coefficients, f1$model), tolerance = 1e-8)
  # rho is the correlation of the two residuals (closed-form covariance, first case)
  cf <- coef(f1); T1 <- exp(cf[["omega0[y1]"]]); T2 <- exp(cf[["omega0[y2]"]]); psi <- cf[["psi[.rc1]"]]
  ei <- MoFIA:::.engine_inputs(f1$coefficients, f1$model)
  a <- ei$LAM[1, c(1, 2) + 5 * (f1$model$rescor$factor - 1)]
  expect_equal(a[1] * a[2] * psi / sqrt(T1 * T2), f1$rescor$rho, tolerance = 1e-10)
  # the items' units do not change rho, psi or the fit (log-likelihood shifted by the Jacobian)
  d10 <- d; d10$y2 <- 10 * d$y2 + 5
  f10 <- suppressWarnings(mofia(mk_model(d10, types)))
  expect_equal(f10$rescor$rho, f1$rescor$rho, tolerance = 1e-5)
  expect_equal(f10$loglik, f1$loglik - nrow(d) * log(10), tolerance = 1e-6)
  expect_equal(coef(f10)[["omega0[y2]"]], cf[["omega0[y2]"]] + 2 * log(10), tolerance = 1e-5)
  # the opposite sign ends at the bound, with the log-likelihood of the model without the pair
  fn <- suppressWarnings(mofia(mk_model(d, types, sign = -1)))
  f0 <- suppressWarnings(mofia(mofia_model(d, items = paste0("y", 1:5), moderators = "x", continuous = TRUE)))
  expect_identical(fn$rescor$status, "boundary"); expect_equal(fn$loglik, f0$loglik, tolerance = 1e-6)
})

test_that("a mixed pair takes v from the link at evaluation time; simulation and prediction agree", {
  types <- c("o", "c", "o", "c", "o"); d <- sim_mixed(types, N = 300, seed = 5)
  f <- suppressWarnings(mofia(mk_model(d, types), link = "probit", nq = 11, accuracy = NULL, compute_se = FALSE))
  # a fresh model evaluated with the probit link reproduces the probit fit (the prototype used the logit v here)
  expect_equal(mofia_loglik(mk_model(d, types), f$coefficients, link = "probit", nq = 11), f$loglik, tolerance = 1e-6)
  expect_equal(f$rescor$rho, f$coefficients[["psi[.rc1]"]] / (1 + f$coefficients[["psi[.rc1]"]]))
  # the simulated continuous member has total residual variance T, and the predicted category probabilities hold
  th <- f$coefficients; nd <- data.frame(x = rep(0.5, 40000))
  sim <- mofia_simulate(f, newdata = nd, seed = 2)
  eta <- attr(sim, "eta")[, "eta"]
  res2 <- sim$y2 - th[["nu0[y2]"]] - th[["lambda0[y2,eta]"]] * eta
  expect_equal(stats::var(res2), exp(th[["omega0[y2]"]]), tolerance = 0.03)
  p_sim <- as.numeric(table(factor(sim$y1, levels = 0:3))) / nrow(nd)
  p_pred <- predict(f, newdata = nd[1, , drop = FALSE], type = "prob")$y1[1, ]
  expect_equal(p_sim, unname(p_pred), tolerance = 0.03)
})
