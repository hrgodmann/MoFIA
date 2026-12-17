# Factor scores: EAP (default) and Warm's weighted likelihood estimates (WLE; Bartlett scores with only continuous
# items), checked against mirt and against an independently specified WLE equation.

skip_extended_on_cran()                 # see helper-extended.R

# category probabilities of a graded item and their first two derivatives in eta, in closed form (checked against
# numerical derivatives below): P(Y > k) = 1 - F(t_k), t_k = tau_k - shift - lam eta, has derivative lam f(t_k) and
# second derivative -lam^2 f'(t_k)
cat_probs <- function(eta, p, link) {
  Fn <- if (link == "logit") stats::plogis else stats::pnorm
  f <- if (link == "logit") stats::dlogis else stats::dnorm
  f1 <- if (link == "logit") function(t) stats::dlogis(t) * (1 - 2 * stats::plogis(t)) else function(t) -t * stats::dnorm(t)
  t <- p$tau - p$shift - p$lam * eta
  list(P = -diff(c(1, 1 - Fn(t), 0)), d1 = -diff(c(0, p$lam * f(t), 0)), d2 = -diff(c(0, -p$lam^2 * f1(t), 0)))
}

# an independent WLE: the person's item parameters by hand from the coefficients and model$X, category probabilities
# and their derivatives from cat_probs(), Warm's equation l' + J / (2 I) = 0 solved by uniroot
wle_reference <- function(fit, i, near) {
  cf <- coef(fit); m <- fit$model; x <- m$X[i, ]; y <- unname(m$Y[i, ])
  pick <- function(pat) cf[grep(pat, names(cf))]
  at_x <- function(v) sum(v * x[sub(".*,([^,]+)\\]$", "\\1", names(v))])
  pars <- lapply(m$items, function(it) {
    om0 <- pick(sprintf("^omega0\\[%s\\]", it))
    list(lam = unname(pick(sprintf("^lambda0\\[%s,", it))) + at_x(pick(sprintf("^lambda1\\[%s,", it))),
         shift = at_x(pick(sprintf("^beta\\[%s,", it))) + sum(pick(sprintf("^nu0\\[%s\\]", it))),
         tau = unname(pick(sprintf("^tau\\[%s,", it))),
         rv = if (length(om0)) exp(unname(om0) + at_x(pick(sprintf("^omega\\[%s,", it)))) else NA_real_)
  })
  parts <- function(eta) {
    s <- I <- J <- 0
    for (j in seq_along(pars)) {
      p <- pars[[j]]; if (is.na(y[j])) next
      if (m$cont[j]) {
        s <- s + p$lam * (y[j] - p$shift - p$lam * eta) / p$rv; I <- I + p$lam^2 / p$rv; next
      }
      cp <- cat_probs(eta, p, fit$link); P <- cp$P; d1 <- cp$d1; d2 <- cp$d2
      s <- s + d1[y[j] + 1] / P[y[j] + 1]; I <- I + sum(d1^2 / P); J <- J + sum(d1 * d2 / P)
    }
    c(h = s + J / (2 * I), I = I)
  }
  r <- stats::uniroot(function(e) parts(e)[["h"]], near + c(-1, 1), tol = 1e-12, extendInt = "downX")$root
  c(est = r, se = 1 / sqrt(parts(r)[["I"]]))
}

ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession", "Sorcery", "HauntedPlaces")

test_that("WLE scores equal mirt's for a graded and a 2PL model at the same parameters", {
  skip_on_cran()
  skip_if_not_installed("mirt")
  data(parabelief, package = "MoFIA")
  at_mofia <- function(fit, dat, itemtype) {            # mirt with MoFIA's estimates: a1 = lambda, d_k = -tau_k
    cf <- coef(fit); sv <- mirt::mirt(dat, 1, itemtype = itemtype, pars = "values")
    for (it in names(dat)) {
      tau <- cf[grep(sprintf("^tau\\[%s,", it), names(cf))]
      sv$value[sv$item == it & sv$name == "a1"] <- cf[[sprintf("lambda0[%s,eta]", it)]]
      for (k in seq_along(tau))
        sv$value[sv$item == it & sv$name == (if (itemtype == "2PL") "d" else paste0("d", k))] <- -tau[[k]]
    }
    sv$est <- FALSE
    mirt::mirt(dat, 1, itemtype = itemtype, pars = sv, TOL = NaN, verbose = FALSE)
  }
  d5 <- parabelief[, ub]; d2 <- as.data.frame(lapply(d5, function(v) as.integer(v >= 2)))
  for (k in list(list(d5, "graded"), list(d2, "2PL"))) {
    fit <- mofia(mofia_model(k[[1]], items = ub)); mm <- at_mofia(fit, k[[1]], k[[2]])
    expect_equal(as.numeric(mirt::extract.mirt(mm, "logLik")), fit$loglik, tolerance = 1e-5)   # the same model
    ref <- mirt::fscores(mm, method = "WLE", full.scores = TRUE)[, 1]
    expect_equal(mofia_scores(fit, method = "WLE")$eta, unname(ref), tolerance = 1e-5)
  }
})

test_that("the WLE reference's closed-form category derivatives agree with numerical ones", {
  skip_if_not_installed("numDeriv")
  p <- list(tau = c(-1, 0.4, 2), shift = 0.3, lam = 1.7)
  for (link in c("logit", "probit")) for (eta in c(-1.2, 0.5)) {
    cp <- cat_probs(eta, p, link)
    expect_equal(cp$d1, numDeriv::jacobian(function(e) cat_probs(e, p, link)$P, eta)[, 1], tolerance = 1e-6)
    expect_equal(cp$d2, numDeriv::jacobian(function(e) cat_probs(e, p, link)$d1, eta)[, 1], tolerance = 1e-6)
  }
})

test_that("WLE scores solve Warm's equation at each person's moderated item parameters (logit, probit, mixed)", {
  skip_on_cran()                                     # about 8 s
  data(parabelief, package = "MoFIA")
  m <- mofia_model(parabelief, items = ub, moderators = c("Age", "Male"), threshold_moderation = ub[c(2, 4)],
                   loading_moderation = ub[c(3, 5)])
  set.seed(7); pm <- parabelief; pm$c1 <- as.numeric(scale(rowSums(parabelief[, ub]))) + stats::rnorm(600, 0, 0.6)
  mx <- mofia_model(pm, items = c(ub[1:4], "c1"), continuous = "c1", moderators = "Age", resvar_moderation = "c1",
                    threshold_moderation = ub[2])
  for (f in list(mofia(m), mofia(m, link = "probit"), mofia(mx))) {
    w <- mofia_scores(f, method = "WLE")
    for (i in c(1, 17, 230, 455)) {                     # (row 1 answers 1 to every item)
      ref <- wle_reference(f, i, w[i, 1])
      # the reference's derivatives are exact, so only root finding and rounding separate the two
      expect_lt(abs(w[i, 1] - ref[["est"]]), 1e-8); expect_lt(abs(w[i, 2] - ref[["se"]]), 1e-8)
    }
  }
})

test_that("with only continuous items the WLE is the Bartlett score", {
  set.seed(3); n <- 300; x <- stats::rnorm(n); eta <- 0.4 * x + stats::rnorm(n)
  d <- data.frame(x = x, sapply(1:4, function(j) (0.8 + 0.1 * j + 0.2 * x * (j == 2)) * eta + 0.3 * x * (j == 4) +
                                  stats::rnorm(n, 0, sqrt(exp(-0.5 + 0.3 * x * (j == 3))))))
  names(d)[-1] <- paste0("y", 1:4)
  f <- mofia(mofia_model(d, items = paste0("y", 1:4), continuous = paste0("y", 1:4), moderators = "x",
                         loading_moderation = "y2", threshold_moderation = "y4", resvar_moderation = "y3"))
  w <- mofia_scores(f, method = "WLE")
  ei <- MoFIA:::.engine_inputs(coef(f), f$model); Y <- f$model$Y
  lam <- ei$LAM; prec <- lam^2 / ei$RV
  expect_equal(w$eta, unname(rowSums(lam * (Y - ei$NU) / ei$RV) / rowSums(prec)), tolerance = 1e-12)
  expect_equal(w$eta_sd, unname(1 / sqrt(rowSums(prec))), tolerance = 1e-12)
})

test_that("WLE scores are finite for the lowest answer to every item; EAP stays the default", {
  data(parabelief, package = "MoFIA")
  fit <- mofia(mofia_model(parabelief, items = ub)); w <- mofia_scores(fit, method = "WLE")
  low <- rowSums(parabelief[, ub] == 1) == 6
  expect_gt(sum(low), 100)
  expect_true(all(is.finite(w$eta[low]))); expect_lt(max(w$eta[low]), min(w$eta[!low]))  # the lowest scores
  expect_length(unique(round(w$eta[low], 10)), 1)                                     # same responses, same score
  expect_identical(mofia_scores(fit), mofia_scores(fit, method = "EAP"))
  expect_identical(predict(fit, type = "scores", method = "WLE"), w)
  expect_identical(attr(w, "row_index"), attr(mofia_scores(fit), "row_index"))
})

test_that("WLE scores: one score per factor with simple structure; errors otherwise; no item on a factor gives NA", {
  skip_on_cran()                                     # about 70 s
  data(parabelief, package = "MoFIA")
  d <- parabelief[, ub]; d[5, ub[4:6]] <- NA
  two <- mofia(mofia_model(d, loadings = "A =~ SpiritsGhosts + GnomesElves + Aliens
                                          B =~ DevilPossession + Sorcery + HauntedPlaces"))
  expect_silent(w <- mofia_scores(two, method = "WLE"))
  expect_named(w, c("A", "B", "A_sd", "B_sd"))
  expect_true(is.finite(w$A[5])); expect_true(is.na(w$B[5])); expect_true(is.na(w$B_sd[5]))
  expect_null(attr(w, "cov"))
  cross <- mofia(mofia_model(d, loadings = "A =~ SpiritsGhosts + GnomesElves + Aliens + Sorcery
                                            B =~ DevilPossession + Sorcery + HauntedPlaces"))
  expect_error(mofia_scores(cross, method = "WLE"), "Sorcery loads on several")
  d2 <- as.data.frame(lapply(parabelief[, ub], function(v) as.integer(v >= 2)))
  rc <- mofia(mofia_model(d2, items = ub, rescor = list(items = ub[1:2])))
  expect_error(mofia_scores(rc, method = "WLE"), "residual correlation")
  expect_error(mofia_scores(rc, method = "ML"), "should be one of")
})
