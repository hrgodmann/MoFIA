# At fixed parameter values the reference cutpoints can be written down directly.
# y1 varies in location, spacing and loading, y2 in spacing alone. y3 is binary,
# y4 is continuous. All moderator values are already on the design scale.
spacing_postfit <- function(form, link) {
  set.seed(682)
  d <- data.frame(x = seq(-1, 1, length.out = 60), g = rep(0:1, 30),
                  y1 = sample(rep(1:4, 15)), y2 = sample(rep(1:3, 20)),
                  y3 = sample(rep(0:1, 30)), y4 = rnorm(60, sd = 0.6))
  d$y1[4] <- d$y2[11] <- NA
  m <- mofia_model(d, items = paste0("y", 1:4), continuous = "y4", moderators = ~ x + g,
                   threshold_moderation = list(y1 = "x"), loading_moderation = list(y1 = "g"),
                   threshold_spacing = form, spacing_moderation = list(y1 = c("x", "g"), y2 = "x"))
  th <- stats::setNames(numeric(nrow(m$par)), m$par$name)
  th[m$par$block == "tau"] <- c(-1.2, -0.1, 0.8, -0.6, 0.8, 0.2)
  th[m$par$block == "lambda0"] <- c(0.9, 0.8, 0.7, 1)
  th[c("beta[y1,x]", "lambda1[y1,eta,g]", "gamma[eta,x]", "delta[eta,g]")] <- c(0.35, 0.15, 0.15, 0.1)
  th[c("nu0[y4]", "omega0[y4]")] <- c(-0.3, log(0.64))
  th[c("gap[y1,2,x]", "gap[y1,3,x]", "gap[y1,2,g]", "gap[y1,3,g]", "gap[y2,2,x]")] <-
    c(0.3, -0.2, -0.1, 0.16, -0.25)
  stopifnot(identical(names(th), m$par$name))
  structure(list(model = m, coefficients = th, link = link, nq = 61L), class = "mofia")
}

# Effective cutpoints include the downward common shift in this reference.
spacing_reference <- function(form, x, g) {
  spacing <- if (form == "linear") function(b, v) b + v else function(b, v) b * exp(v)
  a <- spacing(1.1, 0.3 * x - 0.1 * g)
  b <- spacing(0.9, -0.2 * x + 0.16 * g)
  c1 <- -0.5 / 3 - 0.35 * x
  list(c1 + c(-2 * a - b, a - b, a + 2 * b) / 3,
       0.1 + c(-0.5, 0.5) * spacing(1.4, -0.25 * x), 0.2)
}

test_that("probabilities and expected responses integrate item-specific cutpoints at each new profile", {
  for (form in c("linear", "loglinear")) for (link in c("logit", "probit")) {
    f <- spacing_postfit(form, link)
    F <- if (link == "logit") plogis else pnorm
    nd <- data.frame(x = c(0.4, -1, 1, 0.4), g = c(1, 0, 0, 1))
    pred <- predict(f, nd, type = "prob")
    e <- predict(f, nd)
    expect_named(pred, c("y1", "y2", "y3"))
    for (i in seq_len(nrow(nd))) {
      x <- nd$x[i]; g <- nd$g[i]; cuts <- spacing_reference(form, x, g)
      for (j in 1:3) {
        loading <- c(0.9 + 0.15 * g, 0.8, 0.7)[j]
        cdf <- vapply(cuts[[j]], function(t)
          integrate(function(z) F(t - loading * (0.15 * x + exp(0.05 * g) * z)) * dnorm(z),
                    -Inf, Inf, rel.tol = 1e-11)$value, 1)
        p <- diff(c(0, cdf, 1))
        expect_equal(unname(pred[[j]][i, ]), p, tolerance = 1e-9)
        expect_equal(unname(e[i, j]), sum(p * f$model$levels[[j]]), tolerance = 1e-9)
      }
    }
    expect_equal(unname(e[, 4]), -0.3 + 0.15 * nd$x)
    expect_equal(unname(predict(f, nd[1, ], type = "prob")$y1[1, ]), unname(pred$y1[1, ]))
    expect_equal(fitted(f), predict(f, as.data.frame(f$model$X)), ignore_attr = TRUE)
  }
})

test_that("simulation applies the correct cutpoints to the same latent draws and item errors", {
  for (form in c("linear", "loglinear")) for (link in c("logit", "probit")) {
    f <- spacing_postfit(form, link)
    nd <- data.frame(x = seq(-1, 1, length.out = 200), g = rep(0:1, 100))
    sim <- mofia_simulate(f, newdata = nd, seed = 814)
    expect_equal(sim, mofia_simulate(f, X = nd, seed = 814), ignore_attr = TRUE)
    expect_silent(empty <- mofia_simulate(f, newdata = nd[0, ], seed = 814))
    expect_equal(nrow(empty), 0L)
    set.seed(814)
    n <- nrow(nd)
    eta <- 0.15 * nd$x + exp(0.05 * nd$g) * rnorm(n)
    expect_equal(unname(attr(sim, "eta")[, 1]), eta)
    error <- if (link == "logit") rlogis else rnorm
    for (j in 1:3) {
      response <- list(0.9 + 0.15 * nd$g, 0.8, 0.7)[[j]] * eta + error(n)
      y <- vapply(seq_len(n), function(i) {
        t <- spacing_reference(form, nd$x[i], nd$g[i])[[j]]
        findInterval(response[i], t, left.open = TRUE) + (j < 3)
      }, 1)
      expect_equal(sim[[paste0("y", j)]], y)
    }
    expect_equal(sim$y4, -0.3 + eta + rnorm(n, sd = 0.8))
  }
})

test_that("EAP and WLE use the correct cutpoints with missing, ordinal, binary and continuous responses", {
  for (form in c("linear", "loglinear")) for (link in c("logit", "probit")) {
    f <- spacing_postfit(form, link); m <- f$model
    nodes <- MoFIA:::.mofia_nodes(f$nq, m$D)
    f$adapt <- MoFIA:::.mofia_adapt(coef(f), m, link, nodes)
    eap <- mofia_scores(f); wle <- mofia_scores(f, "WLE")
    F <- if (link == "logit") plogis else pnorm
    for (i in c(1, 4, 11, 60)) {
      x <- m$X[i, "x"]; g <- m$X[i, "g"]; y <- unname(m$Y[i, ])
      cuts <- spacing_reference(form, x, g)
      lam <- c(0.9 + 0.15 * g, 0.8, 0.7)
      observed <- which(!is.na(y[1:3]))
      # Independent posterior integration on a dense grid.
      eta <- seq(-10, 10, by = 0.005)
      p <- dnorm(eta, 0.15 * x, exp(0.05 * g)) * dnorm(y[4], eta - 0.3, 0.8)
      for (j in observed) {
        t <- c(-Inf, cuts[[j]], Inf)
        p <- p * (F(t[y[j] + 2] - lam[j] * eta) - F(t[y[j] + 1] - lam[j] * eta))
      }
      p <- p / sum(p); mu <- sum(eta * p)
      expect_equal(eap$eta[i], mu, tolerance = 1e-8)
      expect_equal(eap$eta_sd[i], sqrt(sum((eta - mu)^2 * p)), tolerance = 1e-8)
      # Check Warm's equation and its SE using numerical probability derivatives.
      e <- wle$eta[i]; h <- 1e-4; s <- (y[4] + 0.3 - e) / 0.64; I <- 1 / 0.64; J <- 0
      for (j in observed) {
        prob <- function(z) diff(c(0, F(cuts[[j]] - lam[j] * z), 1))
        p <- prob(e); d <- (prob(e + h) - prob(e - h)) / (2 * h)
        d2 <- (prob(e + h) + prob(e - h) - 2 * p) / h^2
        s <- s + d[y[j] + 1] / p[y[j] + 1]; I <- I + sum(d^2 / p); J <- J + sum(d * d2 / p)
      }
      expect_lt(abs(s + J / (2 * I)), 1e-6)
      expect_equal(wle$eta_sd[i], 1 / sqrt(I), tolerance = 1e-8)
    }
  }
})

test_that("item curves include spacing-only items and refuse invalid cutpoints before plotting", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (form in c("linear", "loglinear")) {
    f <- spacing_postfit(form, "logit")
    curves <- plot(f, "items", moderator = "x", values = c(-1, 1), at = list(g = 1))
    expect_setequal(unique(curves$item), c("y1", "y2"))
    for (v in c(-1, 1)) for (j in 1:2) {
      t <- spacing_reference(form, v, 1)[[j]]
      expected <- 1 + sum(plogis(c(1.05, 0.8)[j] * 0.5 - t))
      expect_equal(curves$expected[curves$item == paste0("y", j) & curves$value == v &
                                    abs(curves$eta - 0.5) < 1e-12], expected)
    }
    bad <- data.frame(x = c(0, if (form == "linear") -5 else 1e5), g = 0)
    expect_error(predict(f, bad, type = "prob"), "y1")
    expect_error(mofia_simulate(f, newdata = bad), "y1")
    expect_error(plot(f, "items", moderator = "x", values = bad$x), "y1")
  }
})

test_that("summaries label each spacing and its scale", {
  for (form in c("linear", "loglinear")) {
    f <- spacing_postfit(form, "logit")
    f$npar <- length(coef(f)); f$nobs <- f$model$N; f$loglik <- -100; f$newton_decrement <- NA_real_
    f$converged <- TRUE
    label <- if (form == "linear") "y1|t2-t1" else "log(y1|t2-t1)"
    expect_output(print(summary(f)), paste(label, "~"), fixed = TRUE)
    td <- MoFIA:::tidy.mofia(f)
    expect_identical(td$label[td$term == "gap[y1,2,x]"], paste(label, "~ x"))
    expect_identical(MoFIA:::.resolve_params(f$model, paste(label, "~ x")), "gap[y1,2,x]")
  }
})
