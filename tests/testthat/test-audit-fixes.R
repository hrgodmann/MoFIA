# Fixes from the audit of 11 December 2026 (batch A): start thresholds (C3), continuous items in their own units (C4),
# input checks (C5, U1), separation in summary/tidy/confint (S6), the scaled difference test far from the null (S3)
# and smaller points (C8).

cont_units <- function(a, s, N = 300, seed = 7) {
  set.seed(seed); eta <- stats::rnorm(N); x <- stats::rnorm(N)
  z <- scale(sapply(1:4, function(j) .7 * eta + stats::rnorm(N, sd = .7)))
  d <- as.data.frame(a + s * z); names(d) <- paste0("y", 1:4); d$x <- x
  d
}

test_that("two rare outermost categories get strictly increasing start thresholds, and the model is fitted (C3)", {
  set.seed(41); N <- 2000; e <- stats::rnorm(N); d <- data.frame(row.names = seq_len(N))
  for (j in 1:4) d[[paste0("y", j)]] <- findInterval(1.2 * e + stats::rlogis(N), c(-1, 0, 1))
  top <- order(1.2 * e + stats::rlogis(N), decreasing = TRUE); d$y1[top[1]] <- 5L; d$y1[top[2]] <- 4L
  m <- suppressWarnings(mofia_model(d, items = names(d)))          # sparse categories warn
  st <- MoFIA:::.mofia_start(m, "logit")
  for (j in names(d)) expect_false(is.unsorted(st[grep(sprintf("^tau\\[%s,", j), names(st))], strictly = TRUE))
  f <- suppressWarnings(mofia(m))
  expect_true(f$converged); expect_identical(f$status, "ok")
})

test_that("continuous items in large or small units converge to the same solution (C4)", {
  ref <- mofia(mofia_model(cont_units(0, 1), items = paste0("y", 1:4), moderators = "x", continuous = paste0("y", 1:4),
                           threshold_moderation = "y4", loading_moderation = "y4"))
  expect_true(ref$converged)
  for (u in list(c(600, 150), c(40000, 15000), c(0, 1e-3))) {
    d <- cont_units(u[1], u[2])
    f <- mofia(mofia_model(d, items = paste0("y", 1:4), moderators = "x", continuous = paste0("y", 1:4),
                           threshold_moderation = "y4", loading_moderation = "y4"))
    expect_true(f$converged); expect_identical(f$status, "ok"); expect_lt(f$newton_decrement, 1e-6)
    # the same model in other units: log-likelihood up to the Jacobian, estimates and standard errors rescaled
    expect_equal(f$loglik + 4 * nrow(d) * log(u[2]), ref$loglik, tolerance = 1e-8)
    cf <- coef(f); k <- grepl("^(nu0|lambda0|lambda1|beta)\\[", names(cf))
    back <- cf; back[k] <- cf[k] / u[2]; back[grepl("^nu0", names(cf))] <- (cf[grepl("^nu0", names(cf))] - u[1]) / u[2]
    back[grepl("^omega0", names(cf))] <- cf[grepl("^omega0", names(cf))] - 2 * log(u[2])
    expect_equal(back, coef(ref), tolerance = 1e-6)
    se <- sqrt(diag(vcov(f))); se[k] <- se[k] / u[2]
    expect_equal(se, sqrt(diag(vcov(ref))), tolerance = 1e-4)
  }
  # the log-likelihoods recorded on the way are in the items' own units as well
  d <- cont_units(600, 150)
  f <- mofia(mofia_model(d, items = paste0("y", 1:4), continuous = paste0("y", 1:4)), starts = 2)
  expect_equal(max(f$starts$logLik, na.rm = TRUE), f$loglik, tolerance = 1e-8)
})

test_that("a continuous marker rescales its factor: the estimates are those of the model in the original units (C4)", {
  fz <- mofia(mofia_model(cont_units(0, 1), items = paste0("y", 1:4), moderators = "x", continuous = paste0("y", 1:4),
                          identification = "marker"))
  fr <- mofia(mofia_model(cont_units(600, 150), items = paste0("y", 1:4), moderators = "x",
                          continuous = paste0("y", 1:4), identification = "marker"))
  expect_true(fr$converged)
  expect_equal(coef(fr)[["delta0[eta]"]] - 2 * log(150), coef(fz)[["delta0[eta]"]], tolerance = 1e-6)
  expect_equal(coef(fr)[["gamma[eta,x]"]] / 150, coef(fz)[["gamma[eta,x]"]], tolerance = 1e-6)
  expect_equal(coef(fr)[["lambda0[y2,eta]"]], coef(fz)[["lambda0[y2,eta]"]], tolerance = 1e-6)
  # with a user-supplied start in the original units
  f2 <- mofia(fr$model, start = coef(fr))
  expect_equal(coef(f2), coef(fr), tolerance = 1e-6)
})

test_that("items with infinite values, constant continuous items and non-numeric columns are refused by name (C5, U1)", {
  d <- cont_units(0, 1); it <- paste0("y", 1:4)
  d1 <- d; d1$y2[3] <- Inf
  expect_error(mofia_model(d1, items = it, continuous = it), "Items with infinite values: y2")
  d1 <- d; d1$y3 <- 2
  expect_error(mofia_model(d1, items = it, continuous = it), "Continuous item y3 has fewer than 2 distinct observed values")
  d1 <- d; d1$y3 <- NA_real_; d1$y3[1] <- 1
  expect_error(mofia_model(d1, items = it, continuous = it), "Continuous item y3 has fewer than 2")
  dc <- as.data.frame(lapply(d[it], function(y) findInterval(y, c(-1, 0, 1))))
  d1 <- dc; d1$y1[2] <- -Inf
  expect_error(mofia_model(d1, items = it), "Items with infinite values: y1")
  d1 <- dc; d1$y1 <- as.character(d1$y1); d1$y2 <- factor(d1$y2)
  expect_error(mofia_model(d1, items = it), "not: y1 \\(character\\), y2 \\(factor\\)")
})

test_that("ordered factors are categorical items, by the order of their levels (U1)", {
  d <- cont_units(0, 1); it <- paste0("y", 1:4)
  dc <- as.data.frame(lapply(d[it], function(y) findInterval(y, c(-1, 0, 1))))
  d1 <- dc; d1$y1 <- factor(c("none", "some", "much", "all")[d1$y1 + 1], levels = c("none", "some", "much", "all"),
                            ordered = TRUE)
  f1 <- mofia(mofia_model(d1, items = it)); f0 <- mofia(mofia_model(dc, items = it))
  expect_equal(f1$loglik, f0$loglik, tolerance = 1e-10)
  expect_equal(unname(coef(f1)), unname(coef(f0)), tolerance = 1e-8)
  expect_error(mofia_model(d1, items = it, continuous = "y1"), "Continuous items cannot be ordered factors: y1")
})

test_that("summary(), tidy() and confint() show no inference for parameters with separation (S6)", {
  set.seed(3); n <- 600; eta <- stats::rnorm(n); z <- rep(0:1, each = n / 2)
  d <- data.frame(z = z, sapply(1:4, function(j) stats::rbinom(n, 1, stats::plogis(1.5 * eta))))
  names(d) <- c("z", paste0("y", 1:4)); d$y4[z == 1] <- 0                # all responses of group 1 in one category
  f <- suppressWarnings(mofia(mofia_model(d, items = paste0("y", 1:4), moderators = "z", threshold_moderation = "y4")))
  expect_identical(f$separation$parameters, "beta[y4,z]")
  s <- summary(f)$coefficients
  expect_true(all(is.na(unlist(s["beta[y4,z]", c("se", "z", "p")]))))
  expect_false(anyNA(s["tau[y4,1]", c("se", "z", "p")]))
  expect_output(print(summary(f)), "Separation: beta\\[y4,z\\] has no finite estimate")
  expect_false(any(grepl("non-positive variance estimates", utils::capture.output(print(summary(f))))))
  ci <- suppressWarnings(confint(f))
  expect_true(all(is.na(ci["beta[y4,z]", ]))); expect_false(anyNA(ci["tau[y4,1]", ]))
  if (requireNamespace("generics", quietly = TRUE)) {
    td <- suppressWarnings(generics::tidy(f, conf.int = TRUE)); r <- td[td$term == "beta[y4,z]", ]
    expect_true(all(is.na(unlist(r[c("std.error", "statistic", "p.value", "conf.low", "conf.high")]))))
  }
})

test_that("a scaled difference test with a small or negative scaling cd gives the unscaled test as well (S3)", {
  note <- MoFIA:::.cd_note
  expect_null(note(10, 2, 1.1, 1.2, 1.3))                                # ordinary
  expect_match(note(324.8, 2, 1.05, 1.15, .088), "far below .*inflated.*LR = 324.80, df = 2, p < 1e-4")
  expect_match(note(273, 1, 1.2, 1.4, -1.84), "-1.840\\) is not positive.*not defined.*LR = 273.00, df = 1")
  expect_match(note(3, 1, 1.2, 1.4, NaN), "not finite.*p = 0.0833")
  x <- structure(data.frame(test = "Satorra-Bentler (2001)", LR = 273, df = 1, c0 = 1.2, c1 = 1.4, cd = -1.84,
                            statistic = 273 / -1.84, p_value = NA_real_), class = c("mofia_lrt", "data.frame"))
  out <- utils::capture.output(print(x))
  expect_true(any(grepl("unscaled likelihood-ratio test gives LR = 273.00", out)))
  expect_true(any(grepl("sb2010 = TRUE", out)))
})

test_that("anova() names the unscaled test when the restricted model fits much worse (S3)", {
  skip_on_cran()                                     # a few seconds
  set.seed(5); n <- 800; eta <- stats::rnorm(n); z <- rep(0:1, each = n / 2)
  d <- data.frame(z = z, sapply(1:5, function(j) findInterval(1.3 * eta + stats::rlogis(n) - (j == 5) * 4 * z,
                                                              c(-1, 1))))
  names(d) <- c("z", paste0("y", 1:5))
  scalar <- mofia(mofia_model(d, items = paste0("y", 1:5), moderators = "z"))
  dif <- mofia(mofia_model(d, items = paste0("y", 1:5), moderators = "z", threshold_moderation = "y5"))
  a <- anova(scalar, dif); tst <- mofia_lrt(scalar, dif)
  has_note <- !is.null(MoFIA:::.cd_note(tst$LR, tst$df, tst$c0, tst$c1, tst$cd))
  expect_identical(any(grepl("^Note \\('scalar' vs 'dif'\\)", attr(a, "heading"))), has_note)
})

test_that("smaller points: zero-row predictions, unknown 'at', check_nested = FALSE, the seed, few cases (C8)", {
  data(parabelief, package = "MoFIA")
  ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession")
  fit <- mofia(mofia_model(parabelief, items = ub, moderators = "Male", threshold_moderation = "DevilPossession"))
  p <- predict(fit, newdata = data.frame(Male = numeric(0)))
  expect_identical(dim(p), c(0L, 4L)); expect_identical(colnames(p), ub)
  pp <- predict(fit, newdata = data.frame(Male = numeric(0)), type = "prob")
  expect_identical(names(pp), ub); expect_identical(nrow(pp$Aliens), 0L)
  expect_error(predict(fit, newdata = data.frame(Age = numeric(0))), "lacks the moderator variable\\(s\\): Male")
  expect_error(plot(fit, "factors", moderator = "Male", at = list(Age = 30)), "Unknown moderator variable\\(s\\) in 'at': Age")
  # check_nested = FALSE warns for models not nested by names
  m2 <- mofia(mofia_model(parabelief, items = ub, moderators = "Male", identification = "marker",
                          threshold_moderation = "DevilPossession", loading_moderation = "Aliens"))
  expect_warning(mofia_lrt(fit, m2, check_nested = FALSE), "not nested in 'fit1' by parameter names")
  # mofia_simulate(seed = ) restores the random-number state
  set.seed(99); a1 <- stats::runif(1); set.seed(99); invisible(mofia_simulate(fit, seed = 1)); a2 <- stats::runif(1)
  expect_identical(a1, a2)
  expect_identical(mofia_simulate(fit, seed = 1), mofia_simulate(fit, seed = 1))
})

test_that("more parameters than cases warn before fitting; moderators far from 0 are named only when there are any (C8)", {
  skip_on_cran()                                     # the fit runs up to the largest quadrature rule
  d8 <- data.frame(x = c(-1.2, -.5, .3, 1.1, -.8, .2, .9, 1.5), a = c(0, 1, 0, 1, 1, 0, 1, 0),
                   b = c(0, 0, 1, 1, 0, 1, 1, 0), c = c(1, 0, 0, 1, 0, 1, 1, 0), e = c(0, 1, 1, 1, 0, 0, 1, 0))
  w <- character(0)
  withCallingHandlers(try(mofia(mofia_model(d8, items = c("a", "b", "c", "e"), moderators = "x",
                                            threshold_moderation = c("b", "c", "e"), sparse = 0)), silent = TRUE),
                      warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_match(w[1], "more parameters \\(13\\) than cases \\(8\\)")
  # the fit ends without a regular maximum (on macOS: a singular information matrix); x is not far from 0, so no
  # warning speaks of moderators far from 0 (before, the singular warning always did)
  expect_false(any(grepl("far from 0", w)))
})

test_that("moderators far from 0 relative to their spread are found by one rule (C8)", {
  far <- MoFIA:::.far_moderators
  X <- cbind(x = c(-1, 0, 1, 2), year = 2000 + c(-1, 0, 1, 2), z = c(0, 1, 0, 1))
  expect_identical(far(list(X = X, moderators = colnames(X))), "year")
  expect_identical(far(list(X = matrix(0, 4, 0), moderators = character(0))), character(0))
})

test_that("intercept standard errors do not depend on how far an item's mean is from 0 (C11)", {
  # three continuous items with an exactly known sample covariance (unit variances): the ML intercept SE is the
  # standard error of the mean, sqrt(1 / n); before, an offset of 10^6 gave 0.048 (ML) and 0.033 (MLR)
  set.seed(425); n <- 180; it <- paste0("c", 1:3); S <- matrix(c(1, .5, .4, .5, 1, .3, .4, .3, 1), 3)
  Z <- qr.Q(qr(cbind(1, matrix(stats::rnorm(n * 3), n, 3))))[, -1] * sqrt(n)
  Y <- Z %*% chol(S)
  se <- function(off) {
    d <- as.data.frame(Y + off); names(d) <- it
    f <- mofia(mofia_model(d, items = it, continuous = it))
    c(ML = sqrt(vcov(f, "ML")["nu0[c1]", "nu0[c1]"]), MLR = sqrt(vcov(f)["nu0[c1]", "nu0[c1]"]),
      lambda = sqrt(vcov(f, "ML")["lambda0[c1,eta]", "lambda0[c1,eta]"]))
  }
  s0 <- se(0)
  expect_equal(s0[["ML"]], sqrt(1 / n), tolerance = 1e-4)
  for (off in c(1e6, 1e9)) expect_equal(se(off), s0, tolerance = 2e-3)
})
