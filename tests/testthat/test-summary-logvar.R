# summary() and tidy(): baseline log variances keep their standard errors but get no z test (Pfadt review, comment 4).

test_that("baseline log variances have standard errors but no z statistic or p-value", {
  set.seed(4); N <- 300; g <- rep(0:1, each = N / 2)
  eta <- stats::rnorm(N, 0.4 * g, exp(0.3 * g / 2))
  lam <- c(1, 0.8, 1.2, 0.9); Y <- sapply(1:4, function(j) lam[j] * eta + stats::rnorm(N, sd = 0.7))
  d <- data.frame(Y, g = g); its <- paste0("y", 1:4); names(d)[1:4] <- its
  fit <- mofia(mofia_model(d, items = its, moderators = "g", continuous = its, identification = "marker"))
  s <- summary(fit)$coefficients
  logvar <- s$type %in% c("omega0", "delta0")
  expect_setequal(unique(s$type[logvar]), c("omega0", "delta0"))
  expect_true(all(is.finite(s$se[logvar])))
  expect_true(all(is.na(s$z[logvar]) & is.na(s$p[logvar])))
  expect_true(all(is.finite(s$z[!logvar]) & is.finite(s$p[!logvar])))   # other blocks unchanged, e.g. delta, omega
  expect_equal(s$z[!logvar], s$estimate[!logvar] / s$se[!logvar])
  out <- capture.output(print(summary(fit)))
  expect_true(any(grepl("Log variances (baseline) have no z test", out, fixed = TRUE)))
  td <- MoFIA:::tidy.mofia(fit)
  expect_equal(td$std.error, unname(s$se))
  expect_true(all(is.na(td$statistic[logvar]) & is.na(td$p.value[logvar])))
})
