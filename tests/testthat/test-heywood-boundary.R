# Residual variances at zero (Heywood cases), decided by the likelihood at 0 (R/boundary.R; audit S5, S11, S12, C10;
# design: tempAI/batch-b-20261211/pr2/DESIGN_CHOICES_PR2.md). Uses exact_three_items() and boundary_sample() of
# helper-properties.R.

# the fixture of test-review-safeguards.R: y1's residual variance is 0 at the maximum (lambda1^2 = .7 * .7 / .39 > 1)
s5_data <- function() {
  set.seed(424); n <- 180L; it <- paste0("y", 1:3)
  Q <- qr.Q(qr(cbind(1, matrix(stats::rnorm(n * 3), n, 3))))[, -1] * sqrt(n)
  S <- matrix(c(1, .7, .7, .7, 1, .39, .7, .39, 1), 3, 3)
  d <- as.data.frame(Q %*% chol(S)); names(d) <- it
  set.seed(7); d$z <- round(stats::rnorm(n), 2)                  # a moderator for the likelihood-ratio test
  d
}
# two groups of 80, a group-specific model; the item c1 has little error in the second group
two_group_data <- function(seed, n = 80, lambda = c(.97, .6, .5), resvar = c(.06, .64, .75)) {
  mk <- function(lambda, resvar) { e <- stats::rnorm(n); sapply(1:3, function(j) lambda[j] * e + stats::rnorm(n, sd = sqrt(resvar[j]))) }
  set.seed(seed); d <- as.data.frame(rbind(mk(c(.8, .7, .6), c(.36, .51, .64)), mk(lambda, resvar)))
  names(d) <- paste0("c", 1:3); d$g <- rep(0:1, each = n); d
}
two_group_model <- function(d, lm = paste0("c", 1:3), rm = paste0("c", 1:3)) {
  ci <- paste0("c", 1:3)
  mofia_model(d, items = ci, continuous = ci, moderators = "g", loading_moderation = lm, threshold_moderation = ci, resvar_moderation = rm,
              mean_moderation = FALSE, var_moderation = FALSE)
}
two_group_exact <- function(d) {
  ci <- paste0("c", 1:3)
  exact_three_items(d[d$g == 0, ci])$loglik + exact_three_items(d[d$g == 1, ci])$loglik
}

test_that("a verified boundary: converged, named, no inference for the boundary parameter", {
  skip_on_cran()
  d <- s5_data(); it <- paste0("y", 1:3)
  expect_warning(f <- mofia(mofia_model(d, items = it, continuous = it)), "0 at the maximum")
  e <- exact_three_items(d[, it])
  expect_identical(e$type, "boundary")
  expect_lt(abs(f$loglik - e$loglik), 1e-8)
  expect_true(f$converged); expect_identical(f$status, "ok")
  expect_identical(f$heywood, "y1")
  expect_s3_class(f$heywood_parameters, "data.frame")
  expect_identical(f$heywood_parameters$parameter, "omega0[y1]")
  expect_true(f$heywood_parameters$verified)
  V <- vcov(f)
  expect_true(all(is.na(V["omega0[y1]", ])) && all(is.na(V[, "omega0[y1]"])))
  expect_true(all(is.finite(V[-match("omega0[y1]", rownames(V)), -match("omega0[y1]", rownames(V))])))
  s <- summary(f)$coefficients
  expect_identical(s["omega0[y1]", "estimate"], -Inf)
  expect_true(is.na(s["omega0[y1]", "se"]))
  expect_error(mofia_wald(f, "omega0[y1]"), "boundary")
  expect_warning(ci <- confint(f), "boundary")
  expect_true(all(is.na(ci["omega0[y1]", ])))
  expect_error(mofia_score_test(f), "verified boundary")
  expect_true(is.finite(coef(f)[["omega0[y1]"]]))                  # the convention: finite for predictions
  expect_true(all(is.finite(mofia_scores(f)[, 1])))
})

test_that("the other standard errors of a boundary fit do not depend on the order of the rows (S5)", {
  skip_on_cran()
  d <- s5_data(); it <- paste0("y", 1:3)
  fit <- function(dd, ...) suppressWarnings(mofia(mofia_model(dd, items = it, continuous = it, ...)))
  get <- function(dd) {
    f <- fit(dd); f0 <- fit(dd, moderators = "z", mean_moderation = FALSE, var_moderation = FALSE)
    f1 <- fit(dd, moderators = "z", threshold_moderation = "y2", mean_moderation = FALSE, var_moderation = FALSE)
    k <- setdiff(names(coef(f)), "omega0[y1]")
    ti <- suppressWarnings(generics::tidy(f, conf.int = TRUE)); ti <- ti[ti$term %in% k, ]
    lr <- mofia_lrt(f0, f1)
    list(status = f$status, conv = f$converged, verified = f$heywood_parameters$verified,
         ll = f$loglik, summ = summary(f)$coefficients[k, "se"], summ_ml = summary(f, se = "ML")$coefficients[k, "se"],
         vc = diag(vcov(f, "MLF"))[k], ci = suppressWarnings(confint(f))[k, 1], tidy = ti$std.error,
         wald = mofia_wald(f, "lambda0[y2,eta]")$statistic, lr = c(lr$statistic, lr$p_value),
         same = identical(f0$heywood_parameters$parameter, "omega0[y1]") && identical(f1$heywood_parameters$parameter, "omega0[y1]"))
  }
  base <- get(d)
  expect_true(base$same)                                          # both models of the test have the same boundary
  expect_false(is.na(base$lr[2]))                                 # so the test is as usual
  rel <- function(a, b) max(abs(a / b - 1))
  set.seed(1)
  for (i in 1:30) {
    r <- get(d[sample(nrow(d)), ])
    lab <- sprintf("row order %d", i)
    expect_identical(r$status, base$status, label = lab); expect_identical(r$conv, base$conv, label = lab)
    expect_identical(r$verified, base$verified, label = lab)
    expect_lt(abs(r$ll - base$ll), 1e-8, label = paste("logLik,", lab))
    for (v in c("summ", "summ_ml", "vc", "tidy", "wald", "lr"))
      expect_lt(rel(r[[v]], base[[v]]), 1e-6, label = paste(v, lab))
    expect_lt(max(abs(r$ci - base$ci)), 1e-6, label = paste("confint,", lab))
  }
})

test_that("the samples whose interior maximum was missed now reach it (S11)", {
  skip_on_cran()
  it <- paste0("y", 1:3)
  d <- boundary_sample(5272); e <- exact_three_items(d)
  expect_identical(e$type, "interior")
  f <- suppressWarnings(mofia(mofia_model(d, items = it, continuous = it)))
  expect_true(f$converged); expect_identical(f$status, "ok"); expect_length(f$heywood, 0)
  expect_lt(abs(f$loglik - e$loglik), 1e-6)
  for (s in c(9142, 30283)) {
    d <- if (s == 9142) two_group_data(s)                         # 30283: moderate loadings in both groups
         else two_group_data(s, lambda = c(.8, .7, .6), resvar = c(.36, .51, .64))
    ex <- two_group_exact(d)
    for (cod in 1:0) {
      dd <- d; if (cod == 0) dd$g <- 1 - d$g
      f <- suppressWarnings(mofia(two_group_model(dd)))
      lab <- sprintf("sample %d, coding %d", s, cod)
      expect_true(f$converged, label = lab); expect_identical(f$status, "ok", label = lab)
      expect_length(f$heywood, 0)
      expect_lt(abs(f$loglik - ex), 1e-6, label = lab)
    }
  }
  # an interior maximum 1.4e-4 above the boundary, where the likelihood is very flat (design 2 of the review, sample
  # 296; before: a saddle, also from an interior start)
  set.seed(9296); e <- stats::rnorm(80)
  d <- as.data.frame(sapply(1:3, function(j) c(.92, .6, .5)[j] * e + stats::rnorm(80, sd = sqrt(c(.15, .64, .75)[j]))))
  names(d) <- it; ex <- exact_three_items(d)
  expect_identical(ex$type, "interior")
  f <- suppressWarnings(mofia(mofia_model(d, items = it, continuous = it)))
  expect_true(f$converged); expect_identical(f$status, "ok"); expect_length(f$heywood, 0)
  expect_lt(abs(f$loglik - ex$loglik), 1e-6)
  it5 <- paste0("y", 1:5); set.seed(70105); n <- 80; e <- stats::rnorm(n)
  lam <- c(.97, .6, .5, .4, .4); rv <- c(.06, .64, .75, .84, .84)
  d <- as.data.frame(sapply(1:5, function(j) lam[j] * e + stats::rnorm(n, sd = sqrt(rv[j])))); names(d) <- it5
  f <- suppressWarnings(mofia(mofia_model(d, items = it5, continuous = it5)))
  expect_true(f$converged); expect_identical(f$status, "ok"); expect_length(f$heywood, 0)
  # the interior maximum, by an independent optimizer (BFGS on loadings and log variances, six starts; sim_B3.R of
  # the audit of 11 December 2026)
  expect_lt(abs(f$loglik - (-537.041445)), 2e-6)
})

test_that("a boundary in one group, or in both, is reported in the same way under both codings (S12)", {
  skip_on_cran()
  ci <- paste0("c", 1:3)
  # sample 9002: by the closed form, c1's residual variance is 0 in the second group only
  d <- two_group_data(9002); ex <- two_group_exact(d)
  expect_identical(exact_three_items(d[d$g == 0, ci])$type, "interior")
  expect_identical(exact_three_items(d[d$g == 1, ci])$type, "boundary")
  f1 <- suppressWarnings(mofia(two_group_model(d)))               # the boundary group coded 1
  d0 <- d; d0$g <- 1 - d$g
  f0 <- suppressWarnings(mofia(two_group_model(d0)))              # the boundary group coded 0 (the reference)
  for (f in list(f1, f0)) {
    expect_true(f$converged); expect_identical(f$status, "ok")
    expect_lt(abs(f$loglik - ex), 1e-6)
    expect_true(all(f$heywood_parameters$verified))
    expect_identical(unique(f$heywood_parameters$item), "c1")
  }
  expect_identical(f1$heywood_parameters$parameter, "omega[c1,g]")
  expect_setequal(f0$heywood_parameters$parameter, c("omega0[c1]", "omega[c1,g]"))
  # the other group's residual variance is omega0[c1] in f1 and the derived row lv[c1|g=1] in f0, with the same estimate
  # and standard errors
  for (se in c("MLR", "ML", "MLF")) {
    a <- summary(f1, se = se)$coefficients["omega0[c1]", ]; b <- summary(f0, se = se)$coefficients["lv[c1|g=1]", ]
    expect_lt(abs(a$estimate - b$estimate), 1e-6)
    expect_lt(abs(a$se / b$se - 1), 1e-5, label = sprintf("%s standard error", se))
    expect_identical(b$type, "lv_group")
  }
  expect_output(print(summary(f0)), "'\\.c1 \\(g = 1\\)' is a group's residual variance")
  if (requireNamespace("generics", quietly = TRUE)) {                    # tidy() labels the derived row as summary()
    td <- suppressWarnings(generics::tidy(f0))
    expect_identical(td$label[td$term == "lv[c1|g=1]"], ".c1 (g = 1)")
  }
  expect_identical(unname(summary(f0)$coefficients[c("omega0[c1]", "omega[c1,g]"), "estimate"]), c(-Inf, Inf))
  expect_identical(summary(f1)$coefficients["omega[c1,g]", "estimate"], -Inf)
  # the standard errors of the other parameters agree across the codings (c2's loading in the non-boundary group)
  v0 <- vcov(f0)
  expect_lt(abs(sqrt(vcov(f1)["lambda0[c2,eta]", "lambda0[c2,eta]"]) /
                  sqrt(v0["lambda0[c2,eta]", "lambda0[c2,eta]"] + v0["lambda1[c2,eta,g]", "lambda1[c2,eta,g]"] +
                         2 * v0["lambda0[c2,eta]", "lambda1[c2,eta,g]"]) - 1), 1e-5)
  # sample 9003: by the closed form, c1's residual variance is 0 in both groups: all cases, under both codings
  d <- two_group_data(9003); ex <- two_group_exact(d)
  expect_identical(c(exact_three_items(d[d$g == 0, ci])$type, exact_three_items(d[d$g == 1, ci])$type),
                   c("boundary", "boundary"))
  for (cod in 1:0) {
    dd <- d; if (cod == 0) dd$g <- 1 - d$g
    f <- suppressWarnings(mofia(two_group_model(dd)))
    expect_true(f$converged); expect_identical(f$status, "ok")
    expect_lt(abs(f$loglik - ex), 1e-6, label = sprintf("coding %d", cod))
    expect_setequal(f$heywood_parameters$parameter, c("omega0[c1]", "omega[c1,g]"))
    expect_true(all(is.na(f$heywood_parameters$moderator)))
    expect_match(.heywood_label(f), "all cases")
    s <- summary(f)$coefficients
    expect_identical(s["omega0[c1]", "estimate"], -Inf); expect_true(is.na(s["omega[c1,g]", "estimate"]))
  }
})

test_that("likelihood-ratio tests: as usual with the same boundary, no p-value when it differs", {
  skip_on_cran()
  d <- two_group_data(9002); d$g <- 1 - d$g
  g1 <- suppressWarnings(mofia(two_group_model(d)))
  g0 <- suppressWarnings(mofia(two_group_model(d, rm = c("c2", "c3"))))  # c1's variance not moderated
  expect_true(all(g0$heywood_parameters$verified)); expect_true(all(g1$heywood_parameters$verified))
  lr <- mofia_lrt(g0, g1)
  expect_true(is.finite(lr$statistic)); expect_true(is.na(lr$p_value)); expect_identical(lr$reason, "boundary_differs")
  expect_output(print(lr), "reference distribution is not established")
  a <- suppressWarnings(anova(g0, g1))
  expect_true(is.na(a$`Pr(>Chisq)`[2])); expect_true(is.finite(a$Chisq[2]))
  expect_warning(lr10 <- mofia_lrt(g0, g1, sb2010 = TRUE), "Satorra-Bentler \\(2010\\) test is not available")
  expect_identical(lr10$reason[lr10$test == "Satorra-Bentler (2010)"], "boundary")
})

test_that("an unverified Heywood case leaves inference alone, with a note", {
  skip_on_cran()
  # the boundary step switched off (as for a model it does not cover): the variance is only practically 0
  st <- MoFIA:::.mofia_state; old <- st$in_boundary; st$in_boundary <- TRUE; on.exit(st$in_boundary <- old, add = TRUE)
  d <- s5_data(); it <- paste0("y", 1:3)
  expect_warning(f <- mofia(mofia_model(d, items = it, continuous = it)), "not verified for this model")
  expect_identical(f$heywood, "y1")
  expect_false(any(f$heywood_parameters$verified))
  expect_null(f$boundary)
  if (identical(f$status, "ok") && is.null(f$se_conditional)) {   # inference left alone, with a note
    expect_output(print(f), "possibly at the boundary, not verified")
    expect_true(is.finite(vcov(f)["omega0[y1]", "omega0[y1]"]))
    expect_warning(confint(f, "omega0[y1]"), "not verified")
    if (isTRUE(f$converged)) expect_warning(mofia_wald(f, "omega0[y1]"), "may not be valid")
  } else if (identical(f$status, "ok")) {                         # unstable: held, the others conditional
    expect_identical(f$se_conditional, "omega0[y1]")
    expect_true(all(is.na(vcov(f)["omega0[y1]", ])))
    expect_output(print(f), "conditional on it held at its value")
  } else expect_match(f$se_note, "not verified for this model")
})
