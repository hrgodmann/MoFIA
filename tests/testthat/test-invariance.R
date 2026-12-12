# Invariance tests: one model, several equivalent representations of the same data.
#
# A fit must not depend on how the groups of a moderator are coded, which factor level comes first, the order of
# the rows or of the items, the codes of the categories, or the units of items and moderators. Each test fits
# the same model to two representations and compares what is free of the parameterization: convergence, status,
# the maximized log-likelihood and the expected item scores (expect_same_fit() in helper-properties.R).
#
# The tests on ordinary data pass and guard against regressions. The same properties at the edge of the model
# (separation, Heywood cases, items in natural units) do not hold yet; those tests are skipped with
# known_issue() and serve as acceptance checks (see helper-properties.R).

# ---- Ordinary data: these hold -------------------------------------------------------------------------------

# A recoding gives an equivalent model only if the model is closed under it. Moving the reference group moves the
# origin of the factor, so an item whose loading is moderated must have its thresholds moderated as well; a
# loading effect alone is not invariant (with a loading effect on y2 only, the log-likelihoods of the two codings
# of these data differ by 0.14).
test_that("the coding of a two-group moderator does not change the fit", {
  skip_on_cran()
  d <- prop_ordinal()
  codings <- list("groups swapped" = function(g) 1 - g, "coded 1 and 2" = function(g) g + 1,
                  "coded -0.5 and 0.5" = function(g) g - 0.5, "coded 0 and 10" = function(g) 10 * g)
  models <- list("thresholds of y3 moderated" = list(threshold_mod = "y3"),
                 "thresholds of y2 and y3 and loading of y2 moderated" = list(threshold_mod = c("y2", "y3"), loading_mod = "y2"))
  for (mm in names(models)) {
    fit <- function(dd) do.call(prop_fit, c(list(dd), models[[mm]]))
    base <- fit(d)
    expect_true(base$converged); expect_identical(base$status, "ok")
    for (nm in names(codings)) {
      d2 <- d; d2$g <- codings[[nm]](d$g)
      expect_same_fit(base, fit(d2), paste0(mm, "; ", nm))
    }
    d2 <- d; d2$g <- d$g == 1
    expect_same_fit(base, fit(d2), paste0(mm, "; logical moderator"))
  }
})

test_that("with two factors, the coding of the groups and the covariance parameterization do not change the fit", {
  skip_on_cran()
  n <- 300; set.seed(7); g <- rep(0:1, length.out = n)
  rho <- tanh(0.5 + 0.3 * g); e1 <- stats::rnorm(n, 0.3 * g); e2 <- rho * (e1 - 0.3 * g) + sqrt(1 - rho^2) * stats::rnorm(n)
  cut <- function(a, tau) findInterval(a + stats::rlogis(n), tau)
  d <- data.frame(g = g, a1 = cut(1.3 * e1, c(-1, 0, 1)), a2 = cut(1.0 * e1, c(-0.5, 0.7)), a3 = cut(1.2 * e1 + 0.5 * g, c(-0.8, 0.4)),
                  b1 = cut(1.1 * e2, c(-1, 0, 1)), b2 = cut(1.4 * e2, c(-0.6, 0.6)), b3 = cut(0.9 * e2, c(-0.2, 0.9)))
  fit <- function(dd, ...) suppressWarnings(mofia(mofia_model(dd, loadings = list(A = c("a1", "a2", "a3"), B = c("b1", "b2", "b3")),
                                                               moderators = "g", threshold_mod = "a3", cor_mod = TRUE, ...)))
  base <- fit(d)
  expect_true(base$converged); expect_identical(base$status, "ok")
  d2 <- d; d2$g <- 1 - d$g; expect_same_fit(base, fit(d2), "two factors; groups swapped")
  d2$g <- d$g + 1; expect_same_fit(base, fit(d2), "two factors; coded 1 and 2")
  # with two groups, a moderated Fisher-z correlation and a moderated covariance describe the same model
  lin <- fit(d, cov_param = "linear")
  expect_same_fit(base, lin, "two factors; linear covariance instead of Fisher z")
  d2$g <- 1 - d$g; expect_same_fit(lin, fit(d2, cov_param = "linear"), "two factors; linear covariance, groups swapped")
})

test_that("the order of the levels of a factor moderator does not change the fit", {
  skip_on_cran()
  d <- prop_ordinal(); d$grp <- factor(c("a", "b", "c")[1 + (seq_len(nrow(d)) %% 3)])
  base <- prop_fit(d, moderators = ~ grp)
  expect_true(base$converged)
  for (ref in c("b", "c")) {
    d2 <- d; d2$grp <- stats::relevel(d$grp, ref)
    expect_same_fit(base, prop_fit(d2, moderators = ~ grp), paste("reference level", ref))
  }
  d2 <- d; d2$grp <- factor(d$g, labels = c("second", "first"))        # two levels: either can come first
  two <- prop_fit(d2, moderators = ~ grp)
  d3 <- d2; d3$grp <- stats::relevel(d2$grp, "first")
  expect_same_fit(two, prop_fit(d3, moderators = ~ grp), "two-level factor, levels swapped")
  expect_same_fit(prop_fit(d), two, "factor against its 0/1 dummy")
})

test_that("the order of the rows and of the items does not change the fit", {
  skip_on_cran()
  d <- prop_ordinal(); base <- prop_fit(d)
  set.seed(2); p <- sample(nrow(d))
  f <- prop_fit(d[p, ])
  expect_same_fit(base, f, "rows permuted", rows = order(p))
  expect_lt(max(abs(coef(f) - coef(base))), 1e-4)
  f <- prop_fit(d, items = rev(prop_items))
  expect_same_fit(base, f, "items reversed")
  expect_lt(max(abs(coef(f)[names(coef(base))] - coef(base))), 1e-4)

  cc <- prop_continuous(); base <- prop_cont_fit(cc$z, cc$g)             # continuous items
  expect_true(base$converged)
  for (s in 11:13) {
    set.seed(s); p <- sample(nrow(cc$z))
    expect_same_fit(base, prop_cont_fit(cc$z[p, ], cc$g[p]), "continuous items, rows permuted", rows = order(p))
  }
})

test_that("the codes of the categories do not change the fit", {
  skip_on_cran()
  d <- prop_ordinal(); base <- prop_fit(d)
  d2 <- d; d2$y1 <- d$y1 + 1L                                           # 1..4 instead of 0..3
  f <- prop_fit(d2)
  expect_same_fit(base, f, "item coded from 1", score_shift = matrix(c(1, 0, 0, 0), nrow(d), 4, byrow = TRUE))
  expect_lt(max(abs(coef(f) - coef(base))), 1e-6)
})

test_that("the units of a continuous moderator rescale its effects and nothing else", {
  skip_on_cran()
  d <- prop_ordinal(); base <- prop_fit(d, moderators = "x")
  expect_true(base$converged)
  d2 <- d; d2$x <- 100 * d$x
  f <- prop_fit(d2, moderators = "x")
  expect_same_fit(base, f, "moderator multiplied by 100")
  eff <- grepl("^(gamma|delta|beta)", names(coef(base)))
  expect_lt(max(abs(100 * coef(f)[eff] / coef(base)[eff] - 1)), 1e-3)
  expect_lt(max(abs(coef(f)[!eff] - coef(base)[!eff])), 1e-4)
})

test_that("a linear change of the units of continuous items changes the fit as it must", {
  skip_on_cran()
  cc <- prop_continuous(); base <- prop_cont_fit(cc$z, cc$g); th <- coef(base); n_obs <- length(cc$z)
  expect_true(base$converged)
  for (ab in list(c(3, 2), c(20, 5), c(0, 0.5))) {
    a <- ab[1]; b <- ab[2]; f <- prop_cont_fit(cc$z, cc$g, a, b); what <- sprintf("items as %g + %g z", a, b)
    expect_identical(f$converged, TRUE, label = paste("converged:", what))
    expect_identical(f$status, "ok", label = paste("status:", what))
    expect_lt(abs(f$loglik - (base$loglik - n_obs * log(b))), 1e-5, label = paste("log-likelihood:", what))
    want <- th
    k <- grepl("^nu0", names(th)); want[k] <- a + b * th[k]
    k <- grepl("^(lambda0|beta)", names(th)); want[k] <- b * th[k]
    k <- grepl("^omega0", names(th)); want[k] <- th[k] + 2 * log(b)
    expect_lt(max(abs(coef(f) - want) / pmax(1, abs(want))), 1e-3, label = paste("estimates:", what))
  }
})

test_that("doubling the data doubles the log-likelihood and halves the variances", {
  skip_on_cran()
  d <- prop_ordinal(); base <- prop_fit(d); f <- prop_fit(rbind(d, d))
  expect_true(f$converged)
  expect_lt(abs(f$loglik - 2 * base$loglik), 1e-5)
  expect_lt(max(abs(coef(f) - coef(base))), 1e-3)
  for (se in c("ML", "MLR")) {
    r <- sqrt(diag(vcov(f, se)) / diag(vcov(base, se)))
    expect_lt(max(abs(r - sqrt(0.5))), 1e-3, label = paste("ratio of the", se, "standard errors minus 0.7071"))
  }
})

# ---- At the edge of the model: acceptance checks -------------------------------------------------------------

# An item whose responses in one group are all in the lowest category, with its thresholds moderated by the group.
separated_data <- function(group) { d <- prop_ordinal(n = 600); d$y4[d$g == group] <- 0L; d }

# Split on 12 December 2026 (review of PR 1): the separation is named under every coding now; the same status and
# standard errors under every coding need the fit of the limiting model, which a later release adds. The flagged
# parameters depend on the coding by design: the thresholds are flagged when the ordinary group is not coded 0
# (under such a coding they describe the separated group), the moderation effect always.
test_that("separation is named under every coding of the groups, with the parameters that coding implies", {
  skip_on_cran()
  d <- separated_data(1); base <- prop_fit(d, threshold_mod = "y4")     # extreme group coded 1, the other 0
  expect_true(base$converged); expect_false(is.null(base$vcov))
  roles <- function(f) stats::setNames(f$separation$role, f$separation$parameters)
  expect_identical(roles(base), c("beta[y4,g]" = "diverges"))
  codings <- list("groups swapped: the extreme group is the reference group" = function(g) 1 - g,
                  "coded 1 and 2" = function(g) g + 1, "coded -0.5 and 0.5" = function(g) g - 0.5)
  for (nm in names(codings)) {
    d2 <- d; d2$g <- codings[[nm]](d$g); f <- prop_fit(d2, threshold_mod = "y4")
    expect_identical(unique(f$separation$item), "y4", label = paste("separated item:", nm))
    expect_identical(roles(f), c("tau[y4,1]" = "diverges", "tau[y4,2]" = "diverges", "beta[y4,g]" = "diverges"),
                     label = paste("flagged parameters:", nm))
    expect_lt(abs(f$loglik - base$loglik), 1e-3, label = paste("log-likelihood:", nm))
  }
  d2 <- d; d2$grp <- factor(d$g, labels = c("b", "a"))                  # as a factor: either level first
  f1 <- prop_fit(d2, moderators = ~ grp, threshold_mod = "y4")
  d2$grp <- stats::relevel(d2$grp, "a"); f2 <- prop_fit(d2, moderators = ~ grp, threshold_mod = "y4")
  expect_identical(roles(f1), c("beta[y4,grpa]" = "diverges"))
  expect_identical(roles(f2), c("tau[y4,1]" = "diverges", "tau[y4,2]" = "diverges", "beta[y4,grpb]" = "diverges"))
  expect_lt(abs(f1$loglik - f2$loglik), 1e-3)
})

test_that("separation gives the same status and standard errors under every coding of the groups", {
  skip_on_cran()
  known_issue("S9", paste("until the fit of the limiting model: with the separated group as the reference, or groups not",
                          "coded 0 and 1, the fit ends 'singular' without standard errors"))
  d <- separated_data(1); base <- prop_fit(d, threshold_mod = "y4")
  codings <- list("groups swapped: the extreme group is the reference group" = function(g) 1 - g,
                  "coded 1 and 2" = function(g) g + 1, "coded -0.5 and 0.5" = function(g) g - 0.5)
  for (nm in names(codings)) {
    d2 <- d; d2$g <- codings[[nm]](d$g); f <- prop_fit(d2, threshold_mod = "y4")
    expect_identical(f$converged, base$converged, label = paste("converged:", nm))
    expect_identical(f$status, base$status, label = paste("status:", nm))
    expect_identical(is.null(f$vcov), FALSE, label = paste("standard errors missing:", nm))
  }
  d2 <- d; d2$grp <- factor(d$g, labels = c("b", "a"))
  f1 <- prop_fit(d2, moderators = ~ grp, threshold_mod = "y4")
  d2$grp <- stats::relevel(d2$grp, "a"); f2 <- prop_fit(d2, moderators = ~ grp, threshold_mod = "y4")
  expect_identical(f1$status, f2$status); expect_identical(f1$converged, f2$converged)
})

test_that("a parameter on which the data carry no information is not reported as significant", {
  skip_on_cran()
  d <- separated_data(1)
  f <- prop_fit(d, threshold_mod = "y4", loading_mod = "y4")            # the configural pattern for this item
  k <- "lambda1[y4,eta,g]"; th <- coef(f)
  up <- th; up[k] <- th[k] + 1; down <- th; down[k] <- th[k] - 1        # the likelihood is flat in this effect
  expect_lt(max(abs(c(mofia_loglik(f$model, up), mofia_loglik(f$model, down)) - f$loglik)), 1e-6)
  for (se in c("MLR", "ML")) {
    s <- summary(f, se = se)$coefficients[k, ]
    expect_false(isTRUE(s[["p"]] < 0.05), label = sprintf("p-value below .05 with %s standard errors", se))
  }
})

test_that("a Heywood case is reported in the same way whatever the order of the rows", {
  skip_on_cran()
  known_issue("S5", "whether a Heywood case gets standard errors depends on rounding, e.g. on the order of the rows")
  set.seed(424); n <- 180L; it <- paste0("y", 1:3)                      # the fixture of test-review-safeguards.R
  Q <- qr.Q(qr(cbind(1, matrix(stats::rnorm(n * 3), n, 3))))[, -1] * sqrt(n)
  S <- matrix(c(1, .7, .7, .7, 1, .39, .7, .39, 1), 3, 3)
  d <- as.data.frame(Q %*% chol(S)); names(d) <- it
  fit <- function(dd) suppressWarnings(mofia(mofia_model(dd, items = it, continuous = it)))
  base <- fit(d)
  expect_identical(base$heywood, "y1")
  set.seed(1)
  for (i in 1:8) {
    f <- fit(d[sample(n), ])
    expect_identical(f$status, base$status, label = sprintf("status in row order %d", i))
    expect_identical(f$converged, base$converged, label = sprintf("converged in row order %d", i))
    expect_identical(is.null(f$vcov), is.null(base$vcov), label = sprintf("standard errors missing in row order %d", i))
    expect_identical(f$heywood, base$heywood, label = sprintf("Heywood item in row order %d", i))
  }
})

test_that("continuous items converge in their natural units", {
  skip_on_cran()
  known_issue("C4", "items in milliseconds or currency units end as 'may not have converged'")
  cc <- prop_continuous(); base <- prop_cont_fit(cc$z, cc$g); n_obs <- length(cc$z)
  for (ab in list(c(50, 10), c(100, 15), c(600, 150), c(40000, 15000), c(1e6, 1), c(0, 0.001))) {
    f <- prop_cont_fit(cc$z, cc$g, ab[1], ab[2]); what <- sprintf("mean %g, SD %g", ab[1], ab[2])
    expect_identical(f$converged, TRUE, label = paste("converged:", what))
    expect_lt(abs(f$loglik - (base$loglik - n_obs * log(ab[2]))), 1e-5, label = paste("log-likelihood:", what))
  }
})
