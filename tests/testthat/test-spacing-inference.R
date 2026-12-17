# Inference for ordinal spacing DIF. Generate from cutpoints directly.

skip_extended_on_cran()                 # see helper-extended.R

spacing_example <- function(n = 500) {
  set.seed(338)
  g <- rep(0:1, length.out = n)
  x <- stats::rnorm(n)
  eta <- stats::rnorm(n, 0.15 * g, exp(0.08 * g))
  d <- data.frame(g, x)
  for (j in 1:5) {
    y <- (0.8 + 0.1 * j) * eta + stats::rlogis(n)
    v <- (j == 2) * g
    d[[paste0("y", j)]] <- (y > -1.35 - 0.18 * v) + (y > -0.07 + 0.21 * v) + (y > 1.15 - 0.03 * v)
  }
  d
}

# Obtain both efficient statistics without evaluating a moderated gap model.
# At zero spacing slopes, d tau / d gap_k = g * H[, k]. Differentiate the
# constant model's scores by moving its three y2 cutpoints for every person,
# then weight by g or g^2 to get the cross and candidate curvature blocks.
spacing_reference <- function(fit) {
  m <- fit$model
  x <- m$X[, "g"]
  theta <- coef(fit)
  nodes <- MoFIA:::.mofia_nodes(fit$nq, m$D)
  score <- function(z) attr(MoFIA:::.mofia_ll(z, m, fit$link, nodes, scores = TRUE, adapt = fit$adapt), "scores")
  H <- matrix(0, length(theta), 2)
  H[m$par$block == "tau" & m$par$item == 2, ] <- cbind(c(-2, 1, 1), c(-1, -1, 2)) / 3
  h <- 2e-5
  S <- score(theta)
  A <- matrix(0, 2, length(theta))
  C <- matrix(0, 2, 2)
  for (k in 1:2) {
    step <- h * H[, k]
    a <- (score(theta - step) - score(theta + step)) / (2 * h)
    A[k, ] <- colSums(x * a)
    C[k, ] <- colSums(x^2 * (a %*% H))
  }
  K <- A %*% vcov(fit, se = "ML", information = "exact")
  R <- x * (S %*% H) - S %*% t(K)
  u <- colSums(R)
  M <- C - K %*% t(A)
  list(robust = drop(crossprod(u, solve(crossprod(R), u))), ml = drop(crossprod(u, solve(M, u))),
       epc = u[1] / M[1, 1])
}

test_that("a spacing sequence frees cutpoint distances including the anchor's", {
  d <- spacing_example()
  it <- paste0("y", 1:5)
  inv <- function(form, ...) mofia_invariance(d, items = it, anchors = "y1", moderators = "g",
                                              threshold_spacing = form, ...)
  a <- inv("linear")
  b <- inv("loglinear")
  for (s in list(a, b)) {
    expect_true(all(vapply(s[1:3], function(f) isTRUE(f$converged), TRUE)))
    expect_equal(s$anova$npar, c(22, 36, 40))
    expect_equal(s$anova$Df[-1], c(14, 4))
    expect_false(any(s$scalar$model$spacing_mod))
    expect_true(all(s$metric$model$spacing_mod))
    expect_false(s$metric$model$threshold_mod["y1", "g"])
    expect_false(s$configural$model$loading_mod["y1", "eta", "g"])
    expect_output(print(s), "varying spacings: y1")
  }
  # The two parameterizations span the same positive gaps in two groups.
  expect_lt(max(abs(a$anova$logLik - b$anova$logLik)), 1e-5)
  expect_equal(mofia_lrt(a$scalar, b$metric)$df, 14)
  expect_equal(mofia_lrt(b$scalar, a$metric, scaled = FALSE)$df, 14)
  # Despite identical names, the fitted coefficients are on different scales.
  expect_error(mofia_lrt(a$metric, b$configural, check_nested = FALSE), "threshold_spacing")
  expect_error(anova(b$metric, a$configural), "threshold_spacing")

  fit <- a$metric
  p <- c("gap[y2,2,g]", "gap[y2,3,g]")
  w <- mofia_wald(fit, items = "y2", factors = "eta", moderators = "g", type = "spacing")
  expect_equal(w$parameters, paste(p, collapse = ", "))
  expect_equal(w$df, 2)
  u <- coef(fit)[p]
  expect_equal(w$statistic, drop(crossprod(u, solve(vcov(fit)[p, p], u))))
  expect_equal(mofia_wald(fit, items = "y2", type = "threshold")$df, 1)
  expect_equal(mofia_wald(fit, items = "y2", type = c("threshold", "spacing"))$df, 3)
  expect_equal(mofia_wald(b$metric, "log(y2|t2-t1) ~ g")$parameters, p[1])

  sub <- inv("linear", spacing_moderation = "y2")
  expect_equal(sub$anova$npar, c(22, 28, 32))
  expect_false(sub$metric$model$spacing_mod["y1", "g"])
  expect_equal(mofia_lrt(sub$metric, a$metric)$df, 8)
  expect_error(inv("constant", spacing_moderation = TRUE), "threshold_spacing")
  expect_error(inv("linear", spacing_moder = TRUE), "Spell out")
})

test_that("spacing scores agree with derivatives of the original constant-spacing model", {
  d <- spacing_example()
  fit <- mofia(mofia_model(d, items = paste0("y", 1:5), moderators = "g", threshold_moderation = "y2"))
  ref <- spacing_reference(fit)
  gap <- c("gap[y2,2,g]", "gap[y2,3,g]")
  g <- mofia_score_test(fit, gap, by = "item")
  expect_equal(g$test, "gap[y2]")
  expect_equal(g$df, 2)
  expect_equal(g$statistic, ref$robust, tolerance = 1e-6)
  expect_equal(g$statistic_ML, ref$ml, tolerance = 1e-6)
  expect_output(print(g), "y2\\|t2-t1 ~ g, y2\\|t3-t2 ~ g")
  one <- mofia_score_test(fit, gap[1])
  expect_equal(one$epc, ref$epc, tolerance = 1e-6)

  old <- mofia_score_test(fit)
  all <- mofia_score_test(fit, include_spacing = TRUE)
  expect_false(any(startsWith(old$test, "gap[")))
  expect_equal(sum(startsWith(all$test, "gap[")), 10)
  expect_equal(all$statistic[match(old$test, all$test)], old$statistic, tolerance = 1e-6)
  expect_equal(all$statistic[all$test == gap[1]], one$statistic, tolerance = 1e-6)
  expect_equal(all$p_adj, stats::p.adjust(all$p, method = "holm"))
  expect_error(mofia_score_test(fit, include_spacing = 1), "include_spacing")
  expect_error(mofia_score_test(fit, "gap[y2,4,g]"), "Not a moderation parameter")

  # Saved fits without either new field still support both screens.
  fit$model$threshold_spacing <- fit$model$spacing_mod <- NULL
  expect_equal(mofia_score_test(fit)$statistic, old$statistic)
  expect_equal(mofia_score_test(fit, gap[1])$statistic, one$statistic)
})

test_that("an omitted log-gap test keeps fitted gap slopes and their link", {
  d <- spacing_example()
  fit <- mofia(mofia_model(d, items = paste0("y", 1:5), moderators = c("g", "x"),
                           threshold_spacing = "loglinear", spacing_moderation = list(y2 = "g")))
  expect_error(mofia_score_test(fit, "gap[y2,2,g]"), "Already in the model")
  p <- c("gap[y2,2,x]", "gap[y2,3,x]")
  t <- mofia_score_test(fit, p, by = "item")
  expect_output(print(t), "log\\(y2\\|t2-t1\\)")
  expect_true(is.finite(t$statistic))
  s <- mofia_score_test(fit, by = "item", include_spacing = TRUE)
  expect_equal(s$statistic[s$test == "gap[y2]"], t$statistic, tolerance = 1e-6)
  expect_equal(s$df[s$test == "gap[y2]"], 2)
  expect_equal(s$df[s$test == "gap[y3]"], 4)
})

test_that("spacing screens check support per proposed block and respect item type", {
  d <- spacing_example()
  d$y2[d$g == 1 & d$y2 == 1] <- 2     # empty internal category in group 1
  d$y3[d$g == 1] <- NA                # no g contrast for this item
  d$y4 <- as.integer(d$y4 >= 2)
  fit <- mofia(mofia_model(d, items = paste0("y", 1:5), moderators = c("g", "x"), continuous = "y5"))
  expect_true(fit$converged)
  s <- mofia_score_test(fit, c("gap[y2,2,g]", "gap[y3,3,g]"))
  expect_equal(s$df, c(0, 0))
  expect_true(all(is.na(s$statistic)))
  expect_match(s$reason[s$test == "gap[y2,2,g]"], "empty category")
  expect_match(s$reason[s$test == "gap[y3,3,g]"], "rank-deficient")
  expect_output(print(s), "Insufficient support for spacing block")
  mix <- mofia_score_test(fit, c("gap[y2,2,g]", "gap[y2,2,x]"), by = "item")
  expect_equal(mix$not_tested, "gap[y2,2,g]")
  expect_equal(mix$df, 1)
  expect_equal(mix$statistic, mofia_score_test(fit, "gap[y2,2,x]")$statistic, tolerance = 1e-6)
  for (name in c("gap[y4,2,g]", "gap[y5,2,g]"))
    expect_error(mofia_score_test(fit, name), "Not a moderation parameter")
})
