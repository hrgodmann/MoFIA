# What fits, tests and predictions report when a model is not identified, an estimate diverges, models are not
# nested, or new data differ from the fitted data (code review of main at d9713f6, items 1-6).

ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession", "Sorcery", "HauntedPlaces")

# continuous two-factor data with a binary moderator z (items 5 and 6)
two_factor <- function() {
  set.seed(5); n <- 2000; z <- stats::rbinom(n, 1, .5)
  e1 <- stats::rnorm(n, 0.3 * z); e2 <- 0.5 * e1 + stats::rnorm(n, 0.2 * z, 0.8)
  mk <- function(l, e) l * e + stats::rnorm(n, sd = .6)
  data.frame(z = z, a1 = mk(1, e1), a2 = mk(.9, e1), a3 = mk(1.1, e1), b1 = mk(1, e2), b2 = mk(.8, e2),
             b3 = mk(1.2, e2), s = 0.7 * e1 + 0.6 * e2 + stats::rnorm(n, sd = .6))
}
lin_cov_model <- function(d)
  mofia_model(d[, 1:7], loadings = "F1 =~ a1 + a2 + a3\nF2 =~ b1 + b2 + b3", moderators = "z",
              continuous = c("a1", "a2", "a3", "b1", "b2", "b3"), loading_moderation = list(a1 = "z", a2 = "z", a3 = "z"),
              var_moderation = list(F1 = "z"), mean_moderation = FALSE, cor_moderation = TRUE, cov_param = "linear")

test_that("unidentified models are refused: saturated designs, linear covariances, a shared cross-loaded anchor (6)", {
  skip_on_cran()                                     # about 9 s
  # (a) the variance and all loadings depend on a saturated design of binary moderators (3 x 2 cells)
  set.seed(2); n <- 1500; g <- factor(sample(c("a", "b", "c"), n, TRUE)); z <- stats::rbinom(n, 1, .5)
  eta <- stats::rnorm(n, 0.3 * (g == "b") - 0.2 * z, exp(0.2 * (g == "c")))
  d6 <- data.frame(g = g, z = z, sapply(1:5, function(j) 1 + 0.8 * eta + stats::rnorm(n, sd = .6)))
  names(d6)[3:7] <- it <- paste0("X", 1:5)
  e <- expect_error(mofia_model(d6, items = it, moderators = ~ g * z, continuous = it, loading_moderation = TRUE),
                    class = "mofia_identification_error")
  expect_match(conditionMessage(e), "offset exactly by smaller loadings")
  # with a continuous moderator the same pattern is identified only through the functional form (a warning)
  d6$w <- stats::rnorm(n)
  expect_warning(mofia_model(d6, items = it, moderators = "w", continuous = it, loading_moderation = TRUE),
                 class = "mofia_identification_warning")
  # (c) variance and loadings of F1 and a linear covariance, all moderated by the binary z (Fisher-z: refused before)
  d <- two_factor()
  expect_error(lin_cov_model(d), class = "mofia_identification_error")
  # (b) the only item without threshold moderation loads on both factors whose means are moderated
  its <- c("a1", "a2", "a3", "b1", "b2", "b3", "s"); lo <- "F1 =~ a1 + a2 + a3 + s\nF2 =~ b1 + b2 + b3 + s"
  e <- expect_error(mofia_model(d, loadings = lo, moderators = "z", continuous = its, threshold_moderation = setdiff(its, "s"),
                                mean_moderation = TRUE, var_moderation = FALSE, loading_moderation = FALSE),
                    class = "mofia_identification_error")
  expect_match(conditionMessage(e), "joint shift of these means")
  # control: two anchors, one per factor, identify both means
  ok <- mofia(mofia_model(d, loadings = lo, moderators = "z", continuous = its,
                          threshold_moderation = c("a2", "a3", "b2", "b3", "s"), mean_moderation = TRUE, var_moderation = FALSE,
                          loading_moderation = FALSE))
  expect_identical(ok$status, "ok"); expect_true(ok$converged)
})

test_that("a direction in which the model is not identified gives status singular, not saddle or ok (5)", {
  skip_on_cran()
  st <- MoFIA:::.mofia_state; old <- st$check_identification
  st$check_identification <- FALSE; on.exit(st$check_identification <- old, add = TRUE)
  d <- two_factor(); m <- suppressWarnings(lin_cov_model(d))
  w <- character(0)
  f <- withCallingHandlers(mofia(m), warning = function(e) {
    w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning")
  })
  # before: status "ok", converged, smallest scaled eigenvalue +1.5e-7 (exactly unidentified: the log-likelihood is
  # unchanged when F1 is rescaled in the group z = 1)
  expect_identical(f$status, "singular"); expect_false(f$converged)
  expect_lt(abs(f$information_eigen_scaled[["min"]]), 1e-5)
  expect_true(any(grepl("More starting values usually cannot help", w)))
})

test_that("a residual variance at its boundary 0 is named, not reported as a saddle or as unidentified (5)", {
  skip_on_cran()
  # y1 has no residual variance in the population; the ML estimate of it is 0 (lavaan, unconstrained: -0.017)
  set.seed(8); N <- 300; age <- stats::rnorm(N); eta <- 0.3 * age + exp(0.15 * age) * stats::rnorm(N)
  lam <- c(1, 0.8, 0.7, 0.9, 0.6, 0.75); th <- c(0, 0.5, 0.5, 0.5, 0.6, 0.5)
  d <- as.data.frame(sapply(1:6, function(j) 0.2 * j + lam[j] * eta + stats::rnorm(N, sd = sqrt(th[j]))))
  names(d) <- it <- paste0("y", 1:6); d$Age <- 40 + 12 * age
  m <- mofia_model(d, items = it, moderators = ~ Age, standardize = TRUE, continuous = it, loading_moderation = character(0),
                   threshold_moderation = character(0), resvar_moderation = character(0))
  # decided by the likelihood at 0 (audit S5/S11): a verified boundary, converged (before: "singular")
  expect_warning(f <- mofia(m), "residual variance of 'y1' \\(all cases\\) is 0 at the maximum")
  expect_identical(f$status, "ok"); expect_identical(f$heywood, "y1"); expect_true(f$converged)
  expect_true(f$heywood_parameters$verified)
  expect_output(print(f), "Heywood case")
})

test_that("separation is reported in the fit, its print, and the tests that involve it (1)", {
  skip_on_cran()
  data(parabelief, package = "MoFIA")
  set.seed(3); d <- parabelief; d$Sep <- ifelse(d$Male == 0, stats::rbinom(nrow(d), 1, .4), 0)   # no man endorses Sep
  expect_warning(f <- mofia(mofia_model(d, items = c(ub, "Sep"), moderators = c("Age", "Male"), threshold_moderation = "Sep")),
                 "Separation: item 'Sep' \\(all \\d+ responses with Male = 1 in the lowest category\\)")
  expect_identical(f$separation$parameters, "beta[Sep,Male]"); expect_identical(f$separation$source, "data")
  expect_identical(f$separation$role, "diverges")
  expect_output(print(f), "Separation \\(see \\$separation\\): no finite estimate: beta\\[Sep,Male\\]")
  # a test of the separated effect is refused; one of another effect of the same item is not
  expect_error(mofia_wald(f, "beta[Sep,Male]"), "No Wald test: beta\\[Sep,Male\\] has no estimate because of separation")
  expect_no_warning(mofia_wald(f, "beta[Sep,Age]"))
  f0 <- suppressWarnings(mofia(mofia_model(d, items = c(ub, "Sep"), moderators = c("Age", "Male"))))
  expect_error(mofia_lrt(f0, f), "has separation", class = "mofia_lrt_unavailable")
  expect_error(mofia_score_test(f, by = "item"), "has separation")
  # along a continuous moderator: a note after fitting (the threshold shift spans thousands of logits); a fitted value
  # cannot tell divergence from a large finite effect, so it is a large shift, not separation
  d$Sep2 <- as.integer(d$Age > stats::median(d$Age))
  w <- character(0)
  g <- withCallingHandlers(mofia(mofia_model(d, items = c(ub, "Sep2"), moderators = c("Age", "Male"),
                                             threshold_moderation = "Sep2")),
                           warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_null(g$separation); expect_identical(g$large_shift$parameters, "beta[Sep2,Age]")
  expect_true(any(grepl("Large threshold shift: 'Sep2'", w)))
  expect_output(print(g), "Large threshold shift")
  # none in an ordinary model
  h <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male"), threshold_moderation = ub[-1]))
  expect_null(h$separation)
})

test_that("predict() keeps the training transformation and checks the new data (4)", {
  set.seed(1); n <- 400; x <- stats::rnorm(n, 40, 10); eta <- stats::rnorm(n, 0.03 * (x - 40))
  d <- data.frame(x = x, sapply(1:4, function(j) 1 + 0.8 * eta + stats::rnorm(n, sd = .6)))
  names(d)[2:5] <- it <- paste0("y", 1:4)
  f <- mofia(mofia_model(d, items = it, moderators = ~ base::scale(x), continuous = it, loading_moderation = "y2"))
  full <- predict(f, newdata = d)
  expect_equal(predict(f, newdata = d[1:2, ]), full[1:2, ], ignore_attr = TRUE)     # before: re-scaled by the 2 rows
  expect_equal(predict(f, newdata = d[1, ]), full[1, , drop = FALSE], ignore_attr = TRUE)  # before: an error
  g <- mofia(mofia_model(d, items = it, moderators = ~ x, continuous = it))
  expect_error(predict(g, newdata = data.frame(x = c("30", "60"))), "numeric in the fitted data")
  expect_error(predict(g, newdata = data.frame(x = c(30, Inf))), "must be finite")
  set.seed(2); d$g <- factor(sample(c("a", "b", "c"), n, TRUE))
  h <- mofia(mofia_model(d, items = it, moderators = ~ g, continuous = it))
  expect_error(predict(h, newdata = data.frame(g = c(1, 2))), "is a factor in the fitted data")
  expect_equal(nrow(predict(h, newdata = data.frame(g = c("a", "c")))), 2)
})

test_that("anova() refuses models not nested by parameter names unless told otherwise (2)", {
  data(parabelief, package = "MoFIA")
  fA <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male"), threshold_moderation = "Aliens"))
  fB <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male"),
                          threshold_moderation = c("Sorcery", "DevilPossession")))
  expect_error(anova(fA, fB), "not nested")
  expect_warning(a <- anova(fA, fB, check_nested = FALSE), "not nested")
  expect_true(is.finite(a$Chisq[2]))
})

test_that("an SB2010 scaling far from the 2001 one is reported; a comparison near the null gives no warning (3)", {
  skip_on_cran()
  data(parabelief, package = "MoFIA")
  scalar <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male")))
  config <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male"), threshold_moderation = ub[-1],
                              loading_moderation = ub[-1]))
  expect_warning(t <- mofia_lrt(scalar, config, sb2010 = TRUE), "differs strongly")
  expect_gt(t$c1[2] / t$c1[1], 1.5)
  dif <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male"), threshold_moderation = "Aliens"))
  expect_no_warning(mofia_lrt(scalar, dif, sb2010 = TRUE))
})
