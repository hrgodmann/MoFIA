# Printed output: lavaan-style labels in summary() and the tests, print methods of the test results, and the
# `model` argument of mofia_model().

ub4 <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession")
syn4 <- "UB =~ SpiritsGhosts + GnomesElves + Aliens + DevilPossession"

test_that("'model' gives the same model as the syntax in 'loadings' and is checked", {
  data(parabelief)
  a <- mofia_model(parabelief, model = syn4, moderators = "Male")
  b <- mofia_model(parabelief, loadings = syn4, moderators = "Male")
  expect_identical(a$par, b$par); expect_identical(a$factors, "UB"); expect_identical(a$items, ub4)
  expect_error(mofia_model(parabelief, model = syn4, loadings = syn4, moderators = "Male"), "not both")
  expect_error(mofia_model(parabelief, model = list(UB = ub4), moderators = "Male"), "measurement syntax")
  expect_error(mofia_model(parabelief, model = c(syn4, syn4), moderators = "Male"), "measurement syntax")
})

test_that("summary() prints lavaan-style labels and keeps the parameter names in its table", {
  data(parabelief)
  fit <- mofia(mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"),
                           threshold_moderation = "Aliens", loading_moderation = "Aliens"))
  s <- summary(fit)
  expect_true(all(c("tau[Aliens,1]", "lambda1[Aliens,UB,Age]", "beta[Aliens,Male]", "gamma[UB,Age]") %in%
                    rownames(s$coefficients)))
  out <- capture.output(print(s))
  for (l in c("^    SpiritsGhosts\\|t1 ", "^  UB =~$", "^  UB =~ Aliens$", "^  Aliens ~$", "^  UB ~$",
              "^    Male ", "^Factor-variance moderation \\(log scale\\):$"))
    expect_true(any(grepl(l, out)), info = l)
  expect_false(any(grepl("Aliens,Male|Aliens,1|tau\\[", out)))
  # every estimate printed once, in the line of its label
  est <- s$coefficients["beta[Aliens,Male]", "estimate"]
  k <- grep("^  Aliens ~$", out)
  expect_match(out[k + 2], sprintf("^    Male +%s ", formatC(est, digits = 3, format = "f")))
  # the columns of all blocks line up
  hdr <- grep("estimate +se +z +p$", out, value = TRUE)
  expect_gt(length(hdr), 3); expect_length(unique(nchar(hdr)), 1)
})

test_that("summary() prints baseline variances on the variance scale and residuals with a dot", {
  set.seed(4); N <- 300; g <- rep(0:1, each = N / 2)
  eta <- stats::rnorm(N, 0.4 * g, exp(0.3 * g / 2))
  lam <- c(1, 0.8, 1.2, 0.9); Y <- sapply(1:4, function(j) lam[j] * eta + stats::rnorm(N, sd = 0.7))
  d <- data.frame(Y, g = g); its <- paste0("y", 1:4); names(d)[1:4] <- its
  fit <- mofia(mofia_model(d, items = its, moderators = "g", continuous = its, identification = "marker",
                           resvar_moderation = "y2"))
  s <- summary(fit); tab <- s$coefficients
  out <- capture.output(print(s))
  k <- grep("^Variances \\(baseline\\):$", out)
  expect_length(k, 1)
  expect_match(out[k + 1], "estimate +se +z +p$")
  v <- exp(tab["omega0[y3]", "estimate"]); sv <- v * tab["omega0[y3]", "se"]
  expect_match(out[grep("^    \\.y3 ", out)[2]],     # the first .y3 row is its intercept
               sprintf("^    \\.y3 +%s +%s *$", formatC(v, digits = 3, format = "f"), formatC(sv, digits = 3, format = "f")))
  expect_true(any(grepl(sprintf("^    eta +%s ", formatC(exp(tab["delta0[eta]", "estimate"]), digits = 3, format = "f")), out)))
  expect_true(any(grepl("^Residual-variance moderation \\(log scale\\):$", out)))
  expect_true(any(grepl("^  \\.y2 ~$", out)))
  expect_true(any(grepl("^Intercepts:$", out)))
  expect_equal(tab["omega0[y3]", "estimate"], unname(coef(fit)["omega0[y3]"]))   # the table keeps the log scale
})

test_that("factor correlations are labelled with ~~", {
  set.seed(7); N <- 400; x <- stats::rnorm(N)
  f <- cbind(stats::rnorm(N), stats::rnorm(N)); f[, 2] <- 0.5 * f[, 1] + sqrt(0.75) * f[, 2]
  Y <- cbind(sapply(1:3, function(j) f[, 1] + stats::rnorm(N, sd = 0.6)), sapply(1:3, function(j) f[, 2] + stats::rnorm(N, sd = 0.6)))
  d <- data.frame(Y, x = x); names(d)[1:6] <- c(paste0("a", 1:3), paste0("b", 1:3))
  fit <- mofia(mofia_model(d, model = "A =~ a1 + a2 + a3; B =~ b1 + b2 + b3", moderators = "x",
                           continuous = names(d)[1:6], cor_moderation = TRUE))
  out <- capture.output(print(summary(fit)))
  expect_true(any(grepl("^    A ~~ B ", out)))
  expect_true(any(grepl("^  A ~~ B$", out)))
  expect_true(any(grepl("Fisher-z scale", out)))
  expect_true(any(grepl("correlation = tanh(baseline + sum of effect * moderator)", out, fixed = TRUE)))
  expect_false(any(grepl("zcor", out)))              # no internal names in the note
})

test_that("score tests print with labels, keep their class and attributes when subset, and stay a data frame", {
  data(parabelief)
  fit <- mofia(mofia_model(parabelief, items = ub4, moderators = c("Age", "Male")))
  st <- mofia_score_test(fit)
  expect_s3_class(st, c("mofia_score_test", "data.frame"))
  expect_true(all(c("test", "parameters", "df", "statistic", "p", "p_adj", "statistic_ML", "epc") %in% names(st)))
  out <- capture.output(print(st))
  expect_match(out[2], sprintf("^MLR statistic; p_adj: holm adjustment over the %d tests with a p-value$", sum(!is.na(st$p))))
  expect_true(any(grepl("^Aliens ~ Male ", out)))
  expect_true(any(grepl("^eta =~ Aliens x Age ", out)))
  expect_false(any(grepl("[0-9][.][0-9]+e[+-]", out)))                              # no scientific notation
  expect_lte(sum(grepl("^(eta|SpiritsGhosts|GnomesElves|Aliens|DevilPossession) ", out)), 20)
  sub <- st[st$test == "beta[Aliens,Male]", ]
  expect_s3_class(sub, "mofia_score_test")
  expect_identical(attr(sub, "n_tests"), nrow(st))
  expect_true(any(grepl(sprintf("over the %d tests", sum(!is.na(st$p))), capture.output(print(sub)))))
  cols <- st[, c("test", "epc")]
  expect_false(inherits(cols, "mofia_score_test")); expect_s3_class(cols, "data.frame")
  expect_identical(class(as.data.frame(st)), "data.frame")
  expect_output(print(st, n = Inf), "Aliens ~ Male")
  expect_false(any(grepl("more; print", capture.output(print(st, n = Inf)))))
  si <- mofia_score_test(fit, by = "item")
  oi <- capture.output(print(si))
  expect_true(any(grepl("^Aliens ~ Age \\+ Male ", oi)))
  expect_true(any(grepl("^eta =~ Aliens x \\(Age \\+ Male\\) ", oi)))
  expect_output(print(st, n = 0), "24 more|more; print")
  expect_s3_class(mofia_score_test(fit, adjust = NULL), "mofia_score_test")
  expect_identical(attr(mofia_score_test(fit, adjust = NULL), "adjust"), "holm")
  # results of different calls bound together are a plain data frame (labels and header no longer apply)
  a <- mofia_score_test(fit, candidates = "beta[Aliens,Age]", by = "item")
  b <- mofia_score_test(fit, candidates = "beta[Aliens,Male]", by = "item", se = "ML")
  ab <- rbind(a, b)
  expect_identical(class(ab), "data.frame"); expect_equal(nrow(ab), 2); expect_null(attr(ab, "labels"))
  expect_equal(nrow(rbind(a, b, make.row.names = FALSE)), 2)
  expect_false(any(grepl("Not tested|NA: not identified", capture.output(print(si[NA_integer_, ])))))
  # without `df` or the type column, print() falls back to the data frame
  expect_false(inherits(si[, c("test", "statistic", "p", "p_adj")], "mofia_score_test"))
})

test_that("a score-test group labels only its tested moderators; the header counts tests with a p-value", {
  data(parabelief)
  others <- setdiff(ub4, "SpiritsGhosts")
  tm <- stats::setNames(rep(list("Age"), length(others)), others)
  fit <- mofia(mofia_model(parabelief, items = ub4, moderators = c("Age", "Male"), threshold_moderation = tm))
  g <- mofia_score_test(fit, candidates = c("beta[SpiritsGhosts,Age]", "beta[SpiritsGhosts,Male]"), by = "item")
  expect_equal(g$df, 1); expect_match(g$not_tested, "beta[SpiritsGhosts,Age]", fixed = TRUE)
  out <- capture.output(print(g))
  expect_true(any(grepl("^SpiritsGhosts ~ Male ", out)))
  expect_false(any(grepl("SpiritsGhosts ~ Age", out)))
  expect_true(any(grepl("Not tested, as not identified on their own: beta[SpiritsGhosts,Age]", out, fixed = TRUE)))
  p <- mofia_score_test(fit)
  expect_true(anyNA(p$p))
  expect_identical(attr(p, "n_tests"), sum(!is.na(p$p)))
})

test_that("Wald and likelihood-ratio tests print without scientific notation and keep their columns", {
  data(parabelief)
  f0 <- mofia(mofia_model(parabelief, items = ub4, moderators = "Male"))
  f1 <- mofia(mofia_model(parabelief, items = ub4, moderators = "Male", threshold_moderation = c("Aliens", "DevilPossession")))
  w <- mofia_wald(f1, "^beta\\[", regex = TRUE)
  expect_s3_class(w, c("mofia_wald", "data.frame"))
  expect_identical(names(w), c("statistic", "df", "p_value", "parameters"))
  ow <- capture.output(print(w))
  expect_match(ow[1], "^Wald test that these 2 parameters are 0:$")
  expect_true(any(grepl("Aliens ~ Male, DevilPossession ~ Male", ow, fixed = TRUE)))
  expect_identical(w$parameters, "beta[Aliens,Male], beta[DevilPossession,Male]")
  expect_false(any(grepl("[0-9][.][0-9]+e[+-]", ow)))
  l <- mofia_lrt(f0, f1, sb2010 = TRUE)
  expect_s3_class(l, c("mofia_lrt", "data.frame")); expect_equal(nrow(l), 2)
  ol <- capture.output(print(l))
  expect_match(ol[1], "^Scaled likelihood-ratio test")
  expect_true(any(grepl("^Satorra-Bentler \\(2010\\) ", ol)))
  expect_false(any(grepl("[0-9][.][0-9]+e[+-]", ol)))
  expect_false(any(grepl("^Scaled", capture.output(print(l[, c("test", "LR", "df", "statistic", "p_value")])))))
  expect_output(print(l[NA_integer_, ]))
  ou <- capture.output(print(mofia_lrt(f0, f1, scaled = FALSE)))
  expect_match(ou[1], "^Likelihood-ratio test$")
  a <- anova(f0, f1)                                    # anova() reads the columns of mofia_lrt()
  expect_equal(a$Chisq[2], l$statistic[1])
})
