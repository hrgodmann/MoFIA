# Unusual input, start values, and the methods' handling of names, aliased tests and plots (code review of main at
# d9713f6, smaller items).

skip_extended_on_cran()                 # see helper-extended.R

ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession", "Sorcery", "HauntedPlaces")
cont_data <- function(n = 400, seed = 1) {
  set.seed(seed); x <- stats::rnorm(n); z <- stats::rbinom(n, 1, .5); eta <- stats::rnorm(n, .2 * x)
  d <- data.frame(x = x, z = z, sapply(1:6, function(j) 1 + 0.8 * eta + stats::rnorm(n, sd = .6)))
  names(d)[3:8] <- paste0("y", 1:6); d
}
it <- paste0("y", 1:6)

test_that("factor moderators: unused levels dropped, treatment coding whatever options(contrasts) says", {
  d <- cont_data(); set.seed(2)
  d$g <- factor(sample(c("a", "b", "c"), nrow(d), TRUE), levels = c("a", "b", "c", "d"))
  m <- mofia_model(d, items = it, moderators = ~ g, continuous = it)     # before: "Constant moderator(s): gd"
  expect_identical(m$moderators, c("gb", "gc"))
  f <- mofia(m)
  expect_error(predict(f, newdata = data.frame(g = factor("d", levels = c("a", "b", "c", "d")))), "new level")
  X0 <- m$X
  op <- options(contrasts = c("contr.sum", "contr.poly")); on.exit(options(op), add = TRUE)
  expect_identical(mofia_model(d, items = it, moderators = ~ g, continuous = it)$X, X0)
  options(op)
  d$o <- factor(d$g, ordered = TRUE)
  expect_identical(mofia_model(d, items = it, moderators = ~ o, continuous = it)$moderators, c("ob", "oc"))  # not o.L
})

test_that("named markers are matched by factor; cor_mod with one factor and items in moderator terms are errors", {
  d <- cont_data(); lo <- "a =~ y1 + y2 + y3\nb =~ y4 + y5 + y6"
  m1 <- mofia_model(d, loadings = lo, continuous = it, identification = "marker", markers = c(b = "y5", a = "y2"))
  m2 <- mofia_model(d, loadings = lo, continuous = it, identification = "marker", markers = c("y2", "y5"))
  expect_identical(m1$markers, m2$markers); expect_identical(m1$items[m1$markers], c("y2", "y5"))
  expect_error(mofia_model(d, loadings = lo, continuous = it, identification = "marker",
                           markers = c(a = "y2", c = "y5")), "Unknown factor")
  expect_error(mofia_model(d, items = it, moderators = "z", continuous = it, cor_moderation = TRUE), "at least two factors")
  expect_error(mofia_model(d, items = it, moderators = "z", continuous = it, cor_moderation = "z"), "at least two factors")
  expect_error(mofia_model(d, items = it, moderators = ~ I(y1^2), continuous = it), "Items cannot also be moderators")
})

test_that("non-consecutive item codes are recoded with a warning that shows the recoding", {
  data(parabelief, package = "MoFIA")
  d <- parabelief[, ub]; d$Bin <- ifelse(parabelief$SpiritsGhosts > 2, 10, 0)
  w <- tryCatch(mofia_model(d, items = c(ub, "Bin")), warning = conditionMessage)
  expect_match(w, "Bin (0, 10 -> 0, 1)", fixed = TRUE); expect_no_match(w, "not observed")
})

test_that("invalid start values are refused with the reason", {
  data(parabelief, package = "MoFIA")
  m <- mofia_model(parabelief, items = ub); f <- mofia(m); st <- coef(f)
  s1 <- st; s1[c("tau[Aliens,1]", "tau[Aliens,2]")] <- c(1, 0.5)
  expect_error(mofia(m, start = s1), "strictly increasing.*Aliens")         # before: "missing value where TRUE/FALSE"
  s2 <- st; s2["tau[Aliens,2]"] <- s2["tau[Aliens,1]"]
  expect_error(mofia(m, start = s2), "strictly increasing.*Aliens")         # before: 241 nodes, then "not finite"
  s3 <- st; s3["tau[Aliens,2]"] <- NA
  expect_error(mofia(m, start = s3), "must be finite.*tau\\[Aliens,2\\]")
  g <- mofia(m, starts = 2)
  expect_true("dropped" %in% names(g$starts)); expect_true(all(is.na(g$starts$dropped)))
})

test_that("an undone first outer iteration reports no optimizer run, not the discarded one", {
  # a controlled rule that rewards moving theta[1] away from where it was adapted: the first iteration is undone
  set.seed(27); dat <- as.data.frame(matrix(stats::rbinom(320, 1, .5), 80, 4)); names(dat) <- paste0("y", 1:4)
  m <- mofia_model(dat, items = names(dat)); centre <- MoFIA:::.mofia_start(m, "logit")
  local_mocked_bindings(
    .mofia_adapt = function(theta, ...) structure(list(t1 = unname(theta[1])), converged = TRUE),
    .mofia_ll = function(theta, spec, link, nodes, scores = FALSE, adapt = NULL, ...) {
      u <- theta - centre; v <- -sum(u^2) / 2 + .0009 * unname(theta[1] - adapt$t1)
      if (scores) {
        g <- -u; g[1] <- g[1] + .0009; h <- diag(length(g)); sc <- sweep(rbind(h, -h), 2, g / (2 * nrow(h)), "+")
        colnames(sc) <- names(theta); attr(v, "scores") <- sc; attr(v, "phi_scores") <- matrix(0, spec$N, spec$D)
      }
      v
    }, .package = "MoFIA")
  o <- MoFIA:::.mofia_optimize(m, "logit", MoFIA:::.mofia_nodes(7, 1), centre,
                               list(eval.max = 3000, iter.max = 2, rel.tol = 1e-10), FALSE, 1e-14)
  expect_true(is.na(o$monotone$halvings[1]))
  expect_identical(o$opt$iterations, 0L); expect_match(o$opt$message, "first outer iteration was undone")
  expect_identical(unname(o$theta), unname(centre))
})

test_that("an item's score test leaves out its parameters that are not identified on their own", {
  data(parabelief, package = "MoFIA")
  f <- mofia(mofia_model(parabelief, items = ub, moderators = ~ Age + Male,
                         threshold_moderation = stats::setNames(rep(list("Male"), 5), ub[-1])))
  sp <- mofia_score_test(f); si <- mofia_score_test(f, by = "item")
  r <- si[si$test == "beta[SpiritsGhosts]", ]
  expect_identical(r$df, 1); expect_identical(r$not_tested, "beta[SpiritsGhosts,Male]")    # before: the row was NA
  expect_equal(r$statistic, sp$statistic[sp$test == "beta[SpiritsGhosts,Age]"], tolerance = 1e-10)
})

test_that("Wald, confint and LR tests check their input", {
  data(parabelief, package = "MoFIA")
  f <- mofia(mofia_model(parabelief, items = ub, moderators = "Male", threshold_moderation = "Aliens"))
  expect_error(mofia_wald(f, c("beta[Aliens,Male]", "beta[Aliens,Male]")), "more than once")
  expect_error(confint(f, "nonexistent"), "Unknown parameter")
  expect_error(confint(f, 1000), "positions")
  expect_identical(rownames(confint(f, "beta[Aliens,Male]")), "beta[Aliens,Male]")
  a0 <- mofia(mofia_model(parabelief, items = ub, moderators = "Male"), compute_se = FALSE)
  a1 <- mofia(mofia_model(parabelief, items = ub, moderators = "Male", threshold_moderation = "Aliens"), compute_se = FALSE)
  expect_error(mofia_lrt(a0, a1, scaled = FALSE), "compute_se = FALSE")
  expect_error(anova(a0, a1, scaled = FALSE), "compute_se = FALSE")
})

test_that("mofia_drop() finds parameters by name in the parameter table, not by parsing the name", {
  d <- cont_data(); names(d)[3] <- "yes,no"; i2 <- c("yes,no", it[-1])
  m <- mofia_model(d, items = i2, moderators = "z", continuous = i2, threshold_moderation = "yes,no")
  expect_false(any(mofia_drop(m, "beta[yes,no,z]")$threshold_mod))
  d <- cont_data(); names(d)[3] <- "y_1"; i3 <- c("y_1", it[-1])
  m <- mofia_model(d, items = i3, moderators = ~ I(x / x[1]), continuous = i3, threshold_moderation = "y_1")
  nm <- grep("^beta", m$par$name, value = TRUE)
  expect_false(any(mofia_drop(m, nm)$threshold_mod))
})

test_that("an item loading on two factors gets a panel per factor, so every loading's moderation shows", {
  d <- cont_data(); set.seed(2); a <- stats::rnorm(nrow(d)); b <- 0.4 * a + stats::rnorm(nrow(d), sd = .9)
  d[, it[1:3]] <- sapply(1:3, function(j) a + stats::rnorm(nrow(d), sd = .6))
  d[, it[4:6]] <- sapply(1:3, function(j) b + stats::rnorm(nrow(d), sd = .6))
  d$y7 <- 0.6 * a + (0.6 + 0.8 * d$x) * b + stats::rnorm(nrow(d), sd = .6)
  f <- mofia(mofia_model(d, loadings = "a =~ y1 + y2 + y3 + y7\nb =~ y4 + y5 + y6 + y7", moderators = "x",
                         continuous = c(it, "y7"), loading_moderation = "y7"))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  r <- plot(f, "items", moderator = "x", items = "y7")
  expect_identical(unique(r$factor), c("a", "b"))
  pb <- r[r$factor == "b" & abs(r$eta - 1) < 1e-9, "expected"]
  expect_gt(diff(range(pb)), 1)                         # the moderated loading on b shows (before: varied a only)
  expect_identical(unique(plot(f, "items", moderator = "x", items = "y7", factor = "b")$factor), "b")
  expect_error(plot(f, "items", moderator = "x", items = "y1", factor = "b"), "does not load on factor b")
})
