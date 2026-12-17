# Regression tests for the final review of the Pfadt review fixes (December 2026): WLE root search, score-test
# testability, fit status, separation, multistart bookkeeping, LR nesting, predictions and the invariance helper.

skip_extended_on_cran()                 # see helper-extended.R

# a fixed-parameter object for scores (no fitting): the scores need only coefficients, model and link
fixed_fit <- function(m, cf, link) structure(list(coefficients = cf[m$par$name], model = m, link = link), class = "mofia")
all_patterns <- function(k) { g <- as.data.frame(expand.grid(rep(list(0:1), k))); names(g) <- paste0("i", 1:k); g }
roots_of <- function(H, lo = -6, hi = 6, by = 0.005) {
  x <- seq(lo, hi, by); v <- vapply(x, H, 1); i <- which(head(v, -1) > 0 & tail(v, -1) <= 0)
  vapply(i, function(j) stats::uniroot(H, x[j + 0:1], tol = 1e-12)$root, 1)
}

test_that("probit WLE: the maximum with the larger weighted likelihood (the integral of Warm's score) is returned", {
  g <- all_patterns(5); m <- mofia_model(g, items = names(g))
  a <- c(2.231772, 0.9886368, 0.7973574, 1.987292, 3.519427); t0 <- c(0.5217999, -0.5333683, 1.154982, -0.8073866, 0.08550054)
  cf <- c(stats::setNames(a, paste0("lambda0[i", 1:5, ",eta]")), stats::setNames(t0, paste0("tau[i", 1:5, ",1]")))
  w <- mofia_scores(fixed_fit(m, cf, "probit"), "WLE")
  H <- function(x) {                                    # all items endorsed: score + J / (2 I), J = -a t I
    t <- a * x - t0; I <- a^2 * stats::dnorm(t)^2 / (stats::pnorm(t) * stats::pnorm(-t))
    sum(a * stats::dnorm(t) / stats::pnorm(t)) + sum(-a * t * I) / (2 * sum(I))
  }
  r <- roots_of(H); expect_gte(length(r), 2)            # several maxima: otherwise the test says nothing
  W <- vapply(r, function(x) stats::integrate(Vectorize(H), r[1], x, rel.tol = 1e-10)$value, 1)
  j <- which(rowSums(g) == 5)
  expect_equal(w$eta[j], r[which.max(W)], tolerance = 1e-6)
  expect_true(j %in% attr(w, "multiple_roots"))
  # log L + log(I) / 2 would choose the other root here (it is the weighted likelihood only for logit)
  LS <- vapply(r, function(x) { t <- a * x - t0; I <- a^2 * stats::dnorm(t)^2 / (stats::pnorm(t) * stats::pnorm(-t))
                                sum(stats::pnorm(t, log.p = TRUE)) + log(sum(I)) / 2 }, 1)
  expect_false(which.max(LS) == which.max(W))
})

test_that("logit WLE: two maxima between grid points are found, and the larger weighted likelihood is returned", {
  g <- all_patterns(5); m <- mofia_model(g, items = names(g))
  a <- c(5.44, 1.02, 1.42, .95, 1.14); b <- c(.745, 1.733, -1.053, -1.141, -.803)
  cf <- c(stats::setNames(a, paste0("lambda0[i", 1:5, ",eta]")), stats::setNames(a * b, paste0("tau[i", 1:5, ",1]")))
  w <- mofia_scores(fixed_fit(m, cf, "logit"), "WLE")
  H <- function(x) { t <- a * (x - b); p <- stats::plogis(t); q <- 1 - p; I <- a^2 * p * q
                     sum(a * q) + sum(a * (q - p) * I) / (2 * sum(I)) }
  obj <- function(x) { t <- a * (x - b); sum(stats::plogis(t, log.p = TRUE)) + log(sum(a^2 * stats::plogis(t) * stats::plogis(-t))) / 2 }
  r <- roots_of(H); expect_length(r, 2)
  j <- which(rowSums(g) == 5)
  expect_equal(w$eta[j], r[which.max(vapply(r, obj, 1))], tolerance = 1e-6)   # 1.0777 rather than 2.7697
  expect_true(j %in% attr(w, "multiple_roots"))
})

test_that("WLE scores do not depend on the units of the factor (mixed items, marker rescaled)", {
  skip_on_cran()
  set.seed(542); n <- 450; z <- stats::rnorm(n)
  d <- data.frame(y1 = z + stats::rnorm(n, sd = .45), y2 = z + stats::rnorm(n, sd = .6),
                  y3 = stats::rbinom(n, 1, stats::plogis(z)), y4 = stats::rbinom(n, 1, stats::plogis(z - .25)))
  fitm <- function(x, start = NULL) mofia(mofia_model(x, items = names(x), continuous = c("y1", "y2"),
                                                      identification = "marker", markers = "y1"), start = start)
  small <- fitm(d); w1 <- mofia_scores(small, method = "WLE")$eta
  k <- 30; d$y1 <- k * d$y1; st <- coef(small)
  st["delta0[eta]"] <- st["delta0[eta]"] + 2 * log(k); st["omega0[y1]"] <- st["omega0[y1]"] + 2 * log(k)
  st["nu0[y1]"] <- k * st["nu0[y1]"]; st[grepl("^lambda0", names(st))] <- st[grepl("^lambda0", names(st))] / k
  big <- fitm(d, st)
  w2 <- expect_silent(mofia_scores(big, method = "WLE"))$eta
  expect_false(anyNA(w2))
  expect_equal(w2, k * w1, tolerance = 1e-5)
})

test_that("score tests: an identified effect with indefinite observed curvature is tested, with a warning", {
  set.seed(28); n <- 100L; x <- stats::rnorm(n); z <- stats::rbinom(n, 1, .5); g <- stats::rnorm(n)
  it <- paste0("y", 1:5)
  y <- sapply(1:5, function(j) if (j == 1) (.1 + 2 * x) * g + stats::rnorm(n, 0, .2) else .4 * g + stats::rnorm(n))
  colnames(y) <- it; d <- data.frame(x, z, y)
  f <- mofia(mofia_model(d, items = it, continuous = it, moderators = c("x", "z"), mean_moderation = FALSE, var_moderation = FALSE))
  cs <- c("lambda1[y1,eta,x]", "lambda1[y1,eta,z]")
  expect_warning(s <- mofia_score_test(f, cs, by = "item"), "not positive definite")
  expect_identical(s$df, 2); expect_identical(s$not_tested, "")   # both tested: x is not left out
  expect_true(is.finite(s$statistic)); expect_true(is.na(s$statistic_ML))
  expect_warning(p <- mofia_score_test(f, cs), "lambda1\\[y1,eta,x\\]")
  expect_true(is.finite(p$statistic[p$test == "lambda1[y1,eta,x]"]))
})

test_that("score tests: a candidate without information is left out by name, the others tested; none gives df 0", {
  set.seed(190); n <- 500; x <- stats::rnorm(n); z <- stats::rbinom(n, 1, .5); g <- stats::rnorm(n)
  it <- paste0("y", 1:5); y <- sapply(1:5, function(j) g + stats::rnorm(n)); colnames(y) <- it
  d <- data.frame(x = x, z = z, y); d$y1[z == 1] <- NA      # y1 observed only at z = 0: beta[y1,z] has no information
  f <- mofia(mofia_model(d, items = it, continuous = it, moderators = c("z", "x")))
  cs <- c("beta[y1,z]", "beta[y1,x]")
  s <- mofia_score_test(f, cs, by = "item"); p <- mofia_score_test(f, cs)
  expect_identical(s$df, 1); expect_identical(s$not_tested, "beta[y1,z]")
  expect_equal(s$statistic, p$statistic[p$test == "beta[y1,x]"])
  d$y1 <- y[, 1]                                           # every other item moderated: y1's effects are aliased
  f2 <- mofia(mofia_model(d, items = it, continuous = it, moderators = c("z", "x"), threshold_moderation = it[-1]))
  s2 <- mofia_score_test(f2, cs, by = "item")
  expect_identical(s2$df, 0); expect_true(is.na(s2$statistic))
  expect_setequal(strsplit(s2$not_tested, ", ")[[1]], cs)
  # printed with labels also when nothing could be tested, by item and by parameter
  expect_output(print(s2), "y1 ~ z \\+ x.*NA: cannot be tested in this model")
  p2 <- mofia_score_test(f2, cs)
  out <- capture.output(print(p2))
  expect_true(any(grepl("^y1 ~ z ", out)) && any(grepl("^y1 ~ x ", out))); expect_false(any(grepl("beta\\[", out)))
})

test_that("score tests find candidates of formula terms with brackets", {
  set.seed(190); n <- 300; x <- stats::rnorm(n) + 3; g <- stats::rnorm(n)
  it <- paste0("y", 1:4); d <- data.frame(x = x, sapply(1:4, function(j) g + stats::rnorm(n))); names(d)[-1] <- it
  f <- mofia(mofia_model(d, items = it, continuous = it, moderators = ~ I(x / x[1])))
  s <- mofia_score_test(f)
  expect_true(all(grepl("I(x/x[1])", s$test, fixed = TRUE)))
  expect_true(all(is.finite(s$statistic)))
  expect_true(all(is.finite(mofia_score_test(f, by = "item")$statistic)))
})

test_that("a moderator far from 0 gets a warning and the centering remedy; centering makes the fit ok", {
  set.seed(34); n <- 400; yc <- rep(0:6, length.out = n); eta <- stats::rnorm(n); it <- paste0("y", 1:4)
  d <- data.frame(year = yc); d[it] <- sapply(1:4, function(j) .8 * eta + stats::rnorm(n, sd = .6))
  d$y1 <- d$y1 + .1 * yc
  make <- function(d) mofia_model(d, items = it, continuous = it, moderators = "year", threshold_moderation = "y1",
                                  var_moderation = FALSE, mean_moderation = FALSE)
  centered <- mofia(make(d)); expect_identical(centered$status, "ok")
  d$year <- d$year + 45000                               # e.g. a date in days
  expect_warning(m <- make(d), "'year' are far from 0 relative to their spread")
  st <- coef(centered); st["nu0[y1]"] <- st["nu0[y1]"] - 45000 * st["beta[y1,year]"]
  expect_warning(raw <- mofia(m, start = st), "centering it \\(or standardize = TRUE\\)")
  expect_identical(raw$status, "singular"); expect_null(raw$vcov)            # inference withheld, not invalid
  expect_equal(raw$loglik, centered$loglik, tolerance = 1e-8)
})

test_that("an exact likelihood ridge (joint rescaling of two factors) gets no Wald test", {
  n <- 25L; it <- paste0("y", 1:6); L0 <- c(.7, .8, .9, .6, 1, 1.2); L1 <- c(1, .8, 1.1, .8, .7, 1.05)
  delta <- c(.3, -.25); rcv <- .35; rv <- rep(.6, 6)
  Sg <- function(g) { lam <- if (g == 0) L0 else L1; A <- matrix(0, 6, 2); A[1:3, 1] <- lam[1:3]; A[4:6, 2] <- lam[4:6]
                      V <- diag(exp(g * delta)); V[1, 2] <- V[2, 1] <- rcv; A %*% V %*% t(A) + diag(rv) }
  set.seed(10)
  Ys <- lapply(0:1, function(g) { Q <- qr.Q(qr(cbind(1, matrix(stats::rnorm(n * 6), n, 6))))[, -1] * sqrt(n); Q %*% chol(Sg(g)) })
  d <- as.data.frame(do.call(rbind, Ys)); names(d) <- it; d$z <- rep(0:1, each = n)
  m <- suppressWarnings(mofia_model(d, loadings = "A =~ y1 + y2 + y3\nB =~ y4 + y5 + y6", continuous = it,
                                    moderators = "z", cov_param = "linear", loading_moderation = TRUE, var_moderation = TRUE,
                                    mean_moderation = FALSE))
  th <- MoFIA:::.mofia_start(m); th[] <- 0; pt <- m$par
  th[pt$block == "lambda0"] <- L0; th[pt$block == "lambda1"] <- L1 - L0; th[pt$block == "omega0"] <- log(rv)
  th[pt$block == "delta"] <- delta; th[pt$block == "r0"] <- rcv
  f <- suppressWarnings(mofia(m, start = th))
  expect_false(identical(f$status, "ok")); expect_null(f$vcov)
  expect_error(mofia_wald(f, "delta[A,z]"), "not converged|standard errors")
})

test_that("a shallow saddle of continuous items is a saddle; a Heywood case at an ok fit is named", {
  set.seed(55); n <- 100L; p <- 3L; it <- paste0("y", 1:p)
  Q <- qr.Q(qr(cbind(1, matrix(stats::rnorm(n * p), n, p))))[, -1] * sqrt(n)
  R <- matrix(.00045, p, p); diag(R) <- 1
  d <- as.data.frame(Q %*% chol(R)); names(d) <- it
  m <- mofia_model(d, items = it, continuous = it)
  s0 <- MoFIA:::.mofia_start(m); s0[] <- 0
  f <- suppressWarnings(mofia(m, start = s0))
  expect_identical(f$status, "saddle")
  set.seed(424); n <- 180L
  Q <- qr.Q(qr(cbind(1, matrix(stats::rnorm(n * p), n, p))))[, -1] * sqrt(n)
  S <- matrix(c(1, .7, .7, .7, 1, .39, .7, .39, 1), p, p)
  d <- as.data.frame(Q %*% chol(S)); names(d) <- it
  expect_warning(h <- mofia(mofia_model(d, items = it, continuous = it)), "residual variance of 'y1' \\(all cases\\) is 0 at the maximum")
  expect_identical(h$heywood, "y1"); expect_identical(h$status, "ok")
})

test_that("a moderator in calendar years does not make an identified model look aliased", {
  set.seed(11); n <- 400
  d <- data.frame(year = rep(2020:2023, each = n / 4)); eta <- stats::rnorm(n); it <- paste0("y", 1:4)
  d[it] <- sapply(1:4, function(j) (.4 + j / 5 + .01 * j * (d$year - 2020)) * eta + stats::rnorm(n))
  w <- character(0)
  m <- withCallingHandlers(mofia_model(d, items = it, continuous = it, moderators = "year", loading_moderation = TRUE,
                                       var_moderation = TRUE, mean_moderation = FALSE),
                           warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_s3_class(m, "mofia_model")
  expect_true(any(grepl("functional form", w)))
})

test_that("separation comes from the data only; a large fitted shift is a note, computed on observed cases", {
  set.seed(16); n <- 500; eta <- stats::rnorm(n); z <- c(rep(0, n - 16), rep(1, 16)); it <- c("a", "b", "c")
  d <- data.frame(z); d[it] <- sapply(1:3, function(j) eta + stats::rnorm(n, sd = .25))
  d$bin <- stats::rbinom(n, 1, stats::plogis(-1.5 + 1.1 * eta)); d$bin[z == 1] <- 0
  # an extreme group of a moderator of the item's loading but not its thresholds is not separation; it is a warning
  # when the model is built (the likelihood may have no finite maximum), and here the fit is finite
  expect_warning(m <- mofia_model(d, items = c(it, "bin"), continuous = it, moderators = "z", loading_moderation = "bin",
                                  mean_moderation = FALSE, var_moderation = FALSE),
                 "Item 'bin' has all 16 responses with z = 1 in its lowest category: the loading depends on that moderator")
  f <- mofia(m)
  expect_null(f$separation); expect_null(f$large_shift)
  mk <- function(x, y) {
    set.seed(12); n <- length(x); eta <- stats::rnorm(n); d <- data.frame(x = x, y = y)
    d[it] <- replicate(3, eta + stats::rnorm(n, sd = .7))
    mofia_model(d, items = c(it, "y"), continuous = it, moderators = "x", threshold_moderation = "y", mean_moderation = FALSE,
                var_moderation = FALSE)
  }
  # complete separation in a binary moderator (the item is a function of it): no case informs the item, so its
  # threshold, its threshold effect and its loading are all flagged, each row with both groups' evidence
  w <- character(0)
  s3 <- withCallingHandlers(mofia(mk(rep(0:1, each = 100), rep(0:1, each = 100))),
                            warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_identical(stats::setNames(s3$separation$role, s3$separation$parameters),
                   c("tau[y,1]" = "diverges", "beta[y,x]" = "diverges", "lambda0[y,eta]" = "not_informed"))
  expect_match(s3$separation$evidence, "x = 0 .* x = 1")
  expect_identical(sum(grepl("^Separation", w)), 1L)
  # a large finite slope with overlap: a note, not separation
  x <- c(rep(-1, 100), rep(0, 100), rep(1, 100), -.0001, .0001); y <- c(rep(0, 100), rep(0:1, 50), rep(1, 100), 1, 0)
  f1 <- suppressWarnings(mofia(mk(x, y)))
  expect_null(f1$separation); expect_identical(f1$large_shift$parameters, "beta[y,x]")
  # an extreme moderator value of a case without the item's response does not count
  set.seed(5); x <- rep(c(-1, 0, 1), length.out = 301); y <- stats::rbinom(301, 1, .5); x[301] <- 10000; y[301] <- NA
  f4 <- suppressWarnings(mofia(mk(x, y)))
  expect_null(f4$separation); expect_null(f4$large_shift)
})

test_that("the score screen does not depend on the origin of a moderator; a lone untestable candidate has df 0", {
  set.seed(602); n <- 400; days <- sample(-2:2, n, TRUE); z <- stats::rnorm(n); eta <- stats::rnorm(n); it <- paste0("y", 1:5)
  y <- sapply(it, function(i) eta + stats::rnorm(n)); y[, 1] <- y[, 1] + .3 * days; colnames(y) <- it
  d <- data.frame(y, z, day = days)
  stat <- function(shift) {
    d$day <- d$day + shift
    f <- suppressWarnings(mofia(mofia_model(d, items = it, continuous = it, moderators = c("day", "z"),
                                            mean_moderation = FALSE, var_moderation = FALSE)))
    mofia_score_test(f, c("beta[y1,day]", "beta[y1,z]"), by = "item")
  }
  s0 <- stat(0); s3 <- stat(30000)
  expect_identical(s0$df, 2); expect_identical(s3$df, 2); expect_identical(s3$not_tested, "")
  expect_equal(s3$statistic, s0$statistic, tolerance = 1e-4)
  d$z <- rep(c(0, 1), length.out = n); d$y1[d$z == 1] <- NA
  f <- mofia(mofia_model(d, items = it, continuous = it, moderators = c("day", "z"), mean_moderation = FALSE, var_moderation = FALSE))
  s1 <- mofia_score_test(f, "beta[y1,z]", by = "item")
  expect_identical(s1$df, 0); expect_identical(s1$not_tested, "beta[y1,z]"); expect_true(is.na(s1$statistic))
})

test_that("small guards: ambiguous names, small-unit moderators in LR tests, binary alias far from 0", {
  set.seed(1); n <- 200; d <- data.frame(a = stats::rnorm(n), "a,b" = stats::rnorm(n), "b,c" = stats::rbinom(n, 1, .5),
                                       c = stats::rbinom(n, 1, .5), check.names = FALSE)
  d$y3 <- d$a + stats::rnorm(n); d$y4 <- d$a + stats::rnorm(n)
  expect_error(mofia_model(d, items = c("a", "a,b", "y3", "y4"), continuous = c("a", "a,b", "y3", "y4"),
                           moderators = c("b,c", "c"), threshold_moderation = list(a = "b,c", "a,b" = "c")), "ambiguous")
  set.seed(11); n <- 400; z <- stats::rbinom(n, 1, .5); g <- stats::rnorm(n); it <- paste0("y", 1:5)
  y <- sapply(it, function(j) g + stats::rnorm(n, sd = .7)); y[, 2] <- y[, 2] + 1.5 * z; colnames(y) <- it
  right <- data.frame(z = z * 1e-9, y); wrong <- right; wrong$z <- sample(right$z)
  fm <- function(dat, w) suppressWarnings(mofia(mofia_model(dat, items = it, continuous = it, moderators = "z",
                                                            mean_moderation = FALSE, var_moderation = FALSE, threshold_moderation = w)))
  expect_error(mofia_lrt(fm(wrong, "y1"), fm(right, it[1:2])), "moderator values differ")
  set.seed(11); n <- 180L; zz <- rep(c(0, 1), n / 2); eta <- stats::rnorm(n); it4 <- paste0("y", 1:4)
  d <- data.frame(x = 20240101 + zz); d[it4] <- sapply(1:4, function(j) (.4 + j / 5) * eta + stats::rnorm(n))
  expect_error(suppressWarnings(mofia_model(d, items = it4, continuous = it4, moderators = "x", mean_moderation = FALSE,
                                            var_moderation = TRUE, loading_moderation = TRUE)), class = "mofia_identification_error")
})

test_that("Heywood screen uses the conditional variance, and the boundary note reaches later inference", {
  set.seed(64); n <- 360; x <- rep(-2:2, length.out = n); e <- stats::rnorm(n); it <- paste0("y", 1:4)
  d <- data.frame(x); d[it] <- sapply(1:4, function(j) (.5 + .1 * j) * e + stats::rnorm(n, sd = .6))
  d$y1 <- d$y1 + 1000 * d$x                             # a modeled mean shift inflates y1's observed variance only
  f <- mofia(mofia_model(d, items = it, continuous = it, moderators = "x", mean_moderation = FALSE, var_moderation = FALSE,
                         threshold_moderation = "y1"))
  expect_null(f$heywood)
  set.seed(424); n <- 180L; p <- 3L; it <- paste0("y", 1:p)
  Q <- qr.Q(qr(cbind(1, matrix(stats::rnorm(n * p), n, p))))[, -1] * sqrt(n)
  S <- matrix(c(1, .7, .7, .7, 1, .39, .7, .39, 1), p, p)
  d <- as.data.frame(Q %*% chol(S)); names(d) <- it
  h <- suppressWarnings(mofia(mofia_model(d, items = it, continuous = it)))
  expect_identical(h$heywood, "y1")
  expect_error(mofia_wald(h, "omega0[y1]"), "boundary")          # a verified boundary: no Wald test of it
  expect_warning(confint(h, "omega0[y1]"), "Heywood case")
  expect_output(print(summary(h)), "Heywood case")
  expect_output(print(h), "Heywood case")
})

test_that("WLE with very steep items: the maximum with the larger weighted likelihood, logit and probit", {
  skip_on_cran()                                     # about 6 s
  g <- all_patterns(5); m <- mofia_model(g, items = names(g)); b <- c(.745, 1.733, -1.053, -1.141, -.803)
  for (link in c("logit", "probit")) {
    a <- c(5000, 1.02, 1.42, .95, 1.14)
    cf <- c(stats::setNames(a, paste0("lambda0[i", 1:5, ",eta]")), stats::setNames(a * b, paste0("tau[i", 1:5, ",1]")))
    w <- mofia_scores(fixed_fit(m, cf, link), "WLE")
    lp <- function(t, upper) if (link == "logit") stats::plogis(t, lower.tail = !upper, log.p = TRUE)
                             else stats::pnorm(t, lower.tail = !upper, log.p = TRUE)
    lf <- function(t) if (link == "logit") stats::dlogis(t, log = TRUE) else stats::dnorm(t, log = TRUE)
    for (r in c(1, 2, 32)) {                            # all low, one endorsed, all endorsed
      y <- unlist(g[r, ])
      H <- function(x) {                                # Warm's adjusted score, binary items, in log space
        t <- a * (x - b); l1 <- lp(t, FALSE); l0 <- lp(t, TRUE); f <- lf(t)
        I <- a^2 * exp(2 * f - l1 - l0)                  # a^2 f^2 / (P (1 - P))
        J <- if (link == "logit") a * (1 - 2 * exp(l1)) * I else -a * t * I
        sum(a * ifelse(y == 1, exp(f - l1), -exp(f - l0))) + sum(J) / (2 * sum(I))
      }
      xs <- sort(unique(c(seq(-12, 12, .02), b[1] + seq(-55, 55, .05) / a[1]))); v <- vapply(xs, H, 1)
      ix <- which(head(v, -1) > 0 & tail(v, -1) <= 0)
      rt <- vapply(ix, function(j) stats::uniroot(H, xs[j + 0:1], tol = 1e-13)$root, 1)
      W <- vapply(rt, function(x) { if (x == rt[1]) return(0)
        pts <- sort(unique(c(seq(rt[1], x, length.out = 2001), b[1] + seq(-10, 10, .01) / a[1])))
        pts <- pts[pts >= rt[1] & pts <= x]; sum(vapply(seq_len(length(pts) - 1), function(k)
          stats::integrate(Vectorize(H), pts[k], pts[k + 1], rel.tol = 1e-10)$value, 1)) }, 1)
      expect_equal(w$eta[r], rt[which.max(W)], tolerance = 1e-6, label = paste(link, r))
    }
  }
})

test_that("a scale() defined where the formula was written is not taken for base::scale", {
  set.seed(938); n <- 400; d <- data.frame(x = stats::runif(n, 1, 10)); y <- paste0("y", 1:4)
  eta <- .3 * d$x + stats::rnorm(n); d[y] <- replicate(4, eta + stats::rnorm(n))
  local({
    scale <- function(x) x / 10
    f <- mofia(mofia_model(d, items = y, continuous = y, moderators = ~ scale(x), var_moderation = FALSE))
    expect_equal(predict(f, head(d, 2))[, 1], head(predict(f)[, 1], 2))
  })
})

test_that("separation of a parameter whose item name has a comma refuses its Wald test; anova() names the model", {
  ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession", "Sorcery", "HauntedPlaces")
  set.seed(3); d <- parabelief; d[["sep, item"]] <- ifelse(d$Male == 0, stats::rbinom(nrow(d), 1, .4), 0)
  mk <- function(free) suppressWarnings(mofia(mofia_model(d, items = c(ub, "sep, item"), moderators = c("Age", "Male"),
                                                          threshold_moderation = if (free) "sep, item" else NULL)))
  f <- mk(TRUE); f0 <- mk(FALSE)
  expect_identical(f$separation$parameters, "beta[sep, item,Male]")
  expect_error(mofia_wald(f, "beta[sep, item,Male]"), "No Wald test: beta\\[sep, item,Male\\] has no estimate")
  # the comparison is not available (the supremum of the separated fit is not verified), and says which model
  expect_error(anova(f0, f), "'f' has separation \\(sep, item;", class = "mofia_lrt_unavailable")
})

test_that("a failed last random start keeps its row, with no log-likelihood", {
  set.seed(88); n <- 150; it <- paste0("y", 1:6); a <- stats::rnorm(n); b <- .35 * a + stats::rnorm(n)
  d <- data.frame(x = sample(c(0, 10), n, TRUE)); d[it] <- sapply(1:6, function(j) (if (j <= 3) a else b) + stats::rnorm(n, sd = .5))
  m <- mofia_model(d, loadings = "A =~ y1 + y2 + y3\nB =~ y4 + y5 + y6", moderators = "x", continuous = it,
                   cor_moderation = TRUE, cov_param = "linear", mean_moderation = FALSE, var_moderation = FALSE)
  st <- MoFIA:::.mofia_start(m)
  ok <- function() MoFIA:::.structural(MoFIA:::.unpack(MoFIA:::.perturb_start(st, m), m), m)$ok
  for (seed in 1:200) { set.seed(seed); if (ok() && !ok()) break }
  set.seed(seed); f <- suppressMessages(mofia(m, starts = 3))
  expect_identical(nrow(f$starts), 3L)
  expect_true(is.na(f$starts$logLik[3])); expect_false(is.na(f$starts$dropped[3]))
  expect_true(is.finite(f$starts$logLik[2])); expect_true(is.na(f$starts$dropped[2]))
})

test_that("LR tests refuse models with different moderator values even beside a moderator in large units", {
  set.seed(11); n <- 400; x <- stats::rnorm(n, 0, 1e9); z <- stats::rbinom(n, 1, .5); g <- stats::rnorm(n)
  it <- paste0("y", 1:5); y <- sapply(1:5, function(j) g + stats::rnorm(n, sd = .7)); y[, 2] <- y[, 2] + 1.5 * z
  colnames(y) <- it; d <- data.frame(x, z, y); wrong <- d; wrong$z <- sample(z)
  fm <- function(dat, w) mofia(mofia_model(dat, items = it, continuous = it, moderators = c("x", "z"), mean_moderation = FALSE,
                                           var_moderation = FALSE, threshold_moderation = stats::setNames(rep(list("z"), length(w)), w)))
  sm <- fm(wrong, "y1"); lg <- fm(d, it[1:2])
  expect_error(mofia_lrt(sm, lg), "moderator values differ")
  expect_error(anova(sm, lg), "moderator values differ")
})

test_that("predictions with scale() arguments, logical moderators and non-finite terms", {
  set.seed(938); n <- 400; d <- data.frame(x = stats::runif(n, 1, 10)); eta <- .7 * d$x + stats::rnorm(n)
  y <- paste0("y", 1:4); d[y] <- replicate(4, eta + stats::rnorm(n))
  for (fo in list(~ base::scale(x, center = TRUE), ~ base::scale(x, center = FALSE), ~ base::scale(x, TRUE, FALSE),
                  ~ scale(x, TRUE, FALSE))) {
    f <- mofia(mofia_model(d, items = y, continuous = y, var_moderation = FALSE, moderators = fo))
    whole <- predict(f, d)[1:2, 1]
    expect_equal(predict(f, d[1:2, , drop = FALSE])[, 1], whole)
    expect_equal(unname(predict(f, d[1, , drop = FALSE])[, 1]), unname(whole[1]))
  }
  f <- mofia(mofia_model(d, items = y, continuous = y, var_moderation = FALSE, moderators = ~ I(1 / x)))
  expect_error(predict(f, data.frame(x = 0)), "'I\\(1/x\\)' are not finite")
  old <- options(contrasts = c("contr.sum", "contr.poly")); on.exit(options(old))
  set.seed(419); n <- 400; d <- data.frame(x = rep(c(0, 1), n / 2)); z <- .8 * d$x + stats::rnorm(n)
  d[y] <- replicate(4, z + stats::rnorm(n))
  f <- mofia(mofia_model(d, items = y, continuous = y, moderators = ~ x, var_moderation = FALSE))
  expect_equal(predict(f, data.frame(x = c(FALSE, TRUE))), predict(f, data.frame(x = c(0, 1))))
  d$x <- as.logical(d$x)
  g <- mofia(mofia_model(d, items = y, continuous = y, moderators = ~ x, var_moderation = FALSE))
  expect_equal(predict(g, data.frame(x = c(0, 1))), predict(g, data.frame(x = c(FALSE, TRUE))))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  p <- plot(g, type = "factors", moderator = "x")
  expect_equal(p$mean, as.vector(g$model$X[1:2, , drop = FALSE] %*% coef(g)[grepl("^gamma", names(coef(g)))]),
               tolerance = 1e-8)
})

test_that("mofia_invariance() keeps a fit when a later model cannot be built, and explains a missing comparison", {
  skip_on_cran()
  set.seed(632); n <- 900; x <- stats::rnorm(n); z <- stats::rbinom(n, 1, .5)
  a <- stats::rnorm(n, .2 * z); b <- .4 * a + stats::rnorm(n)
  d <- data.frame(x = x, z = z); it <- c("a1", "a2", "a3", "b1", "b2", "b3", "shared")
  for (j in 1:7) d[[it[j]]] <- (if (j <= 3) a else if (j <= 6) b else .7 * a + .6 * b) + stats::rnorm(n, sd = .65)
  L <- "A =~ a1+a2+a3+shared\nB =~ b1+b2+b3+shared"
  w <- character(0)
  inv <- withCallingHandlers(mofia_invariance(d, anchors = "shared", loadings = L, moderators = "z", continuous = it,
                                              var_moderation = FALSE),
                             warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_true(inv$scalar$converged); expect_null(inv$metric)
  expect_named(inv$errors, c("metric", "configural"))
  expect_true(any(grepl("anchor of its own", w)))
  inv2 <- suppressWarnings(mofia_invariance(d, anchors = "a2", items = it[1:3], moderators = "z", continuous = it[1:3],
                                            fit_args = list(compute_se = FALSE), scaled = FALSE))
  expect_null(inv2$anova); expect_match(inv2$comparison_note, "compute_se = FALSE")
  expect_true(any(grepl("No comparison: 'scalar' was fitted with compute_se = FALSE", capture.output(print(inv2)), fixed = TRUE)))
  expect_error(mofia_invariance(d, anchors = "a2", items = it[1:3], continuous = it[1:3]), "at least one moderator")
  r <- mofia_invariance(d, anchors = "a1", items = it[1:3], factors = ".rcMood", continuous = it[1:3], moderators = "z",
                        identification = "marker")
  expect_true(r$configural$converged); expect_false(is.null(r$anova))
})

test_that("plot(type = 'items', factor =) uses the moderated items of that factor by default", {
  set.seed(8); n <- 400; z <- stats::rnorm(n); f1 <- stats::rnorm(n); f2 <- stats::rnorm(n)
  d <- data.frame(z = z); d[paste0("y", 1:3)] <- replicate(3, f1 + stats::rnorm(n))
  d[paste0("y", 4:6)] <- replicate(3, f2 + stats::rnorm(n))
  d$shared <- (1 + .3 * z) * f1 + (.8 - .4 * z) * f2 + stats::rnorm(n)
  f <- mofia(mofia_model(d, moderators = "z", continuous = names(d)[-1],
                         loadings = list(A = c("y1", "y2", "y3", "shared"), B = c("y4", "y5", "y6", "shared"))))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  v <- plot(f, "items", factor = "B")                  # no item is moderated: the items that load on B
  expect_setequal(unique(v$item), c("y4", "y5", "y6", "shared"))
})

# Delta review 2 ---------------------------------------------------------------------------------------------------

test_that("an item answered by one group only: the group effect is not tested, whatever the group coding", {
  set.seed(11); n <- 400; group <- stats::rbinom(n, 1, .5); x <- stats::rnorm(n); eta <- stats::rnorm(n)
  it <- paste0("q", 1:5)
  y <- sapply(1:5, function(j) findInterval((.6 + j / 8) * eta + (if (j == 1) .3 * x else 0) + stats::rlogis(n),
                                            c(-1.5, -.4, .5, 1.3)))
  colnames(y) <- it; y[group == 0, 1] <- NA; d <- data.frame(y, group, x)
  cs <- c("beta[q1,group]", "beta[q1,x]")
  res <- lapply(list(group, 1 - group), function(g) {
    d$group <- g
    f <- mofia(mofia_model(d, items = it, moderators = c("x", "group"), mean_moderation = FALSE, var_moderation = FALSE))
    suppressWarnings(mofia_score_test(f, cs, by = "item"))
  })
  for (s in res) { expect_identical(s$df, 1); expect_identical(s$not_tested, "beta[q1,group]") }
  expect_equal(res[[1]]$statistic, res[[2]]$statistic, tolerance = 1e-6)
})

test_that("a single factor with two indicators is refused without moderation and warned about with it", {
  set.seed(18); n <- 40; e <- stats::rnorm(n)
  d <- data.frame(y1 = 100 * (e + stats::rnorm(n, sd = .7)), y2 = 100 * (.8 * e + stats::rnorm(n, sd = .7)))
  expect_error(mofia_model(d, items = names(d), continuous = names(d)), class = "mofia_identification_error")
  d$z <- rep(0:1, length.out = n)
  expect_warning(mofia_model(d, items = c("y1", "y2"), continuous = c("y1", "y2"), moderators = "z"),
                 "only 2 indicator\\(s\\); its loadings are identified only through the moderation")
  # residual-variance moderation also identifies them (variance lambda^2 + exp(a + b x) at several x)
  expect_warning(m <- mofia_model(d, items = c("y1", "y2"), continuous = c("y1", "y2"), moderators = "z",
                                  mean_moderation = FALSE, var_moderation = FALSE, resvar_moderation = "y1"),
                 "or of its items' residual variances", class = "mofia_identification_warning")
  expect_identical(m$identification_issues$status, "identified_by_moderation")
})

test_that("a two-indicator categorical factor is left to the fit: logit link shape, probit singular", {
  set.seed(5); n <- 300; e <- stats::rnorm(n)
  d <- data.frame(y1 = cut(1.3 * e + stats::rlogis(n), c(-Inf, -1, .3, 1.5, Inf), labels = FALSE),
                  y2 = cut(2.1 * e + stats::rlogis(n), c(-Inf, -1.2, 0, 1.8, Inf), labels = FALSE))
  expect_warning(m <- mofia_model(d, items = names(d)), "shape of the logistic link",
                 class = "mofia_identification_warning")
  expect_identical(m$identification_issues$status, "identified_by_functional_form")
  f <- suppressWarnings(mofia(m, link = "probit"))
  expect_identical(f$status, "singular"); expect_null(f$vcov)
})

test_that("a residual variance at its boundary in one group is named, and its tests carry the note", {
  set.seed(3); ng <- 90; z <- rep(0:1, each = ng); eta <- stats::rnorm(2 * ng)
  d <- data.frame(z = z, y1 = .9 * eta + stats::rnorm(2 * ng, sd = ifelse(z == 1, .05, .6)),
                  y2 = .8 * eta + stats::rnorm(2 * ng, sd = .7), y3 = .7 * eta + stats::rnorm(2 * ng, sd = .7))
  it <- c("y1", "y2", "y3")
  expect_warning(f <- mofia(mofia_model(d, items = it, continuous = it, moderators = "z", mean_moderation = FALSE,
                                        var_moderation = FALSE, threshold_moderation = TRUE, loading_moderation = TRUE, resvar_moderation = TRUE)),
                 "'y1' \\(z = 1\\) is 0 at the maximum.*omega\\[y1,z\\] has no standard error")
  expect_identical(f$heywood, "y1")
  expect_error(mofia_wald(f, "omega[y1,z]"), "omega\\[y1,z\\] is at the boundary")
  if (requireNamespace("generics", quietly = TRUE))   # a suggested package
    expect_warning(generics::tidy(f, conf.int = TRUE), "Heywood case")
  # the baseline is group 0's residual variance, estimated from its cases alone: no note
  expect_no_warning(confint(f, "omega0[y1]"))
  expect_output(print(summary(f)), "'y1' \\(z = 1\\).*log var\\(\\.y1\\) ~ z \\(omega\\[y1,z\\]\\) has no standard error")
  # a model comparison names the same parameters
  f0 <- suppressWarnings(mofia(mofia_model(d, items = it, continuous = it, moderators = "z", mean_moderation = FALSE,
                                           var_moderation = FALSE, threshold_moderation = TRUE, loading_moderation = FALSE, resvar_moderation = TRUE)))
  # both have the same verified boundary, and the tested parameters are not at it: the test as usual, without warning
  w <- character(0)
  lr <- withCallingHandlers(mofia_lrt(f0, f), warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_length(grep("Heywood", w), 0)
  expect_false(is.na(lr$p_value)); expect_null(lr$reason)
  expect_output(print(lr), "Both models have the residual variance of 'y1' \\(z = 1\\) at 0")
  # coded the other way round, the baseline is the boundary group's: noted as well
  d$z <- 1 - d$z
  f <- suppressWarnings(mofia(mofia_model(d, items = it, continuous = it, moderators = "z", mean_moderation = FALSE,
                                          var_moderation = FALSE, threshold_moderation = TRUE, loading_moderation = TRUE, resvar_moderation = TRUE)))
  expect_setequal(MoFIA:::.heywood_pars(f), c("omega0[y1]", "omega[y1,z]"))
})

test_that("factor-variance and correlation moderation tests do not depend on the moderator's origin (marker)", {
  skip_on_cran()
  set.seed(602); n <- 700; day <- sample(0:2, n, TRUE) - 1; u <- stats::rnorm(n); v <- stats::rnorm(n)
  r <- tanh(.3 + .45 * day); a <- exp(.35 * day) * u; b <- r * u + sqrt(1 - r^2) * v; it <- paste0("y", 1:8)
  y <- sapply(1:8, function(j) if (j <= 4) (.6 + j / 8) * a + stats::rnorm(n, sd = .7) else (.7 + (j - 4) / 8) * b + stats::rnorm(n, sd = .7))
  colnames(y) <- it; d <- data.frame(y, day)
  cs <- c("delta[A,day]", "zcor1[A,B,day]")
  st <- sapply(c(0, 20000), function(shift) {
    d$day <- day + shift
    f <- suppressWarnings(mofia(mofia_model(d, loadings = list(A = it[1:4], B = it[5:8]), moderators = "day",
                                            mean_moderation = FALSE, var_moderation = FALSE, identification = "marker",
                                            continuous = it)))
    s <- mofia_score_test(f, cs); s$statistic[match(cs, s$test)]
  })
  expect_true(all(is.finite(st)))
  expect_equal(st[, 2], st[, 1], tolerance = 1e-4)
})

test_that("tidy(), confint(), score and LR tests carry the notes the fit already has", {
  set.seed(424); n <- 180L; it <- paste0("y", 1:3)
  Q <- qr.Q(qr(cbind(1, matrix(stats::rnorm(n * 3), n, 3))))[, -1] * sqrt(n)
  S <- matrix(c(1, .7, .7, .7, 1, .39, .7, .39, 1), 3, 3)
  d <- as.data.frame(Q %*% chol(S)); names(d) <- it; d$x <- rep(0:1, length.out = n)
  m <- function(rm = FALSE) mofia_model(d, items = it, continuous = it, moderators = "x", mean_moderation = FALSE,
                                        var_moderation = FALSE, resvar_moderation = rm)
  f <- suppressWarnings(mofia(m()))
  expect_identical(f$heywood, "y1")
  if (requireNamespace("generics", quietly = TRUE))   # a suggested package
    expect_warning(generics::tidy(f), "Heywood case: omega0\\[y1\\]")
  expect_warning(confint(f, "omega0[y1]"), "Heywood case")
  expect_error(mofia_score_test(f, candidates = "omega[y1,x]"), "verified boundary")   # not available at a boundary
  larger <- suppressWarnings(mofia(m("y1"), start = coef(f)))
  w <- character(0)
  lr <- withCallingHandlers(mofia_lrt(f, larger), warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_identical(sum(grepl("has a Heywood case", w)), 0L)            # verified boundaries: the result says it
  # y1 at 0 in both fits, and the tested omega[y1,x] is at that boundary: a test of the boundary itself, no p-value
  expect_true(is.na(lr$p_value)); expect_identical(lr$reason, "boundary_tested")
  expect_output(print(lr), "the test is about the boundary itself")
})
