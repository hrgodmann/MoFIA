# Regression tests for the pre-CRAN statistical audit of 276c493 (tempAI/statistical-audit-276c493/REPORT.md,
# findings A1-A5; the data and models are those of its replay.R).

skip_extended_on_cran()                 # see helper-extended.R

quiet_a <- function(expr) suppressMessages(suppressWarnings(expr))
items_a <- paste0("y", 1:5)

# A1: the review's null design (binary g, five continuous items, a positive pair y1, y2), with and without a loading
# moderation of y1
a1_fits <- function(seed, pair = TRUE) {
  set.seed(seed); n <- 300; g <- rep(0:1, each = n / 2); eta <- stats::rnorm(n, .35 * g, exp(.3 * g))
  d <- data.frame(sapply(c(1, .95, .8, 1.15, .85), function(l) l * eta + stats::rnorm(n, sd = .85)), g)
  names(d) <- c(items_a, "g")
  f <- function(alt) quiet_a(mofia(mofia_model(d, items = items_a, continuous = TRUE, moderators = "g",
                                               loading_moderation = if (alt) "y1",
                                               rescor = if (pair) list(items = items_a[1:2]))))
  list(a = f(FALSE), b = f(TRUE))
}

test_that("A1: with the residual correlation at its bound in one fit only, the SB2010 test is reported, with a note", {
  for (s in list(c(62784, "fit1"), c(62516, "fit0"), c(62518, "fit1"))) {    # 62518: SB2001 divisor negative
    ab <- a1_fits(as.numeric(s[1])); a <- ab$a; b <- ab$b
    expect_true(a$converged && b$converged)
    both <- quiet_a(mofia_lrt(a, b, sb2010 = TRUE))
    expect_identical(both$psi_at_bound[1], s[2])
    expect_identical(both$test, c("Satorra-Bentler (2001)", "Satorra-Bentler (2010)"))
    expect_true(is.na(both$p_value[1])); expect_identical(both$reason[1], "rescor_bound_one")   # 2001: withheld
    p10 <- both$p_value[2]; expect_true(is.finite(p10)); expect_true(is.na(both$reason[2]))
    def <- quiet_a(mofia_lrt(a, b))                                          # sb2010 = FALSE: the 2010 test instead
    expect_identical(def$test, "Satorra-Bentler (2010)")
    expect_equal(def$p_value, p10, tolerance = 1e-10)
    expect_match(attr(def, "note"), "bound \\(0\\) in one model only")
    expect_match(paste(capture.output(print(def)), collapse = " "), "Satorra-Bentler \\(2010\\) test is reported")
    av <- quiet_a(anova(a, b))
    expect_equal(av$`Pr(>Chisq)`[2], p10, tolerance = 1e-10)
    expect_match(paste(attr(av, "heading"), collapse = " "), "bound \\(0\\) in one model only")
    raw <- quiet_a(mofia_lrt(a, b, scaled = FALSE))                          # the raw LR is kept
    expect_equal(raw$p_value, stats::pchisq(raw$LR, 1, lower.tail = FALSE))
  }
})

test_that("A1: an unavailable SB2010 gives no p-value, with a reason, in both APIs", {
  ab <- a1_fits(62784); a <- ab$a; b <- ab$b
  testthat::local_mocked_bindings(.scaling_at = function(fit, theta)
    list(scaling = c(exact = NA_real_, reduced = NA_real_), df = NA_integer_, status = "singular"), .package = "MoFIA")
  def <- quiet_a(mofia_lrt(a, b))
  expect_identical(def$test, "Satorra-Bentler (2010)")
  expect_true(is.na(def$p_value)); expect_identical(def$reason, "sb2010_unavailable")
  expect_match(attr(def, "note"), "not available")
  av <- quiet_a(anova(a, b))
  expect_true(is.na(av$`Pr(>Chisq)`[2]))
  expect_match(paste(attr(av, "heading"), collapse = " "), "not available")
})

test_that("A1: both fits at the bound equal the models without the pair; interior fits keep SB2001", {
  ab <- a1_fits(62701); np <- a1_fits(62701, pair = FALSE)
  expect_identical(c(ab$a$rescor$status, ab$b$rescor$status), c("boundary", "boundary"))
  t1 <- quiet_a(mofia_lrt(ab$a, ab$b)); t0 <- quiet_a(mofia_lrt(np$a, np$b))
  expect_identical(t1$test, "Satorra-Bentler (2001)"); expect_identical(t1$psi_at_bound, "both")
  expect_equal(t1$statistic, t0$statistic, tolerance = 1e-4); expect_equal(t1$p_value, t0$p_value, tolerance = 1e-4)
  expect_null(attr(t1, "note"))
  ab <- a1_fits(62700)
  expect_identical(c(ab$a$rescor$status, ab$b$rescor$status), c("interior", "interior"))
  t2 <- quiet_a(mofia_lrt(ab$a, ab$b))
  expect_identical(t2$test, "Satorra-Bentler (2001)"); expect_true(is.finite(t2$p_value)); expect_null(attr(t2, "note"))
})

# A2: the audit's seed 531 design (two factors; F's marker y1 in the small, y5 in the large model)
a2_data <- function() {
  set.seed(531); n <- 550; g <- rep(0:1, n / 2); u <- stats::rnorm(n); v <- .4 * u + stats::rnorm(n)
  Y <- sapply(list(.55 * u + v, v, v, v, .80 * u + v, u, u, u), function(z) z + stats::rnorm(n, sd = .85))
  d <- as.data.frame(Y); names(d) <- paste0("y", 1:8); d$g <- g
  d
}

test_that("A2: a restricted model that the larger one cannot represent is refused by both APIs", {
  d <- a2_data(); it <- paste0("y", 1:8)
  mk <- function(small) quiet_a(mofia(mofia_model(
    d, items = it, continuous = TRUE, moderators = "g", loadings = list(F = it[c(if (small) 1 else 5, 6:8)], G = it[1:5]),
    identification = "marker", markers = c(F = if (small) "y1" else "y5", G = "y2"), threshold_moderation = if (!small) "y8")))
  a <- mk(TRUE); b <- mk(FALSE)
  expect_true(all(names(coef(a)) %in% names(coef(b))))                 # names alone would accept it
  expect_error(mofia_lrt(a, b), "not nested")
  expect_error(anova(a, b), "not nested")
  valid <- quiet_a(mofia(mofia_drop(b, "beta[y8,g]")))                  # the genuine restriction is accepted
  p <- quiet_a(mofia_lrt(valid, b))$p_value
  expect_gt(p, .3); expect_lt(p, .45)
  expect_s3_class(quiet_a(anova(valid, b)), "anova")
})

test_that("A2: an added loading and an equivalent item order are accepted", {
  set.seed(77); n <- 400; f1 <- stats::rnorm(n); f2 <- .3 * f1 + stats::rnorm(n)
  d <- data.frame(y1 = f1 + stats::rnorm(n), y2 = .8 * f1 + stats::rnorm(n), y3 = .9 * f1 + stats::rnorm(n),
                  y4 = .7 * f1 + .3 * f2 + stats::rnorm(n), y5 = f2 + stats::rnorm(n), y6 = .8 * f2 + stats::rnorm(n),
                  y7 = .9 * f2 + stats::rnorm(n))
  it <- names(d)
  small <- quiet_a(mofia(mofia_model(d, items = it, continuous = TRUE, loadings = list(A = it[1:4], B = it[5:7]))))
  big <- quiet_a(mofia(mofia_model(d, items = it, continuous = TRUE, loadings = list(A = it[1:4], B = it[4:7]))))
  expect_s3_class(quiet_a(mofia_lrt(small, big)), "mofia_lrt")
  expect_s3_class(quiet_a(anova(small, big)), "anova")
  rev_small <- quiet_a(mofia(mofia_model(d, items = rev(it), continuous = TRUE, loadings = list(A = it[1:4], B = it[5:7]))))
  t1 <- quiet_a(mofia_lrt(rev_small, big)); t0 <- quiet_a(mofia_lrt(small, big))
  expect_equal(t1$LR, t0$LR, tolerance = 1e-6)
})

ordinal_a <- function(n) {
  set.seed(1); g <- rep(0:1, length.out = n); x <- round(stats::rnorm(n), 3)
  eta <- stats::rnorm(n, .4 * g, exp(.15 * g))
  item <- function(a, t) findInterval(a + stats::rlogis(n), t)
  data.frame(g, x, y1 = item(1.2 * eta, c(-1, 0, 1)), y2 = item(eta, c(-.5, .7)),
             y3 = item(1.4 * eta + .6 * g, c(-1, .2, 1.1)), y4 = item(.9 * eta, c(-.3, .8)))
}

test_that("A3: fewer than 3 quadrature nodes are refused; the check rule is always finer", {
  m <- mofia_model(ordinal_a(500), items = items_a[1:4], moderators = "g")
  expect_error(mofia(m, nq = 1), "at least 3")
  set.seed(22); n <- 300; x <- stats::rnorm(n); eta <- stats::rnorm(n, .2 * x)
  d <- data.frame(sapply(1:5, function(j) eta + stats::rnorm(n)), x); names(d) <- c(items_a, "x")
  mc <- mofia_model(d, items = items_a, continuous = TRUE, moderators = "x")
  expect_error(mofia(mc, nq = 2), "at least 3")
  for (bad in list(2.5, NA, Inf, c(3, 5), "7")) expect_error(mofia(mc, nq = bad), "nq")
  f <- quiet_a(mofia(mc))
  expect_identical(f$nq, 7)                                                # the default is unchanged
  expect_error(mofia_loglik(f, nq = 2), "at least 3")
  expect_equal(mofia_loglik(f, nq = 3), f$loglik, tolerance = 1e-6)        # exact adaptation: 3 nodes suffice
  for (D in 1:6) for (nq in 3:60) expect_gt(MoFIA:::.nq_finer(nq, D), nq)
})

test_that("A4: an adaptation that does not settle is reported, also for a fit", {
  d <- expand.grid(y1 = 0:1, y2 = 0:1, y3 = 0:1)
  m <- mofia_model(d, items = names(d), sparse = 0)
  t <- stats::setNames(c(-.1, .2, 1, 16, 11.2, 20.8), m$par$name)
  expect_warning(v <- mofia_loglik(m, t, nq = 15), "did not settle")       # the audit's fixed-parameter example
  ad <- MoFIA:::.mofia_adapt(t, m, "logit", MoFIA:::.mofia_nodes(15, 1), maxit = 3)   # forced exhaustion
  expect_false(attr(ad, "converged"))
  expect_gt(attr(ad, "change"), 1e-6)
  t2 <- stats::setNames(c(-.1, .2, 1, 1.6, 1.1, 2.1), m$par$name)            # a case that settles
  ad2 <- MoFIA:::.mofia_adapt(t2, m, "logit", MoFIA:::.mofia_nodes(15, 1))
  expect_true(attr(ad2, "converged"))
  expect_silent(mofia_loglik(m, t2, nq = 15))
  # a fit whose adaptation at the solution does not settle is not a verified maximum
  orig <- MoFIA:::.mofia_adapt
  testthat::local_mocked_bindings(.mofia_adapt = function(...) { a <- orig(...); attr(a, "converged") <- FALSE; a },
                                  .package = "MoFIA")
  mo <- mofia_model(ordinal_a(300), items = items_a[1:4])
  f <- quiet_a(mofia(mo))
  expect_false(f$converged)
  expect_true(isTRUE(f$adapt_unsettled))
})

test_that("A5: separation is masked in vcov(), shown by glance(), and the warning matches the Wald behaviour", {
  d <- ordinal_a(600); d$y4[d$g == 1] <- 0L
  w <- character(0)
  f <- withCallingHandlers(mofia(mofia_model(d, items = items_a[1:4], moderators = "g", threshold_moderation = "y4")),
                           warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
  nm <- "beta[y4,g]"
  expect_true(nm %in% f$separation$parameters)
  for (k in c("ML", "MLR", "MLF")) {
    V <- vcov(f, k)
    expect_true(all(is.na(V[nm, ]))); expect_true(all(is.na(V[, nm])))
    other <- setdiff(rownames(V), nm); expect_true(all(is.finite(diag(V)[other])))
  }
  if (requireNamespace("generics", quietly = TRUE)) expect_true(generics::glance(f)$separation)
  sw <- grep("^Separation", w, value = TRUE)
  expect_match(sw, "Wald tests that include them are refused")
  expect_false(grepl("Wald, likelihood-ratio and score tests", sw))
  expect_s3_class(quiet_a(mofia_wald(f, "gamma[eta,g]")), "mofia_wald")   # a Wald test of an unaffected parameter
})

test_that("A5: tidy() gives no p-values for a fit whose finer-rule check failed, and says so", {
  skip_if_not_installed("generics")
  d <- utils::read.csv(test_path("fixtures", "ordinal_steep.csv"))
  m <- quiet_a(mofia_model(d, items = paste0("o", 1:5), moderators = "Age", standardize = TRUE))
  f <- quiet_a(mofia(m, nq = 241, accuracy = 1e-9))
  expect_true(isTRUE(f$quadrature_failed)); expect_false(f$converged)
  expect_warning(x <- generics::tidy(f), "not a verified maximum")
  expect_true(all(is.na(x$p.value))); expect_true(all(is.na(x$statistic)))
  expect_true(any(is.finite(x$std.error)))
})
