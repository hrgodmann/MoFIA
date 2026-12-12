# Separation and what it takes from the model (audit S9, S10; reviews of 11 December 2026): flags with roles from the
# item's design on the informative rows, tests that involve flagged parameters, likelihood-ratio and score tests of a
# separated fit, and the diagnostics of extreme estimates and small groups (S4).

sep_data <- function(seed = 1, N = 600) {
  ord <- function(a, tau) findInterval(a + stats::rlogis(length(a)), tau)
  set.seed(seed); z <- rep(0:1, each = N / 2); eta <- stats::rnorm(N, .3 * z)
  d <- data.frame(z, y1 = ord(1.2 * eta, c(-1, 0, 1)), y2 = ord(eta, c(-.5, .5)), y3 = ord(1.4 * eta, c(-1, .2, 1.1)),
                  y4 = ord(.9 * eta, 0), y5 = ord(1.1 * eta, c(-.8, .6)))
  d$y4[z == 1] <- 0                                     # group z = 1 answers y4 in its lowest category only
  d
}
roles <- function(m) stats::setNames(m$separation$role, m$separation$parameters)
it <- paste0("y", 1:5)

test_that("the moderation effect is flagged; thresholds and baseline loading only when the ordinary group is not coded 0", {
  d <- sep_data()
  build <- function(dd, mod = "z", load = NULL) suppressWarnings(mofia_model(dd, items = it, moderators = mod,
                                                                             threshold_mod = "y4", loading_mod = load))
  # the separated group coded 1, the other 0
  expect_identical(roles(build(d)), c("beta[y4,z]" = "diverges"))
  expect_identical(roles(build(d, load = "y4")), c("beta[y4,z]" = "diverges", "lambda1[y4,eta,z]" = "not_informed"))
  # the same data with other codings: reversed 0/1, 1/2, centered; and the reference level of a factor
  for (code in list(c(1, 0), c(1, 2), c(-.5, .5))) {
    dd <- d; dd$z <- ifelse(d$z == 0, code[1], code[2])
    expect_identical(roles(build(dd)), c("tau[y4,1]" = "diverges", "beta[y4,z]" = "diverges"))
    expect_identical(roles(build(dd, load = "y4")),
                     c("tau[y4,1]" = "diverges", "beta[y4,z]" = "diverges", "lambda0[y4,eta]" = "not_informed",
                       "lambda1[y4,eta,z]" = "not_informed"))
  }
  dd <- d; dd$g <- factor(ifelse(d$z == 1, "a", "b"))  # the separated group is the first level
  expect_identical(names(roles(build(dd, mod = ~ g))), c("tau[y4,1]", "beta[y4,gb]"))
})

test_that("interactions lose their information with the main effect; a fixed marker loading is not flagged", {
  d <- sep_data(); set.seed(2); d$r <- stats::rnorm(nrow(d))
  m <- suppressWarnings(mofia_model(d, items = it, moderators = ~ z * r, threshold_mod = "y4", loading_mod = "y4"))
  expect_identical(roles(m), c("beta[y4,z]" = "diverges", "beta[y4,z:r]" = "diverges",
                               "lambda1[y4,eta,z]" = "not_informed", "lambda1[y4,eta,z:r]" = "not_informed"))
  m <- suppressWarnings(mofia_model(d, items = c("y4", it[-4]), moderators = "z", threshold_mod = "y4",
                                    identification = "marker", markers = "y4"))
  expect_identical(roles(m), c("beta[y4,z]" = "diverges"))
  # a moderator that varies within the ordinary group keeps its information
  m <- suppressWarnings(mofia_model(d, items = it, moderators = c("z", "r"), threshold_mod = "y4", loading_mod = "y4"))
  expect_false(any(c("beta[y4,r]", "lambda1[y4,eta,r]", "tau[y4,1]", "lambda0[y4,eta]") %in% m$separation$parameters))
})

test_that("an extreme group without threshold moderation by that moderator is a warning, not separation", {
  d <- sep_data()
  expect_warning(m <- mofia_model(d, items = it, moderators = "z", loading_mod = "y4"),
                 "Item 'y4' has all 300 responses with z = 1 in its lowest category: the loading depends on that moderator")
  expect_null(m$separation)
})

test_that("flagged parameters get no inference; the other group's loading keeps it (S10)", {
  d <- sep_data()
  expect_warning(f <- mofia(mofia_model(d, items = it, moderators = "z", threshold_mod = "y4", loading_mod = "y4")),
                 "Not informed by the data \\(the separated group was their only source\\): lambda1\\[y4,eta,z\\]")
  s <- summary(f)$coefficients
  expect_true(all(is.na(unlist(s[c("beta[y4,z]", "lambda1[y4,eta,z]"), c("se", "z", "p")]))))
  expect_false(anyNA(s["lambda0[y4,eta]", c("se", "z", "p")]))
  # the ordinary group's loading and its standard error agree with the fit in which that group's responses to y4 are
  # left out (the limit of the likelihood), up to the optimizer's stopping point
  dm <- d; dm$y4[d$z == 1] <- NA
  g <- mofia(mofia_model(dm, items = it, moderators = "z"))
  expect_equal(coef(f)[["lambda0[y4,eta]"]], coef(g)[["lambda0[y4,eta]"]], tolerance = 1e-3)
  expect_equal(sqrt(vcov(f)["lambda0[y4,eta]", "lambda0[y4,eta]"]), sqrt(vcov(g)["lambda0[y4,eta]", "lambda0[y4,eta]"]),
               tolerance = 1e-2)
  out <- utils::capture.output(print(summary(f)))
  expect_true(any(grepl("lambda1\\[y4,eta,z\\] is not informed by the data", out)))
  expect_true(all(is.na(suppressWarnings(confint(f))[c("beta[y4,z]", "lambda1[y4,eta,z]"), ])))
})

test_that("Wald tests of flagged parameters are refused; likelihood-ratio and score tests of a separated fit are not available", {
  d <- sep_data()
  f <- suppressWarnings(mofia(mofia_model(d, items = it, moderators = "z", threshold_mod = "y4", loading_mod = "y4")))
  expect_error(mofia_wald(f, "lambda1[y4,eta,z]"), "No Wald test: lambda1\\[y4,eta,z\\] has no estimate because of separation")
  expect_error(mofia_wald(f, c("beta[y4,z]", "lambda0[y2,eta]")), "beta\\[y4,z\\] has no estimate")
  expect_s3_class(mofia_wald(f, "lambda0[y2,eta]"), "mofia_wald")
  f0 <- suppressWarnings(mofia(mofia_model(d, items = it, moderators = "z", threshold_mod = "y4")))
  e <- tryCatch(mofia_lrt(f0, f), error = function(e) e)
  expect_s3_class(e, "mofia_lrt_unavailable"); expect_identical(e$reason, "separation")
  expect_error(anova(f0, f), "has separation")
  expect_error(mofia_score_test(f), "score tests \\(evaluated at the maximum of the restricted model\\) are not available")
})

test_that("score candidates are judged in the model with the candidate added; their rows stay, with the reason", {
  d <- sep_data()
  sc <- suppressWarnings(mofia(mofia_model(d, items = it, moderators = "z")))
  st <- suppressWarnings(mofia_score_test(sc))
  r <- st[st$test == "beta[y4,z]", ]
  expect_identical(r$df, 0); expect_true(is.na(r$statistic)); expect_match(r$reason, "diverges if added")
  expect_true(all(st$reason[st$test != "beta[y4,z]"] == ""))
  si <- suppressWarnings(mofia_score_test(sc, by = "item"))
  expect_identical(si$not_tested[si$test == "beta[y4]"], "beta[y4,z]")
  expect_output(print(st), "Not tested because of separation in the data: beta\\[y4,z\\]: diverges if added")
  # with the reference coding, adding the threshold effect would leave the item's thresholds without an estimate too
  d2 <- d; d2$z <- 1 - d2$z
  sc2 <- suppressWarnings(mofia(mofia_model(d2, items = it, moderators = "z")))
  st2 <- suppressWarnings(mofia_score_test(sc2, "beta[y4,z]"))
  expect_match(st2$reason, "adding it leaves tau\\[y4,1\\] without an estimate")
})

test_that("a fit singular because of separation names it and the recoding (S9)", {
  d <- sep_data(); d$z <- 1 - d$z
  w <- character(0)
  f <- withCallingHandlers(mofia(mofia_model(d, items = it, moderators = "z", threshold_mod = "y4")),
                           warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  if (identical(f$status, "singular"))                 # how the information check ends here depends on the arithmetic
    expect_true(any(grepl("singular because of separation.*Coding the moderator so that the separated group is 1", w)))
  expect_identical(roles(f$model), c("tau[y4,1]" = "diverges", "beta[y4,z]" = "diverges"))
})

test_that("a group of one case and extreme estimates are named (S4)", {
  d <- sep_data(); d$y4 <- d$y2; d$z[] <- 0; d$z[1] <- 1
  expect_warning(m <- mofia_model(d, items = it, moderators = "z"), "Very small groups of a binary moderator \\(1 case\\(s\\) with z = 1\\)")
  ext <- MoFIA:::.extreme_estimates
  fit <- list(model = m, link = "logit", coefficients = stats::setNames(numeric(nrow(m$par)), m$par$name))
  fit$coefficients[grepl("^lambda0", names(fit$coefficients))] <- 1
  expect_null(ext(fit))
  steep <- fit; steep$coefficients["lambda0[y3,eta]"] <- 40          # y3 a step function of the factor
  expect_identical(ext(steep)$parameters, "lambda0[y3,eta]"); expect_identical(ext(steep)$kind, "steep_loading")
  wide <- fit; wide$coefficients["delta[eta,z]"] <- 12               # factor variance ratio e^12 across the cases
  wide$coefficients[grepl("^lambda0", names(wide$coefficients))] <- .03
  expect_identical(ext(wide)$parameters, "delta[eta,z]"); expect_identical(ext(wide)$kind, "variance_ratio")
})
