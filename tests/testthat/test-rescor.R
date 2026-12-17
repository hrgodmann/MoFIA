# Residual correlations (rescor): specification checks, the bound psi >= 0, the exact score at psi = 0, and the
# methods that must keep or hide the residual factor.

skip_extended_on_cran()                 # see helper-extended.R

# one factor with p ordinal items (4 categories) and a residual correlation between y1 and y2; simulated by
# mofia_simulate() from the model with the pair
sim_rescor <- function(N = 500, p = 5, psi = 1.2, sign = 1, seed = 1, link = "logit") {
  set.seed(seed)
  items <- paste0("y", seq_len(p))
  ph <- data.frame(matrix(rep(0:3, length.out = N * p), N, p, dimnames = list(NULL, items)), x = stats::rnorm(N))
  m <- mofia_model(ph, items = items, moderators = "x", rescor = list(items = c("y1", "y2"), sign = sign))
  th <- stats::setNames(numeric(nrow(m$par)), m$par$name)
  th[grepl("^tau", names(th))] <- rep(c(-1, 0, 1), p)
  th[grepl("^lambda0", names(th))] <- seq(1.6, 1.0, length.out = p)
  th["psi[.rc1]"] <- psi
  dat <- mofia_simulate(m, th, newdata = ph["x"], link = link, seed = seed + 1)
  list(data = dat, items = items, theta = th)
}

test_that("the support of a residual correlation is checked (typed errors)", {
  s <- sim_rescor(N = 200)
  d <- s$data; items <- s$items
  expect_rescor_error <- function(expr, reason) {
    e <- tryCatch(expr, mofia_rescor_error = function(e) e)
    expect_s3_class(e, "mofia_rescor_error"); expect_identical(e$reason, reason)
  }
  expect_rescor_error(mofia_model(d, items = items, rescor = c("y1", "y2")), "specification")
  expect_rescor_error(mofia_model(d, items = items, rescor = list(items = c("y1", "y2"), floor = 1e-4)), "specification")
  expect_rescor_error(mofia_model(d, items = items, rescor = list(items = c("y1", "y1"))), "items")
  expect_rescor_error(mofia_model(d, items = items, rescor = list(items = c("y1", "zz"))), "items")
  expect_rescor_error(mofia_model(d, items = items, rescor = list(items = c("y1", "y2"), sign = 0.5)), "sign")
  expect_rescor_error(mofia_model(d, items = items, identification = "marker", rescor = list(items = c("y1", "y2"))),
                      "identification")
  # a continuous item may be a member of the pair (see test-rescor-continuous.R)
  expect_identical(mofia_model(d, items = items, continuous = "y2", rescor = list(items = c("y1", "y2")))$rescor$items,
                   c("y1", "y2"))
  # a pair item that cross-loads; pair items on different factors
  expect_rescor_error(mofia_model(d, loadings = list(f = items, g = c("y1", "y4", "y5")), rescor = list(items = c("y1", "y2"))),
                      "cross_loading")
  expect_rescor_error(mofia_model(d, loadings = list(f = c("y1", "y3", "y4"), g = c("y2", "y5")),
                                  rescor = list(items = c("y1", "y2"))), "different_factors")
  # a 3-item factor (one further item): not identified
  expect_rescor_error(mofia_model(d, items = c("y1", "y2", "y3"), rescor = list(items = c("y1", "y2"))),
                      "too_few_pure_anchors")
  # review 3, F2: the other items of F cross-load, so there is no pure anchor (here: 5 items, F = {1,2,3,4}, G = {3,4,5})
  expect_rescor_error(mofia_model(d, loadings = list(f = c("y1", "y2", "y3", "y4"), g = c("y3", "y4", "y5")),
                                  rescor = list(items = c("y1", "y2"))), "too_few_pure_anchors")
  # review 3, F1: planned missingness where y1, y2 and two anchors are never observed together
  dm <- d; form <- rep(1:4, length.out = nrow(dm))
  dm$y3[form != 2] <- NA; dm$y4[form != 3] <- NA; dm$y5[form != 4] <- NA
  expect_rescor_error(mofia_model(dm, items = items, rescor = list(items = c("y1", "y2"))), "quartet_not_observed")
  # few joint observations: a warning
  dw <- d; dw$y3[-(1:30)] <- NA; dw$y4[-(1:30)] <- NA; dw$y5[-(1:30)] <- NA
  w <- tryCatch(mofia_model(dw, items = items, rescor = list(items = c("y1", "y2"))), mofia_rescor_warning = function(w) w)
  expect_s3_class(w, "mofia_rescor_warning"); expect_identical(w$n, 30L)
  # the sign must be the number 1 or -1 (a factor or a string is not silently converted); no duplicated fields
  expect_rescor_error(mofia_model(d, items = items, rescor = list(items = c("y1", "y2"), sign = factor("-1"))), "sign")
  expect_rescor_error(mofia_model(d, items = items, rescor = list(items = c("y1", "y2"), sign = "-1")), "sign")
  expect_rescor_error(mofia_model(d, items = items, rescor = list(items = c("y1", "y2"), items = c("y1", "y3"))),
                      "specification")
  expect_identical(mofia_model(d, items = items, rescor = list(items = c("y1", "y2"), sign = -1L))$rescor$sign, -1)
  # reserved factor names
  expect_rescor_error(mofia_model(d, loadings = list(.rc1 = items), rescor = list(items = c("y1", "y2"))), "reserved_name")
  # the quartet count is the largest over FIXED pairs of pure anchors
  dq <- d; dq$y5[1:100] <- NA; dq$y3[101:200] <- NA        # y3,y4 together in rows 1-100; y4,y5 in rows 101-200
  expect_identical(mofia_model(dq, items = items, rescor = list(items = c("y1", "y2")))$rescor$n_quartet, 100L)
})

test_that("a supported pair builds the residual factor; models without a pair are unchanged", {
  s <- sim_rescor(N = 200); d <- s$data; items <- s$items
  m0 <- mofia_model(d, items = items, moderators = "x")
  m1 <- mofia_model(d, items = items, moderators = "x", rescor = list(items = c("y2", "y1"), sign = -1))
  expect_null(m0$rescor)
  expect_identical(m1$factors, c("eta", ".rc1"))
  expect_identical(m1$rescor$items, c("y2", "y1")); expect_identical(m1$rescor$sign, -1)
  expect_identical(m1$rescor$anchors, c("y3", "y4", "y5")); expect_identical(m1$rescor$n_quartet, 200L)
  # one extra parameter (psi); nothing else about the residual factor is estimated or moderated
  expect_identical(setdiff(m1$par$name, m0$par$name), "psi[.rc1]")
  expect_false(any(grepl(".rc1", m1$par$name[m1$par$block != "psi"], fixed = TRUE)))
  # two factors where another item of F cross-loads are fine as long as F keeps two pure anchors (y3, y4)
  s6 <- sim_rescor(N = 200, p = 6)
  m2 <- mofia_model(s6$data, loadings = list(f = c("y1", "y2", "y3", "y4", "y5"), g = c("y5", "y6")),
                    rescor = list(items = c("y1", "y2")))
  expect_identical(m2$rescor$on, "f"); expect_identical(m2$rescor$anchors, c("y3", "y4"))
  expect_identical(m2$factors, c("f", "g", ".rc1"))
  # user moderation inputs refer to the substantive factors only (here a factors x moderators matrix)
  m3 <- mofia_model(d, items = items, moderators = "x", mean_moderation = matrix(TRUE, 1, 1, dimnames = list("eta", "x")),
                    rescor = list(items = c("y1", "y2")))
  expect_true("gamma[eta,x]" %in% m3$par$name); expect_false("gamma[.rc1,x]" %in% m3$par$name)
  expect_output(print(m1), "residual correlation: y2 and y1 \\(declared sign -\\)")
})

test_that("an interior residual correlation is estimated; only rho is reported for it", {
  skip_on_cran()
  s <- sim_rescor(N = 600, psi = 1.2, seed = 3)
  fit <- mofia(mofia_model(s$data, items = s$items, moderators = "x", rescor = list(items = c("y1", "y2"))))
  expect_true(fit$converged); expect_identical(fit$status, "ok"); expect_length(fit$at_bound, 0)
  r <- mofia_rescor(fit)
  expect_identical(r$status, "interior"); expect_false(r$poorly_determined)
  expect_equal(r$rho, fit$coefficients[["psi[.rc1]"]] / (pi^2 / 3 + fit$coefficients[["psi[.rc1]"]]))
  expect_gt(r$rho, 0.1); expect_lt(r$rho, 0.5)                      # true rho = 1.2 / (pi^2/3 + 1.2) = .27
  # the reporting tables give rho once (no Wald inference), not psi; psi stays in coef()
  sm <- summary(fit)$coefficients
  expect_false("psi[.rc1]" %in% rownames(sm)); expect_identical(rownames(sm)[sm$type == "rescor"], "rho[y1,y2]")
  expect_equal(sm["rho[y1,y2]", "estimate"], r$rho)
  expect_true(all(is.na(unlist(sm["rho[y1,y2]", c("se", "z", "p")])))); expect_false(anyNA(sm$se[sm$type != "rescor"]))
  td <- MoFIA:::tidy.mofia(fit, conf.int = TRUE)
  expect_identical(td$term[td$type == "rescor"], "rho[y1,y2]"); expect_false("psi[.rc1]" %in% td$term)
  expect_true(all(is.na(unlist(td[td$type == "rescor", c("std.error", "conf.low", "conf.high")]))))
  ci <- confint(fit)                                   # intervals aligned by name
  expect_equal(unlist(td[td$term == "lambda0[y3,eta]", c("conf.low", "conf.high")]), ci["lambda0[y3,eta]", ], ignore_attr = TRUE)
  expect_true(all(is.na(confint(fit, "psi[.rc1]"))))
  expect_error(mofia_wald(fit, "psi[.rc1]"), "No Wald test")
  expect_output(print(fit), "Residual correlation of y1 and y2 \\(declared sign \\+\\): rho")
  # scores, predictions and simulation with the pair
  sc <- mofia_scores(fit)
  expect_identical(names(sc), c("eta", "eta_sd")); expect_null(attr(sc, "cov"))
  expect_identical(dim(mofia_simulate(fit, seed = 1)[, s$items]), c(600L, 5L))
  # predictions against a numerical reference: psi adds to the marginal variance of the two pair items only, and the
  # marginal category probabilities are the latent-response integrals
  psi <- fit$coefficients[["psi[.rc1]"]]; th0 <- fit$coefficients; th0[["psi[.rc1]"]] <- 0
  ml <- MoFIA:::.marginal_lp(fit$coefficients, fit$model, fit$model$X); ml0 <- MoFIA:::.marginal_lp(th0, fit$model, fit$model$X)
  expect_equal(ml$s[, 1:2]^2 - ml0$s[, 1:2]^2, matrix(psi, 600, 2), tolerance = 1e-10)
  expect_equal(ml$s[, 3:5], ml0$s[, 3:5]); expect_equal(ml$m, ml0$m)
  P <- predict(fit, type = "prob")$y1
  tau <- vapply(ml$pr$tau[[1]], function(t) t[1], 1)    # thresholds of y1 for the first case
  up <- vapply(tau, function(t) stats::integrate(function(u) stats::plogis(ml$m[1, 1] - t + ml$s[1, 1] * u) * stats::dnorm(u),
                                                 -Inf, Inf, rel.tol = 1e-10)$value, 1)
  pk <- unname(-diff(c(1, up, 0)))
  expect_equal(unname(P[1, ]), pk, tolerance = 1e-6)
  expect_equal(unname(predict(fit)[1, "y1"]), sum(pk * fit$model$levels[[1]]), tolerance = 1e-6)
  # a negative start for psi is refused
  expect_error(mofia(fit$model, start = c("psi[.rc1]" = -1)), "must be finite and non-negative")
})

test_that("at the bound psi = 0 exactly; the fit is the model without the pair", {
  skip_on_cran()
  # a negative residual dependence fitted with the positive sign ends at the bound
  s <- sim_rescor(N = 600, psi = 1.5, sign = -1, seed = 5)
  m1 <- mofia_model(s$data, items = s$items, moderators = "x", rescor = list(items = c("y1", "y2"), sign = 1))
  m0 <- mofia_model(s$data, items = s$items, moderators = "x")
  f1 <- mofia(m1); f0 <- mofia(m0)
  expect_identical(f1$coefficients[["psi[.rc1]"]], 0)
  expect_identical(f1$at_bound, "psi[.rc1]")
  expect_true(f1$converged); expect_identical(f1$status, "ok")
  expect_lt(f1$gradient[["psi[.rc1]"]], 0)                         # no ascent into psi > 0
  r <- mofia_rescor(f1); expect_identical(r$status, "boundary"); expect_identical(r$rho, 0)
  expect_output(print(f1), "lower bound in the declared direction")
  # psi is held fixed: zero row and column, and the other standard errors are those of the no-pair model
  V <- vcov(f1); expect_true(all(V["psi[.rc1]", ] == 0))
  p0 <- names(f0$coefficients)
  expect_equal(sqrt(diag(V))[p0], sqrt(diag(vcov(f0)))[p0], tolerance = 1e-3)
  # the same log-likelihood as the no-pair model with the same quadrature rule
  expect_equal(as.numeric(mofia_loglik(f1, nq = 31)), as.numeric(mofia_loglik(f0, nq = 31)), tolerance = 1e-8)
})

test_that("the score for psi at 0 is the exact derivative (C++ and R engines, finite differences)", {
  s <- sim_rescor(N = 150, seed = 7)
  for (link in c("logit", "probit")) {
    m <- mofia_model(s$data, items = s$items, rescor = list(items = c("y1", "y2"), sign = 1))
    th <- MoFIA:::.mofia_start(m, link); th[["psi[.rc1]"]] <- 0
    nodes <- MoFIA:::.mofia_nodes(15, m$D); ad <- MoFIA:::.mofia_adapt(th, m, link, nodes, NULL)
    ll <- function(p, engine = "cpp") { t <- th; t[["psi[.rc1]"]] <- p
                                        MoFIA:::.mofia_ll(t, m, link, nodes, scores = TRUE, adapt = ad, engine = engine) }
    k <- which(names(th) == "psi[.rc1]")
    s_cpp <- colSums(attr(ll(0), "scores"))[[k]]; s_r <- colSums(attr(ll(0, "R"), "scores"))[[k]]
    expect_equal(s_cpp, s_r, tolerance = 1e-10)
    h <- 1e-5; fd <- (-3 * as.numeric(ll(0)) + 4 * as.numeric(ll(h)) - as.numeric(ll(2 * h))) / (2 * h)
    expect_equal(s_cpp, fd, tolerance = 1e-4)
    # just above 0 the chain rule through sqrt(psi) takes over continuously
    s_small <- colSums(attr(ll(1e-8), "scores"))[[k]]
    expect_equal(s_small, s_cpp, tolerance = 1e-4)
  }
})

test_that("rebuilt models keep the pair; comparisons need the same pair", {
  skip_on_cran()
  s <- sim_rescor(N = 400, seed = 9)
  m1 <- mofia_model(s$data, items = s$items, moderators = "x", threshold_moderation = "y4",
                    rescor = list(items = c("y1", "y2"), sign = 1))
  m0 <- mofia_drop(m1, "beta[y4,x]")
  expect_identical(m0$rescor[c("items", "sign", "factor")], m1$rescor[c("items", "sign", "factor")])
  expect_identical(setdiff(m1$par$name, m0$par$name), "beta[y4,x]")
  f1 <- mofia(m1); f0 <- mofia(m0)
  expect_no_error(mofia_lrt(f0, f1))
  # score-test candidates never involve the residual factor; a known candidate is tested
  st <- mofia_score_test(f0)
  expect_false(any(grepl(".rc1", c(st$test, st$parameters), fixed = TRUE)))
  expect_true("beta[y4,x]" %in% st$parameters)
  expect_true(is.finite(st$statistic[st$parameters == "beta[y4,x]"]))
  # a model with another pair (or none) is not comparable
  f2 <- mofia(mofia_model(s$data, items = s$items, moderators = "x", rescor = list(items = c("y1", "y3"), sign = 1)))
  expect_error(mofia_lrt(f2, f1), "different residual correlations")
  # plots leave the residual factor out
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  pf <- plot(f1, type = "factors")
  expect_identical(unique(pf$factor), "eta")
})

test_that("psi is free above a temporary floor or held at 0, where the rule is the prior and the score exact (review B1)", {
  s <- sim_rescor(N = 120, seed = 7); d <- s$data; d$y1[1:12] <- NA; d$y2[9:20] <- NA
  for (sg in c(-1, 1)) for (nq in c(7, 15)) {
    m <- mofia_model(d, items = s$items, rescor = list(items = c("y1", "y2"), sign = sg))
    th <- MoFIA:::.mofia_start(m, "logit"); k <- which(names(th) == "psi[.rc1]")      # interior start (the default, psi = 0.02 v)
    nodes <- MoFIA:::.mofia_nodes(nq, m$D); ad <- MoFIA:::.mofia_adapt(th, m, "logit", nodes, NULL)
    rc <- m$rescor$factor
    expect_gt(max(abs(ad$m[, rc])), 0)                    # the full rule: shifted in the residual coordinate
    sc <- function(p, a) { t <- th; t[k] <- p; v <- MoFIA:::.mofia_ll(t, m, "logit", nodes, scores = TRUE, adapt = a)
                           c(ll = as.numeric(v), score = sum(attr(v, "scores")[, k])) }
    # with the full rule held fixed, psi stays above a quarter of its value; there the score is the derivative of
    # the same objective (central differences at the floor)
    fl <- th[[k]] / 4; h <- 1e-6 * fl
    expect_equal(sc(fl, ad)[["score"]], (sc(fl + h, ad)[["ll"]] - sc(fl - h, ad)[["ll"]]) / (2 * h), tolerance = 1e-5)
    # at psi = 0 (re-adapted from the interior rule) the residual coordinate's rule is exactly its N(0, 1) prior
    t0 <- th; t0[k] <- 0; a0 <- MoFIA:::.adapt_compat(MoFIA:::.mofia_adapt(t0, m, "logit", nodes, ad), m$D)
    idx <- vapply(seq_len(rc), function(e) MoFIA:::.lt_index(rc, e), 1)
    expect_true(all(a0$m[, rc] == 0)); expect_true(all(a0$Lc[, idx[-rc]] == 0)); expect_true(all(a0$Lc[, idx[rc]] == 1))
    # ... and the score at 0 equals one-sided differences of the log-likelihood with that rule
    s0 <- sc(0, a0)[["score"]]
    for (hh in c(1e-5, 1e-8)) {
      f <- function(p) sc(p, a0)[["ll"]]
      expect_equal((-3 * f(0) + 4 * f(hh) - f(2 * hh)) / (2 * hh), s0, tolerance = 1e-4)
    }
  }
  # the public fit: psi pushed to its floor tries the bound; a bound lower than the free point is not taken
  fit_msg <- function(...) { msg <- character(0)
    f <- withCallingHandlers(mofia(...), message = function(e) { msg <<- c(msg, conditionMessage(e)); invokeRestart("muffleMessage") })
    list(fit = f, msg = msg) }
  m <- mofia_model(d, items = s$items, rescor = list(items = c("y1", "y2"), sign = -1))
  # from the earlier default start 0.2 v, so that psi is pushed to its floor (the default 0.02 v reaches the
  # maximum without it)
  r <- fit_msg(m, nq = 7, accuracy = NULL, verbose = TRUE, start = c("psi[.rc1]" = 0.2 * pi^2 / 3))
  expect_true(any(grepl("trying psi = 0", r$msg))); expect_true(any(grepl("psi stays free", r$msg)))
  expect_true(r$fit$converged); expect_gt(r$fit$coefficients[["psi[.rc1]"]], 0)
  # started at the bound with ascent into psi > 0: psi leaves it and reaches the maximum of the default start
  s2 <- sim_rescor(N = 200, psi = 1.2, seed = 3)
  m2 <- mofia_model(s2$data, items = s2$items, rescor = list(items = c("y1", "y2")))
  r2 <- fit_msg(m2, nq = 11, accuracy = NULL, start = c("psi[.rc1]" = 0), verbose = TRUE)
  expect_true(any(grepl("leaves the bound", r2$msg))); expect_true(r2$fit$converged)
  expect_equal(r2$fit$loglik, mofia(m2, nq = 11, accuracy = NULL)$loglik, tolerance = 1e-8)
})

test_that("the outer loop settles where the old rule switch cycled (delta review, finding 3)", {
  # the reviewer's fixture: a continuous fifth item tuned so that the optimum sat where the symmetric and full rules
  # changed places; the old hybrid rule switched six times and stopped at the 20-iteration cap
  s <- sim_rescor(N = 120, psi = 1.3, seed = 5); set.seed(34); eps <- stats::rnorm(120)
  d <- s$data; d$y5 <- eps + 0.17958984375 * drop(scale(d$y1 + d$y2))
  m <- mofia_model(d, items = s$items, continuous = "y5", rescor = list(items = s$items[1:2], sign = 1))
  f <- mofia(m, nq = 4, accuracy = NULL)
  expect_true(f$converged); expect_lt(f$optimizer$outer_iterations, 20)
})

test_that("every exit of the psi optimization resolves a trial of the bound and reports an unfinished one (delta reviews 2, 3)", {
  # controlled likelihoods replace the quadrature; MoFIA's loop, nlminb, convergence and status code run unchanged:
  # l = profile(psi) - |theta - centre|^2 / 2 - k(psi_adapted) (psi - psi_adapted)^2 + bias (theta_1 - theta_1,adapted),
  # the last two terms standing in for a frozen rule (the reviewer's fixtures)
  set.seed(27); dat <- as.data.frame(matrix(stats::rbinom(320, 1, .5), 80, 4)); names(dat) <- paste0("y", 1:4)
  m <- mofia_model(dat, items = names(dat), rescor = list(items = c("y1", "y2")))
  centre <- MoFIA:::.mofia_start(m, "logit"); j <- which(m$par$block == "psi"); nodes <- MoFIA:::.mofia_nodes(7, m$D)
  run_case <- function(profile, dprofile, k, start, bias = 0, accuracy = NULL, control = list()) {
    local_mocked_bindings(
      .mofia_adapt = function(theta, ...) structure(list(at = unname(theta[j]), t1 = unname(theta[1])), converged = TRUE),
      .mofia_ll = function(theta, spec, link, nodes, scores = FALSE, adapt = NULL, per_person = FALSE, ...) {
        p <- unname(theta[j]); u <- theta - centre; u[j] <- 0
        v <- profile(p) - sum(u^2) / 2 - k(adapt$at) * (p - adapt$at)^2 + bias * unname(theta[1] - adapt$t1)
        if (per_person) return(rep(v / spec$N, spec$N))   # the controlled likelihood in equal per-case shares
        if (scores) {
          g <- -u; g[j] <- dprofile(p) - 2 * k(adapt$at) * (p - adapt$at); g[1] <- g[1] + bias
          h <- diag(length(g)); sc <- rbind(h, -h); sc <- sweep(sc, 2, g / nrow(sc), "+"); colnames(sc) <- names(theta)
          attr(v, "scores") <- sc; attr(v, "phi_scores") <- matrix(0, spec$N, spec$D)
        }
        v
      }, .package = "MoFIA")
    w <- character(0)
    f <- withCallingHandlers(mofia(m, start = c("psi[.rc1]" = start), nq = 7, accuracy = accuracy, control = control),
                             warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
    # the same run directly: the returned log-likelihood and adaptation must belong to the returned point
    st <- centre; st[j] <- start
    o <- MoFIA:::.mofia_optimize(m, "logit", nodes, st,
                                 utils::modifyList(list(eval.max = 3000, iter.max = 2000, rel.tol = 1e-10), control),
                                 FALSE, if (is.null(accuracy)) .005 else accuracy)
    list(fit = f, warnings = w, run = o, ll = as.numeric(MoFIA:::.mofia_ll(o$theta, m, "logit", nodes, adapt = o$adapt)))
  }
  same_point <- function(r) {
    expect_identical(r$run$adapt$at, r$run$theta[[j]]); expect_identical(r$ll, r$run$loglik)
    expect_identical(r$run$theta[[j]], r$fit$coefficients[[j]])
  }
  # (a) the 20th outer iteration ends at a temporary floor (or starts the trial of psi = 0 there): the visited free
  # point (l = .2375) is higher than psi = 0 (l = 0) and is kept, with its nlminb result; the fit is not converged
  w0 <- .0003
  for (st in c(.95, 1)) {
    r <- run_case(function(p) .25 * (-expm1(-(p / w0)^2)) - p, function(p) .5 * p / w0^2 * exp(-(p / w0)^2) - 1,
                  function(at) 10, st)
    expect_equal(r$fit$coefficients[["psi[.rc1]"]], .0125); expect_equal(r$fit$loglik, .2375, tolerance = 1e-10)
    expect_false(r$fit$converged); expect_match(r$fit$optimizer$incomplete, "trial of psi = 0 was not finished", all = FALSE)
    expect_true(any(grepl("did not finish", r$warnings)))
    same_point(r); expect_identical(r$run$opt$par[[j]], r$run$theta[[j]])
  }
  # (b) psi still at a positive temporary floor at the iteration limit: not converged
  a <- 1e-6; dl <- 1 / 17
  r <- run_case(function(p) a * (5 * (-expm1(-(p / w0)^2)) - p - p^2 / 2),
                function(p) a * (10 * p / w0^2 * exp(-(p / w0)^2) - 1 - p),
                function(at) if (at > 1.1) 0 else a * ((1 + at) / dl - 1) / 2, 4)
  expect_gt(r$fit$coefficients[["psi[.rc1]"]], 0); expect_false(r$fit$converged)
  expect_match(r$fit$optimizer$incomplete, "lower bound of the optimizer", all = FALSE); same_point(r)
  # (c) the maximum lies below 1e-10 and psi = 0 is lower: one trial, one return, then the unresolved interval is
  # reported and psi = 1e-10, the higher end, returned (no repeated trials; a free psi is never below 1e-10)
  a <- 6e-11
  r <- run_case(function(p) -((p - a) / a)^2, function(p) -2 * (p - a) / a^2, function(at) 10, 2e-10)
  expect_lte(r$fit$optimizer$outer_iterations, 5); expect_false(r$fit$converged)
  expect_equal(r$fit$coefficients[["psi[.rc1]"]] / 1e-10, 1, tolerance = 1e-8)
  expect_match(r$fit$optimizer$incomplete, "between 0 and 1e-10.*psi = 1e-10 is returned", all = FALSE)
  expect_identical(r$fit$optimizer$psi_trials$action,
                   c("floor; try psi = 0", "psi = 0 lower; return", "unresolved; psi = 1e-10 kept")); same_point(r)
  # (d) the other order (delta review 3, finding 3): psi = 0 is higher than psi = 1e-10 but has ascent (the maximum is
  # at 1e-11); after leaving the bound twice the loop stops at 1e-10 and returns psi = 0, which it says
  a <- 1e-11
  r <- run_case(function(p) -2e-6 * ((p - a) / a)^2, function(p) -4e-6 * (p - a) / a^2, function(at) 0, 0)
  expect_identical(r$fit$coefficients[["psi[.rc1]"]], 0); expect_false(r$fit$converged)
  expect_equal(r$fit$loglik, -2e-6, tolerance = 1e-8); expect_identical(r$fit$rescor$status, "boundary_unverified")
  expect_match(r$fit$optimizer$incomplete, "between 0 and 1e-10.*psi = 0 is returned", all = FALSE)
  expect_identical(utils::tail(r$fit$optimizer$psi_trials$action, 1), "unresolved; psi = 0 kept")
  same_point(r); expect_identical(r$run$opt$par[[j]], 0)
  # (e) a start at the absolute floor 1e-10 whose first iteration is undone (delta review 3, finding 1): the point
  # is at a floor of the optimizer, not an interior solution (the profile falls from psi = 0, l = 0, to -0.001 at 1e-10)
  tiny <- 1e-10
  r <- run_case(function(p) -1e7 * p - 1e27 * pmax(p - tiny, 0)^3, function(p) -1e7 - 3e27 * pmax(p - tiny, 0)^2,
                function(at) 0, tiny, bias = .0009, accuracy = 1e-14, control = list(iter.max = 2))
  expect_equal(r$fit$coefficients[["psi[.rc1]"]] / tiny, 1, tolerance = 1e-8)
  expect_true(is.na(r$fit$optimizer$monotone$halvings[1]))                 # the first iteration was undone
  expect_false(r$fit$converged); expect_identical(r$fit$rescor$status, "interior")
  expect_match(r$fit$optimizer$incomplete, "lower bound of the optimizer", all = FALSE)
  expect_true(any(grepl("did not finish", r$warnings))); same_point(r)
})

test_that("the start-ranking log-likelihood belongs to the returned point, also after a last-iteration step (delta review 2)", {
  # the reviewer's fixture: a start near the bound and a small nlminb budget make the 20th outer iteration a Newton
  # step off psi = 0; the returned log-likelihood and adaptation must be those at the returned coefficients
  s <- sim_rescor(N = 120, psi = 1.3, seed = 5); set.seed(34); eps <- stats::rnorm(120)
  d <- s$data; d$y5 <- eps + .15 * drop(scale(d$y1 + d$y2))
  m <- mofia_model(d, items = s$items, continuous = "y5", rescor = list(items = s$items[1:2], sign = 1))
  null <- mofia(mofia_model(d, items = s$items, continuous = "y5"), nq = 7, accuracy = NULL)
  st0 <- MoFIA:::.mofia_start(m, "logit"); best <- st0; best[names(coef(null))] <- coef(null); best["psi[.rc1]"] <- 0
  st <- best + .05 * (st0 - best); st["psi[.rc1]"] <- 0
  nodes <- MoFIA:::.mofia_nodes(7, m$D)
  o <- MoFIA:::.mofia_optimize(m, "logit", nodes, st, list(eval.max = 3000, iter.max = 3, rel.tol = 1e-10), FALSE, .005)
  # on every path: the returned log-likelihood is the one with the returned adaptation, and that adaptation is the
  # one at the returned point (adapting there afresh gives the same centres)
  expect_identical(as.numeric(MoFIA:::.mofia_ll(o$theta, m, "logit", nodes, adapt = o$adapt)), o$loglik)
  fresh <- MoFIA:::.mofia_adapt(o$theta, m, "logit", nodes, NULL); rc <- m$rescor$factor
  expect_equal(o$adapt$m, fresh$m, tolerance = 1e-6)
  # the case of the review: the 20th outer iteration is a Newton step off psi = 0, so the adaptation at the bound
  # (residual coordinate centred at 0) is not the one at the returned point. Whether this fixture takes that path
  # depends on the last digits of the arithmetic (it does not on Linux x86-64), so it is checked where it occurs.
  if (!identical(utils::tail(o$psi_trials$action, 1), "psi = 0: ascent; leave") || !identical(o$outer, 20L))
    skip("this platform's optimizer path does not end with a step off psi = 0; the general check above passed")
  expect_gt(max(abs(fresh$m[, rc])), 1e-3)
})

test_that("a bound is verified with the visited psi and the finer rule of the quadrature check (delta review 4)", {
  # the reviewer's fixture: on 6 nodes the score of psi at 0 (prior rule) shows no ascent, but the re-adapted
  # likelihood rises into psi > 0, and finer rules give an interior estimate (rho about .017)
  s <- sim_rescor(N = 120, psi = 1.3, seed = 5); set.seed(34); eps <- stats::rnorm(120)
  pair <- function(t) {
    d <- s$data; d$y5 <- eps + t * drop(scale(d$y1 + d$y2))
    mofia_model(d, items = s$items, continuous = "y5", rescor = list(items = s$items[1:2], sign = 1))
  }
  m <- pair(0.17958984375); act <- function(f) f$optimizer$psi_trials$action
  # (a) started at 0 (no psi > 0 visited): the finer rule of the quadrature check shows ascent at 0, so the model is
  # refitted with it, and the estimate is interior
  f <- mofia(m, start = c("psi[.rc1]" = 0), nq = 6)
  expect_equal(f$nq, 10); expect_gt(f$coefficients[["psi[.rc1]"]], .01); expect_true(f$converged)
  expect_true("psi = 0: ascent with the finer rule" %in% act(f))
  # without the quadrature check the finer rule is not consulted, and nothing on 6 nodes contradicts the bound
  f0 <- mofia(m, start = c("psi[.rc1]" = 0), nq = 6, accuracy = NULL)
  expect_identical(f0$rescor$status, "boundary")
  # (b) started at psi = .0012 with the other parameters at that bound: the bound is reached again, but psi = .0012 is
  # higher there with the other parameters held (the reviewer's 3.1e-6): the model is refitted with the finer rule
  # (interior), or, without the quadrature check, the bound is reported as not verified
  st <- coef(f0); st[["psi[.rc1]"]] <- .0012
  f1 <- mofia(m, start = st, nq = 6)
  expect_true(any(grepl("^check", act(f1)))); expect_equal(f1$nq, 10); expect_gt(f1$coefficients[["psi[.rc1]"]], .01)
  expect_true(f1$converged)
  expect_warning(f2 <- mofia(m, start = st, nq = 6, accuracy = NULL), "visited, is higher")
  expect_identical(f2$coefficients[["psi[.rc1]"]], 0); expect_false(f2$converged)
  expect_identical(f2$rescor$status, "boundary_unverified")
  # (c) the fixture of delta review 3 keeps its verified zero: the visited psi are lower at the bound's other
  # parameters, and the finer rule shows no ascent
  for (nq in list(NULL, 4)) {
    g <- mofia(pair(.19), start = c("psi[.rc1]" = .003), nq = nq)
    expect_identical(g$rescor$status, "boundary"); expect_true(g$converged)
    expect_false(any(grepl("^check|finer", act(g)))); expect_true("psi = 0 accepted" %in% act(g))
  }
})

test_that("a psi carried to a finer rule is checked at the returned zero, also at the iteration limit (delta review 5)", {
  # controlled likelihoods (the reviewer's fixtures): on 7 nodes a frozen rule tilted away from psi = .1 makes the loop
  # visit psi = .1 (conditional gain .0015 over 0) and settle at 0; on finer rules the optimum of the other parameters
  # moves by .02 (the likelihood check passes) and, with 'slow', a frozen rule penalizes moving away from where it was
  # adapted, so that the restricted fit uses all 20 outer iterations
  set.seed(27); dat <- as.data.frame(matrix(stats::rbinom(320, 1, .5), 80, 4)); names(dat) <- paste0("y", 1:4)
  m <- mofia_model(dat, items = names(dat), rescor = list(items = c("y1", "y2")))
  centre <- MoFIA:::.mofia_start(m, "logit"); j <- which(m$par$block == "psi")
  prof <- function(p) .002 * exp(-((p - .1) / .015)^2) - .005 * p
  dprof <- function(p) -.004 * (p - .1) / .015^2 * exp(-((p - .1) / .015)^2) - .005
  tilted <- function(p, at) {
    if (at > .15) return(c(prof(at) - .5 * ((p - .1)^2 - (at - .1)^2), .1 - p))
    t <- if (at == 0) 0 else 1
    c(prof(p) - t * (p - at), dprof(p) - t)
  }
  descending <- function(p, at) c(-p - p^2 / 2, -1 - p)
  run <- function(fine_part, slow) {
    local_mocked_bindings(
      .mofia_adapt = function(theta, ...) structure(list(theta = theta), converged = TRUE),
      .mofia_ll = function(theta, spec, link, nodes, scores = FALSE, adapt = NULL, per_person = FALSE, ...) {
        fine <- nodes$nq > 7; p <- theta[[j]]; u <- theta - centre; u[j] <- 0
        fg <- (if (fine) fine_part else tilted)(p, adapt$theta[[j]])
        move <- theta[[1]] - adapt$theta[[1]]; pen <- if (slow && fine) 5 else 0
        u[1] <- u[1] - if (fine) .02 else 0
        v <- unname(fg[1] - sum(u^2) / 2 - pen * move^2 / 2)
        if (per_person) return(rep(v / spec$N, spec$N))   # the controlled likelihood in equal per-case shares
        if (scores) {
          g <- -u; g[j] <- fg[2]; g[1] <- g[1] - pen * move
          h <- diag(length(g)); sc <- sweep(rbind(h, -h), 2, g / (2 * nrow(h)), "+"); colnames(sc) <- names(theta)
          attr(v, "scores") <- sc; attr(v, "phi_scores") <- matrix(0, spec$N, spec$D)
        }
        v
      }, .package = "MoFIA")
    w <- character(0)
    f <- withCallingHandlers(mofia(m, start = c("psi[.rc1]" = .2), nq = 7, accuracy = .005),
                             warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
    list(fit = f, warnings = w, trials = f$optimizer$psi_trials)
  }
  # (a) psi = .1 stays higher on every rule; the 11-node restricted fit ends at its iteration limit at 0: the carried
  # psi is still checked at the returned zero (also on the finer rules), and on the cap (91 nodes with two dimensions)
  # the bound is not verified
  r <- run(tilted, slow = TRUE)
  expect_equal(r$fit$nq, 91); expect_identical(r$fit$coefficients[["psi[.rc1]"]], 0)
  expect_false(r$fit$converged); expect_identical(r$fit$rescor$status, "boundary_unverified")
  expect_match(r$fit$optimizer$incomplete, "psi = 0.1, visited, is higher", all = FALSE)
  chk <- r$trials[grepl("^check", r$trials$action), ]
  expect_equal(chk$nq, c(7, 11, 17, 25, 37, 55, 91)); expect_equal(chk$outer[2], 20); expect_equal(chk$psi, rep(.1, 7))
  expect_false("psi = 0 accepted" %in% r$trials$action[r$trials$nq == 11])          # 11 nodes: not settled
  expect_true(any(grepl("did not finish", r$warnings)))
  # (b) the conflict exists only on the coarse rule (on finer rules the profile falls from 0): it is cleared by the
  # check on the finer rule, with or without the iteration limit, and the bound is verified there
  for (slow in c(FALSE, TRUE)) {
    r <- run(descending, slow = slow)
    expect_equal(r$fit$nq, 11); expect_identical(r$fit$rescor$status, "boundary"); expect_true(r$fit$converged)
    expect_null(r$fit$optimizer$incomplete)
    expect_equal(r$trials$nq[grepl("^check", r$trials$action)], 7)
  }
})

test_that("away from the bound the residual coordinate keeps its full adaptation (accuracy)", {
  s <- sim_rescor(N = 500, psi = 3, seed = 11)
  m <- mofia_model(s$data, items = s$items, moderators = "x", rescor = list(items = c("y1", "y2"), sign = 1))
  th <- s$theta[m$par$name]
  ll_at <- function(nq) {
    nodes <- MoFIA:::.mofia_nodes(nq, m$D); ad <- MoFIA:::.mofia_adapt(th, m, "logit", nodes)
    structure(as.numeric(MoFIA:::.mofia_ll(th, m, "logit", nodes, adapt = ad)), shift = max(abs(ad$m[, m$rescor$factor])))
  }
  oracle <- ll_at(41); l11 <- ll_at(11)
  expect_gt(attr(l11, "shift"), 0.1)                      # shifted in the residual coordinate
  expect_lt(abs(l11 - oracle), 1e-3)
})

test_that("a saddle at the bound is not reported as a boundary maximum (review B2)", {
  set.seed(28); z <- stats::rbinom(100, 1, 0.5)
  flip <- function(p) ifelse(stats::runif(100) < p, 1 - z, z)
  d <- data.frame(y1 = z, y2 = flip(.8), y3 = flip(.1), y4 = flip(.2)); d <- rbind(d, 1 - d)
  m <- mofia_model(d, items = paste0("y", 1:4), rescor = list(items = c("y1", "y2"), sign = 1))
  st <- stats::setNames(numeric(nrow(m$par)), m$par$name)
  # started at the symmetric point (all parameters 0) the optimizer does not move: a saddle with psi at 0
  f1 <- suppressWarnings(mofia(m, start = st, nq = 11, accuracy = NULL, compute_se = FALSE))
  expect_identical(f1$coefficients[["psi[.rc1]"]], 0)
  expect_identical(f1$rescor$status, "boundary_unverified")              # no information: not verified
  f2 <- suppressWarnings(mofia(m, start = st, nq = 11, accuracy = NULL))
  expect_identical(f2$status, "saddle"); expect_false(f2$converged)
  expect_identical(f2$rescor$status, "boundary_unverified")
  expect_output(print(f2), "not a verified maximum")
})

test_that("likelihood-ratio tests refuse an unverified point at the bound (delta review, finding 1)", {
  # identical responses in two moderator groups; started at 0 for every coefficient, the restricted model stops at a
  # saddle with psi = 0 (reviewer: LR 109.6, p = 1e-25 against the verified p = .9999)
  set.seed(28); n <- 100; z <- stats::rnorm(n)
  a <- as.data.frame(sapply(c(1.3, -1.2, 1.3, 1.4), function(l) as.integer(z * l + stats::rlogis(n) > 0)))
  names(a) <- paste0("y", 1:4); a <- rbind(a, 1 - a); d <- rbind(cbind(a, x = 0), cbind(a, x = 1))
  mk <- function(free, zero, se) {
    m <- mofia_model(d, items = names(a), moderators = "x", mean_moderation = FALSE, var_moderation = FALSE,
                     threshold_moderation = if (free) "y4", rescor = list(items = c("y1", "y2"), sign = 1))
    th <- stats::setNames(numeric(nrow(m$par)), m$par$name)
    if (!zero) th[m$par$block == "lambda0"] <- c(1.3, -1.2, 1.3, 1.4)
    suppressWarnings(mofia(m, start = th, nq = 11, accuracy = NULL, se = se))
  }
  saddle <- mk(FALSE, TRUE, FALSE); larger <- mk(TRUE, FALSE, TRUE); restricted <- mk(FALSE, FALSE, TRUE)
  expect_true(saddle$converged); expect_identical(saddle$rescor$status, "boundary_unverified")
  expect_error(mofia_lrt(saddle, larger, scaled = FALSE), "not verified as a maximum")
  expect_error(anova(saddle, larger, scaled = FALSE), "not verified as a maximum")
  expect_identical(c(restricted$rescor$status, larger$rescor$status), c("boundary", "boundary"))
  expect_gt(mofia_lrt(restricted, larger, scaled = FALSE)$p_value, 0.99)
})

test_that("comparisons with the residual variance at its bound equal the no-pair comparison (review B3)", {
  skip_on_cran()
  s <- sim_rescor(N = 330, psi = 1.5, sign = -1, seed = 5)
  mk <- function(thr, rc) mofia_model(s$data, items = s$items, moderators = "x", threshold_moderation = thr,
                                      rescor = if (rc) list(items = c("y1", "y2"), sign = 1))
  fit <- function(m) mofia(m, nq = 11, accuracy = NULL)
  p0 <- fit(mk(NULL, TRUE)); p1 <- fit(mk("y4", TRUE)); n0 <- fit(mk(NULL, FALSE)); n1 <- fit(mk("y4", FALSE))
  expect_identical(c(p0$at_bound, p1$at_bound), c("psi[.rc1]", "psi[.rc1]"))
  for (info in c("exact", "reduced")) {
    a <- mofia_lrt(p0, p1, information = info, sb2010 = TRUE); b <- mofia_lrt(n0, n1, information = info, sb2010 = TRUE)
    expect_equal(a$df, b$df); expect_equal(a$LR, b$LR, tolerance = 1e-6)
    expect_equal(a$cd, b$cd, tolerance = 1e-4); expect_equal(a$p_value, b$p_value, tolerance = 1e-4)
    expect_identical(unique(a$psi_at_bound), "both"); expect_null(b$psi_at_bound)
  }
  expect_output(print(anova(p0, p1)), "at its bound 0 in")
  # reversing the pair gives the same model and is comparable
  p1r <- fit(mofia_model(s$data, items = s$items, moderators = "x", threshold_moderation = "y4",
                         rescor = list(items = c("y2", "y1"), sign = 1L)))
  expect_no_error(mofia_lrt(p0, p1r))
})

test_that("SB2010 that cannot be computed leaves SB2001, with and without a pair (delta review, finding 2)", {
  skip_on_cran()
  # the larger model's information is indefinite at the restricted estimates (the SB2010 evaluation point)
  set.seed(125); n <- 350; z <- stats::rnorm(n); u <- stats::rnorm(n); x <- rep(0:1, each = n / 2); x0 <- 2 * x - 1
  lw <- c(1.3, 1.1, 1.2, 1.1, .9)
  y <- sapply(1:5, function(j) as.integer(z * lw[j] + (if (j == 1) u * .7 + 1.8 * x0 else if (j == 2) -u * .7 + 1.8 * x0 else 0) +
                                            stats::rlogis(n) > 0))
  d <- data.frame(y, x = x); it <- paste0("y", 1:5); names(d)[1:5] <- it
  for (pair in c(FALSE, TRUE)) {
    mk <- function(free) {
      args <- list(data = d, items = it, moderators = "x", threshold_moderation = if (free) it[1:2], mean_moderation = FALSE, var_moderation = FALSE)
      if (pair) args$rescor <- list(items = it[1:2], sign = 1)
      mofia(do.call(mofia_model, args), nq = 11, accuracy = NULL)
    }
    f0 <- mk(FALSE); f1 <- mk(TRUE)
    t <- suppressWarnings(mofia_lrt(f0, f1, sb2010 = TRUE))
    expect_identical(t$test, c("Satorra-Bentler (2001)", "Satorra-Bentler (2010)"))
    expect_true(is.na(t$c1[2])); expect_true(is.na(t$p_value[2]))
    # with the pair, its variance is at the bound in the larger model only: the 2001 test has no valid correction
    # and the 2010 test is not available, so there is no p-value (statistical audit A1)
    if (pair) { expect_identical(t$psi_at_bound[1], "fit1"); expect_true(is.na(t$p_value[1]))
                expect_identical(t$reason, c("rescor_bound_one", "sb2010_unavailable")) }
    else expect_true(is.finite(t$p_value[1]))
    # as on main (d9713f6), up to the optimizer's precision: 244.8235 with the continuity-corrected start thresholds
    if (!pair) expect_equal(t$statistic[1], 244.8227, tolerance = 1e-5)
  }
})

test_that("standard errors near the bound, unassessed precision, rebuilds and linear covariances", {
  skip_on_cran()
  s <- sim_rescor(N = 500, psi = 1.2, seed = 11)
  m <- mofia_model(s$data, items = s$items, moderators = "x", rescor = list(items = c("y1", "y2")))
  f <- mofia(m)
  # within one finite-difference step of the bound the information uses a forward difference in psi; against a
  # second-order forward difference of the log-likelihood with the same (re-adapted) rule
  pseudo <- f; pseudo$coefficients[["psi[.rc1]"]] <- 5e-6
  nodes <- MoFIA:::.mofia_nodes(f$nq, m$D)
  pseudo$adapt <- MoFIA:::.mofia_adapt(pseudo$coefficients, m, f$link, nodes, f$adapt)
  V <- MoFIA:::.mofia_se(pseudo)$vcov$exact$ML
  expect_true(is.finite(V["psi[.rc1]", "psi[.rc1]"])); expect_gt(V["psi[.rc1]", "psi[.rc1]"], 0)
  llp <- function(p) { t <- pseudo$coefficients; t[["psi[.rc1]"]] <- p
                       as.numeric(MoFIA:::.mofia_ll(t, m, f$link, nodes, adapt = pseudo$adapt)) }
  h <- 1e-5; p0 <- 5e-6
  curv <- -(2 * llp(p0) - 5 * llp(p0 + h) + 4 * llp(p0 + 2 * h) - llp(p0 + 3 * h)) / h^2
  expect_equal(solve(V)["psi[.rc1]", "psi[.rc1]"], curv, tolerance = 2e-2)
  # a factor named .rc1 in a model without a pair is printed (the name is reserved only with a pair)
  expect_output(print(mofia_model(s$data, loadings = list(.rc1 = s$items))), "1 factor\\(s\\): \\.rc1")
  # without standard errors the precision of rho is not assessed (NA, not FALSE)
  f0 <- mofia(m, start = f$coefficients, compute_se = FALSE)
  expect_identical(f0$rescor$status, "interior")
  expect_true(is.na(mofia_rescor(f0)$poorly_determined))
  expect_output(print(f0), "precision was not assessed")
  # repeated rebuilds keep the parameter table and the pair
  m2 <- MoFIA:::.rebuild(MoFIA:::.rebuild(m))
  expect_identical(m2$par, m$par); expect_identical(m2$rescor, m$rescor)
  # two substantive factors with a linearly moderated covariance and a pair (allowed, as without the pair)
  s6 <- sim_rescor(N = 400, p = 7, seed = 13)
  ml <- mofia_model(s6$data, loadings = list(f = c("y1", "y2", "y3", "y4"), g = c("y5", "y6", "y7")), moderators = "x",
                    cov_param = "linear", cor_moderation = TRUE, rescor = list(items = c("y1", "y2")))
  expect_true("cov1[f,g,x]" %in% ml$par$name)
  expect_true(is.finite(mofia(ml, compute_se = FALSE)$loglik))
})
