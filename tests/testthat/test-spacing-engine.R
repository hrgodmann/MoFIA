test_that("spacing scores agree with numerical case derivatives for both engines", {
  s <- sim_two_factor(N = 92, continuous = TRUE)
  s$data$y2[1:4] <- NA
  s$data$y4 <- pmin(s$data$y4, 2)
  s$data$y6[8:11] <- NA
  for (form in c("linear", "loglinear")) {
    m <- do.call(mofia_model, c(list(data = s$data, threshold_spacing = form,
                       spacing_moderation = list(y2 = "x2", y3 = c("x1", "x2"), y4 = "x1")), s$args))
    th <- s$theta[m$par$name]
    names(th) <- m$par$name
    th[m$par$block == "gap"] <- seq(-0.15, 0.15, length.out = 7)
    nodes <- MoFIA:::.mofia_nodes(7, 2)
    for (link in c("logit", "probit")) {
      ad <- MoFIA:::.mofia_adapt(th, m, link, nodes)
      ll <- function(p, engine = "cpp", scores = FALSE)
        MoFIA:::.mofia_ll(p, m, link, nodes, scores, per_person = TRUE, adapt = ad, engine = engine)
      a <- ll(th, "cpp", TRUE); b <- ll(th, "R", TRUE)
      expect_equal(as.numeric(a), as.numeric(b), tolerance = 1e-10)
      expect_equal(attr(a, "scores"), attr(b, "scores"), tolerance = 1e-9)
      expect_equal(attr(a, "phi_scores"), attr(b, "phi_scores"), tolerance = 1e-8)
      # Vary baseline thresholds and slopes on the optimizer scale as well.
      raw <- MoFIA:::.to_raw(th, m)
      grad <- MoFIA:::.grad_raw(raw, colSums(attr(a, "scores")), m)
      k <- which(m$par$block %in% c("gap", "tau"))
      for (i in k) {
        h <- replace(numeric(length(th)), i, 1e-5)
        fd <- (ll(th + h) - ll(th - h)) / 2e-5
        expect_lt(max(abs(fd - attr(a, "scores")[, i])), 1e-6)
        num <- sum(ll(MoFIA:::.to_nat(raw + h, m)) - ll(MoFIA:::.to_nat(raw - h, m))) / 2e-5
        expect_lt(abs(num - grad[i]), 1e-5)
      }
    }
  }
})

test_that("reduced information accounts for both log-gap curvature terms", {
  s <- sim_two_factor(N = 84)
  for (form in c("linear", "loglinear")) {
    m <- do.call(mofia_model, c(list(data = s$data, threshold_spacing = form,
                                      spacing_moderation = "y3"), s$args))
    th <- stats::setNames(s$theta[m$par$name], m$par$name)
    tt <- which(m$par$block == "tau" & m$par$item == 3)
    gi <- which(m$par$block == "gap")
    th[tt] <- c(-1.1, 0.2, 1.15)
    th[gi] <- c(-0.11, 0.07, 0.08, -0.06)
    ll <- MoFIA:::.mofia_ll(th, m, scores = TRUE, nodes = MoFIA:::.mofia_nodes(7, 2))
    C <- MoFIA:::.constraint_curvature(th, m, attr(ll, "phi_scores"))
    if (form == "linear") {
      expect_equal(max(abs(C[gi, ])), 0)
      next
    }
    # Reconstruct the derivative w.r.t. actual thresholds by treating the
    # per-row map from base cutpoints to fitted cutpoints as a linear map.
    A <- attr(ll, "scores")[, tt]
    B <- diff(diag(3)); H <- t(B) %*% solve(tcrossprod(B))
    Z <- m$X %*% matrix(th[gi], 2, byrow = TRUE)
    U <- t(vapply(seq_len(m$N), function(i) {
      J <- diag(3) + H %*% diag(expm1(Z[i, ])) %*% B
      drop(solve(t(J), A[i, ]))
    }, numeric(3)))
    # Hold the U weights fixed and difference a scalar function of natural
    # parameters. This independently tests the sign and the cross terms.
    obj <- function(v) {
      z <- m$X %*% matrix(v[-(1:3)], 2, byrow = TRUE)
      T <- exp(z) * matrix(diff(v[1:3]), m$N, 2, byrow = TRUE)
      cut <- cbind(0, T[, 1], rowSums(T))
      sum(U * (cut - rowMeans(cut) + mean(v[1:3])))
    }
    idx <- c(tt, gi); p <- th[idx]; h <- diag(length(p)) * 1e-4
    for (i in seq_along(idx)) for (j in seq_len(i)) {
      d <- (obj(p + h[i, ] + h[j, ]) - obj(p + h[i, ] - h[j, ]) -
            obj(p - h[i, ] + h[j, ]) + obj(p - h[i, ] - h[j, ])) / 4e-8
      expect_lt(abs(d - C[idx[i], idx[j]]), 2e-6)
    }
    expect_lt(max(abs(C - t(C))), 1e-10)
    expect_gt(max(abs(C[tt, gi])), 0.01)
    expect_gt(max(abs(C[gi, gi])), 0.01)
  }
})

test_that("spacing preserves the old likelihood at zero and checks all fitted profiles", {
  set.seed(140)
  d <- data.frame(a = rep(0:2, 24), b = sample(0:2, 72, TRUE), c = sample(0:2, 72, TRUE),
                  x = seq(-1, 1, length.out = 72))
  d$a[1] <- NA
  make <- function(form) mofia_model(d, items = c("a", "b", "c"), moderators = "x",
                                        threshold_moderation = "a", threshold_spacing = form)
  m0 <- make("constant"); p <- MoFIA:::.mofia_start(m0)
  base <- MoFIA:::.mofia_ll(p, m0, scores = TRUE, per_person = TRUE)
  for (form in c("linear", "loglinear")) {
    m <- make(form); th <- MoFIA:::.mofia_start(m)
    a <- MoFIA:::.mofia_ll(th, m, scores = TRUE, per_person = TRUE)
    expect_equal(as.numeric(a), as.numeric(base), tolerance = 1e-13)
    expect_equal(attr(a, "scores")[, names(p)], attr(base, "scores"), tolerance = 1e-13)
    th[1:2] <- c(-0.5, 0.5)
    th["gap[a,2,x]"] <- if (form == "linear") 1 else 900
    for (engine in c("cpp", "R")) expect_identical(MoFIA:::.mofia_ll(th, m, engine = engine), -Inf)
    expect_error(mofia(m, start = th), "strictly increasing")
    th["gap[a,2,x]"] <- if (form == "linear") 1 - 1e-6 else 14
    r <- MoFIA:::.spacing_range(th, m)
    expect_lt(r$minimum, 1e-5)
    fake <- list(model = m, coefficients = th, link = "logit")
    expect_true("narrow_gap" %in% MoFIA:::.extreme_estimates(fake)$kind)
    if (form == "loglinear") expect_gt(MoFIA:::.large_shift(fake)$span[1], 15)
  }
})
