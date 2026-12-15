# Likelihood: marginal over the factors by (adaptive) product Gauss-Hermite
# quadrature. The C++ engine (src/mofia_core.cpp) handles any number of factors;
# the pure-R reference engine (one or two factors) is kept for testing.

.link_funs <- function(link = c("logit", "probit")) {
  link <- match.arg(link)
  if (link == "logit") list(F = stats::plogis, f = stats::dlogis, name = "logit")
  else                 list(F = stats::pnorm,  f = stats::dnorm,  name = "probit")
}

# Category probability p = F(u) - F(v) (u > v) on the log scale, with the ratios
# f(v)/p and f(u)/p, evaluated without cancellation: when the interval lies mostly
# in the upper half, p = F(-v) - F(-u); log F and log(1 - exp(.)) keep the tails
# accurate. u = +Inf or v = -Inf mark the open end of the first/last category.
.log1mexp <- function(x) ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x)))
.cat_logp <- function(u, v, link) {
  lF <- if (link == "logit") function(x) stats::plogis(x, log.p = TRUE) else function(x) stats::pnorm(x, log.p = TRUE)
  lf <- if (link == "logit") function(x) stats::dlogis(x, log = TRUE) else function(x) stats::dnorm(x, log = TRUE)
  up <- (u + v) > 0
  b <- ifelse(up, -v, u); c <- ifelse(up, -u, v)
  lFb <- lF(b); lFc <- lF(c)
  logp <- lFb + .log1mexp(pmin(lFc - lFb, 0))
  logp[is.nan(logp)] <- -Inf
  list(logp = logp, rlo = exp(lf(v) - logp), rhi = exp(lf(u) - logp))
}

# product Gauss-Hermite rule for N(0, I_D)
.mofia_nodes <- function(nq = 31, D = 1) {
  gq <- statmod::gauss.quad.prob(nq, dist = "normal")
  if (D == 1) return(list(T = matrix(gq$nodes, ncol = 1), logw = log(gq$weights), D = 1, nq = nq))
  g <- expand.grid(rep(list(seq_len(nq)), D))
  T <- sapply(seq_len(D), function(d) gq$nodes[g[[d]]])
  logw <- rowSums(sapply(seq_len(D), function(d) log(gq$weights[g[[d]]])))
  list(T = T, logw = logw, D = D, nq = nq)
}

# default number of quadrature nodes per dimension (models with only continuous items
# use exact adaptation, for which a few nodes suffice)
.default_nq <- function(D, continuous = FALSE)
  if (continuous) c(7, 7, 5, 5, 4, 3)[min(D, 6)] else c(31, 15, 9, 7, 5, 4)[min(D, 6)]

.mofia_threads <- function() max(1L, as.integer(getOption("mofia.threads", 1L)))

# log-likelihood dispatcher; adapt: NULL or list(m = N x D posterior means of z,
# Lc = N x D(D+1)/2 row-wise lower triangle of the posterior Cholesky factor)
.mofia_ll <- function(theta, spec, link = "logit", nodes = .mofia_nodes(31, spec$D),
                      scores = FALSE, per_person = FALSE, adapt = NULL, return_post = FALSE,
                      engine = getOption("mofia.engine", "cpp")) {
  f <- if (engine == "cpp") .mofia_ll_cpp else .mofia_ll_R
  f(theta, spec, link, nodes, scores, per_person, adapt, return_post)
}

# ---- reference engine (pure R, vectorised over persons x nodes) -----------------
.mofia_ll_R <- function(theta, spec, link = "logit", nodes = .mofia_nodes(31, spec$D),
                            scores = FALSE, per_person = FALSE, adapt = NULL, return_post = FALSE) {
  if (spec$D > 2) stop("The R reference engine supports 1 or 2 factors; use the C++ engine.")
  if (!is.null(adapt) && is.null(adapt$L11)) adapt <- .adapt_compat(adapt, spec$D)
  pr <- .unpack(theta, spec); X <- spec$X; Y <- spec$Y
  N <- spec$N; P <- spec$P; D <- spec$D; M <- nrow(nodes$T)
  for (j in seq_len(P)) if (is.unsorted(pr$tau[[j]], strictly = TRUE)) return(-Inf)
  st <- .structural(pr, spec); if (!st$ok) return(-Inf)
  gaps <- .gap_design(theta, spec)
  if (is.null(gaps)) return(-Inf)

  Tm <- lapply(seq_len(D), function(d) matrix(nodes$T[, d], N, M, byrow = TRUE))
  LW <- matrix(nodes$logw, N, M, byrow = TRUE)
  if (is.null(adapt)) {
    Z <- Tm
  } else {
    if (D == 1) {
      Z <- list(adapt$m[, 1] + adapt$L11 * Tm[[1]])
      LW <- LW + log(adapt$L11)
    } else {
      Z <- list(adapt$m[, 1] + adapt$L11 * Tm[[1]],
                adapt$m[, 2] + adapt$L21 * Tm[[1]] + adapt$L22 * Tm[[2]])
      LW <- LW + log(adapt$L11) + log(adapt$L22)
    }
    for (d in seq_len(D)) LW <- LW + stats::dnorm(Z[[d]], log = TRUE) - stats::dnorm(Tm[[d]], log = TRUE)
  }
  E <- vector("list", D)
  E[[1]] <- st$mu[, 1] + st$s[, 1] * Z[[1]]
  if (D == 2) { sq <- sqrt(1 - st$rho[, 1]^2)
                E[[2]] <- st$mu[, 2] + st$s[, 2] * (st$rho[, 1] * Z[[1]] + sq * Z[[2]]) }

  logLq <- matrix(0, N, M); keep <- vector("list", P)
  iscont <- if (is.null(spec$cont)) rep(FALSE, P) else spec$cont
  rcc <- .rescor_cont(spec, pr, link)                          # continuous members of a residual pair
  for (j in seq_len(P)) {
    a <- drop(X %*% pr$B[j, ]) + pr$nu0[j]
    lam <- vector("list", D)
    th <- if (iscont[j]) exp(pr$Om0[j] + drop(X %*% pr$Om[j, ])) else NULL
    mb <- if (!is.null(rcc) && j %in% rcc$j) .rescor_member(th, rcc$sg[match(j, rcc$j)], rcc$v, rcc$psi) else NULL
    for (d in seq_len(D)) if (spec$loadings[j, d]) {
      lam[[d]] <- if (!is.null(mb) && d == rcc$f) mb$a else pr$L0[j, d] + drop(X %*% pr$L1[j, d, ])
      a <- a + lam[[d]] * E[[d]]
    }
    if (iscont[j]) {
      if (!is.null(mb)) th <- mb$rv
      y <- Y[, j]; obs <- !is.na(y); r <- ifelse(obs, y, 0) - a
      lp <- -0.5 * log(2 * pi * th) - r^2 / (2 * th); lp[!obs, ] <- 0
      logLq <- logLq + lp
      if (scores) keep[[j]] <- list(cont = TRUE, lam = lam, r = r, th = th, obs = obs)
      next
    }
    y <- Y[, j]; obs <- !is.na(y); yy <- ifelse(obs, y, 0L)
    if (length(gaps) && !is.null(gaps[[j]])) {
      te <- cbind(-Inf, gaps[[j]]$cut, Inf)
      lo <- te[cbind(seq_len(N), yy + 1)]; hi <- te[cbind(seq_len(N), yy + 2)]
    } else {
      te <- c(-Inf, pr$tau[[j]], Inf)
      lo <- te[yy + 1]; hi <- te[yy + 2]
    }
    cp <- .cat_logp(hi - a, lo - a, link)
    lp <- cp$logp; lp[!obs, ] <- 0
    logLq <- logLq + lp
    if (scores) keep[[j]] <- c(list(lam = lam, rlo = cp$rlo, rhi = cp$rhi, obs = obs, yy = yy),
                               if (!is.null(spec$rescor) && spec$loadings[j, spec$rescor$factor]) list(u = hi - a, v = lo - a))
  }
  lw <- logLq + LW
  mx <- apply(lw, 1, max); lli <- mx + log(rowSums(exp(lw - mx)))
  out <- if (per_person) lli else sum(lli)
  post <- exp(lw - lli)
  if (return_post) {
    m <- sapply(seq_len(D), function(d) rowSums(post * Z[[d]])); m <- matrix(m, N, D)
    v11 <- pmax(rowSums(post * Z[[1]]^2) - m[, 1]^2, 1e-10)
    ad <- list(m = m, L11 = sqrt(v11))
    if (D == 2) {
      c21 <- rowSums(post * Z[[1]] * Z[[2]]) - m[, 1] * m[, 2]
      v22 <- rowSums(post * Z[[2]]^2) - m[, 2]^2
      ad$L21 <- c21 / ad$L11; ad$L22 <- sqrt(pmax(v22 - ad$L21^2, 1e-10))
    }
    attr(out, "adapt") <- ad
  }
  if (!scores) return(out)

  pt <- spec$par; S <- matrix(0, N, nrow(pt), dimnames = list(NULL, pt$name))
  A <- lapply(seq_len(D), function(d) matrix(0, N, M))        # d l / d eta_d at each node
  PH <- matrix(0, N, P)                                       # d l_i / d log theta_ij
  for (j in seq_len(P)) {
    k <- keep[[j]]
    if (isTRUE(k$cont)) {
      g <- k$r / k$th; g[!k$obs, ] <- 0
      h <- -0.5 + k$r^2 / (2 * k$th); h[!k$obs, ] <- 0
      pg <- rowSums(post * g); PH[, j] <- rowSums(post * h)
      if (!is.null(rcc) && j %in% rcc$j) PH[, j] <- .rescor_chain(PH[, j], rowSums(post * g * E[[rcc$f]]), k$lam[[rcc$f]])
      for (d in seq_len(D)) if (spec$loadings[j, d]) {
        pge <- rowSums(post * g * E[[d]])
        S[, pt$block == "lambda0" & pt$item == j & pt$factor %in% d] <- pge
        for (c in which(pt$block == "lambda1" & pt$item == j & pt$factor %in% d)) S[, c] <- X[, pt$mod[c]] * pge
        A[[d]] <- A[[d]] + k$lam[[d]] * g
      }
      for (c in which(pt$block == "beta" & pt$item == j)) S[, c] <- X[, pt$mod[c]] * pg
      S[, pt$block == "nu0" & pt$item == j] <- pg
      S[, pt$block == "omega0" & pt$item == j] <- PH[, j]
      for (c in which(pt$block == "omega" & pt$item == j)) S[, c] <- X[, pt$mod[c]] * PH[, j]
      next
    }
    g <- k$rlo - k$rhi; g[!k$obs, ] <- 0
    pg <- rowSums(post * g)
    for (d in seq_len(D)) if (spec$loadings[j, d]) {
      pge <- rowSums(post * g * E[[d]])
      S[, pt$block == "lambda0" & pt$item == j & pt$factor %in% d] <- pge
      for (c in which(pt$block == "lambda1" & pt$item == j & pt$factor %in% d)) S[, c] <- X[, pt$mod[c]] * pge
      A[[d]] <- A[[d]] + k$lam[[d]] * g
    }
    for (c in which(pt$block == "beta" & pt$item == j)) S[, c] <- X[, pt$mod[c]] * pg
    dlo <- rowSums(post * (-k$rlo)); dhi <- rowSums(post * k$rhi)
    dlo[!k$obs] <- 0; dhi[!k$obs] <- 0
    tcols <- which(pt$block == "tau" & pt$item == j)
    for (kk in seq_along(tcols)) S[, tcols[kk]] <- ifelse(k$yy == kk, dlo, 0) + ifelse(k$yy + 1 == kk, dhi, 0)
  }
  dmu <- sapply(seq_len(D), function(d) rowSums(post * A[[d]])); dmu <- matrix(dmu, N, D)
  for (c in which(pt$block == "gamma")) S[, c] <- X[, pt$mod[c]] * dmu[, pt$factor[c]]
  ds <- matrix(0, N, D)
  ds[, 1] <- rowSums(post * A[[1]] * Z[[1]])
  if (D == 2) {
    rho <- st$rho[, 1]; s1 <- st$s[, 1]; s2 <- st$s[, 2]
    ds[, 2] <- rowSums(post * A[[2]] * (rho * Z[[1]] + sq * Z[[2]]))
    dr <- rowSums(post * A[[2]] * s2 * (Z[[1]] - rho / sq * Z[[2]]))   # d l / d rho
    if (!is.null(spec$rescor)) dr[] <- 0     # the correlation with the residual factor is fixed at 0
    if (spec$cov_param == "fisherz") {
      du <- dr * (1 - rho^2)
      S[, pt$block == "r0"] <- du
      for (c in which(pt$block == "r1")) S[, c] <- X[, pt$mod[c]] * du
    } else {
      if (is.null(spec$rescor)) { ds[, 1] <- ds[, 1] - dr * rho / s1; ds[, 2] <- ds[, 2] - dr * rho / s2 }
      dc <- if (is.null(spec$rescor)) dr / (s1 * s2) else 0 * dr
      S[, pt$block == "r0"] <- dc
      for (c in which(pt$block == "r1")) S[, c] <- X[, pt$mod[c]] * dc
    }
  }
  for (c in which(pt$block == "delta")) {
    d <- pt$factor[c]; S[, c] <- X[, pt$mod[c]] * ds[, d] * st$s[, d] / 2
  }
  for (c in which(pt$block == "delta0")) { d <- pt$factor[c]; S[, c] <- ds[, d] * st$s[, d] / 2 }
  if (any(pt$block == "psi")) {             # residual correlation: QZ = E[z_rc^2 (A_rc^2 + H_rc)] (see mofia_core.cpp)
    rc <- spec$rescor$factor; kap <- if (link == "logit") function(x) -tanh(x / 2) else function(x) -x
    if (all(st$s[, rc] >= .psi_switch)) {
      for (c in which(pt$block == "psi")) S[, c] <- .psi_score(ds[, rc], st$s[, rc], NULL)
    } else {
    H <- matrix(0, N, M)
    for (j in seq_len(P)) if (spec$loadings[j, rc]) {
      k <- keep[[j]]; lr <- k$lam[[rc]]
      h <- if (isTRUE(k$cont)) matrix(-1 / k$th, N, M) else {
        g <- k$rlo - k$rhi
        ifelse(is.finite(k$u), k$rhi * kap(k$u), 0) - ifelse(is.finite(k$v), k$rlo * kap(k$v), 0) - g^2
      }
      h[!k$obs, ] <- 0
      H <- H + lr^2 * h
    }
    QZ <- rowSums(post * Z[[rc]]^2 * (A[[rc]]^2 + H))
    for (c in which(pt$block == "psi")) S[, c] <- .psi_score(ds[, rc], st$s[, rc], QZ)
    }
    if (!is.null(rcc)) for (c in which(pt$block == "psi")) S[, c] <- S[, c] - rowSums(PH[, rcc$j, drop = FALSE]) / (rcc$v + rcc$psi)
  }
  # derivatives w.r.t. the person-specific factor (residual) variances and the
  # factor covariance, each holding the others fixed (the model's person-level parameters):
  # W[, d] = d l_i / d log vf_d,i ;  W[, "cov"] = d l_i / d cov12_i
  if (D == 1) {
    W <- cbind(logvf1 = ds[, 1] * st$s[, 1] / 2)
  } else {
    ds1r <- rowSums(post * A[[1]] * Z[[1]])
    ds2r <- rowSums(post * A[[2]] * (rho * Z[[1]] + sq * Z[[2]]))
    W <- if (is.null(spec$rescor)) cbind(logvf1 = (ds1r - dr * rho / s1) * s1 / 2, logvf2 = (ds2r - dr * rho / s2) * s2 / 2,
                                         cov = dr / (s1 * s2))
         else cbind(logvf1 = ds1r * s1 / 2, logvf2 = ds2r * s2 / 2, cov = 0 * dr)
  }
  if (length(gaps)) {
    chain <- .gap_chain(S, W, gaps, X)
    S <- chain$S; W <- chain$W
  }
  attr(out, "scores") <- S
  attr(out, "phi_scores") <- W
  attr(out, "resvar_scores") <- PH
  out
}

# ---- residual correlation: effective loadings and conditional variances ----------------
# The variance v in rho = s psi / (v + psi): 1 for a pair of two continuous items, otherwise the variance of the
# link's error (pi^2 / 3 logit, 1 probit). It is taken from the link of the evaluation (the model does not store a
# link), so a mixed pair needs it: NULL is an error there, never a silent default.
.rescor_v <- function(spec, link) {
  rc <- spec$rescor; cont <- spec$cont %||% rep(FALSE, spec$P)
  if (all(cont[rc$idx])) return(1)
  if (is.null(link)) stop("Internal error: the link is needed for a residual correlation with a categorical item.")
  if (link == "logit") pi^2 / 3 else 1
}
# The continuous members of the pair: item indices, their signs on the residual factor, v, psi and the residual factor
# (NULL without a pair or without a continuous member). A continuous member j keeps its total residual variance
# T_j = exp(omega0_j + x'omega_j) as its parameter; it loads on the residual factor with s_j sqrt(T_j / (v + psi)) and
# has the conditional residual variance T_j v / (v + psi) (.rescor_member). Then Var(y_j | eta, x) = T_j, the
# correlation with its partner (residual, or latent-response residual) is s psi / (v + psi) for every kind of pair and
# every x, it does not depend on the item's units, and psi = 0 is the model without the pair.
.rescor_cont <- function(spec, pr, link) {
  rc <- spec$rescor; if (is.null(rc)) return(NULL)
  cont <- spec$cont %||% rep(FALSE, spec$P); m <- cont[rc$idx]
  if (!any(m)) return(NULL)
  list(j = rc$idx[m], sg = c(1, rc$sign)[m], v = .rescor_v(spec, link), psi = pr$psi, f = rc$factor)
}
# loading on the residual factor and conditional residual variance of a continuous member with total residual variance T
.rescor_member <- function(T, sg, v, psi) list(a = sg * sqrt(T / (v + psi)), rv = T * v / (v + psi))
# d l / d log T_j of the continuous members: the engine's d l / d log(conditional variance) PH plus the path through
# the loading a on the residual factor (d a / d log T = a / 2; PGEr = d l / d a). The psi score then gains
# -sum_j (d l / d log T_j) / (v + psi), since d log(variance) / d psi = -1 / (v + psi) and d a / d psi = -a / (2 (v + psi))
# at fixed T (also at psi = 0, where the residual factor's own part is QZ / 2, see .psi_score).
.rescor_chain <- function(PH, PGEr, a) PH + PGEr * a / 2

# ---- person-level inputs of the engine ------------------------------------------
# NU (N x P) item shifts incl. intercepts of continuous items; LAM (N x P*D) loadings;
# RV (N x P) residual variances of continuous items (conditional on the residual factor for a continuous member of a
# residual pair; TV the total residual variances); CL (N x D(D+1)/2) Cholesky factor
# of the factor covariance matrix (row-wise lower triangle); NULL if invalid. 'link' is needed for a mixed residual
# pair (see .rescor_v).
.engine_inputs <- function(theta, spec, link = NULL) {
  pr <- .unpack(theta, spec); X <- spec$X; N <- spec$N; P <- spec$P; D <- spec$D; Tn <- D * (D + 1) / 2
  for (j in seq_len(P)) if (is.unsorted(pr$tau[[j]], strictly = TRUE)) return(NULL)
  st <- .structural(pr, spec); if (!st$ok) return(NULL)
  NU <- X %*% t(pr$B) + matrix(pr$nu0, N, P, byrow = TRUE)
  cont <- if (is.null(spec$cont)) rep(FALSE, P) else spec$cont
  RV <- matrix(1, N, P)
  for (j in which(cont)) RV[, j] <- exp(pr$Om0[j] + drop(X %*% pr$Om[j, ]))
  LAM <- matrix(0, N, P * D)
  for (d in seq_len(D)) for (j in seq_len(P)) if (spec$loadings[j, d])
    LAM[, j + P * (d - 1)] <- pr$L0[j, d] + drop(X %*% pr$L1[j, d, ])
  TV <- RV; rcc <- .rescor_cont(spec, pr, link)
  if (!is.null(rcc)) for (k in seq_along(rcc$j)) {      # continuous members of a residual pair
    j <- rcc$j[k]; mb <- .rescor_member(TV[, j], rcc$sg[k], rcc$v, rcc$psi)
    LAM[, j + P * (rcc$f - 1)] <- mb$a; RV[, j] <- mb$rv
  }
  Lr <- function(d, e) if (D == 1) rep(1, N) else st$Lr[[d]][[e]]
  CL <- matrix(0, N, Tn)                                 # Cholesky of Sigma_i = diag(s) R diag(s)
  for (d in seq_len(D)) for (e in seq_len(d)) CL[, .lt_index(d, e)] <- st$s[, d] * Lr(d, e)
  list(pr = pr, st = st, NU = NU, LAM = LAM, RV = RV, TV = TV, CL = CL, cont = cont, Lr = Lr, rcc = rcc)
}

# Exact posterior of the standardized factors z (eta = mu + C z, z ~ N(0, I)) given the
# continuous items only (normal-normal conjugacy): precision Q = I + A' Theta^-1 A with
# A = Lambda C, mean m = Q^-1 A' Theta^-1 (y - nu - Lambda mu). Returns the adaptive
# state (m, Lc) and, per person, the number of observed continuous items.
#
# Q is formed and inverted directly while its diagonal is at most .cont_qmax: then its
# condition number is at most D * .cont_qmax, the inverse is accurate to about 1e-8
# relative (the adaptive rule's error is of second order in it), and the posterior
# variances stay above the floor of .chol_cov_batch(). A larger entry means a residual
# variance near zero relative to its loading: Q's entries are then of order 1 / variance,
# which absorbs the unit part and loses the small posterior variances (and the floor would
# make the rule far too wide). Such persons are computed in square-root form
# (.cont_posterior_sqrt).
.cont_qmax <- 1e8
.cont_posterior <- function(theta, spec, link = NULL, ei = .engine_inputs(theta, spec, link)) {
  if (is.null(ei)) return(NULL)
  N <- spec$N; P <- spec$P; D <- spec$D; cont <- which(ei$cont)
  Cf <- function(d, e) if (e > d) 0 else ei$CL[, .lt_index(d, e)]
  Q <- array(0, c(N, D, D)); b <- matrix(0, N, D); nobs <- integer(N)
  for (d in seq_len(D)) Q[, d, d] <- 1
  for (j in cont) {
    y <- spec$Y[, j]; o <- !is.na(y); nobs <- nobs + o
    lam <- sapply(seq_len(D), function(d) ei$LAM[, j + P * (d - 1)]); lam <- matrix(lam, N, D)
    A <- sapply(seq_len(D), function(e) Reduce(`+`, lapply(e:D, function(d) lam[, d] * Cf(d, e)))); A <- matrix(A, N, D)
    mu_lin <- rowSums(lam * ei$st$mu)
    w <- ifelse(o, 1 / ei$RV[, j], 0); r <- ifelse(o, y - ei$NU[, j] - mu_lin, 0)
    for (d in seq_len(D)) {
      b[, d] <- b[, d] + w * A[, d] * r
      for (e in seq_len(D)) Q[, d, e] <- Q[, d, e] + w * A[, d] * A[, e]
    }
  }
  # persons whose posterior is concentrated (a diagonal entry of Q above .cont_qmax, i.e. a
  # posterior variance of about 1 / .cont_qmax or less) are computed in square-root form
  qd <- matrix(vapply(seq_len(D), function(d) Q[, d, d], numeric(N)), N, D)
  sq <- !(is.finite(rowSums(qd)) & is.finite(rowSums(b)) & apply(qd, 1, max) <= .cont_qmax)
  if (any(sq)) { for (d in seq_len(D)) for (e in seq_len(D)) Q[sq, d, e] <- as.numeric(d == e); b[sq, ] <- 0 }
  # batch inverse of Q via its Cholesky factor (D is small)
  L <- array(0, c(N, D, D))
  for (j in seq_len(D)) {
    v <- Q[, j, j] - (if (j > 1) rowSums(L[, j, seq_len(j - 1), drop = FALSE]^2) else 0)
    L[, j, j] <- sqrt(v)
    if (j < D) for (i in (j + 1):D)
      L[, i, j] <- (Q[, i, j] - (if (j > 1) rowSums(L[, i, seq_len(j - 1), drop = FALSE] * L[, j, seq_len(j - 1), drop = FALSE]) else 0)) / L[, j, j]
  }
  Li <- array(0, c(N, D, D))                              # L^-1 (lower triangular)
  for (i in seq_len(D)) {
    Li[, i, i] <- 1 / L[, i, i]
    if (i > 1) for (j in seq_len(i - 1)) {
      acc <- 0
      for (k in j:(i - 1)) acc <- acc + L[, i, k] * Li[, k, j]
      Li[, i, j] <- -acc / L[, i, i]
    }
  }
  S <- matrix(0, N, D * (D + 1) / 2); m <- matrix(0, N, D)
  Sfull <- array(0, c(N, D, D))
  for (d in seq_len(D)) for (e in seq_len(D)) Sfull[, d, e] <- rowSums(Li[, , d, drop = FALSE] * Li[, , e, drop = FALSE])
  for (d in seq_len(D)) {
    m[, d] <- rowSums(matrix(Sfull[, d, ], N, D) * b)
    for (e in seq_len(d)) S[, .lt_index(d, e)] <- Sfull[, d, e]
  }
  out <- list(m = m, Lc = .chol_cov_batch(S, D), nobs = nobs)
  if (any(sq)) { r <- .cont_posterior_sqrt(theta, spec, ei = ei); out$m[sq, ] <- r$m[sq, ]; out$Lc[sq, ] <- r$Lc[sq, ] }
  out
}

# Square-root form of .cont_posterior(), exact for concentrated posteriors. Q itself is
# never formed: its triangular factor is built by Givens rotations from the identity and the
# rows Theta^-1/2 A of the observed items (a QR factorisation of [I; Theta^-1/2 A], with the
# right-hand side Theta^-1/2 (y - nu - Lambda mu) rotated along), in reversed coordinate
# order so that Q = G'G with G lower triangular. Then Lc = G^-1 is lower triangular with
# Lc Lc' = Q^-1, and m = G^-1 G'^-1 A' Theta^-1 r comes by back substitution. No explicit
# inverse, no refactorisation, no floor; the diagonal of G is at least 1, so Lc is finite
# whenever the inputs are.
.cont_posterior_sqrt <- function(theta, spec, link = NULL, ei = .engine_inputs(theta, spec, link)) {
  if (is.null(ei)) return(NULL)
  N <- spec$N; P <- spec$P; D <- spec$D; cont <- which(ei$cont); rv <- D:1
  Cf <- function(d, e) if (e > d) 0 else ei$CL[, .lt_index(d, e)]
  G <- array(0, c(N, D, D)); for (d in seq_len(D)) G[, d, d] <- 1   # upper triangular in reversed order
  rho <- matrix(0, N, D); nobs <- integer(N)
  for (j in cont) {
    y <- spec$Y[, j]; o <- !is.na(y); nobs <- nobs + o
    lam <- sapply(seq_len(D), function(d) ei$LAM[, j + P * (d - 1)]); lam <- matrix(lam, N, D)
    A <- sapply(seq_len(D), function(e) Reduce(`+`, lapply(e:D, function(d) lam[, d] * Cf(d, e)))); A <- matrix(A, N, D)
    mu_lin <- rowSums(lam * ei$st$mu)
    sw <- ifelse(o, 1 / sqrt(ei$RV[, j]), 0)
    x <- A[, rv, drop = FALSE] * sw                       # the item's row, reversed
    t <- ifelse(o, y - ei$NU[, j] - mu_lin, 0) * sw       # and its right-hand side
    for (k in seq_len(D)) {                               # rotate row k of (G, rho) against (x, t)
      g <- G[, k, k]; sc <- pmax(abs(g), abs(x[, k])); r <- sc * sqrt((g / sc)^2 + (x[, k] / sc)^2)
      cs <- g / r; sn <- x[, k] / r; G[, k, k] <- r
      if (k < D) for (l in (k + 1):D) { gl <- G[, k, l]; G[, k, l] <- cs * gl + sn * x[, l]; x[, l] <- cs * x[, l] - sn * gl }
      rk <- rho[, k]; rho[, k] <- cs * rk + sn * t; t <- cs * t - sn * rk
    }
  }
  U <- array(0, c(N, D, D)); mr <- matrix(0, N, D)       # U = G^-1 (upper), mr = G^-1 rho
  for (i in D:1) {
    U[, i, i] <- 1 / G[, i, i]; acc <- rho[, i]
    if (i < D) for (j in (i + 1):D) {
      U[, i, j] <- -Reduce(`+`, lapply((i + 1):j, function(k) G[, i, k] * U[, k, j])) / G[, i, i]
      acc <- acc - G[, i, j] * mr[, j]
    }
    mr[, i] <- acc / G[, i, i]
  }
  Lc <- matrix(0, N, D * (D + 1) / 2); m <- matrix(0, N, D)
  for (d in seq_len(D)) {                                 # back to the original order
    m[, d] <- mr[, rv[d]]
    for (e in seq_len(d)) Lc[, .lt_index(d, e)] <- U[, rv[d], rv[e]]
  }
  list(m = m, Lc = Lc, nobs = nobs)
}

# Closed-form log-likelihood of a model with only continuous items: y_i is normal with mean
# nu_i + Lambda_i mu_i and covariance Sigma_i = Lambda_i C_i C_i' Lambda_i' + Theta_i, so no
# quadrature is needed. Batch Cholesky factorisation of Sigma_i over persons; for a missing
# item the row and column are replaced by those of the identity, with a zero residual and no
# constant. Unlike the posterior of the factors, Sigma_i stays well conditioned when a
# residual variance approaches zero, so this checks the quadrature independently (mofia()).
# -Inf if the parameters are invalid; NaN where Sigma_i is not positive definite.
# 'rv' (an N x P matrix, NA where not given) replaces residual variances, e.g. by exactly 0 for the
# cases of a group at the boundary (a value the log-linear parameterization cannot express).
.cont_loglik <- function(theta, spec, per_person = FALSE, rv = NULL) {
  if (!all(spec$cont)) stop("The closed-form log-likelihood needs a model with only continuous items.")
  ei <- .engine_inputs(theta, spec); if (is.null(ei)) return(-Inf)       # all continuous: v = 1 for a pair
  if (!is.null(rv)) { k <- !is.na(rv); ei$RV[k] <- rv[k] }
  N <- spec$N; P <- spec$P; D <- spec$D; o <- !is.na(spec$Y)
  lam <- function(j) matrix(vapply(seq_len(D), function(d) ei$LAM[, j + P * (d - 1)], numeric(N)), N, D)
  A <- lapply(seq_len(P), function(j) {                   # rows of Lambda_i C_i
    l <- lam(j); matrix(vapply(seq_len(D), function(e) Reduce(`+`, lapply(e:D, function(d) l[, d] * ei$CL[, .lt_index(d, e)])), numeric(N)), N, D) })
  r <- vapply(seq_len(P), function(j) ifelse(o[, j], spec$Y[, j] - ei$NU[, j] - rowSums(lam(j) * ei$st$mu), 0), numeric(N))
  r <- matrix(r, N, P)
  L <- vector("list", P); z <- matrix(0, N, P); logdet <- numeric(N)
  for (j in seq_len(P)) {
    L[[j]] <- vector("list", j)
    for (k in seq_len(j)) {
      s <- rowSums(A[[j]] * A[[k]]) + (if (j == k) ei$RV[, j] else 0)
      s <- ifelse(o[, j] & o[, k], s, as.numeric(j == k))
      if (k > 1) for (l in seq_len(k - 1)) s <- s - L[[j]][[l]] * L[[k]][[l]]
      L[[j]][[k]] <- if (k < j) s / L[[k]][[k]] else ifelse(s > 0, sqrt(abs(s)), NaN)
    }
    zz <- r[, j]; if (j > 1) for (l in seq_len(j - 1)) zz <- zz - L[[j]][[l]] * z[, l]
    z[, j] <- zz / L[[j]][[j]]; logdet <- logdet + log(abs(L[[j]][[j]]))
  }
  ll <- -0.5 * (rowSums(o) * log(2 * pi) + rowSums(z^2)) - logdet
  if (per_person) ll else sum(ll)
}

# ---- C++ engine ---------------------------------------------------------------
.mofia_ll_cpp <- function(theta, spec, link = "logit", nodes = .mofia_nodes(31, spec$D),
                              scores = FALSE, per_person = FALSE, adapt = NULL, return_post = FALSE) {
  ei <- .engine_inputs(theta, spec, link); if (is.null(ei)) return(-Inf)
  pr <- ei$pr; st <- ei$st; X <- spec$X; N <- spec$N; P <- spec$P; D <- spec$D; Tn <- D * (D + 1) / 2
  NU <- ei$NU; RV <- ei$RV; LAM <- ei$LAM; CL <- ei$CL; cont <- ei$cont; Lr <- ei$Lr
  YC <- matrix(NaN, N, P)
  for (j in which(cont)) YC[, j] <- ifelse(is.na(spec$Y[, j]), NaN, spec$Y[, j])
  Yi <- spec$Y; Yi[, cont] <- 0; storage.mode(Yi) <- "integer"
  tau_off <- c(0L, cumsum(spec$K - 1L))
  ad <- !is.null(adapt); if (ad) adapt <- .adapt_compat(adapt, D)
  flat <- unlist(pr$tau, use.names = FALSE)
  gaps <- .gap_design(theta, spec)
  if (is.null(gaps)) return(-Inf)
  if (length(gaps)) {
    cut <- matrix(flat, length(flat), N)
    for (j in which(lengths(gaps) > 0L))
      cut[tau_off[j] + seq_along(pr$tau[[j]]), ] <- t(gaps[[j]]$cut)
    flat <- as.vector(cut)
  }
  res <- mofia_core_cpp(
    Yi, NU, LAM, as.integer(as.vector(spec$loadings)), flat, as.integer(tau_off),
    st$mu, CL, nodes$T, nodes$logw, ad, if (ad) adapt$m else matrix(0, 0, D), if (ad) adapt$Lc else matrix(0, 0, Tn),
    if (link == "logit") 0L else 1L, scores, return_post, .mofia_threads(),
    YC, RV, as.integer(cont),
    if (!scores || is.null(spec$rescor) || all(st$s[, spec$rescor$factor] >= .psi_switch)) -1L else as.integer(spec$rescor$factor - 1L))
  if (res$bad > 0) return(-Inf)
  out <- if (per_person) res$ll else sum(res$ll)
  if (return_post) attr(out, "adapt") <- .adapt_compat(list(m = res$PM, Lc = .chol_cov_batch(res$PC, D)), D)
  if (!scores) return(out)

  rcc <- ei$rcc; PH <- res$PH                             # d l / d log T (see .rescor_chain)
  if (!is.null(rcc)) for (j in rcc$j) { col <- j + P * (rcc$f - 1); PH[, j] <- .rescor_chain(PH[, j], res$PGE[, col], LAM[, col]) }
  pt <- spec$par; S <- matrix(0, N, nrow(pt), dimnames = list(NULL, pt$name))
  for (j in seq_len(P)) {
    for (d in seq_len(D)) if (spec$loadings[j, d]) {
      pge <- res$PGE[, j + P * (d - 1)]
      S[, pt$block == "lambda0" & pt$item == j & pt$factor %in% d] <- pge
      for (c in which(pt$block == "lambda1" & pt$item == j & pt$factor %in% d)) S[, c] <- X[, pt$mod[c]] * pge
    }
    for (c in which(pt$block == "beta" & pt$item == j)) S[, c] <- X[, pt$mod[c]] * res$PG[, j]
    if (cont[j]) {
      S[, pt$block == "nu0" & pt$item == j] <- res$PG[, j]
      S[, pt$block == "omega0" & pt$item == j] <- PH[, j]
      for (c in which(pt$block == "omega" & pt$item == j)) S[, c] <- X[, pt$mod[c]] * PH[, j]
      next
    }
    obs <- !is.na(spec$Y[, j]); yy <- ifelse(obs, spec$Y[, j], 0L)
    tcols <- which(pt$block == "tau" & pt$item == j)
    for (kk in seq_along(tcols))
      S[, tcols[kk]] <- ifelse(obs & yy == kk, res$DLO[, j], 0) + ifelse(obs & yy + 1 == kk, res$DHI[, j], 0)
  }
  for (c in which(pt$block == "gamma")) S[, c] <- X[, pt$mod[c]] * res$DMU[, pt$factor[c]]
  MZ <- function(d, e) res$MZ[, (d - 1) * D + e]           # E[A_d z_e]
  # d l / d s_d holding the correlation matrix fixed
  ds <- sapply(seq_len(D), function(d) Reduce(`+`, lapply(seq_len(d), function(e) Lr(d, e) * MZ(d, e)))); ds <- matrix(ds, N, D)
  W <- matrix(0, N, D + max(0, D * (D - 1) / 2))
  if (D >= 2) {
    pairs <- st$pairs; np <- nrow(pairs); s_ <- st$s; rho <- st$rho
    rcp <- if (is.null(spec$rescor)) rep(FALSE, np) else (pairs[, 1] == spec$rescor$factor | pairs[, 2] == spec$rescor$factor)
    drho <- matrix(0, N, np)                               # d l / d rho_p holding s fixed
    for (p in seq_len(np)) {
      if (rcp[p]) next                                     # fixed zero correlation with the residual factor
      dL <- .chol_dir_batch(st$Lr, pairs[p, ], D, N)
      drho[, p] <- Reduce(`+`, lapply(2:D, function(d) s_[, d] * Reduce(`+`, lapply(seq_len(d), function(e) dL[[d]][[e]] * MZ(d, e)))))
    }
    # d l / d s_d holding the covariances fixed (rho_ab = cov_ab / (s_a s_b))
    ds_cov <- ds
    for (p in which(!rcp)) for (d in pairs[p, ]) ds_cov[, d] <- ds_cov[, d] - drho[, p] * rho[, p] / s_[, d]
    dc <- drho / (s_[, pairs[, 1], drop = FALSE] * s_[, pairs[, 2], drop = FALSE]); dc[, rcp] <- 0
    pp <- pt$pair
    if (spec$cov_param == "fisherz") {
      du <- drho * (1 - rho^2)
      for (c in which(pt$block == "r0")) S[, c] <- du[, pp[c]]
      for (c in which(pt$block == "r1")) S[, c] <- X[, pt$mod[c]] * du[, pp[c]]
    } else {
      ds <- ds_cov
      for (c in which(pt$block == "r0")) S[, c] <- dc[, pp[c]]
      for (c in which(pt$block == "r1")) S[, c] <- X[, pt$mod[c]] * dc[, pp[c]]
    }
    W[, seq_len(D)] <- ds_cov * s_ / 2; W[, D + seq_len(np)] <- dc
    colnames(W) <- c(paste0("logvf", seq_len(D)), if (np == 1) "cov" else paste0("cov", seq_len(np)))
  } else { W[, 1] <- ds[, 1] * st$s[, 1] / 2; colnames(W) <- "logvf1" }
  for (c in which(pt$block == "delta")) { d <- pt$factor[c]; S[, c] <- X[, pt$mod[c]] * ds[, d] * st$s[, d] / 2 }
  for (c in which(pt$block == "delta0")) { d <- pt$factor[c]; S[, c] <- ds[, d] * st$s[, d] / 2 }
  for (c in which(pt$block == "psi")) {
    S[, c] <- .psi_score(ds[, pt$factor[c]], st$s[, pt$factor[c]], res$QZ)
    if (!is.null(rcc)) S[, c] <- S[, c] - rowSums(PH[, rcc$j, drop = FALSE]) / (rcc$v + rcc$psi)
  }
  if (length(gaps)) {
    chain <- .gap_chain(S, W, gaps, X)
    S <- chain$S; W <- chain$W
  }
  attr(out, "scores") <- S
  attr(out, "phi_scores") <- W
  attr(out, "resvar_scores") <- PH
  out
}

# Score for psi (variance of the residual factor on its natural scale). For psi > 0 the chain rule
# through s = sqrt(psi), d l / d psi = (d l / d s) / (2 s), is the exact derivative of the quadrature likelihood.
# At psi = 0 it is 0/0; there the exact limit is E[z_rc^2 (A_rc^2 + H_rc)] / 2 (QZ from the engine). The limit
# relies on the quadrature rule being symmetric in the residual coordinate (the likelihood is then even in s). It is
# used only at psi = 0, where the adapted rule is symmetric exactly (.adapt_rc_prior); with psi free, an optimization
# run cannot take psi below a quarter of the value its rule was adapted at (> 2.5e-11), and psi = 0 is reached only
# by fixing it there (see .mofia_optimize). The switch is at s = 1e-6 (psi = 1e-12).
.psi_switch <- 1e-6
.psi_score <- function(ds, s, QZ) {
  out <- ds / (2 * s)
  small <- s < .psi_switch
  if (any(small)) {
    if (length(QZ) != length(s)) stop("psi score at psi = 0 needs the engine's second-order term (QZ).")
    out[small] <- QZ[small] / 2
  }
  out
}

# forward-mode derivative of the batch Cholesky factor of a correlation matrix in
# the direction of correlation (a, b): dR has ones at (a, b) and (b, a)
.chol_dir_batch <- function(L, ab, D, N) {
  dL <- lapply(seq_len(D), function(i) lapply(seq_len(i), function(j) numeric(N)))
  dR <- function(i, j) if ((i == ab[1] && j == ab[2]) || (i == ab[2] && j == ab[1])) 1 else 0
  for (j in seq_len(D)) {
    acc <- if (j > 1) Reduce(`+`, lapply(seq_len(j - 1), function(k) L[[j]][[k]] * dL[[j]][[k]])) else 0
    dL[[j]][[j]] <- (dR(j, j) - 2 * acc) / (2 * L[[j]][[j]])
    if (j < D) for (i in (j + 1):D) {
      acc2 <- if (j > 1) Reduce(`+`, lapply(seq_len(j - 1), function(k) dL[[i]][[k]] * L[[j]][[k]] + L[[i]][[k]] * dL[[j]][[k]])) else 0
      dL[[i]][[j]] <- (dR(i, j) - acc2 - L[[i]][[j]] * dL[[j]][[j]]) / L[[j]][[j]]
    }
  }
  dL
}
# batch Cholesky of covariance matrices given as row-wise lower triangles (N x T)
.chol_cov_batch <- function(PC, D) {
  N <- nrow(PC); Lc <- matrix(0, N, ncol(PC))
  for (j in seq_len(D)) {
    v <- PC[, .lt_index(j, j)] - (if (j > 1) rowSums(Lc[, .lt_index(j, seq_len(j - 1)), drop = FALSE]^2) else 0)
    Lc[, .lt_index(j, j)] <- sqrt(pmax(v, 1e-10))
    if (j < D) for (i in (j + 1):D) {
      v2 <- PC[, .lt_index(i, j)] - (if (j > 1) rowSums(Lc[, .lt_index(i, seq_len(j - 1)), drop = FALSE] * Lc[, .lt_index(j, seq_len(j - 1)), drop = FALSE]) else 0)
      Lc[, .lt_index(i, j)] <- v2 / Lc[, .lt_index(j, j)]
    }
  }
  Lc
}

# ---- curvature of the nonlinear parameter transformations -----------------------
# The person-level variances exp(.), Fisher-z correlations tanh(.) * sd * sd and
# continuous residual variances exp(.) are nonlinear in the parameters. The exact
# observed information is A = -H; the "reduced" information drops
#   C = sum_i sum_phi (d l_i / d phi_i) * d2 phi_i / d theta d theta'
# (zero for transformations linear in the parameters: loadings, linear covariance),
# i.e. it uses the chain rule through the person-level parameters only. Both are
# consistent: C has expectation zero at the true parameters.
.constraint_curvature <- function(theta, spec, W) {
  pt <- spec$par; X <- spec$X; N <- spec$N; np <- nrow(pt)
  C <- matrix(0, np, np, dimnames = list(pt$name, pt$name))
  if (!is.null(weights <- attr(W, "gap_weights")))
    C <- .gap_curvature(C, theta, spec, weights)
  xcol <- function(c) if (pt$block[c] == "delta0") rep(1, N) else X[, pt$mod[c]]
  for (d in seq_len(spec$D)) {            # vf_d = exp(delta0_d + x' delta_d)
    idx <- which(pt$block %in% c("delta", "delta0") & pt$factor == d)
    for (a in idx) for (b in idx) C[a, b] <- C[a, b] + sum(W[, d] * xcol(a) * xcol(b))
  }
  if (!is.null(R <- attr(W, "resvar")) && any(spec$cont)) {   # theta_j = exp(omega0_j + x' omega_j)
    xo <- function(c) if (pt$block[c] == "omega0") rep(1, N) else X[, pt$mod[c]]
    for (j in which(spec$cont)) {
      idx <- which(pt$block %in% c("omega0", "omega") & pt$item == j)
      for (a in idx) for (b in idx) C[a, b] <- C[a, b] + sum(R[, j] * xo(a) * xo(b))
    }
  }
  if (spec$D >= 2 && spec$cov_param == "fisherz") {   # cov_ab = tanh(u_ab) * exp((h_a + h_b) / 2)
    pr <- .unpack(theta, spec); pairs <- if (is.null(spec$pairs)) matrix(c(1L, 2L), 1) else spec$pairs
    pp <- if (is.null(pt$pair)) rep(1L, nrow(pt)) else pt$pair
    for (p in seq_len(nrow(pairs))) {
      a <- pairs[p, 1]; b <- pairs[p, 2]
      if (!is.null(spec$rescor) && spec$rescor$factor %in% c(a, b)) next   # fixed zero correlation: no curvature
      u <- pr$r0[p] + drop(X %*% pr$r1[p, ]); t <- tanh(u)
      eh <- exp((drop(X %*% (pr$Dl[a, ] + pr$Dl[b, ])) + pr$Dl0[a] + pr$Dl0[b]) / 2)
      cuu <- -2 * t * (1 - t^2) * eh; cuh <- (1 - t^2) * eh; chh <- t * eh
      Ga <- matrix(0, N, np); Gb <- matrix(0, N, np)
      Ga[, pt$block == "r0" & pp %in% p] <- 1
      for (c in which(pt$block == "r1" & pp %in% p)) Ga[, c] <- X[, pt$mod[c]]
      for (c in which(pt$block == "delta" & pt$factor %in% c(a, b))) Gb[, c] <- X[, pt$mod[c]] / 2
      Gb[, pt$block == "delta0" & pt$factor %in% c(a, b)] <- 1 / 2
      wc <- W[, spec$D + p]
      C <- C + crossprod(Ga * (wc * cuu), Ga) + crossprod(Ga * (wc * cuh), Gb) +
               crossprod(Gb * (wc * cuh), Ga) + crossprod(Gb * (wc * chh), Gb)
    }
  }
  C
}

# adaptive-quadrature state: m (N x D posterior means of z) and Lc (N x D(D+1)/2,
# row-wise lower triangle of the posterior Cholesky factor); for D <= 2 also the
# fields L11, L21, L22 used by the R reference engine.
.adapt_compat <- function(a, D) {
  if (is.null(a$Lc)) { a$Lc <- if (D == 1) cbind(a$L11) else cbind(a$L11, a$L21, a$L22) }
  if (D <= 2 && is.null(a$L11)) { a$L11 <- a$Lc[, 1]; if (D == 2) { a$L21 <- a$Lc[, 2]; a$L22 <- a$Lc[, 3] } }
  a
}

# At psi = 0 the pair items do not depend on the residual coordinate, so its posterior is its N(0, 1) prior,
# independent of the substantive factors. The adaptation reproduces this up to rounding; it is set exactly, so that
# the rule is symmetric in this coordinate and the score at the bound (QZ / 2, see .psi_score) is exact.
.adapt_rc_prior <- function(adapt, spec) {
  if (is.null(adapt) || is.null(spec$rescor)) return(adapt)
  D <- spec$D; rc <- spec$rescor$factor
  a <- .adapt_compat(adapt, D); m <- a$m; Lc <- a$Lc
  idx <- vapply(seq_len(rc), function(e) .lt_index(rc, e), 1)
  m[, rc] <- 0; Lc[, idx[-rc]] <- 0; Lc[, idx[rc]] <- 1
  out <- .adapt_compat(list(m = m, Lc = Lc), D)
  for (a in c("converged", "change", "nonfinite")) attr(out, a) <- attr(adapt, a)
  out
}

# Values of psi below this are treated as the bound 0 by the optimizer (.mofia_optimize): 100 * .psi_switch^2.
.psi_tiny <- 1e-10

# ---- adaptive quadrature -------------------------------------------------------
# Nodes are centred and scaled per person at the posterior of the factors. With only
# continuous items the posterior is normal and known in closed form, so the adaptive
# rule is exact. Otherwise the posterior moments are refined iteratively, starting from
# the closed-form posterior given the continuous items (where a person has any) or
# from a dense non-adaptive pilot rule. Attribute "converged" reports whether the
# iterations settled.
.mofia_adapt <- function(theta, spec, link = "logit", nodes = .mofia_nodes(.default_nq(spec$D), spec$D),
                        adapt = NULL, maxit = 100, tol = 1e-8) {
  cont <- if (is.null(spec$cont)) rep(FALSE, spec$P) else spec$cont
  if (all(cont)) {
    cp <- .cont_posterior(theta, spec, link)
    if (!is.null(cp) && all(is.finite(cp$m)) && all(is.finite(cp$Lc))) {
      out <- .adapt_compat(list(m = cp$m, Lc = cp$Lc), spec$D); attr(out, "converged") <- TRUE
      return(out)
    }
  }
  if (is.null(adapt)) {   # pilot pass with a dense non-adaptive rule
    pilot <- .mofia_nodes(c(101, 41, 13, 7, 5, 4)[min(spec$D, 6)], spec$D)
    adapt <- attr(.mofia_ll(theta, spec, link, pilot, return_post = TRUE), "adapt")
    if (any(cont)) {      # better start where continuous items are observed
      cp <- .cont_posterior(theta, spec, link)
      if (!is.null(adapt) && !is.null(cp) && all(is.finite(cp$Lc))) {
        use <- cp$nobs > 0
        adapt <- .adapt_compat(adapt, spec$D)
        adapt$m[use, ] <- cp$m[use, ]; adapt$Lc[use, ] <- cp$Lc[use, ]
        adapt <- .adapt_compat(list(m = adapt$m, Lc = adapt$Lc), spec$D)
      }
    }
  }
  ll_old <- -Inf; converged <- FALSE; change <- NA_real_; nonfinite <- FALSE
  for (it in seq_len(maxit)) {
    ll <- .mofia_ll(theta, spec, link, nodes, adapt = adapt, return_post = TRUE)
    if (!is.finite(ll)) { nonfinite <- TRUE; break }
    adapt <- attr(ll, "adapt")
    change <- abs(ll - ll_old)         # the last measured change, kept before ll_old is overwritten (audit A4)
    if (change < tol) { converged <- TRUE; break }
    ll_old <- as.numeric(ll)
  }
  # iterations exhausted: settled if the last measured change is below 1e-6 (before, the fallback compared ll with
  # itself and always passed); a non-finite evaluation never settles
  if (!converged && !nonfinite && is.finite(change) && change < 1e-6) converged <- TRUE
  if (!is.null(adapt)) { attr(adapt, "converged") <- converged; attr(adapt, "change") <- change
                         attr(adapt, "nonfinite") <- nonfinite }
  if (!is.null(spec$rescor) && theta[spec$par$block == "psi"] <= 0) adapt <- .adapt_rc_prior(adapt, spec)
  adapt
}

# Why an adaptation did not settle, for warnings (NULL if it did)
.adapt_unsettled_text <- function(adapt) {
  if (!isFALSE(attr(adapt, "converged"))) return(NULL)
  if (isTRUE(attr(adapt, "nonfinite"))) "a log-likelihood evaluation was not finite"
  else if (is.finite(attr(adapt, "change") %||% NA)) sprintf("its last change was %.3g", attr(adapt, "change"))
  else "it did not settle"
}

# finer quadrature rule for the accuracy check
.nq_next <- function(nq, D) if (D == 1) 2L * nq - 1L else as.integer(nq + max(2, 2 * round(nq / 4)))
.nq_cap <- function(D) c(241, 91, 25, 13, 9, 7)[min(D, 6)]
# the rule a fit on nq nodes is checked against (and refitted with, if the check fails): the next rule of the schedule,
# or the cap when the next rule or the one after it would exceed the cap (so that the cap itself is fitted, e.g.
# 53 -> 91 with two dimensions); beyond the cap, the next rule (a check only)
.nq_finer <- function(nq, D) {
  nf <- .nq_next(nq, D); cap <- .nq_cap(D)
  out <- if (nq < cap && (nf > cap || .nq_next(nf, D) > cap)) as.integer(cap) else nf
  max(out, as.integer(nq) + 1L)        # always a finer rule: a rule is never checked against itself (audit A3)
}

# A quadrature rule needs at least 3 nodes per dimension (statistical audit, A3). With 1 node the next rule (2 nq - 1)
# is the rule itself, so the quadrature check passed by construction (an ordinal fit 5300 log-likelihood units off);
# 2 nodes integrate the fourth moment of the normal as 1 instead of 3, which the information at fixed adapted nodes
# needs (a continuous-model robust standard error was 53% too small). 3 nodes integrate polynomials up to degree 5
# exactly. Used wherever a public argument sets the rule of a fit, its information or a log-likelihood.
.check_nq <- function(nq) {
  if (is.null(nq)) return(invisible(NULL))
  if (!is.numeric(nq) || length(nq) != 1 || !is.finite(nq) || nq != round(nq) || nq < 3)
    stop("'nq' must be a single whole number of at least 3 (quadrature nodes per factor dimension): with fewer ",
         "nodes the quadrature check has no finer rule, and the standard errors are inaccurate.", call. = FALSE)
  invisible(nq)
}


#' Log-likelihood at given parameter values
#'
#' Evaluates the marginal log-likelihood of a model at user-supplied parameter
#' values, e.g. to compare with estimates obtained elsewhere.
#'
#' @param object A `mofia_model` or a fitted `mofia` object.
#' @param theta Named parameter vector (names as in `object$par$name`). For a
#'   fitted object, defaults to its estimates.
#' @param link `"logit"` or `"probit"` (taken from a fitted object by default).
#' @param nq Quadrature nodes per factor dimension (default: the fit's, or the
#'   default of [mofia()]); a whole number of at least 3. Recompute with a
#'   larger `nq` to check accuracy.
#' @return The log-likelihood (a number). A warning is given if the adaptive
#'   quadrature does not settle.
#' @examples
#' data(parabelief)
#' m <- mofia_model(parabelief, items = c("SpiritsGhosts", "GnomesElves", "Aliens"),
#'                  moderators = "Male")
#' th <- setNames(c(rep(c(1, 2, 3, 4), 3), 1.5, 1.5, 1.5, 0, 0), m$par$name)
#' mofia_loglik(m, th)
#' @export
mofia_loglik <- function(object, theta = NULL, link = NULL, nq = NULL) {
  model <- if (inherits(object, "mofia")) object$model else object
  if (is.null(theta)) { if (!inherits(object, "mofia")) stop("Give 'theta'."); theta <- object$coefficients }
  if (is.null(link)) link <- if (inherits(object, "mofia")) object$link else "logit"
  link <- match.arg(link, c("logit", "probit"))      # as in mofia() and mofia_simulate() (code review F10)
  .check_nq(nq)
  if (is.null(nq)) nq <- if (inherits(object, "mofia")) object$nq else .default_nq(model$D, continuous = all(model$cont))
  if (is.null(names(theta))) stop("'theta' must be named.")
  miss <- setdiff(model$par$name, names(theta)); if (length(miss)) stop("Missing parameter(s): ", paste(miss, collapse = ", "))
  theta <- theta[model$par$name]
  nodes <- .mofia_nodes(nq, model$D)
  ad <- .mofia_adapt(theta, model, link, nodes)
  if (!isTRUE(attr(ad, "converged")))
    warning(sprintf("The adaptive quadrature did not settle (%s); the log-likelihood may be inaccurate.",
                    .adapt_unsettled_text(ad) %||% "it did not settle"), call. = FALSE)
  as.numeric(.mofia_ll(theta, model, link, nodes, adapt = ad))
}
