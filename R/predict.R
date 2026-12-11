# Factor scores and model-implied predictions ---------------------------------------

#' Factor scores
#'
#' Factor scores for the fitted cases: expected a posteriori (EAP) scores, the
#' default, or Warm's weighted likelihood estimates (WLE).
#'
#' **EAP** scores are the posterior mean of each person's factor values given
#' their responses and moderator values, with the posterior standard deviation
#' as their standard error. The prior is the moderated factor distribution, so
#' EAP scores include the moderated factor means and variances: each score is
#' pulled towards the mean predicted for the person's moderator values, the more
#' so the less informative the responses. For a person who gives the lowest (or
#' highest) answer to every categorical item, the score is determined by the
#' moderators. The posterior is taken at the estimated parameters, so the SD
#' does not include the uncertainty of the parameter estimates.
#'
#' **WLE** scores (Warm, 1989) use no prior. They solve Warm's weighted
#' likelihood equation for the person's responses at the person's moderated item
#' parameters, so the moderators enter only through these (DIF-corrected)
#' parameters, and persons with the same responses and item parameters get the
#' same score. Unlike the maximum-likelihood estimate, the WLE is finite when
#' every categorical item is answered in its lowest (or highest) category, and
#' it removes the first-order bias of the maximum-likelihood estimate. With only
#' continuous items it is the maximum-likelihood (Bartlett) score, computed in
#' closed form. Its standard error is \eqn{1/\sqrt{I}}, with \eqn{I} the test
#' information at the estimate, a large-sample approximation that is poor with
#' few items or extreme response patterns. WLE scores need each item to load on
#' one factor (the likelihood given the factors then separates by factor) and
#' are not available for models with a residual correlation. If the WLE
#' equation has several roots (rare), the one with the largest weighted
#' likelihood \eqn{L\sqrt{I}} is returned, and their rows are listed in
#' attribute `"multiple_roots"`.
#'
#' Both kinds of score are on the scale of the model's factors (mean 0 and
#' variance 1 for a person with all moderators at 0, under variance
#' identification).
#'
#' @section Using the scores in later analyses:
#' Factor scores are estimates, and analyses that treat them as data are
#' approximate. For linear factor models, Skrondal and Laake (2001) recommend
#' regression (EAP-type) scores when the scores are predictors and Bartlett
#' scores when they are outcomes; with categorical items these results hold only
#' approximately. EAP scores used as outcomes are shrunk towards their prior
#' mean: regressed on the moderators, they reproduce the model's moderated
#' factor means rather than add evidence, and the effects of other variables are
#' attenuated. WLE scores avoid this shrinkage, but with few categorical items or
#' many responses in the lowest or highest category they are not unbiased either.
#' The most reliable way to relate a factor to a covariate is to include the
#' covariate in the model as a moderator of the factor mean.
#'
#' @references
#' Skrondal, A., & Laake, P. (2001). Regression among factor scores.
#' *Psychometrika, 66*(4), 563--575. \doi{10.1007/BF02296196}
#'
#' Warm, T. A. (1989). Weighted likelihood estimation of ability in item
#' response theory. *Psychometrika, 54*(3), 427--450. \doi{10.1007/BF02294627}
#'
#' @param object A fitted `mofia` object.
#' @param method `"EAP"` (default) or `"WLE"`.
#' @return A data frame with one row per fitted case (in the order of the
#'   fitted data) and, per factor, its score and its standard error
#'   (`<factor>_sd`: the posterior SD for EAP, \eqn{1/\sqrt{I}} for WLE).
#'   Cases removed by [mofia_model()] (missing moderator values, no observed
#'   response) have no row. The row names are those of the
#'   fitted rows of the original data, and attribute `"row_index"` gives their
#'   positions in it (`model$cases`), so scores can be matched to the data by
#'   index rather than by position. Start from a full-length column of `NA`
#'   (also when reusing an existing column), so that excluded cases stay
#'   missing:
#'   ```
#'   data$score <- rep(NA_real_, nrow(data))
#'   data$score[attr(s, "row_index")] <- s$eta
#'   ```
#'   For models created with MoFIA 0.1.0, which did not record the original
#'   positions, `"row_index"` is `NULL` (unknown) and the row names are those
#'   kept in the model, if any. For several factors, the posterior covariance
#'   matrices of EAP scores are attached as attribute `"cov"` (persons x
#'   factors x factors, the first dimension named like the rows).
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession",
#'         "Sorcery", "HauntedPlaces")
#' fit <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male")))
#' head(mofia_scores(fit))
#' head(mofia_scores(fit, method = "WLE"))
#' @export
mofia_scores <- function(object, method = c("EAP", "WLE")) {
  if (!inherits(object, "mofia")) stop("'object' must be a fitted mofia object.")
  method <- match.arg(method)
  if (method == "WLE") return(.wle_scores(object))
  model <- object$model; theta <- object$coefficients; D <- model$D; N <- model$N
  nodes <- .mofia_nodes(object$nq, D)
  ll <- .mofia_ll(theta, model, object$link, nodes, per_person = TRUE, adapt = object$adapt, return_post = TRUE)
  if (is.null(attr(ll, "adapt")))
    stop("The log-likelihood is not finite at these estimates; factor scores are not available.", call. = FALSE)
  post <- .adapt_compat(attr(ll, "adapt"), D)               # z | y: mean m, Cholesky Lc
  pr <- .unpack(theta, model); st <- .structural(pr, model)
  Cf <- function(d, e) if (e > d) 0 else st$s[, d] * (if (D == 1) 1 else st$Lr[[d]][[e]])   # eta = mu + C z
  Lz <- function(d, e) if (e > d) 0 else post$Lc[, .lt_index(d, e)]
  mean <- matrix(0, N, D); M <- array(0, c(N, D, D))
  for (d in seq_len(D)) {
    mean[, d] <- st$mu[, d] + Reduce(`+`, lapply(seq_len(d), function(k) Cf(d, k) * post$m[, k]))
    for (e in seq_len(d)) M[, d, e] <- Reduce(`+`, lapply(e:d, function(k) Cf(d, k) * Lz(k, e)))
  }
  ids <- .case_ids(model)
  cov <- array(0, c(N, D, D), dimnames = list(ids$names, model$factors, model$factors))
  for (d in seq_len(D)) for (f in seq_len(D)) cov[, d, f] <- rowSums(M[, d, , drop = FALSE] * M[, f, , drop = FALSE])
  # the posterior is computed over all factors; the residual factor of a residual correlation is not reported
  keep <- if (is.null(model$rescor)) seq_len(D) else setdiff(seq_len(D), model$rescor$factor); Dk <- length(keep)
  cov <- cov[, keep, keep, drop = FALSE]
  sds <- vapply(seq_len(Dk), function(d) sqrt(pmax(cov[, d, d], 0)), numeric(N))
  out <- data.frame(mean[, keep, drop = FALSE], matrix(sds, N, Dk))
  names(out) <- c(model$factors[keep], paste0(model$factors[keep], "_sd"))
  rownames(out) <- ids$names
  attr(out, "row_index") <- ids$index
  if (Dk > 1) attr(out, "cov") <- cov
  out
}

# Warm's weighted likelihood estimates (WLE; see mofia_scores()). Per person and factor, the root of
# h(eta) = l'(eta) + J(eta) / (2 I(eta)), with l the log-likelihood of the person's observed items on the factor at
# their moderated item parameters, I the test information and J = sum_jk P'_jk P''_jk / P_jk over all categories k of
# those items (Warm, 1989). Each item loads on one factor (checked), so the likelihood given the factors separates
# by factor. A categorical item with linear predictor a = nu + lambda eta has category probabilities
# P_k = F(u_k) - F(v_k), u_k = tau_(k+1) - a, v_k = tau_k - a, hence P'_k / P_k = lambda (f(v_k) - f(u_k)) / P_k
# and P''_k / P_k = lambda^2 (f'(u_k) - f'(v_k)) / P_k with f' = f kap. A continuous item adds
# l' = lambda (y - a) / sigma^2, I = lambda^2 / sigma^2 and nothing to J, so with only continuous items the WLE is the
# maximum-likelihood (Bartlett) score, in closed form. Otherwise the roots are bracketed on a grid of eta (sign changes
# from + to -) and refined by bisection; of several roots, the one with the largest log L + log(I) / 2 is taken. A
# person without an observed item on a factor has no score on it (NA).
.wle_scores <- function(object) {
  model <- object$model; N <- model$N; P <- model$P; D <- model$D
  if (!is.null(model$rescor))
    stop("WLE scores are not available for models with a residual correlation; use method = \"EAP\".", call. = FALSE)
  L <- model$loadings; multi <- model$items[rowSums(L) > 1]
  if (length(multi))
    stop(sprintf("WLE scores need each item to load on one factor (%s %s on several); use method = \"EAP\".",
                 paste(multi, collapse = ", "), if (length(multi) == 1) "loads" else "load"), call. = FALSE)
  ei <- .engine_inputs(object$coefficients, model)
  if (is.null(ei))
    stop("The parameters are not valid at these estimates; factor scores are not available.", call. = FALSE)
  link <- object$link; Y <- model$Y; tau <- ei$pr$tau
  kap <- if (link == "logit") function(x) -tanh(x / 2) else function(x) -x          # f'(x) = f(x) kap(x)
  est <- se <- matrix(NA_real_, N, D); several <- integer(0); none <- matrix(FALSE, N, D)
  for (d in seq_len(D)) {
    its <- which(L[, d])
    lam <- ei$LAM[, its + P * (d - 1), drop = FALSE]; nu <- ei$NU[, its, drop = FALSE]
    obs <- !is.na(Y[, its, drop = FALSE]); none[, d] <- rowSums(obs) == 0
    # score l', information I, J and log-likelihood of the observed items of persons 'rows' at eta (one per row)
    parts <- function(eta, rows = seq_len(N)) {
      n <- length(rows); s <- I <- J <- ll <- numeric(n)
      for (k in seq_along(its)) {
        j <- its[k]; o <- obs[rows, k]; l <- lam[rows, k]; a <- nu[rows, k] + l * eta; y <- Y[rows, j]
        if (ei$cont[j]) {
          rv <- ei$RV[rows, j]; r <- ifelse(o, y - a, 0)
          s <- s + ifelse(o, l * r / rv, 0); I <- I + ifelse(o, l^2 / rv, 0)
          ll <- ll + ifelse(o, -0.5 * log(2 * pi * rv) - r^2 / (2 * rv), 0)
          next
        }
        te <- c(-Inf, tau[[j]], Inf)
        for (c in seq_len(length(te) - 1)) {
          u <- te[c + 1] - a; v <- te[c] - a
          cp <- .cat_logp(u, v, link); p <- exp(cp$logp); g <- cp$rlo - cp$rhi
          # P'' / (lambda^2 P)
          h2 <- ifelse(is.finite(u), cp$rhi * kap(u), 0) - ifelse(is.finite(v), cp$rlo * kap(v), 0)
          I <- I + ifelse(o, l^2 * p * g^2, 0); J <- J + ifelse(o, l^3 * p * g * h2, 0)
          at <- o & y == c - 1
          s <- s + ifelse(at, l * g, 0); ll <- ll + ifelse(at, cp$logp, 0)
        }
      }
      list(s = s, I = I, J = J, ll = ll)
    }
    if (all(ei$cont[its])) {                              # Bartlett: l' is linear in eta, and J = 0
      q <- parts(0); ok <- q$I > 0
      est[ok, d] <- q$s[ok] / q$I[ok]; se[ok, d] <- 1 / sqrt(q$I[ok])
      next
    }
    h <- function(eta, rows = seq_len(N)) {
      q <- parts(eta, rows); out <- q$s + q$J / (2 * q$I); out[!(q$I > 0) | !is.finite(out)] <- NA_real_; out
    }
    grid <- seq(-50, 50, by = 1)
    H <- vapply(grid, function(e) h(rep(e, N)), numeric(N)); H <- matrix(H, N)
    cross <- H[, -ncol(H), drop = FALSE] > 0 & H[, -1, drop = FALSE] <= 0; cross[is.na(cross)] <- FALSE
    at <- which(cross, arr.ind = TRUE)                    # (person, grid interval) of each root
    lo <- grid[at[, 2]]; hi <- grid[at[, 2] + 1]; rows <- at[, 1]
    for (it in seq_len(50)) {                             # bisection of all brackets at once
      mid <- (lo + hi) / 2; hm <- h(mid, rows); up <- !is.na(hm) & hm > 0
      lo[up] <- mid[up]; hi[!up] <- mid[!up]
    }
    root <- (lo + hi) / 2; q <- parts(root, rows); wl <- q$ll + log(q$I) / 2
    best <- !duplicated(rows[order(rows, -wl)])           # per person, the root with the largest weighted likelihood
    pick <- order(rows, -wl)[best]
    est[rows[pick], d] <- root[pick]; se[rows[pick], d] <- 1 / sqrt(q$I[pick])
    several <- union(several, unique(rows[duplicated(rows)]))
  }
  miss <- is.na(est) & !none
  if (any(miss))
    warning(sprintf("No WLE was found for %d of %d persons (NA).", sum(rowSums(miss) > 0), N), call. = FALSE)
  ids <- .case_ids(model)
  out <- data.frame(est, se); names(out) <- c(model$factors, paste0(model$factors, "_sd"))
  rownames(out) <- ids$names
  attr(out, "row_index") <- ids$index
  if (length(several)) attr(out, "multiple_roots") <- sort(several)
  out
}

# identities of the fitted cases: positions in and row names of the original data
# (see below for models from MoFIA 0.1.0, which have no $cases)
.case_ids <- function(model) {
  cs <- model$cases
  if (!is.null(cs)) return(list(index = cs$index, names = cs$names))
  # models from MoFIA 0.1.0 (no $cases): the original positions of the fitted cases are
  # not known after exclusions, so none are claimed; row names kept in $Y are used
  list(index = NULL, names = rownames(model$Y))
}

# Marginal (over the factors) moments of each item's linear predictor given the
# moderators: a_ij = nu_ij + lambda_ij' eta_i with eta_i ~ N(mu_i, Sigma_i), so
# a_ij ~ N(m_ij, s_ij^2), m = nu + lambda' mu, s^2 = lambda' Sigma lambda = |C' lambda|^2.
.marginal_lp <- function(theta, model, X) {
  sp <- model; sp$X <- X; sp$N <- nrow(X)
  ei <- .engine_inputs(theta, sp)
  if (is.null(ei)) stop("The parameters imply an invalid factor correlation for some moderator values.")
  N <- nrow(X); P <- model$P; D <- model$D
  Cf <- function(d, e) if (e > d) 0 else ei$CL[, .lt_index(d, e)]
  m <- s <- matrix(0, N, P)
  for (j in seq_len(P)) {
    lam <- matrix(sapply(seq_len(D), function(d) ei$LAM[, j + P * (d - 1)]), N, D)
    m[, j] <- ei$NU[, j] + rowSums(lam * ei$st$mu)
    v2 <- 0
    for (e in seq_len(D)) v2 <- v2 + Reduce(`+`, lapply(e:D, function(d) lam[, d] * Cf(d, e)))^2
    s[, j] <- sqrt(v2)
  }
  list(m = m, s = s, pr = ei$pr)
}

# E[plogis(mu + s Z)], Z ~ N(0, 1): Gauss-Hermite over Z when s <= 4, otherwise over
# the logistic variable L (E[pnorm((mu - L) / s)]) with Gauss-Legendre on its CDF scale;
# absolute error about 1e-6 or less
.logit_normal <- function(mu, s) {
  out <- numeric(length(mu)); small <- s <= 4
  if (any(small)) {
    gh <- statmod::gauss.quad.prob(101, dist = "normal")
    out[small] <- drop(stats::plogis(outer(mu[small], rep(1, 101)) + outer(s[small], gh$nodes)) %*% gh$weights)
  }
  if (any(!small)) {
    gl <- statmod::gauss.quad(200, kind = "legendre"); u <- (gl$nodes + 1) / 2
    out[!small] <- drop(stats::pnorm(outer(mu[!small], stats::qlogis(u), "-") / s[!small]) %*% (gl$weights / 2))
  }
  out
}

# marginal category probabilities of a categorical item: P(y >= k) = E F(a - tau_k)
.marginal_probs <- function(m, s, tau, link) {
  cum <- lapply(tau, function(t)
    if (link == "probit") stats::pnorm((m - t) / sqrt(1 + s^2)) else .logit_normal(m - t, s))
  cum <- c(list(rep(1, length(m))), cum, list(rep(0, length(m))))
  lapply(seq_len(length(tau) + 1), function(k) pmax(cum[[k]] - cum[[k + 1]], 0))
}

# category probabilities of item j given a matrix of linear predictors (persons x nodes):
# P(y = k) = F(A - tau_{k-1}) - F(A - tau_k), evaluated in the tail where the
# difference does not cancel (1 - F(c) - (1 - F(b)) = F(-c) - F(-b) in the upper half)
.cat_probs <- function(A, tau, link) {
  Fc <- .link_funs(link)$F
  te <- c(-Inf, tau, Inf)
  lapply(seq_len(length(tau) + 1), function(k) {
    b <- A - te[k]; c <- A - te[k + 1]
    up <- (b + c) > 0
    out <- Fc(b) - Fc(c)
    out[up] <- Fc(-c[up]) - Fc(-b[up])
    out
  })
}

# linear predictor of item j at the given factor values (list of matrices)
.item_lp <- function(pr, j, X, eta, loadings) {
  A <- drop(X %*% pr$B[j, ])
  out <- matrix(A, nrow(eta[[1]]), ncol(eta[[1]]))
  for (d in seq_along(eta)) if (loadings[j, d]) out <- out + (pr$L0[j, d] + drop(X %*% pr$L1[j, d, ])) * eta[[d]]
  out
}

#' Model-implied predictions
#'
#' Category probabilities and expected item scores implied by a fitted model
#' for given moderator values, averaged over the factors' moderated
#' distribution (not conditional on a person's responses), or EAP factor
#' scores for the fitted data.
#'
#' @param object A fitted `mofia` object.
#' @param newdata Optional data frame with the moderator variables (on their
#'   original scale). Default: the fitted data.
#' @param type `"expected"` (expected item scores, in the items' original
#'   coding), `"prob"` (category probabilities) or `"scores"` (factor scores
#'   for the fitted data; see [mofia_scores()]).
#' @param nq Not used (kept for compatibility). Each item's linear predictor is
#'   normal given the moderators, so probit probabilities are exact and logit
#'   probabilities use an accurate one-dimensional rule.
#' @param method For `type = "scores"`: `"EAP"` (default) or `"WLE"` (see
#'   [mofia_scores()]).
#' @param ... Not used.
#' @return For `"expected"`, a persons x items matrix. For `"prob"`, a list with
#'   one persons x categories matrix per categorical item (continuous items are
#'   omitted). For `"scores"`, a data frame. The rows are the fitted cases
#'   (without `newdata`) or the rows of `newdata`, in order; their row names
#'   are carried over, and attribute `"row_index"` gives the positions in the
#'   original data (fitted cases, see [mofia_scores()]; `NULL` for models
#'   created with MoFIA 0.1.0) or in `newdata`.
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession")
#' fit <- mofia(mofia_model(parabelief, items = ub, moderators = "Male",
#'                          threshold_mod = "DevilPossession"))
#' predict(fit, newdata = data.frame(Male = c(0, 1)))
#' predict(fit, newdata = data.frame(Male = c(0, 1)), type = "prob")$DevilPossession
#' @export
predict.mofia <- function(object, newdata = NULL, type = c("expected", "prob", "scores"), nq = NULL,
                          method = c("EAP", "WLE"), ...) {
  type <- match.arg(type)
  model <- object$model
  if (type == "scores") {
    if (!is.null(newdata)) stop("Factor scores are available for the fitted data only.")
    return(mofia_scores(object, method = method))
  }
  if (is.null(newdata)) {
    X <- model$X; ids <- .case_ids(model)
  } else {
    newdata <- as.data.frame(newdata)
    X <- .design_X(model, newdata); ids <- list(index = seq_len(nrow(newdata)), names = rownames(newdata))
  }
  ml <- .marginal_lp(object$coefficients, model, X); pr <- ml$pr
  probs <- list(); expd <- matrix(NA_real_, nrow(X), model$P, dimnames = list(ids$names, model$items))
  for (j in seq_len(model$P)) {
    if (model$cont[j]) { expd[, j] <- ml$m[, j]; next }
    pk <- vapply(.marginal_probs(ml$m[, j], ml$s[, j], pr$tau[[j]], object$link), identity, numeric(nrow(X)))
    pk <- matrix(pk, nrow(X), dimnames = list(ids$names, model$levels[[j]]))
    attr(pk, "row_index") <- ids$index
    probs[[model$items[j]]] <- pk
    expd[, j] <- drop(pk %*% model$levels[[j]])
  }
  attr(expd, "row_index") <- ids$index
  if (type == "prob") probs else expd
}

#' @rdname predict.mofia
#' @export
fitted.mofia <- function(object, ...) predict.mofia(object, type = "expected")

#' Confidence intervals for model parameters
#'
#' Wald intervals based on the chosen standard errors.
#'
#' @param object A fitted `mofia` object.
#' @param parm Parameter names (or indices); default all.
#' @param level Confidence level.
#' @param se,information Standard-error type and information; see [vcov.mofia()].
#' @param ... Not used.
#' @return A matrix with lower and upper limits (`NA` where the standard error
#'   is not available).
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession")
#' fit <- mofia(mofia_model(parabelief, items = ub, moderators = "Male"))
#' confint(fit)
#' confint(fit, parm = 1:3, level = 0.90, se = "ML")
#' @export
confint.mofia <- function(object, parm, level = 0.95, se = c("MLR", "ML", "MLF"),
                          information = c("default", "reduced", "exact"), ...) {
  se <- match.arg(se)
  if (!isTRUE(object$converged))
    warning("The fit has not converged; these intervals refer to an unfinished solution.", call. = FALSE)
  est <- object$coefficients
  s <- .se_from_vcov(vcov(object, se, information))
  s[object$model$par$block == "psi"] <- NA_real_     # no Wald interval for the residual-factor variance
  if (!missing(parm)) {
    if (is.character(parm)) {
      bad <- setdiff(parm, names(est))
      if (length(bad)) stop("Unknown parameter(s): ", paste(bad, collapse = ", "), call. = FALSE)
    } else if (!is.numeric(parm) || any(!is.finite(parm) | parm < 1 | parm > length(est) | parm != round(parm)))
      stop("'parm' must be parameter names or positions (1 to ", length(est), ").", call. = FALSE)
    est <- est[parm]; s <- s[parm]
  }
  a <- (1 - level) / 2; z <- stats::qnorm(1 - a)
  out <- cbind(est - z * s, est + z * s)
  colnames(out) <- paste(format(100 * c(a, 1 - a), trim = TRUE, scientific = FALSE, digits = 3), "%")
  out
}

#' Tidy and glance methods
#'
#' Parameter table and one-row model summary in the format of the broom
#' package (available when the generics or broom package is loaded).
#'
#' @param x A fitted `mofia` object.
#' @param conf.int Add confidence intervals?
#' @param conf.level Confidence level.
#' @param se,information Standard-error type and information; see [vcov.mofia()].
#' @param ... Not used.
#' @return A data frame. For `tidy()`, `statistic` and `p.value` are the z
#'   statistics and p-values of [summary.mofia()]; they are `NA` for the
#'   baseline log variances (`omega0`, `delta0`).
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession")
#' fit <- mofia(mofia_model(parabelief, items = ub, moderators = "Male"))
#' if (requireNamespace("generics", quietly = TRUE)) {
#'   print(generics::tidy(fit, conf.int = TRUE))
#'   print(generics::glance(fit))
#' }
#' @name mofia_tidiers
NULL

#' @rdname mofia_tidiers
#' @exportS3Method generics::tidy
tidy.mofia <- function(x, conf.int = FALSE, conf.level = 0.95, se = c("MLR", "ML", "MLF"),
                       information = c("default", "reduced", "exact"), ...) {
  se <- match.arg(se)
  s <- summary.mofia(x, se = se, information = information)$coefficients
  out <- data.frame(term = rownames(s), type = s$type, estimate = s$estimate, std.error = s$se,
                    statistic = s$z, p.value = s$p, stringsAsFactors = FALSE)
  if (conf.int) {
    ci <- confint.mofia(x, level = conf.level, se = se, information = information)
    i <- match(out$term, rownames(ci))               # by name: a residual correlation's row has no interval
    out$conf.low <- ci[i, 1]; out$conf.high <- ci[i, 2]
  }
  rownames(out) <- NULL
  out
}

#' @rdname mofia_tidiers
#' @exportS3Method generics::glance
glance.mofia <- function(x, ...) {
  data.frame(logLik = x$loglik, AIC = stats::AIC(x), BIC = stats::BIC(x), npar = x$npar, nobs = x$nobs,
             converged = isTRUE(x$converged), newton_decrement = x$newton_decrement,
             scaling = if (is.null(x$scaling)) NA_real_ else x$scaling[[x$information %||% "exact"]],
             status = x$status %||% NA_character_,
             link = x$link)
}
