# Factor scores and model-implied predictions ---------------------------------------

# Only items with moderated spacing need a matrix of cutpoints (cases x cutpoints).
# Keep the common shift in the linear predictor, just as in the fitting engine.
.varying_cutpoints <- function(theta, model, X = model$X) {
  out <- vector("list", model$P)
  if (nrow(X) && !is.null(model$spacing_mod))
    for (j in which(rowSums(model$spacing_mod) > 0)) out[[j]] <- .item_cutpoints(theta, model, j, X)
  out
}

#' Factor scores
#'
#' Factor scores for the fitted cases: expected a posteriori (EAP) scores, the
#' default, or Warm's weighted likelihood estimates (WLE).
#' Both use the person's own threshold spacings when these depend on moderators.
#'
#' **EAP** scores are the posterior mean of each person's factor values given
#' their responses and moderator values, with the posterior standard deviation
#' as their standard error. The prior is the moderated factor distribution, so
#' EAP scores include the moderated factor means and variances: each score is
#' pulled towards the mean predicted for the person's moderator values, the more
#' so the less informative the responses. Responses always update the prior:
#' even a person who gives the lowest (or highest) answer to every categorical
#' item gets a score below (or above) the prior mean, but how far depends on
#' the prior, and so on the person's moderator values. The posterior is taken at
#' the estimated parameters, so the SD does not include the uncertainty of the
#' parameter estimates.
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
#' are not available for models with a residual correlation. The roots are
#' searched on a grid scaled by the items (their locations and slopes), so
#' ordinary changes of the factor's units do not change the result. If the WLE equation has
#' several maxima (rare), the one with the largest weighted likelihood is
#' returned: its logarithm is the integral of Warm's adjusted score, which for
#' the logit link equals \eqn{\log L + \log(I)/2} and for the probit link is
#' integrated numerically. The rows of such persons are listed in attribute `"multiple_roots"`.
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
#'   Cases removed by [mofia_model()] (missing moderator values, a missing
#'   cluster value, no observed response) have no row. Scores and their
#'   standard errors are per person, also with clustered data (the clustering
#'   does not enter them). The row names are those of the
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
#' \donttest{
#' head(mofia_scores(fit, method = "WLE"))   # a root search per case: slower than EAP
#' }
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
# from + to -) and refined by bisection (.wle_roots); of several maxima, the one with the largest weighted likelihood is
# taken. A person without an observed item on a factor has no score on it (NA).
.wle_scores <- function(object) {
  model <- object$model; N <- model$N; P <- model$P; D <- model$D
  if (!is.null(model$rescor))
    stop("WLE scores are not available for models with a residual correlation; use method = \"EAP\".", call. = FALSE)
  L <- model$loadings; multi <- model$items[rowSums(L) > 1]
  if (length(multi))
    stop(sprintf("WLE scores need each item to load on one factor (%s %s on several); use method = \"EAP\".",
                 paste(multi, collapse = ", "), if (length(multi) == 1) "loads" else "load"), call. = FALSE)
  ei <- .engine_inputs(object$coefficients, model, object$link)
  if (is.null(ei))
    stop("The parameters are not valid at these estimates; factor scores are not available.", call. = FALSE)
  link <- object$link; Y <- model$Y
  tau <- Map(`%||%`, .varying_cutpoints(object$coefficients, model), ei$pr$tau)
  bounds <- lapply(tau, function(t) if (is.matrix(t)) cbind(-Inf, t, Inf) else c(-Inf, t, Inf))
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
        # unobserved responses contribute 0 (set to 0, not multiplied: their terms need not be finite)
        if (ei$cont[j]) {
          rv <- ei$RV[rows, j]; r <- y - a; r[!o] <- 0
          ds <- l * r / rv; dI <- l^2 / rv; dl <- -0.5 * log(2 * pi * rv) - r^2 / (2 * rv)
          ds[!o] <- 0; dI[!o] <- 0; dl[!o] <- 0
          s <- s + ds; I <- I + dI; ll <- ll + dl
          next
        }
        # A row index can occur more than once in a root search. Select its cutpoints
        # every time the corresponding response and loading are selected.
        te <- bounds[[j]]; K <- model$K[j]
        for (c in seq_len(K)) {
          u <- (if (is.matrix(te)) te[rows, c + 1] else te[c + 1]) - a
          v <- (if (is.matrix(te)) te[rows, c] else te[c]) - a
          cp <- .cat_logp(u, v, link); p <- exp(cp$logp); g <- cp$rlo - cp$rhi
          # P'' / (lambda^2 P); an infinite threshold contributes 0
          h2 <- (if (c < K) cp$rhi * kap(u) else 0) - (if (c > 1) cp$rlo * kap(v) else 0)
          dI <- l^2 * p * g^2; dJ <- l^3 * p * g * h2; dI[!o] <- 0; dJ[!o] <- 0
          I <- I + dI; J <- J + dJ
          at <- o & y == c - 1; at[is.na(at)] <- FALSE
          ds <- l * g; dl <- cp$logp; ds[!at] <- 0; dl[!at] <- 0
          s <- s + ds; ll <- ll + dl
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
    r <- .wle_roots(h, parts, .wle_ranges(lam, nu, obs, tau[its], ei$cont[its], ei$RV[, its, drop = FALSE],
                                           Y[, its, drop = FALSE]), N, none[, d], logit = link == "logit")
    est[r$rows, d] <- r$root; se[r$rows, d] <- 1 / sqrt(r$I)
    several <- union(several, r$several)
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

# Search grid of Warm's equation per person, scaled by the items (so that rescaling the factor rescales it): a coarse
# grid over the items' locations (thresholds (tau - nu) / lambda, or the response (y - nu) / lambda of a continuous
# item) widened by 10 units of the flattest observed item, with a step of a quarter of that unit (unit: 1 / |lambda|,
# or sqrt(residual variance) / |lambda| for a continuous item), and around every threshold of an observed categorical
# item a fine grid from 6 of its own units below its lowest threshold to 6 above its highest, in quarter units, where
# the steep items make h change fast. About the same number of points for every person, however steep or flat the
# items.
.wle_ranges <- function(lam, nu, obs, tau, cont, RV, Y) {
  N <- nrow(lam); lo <- rep(Inf, N); hi <- rep(-Inf, N); smin <- rep(Inf, N); smax <- rep(0, N)
  flo <- fhi <- NULL; nf <- integer(0)
  for (k in seq_len(ncol(lam))) {
    l <- lam[, k]; ok <- obs[, k] & is.finite(l) & abs(l) > 1e-12
    sl <- if (cont[k]) abs(l) / sqrt(RV[, k]) else abs(l)
    lk <- if (cont[k]) cbind((Y[, k] - nu[, k]) / l)
          else if (is.matrix(tau[[k]])) (tau[[k]] - nu[, k]) / l
          else outer(-nu[, k], tau[[k]], "+") / l
    lo[ok] <- pmin(lo[ok], apply(lk[ok, , drop = FALSE], 1, min))
    hi[ok] <- pmax(hi[ok], apply(lk[ok, , drop = FALSE], 1, max))
    smin[ok] <- pmin(smin[ok], sl[ok]); smax[ok] <- pmax(smax[ok], sl[ok])
    if (!cont[k]) {
      a <- apply(lk, 1, min) - 6 / sl; b <- apply(lk, 1, max) + 6 / sl; a[!ok] <- b[!ok] <- NA
      flo <- cbind(flo, a); fhi <- cbind(fhi, b)
      nf <- c(nf, if (any(ok)) min(4001L, as.integer(ceiling(max(((b - a) * sl)[ok]) / 0.25)) + 1L) else 2L)
    }
  }
  bad <- !is.finite(lo) | !is.finite(hi) | !(smin > 0)
  out <- list(lo = lo - 10 / smin, hi = hi + 10 / smin, step = 0.25 / smin, fine = 0.25 / smax, flo = flo, fhi = fhi,
              nf = nf)
  out$lo[bad] <- out$hi[bad] <- out$step[bad] <- NA_real_
  out
}

# Roots of Warm's equation h(eta) = 0 per person (h > 0 far below the items, h < 0 far above). The range is widened
# while h has the wrong sign at an end; the grid is refined around turning points of h that do not cross 0, so that
# two close roots are not missed. Descending crossings are maxima of the weighted likelihood; with several, the one
# with the largest weighted likelihood is returned. Its logarithm is the integral of h (Warm, 1989): for the logit
# link (binary and graded items, J = dI/deta) that is log(L) + log(I) / 2 in closed form; for probit it is integrated
# in pieces of a quarter unit of the steepest item (8-point Gauss-Legendre), where h changes fast. Returns the persons
# with a root, the root, the information there and the persons with several maxima.
.wle_roots <- function(h, parts, rng, N, none, logit = TRUE) {
  lo <- rng$lo; hi <- rng$hi; step <- rng$step
  todo <- which(!none & is.finite(lo))
  for (k in seq_len(8)) {                                 # widen an end where h has the wrong (finite) sign
    if (!length(todo)) break
    hl <- h(lo[todo], todo); hh <- h(hi[todo], todo); w <- hi[todo] - lo[todo]
    badl <- !is.na(hl) & hl <= 0; badh <- !is.na(hh) & hh >= 0
    lo[todo[badl]] <- lo[todo[badl]] - w[badl]; hi[todo[badh]] <- hi[todo[badh]] + w[badh]
    todo <- todo[badl | badh]
  }
  persons <- which(!none & is.finite(lo))
  bl <- bh <- br <- numeric(0)                            # brackets [bl, bh] of descending crossings of person br
  crossings <- function(E, H, rows) {                    # descending sign changes between grid columns
    cr <- H[, -ncol(H), drop = FALSE] > 0 & H[, -1, drop = FALSE] <= 0; cr[is.na(cr)] <- FALSE
    at <- which(cr, arr.ind = TRUE)
    list(lo = E[at], hi = E[cbind(at[, 1], at[, 2] + 1)], row = rows[at[, 1]])
  }
  K <- pmin(ceiling((hi - lo) / step) + 1, 4001)        # the coarse part
  nl <- sum(rng$nf)                                     # the fine part: per categorical item, in its own units
  for (pc in split(persons, ceiling(seq_along(persons) / max(1, floor(2e6 / (max(K[persons], 1) + nl)))))) {
    Kc <- max(K[pc]); z <- seq(0, 1, length.out = Kc)
    E <- lo[pc] + outer(hi[pc] - lo[pc], z)
    if (nl) {
      fine <- do.call(cbind, lapply(seq_along(rng$nf), function(l)
        rng$flo[pc, l] + outer(rng$fhi[pc, l] - rng$flo[pc, l], seq(0, 1, length.out = rng$nf[l]))))
      fine[fine < lo[pc] | fine > hi[pc]] <- NA
      E <- t(apply(cbind(E, fine), 1, sort, na.last = TRUE))
      if (length(pc) == 1) E <- matrix(E, 1)
    }
    H <- matrix(NA_real_, length(pc), ncol(E))
    for (k in seq_len(ncol(E))) { ok <- !is.na(E[, k]); if (any(ok)) H[ok, k] <- h(E[ok, k], pc[ok]) }
    Kc <- ncol(E)
    b <- crossings(E, H, pc); bl <- c(bl, b$lo); bh <- c(bh, b$hi); br <- c(br, b$row)
    # turning points of h without a sign change: two roots can lie between grid points there
    if (Kc >= 3) {
      a <- H[, 1:(Kc - 2), drop = FALSE]; m <- H[, 2:(Kc - 1), drop = FALSE]; c3 <- H[, 3:Kc, drop = FALSE]
      turn <- (m - a) * (c3 - m) < 0 & sign(a) == sign(m) & sign(m) == sign(c3); turn[is.na(turn)] <- FALSE
      at <- which(turn, arr.ind = TRUE)
      if (nrow(at)) {
        zf <- seq(0, 1, length.out = 33)
        Ef <- E[at] + outer(E[cbind(at[, 1], at[, 2] + 2)] - E[at], zf)
        rows <- pc[at[, 1]]; Hf <- matrix(NA_real_, length(rows), 33)
        for (k in seq_len(33)) Hf[, k] <- h(Ef[, k], rows)
        b <- crossings(Ef, Hf, rows); bl <- c(bl, b$lo); bh <- c(bh, b$hi); br <- c(br, b$row)
      }
    }
  }
  if (!length(br)) return(list(rows = integer(0), root = numeric(0), I = numeric(0), several = integer(0)))
  for (it in seq_len(60)) {                               # bisection of all brackets at once
    mid <- (bl + bh) / 2; hm <- h(mid, br); up <- !is.na(hm) & hm > 0
    bl[up] <- mid[up]; bh[!up] <- mid[!up]
  }
  root <- (bl + bh) / 2
  ord <- order(br, root); root <- root[ord]; br <- br[ord]
  keep <- !(duplicated(br) & c(FALSE, abs(diff(root)) < 1e-9))   # the same root found from two brackets
  root <- root[keep]; br <- br[keep]
  several <- unique(br[duplicated(br)])
  pick <- !duplicated(br)                                 # one root per person: the first, unless several
  if (length(several)) {
    rows_of <- split(seq_along(br), br)
    if (logit) { q <- parts(root, br); wl <- q$ll + log(q$I) / 2 }
    else gl <- statmod::gauss.quad(8, kind = "legendre")
    for (i in several) {
      ri <- rows_of[[as.character(i)]]
      w <- if (logit) wl[ri] else {                    # log weighted likelihood relative to the first root
        w <- numeric(length(ri))
        for (m in seq_along(ri)[-1]) {
          a <- root[ri[m - 1]]; b <- root[ri[m]]; n <- min(20000, max(1, ceiling((b - a) / rng$fine[i])))
          e <- a + (b - a) * as.vector(outer((gl$nodes + 1) / 2, 0:(n - 1), "+")) / n
          w[m] <- w[m - 1] + sum(rep(gl$weights / 2, n) * h(e, rep(i, length(e)))) * (b - a) / n
        }
        w
      }
      pick[ri] <- FALSE; pick[ri[if (anyNA(w)) 1L else which.max(w)]] <- TRUE
    }
  }
  q <- parts(root[pick], br[pick])
  list(rows = br[pick], root = root[pick], I = q$I, several = several)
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
.marginal_lp <- function(theta, model, X, link = NULL) {
  sp <- model; sp$X <- X; sp$N <- nrow(X)
  ei <- .engine_inputs(theta, sp, link)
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
  if (is.matrix(tau)) tau <- lapply(seq_len(ncol(tau)), function(k) tau[, k])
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
#' distribution (not conditional on a person's responses), or factor scores
#' (EAP or WLE) for the fitted data.
#' With moderated threshold spacing, predictions use the cutpoints at each
#' requested moderator profile. Prediction stops if a profile gives unordered
#' or non-finite cutpoints, which can occur when extrapolating linear spacings.
#'
#' @param object A fitted `mofia` object.
#' @param newdata Optional data frame with the moderator variables (on their
#'   original scale). Default: the fitted data. Data-dependent transformations
#'   in the moderator formula (`scale()`, `poly()`) keep their training values;
#'   nested inside another function (e.g. `I(scale(x)^2)`), they are recomputed
#'   from `newdata` (as in [stats::predict.lm()]). The same holds for any
#'   data-dependent expression inside `I()`, e.g. `I(x - mean(x))`: `mean(x)`
#'   is the mean of `newdata`, so a case's prediction depends on the other
#'   rows given with it. R also passes the stored centering and scaling values
#'   back into a function of your own named `scale()`, which can give an error
#'   or change the predictions even for the fitted cases. Compute such columns
#'   in the data instead, with the training constants (e.g.
#'   `d$xc <- d$x - mean(train$x)`), and use them as moderators.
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
#'                          threshold_moderation = "DevilPossession"))
#' predict(fit, newdata = data.frame(Male = c(0, 1)))
#' predict(fit, newdata = data.frame(Male = c(0, 1)), type = "prob")$DevilPossession
#' # Let both the location and the spacings of one item's thresholds vary.
#' fit_gap <- mofia(mofia_model(parabelief, items = ub, moderators = "Male",
#'                              threshold_moderation = "SpiritsGhosts",
#'                              threshold_spacing = "loglinear"))
#' predict(fit_gap, data.frame(Male = 0:1), type = "prob")$SpiritsGhosts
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
    if (!nrow(newdata)) {                            # no rows: results without rows, in the same form
      miss <- setdiff(model$design$vars, names(newdata))
      if (length(miss)) stop("'newdata' lacks the moderator variable(s): ", paste(miss, collapse = ", "), call. = FALSE)
      expd <- matrix(NA_real_, 0, model$P, dimnames = list(NULL, model$items)); attr(expd, "row_index") <- integer(0)
      if (type == "expected") return(expd)
      probs <- list()
      for (j in which(!model$cont)) {
        pk <- matrix(NA_real_, 0, model$K[j], dimnames = list(NULL, model$levels[[j]])); attr(pk, "row_index") <- integer(0)
        probs[[model$items[j]]] <- pk
      }
      return(probs)
    }
    X <- .design_X(model, newdata); ids <- list(index = seq_len(nrow(newdata)), names = rownames(newdata))
  }
  cutpoints <- .varying_cutpoints(object$coefficients, model, X)
  ml <- .marginal_lp(object$coefficients, model, X, object$link); pr <- ml$pr
  probs <- list(); expd <- matrix(NA_real_, nrow(X), model$P, dimnames = list(ids$names, model$items))
  for (j in seq_len(model$P)) {
    if (model$cont[j]) { expd[, j] <- ml$m[, j]; next }
    tau <- cutpoints[[j]] %||% pr$tau[[j]]
    pk <- vapply(.marginal_probs(ml$m[, j], ml$s[, j], tau, object$link), identity, numeric(nrow(X)))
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
#'   is not available, and for parameters with separation, which have no finite
#'   estimate). A warning says when separation, a large threshold
#'   shift or a Heywood case affects requested parameters (see [mofia()]).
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
  s[names(est) %in% .separated_pars(object)] <- NA_real_   # separation: no finite estimate, no interval
  if (!missing(parm)) {
    if (is.character(parm)) {
      bad <- setdiff(parm, names(est))
      if (length(bad)) stop("Unknown parameter(s): ", paste(bad, collapse = ", "), call. = FALSE)
    } else if (!is.numeric(parm) || any(!is.finite(parm) | parm < 1 | parm > length(est) | parm != round(parm)))
      stop("'parm' must be parameter names or positions (1 to ", length(est), ").", call. = FALSE)
    est <- est[parm]; s <- s[parm]
  }
  if (!isFALSE(list(...)$notes)) .inference_notes(object, names(est), "Wald intervals")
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
#' @return A data frame. For `tidy()`, `term` is the parameter name (as in
#'   `coef()`) and `label` its label in [summary.mofia()] (lavaan style, e.g.
#'   `Aliens|t1`, `UB =~ Aliens`, `Aliens ~ Male`); `statistic` and `p.value` are the z
#'   statistics and p-values of [summary.mofia()]; they are `NA` for the
#'   baseline log variances (`omega0`, `delta0`). For parameters with
#'   separation, `std.error`, `statistic`, `p.value` and the interval are `NA`.
#'   With a residual variance at a verified boundary, the rows are those of
#'   [summary.mofia()]: limits (`-Inf`, `Inf`) without inference for the
#'   parameters at the boundary, and possibly a group's log variance (type
#'   `"lv_group"`, with its Wald interval). For a fit that is not a verified
#'   maximum (`converged = FALSE`, e.g. a quadrature check that failed at its
#'   limit), `statistic` and `p.value` are `NA`, with a warning, as
#'   [mofia_wald()] refuses tests of such a fit; estimates and standard errors
#'   are kept. For `glance()`, `separation` is `TRUE` when the fit has
#'   separation (`$separation`).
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
  sm <- summary.mofia(x, se = se, information = information); s <- sm$coefficients
  lab <- .inline_labels(x$model, rownames(s))
  b <- match(rownames(s), sm$boundary_rows$name); lab[!is.na(b)] <- sm$boundary_rows$label[b[!is.na(b)]]
  out <- data.frame(term = rownames(s), label = lab, type = s$type,
                    estimate = s$estimate, std.error = s$se, statistic = s$z, p.value = s$p, stringsAsFactors = FALSE)
  .inference_notes(x, out$term, if (conf.int) "statistics, p-values and intervals" else "statistics and p-values")
  if (!isTRUE(x$converged)) {         # not a verified maximum: no tests, as in mofia_wald() (statistical audit, A5)
    warning(paste0("The fit is not a verified maximum (converged = FALSE", if (isTRUE(x$quadrature_failed))
                     ": the quadrature check failed at its limit" else "", "); statistic and p.value are NA, as ",
                   "mofia_wald() refuses tests of such a fit."), call. = FALSE)
    out$statistic <- NA_real_; out$p.value <- NA_real_
  }
  if (conf.int) {                                    # confint() has no interval for separated parameters either
    ci <- confint.mofia(x, level = conf.level, se = se, information = information, notes = FALSE)
    i <- match(out$term, rownames(ci))               # by name: a residual correlation's row has no interval
    out$conf.low <- ci[i, 1]; out$conf.high <- ci[i, 2]
    k <- out$type == "lv_group"                      # a group's log variance (boundary): Wald interval of it
    zq <- stats::qnorm(1 - (1 - conf.level) / 2)
    out$conf.low[k] <- out$estimate[k] - zq * out$std.error[k]; out$conf.high[k] <- out$estimate[k] + zq * out$std.error[k]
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
             link = x$link, separation = !is.null(x$separation))
}
