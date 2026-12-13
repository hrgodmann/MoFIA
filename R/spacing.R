# Adjacent ordinal threshold differences. H is the centered cumulative sum,
# a right inverse of D = diff(diag(L)). The item location stays in NU.
.gap_item <- function(theta, spec, j, X = spec$X) {
  pt <- spec$par
  tt <- which(pt$block == "tau" & pt$item %in% j)
  id <- which(pt$block == "gap" & pt$item %in% j)
  tau <- theta[tt]
  cut <- matrix(tau, nrow(X), length(tt), byrow = TRUE)
  if (!length(id)) return(list(cut = cut))
  r <- pt$k[id] - 1L
  q <- pt$mod[id]
  L <- length(tt)
  H <- outer(seq_len(L), seq_len(L - 1L), ">") * 1
  H <- sweep(H, 2L, colMeans(H))
  G <- matrix(0, ncol(X), L - 1L)
  G[cbind(q, r)] <- theta[id]
  z <- X %*% G
  b <- diff(tau)
  loggap <- identical(spec$threshold_spacing, "loglinear")
  v <- if (loggap) sweep(expm1(z), 2L, b, "*") else z
  # Test both the intended gaps and the represented cutpoints. Reconstructing
  # the latter can otherwise leave a spurious tiny positive gap at equality.
  if (any(!is.finite(v)) || any(sweep(v, 2L, b, "+") <= 0)) return(NULL)
  cut <- cut + tcrossprod(v, H)
  if (any(!is.finite(cut)) || any(cut[, -1L, drop = FALSE] <= cut[, -L, drop = FALSE])) return(NULL)
  list(cut = cut, tt = tt, id = id, q = q, r = r, H = H, b = b, z = z, loggap = loggap)
}

.item_cutpoints <- function(theta, spec, j, X = spec$X) {
  cut <- .gap_item(theta, spec, j, X)$cut
  if (is.null(cut) || any(!is.finite(cut)) ||
      (ncol(cut) > 1L && any(cut[, -1L, drop = FALSE] <= cut[, -ncol(cut), drop = FALSE])))
    stop("Thresholds for item '", spec$items[j], "' must be finite and strictly increasing at all ",
         "requested moderator values. Check the spacing slopes and the prediction range.", call. = FALSE)
  cut
}

# Use actual rows, including a subset of slopes in a score-test model.
.gap_design <- function(theta, spec) {
  pt <- spec$par
  js <- unique(pt$item[pt$block == "gap"])
  if (!length(js)) return(list())
  out <- vector("list", spec$P)
  for (j in js) {
    h <- .gap_item(theta, spec, j)
    if (is.null(h)) return(NULL)
    out[[j]] <- h
  }
  out
}

# Both engines return person-level derivatives U w.r.t. the actual cutpoints.
# For g_r, multiply U H by x_q and (only on log scale) b_r exp(z_r).
# The log-gap baseline b = D tau depends on the fitted cutpoints as well.
.gap_chain <- function(S, W, gaps, X) {
  weights <- vector("list", length(gaps))
  for (j in seq_along(gaps)) {
    h <- gaps[[j]]
    if (is.null(h)) next
    U <- S[, h$tt, drop = FALSE]
    A <- U %*% h$H
    if (h$loggap) {
      S[, h$tt] <- U + (A * expm1(h$z)) %*% diff(diag(length(h$tt)))
      weights[[j]] <- A * exp(h$z)
      A <- sweep(weights[[j]], 2L, h$b, "*")
    }
    S[, h$id] <- X[, h$q, drop = FALSE] * A[, h$r, drop = FALSE]
  }
  if (any(lengths(weights))) attr(W, "gap_weights") <- weights
  list(S = S, W = W)
}

# Sum_i U_i d^2 T_i. For each nonlinear gap only g:g and tau:g contribute.
# This is a natural-parameter correction, independent of the optimizer's
# internal log transform of the baseline increments.
.gap_curvature <- function(C, theta, spec, weights) {
  pt <- spec$par
  for (j in which(lengths(weights) > 0L)) {
    tt <- which(pt$block == "tau" & pt$item %in% j)
    id <- which(pt$block == "gap" & pt$item %in% j)
    for (r in unique(pt$k[id] - 1L)) {
      a <- id[pt$k[id] == r + 1L]
      pair <- tt[c(r, r + 1L)]
      X <- spec$X[, pt$mod[a], drop = FALSE]
      WX <- X * weights[[j]][, r]
      C[a, a] <- as.numeric(diff(theta[pair])) * crossprod(X, WX)
      C[pair, a] <- outer(c(-1, 1), colSums(WX))
      C[a, pair] <- t(C[pair, a, drop = FALSE])
    }
  }
  C
}

# Ranges include *every* fitted profile, even a row where this item is missing.
.spacing_range <- function(theta, spec) {
  gaps <- .gap_design(theta, spec)
  do.call(rbind, lapply(which(lengths(gaps) > 0L), function(j) {
    cut <- gaps[[j]]$cut
    b <- cut[, -1L, drop = FALSE] - cut[, -ncol(cut), drop = FALSE]
    data.frame(item = spec$items[j], k = seq_len(ncol(b)) + 1L,
               minimum = apply(b, 2, min), maximum = apply(b, 2, max), row.names = NULL)
  }))
}
