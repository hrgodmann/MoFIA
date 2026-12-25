# Residual variances at zero (Heywood cases) --------------------------------------------------------------------
#
# In a model with only continuous items, a residual variance can have its maximum at 0, the boundary of the
# parameter space. On the log scale MoFIA estimates (omega), that is a limit at minus infinity: the optimizer stops
# somewhere on the way, and whether the fit then gets standard errors, converges or is "singular" depended on
# rounding, on the order of the rows and on the coding of the groups (audit S5, S11, S12). For the supported
# patterns, a boundary is decided by evaluating the Gaussian marginal likelihood with the variance at exactly 0
# (design: tempAI/batch-b-20261211/pr2/DESIGN_CHOICES_PR2.md):
#   1. candidates: an item whose residual variance is below .hw_trigger of the item's conditional variance for all
#      cases, or for all cases of one group of its residual-variance moderator (this only triggers the check; for a
#      fit that ended not converged or not "ok", below .hw_trigger_unfinished);
#   2. interior first: refit from an interior start; a converged interior solution that is not lower than the
#      boundary is reported as an ordinary fit;
#   3. the boundary fit: the closed-form likelihood with the variance (of the group) at 0, maximized over the other
#      parameters (for a group, the other group's log variance is free), converged by its Newton decrement;
#   4. verified when no binding variance has ascent into the interior (the one-sided derivative on the natural
#      scale, each binding variance separately) and the boundary is not below the interior refit.
# Supported: only continuous items, no residual correlation, and the item's residual variance unmoderated or
# moderated by exactly one two-valued column (then the two group variances are an exact reparameterization).
# Elsewhere a small residual variance is a note only (.mofia_se).

.hw_trigger <- 1e-3          # relative residual variance that starts the check (decides nothing)
.hw_trigger_unfinished <- 1e-2   # the same for a fit that ended not converged or not "ok"
.hw_interior_start <- 1e-2   # relative residual variance of the interior start
.hw_convention <- 1e-10      # stored relative variance of a parameter at the boundary (a computational convention)

# ratio of each case's residual variance to the item's conditional variance given the moderators (common variance
# plus residual variance), N x P, NA for categorical items; NULL if the parameters are invalid
.resvar_ratio <- function(theta, m) {
  ei <- .engine_inputs(theta, m); if (is.null(ei)) return(NULL)
  P <- m$P; R <- matrix(NA_real_, m$N, P)
  for (j in which(m$cont)) {
    common <- numeric(m$N)
    for (e in seq_len(m$D)) {
      v <- numeric(m$N)
      for (d in e:m$D) v <- v + ei$LAM[, j + P * (d - 1)] * ei$CL[, .lt_index(d, e)]
      common <- common + v^2
    }
    R[, j] <- ei$RV[, j] / (common + ei$RV[, j])
  }
  R
}

# the supported pattern of item j's residual variance: unmoderated (q = NA), or moderated by exactly one column with
# two values among the cases that answered the item (q, values); NULL if not supported
.resvar_pattern <- function(m, j) {
  q <- which(m$resvar_mod[j, ])
  if (!length(q)) return(list(q = NA_integer_, values = NULL))
  if (length(q) > 1) return(NULL)
  vals <- sort(unique(m$X[!is.na(m$Y[, j]), q]))
  if (length(vals) != 2) return(NULL)
  list(q = q, values = vals)
}

# Is the boundary handling available for this model? Only continuous items, no residual correlation, every item's
# residual-variance moderation supported.
.boundary_supported <- function(m) {
  all(m$cont) && is.null(m$rescor) && all(vapply(seq_len(m$P), function(j) !is.null(.resvar_pattern(m, j)), TRUE))
}

# Candidate boundary variances of a fit: one row per item and group (value NA: all cases) whose relative residual
# variance is below the trigger for every case concerned. NULL if there is none.
.boundary_candidates <- function(theta, m, trigger = .hw_trigger) {
  R <- .resvar_ratio(theta, m); if (is.null(R)) return(NULL)
  out <- NULL
  for (j in which(m$cont)) {
    pat <- .resvar_pattern(m, j); o <- !is.na(m$Y[, j]); if (is.null(pat) || !any(o)) next
    if (is.na(pat$q)) {
      if (max(R[o, j]) < trigger) out <- rbind(out, data.frame(item = j, q = NA_integer_, value = NA_real_, other = NA_real_))
    } else for (v in pat$values) {
      g <- o & m$X[, pat$q] == v
      if (any(g) && max(R[g, j]) < trigger)
        out <- rbind(out, data.frame(item = j, q = pat$q, value = v, other = pat$values[pat$values != v]))
    }
  }
  out
}

# The parameterization of a boundary fit. 'face' lists the binding variances (rows of .boundary_candidates). Free
# coordinates: every parameter except the residual-variance parameters of the items concerned, plus, for an item at
# the boundary in one group, that item's log variance in the other group ("lv[item|moderator=value]"), unless both
# groups are at the boundary. Returns the names of the free coordinates, the parameters held, and functions from the
# free coordinates to the full parameter vector (with the held variances at the stored convention) and to the
# residual variances to impose (rv for .cont_loglik).
.face_map <- function(theta, m, face) {
  pt <- m$par; held <- character(0); extra <- list()
  items <- unique(face$item)
  for (j in items) {
    rows <- face[face$item == j, , drop = FALSE]
    held <- c(held, pt$name[pt$block %in% c("omega0", "omega") & pt$item %in% j])
    if (!is.na(rows$q[1]) && nrow(rows) == 1) {
      q <- rows$q[1]; w <- rows$other[1]
      nm <- sprintf("lv[%s|%s=%s]", m$items[j], m$moderators[q], format(w))
      o0 <- theta[pt$name[pt$block == "omega0" & pt$item %in% j]]
      o1 <- theta[pt$name[pt$block == "omega" & pt$item %in% j & pt$mod %in% q]]
      extra[[nm]] <- list(item = j, q = q, value = w, bound = rows$value[1], start = unname(o0 + o1 * w))
    }
  }
  free <- setdiff(names(theta), held)
  ivar <- function(j, rows) stats::var(m$Y[rows, j], na.rm = TRUE)
  full <- function(phi) {
    th <- theta; th[free] <- phi[free]
    for (j in items) {
      rows <- face[face$item == j, , drop = FALSE]; o <- !is.na(m$Y[, j])
      k0 <- pt$name[pt$block == "omega0" & pt$item %in% j]
      if (is.na(rows$q[1])) { th[k0] <- log(.hw_convention * ivar(j, o)); next }
      q <- rows$q[1]; k1 <- pt$name[pt$block == "omega" & pt$item %in% j & pt$mod %in% q]
      vals <- sort(c(rows$value[1], rows$other[1]))
      lv <- stats::setNames(log(.hw_convention * vapply(vals, function(v) ivar(j, o & m$X[, q] == v), 1)), format(vals))
      if (nrow(rows) == 1) lv[format(rows$other[1])] <- phi[[sprintf("lv[%s|%s=%s]", m$items[j], m$moderators[q], format(rows$other[1]))]]
      th[k1] <- (lv[2] - lv[1]) / (vals[2] - vals[1]); th[k0] <- lv[1] - th[k1] * vals[1]
    }
    th
  }
  rv <- function(phi, extra_rows = NULL) {
    R <- matrix(NA_real_, m$N, m$P)
    for (r in seq_len(nrow(face))) {
      j <- face$item[r]; o <- !is.na(m$Y[, j])
      rows <- if (is.na(face$q[r])) o else o & m$X[, face$q[r]] == face$value[r]
      R[rows, j] <- if (!is.null(extra_rows) && r %in% extra_rows$r) extra_rows$value[extra_rows$r == r] else 0
    }
    R
  }
  start <- c(theta[free], vapply(extra, `[[`, 1, "start"))
  list(free = free, extra = extra, held = held, full = full, rv = rv, start = start, names = names(start))
}

# log-likelihood of the boundary model at free coordinates phi (variances of 'face' at 0, or at 'at' for the check)
.face_ll <- function(phi, map, m, per_person = FALSE, at = NULL) {
  ll <- .cont_loglik(map$full(phi), m, per_person = per_person, rv = map$rv(phi, at))
  if (per_person) ll else if (is.finite(ll)) ll else -Inf
}

# central-difference gradient, per-person scores and Hessian of the boundary log-likelihood
.face_steps <- function(phi, map, m) {
  h <- 1e-5 * pmax(1, abs(phi)); k <- intersect(names(phi), m$par$name)
  h[k] <- .fd_steps(map$full(phi), m)[match(k, m$par$name)]
  h
}
.face_grad <- function(phi, map, m, h = .face_steps(phi, map, m), per_person = FALSE) {
  vapply(seq_along(phi), function(i) {
    e <- replace(numeric(length(phi)), i, h[i])
    (.face_ll(phi + e, map, m, per_person) - .face_ll(phi - e, map, m, per_person)) / (2 * h[i])
  }, if (per_person) numeric(m$N) else 1)
}
# Hessian by second differences at steps of 100 times the gradient steps (about 1e-3 relative): the rounding noise,
# of order eps |loglik| / h^2, then stays far below 1e-6 of the standard errors and of the scaling factors, so that
# they do not depend on the order of the rows; the truncation error, of order h^2, does not depend on it either, but
# on the parameterization (the coding of the groups): about 6e-5 of a standard error. Used for the steps and the
# convergence check; the standard errors use .face_hess_fine().
.face_hess <- function(phi, map, m, h = 100 * .face_steps(phi, map, m)) {
  p <- length(phi); f0 <- .face_ll(phi, map, m)
  H <- matrix(0, p, p, dimnames = list(names(phi), names(phi)))
  for (i in seq_len(p)) for (j in i:p) {
    ei <- replace(numeric(p), i, h[i]); ej <- replace(numeric(p), j, h[j])
    H[i, j] <- H[j, i] <- if (i == j) (.face_ll(phi + ei, map, m) - 2 * f0 + .face_ll(phi - ei, map, m)) / h[i]^2
      else (.face_ll(phi + ei + ej, map, m) - .face_ll(phi + ei - ej, map, m) - .face_ll(phi - ei + ej, map, m) +
              .face_ll(phi - ei - ej, map, m)) / (4 * h[i] * h[j])
  }
  H
}

# The Hessian for the standard errors: Richardson extrapolation of the second differences at h and h / 2 (H: those at
# h, if already computed), which cancels the O(h^2) truncation error. Checked: the other standard errors agree to 8
# digits across 30 row orders of the S5 fixture and to 1e-5 across the two codings of a two-group sample (at h alone:
# 6e-5 across the codings; at a third of h: 1.5e-6 for the scaled LR statistic across row orders).
.face_hess_fine <- function(phi, map, m, H = NULL, h = 100 * .face_steps(phi, map, m)) {
  if (is.null(H)) H <- .face_hess(phi, map, m, h)
  (4 * .face_hess(phi, map, m, h / 2) - H) / 3
}

# a step from phi along d, halved until the log-likelihood does not fall (at most 10 halvings); NULL if none
.face_step <- function(phi, d, map, m) {
  l0 <- .face_ll(phi, map, m); a <- 1
  for (h in 0:10) { cand <- phi + a * d; if (.face_ll(cand, map, m) >= l0) return(cand); a <- a / 2 }
  NULL
}

# Maximize the boundary log-likelihood (the closed form, over the free coordinates): nlminb with central-difference
# gradients; then steps with the outer product of the per-person scores (BHHH: 2p evaluations each), until their
# decrement is below 1e-12; then the exact information (second differences, p^2 evaluations, computed once unless a
# Newton step with it is still needed). Converged when the Newton decrement is below 1e-6 and the information over
# the free coordinates is positive definite. The information at the solution is returned for the standard errors.
.face_fit <- function(map, m) {
  phi <- map$start; nm <- names(phi)
  obj <- function(p) { names(p) <- nm; v <- -.face_ll(p, map, m); if (is.finite(v)) v else 1e300 }
  grd <- function(p) { names(p) <- nm; -.face_grad(p, map, m) }
  opt <- tryCatch(stats::nlminb(phi, obj, grd, control = list(eval.max = 2000, iter.max = 1000, rel.tol = 1e-12)),
                  error = function(e) NULL)
  if (!is.null(opt)) phi <- stats::setNames(opt$par, nm)
  for (step in 1:30) {                                  # BHHH steps
    S <- .face_grad(phi, map, m, per_person = TRUE); g <- colSums(S)
    if (!all(is.finite(S))) break
    Bi <- .info_inverse(crossprod(S))$inverse; if (is.null(Bi)) break
    d <- drop(Bi %*% g); if (!is.finite(sum(g * d)) || 0.5 * sum(g * d) < 1e-12) break
    nxt <- .face_step(phi, stats::setNames(d, nm), map, m); if (is.null(nxt)) break
    phi <- nxt
  }
  nd <- Inf; info <- NULL; H <- NULL
  for (step in 1:5) {                                   # the exact information; Newton steps while still needed
    g <- .face_grad(phi, map, m); H <- .face_hess(phi, map, m)
    info <- .info_inverse(-H, tol = .zero_tol)
    if (!identical(info$status, "ok")) break
    d <- drop(info$inverse %*% g); nd <- 0.5 * sum(g * d)
    if (!is.finite(nd) || nd < 1e-12) break
    nxt <- .face_step(phi, stats::setNames(d, nm), map, m); if (is.null(nxt)) break
    phi <- nxt; nd <- Inf
  }
  if (!is.finite(nd)) {                                 # moved after the last information: recompute it there
    g <- .face_grad(phi, map, m); H <- .face_hess(phi, map, m); info <- .info_inverse(-H, tol = .zero_tol)
    if (identical(info$status, "ok")) nd <- 0.5 * sum(g * drop(info$inverse %*% g))
  }
  list(phi = phi, loglik = .face_ll(phi, map, m), newton_decrement = nd, info = info, hess = H,
       converged = identical(info$status, "ok") && is.finite(nd) && nd < 1e-6)
}

# Is the boundary a constrained maximum? For each binding variance, the one-sided derivative of the log-likelihood
# into the interior on the natural variance scale, with the other parameters at the boundary fit (by the envelope
# theorem, the derivative of the profile): not positive, or positive with a gain g^2 / (2 I) below 1e-6 (I the
# one-sided curvature), as for a residual correlation's variance at 0. A second-order forward difference at a step of
# 1e-6 of the variance of the item's responses concerned.
.face_kkt <- function(fit, map, m, face) {
  vapply(seq_len(nrow(face)), function(r) {
    j <- face$item[r]; o <- !is.na(m$Y[, j])
    rows <- if (is.na(face$q[r])) o else o & m$X[, face$q[r]] == face$value[r]
    h <- 1e-6 * stats::var(m$Y[rows, j])
    l0 <- fit$loglik; l1 <- .face_ll(fit$phi, map, m, at = list(r = r, value = h))
    l2 <- .face_ll(fit$phi, map, m, at = list(r = r, value = 2 * h))
    g <- (4 * l1 - l2 - 3 * l0) / (2 * h); I <- -(l2 - 2 * l1 + l0) / h^2
    is.finite(g) && (g <= 0 || (is.finite(I) && I > 0 && g^2 / (2 * I) < 1e-6))
  }, TRUE)
}

# The parameters with the residual variances of 'rows' (rows of .boundary_candidates) raised to .hw_interior_start
# of the variance of the item's responses concerned (the other group's variance kept).
.raise_variances <- function(th, m, rows) {
  pt <- m$par
  for (r in seq_len(NROW(rows))) {
    j <- rows$item[r]; o <- !is.na(m$Y[, j]); k0 <- pt$name[pt$block == "omega0" & pt$item %in% j]
    if (is.na(rows$q[r])) { th[k0] <- log(.hw_interior_start * stats::var(m$Y[o, j])); next }
    q <- rows$q[r]; v <- rows$value[r]; w <- rows$other[r]
    k1 <- pt$name[pt$block == "omega" & pt$item %in% j & pt$mod %in% q]
    lw <- th[[k0]] + th[[k1]] * w; lv <- log(.hw_interior_start * stats::var(m$Y[o & m$X[, q] == v, j]))
    th[k1] <- (lv - lw) / (v - w); th[k0] <- lw - th[[k1]] * w
  }
  th
}

# Refit from an interior start: the candidate variances raised (.raise_variances), the other parameters at the
# estimates. If that refit is not converged with status "ok", the start is first maximized with the closed-form
# likelihood (.face_fit with no variance held) and mofia() started there, since MoFIA's optimizer can stall where the
# likelihood is very flat in a small variance (audit S11: an interior maximum 1.4e-4 above the boundary ended as a
# saddle from either start). Without the boundary step (no recursion). NULL if the refit fails.
.interior_refit <- function(fit, cand, args) {
  m <- fit$model; th <- .raise_variances(fit$coefficients, m, cand)
  old <- .mofia_state$in_boundary; .mofia_state$in_boundary <- TRUE; on.exit(.mofia_state$in_boundary <- old)
  refit <- function(start) {
    w <- character(0)
    f <- tryCatch(withCallingHandlers(suppressMessages(do.call(mofia, c(list(model = m, start = start), args))),
                                      warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }),
                  error = function(e) NULL)
    if (!is.null(f)) attr(f, "warnings") <- w         # reported if this fit is the one reported
    f
  }
  f <- refit(th)
  if (!is.null(f) && isTRUE(f$converged) && identical(f$status, "ok")) return(f)
  # the closed-form fit from the same start (the fallback: it costs p^2 likelihood evaluations)
  map0 <- .face_map(th, m, cand[0, , drop = FALSE])
  f0 <- tryCatch(.face_fit(map0, m), error = function(e) NULL)
  if (is.null(f0) || !isTRUE(f0$converged)) return(f)
  f2 <- refit(map0$full(f0$phi))
  if (is.null(f2) || (!is.null(f) && f2$loglik < f$loglik - 1e-6)) f else f2
}

# Resolve the candidate boundary variances of a fit (steps 1 to 4 above); returns the fit to report: the interior
# refit, the boundary fit, or the fit itself (not verified; .mofia_se has given it its note).
.heywood_resolve <- function(fit, args, trigger = .hw_trigger) {
  m <- fit$model
  if (isTRUE(.mofia_state$in_boundary) || !.boundary_supported(m)) return(structure(fit, outcome = "unverified"))
  cand <- .boundary_candidates(fit$coefficients, m, trigger)
  if (is.null(cand)) return(structure(fit, outcome = "unverified"))
  interior <- .interior_refit(fit, cand, args)
  # the boundary fit; a binding variance with ascent into the interior is released, and the rest refitted
  # (a variance released from the boundary, or a free variance that is itself practically 0, restarts from an interior
  # value: on the log scale the gradient vanishes near 0, and the fit would stay there)
  face <- cand; bfit <- NULL; base <- fit$coefficients
  while (nrow(face)) {
    others <- .boundary_candidates(base, m)
    others <- others[!paste(others$item, others$value) %in% paste(face$item, face$value), , drop = FALSE]
    if (!is.null(others) && nrow(others)) base <- .raise_variances(base, m, others)
    map <- .face_map(base, m, face); ff <- .face_fit(map, m)
    if (!ff$converged) break
    ok <- .face_kkt(ff, map, m, face)
    if (all(ok)) { bfit <- list(fit = ff, map = map, face = face); break }
    base <- .raise_variances(map$full(ff$phi), m, face[!ok, , drop = FALSE]); face <- face[ok, , drop = FALSE]
  }
  # an interior refit counts if it is a verified maximum not below the fit it started from
  int_ok <- !is.null(interior) && isTRUE(interior$converged) && identical(interior$status, "ok") &&
    interior$loglik >= fit$loglik - 1e-6
  if (!is.null(bfit) && (!int_ok || bfit$fit$loglik >= interior$loglik - 1e-6))
    return(structure(.boundary_fit(fit, bfit), outcome = "boundary"))
  if (int_ok) return(structure(interior, outcome = "interior"))
  structure(fit, outcome = "unverified")
}

# The reported fit of a verified boundary: estimates and log-likelihood of the boundary fit; standard errors (ML, MLR,
# MLF) from its information and per-person scores over the free coordinates, conditional on the boundary; the
# parameters at the boundary without a standard error (zero rows and columns); the stored convention for them.
.boundary_fit <- function(fit, b) {
  m <- fit$model; map <- b$map; ff <- b$fit; face <- b$face; pt <- m$par
  th <- map$full(ff$phi); nm <- names(th)
  I <- -.face_hess_fine(ff$phi, map, m, ff$hess); info <- .info_inverse(I, tol = .zero_tol)   # ff$hess: at ff$phi
  S <- .face_grad(ff$phi, map, m, per_person = TRUE); colnames(S) <- names(ff$phi)
  B <- .meat(S, m); g <- colSums(S)                   # cluster sums of the scores with clustered data
  Vphi <- list(ML = info$inverse, MLR = info$inverse %*% B %*% info$inverse,
               MLF = if (is.null(m$cluster)) .info_inverse(B)$inverse)
  # the parameters at the boundary, and the free coordinate that a parameter equals (omega0 of an item whose other
  # group is coded 0 is that group's log variance)
  hp <- NULL; same <- stats::setNames(map$free, map$free)
  for (r in seq_len(nrow(face))) {
    j <- face$item[r]; q <- face$q[r]
    k0 <- pt$name[pt$block == "omega0" & pt$item %in% j]
    if (is.na(q)) { hp <- rbind(hp, data.frame(parameter = k0, item = m$items[j], moderator = NA_character_,
                                               value = NA_real_, verified = TRUE)); next }
    k1 <- pt$name[pt$block == "omega" & pt$item %in% j & pt$mod %in% q]
    both <- sum(face$item == j) == 2                    # both groups at 0: all cases of the item
    pars <- c(k1, if (both || face$other[r] != 0) k0)
    hp <- rbind(hp, data.frame(parameter = pars, item = m$items[j], moderator = if (both) NA_character_ else m$moderators[q],
                               value = if (both) NA_real_ else face$value[r], verified = TRUE))
    if (!both && face$other[r] == 0) same[k0] <- sprintf("lv[%s|%s=%s]", m$items[j], m$moderators[q], format(face$other[r]))
  }
  hp <- hp[!duplicated(hp$parameter), , drop = FALSE]; rownames(hp) <- NULL
  to_par <- function(V) {
    if (is.null(V)) return(NULL)
    F <- matrix(0, length(nm), length(nm), dimnames = list(nm, nm)); k <- names(same)
    F[k, k] <- V[same, same, drop = FALSE]; F
  }
  gg <- stats::setNames(numeric(length(nm)), nm); gg[names(same)] <- g[same]
  fit$coefficients <- th; fit$loglik <- ff$loglik; fit$gradient <- gg; fit$max_abs_grad <- max(abs(g))
  fit$adapt <- .mofia_adapt(th, m, fit$link, .mofia_nodes(fit$nq, m$D), NULL)
  fit$vcov <- list(exact = lapply(Vphi[c("ML", "MLR")], to_par), reduced = NULL, MLF = to_par(Vphi$MLF))
  fit$scaling <- c(exact = sum(diag(info$inverse %*% B)) / length(ff$phi), reduced = NA_real_)
  fit$npar_free <- length(ff$phi); fit$information <- "exact"; fit$newton_decrement <- ff$newton_decrement
  ev <- eigen(I, symmetric = TRUE, only.values = TRUE)$values
  fit$information_eigen <- c(min = min(ev), max = max(ev)); fit$information_eigen_scaled <- info$eigen
  fit$status <- "ok"; fit$converged <- TRUE; fit$se_note <- NULL
  fit$heywood <- unique(hp$item); fit$heywood_parameters <- hp
  fit$boundary <- list(face = cbind(face, item_name = m$items[face$item]), phi = ff$phi, vcov = Vphi,
                       loglik = ff$loglik)
  fit
}
