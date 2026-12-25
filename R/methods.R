# Methods for fitted models ----------------------------------------------------------

.info_choice <- function(object, information) {
  information <- match.arg(information, c("default", "reduced", "exact"))
  if (information == "default") object$information %||% "exact" else information
}

# names of the parameters with separation established by the data (no finite estimate; see mofia())
.separated_pars <- function(fit) unique(as.character(fit$separation$parameters %||% character(0)))

# standard errors from a covariance matrix: NA (not 0) where a variance is not positive
.se_from_vcov <- function(V) {
  d <- diag(V)
  ifelse(is.finite(d) & d > 0, sqrt(pmax(d, 0)), NA_real_)
}

#' Covariance matrix of the estimates
#'
#' @param object A fitted `mofia` object.
#' @param se `"MLR"` (robust sandwich, default), `"ML"` (inverse observed
#'   information) or `"MLF"` (outer product of the scores).
#' @param information `"default"` (the exact information), `"exact"` or
#'   `"reduced"` observed information; see [mofia()].
#' @param ... Not used.
#' @return A covariance matrix. An error is raised when it is not available
#'   (no standard errors computed, or an information matrix that is not
#'   positive definite). Rows and columns of parameters without a standard
#'   error (a residual variance at a verified boundary, or held at its value;
#'   see [mofia()], *Residual variances at zero*) are `NA`, and so are those
#'   of parameters with separation (`$separation`: no finite estimate, or not
#'   informed by the data), as in [summary.mofia()] and [confint.mofia()]; at
#'   a verified boundary only the exact information is available.
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession")
#' fit <- mofia(mofia_model(parabelief, items = ub, moderators = "Male"))
#' V <- vcov(fit)
#' sqrt(diag(V))
#' sqrt(diag(vcov(fit, se = "ML")))
#' @export
vcov.mofia <- function(object, se = c("MLR", "ML", "MLF"), information = c("default", "reduced", "exact"), ...) {
  se <- match.arg(se)
  if (is.null(object$vcov))
    stop("No standard errors available: ", object$se_note %||% "the model was fitted with compute_se = FALSE", ".", call. = FALSE)
  if (se == "MLF" && !is.null(object$model$cluster))
    stop("MLF standard errors assume independent cases; with clustered data, use se = \"MLR\".", call. = FALSE)
  info <- if (se == "MLF") "MLF" else .info_choice(object, information)
  V <- if (se == "MLF") object$vcov$MLF else object$vcov[[info]][[se]]
  if (is.null(V) && info == "reduced" && !is.null(object$boundary))
    stop("The reduced information is not computed for a fit at a verified boundary (see $heywood_parameters); ",
         "use the exact information.", call. = FALSE)
  if (is.null(V)) stop("The ", if (se == "MLF") "outer product of the scores" else paste(info, "information matrix"),
                       " is not positive definite; these standard errors are not available.", call. = FALSE)
  # no standard error for a parameter at a verified boundary, or held at its value (see mofia(), Heywood cases), nor for
  # one with separation (no finite estimate, or not informed), as in summary() and confint() (statistical audit, A5)
  k <- intersect(c(.no_se_pars(object), .separated_pars(object)), rownames(V))
  if (length(k)) { V[k, ] <- NA_real_; V[, k] <- NA_real_ }
  V
}

#' @export
coef.mofia <- function(object, ...) object$coefficients

#' @export
logLik.mofia <- function(object, ...)
  structure(object$loglik, df = object$npar, nobs = object$nobs, class = "logLik")

#' @export
nobs.mofia <- function(object, ...) object$nobs

#' @export
print.mofia <- function(x, digits = 3, ...) {
  m <- x$model; nc <- sum(m$cont)
  cat("Moderated factor model fitted by marginal maximum likelihood (MoFIA)\n")
  cat(sprintf("  %d item(s) (%s), %d factor(s)%s, moderators: %s\n", m$P,
              paste(c(if (m$P - nc) sprintf("%d categorical", m$P - nc), if (nc) sprintf("%d continuous", nc)), collapse = ", "),
              m$D - !is.null(m$rescor), if (!is.null(m$rescor)) " and a residual factor" else "",
              if (m$Q) paste(m$moderators, collapse = ", ") else "none"))
  cat(sprintf("  N = %d, %d parameters%s, %d^%d adaptive quadrature nodes%s\n", x$nobs, x$npar,
              if (m$P > nc) paste0(", ", x$link, " link") else "", x$nq, m$D,
              if (nc == m$P) " (exact for continuous items)"
              else if (!is.null(x$quadrature) && nrow(x$quadrature) >= 2) {
                q <- x$quadrature; k <- nrow(q)
                sprintf(" (check: logLik changes by %.1e with %d nodes)", q$logLik[k] - q$logLik[k - 1], q$nq[k])
              } else ""))
  if (any(m$par$block == "gap"))
    cat(sprintf("  Threshold spacing varies by moderator (%s) for %s.\n", m$threshold_spacing,
                paste(m$items[rowSums(m$spacing_mod) > 0], collapse = ", ")))
  cat(sprintf("  logLik = %.3f, AIC = %.2f, BIC = %.2f%s\n", x$loglik, stats::AIC(x), stats::BIC(x),
              if (!is.null(m$cluster)) sprintf(" (AIC and BIC ignore the clustering by %s)", m$cluster$name) else ""))
  status <- x$status %||% "ok"
  cat(sprintf("  %s%s\n", if (isTRUE(x$converged)) "Converged" else "NOT converged",
              if (status == "saddle") ": saddle point (information matrix not positive definite)"
              else if (status == "singular" && length(x$heywood))
                sprintf(": residual variance of %s practically 0 (Heywood case)", paste(x$heywood, collapse = ", "))
              else if (status == "singular") ": information matrix singular (model not identified by these data)"
              else if (is.finite(x$newton_decrement)) sprintf(" (Newton decrement %.1e)", x$newton_decrement) else ""))
  if (!is.null(x$separation)) {
    s <- x$separation; div <- s$parameters[s$role %in% "diverges"]; uninf <- s$parameters[s$role %in% "not_informed"]
    cat(sprintf("  Separation (see $separation): %s\n",
                paste(c(if (length(div)) sprintf("no finite estimate: %s", paste(div, collapse = ", ")),
                        if (length(uninf)) sprintf("not informed by the data: %s", paste(uninf, collapse = ", "))),
                      collapse = "; ")))
  }
  if (!is.null(x$extreme_estimates))
    cat(sprintf("  Extreme estimates (possibly diverging; see $extreme_estimates): %s\n",
                paste(x$extreme_estimates$parameters, collapse = "; ")))
  if (!is.null(x$large_shift))
    cat(sprintf("  Large threshold shift (possibly diverging; see $large_shift): %s\n",
                paste(x$large_shift$parameters, collapse = "; ")))
  if (length(x$heywood) && identical(status, "ok"))
    cat("  ", .heywood_note(x, paste(.heywood_pars(x), collapse = ", ")), "\n", sep = "")
  if (!is.null(x$rescor)) .print_rescor(x$rescor, digits)
  thr <- x$threads                   # a slow serial fit on a build with OpenMP: say how to use more threads
  if (isTRUE(x$time > .slow_fit) && isTRUE(unname(thr["used"]) == 1) && isTRUE(unname(thr["openmp"]) > 1))
    cat(sprintf("  Fitting took %.0f s on 1 thread; threads = %d in mofia() or options(mofia.threads = %d) can speed it up.\n",
                x$time, thr[["openmp"]], thr[["openmp"]]))
  invisible(x)
}

.slow_fit <- 30                      # seconds after which print() suggests more threads

.print_rescor <- function(r, digits = 3) {
  cat(sprintf("  Residual correlation of %s and %s (declared sign %s): rho = %s\n", r$items[1], r$items[2],
              if (r$sign > 0) "+" else "-", formatC(r$rho, digits = digits, format = "f")))
  if (r$status == "boundary")
    cat("    Estimate at the lower bound in the declared direction. The data may support little dependence in this\n",
        "    direction, or the sign may be reversed.\n", sep = "")
  if (r$status == "boundary_unverified")
    cat("    The residual-factor variance is at its bound 0, but the fit is not a verified maximum (not converged, no\n",
        "    positive definite information, or fitted with compute_se = FALSE, which skips that check); the estimate\n",
        "    is not interpretable, and its precision was not assessed.\n", sep = "")
  if (r$status == "unverified")
    cat("    A residual variance of a pair member is practically 0, so the fit is not a verified maximum (see\n",
        "    ?mofia_rescor); the estimate is not interpretable.\n", sep = "")
  if (isTRUE(r$poorly_determined))
    cat(sprintf("    rho is poorly determined by these data, for example because the other items on %s relate weakly to it.\n", r$factor))
  if (r$status == "interior" && is.na(r$poorly_determined))
    cat(if (isFALSE(r$verified))
          paste0("    Its precision was not assessed: the fit is not a verified maximum (not converged, no positive\n",
                 "    definite information, or fitted with compute_se = FALSE).\n")
        else "    Its precision was not assessed (no standard errors).\n")
}

#' Summarize a fitted moderated factor model
#'
#' Parameter estimates with standard errors, z statistics and p-values,
#' grouped by parameter type.
#'
#' @param object A fitted `mofia` object.
#' @param se Standard-error type: `"MLR"` (default), `"ML"` or `"MLF"`.
#' @param information `"default"` (exact), `"reduced"` or `"exact"`; see [mofia()].
#' @param ... Not used.
#' @return An object of class `summary.mofia`; its `coefficients` element is a
#'   data frame with columns `estimate`, `se`, `z`, `p` and `type`. Standard
#'   errors that are not available (no positive-definite information matrix, or
#'   a non-positive variance) are `NA`, as are their z statistics and p-values.
#'   The baseline log variances (`omega0`, `delta0`) keep their standard errors
#'   but have no z statistic or p-value: their z tests would test a variance of
#'   1, which depends on the scale of the item or factor. Parameters with
#'   separation (`$separation` of the fit, see [mofia_model()]) have no finite
#'   estimate (role `"diverges"`) or are not informed by the data (role
#'   `"not_informed"`); their standard errors, z statistics and p-values are
#'   `NA` (the robust standard error of such a parameter can be small and its z
#'   statistic large, although the data do not determine it).
#'
#'   With a continuous moderator, Wald tests of loading moderation (`lambda1`)
#'   and factor-variance moderation (`delta`) can reject a true null
#'   hypothesis too often in samples of a few hundred, while a
#'   likelihood-ratio test of the same effects comes much closer to its
#'   nominal level. For these effects, prefer likelihood-ratio tests
#'   ([anova.mofia()], [mofia_lrt()], [mofia_invariance()]) in such samples.
#'   The vignette reports a simulation.
#'   With a residual correlation, its row is the correlation \eqn{\rho}
#'   (`rho[item1,item2]`, type `"rescor"`, without standard error, z or p; see
#'   [mofia_rescor()]); the variance of the residual factor stays in [coef()].
#'
#'   With a residual variance at a verified boundary (a Heywood case; see
#'   [mofia()], *Residual variances at zero*), the parameters at the boundary
#'   are shown by their limits on the log scale (`-Inf` or `Inf`, `NA` for an
#'   effect of an item at 0 in both groups; [coef()] holds a computational
#'   convention instead), without standard error, z or p; the other standard
#'   errors are conditional on the boundary. When the other group of a
#'   two-valued moderator is not coded 0, its residual variance is no parameter
#'   of the model and is added as a row named `lv[item|moderator=value]` (type
#'   `"lv_group"`, its log variance, with a standard error, without z or p).
#'
#'   The rows of the table keep the parameter names of [coef()], which
#'   [mofia_wald()], [mofia_drop()] and [mofia_score_test()] take. `print()`
#'   labels them as lavaan does: `Aliens|t1` for a threshold, `UB =~ Aliens`
#'   for a loading, `Aliens ~ Male` for threshold/intercept moderation (DIF),
#'   `UB ~ Age` for factor-mean moderation, a dot for the residual of a
#'   continuous item (`.y1`), and `UB ~~ F2` for a factor correlation. It shows
#'   the baseline variances on the variance scale (exp of `omega0` and
#'   `delta0`, with delta-method standard errors); their moderation stays on
#'   the log scale, as in the model.
#'
#'   With moderated threshold spacing, `beta` describes the common location
#'   shift. A positive coefficient lowers the mean of the item's cutpoints.
#'   Each `gap[item,k,moderator]` describes the spacing between thresholds
#'   `k - 1` and `k`. For example, `Aliens|t2-t1 ~ Age` gives the change in
#'   the first spacing per unit of Age on the design scale. Under loglinear
#'   spacing, `log(Aliens|t2-t1) ~ Age` gives the change in its log. Exponentiate
#'   this coefficient to obtain the spacing ratio per unit of Age.
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession")
#' fit <- mofia(mofia_model(parabelief, items = ub, moderators = "Male"))
#' summary(fit)
#' s <- summary(fit, se = "ML")
#' head(s$coefficients)
#' @export
summary.mofia <- function(object, se = c("MLR", "ML", "MLF"), information = c("default", "reduced", "exact"), ...) {
  se <- match.arg(se)
  if (se == "MLF" && !is.null(object$model$cluster))
    stop("MLF standard errors assume independent cases; with clustered data, use se = \"MLR\".", call. = FALSE)
  th <- object$coefficients
  V <- if (is.null(object$vcov)) NULL else tryCatch(vcov(object, se, information), error = function(e) NULL)
  s <- if (is.null(V)) rep(NA_real_, length(th)) else .se_from_vcov(V)
  s[object$model$par$block == "psi"] <- NA_real_     # no Wald inference on a variance at its bound (see mofia_rescor())
  s[names(th) %in% .separated_pars(object)] <- NA_real_   # no finite estimate: its standard error is not meaningful
  z <- th / s
  z[object$model$par$block %in% c("omega0", "delta0")] <- NA_real_   # H0: variance = 1 depends on the scale
  tab <- data.frame(estimate = th, se = s, z = z, p = 2 * stats::pnorm(-abs(z)),
                    type = object$model$par$block, row.names = names(th), stringsAsFactors = FALSE)
  k <- which(tab$type == "psi")
  if (length(k)) {                                   # report the residual correlation, not its factor's variance
    r <- object[["rescor"]] %||% .rescor_result(object)
    rn <- rownames(tab); rn[k] <- sprintf("rho[%s,%s]", r$items[1], r$items[2]); rownames(tab) <- rn
    tab$estimate[k] <- r$rho; tab$type[k] <- "rescor"
  }
  # a verified boundary (see mofia(), Heywood cases): the residual-variance parameters at it are shown by their limits
  # (-Inf: variance 0; coef() holds a computational convention), and the other group's variance, when it is not a
  # parameter, as a derived row (type "lv_group", its log variance)
  lim <- .boundary_limits(object)
  if (length(lim)) tab$estimate[match(names(lim), rownames(tab))] <- unname(lim)
  bg <- .boundary_groups(object, se)
  if (!is.null(bg))
    tab <- rbind(tab, data.frame(estimate = bg$estimate, se = bg$se, z = NA_real_, p = NA_real_, type = "lv_group",
                                 row.names = bg$name, stringsAsFactors = FALSE))
  structure(list(coefficients = tab, fit = object, se_type = se, boundary_rows = bg,
                 information = if (se == "MLF") NA else .info_choice(object, information)),
            class = "summary.mofia")
}

#' @rdname summary.mofia
#' @param x A `summary.mofia` object.
#' @param digits Decimal places of estimates, standard errors and z statistics.
#' @export
print.summary.mofia <- function(x, digits = 3, ...) {
  print(x$fit)
  cl <- x$fit$model$cluster
  cat(sprintf("\nStandard errors: %s%s%s\n", x$se_type,
              if (!is.na(x$information)) sprintf(" (%s information)", x$information) else "",
              if (is.null(cl)) ""
              else if (x$se_type == "MLR") sprintf(", cluster-robust (%d clusters of %s)", cl$G, cl$name)
              else sprintf("; they ignore the clustering by %s", cl$name)))
  if (!is.null(x$fit$scaling) && !is.na(x$information))
    cat(sprintf("Robust scaling correction factor: %.4f\n", x$fit$scaling[[x$information]]))
  if (!is.null(x$fit$vcov) && !isTRUE(x$fit$converged))
    cat("WARNING: the fit has not converged. Estimates and standard errors refer to an unfinished solution;",
        "do not use them for inference.\n")
  sep <- .separated_pars(x$fit)
  if (is.null(x$fit$vcov)) cat("Standard errors not available: ", x$fit$se_note %||% "fitted with compute_se = FALSE", ".\n", sep = "")
  else if (anyNA(x$coefficients$se[!x$coefficients$type %in% c("rescor", "lv_group") &
                                   !rownames(x$coefficients) %in% c(sep, .no_se_pars(x$fit))]))
    cat("Some standard errors are not available (non-positive variance estimates).\n")
  if (length(sep)) {
    s <- x$fit$separation
    div <- s$parameters[s$role %in% "diverges"]; uninf <- s$parameters[s$role %in% "not_informed"]
    cat("Separation: ", paste(c(if (length(div)) paste0(paste(div, collapse = ", "),
                                                           if (length(div) == 1) " has" else " have",
                                                           " no finite estimate (diverging)"),
                                if (length(uninf)) paste0(paste(uninf, collapse = ", "),
                                                          if (length(uninf) == 1) " is" else " are",
                                                          " not informed by the data")),
                              collapse = "; "),
        "; no standard errors, z or p are shown for them.\n", sep = "")
  }
  # one block per parameter type, laid out as in lavaan; the baseline log variances (omega0, delta0) are shown
  # together as variances
  groups <- list(tau = "Thresholds", nu0 = "Intercepts", lambda0 = "Loadings (baseline)",
                 lambda1 = "Loading moderation", beta = "Threshold/intercept moderation (DIF)",
                 gap = "Threshold spacing moderation (linear)",
                 var0 = "Variances (baseline)", omega = "Residual-variance moderation (log scale)",
                 gamma = "Factor-mean moderation", delta = "Factor-variance moderation (log scale)",
                 r0 = "Factor correlations (baseline)",
                 r1 = "Factor-correlation moderation")      # rescor: the residual correlation is shown in the header
  if (identical(x$fit$model$cov_param, "linear")) { groups$r0 <- "Factor covariances (baseline)"; groups$r1 <- "Factor-covariance moderation" }
  if (identical(x$fit$model$cov_param, "fisherz")) { groups$r0 <- "Factor correlations (baseline, Fisher z)"; groups$r1 <- "Factor-correlation moderation (Fisher z)" }
  tab <- x$coefficients; m <- x$fit$model
  if (any(tab$type == "gap")) {
    groups$tau <- "Thresholds (baseline)"
    groups$beta <- "Threshold location/intercept moderation (DIF)"
    if (identical(m$threshold_spacing, "loglinear")) groups$gap <- "Threshold spacing moderation (log scale)"
    if (length(sp <- .spacing_only_items(m)))
      cat("Invariant loading and average threshold, moderated spacing (e.g. anchors in mofia_invariance()): ",
          paste(sp, collapse = ", "), "\n", sep = "")
  }
  i <- match(rownames(tab), m$par$name)              # NA: the residual correlation, a derived row
  lab <- .par_labels(m$par, m)[i, , drop = FALSE]
  d <- match(rownames(tab), x$boundary_rows$name); k <- !is.na(d)   # derived rows: a group's variance (boundary)
  lab$head[k] <- NA_character_; lab$row[k] <- x$boundary_rows$label[d[k]]
  grp <- ifelse(tab$type %in% c("omega0", "delta0", "lv_group"), "var0", tab$type)
  blocks <- list()
  for (b in names(groups)) {
    s <- which(grp == b & (!is.na(i) | k)); if (!length(s)) next
    h <- lab$head[s]; s <- s[order(match(h, unique(h)))]          # rows of the same group line together
    est <- tab$estimate[s]; se <- tab$se[s]
    if (b == "var0") { est <- exp(est); se <- est * se }         # delta method
    cols <- data.frame(estimate = formatC(est, digits = digits, format = "f"),
                       se = formatC(se, digits = digits, format = "f"), stringsAsFactors = FALSE)
    if (b == "var0") { cols$z <- ""; cols$p <- "" }               # see ?summary.mofia
    else { cols$z <- formatC(tab$z[s], digits = digits, format = "f"); cols$p <- format.pval(tab$p[s], digits = 2, eps = 1e-4) }
    blocks[[b]] <- list(title = groups[[b]], head = lab$head[s], row = lab$row[s], cols = cols)
  }
  if (length(blocks)) {                              # the columns of all blocks line up
    w <- max(unlist(lapply(blocks, function(bl) nchar(bl$row, type = "width")))) + 4
    cw <- .col_widths(lapply(blocks, `[[`, "cols"))
    for (bl in blocks) {
      cat(sprintf("\n%s:\n", bl$title))
      .print_rows(bl$row, bl$cols, head = bl$head, indent = "    ", w = w, cw = cw)
    }
  }
  if (!is.null(blocks$gap)) {
    cat("\nA positive threshold location effect lowers the mean cutpoint. Spacing effects preserve that mean.\n")
    if (identical(m$threshold_spacing, "loglinear"))
      cat("Exponentiate a log spacing coefficient for the spacing ratio per unit of the moderator.\n")
  }
  if (!is.null(blocks$var0))
    cat("\nVariances (baseline) are exp(omega0) and exp(delta0) of coef(), with delta-method standard errors.",
        "They have no z test: a test of variance = 1 depends on the scale.\n", sep = "\n")
  if (!is.null(x$boundary_rows))
    cat(sprintf(paste0("%s %s a group's residual variance (not a parameter of the model): the other group's is 0 (a ",
                       "verified boundary).\n"), paste(sprintf("'%s'", x$boundary_rows$label), collapse = ", "),
                if (nrow(x$boundary_rows) == 1) "is" else "are"))
  if (identical(m$cov_param, "fisherz") && any(tab$type %in% c("r0", "r1")))
    cat("\nFactor correlations are on the Fisher-z scale: correlation = tanh(baseline + sum of effect * moderator).\n")
  hp <- .heywood_pars(x$fit)
  if (length(hp)) {
    inl <- .par_labels(m$par, m)$inline
    pl <- paste(sprintf("%s (%s)", inl[match(hp, m$par$name)], hp), collapse = ", ")
    held <- x$fit$se_conditional
    cat("\n", .heywood_note(x$fit, pl, held), "\n", sep = "")
  }
  invisible(x)
}

# The Heywood note of print() and summary(): 'pl' the boundary parameters as listed, 'held' those without a standard
# error on the unverified path (.mofia_se)
.heywood_note <- function(fit, pl, held = fit$se_conditional) {
  where <- paste(.heywood_label(fit), collapse = ", ")
  if (.heywood_verified(fit))
    sprintf(paste0("Heywood case: the residual variance of %s is 0 at the maximum (a boundary, verified by the ",
                   "likelihood at 0). %s %s no standard error, test or interval (log-scale estimates -Inf or Inf: ",
                   "the variance is 0); the other standard errors are conditional on the boundary."),
            where, pl, if (nrow(fit$heywood_parameters) == 1) "has" else "have")
  else if (length(held))
    sprintf(paste0("Heywood case: the residual variance of %s is practically 0 (possibly at the boundary, not verified ",
                   "for this model), and its information is numerically unstable: %s %s no standard error, and the ",
                   "other standard errors are conditional on it held at its value."),
            where, pl, if (length(held) == 1) "has" else "have")
  else
    sprintf(paste0("Heywood case: the residual variance of %s is practically 0 (possibly at the boundary, not verified ",
                   "for this model); the standard errors, z and p of %s may not be valid."), where, pl)
}

# ---- lavaan-style labels and aligned tables for printing ------------------------------------------------

# Labels of the parameters in a parameter table (model$par, or that of a model with added score-test
# candidates): `head` is the line a row is grouped under ("UB =~", "Aliens ~"; NA: none), `row` the row label
# under it, and `inline` the label on one line ("Aliens ~ Male", "UB =~ Aliens x Age").
.par_labels <- function(pt, model) {
  out <- lapply(seq_len(nrow(pt)), function(r)
    .par_label(pt$block[r], pt$item[r], pt$factor[r], pt$pair[r], pt$k[r],
               if (is.na(pt$mod[r])) NA_character_ else model$moderators[pt$mod[r]], model, pt$name[r]))
  data.frame(head = vapply(out, `[`, "", 1), row = vapply(out, `[`, "", 2), inline = vapply(out, `[`, "", 3),
             stringsAsFactors = FALSE)
}

# one label; `m` is a moderator or, for a group of effects, several joined by " + "
.par_label <- function(block, j, d, p, k, m, model, name) {
  it <- if (!is.na(j)) model$items[j]; fa <- if (!is.na(d)) model$factors[d]
  pair <- if (!is.na(p)) sprintf("%s ~~ %s", model$factors[model$pairs[p, 1]], model$factors[model$pairs[p, 2]])
  mx <- if (!is.na(m) && grepl(" + ", m, fixed = TRUE)) sprintf("(%s)", m) else m
  switch(block,
         tau     = c(NA, sprintf("%s|t%d", it, k), sprintf("%s|t%d", it, k)),
         nu0     = c(NA, paste0(".", it), paste0(".", it)),
         lambda0 = c(sprintf("%s =~", fa), it, sprintf("%s =~ %s", fa, it)),
         lambda1 = c(sprintf("%s =~ %s", fa, it), m, sprintf("%s =~ %s x %s", fa, it, mx)),
         beta    = c(sprintf("%s ~", it), m, sprintf("%s ~ %s", it, m)),
         gap     = {
           label <- sprintf("%s|t%d-t%d", it, k, k - 1L)
           if (identical(model$threshold_spacing, "loglinear")) label <- sprintf("log(%s)", label)
           c(paste(label, "~"), m, paste(label, "~", m))
         },
         omega0  = c(NA, paste0(".", it), sprintf("var(.%s)", it)),
         omega   = c(sprintf(".%s ~", it), m, sprintf("log var(.%s) ~ %s", it, m)),
         gamma   = c(sprintf("%s ~", fa), m, sprintf("%s ~ %s", fa, m)),
         delta0  = c(NA, fa, sprintf("var(%s)", fa)),
         delta   = c(sprintf("%s ~", fa), m, sprintf("log var(%s) ~ %s", fa, m)),
         r0      = c(NA, pair, pair),
         r1      = c(pair, m, sprintf("%s x %s", pair, mx)),
         c(NA, name, name))
}

# widths of the columns of one or more tables of formatted strings (with the same columns)
.col_widths <- function(tabs) {
  if (is.data.frame(tabs)) tabs <- list(tabs)
  nm <- names(tabs[[1]])
  vapply(nm, function(cn) max(nchar(cn), unlist(lapply(tabs, function(t) nchar(as.character(t[[cn]])))), na.rm = TRUE), 1)
}

# Rows of a table, lavaan style: labels left-aligned and indented, columns right-aligned. A group line
# (`head`, NA for none) is printed before the first row of each run of the same group.
.print_rows <- function(row, cols, head = rep(NA_character_, length(row)), indent = "", w = NULL,
                        cw = .col_widths(cols)) {
  if (is.null(w)) w <- max(0, nchar(paste0(indent, row), type = "width"))
  line <- function(lab, v)
    cat(format(lab, width = w), " ", paste(mapply(function(s, n) formatC(s, width = n), v, cw), collapse = " "),
        "\n", sep = "")
  line("", names(cols))
  prev <- NA_character_
  for (r in seq_along(row)) {
    if (!is.na(head[r]) && !identical(head[r], prev)) cat("  ", head[r], "\n", sep = "")
    prev <- head[r]
    line(paste0(indent, row[r]), unlist(cols[r, , drop = TRUE]))
  }
}

#' Compare nested moderated factor models
#'
#' Likelihood-ratio tests between fitted models, by default with the
#' Satorra-Bentler (2001) scaling correction for the robust (MLR) estimator.
#' Models are sorted by their number of parameters and compared in sequence.
#'
#' @param object,... Fitted `mofia` objects (at least two).
#' @param scaled Use the scaled difference test? If `FALSE`, the ordinary
#'   likelihood-ratio test is reported.
#' @param information `"default"` (exact), `"reduced"` or `"exact"` information
#'   for the scaling factors; see [mofia()].
#' @param check_nested Stop if, for a pair of consecutive models, the smaller
#'   one is not verified as nested in the larger one (parameter names,
#'   identification, markers and loading pattern; see [mofia_lrt()])? Set to
#'   `FALSE` only for models that are nested in a way the check cannot show
#'   (e.g. marker vs variance identification); such pairs are then compared
#'   with a warning.
#' @return A data frame of class `anova` with one row per model.
#' @details All models must be fitted to the same cases and item responses
#'   with the same link and must have converged; see [mofia_lrt()]. Nesting is
#'   checked as in [mofia_lrt()]: every parameter of the smaller model must also
#'   be in the larger one, with the same identification, markers and every
#'   loading of the smaller model also in the larger one; otherwise the
#'   comparison stops (see `check_nested`). The test is only valid for truly
#'   nested models. A pair whose larger model has a clearly lower
#'   log-likelihood gets no test and a warning. With clustered data (`cluster`
#'   in [mofia_model()]), AIC and BIC treat the cases as independent, and BIC
#'   uses the number of cases as its sample size; a note says so.
#'   The scaling of the scaled test (column `Scaling`, `cd` of [mofia_lrt()])
#'   can be small or negative when the restricted model fits much worse (far
#'   from the null hypothesis): the scaled statistic is then inflated, or it
#'   is negative with a p-value of `NA`. The heading then gives the unscaled
#'   likelihood-ratio test of that pair (when the scaling is not positive or
#'   below half of the smaller of the two models' scaling factors, a heuristic
#'   threshold). [mofia_lrt()] with `sb2010 = TRUE` gives a strictly positive
#'   scaled alternative (see there for when it is reliable). With the residual
#'   correlation at its bound in one of a pair's models only, that pair's row is
#'   the Satorra-Bentler (2010) test, with a note in the heading (see
#'   [mofia_lrt()]).
#' @references
#' Satorra, A., & Bentler, P. M. (2001). A scaled difference chi-square test
#' statistic for moment structure analysis. *Psychometrika, 66*, 507--514.
#' \doi{10.1007/BF02296192}
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession")
#' scalar <- mofia(mofia_model(parabelief, items = ub, moderators = "Male"))
#' dif <- mofia(mofia_model(parabelief, items = ub, moderators = "Male",
#'                          threshold_moderation = "DevilPossession"))
#' anova(scalar, dif)
#' anova(scalar, dif, scaled = FALSE)
#' @export
anova.mofia <- function(object, ..., scaled = TRUE, information = c("default", "reduced", "exact"),
                        check_nested = TRUE) {
  fits <- c(list(object), list(...))
  nm <- vapply(as.list(substitute(list(object, ...)))[-1], function(e) paste(deparse(e), collapse = ""), "")
  if (length(fits) < 2) stop("Give at least two fitted models.")
  if (!all(vapply(fits, inherits, TRUE, "mofia"))) stop("All models must be fitted 'mofia' objects.")
  ord <- order(vapply(fits, `[[`, 1, "npar")); fits <- fits[ord]; nm <- nm[ord]
  if (anyDuplicated(vapply(fits, `[[`, 1, "npar"))) stop("Two models have the same number of parameters; they cannot be nested.")
  n <- length(fits)
  out <- data.frame(npar = vapply(fits, `[[`, 1, "npar"), logLik = vapply(fits, `[[`, 1, "loglik"),
                    AIC = vapply(fits, stats::AIC, 1), BIC = vapply(fits, stats::BIC, 1),
                    Chisq = NA_real_, Df = NA_real_, Scaling = NA_real_, `Pr(>Chisq)` = NA_real_,
                    row.names = nm, check.names = FALSE)
  notes <- character(0); used10 <- FALSE
  clustered <- any(vapply(fits, function(f) !is.null(f$model$cluster), TRUE))
  # the per-test warning of mofia_lrt() is suppressed below, so it is given here once, and kept in the notes
  if (!scaled && clustered) {
    msg <- "The unscaled likelihood ratio tests assume independent cases; with clustered data, use scaled = TRUE."
    warning(msg, call. = FALSE); notes <- c(notes, paste0("Note: ", msg, "\n"))
  }
  for (i in seq_len(n)[-1]) {
    .lrt_check(fits[[i - 1]], fits[[i]], nm[c(i - 1, i)], warn_separation = c(i == 2, TRUE))   # once per model
    .nest_stop(.nest_why(fits[[i - 1]], fits[[i]]), nm[c(i - 1, i)], check_nested)   # names and structure (audit A2)
    LR <- -2 * (fits[[i - 1]]$loglik - fits[[i]]$loglik)
    if (LR < -0.01) {
      warning(sprintf("'%s' has a lower log-likelihood than the smaller model '%s' (LR = %.3f): not nested, or a fit did not reach its maximum; no test.",
                      nm[i], nm[i - 1], LR), call. = FALSE)
      next
    }
    # its checks ran above with the models' names; mofia_lrt() would repeat their warnings as 'fit0' and 'fit1'
    tst <- suppressWarnings(mofia_lrt(fits[[i - 1]], fits[[i]], scaled = scaled, information = information,
                                      check_nested = FALSE))
    out$Chisq[i] <- tst$statistic; out$Df[i] <- tst$df; out$`Pr(>Chisq)`[i] <- tst$p_value
    bt <- .boundary_text(fits[[i - 1]], fits[[i]], nm[c(i - 1, i)])         # residual variances at a verified boundary
    if (!is.null(bt)) notes <- c(notes, sprintf("Note ('%s' vs '%s'): %s\n", nm[i - 1], nm[i], bt))
    if (scaled) {
      out$Scaling[i] <- tst$cd
      note <- if (is.null(tst$reason)) .cd_note(tst$LR, tst$df, tst$c0, tst$c1, tst$cd,
                                                clustered = !is.null(fits[[i]]$model$cluster),
                                                sb2010 = !isFALSE(attr(tst, "sb2010_available")))
      if (!is.null(note)) notes <- c(notes, sprintf("Note ('%s' vs '%s'): %s.\n", nm[i - 1], nm[i], note))
      ro <- attr(tst, "rescor_one")       # residual correlation at its bound in one model only: SB2010 (audit A1)
      if (!is.null(ro)) {
        used10 <- TRUE
        notes <- c(notes, sprintf("Note ('%s' vs '%s'): %s\n", nm[i - 1], nm[i],
                                  .rescor_one_note(nm[i - 2 + match(ro$at, c("fit0", "fit1"))], ro$available, ro$why)))
      }
    }
  }
  if (!scaled) out$Scaling <- NULL
  if (clustered)
    notes <- c(notes, paste("Note: AIC and BIC ignore the clustering: they treat the cases as independent, and BIC",
                            "uses the number of cases as its sample size.\n"))
  bnd <- nm[vapply(fits, function(f) length(f$at_bound) > 0, TRUE)]
  structure(out, heading = c(if (scaled) sprintf("Scaled likelihood-ratio tests (Satorra-Bentler 2001, MLR%s)\n",
                                                 if (used10) "; 2010 where noted" else "")
                             else "Likelihood-ratio tests\n", notes,
                             if (length(bnd)) paste0("Residual-correlation variance at its bound 0 in: ", paste(bnd, collapse = ", "),
                                                     " (a data-selected event; see ?mofia_lrt)\n")),
            class = c("anova", "data.frame"))
}

#' Residual correlation of a fitted model
#'
#' The residual correlation between two items modelled with `rescor` in
#' [mofia_model()]: the correlation of the items' residuals (latent-response
#' residuals for categorical items), conditional on the substantive factors and
#' moderators, with the residual factor integrated out,
#' \eqn{\rho = s\,\psi/(v + \psi)} (\eqn{v = 1} for two continuous items,
#' otherwise the variance of the link's error). For a continuous item it does
#' not depend on the item's units, and it is constant across moderator values
#' also when the item's residual variance is moderated.
#'
#' Only the estimate is reported, without a standard error, test or interval:
#' near 0 a Wald standard error is misleading (an interval on the log-variance
#' scale undercovers and never contains 0), and the residual correlation is part
#' of the model definition rather than a hypothesis tested by the model. If the
#' pair was chosen from the same data (for example from residual correlations),
#' later inference treats that choice as fixed. \eqn{\rho} is the model's
#' latent-response residual correlation, not an observed-minus-implied
#' (descriptive) residual correlation.
#'
#' @param fit A fitted `mofia` object with a residual correlation.
#' @return A one-row data frame with `item1`, `item2`, `factor`, `sign`, `rho`,
#'   `status` and `poorly_determined`. `status` is `"interior"`, `"boundary"`
#'   (the variance of the residual factor is at its bound 0, so that
#'   \eqn{\hat\rho = 0}, at a verified constrained maximum),
#'   `"boundary_unverified"` (at the bound, but the fit has not converged, was
#'   fitted with `compute_se = FALSE`, or has no positive definite information; such a
#'   point can be a saddle, and [mofia_lrt()] and [anova()] refuse it) or
#'   `"unverified"` (inside the bound, but the total residual variance of a
#'   continuous member of the pair is practically 0). At such a variance the
#'   member's loading on the residual factor is practically 0 too, so the fit
#'   can stop where the log-likelihood still rises with that variance and
#'   \eqn{\psi} together; [mofia()] then refits from interior starting values
#'   and keeps the higher fit (when the variance is practically 0 for all cases
#'   or a group, or a small joint step of it and \eqn{\psi} raises the
#'   likelihood; isolated cases near 0 where the step does not trigger no
#'   refit), and if the member is still there, the fit is not
#'   a verified maximum (`converged = FALSE`; status `"unverified"`, or
#'   `"boundary_unverified"` at the bound) and [mofia_lrt()] and [anova()]
#'   refuse it. At a verified bound the data show no
#'   dependence in the declared direction: there may be little dependence, the
#'   sign may be reversed, or a small positive dependence may end there by
#'   sampling variation. `poorly_determined` is `TRUE` when the estimate's
#'   internal standard error exceeds 0.10, and `NA` when it was not assessed: no
#'   standard errors, or a fit that is not a verified maximum (not converged,
#'   no positive definite information, or `compute_se = FALSE`; this includes
#'   the statuses `"boundary_unverified"` and `"unverified"`, and an unfinished
#'   fit with status `"interior"`). The internal standard error is attached as
#'   attribute `"se"` (for checks, not for inference).
#' @seealso [mofia_model()] (section *Residual correlation*)
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession",
#'         "Sorcery", "HauntedPlaces")
#' m <- mofia_model(parabelief, items = ub,
#'                  rescor = list(items = c("Sorcery", "DevilPossession"), sign = 1))
#' \donttest{
#' # a fit with a residual correlation takes several times as long as one without
#' fit <- mofia(m)
#' mofia_rescor(fit)
#' }
#' @export
mofia_rescor <- function(fit) {
  if (!inherits(fit, "mofia")) stop("'fit' must be a fitted mofia object.")
  r <- fit$rescor
  if (is.null(r)) stop("The model has no residual correlation (see 'rescor' in mofia_model()).", call. = FALSE)
  out <- data.frame(item1 = r$items[1], item2 = r$items[2], factor = r$factor, sign = r$sign, rho = r$rho,
                    status = r$status, poorly_determined = r$poorly_determined, stringsAsFactors = FALSE)
  attr(out, "se") <- r$se
  out
}
