# Methods for fitted models ----------------------------------------------------------

.info_choice <- function(object, information) {
  information <- match.arg(information, c("default", "reduced", "exact"))
  if (information == "default") object$information %||% "exact" else information
}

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
#'   positive definite).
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
  info <- if (se == "MLF") "MLF" else .info_choice(object, information)
  V <- if (se == "MLF") object$vcov$MLF else object$vcov[[info]][[se]]
  if (is.null(V)) stop("The ", if (se == "MLF") "outer product of the scores" else paste(info, "information matrix"),
                       " is not positive definite; these standard errors are not available.", call. = FALSE)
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
  cat(sprintf("  logLik = %.3f, AIC = %.2f, BIC = %.2f\n", x$loglik, stats::AIC(x), stats::BIC(x)))
  status <- x$status %||% "ok"
  cat(sprintf("  %s%s\n", if (isTRUE(x$converged)) "Converged" else "NOT converged",
              if (status == "saddle") ": saddle point (information matrix not positive definite)"
              else if (status == "singular" && length(x$heywood))
                sprintf(": residual variance of %s practically 0 (Heywood case)", paste(x$heywood, collapse = ", "))
              else if (status == "singular") ": information matrix singular (model not identified by these data)"
              else if (is.finite(x$newton_decrement)) sprintf(" (Newton decrement %.1e)", x$newton_decrement) else ""))
  if (!is.null(x$separation))
    cat(sprintf("  Separation (no finite estimate; see $separation): %s\n",
                paste(unique(x$separation$parameters), collapse = "; ")))
  if (!is.null(x$large_shift))
    cat(sprintf("  Large threshold shift (possibly diverging; see $large_shift): %s\n",
                paste(x$large_shift$parameters, collapse = "; ")))
  if (length(x$heywood) && identical(status, "ok"))
    cat(sprintf("  Heywood case: residual variance of %s practically 0 (a boundary); the standard errors of %s are not valid\n",
                paste(.heywood_label(x), collapse = ", "), paste(.heywood_pars(x), collapse = ", ")))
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
    cat("    The residual-factor variance is at its bound 0, but the fit is not a verified maximum (not converged, or\n",
        "    no positive definite information); the estimate is not interpretable.\n", sep = "")
  if (isTRUE(r$poorly_determined))
    cat(sprintf("    rho is poorly determined by these data, for example because the other items on %s relate weakly to it.\n", r$factor))
  if (r$status == "interior" && is.na(r$poorly_determined))
    cat("    Its precision was not assessed (no standard errors).\n")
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
#'   1, which depends on the scale of the item or factor.
#'   With a residual correlation, its row is the correlation \eqn{\rho}
#'   (`rho[item1,item2]`, type `"rescor"`, without standard error, z or p; see
#'   [mofia_rescor()]); the variance of the residual factor stays in [coef()].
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
  th <- object$coefficients
  V <- if (is.null(object$vcov)) NULL else tryCatch(vcov(object, se, information), error = function(e) NULL)
  s <- if (is.null(V)) rep(NA_real_, length(th)) else .se_from_vcov(V)
  s[object$model$par$block == "psi"] <- NA_real_     # no Wald inference on a variance at its bound (see mofia_rescor())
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
  structure(list(coefficients = tab, fit = object, se_type = se,
                 information = if (se == "MLF") NA else .info_choice(object, information)),
            class = "summary.mofia")
}

#' @export
print.summary.mofia <- function(x, digits = 3, ...) {
  print(x$fit)
  cat(sprintf("\nStandard errors: %s%s\n", x$se_type,
              if (!is.na(x$information)) sprintf(" (%s information)", x$information) else ""))
  if (!is.null(x$fit$scaling) && !is.na(x$information))
    cat(sprintf("Robust scaling correction factor: %.4f\n", x$fit$scaling[[x$information]]))
  if (!is.null(x$fit$vcov) && !isTRUE(x$fit$converged))
    cat("WARNING: the fit has not converged. Estimates and standard errors refer to an unfinished solution;",
        "do not use them for inference.\n")
  if (is.null(x$fit$vcov)) cat("Standard errors not available: ", x$fit$se_note %||% "fitted with compute_se = FALSE", ".\n", sep = "")
  else if (anyNA(x$coefficients$se[x$coefficients$type != "rescor"]))
    cat("Some standard errors are not available (non-positive variance estimates).\n")
  groups <- list(tau = "Thresholds", nu0 = "Intercepts", lambda0 = "Loadings (baseline)",
                 lambda1 = "Loading moderation", beta = "Threshold/intercept moderation (DIF)",
                 omega0 = "Log residual variances (baseline)", omega = "Residual-variance moderation",
                 gamma = "Factor-mean moderation", delta0 = "Log factor variances (baseline)",
                 delta = "Factor-variance moderation", r0 = "Factor correlations (baseline)",
                 r1 = "Factor-correlation moderation")      # rescor: the residual correlation is shown in the header
  if (identical(x$fit$model$cov_param, "linear")) { groups$r0 <- "Factor covariances (baseline)"; groups$r1 <- "Factor-covariance moderation" }
  tab <- x$coefficients
  for (b in names(groups)) {
    sel <- tab$type == b; if (!any(sel)) next
    cat(sprintf("\n%s:\n", groups[[b]]))
    out <- tab[sel, c("estimate", "se", "z", "p")]
    rownames(out) <- sub("^[a-z0-9]+\\[(.*)\\]$", "\\1", rownames(out))
    out$p <- format.pval(out$p, digits = 2, eps = 1e-4)
    out[, 1:3] <- lapply(out[, 1:3], function(v) formatC(v, digits = digits, format = "f"))
    if (b %in% c("omega0", "delta0")) out$z <- out$p <- ""   # see ?summary.mofia
    print(out, right = TRUE)
  }
  if (any(tab$type %in% c("omega0", "delta0")))
    cat("\nLog variances (baseline) have no z test: a test of variance = 1 depends on the scale.\n")
  if (identical(x$fit$model$cov_param, "fisherz") && any(tab$type %in% c("r0", "r1")))
    cat("\nFactor correlations are on the Fisher-z scale: rho = tanh(zcor0 + x'zcor1).\n")
  hp <- .heywood_pars(x$fit)
  if (length(hp))
    cat(sprintf("\nHeywood case: the residual variance of %s is practically 0 (a boundary); the standard errors, z and p of %s are not valid.\n",
                paste(.heywood_label(x$fit), collapse = ", "), paste(hp, collapse = ", ")))
  invisible(x)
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
#' @param check_nested Stop if, for a pair of consecutive models, the parameter
#'   names of the smaller one are not a subset of those of the larger one? Set
#'   to `FALSE` only for models that are nested in a way the names cannot show
#'   (e.g. marker vs variance identification); such pairs are then compared
#'   with a warning.
#' @return A data frame of class `anova` with one row per model.
#' @details All models must be fitted to the same cases and item responses
#'   with the same link and must have converged; see [mofia_lrt()]. Nesting is
#'   checked by parameter names: every parameter of the smaller model must also
#'   be in the larger one; otherwise the comparison stops (see
#'   `check_nested`), as in [mofia_lrt()]. The test is only valid for truly
#'   nested models. A pair whose larger model has a clearly lower
#'   log-likelihood gets no test and a warning.
#'   The scaled test can be negative-definite in small samples (scaling
#'   factor below 0); the p-value is then `NA`, and [mofia_lrt()] with
#'   `sb2010 = TRUE` gives a strictly positive alternative (see there for
#'   when it is reliable).
#' @references
#' Satorra, A., & Bentler, P. M. (2001). A scaled difference chi-square test
#' statistic for moment structure analysis. *Psychometrika, 66*, 507--514.
#' \doi{10.1007/BF02296192}
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession")
#' scalar <- mofia(mofia_model(parabelief, items = ub, moderators = "Male"))
#' dif <- mofia(mofia_model(parabelief, items = ub, moderators = "Male",
#'                          threshold_mod = "DevilPossession"))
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
  for (i in seq_len(n)[-1]) {
    .lrt_check(fits[[i - 1]], fits[[i]], nm[c(i - 1, i)], warn_separation = c(i == 2, TRUE))   # once per model
    if (!all(names(fits[[i - 1]]$coefficients) %in% names(fits[[i]]$coefficients))) {
      if (check_nested)
        stop(sprintf("'%s' is not nested in '%s' (parameter names); use check_nested = FALSE to override.",
                     nm[i - 1], nm[i]), call. = FALSE)
      warning(sprintf("'%s' is not nested in '%s' by parameter names; the test is only valid for nested models.",
                      nm[i - 1], nm[i]), call. = FALSE)
    }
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
    if (scaled) out$Scaling[i] <- tst$cd
  }
  if (!scaled) out$Scaling <- NULL
  bnd <- nm[vapply(fits, function(f) length(f$at_bound) > 0, TRUE)]
  structure(out, heading = c(if (scaled) "Scaled likelihood-ratio tests (Satorra-Bentler 2001, MLR)\n"
                             else "Likelihood-ratio tests\n",
                             if (length(bnd)) paste0("Residual-correlation variance at its bound 0 in: ", paste(bnd, collapse = ", "),
                                                     " (a data-selected event; see ?mofia_lrt)\n")),
            class = c("anova", "data.frame"))
}

#' Residual correlation of a fitted model
#'
#' The residual correlation between two items modelled with `rescor` in
#' [mofia_model()]: the correlation of the items' latent-response residuals,
#' conditional on the substantive factors and moderators, with the residual
#' factor integrated out, \eqn{\rho = s\,\psi/(v + \psi)}.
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
#'   \eqn{\hat\rho = 0}, at a verified constrained maximum) or
#'   `"boundary_unverified"` (at the bound, but the fit has not converged, was
#'   fitted with `compute_se = FALSE`, or has no positive definite information; such a
#'   point can be a saddle, and [mofia_lrt()] and [anova()] refuse it). At the bound the data show no
#'   dependence in the declared direction: there may be little dependence, the
#'   sign may be reversed, or a small positive dependence may end there by
#'   sampling variation. `poorly_determined` is `TRUE` when the estimate's
#'   internal standard error exceeds 0.10, and `NA` when it could not be
#'   assessed (no standard errors). The internal standard error is attached as
#'   attribute `"se"` (for checks, not for inference).
#' @seealso [mofia_model()] (section *Residual correlation*)
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession",
#'         "Sorcery", "HauntedPlaces")
#' fit <- mofia(mofia_model(parabelief, items = ub,
#'                          rescor = list(items = c("Sorcery", "DevilPossession"), sign = 1)))
#' mofia_rescor(fit)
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
