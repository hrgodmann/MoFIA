# Hypothesis tests ------------------------------------------------------------------

#' Likelihood-ratio test between two nested models
#'
#' Compares a restricted model `fit0` with a more general model `fit1`. With
#' `scaled = TRUE` the Satorra-Bentler (2001) scaled difference test for the
#' robust (MLR) estimator is computed: \eqn{c_d = (p_0 c_0 - p_1 c_1)/(p_0 - p_1)}
#' and \eqn{T_d = -2(\ell_0 - \ell_1)/c_d}, where \eqn{p} are the numbers of
#' parameters and \eqn{c} the scaling correction factors.
#'
#' @param fit0 The restricted (nested) fitted model.
#' @param fit1 The more general fitted model.
#' @param scaled Scaled (robust) test? Otherwise the ordinary LR test.
#' @param information `"default"` (exact), `"reduced"` or `"exact"`; see [mofia()].
#' @param sb2010 Also report the strictly positive Satorra-Bentler (2010)
#'   version, which evaluates the scaling factor of `fit1` at the estimates of
#'   `fit0` (one extra information computation). Requires models nested by
#'   parameter names (the same identification). Its correction is derived under
#'   the restricted model: when that model fits much worse, the information of
#'   `fit1` at `fit0`'s estimates (a point far from `fit1`'s maximum) can be
#'   poorly conditioned, its scaling factor then differs strongly from that of
#'   the 2001 test, and the 2010 statistic can be very conservative. Use it
#'   mainly when the 2001 scaling `cd` is not positive; a warning is given when
#'   the two scaling factors of `fit1` differ by more than a factor of 1.5 (a
#'   heuristic threshold). With the residual correlation at its bound in
#'   exactly one of the two models, the 2010 version is reported in place of the
#'   2001 one whatever `sb2010` is (see Details).
#' @param check_nested Stop if `fit0` is not verified as nested in `fit1`? The
#'   check aligns items and factors by name and needs the parameter names of
#'   `fit0` among those of `fit1`, the same identification and factors, the
#'   same markers (loadings fixed at 1), and every loading of `fit0` also a
#'   loading of `fit1`: parameter names alone cannot show a change of a fixed
#'   loading or of a loading's place, which can change a testable restriction.
#'   Set to `FALSE` only for models that are nested in a way the check cannot
#'   show (e.g. the same model under marker and variance identification); such
#'   a pair is then compared with a warning, without the Satorra-Bentler
#'   (2010) test.
#' @return A data frame (class `mofia_lrt`) with the test statistic, degrees of
#'   freedom, scaling factors and p-value. For models with a residual correlation, column
#'   `psi_at_bound` names the fits whose residual-factor variance is at its
#'   bound 0 (`"none"`, `"fit0"`, `"fit1"` or `"both"`). With `"fit0"` or
#'   `"fit1"` (scaled test), the row is the Satorra-Bentler (2010) test (with
#'   `sb2010 = TRUE` also the 2001 row, without p-value, `reason`
#'   `"rescor_bound_one"`), attribute `note` says so, and `reason` is
#'   `"sb2010_unavailable"` when the 2010 test has no p-value.
#' @details Both models must be fitted to the same cases and item responses,
#'   use the same link for categorical items, and have converged (positive
#'   definite information, see [mofia()]); every moderator of `fit0` must be a
#'   moderator of `fit1` with the same values. A model without spacing slopes is
#'   nested in either spacing form at zero slopes, provided the other parameters
#'   are nested. When the smaller model includes spacing slopes, both models
#'   must use the same `threshold_spacing` form, even with `check_nested = FALSE`.
#'   Linear and loglinear slopes have the same names but different meanings.
#'   The check is conservative even for a two-group design where both forms can
#'   represent the same positive spacings. A comparison also needs the maximum of both models to be
#'   verified: it is not available if a fit has not converged, was fitted with
#'   `compute_se = FALSE`, has its residual correlation at an unverified bound,
#'   has a continuous member of its residual pair with a residual variance at 0
#'   (`$pair_heywood`; see [mofia_rescor()], status `"unverified"`, or
#'   `"boundary_unverified"` at the bound), or has
#'   separation (`$separation`: the likelihood has no finite maximum, and
#'   that the fit reached its supremum is not verified). These stop with an
#'   error of class `"mofia_lrt_unavailable"` whose field `reason` is
#'   `"pair_heywood"`, `"not_converged"`, `"boundary_unverified"`,
#'   `"not_verified"` or `"separation"` (the first that applies, in this
#'   order); [anova.mofia()] gives the same errors. A fit with a residual variance at a verified boundary
#'   (see [mofia()], *Residual variances at zero*) is a verified maximum: when
#'   both models have the same residual variances at 0 (the same cases), the
#'   test is as usual (the variances at 0 held in both; the degrees of freedom
#'   stay those of the nested models, and the boundary is a data-selected
#'   event); otherwise the statistic is shown, but its reference distribution
#'   is not established, so `p_value` is `NA` and column `reason` is
#'   `"boundary_differs"`; the same, with `reason` `"boundary_tested"`, when
#'   the boundary is the same but the tested parameters include parameters at
#'   it (the test is then about the boundary itself). The Satorra-Bentler (2010) test is not available
#'   with such a fit (`reason` `"boundary"`). A clearly negative likelihood-ratio statistic (below -0.01) means
#'   that the models are not nested or that a fit did not reach its maximum, and
#'   is an error. Scaled statistics are asymptotic mean corrections; their
#'   finite-sample calibration is not guaranteed.
#'
#'   The scaling `cd` is a difference of two large numbers. When the restricted
#'   model fits much worse (far from the null hypothesis), it can become small or
#'   negative: the scaled statistic is then inflated, or it has no p-value
#'   (`NA`), although the comparison is a clear rejection. `print()` then adds
#'   the unscaled likelihood-ratio test, when `cd` is not positive or below half
#'   of the smaller of `c0` and `c1` (a heuristic threshold), and [anova.mofia()]
#'   does the same. With `cd` not positive, `sb2010 = TRUE` gives a strictly
#'   positive scaled alternative.
#'
#'   With a residual correlation ([mofia_model()], `rescor`), both models need
#'   the same pair and sign, and a fit at the bound must be a verified maximum
#'   ([mofia_rescor()] status `"boundary"`, which needs `compute_se = TRUE`). A variance
#'   at its bound is held fixed: the scaling
#'   factors use the traces over the free parameters, so a comparison of two
#'   fits at the bound equals the comparison of the models without the pair,
#'   while the degrees of freedom stay those of the nested models. Whether the
#'   residual variance ends at the bound depends on the data, so p-values of
#'   comparisons with a fit at the bound are conditional on a data-selected
#'   event; their calibration is checked by simulation, not guaranteed here.
#'   When the variance is at its bound in one model only, the two 2001 scaling
#'   factors are traces over different sets of free parameters, and `cd` can
#'   be close to 0 (an inflated statistic) or negative whatever the
#'   likelihood ratio; the 2001 correction is not valid then. The
#'   Satorra-Bentler (2010) test, which evaluates the larger model's scaling at
#'   the restricted estimates, is reported instead (in [anova.mofia()] too),
#'   with a note. If it is not available (scaling not positive, or the
#'   information at the restricted estimates singular), there is no p-value
#'   (`reason` `"sb2010_unavailable"`). The unscaled test (`scaled = FALSE`)
#'   is unchanged.
#' @references
#' Satorra, A., & Bentler, P. M. (2001). A scaled difference chi-square test
#' statistic for moment structure analysis. *Psychometrika, 66*, 507--514.
#' \doi{10.1007/BF02296192}
#'
#' Satorra, A., & Bentler, P. M. (2010). Ensuring positiveness of the scaled
#' difference chi-square test statistic. *Psychometrika, 75*, 243--248.
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession")
#' scalar <- mofia(mofia_model(parabelief, items = ub, moderators = "Male"))
#' dif <- mofia(mofia_model(parabelief, items = ub, moderators = "Male",
#'                          threshold_moderation = "DevilPossession"))
#' mofia_lrt(scalar, dif)
#' mofia_lrt(scalar, dif, sb2010 = TRUE)
#' @export
mofia_lrt <- function(fit0, fit1, scaled = TRUE, information = c("default", "reduced", "exact"),
                      sb2010 = FALSE, check_nested = TRUE) {
  if (!inherits(fit0, "mofia") || !inherits(fit1, "mofia")) stop("Both models must be fitted 'mofia' objects.")
  if (fit0$npar >= fit1$npar) stop("'fit0' must have fewer parameters than 'fit1'.")
  .lrt_check(fit0, fit1)
  nest_why <- .nest_why(fit0, fit1)
  .nest_stop(nest_why, c("fit0", "fit1"), check_nested)
  p0 <- fit0$npar; p1 <- fit1$npar; L0 <- fit0$loglik; L1 <- fit1$loglik
  LR <- -2 * (L0 - L1); df <- p1 - p0
  if (LR < -0.01)
    stop(sprintf(paste0("The larger model has the lower log-likelihood (LR = %.3f): the models are not nested, ",
                        "or one fit did not reach its maximum (try starts > 1)."), LR), call. = FALSE)
  LR <- max(LR, 0)
  # residual variances at a verified boundary (see mofia(), Heywood cases): both maxima are verified, so the statistic
  # is shown; with the same boundary in both models the test is as usual (the variance at 0 held in both), otherwise its
  # calibration is not established and the p-value is withheld (column 'reason')
  breason <- .boundary_reason(fit0, fit1)
  if (!scaled) {
    if (!is.null(fit1$model$cluster))
      warning("The unscaled likelihood ratio test assumes independent cases; with clustered data, use scaled = TRUE.",
              call. = FALSE)
    out <- data.frame(test = "Likelihood ratio", LR = LR, df = df, statistic = LR,
                      p_value = stats::pchisq(LR, df, lower.tail = FALSE))
    if (!is.null(fit1$model$rescor)) out$psi_at_bound <- .bound_label(fit0, fit1)
    if (!is.na(breason)) { out$p_value <- NA_real_; out$reason <- breason }
    return(structure(out, class = c("mofia_lrt", "data.frame"), boundary = .boundary_text(fit0, fit1)))
  }
  info <- .info_choice(fit1, information)
  c0 <- fit0[["scaling"]][[info]]; c1 <- fit1[["scaling"]][[info]]
  if (is.null(c0) || is.null(c1) || !is.finite(c0) || !is.finite(c1))
    stop("Scaling factors are not available (fit with compute_se = TRUE; the ", info, " information must be positive definite).")
  # trace = scaling factor x number of free parameters (a residual-correlation variance at its bound is not free)
  f0 <- fit0[["npar_free"]] %||% p0; f1 <- fit1[["npar_free"]] %||% p1
  cd <- (f0 * c0 - f1 * c1) / (p0 - p1)
  out <- data.frame(test = "Satorra-Bentler (2001)", LR = LR, df = df, c0 = c0, c1 = c1, cd = cd,
                    statistic = LR / cd)
  sb_reason <- NA_character_; why10 <- NULL
  # the residual correlation at its bound 0 in exactly one of the fits (statistical audit, A1): the 2001 scaling factors
  # are then traces over different sets of free parameters (the variance at the bound is free in one model only), and
  # cd can be near 0 (or near 2) whatever the LR. The 2010 version evaluates the larger model's scaling at the
  # restricted estimates, so it is reported instead, also with sb2010 = FALSE (Henrik, 12 Dec 2026, as in jaspSem, E7b)
  one_bound <- !is.null(fit1$model$rescor) && .bound_label(fit0, fit1) %in% c("fit0", "fit1")
  want10 <- sb2010 || one_bound
  if (want10 && (!is.null(fit0$boundary) || !is.null(fit1$boundary))) {
    # it evaluates the information of fit1 at fit0's estimates, which a boundary fit holds only as a convention
    warning(paste0("The Satorra-Bentler (2010) test is not available for a fit with a residual variance at a verified ",
                   "boundary (see $heywood_parameters)."), call. = FALSE)
    out <- rbind(out, data.frame(test = "Satorra-Bentler (2010)", LR = LR, df = df, c0 = c0, c1 = NA_real_,
                                 cd = NA_real_, statistic = NA_real_))
    sb_reason <- "boundary"; want10 <- FALSE; why10 <- "a fit has a residual variance at a verified boundary"
  }
  if (want10) {
    mapped <- is.null(nest_why)          # a verified mapping of fit0's estimates into fit1 (audit A2)
    if (!mapped && !one_bound)
      stop("The Satorra-Bentler (2010) test needs the restricted estimates in the larger model's parameterization; ",
           "this is only implemented for models whose nesting is verified (parameter names, identification, markers ",
           "and loading pattern; see check_nested). Refit both models with the same identification (the test ",
           "statistic does not depend on it).", call. = FALSE)
    if (mapped) {
      th10 <- stats::setNames(numeric(p1), names(fit1$coefficients))
      th10[names(fit0$coefficients)] <- fit0$coefficients
      s10 <- .scaling_at(fit1, th10)
      c10 <- s10[["scaling"]][[info]] %||% NA_real_
      cd10 <- (f0 * c0 - s10$df * c10) / (p0 - p1)
      if (!is.finite(c10)) {
        why10 <- sprintf("the information of the larger model at the restricted estimates is not usable (status \"%s\")",
                         s10$status %||% "not available")
        warning(sprintf("The Satorra-Bentler (2010) test is not available: %s.", why10), call. = FALSE)
      } else if (!(is.finite(cd10) && cd10 > 0)) why10 <- "its scaling is not positive"
      else if (is.finite(c1) && c1 > 0 && (c10 / c1 > 1.5 || c10 / c1 < 1 / 1.5))
        warning(sprintf(paste0("The scaling factor of the larger model at the restricted estimates (%.3g, ",
                               "Satorra-Bentler 2010) differs strongly from that at its own estimates (%.3g, 2001). ",
                               "This happens when the restricted model fits much worse; the 2010 statistic is then ",
                               "unreliable and can be very conservative. Prefer the 2001 statistic when its scaling cd ",
                               "is positive (here %.3g)."), c10, c1, cd), call. = FALSE)
      out <- rbind(out, data.frame(test = "Satorra-Bentler (2010)", LR = LR, df = df, c0 = c0, c1 = c10,
                                   cd = cd10, statistic = LR / cd10))
    } else {                           # one model at the bound, models not nested by parameter names
      why10 <- "the restricted estimates have no verified mapping into the larger model"
      out <- rbind(out, data.frame(test = "Satorra-Bentler (2010)", LR = LR, df = df, c0 = c0, c1 = NA_real_,
                                   cd = NA_real_, statistic = NA_real_))
    }
  }
  out$p_value <- ifelse(is.finite(out$cd) & out$cd > 0, stats::pchisq(out$statistic, out$df, lower.tail = FALSE), NA)
  if (!is.null(fit1$model$rescor)) out$psi_at_bound <- .bound_label(fit0, fit1)
  k01 <- out$test == "Satorra-Bentler (2001)"; k10 <- out$test == "Satorra-Bentler (2010)"
  rs <- rep(NA_character_, nrow(out))
  if (!is.na(sb_reason)) rs[k10] <- sb_reason
  if (one_bound) {                     # the 2001 p-value is withheld; an unavailable 2010 test says why
    out$p_value[k01] <- NA_real_; rs[k01] <- "rescor_bound_one"
    rs[k10 & is.na(rs) & !is.finite(out$p_value)] <- "sb2010_unavailable"
  }
  if (!is.na(breason)) { out$p_value <- NA_real_; rs[is.na(rs)] <- breason }
  if (any(!is.na(rs))) out$reason <- rs
  note <- NULL
  if (one_bound) {
    at <- .bound_label(fit0, fit1); avail10 <- any(k10 & is.finite(out$p_value))
    note <- .rescor_one_note(at, available = avail10, why = why10)
    if (!sb2010) out <- out[k10, , drop = FALSE]        # the 2010 test instead of the 2001 one
    rownames(out) <- NULL
  }
  structure(out, class = c("mofia_lrt", "data.frame"), boundary = .boundary_text(fit0, fit1), note = note,
            rescor_one = if (one_bound) list(at = at, available = avail10, why = why10),
            clustered = !is.null(fit1$model$cluster), sb2010_available = .sb2010_available(fit0, fit1))
}

# Why the model of 'fit0' cannot be represented in that of 'fit1' (statistical audit, A2), or NULL. Parameter names
# are not enough: fixed loadings (markers) and structural zeros carry no name, so a change of marker or of a loading's
# place can pass a name check while changing a testable restriction (audit seed 531: p = 9e-24 for a non-nested pair).
# Items and factors are aligned by name. Required: fit0's parameter names among fit1's ("parameter names"), the same
# identification and factors, the same markers (loadings fixed at 1), and every loading of fit0 also a loading of fit1
# (fit1's structural zeros are zeros in fit0), so that fit0's free loadings are among fit1's. fit0's estimates padded
# with zeros are then a point of fit1's model with the same likelihood: the mapping the SB2010 test uses. The residual
# pair (its fixed loadings on .rc1) is compared by .lrt_check (the same pair and sign).
.nest_why <- function(fit0, fit1) {
  m0 <- fit0$model; m1 <- fit1$model
  if (!all(names(fit0$coefficients) %in% names(fit1$coefficients))) return("parameter names")
  if (!identical(m0$identification, m1$identification))
    return(sprintf("identification: %s vs %s", m0$identification, m1$identification))
  if (length(m0$factors) != length(m1$factors) || !setequal(m0$factors, m1$factors)) return("the factors differ")
  rcf <- c(if (!is.null(m0$rescor)) m0$factors[m0$rescor$factor], if (!is.null(m1$rescor)) m1$factors[m1$rescor$factor])
  fa <- setdiff(m1$factors, rcf); it <- m1$items
  lmat <- function(m) { L <- m$loadings; dimnames(L) <- list(m$items, m$factors); L[it, fa, drop = FALSE] }
  L0 <- lmat(m0); L1 <- lmat(m1)
  extra <- which(L0 & !L1, arr.ind = TRUE)
  if (nrow(extra))
    return(sprintf("%s: in the smaller model, but fixed at 0 in the larger one",
                   paste(sprintf("the loading of %s on %s", it[extra[, 1]], fa[extra[, 2]]), collapse = ", ")))
  if (identical(m1$identification, "marker")) {
    mk <- function(m) stats::setNames(m$items[m$markers], names(m$markers) %||% m$factors[seq_along(m$markers)])
    k0 <- mk(m0); k1 <- mk(m1); bad <- fa[k0[fa] != k1[fa]]
    if (length(bad))
      return(sprintf("the marker of %s (a loading fixed at 1) is %s in the smaller model but %s in the larger one",
                     paste(bad, collapse = ", "), paste(k0[bad], collapse = ", "), paste(k1[bad], collapse = ", ")))
  }
  NULL
}
# Stops (check_nested = TRUE) or warns about a pair of models that is not verified as nested (see .nest_why)
.nest_stop <- function(why, nm, check_nested) {
  if (is.null(why)) return(invisible())
  names_only <- identical(why, "parameter names")
  if (check_nested)
    stop(sprintf("'%s' is not nested in '%s' (%s)%s; use check_nested = FALSE to override.", nm[1], nm[2], why,
                 if (names_only) "" else ": the larger model cannot represent the restricted one"), call. = FALSE)
  warning(if (names_only) sprintf("'%s' is not nested in '%s' by parameter names; the test is only valid for nested models.",
                                  nm[1], nm[2])
          else sprintf("'%s' is not nested in '%s' (%s); the test is only valid for nested models.", nm[1], nm[2], why),
          call. = FALSE)
}

# The note of a scaled comparison with the residual correlation at its bound in one model only (statistical audit, A1):
# 'at' names that model ("fit0", "fit1", or a model name in anova()), 'available' whether the SB2010 test has a
# p-value, 'why' the reason if not
.rescor_one_note <- function(at, available, why = NULL)
  sprintf(paste0("The residual correlation is at its bound (0) in one model only ('%s'); the Satorra-Bentler (2001) ",
                 "correction is not valid then, so the Satorra-Bentler (2010) test is reported%s."), at,
          if (available) "" else sprintf(", but it is not available here (%s): no p-value",
                                        why %||% "its scaling is not positive"))

# The cases whose residual variance is at a verified boundary, by item ("item: case indices"), for comparing fits
.boundary_cases <- function(fit) {
  b <- fit$boundary; if (is.null(b)) return(character(0))
  m <- fit$model; f <- b$face
  vapply(unique(f$item), function(j) {
    o <- !is.na(m$Y[, j]); rows <- f[f$item == j, , drop = FALSE]
    at <- if (is.na(rows$q[1])) o else o & m$X[, rows$q[1]] %in% rows$value
    sprintf("%s: %s", m$items[j], paste(which(at), collapse = ","))
  }, "")
}
# do two fits have the same verified boundary (the same cases with a residual variance of 0, or none)?
.same_boundary <- function(fit0, fit1) setequal(.boundary_cases(fit0), .boundary_cases(fit1))
# parameters of fit1 that fit0 lacks (the tested ones) and that are at a verified boundary in fit1
.boundary_tested <- function(fit0, fit1) {
  h <- fit1$heywood_parameters; if (is.null(fit1$boundary) || !is.data.frame(h)) return(character(0))
  intersect(setdiff(names(fit1$coefficients), names(fit0$coefficients)), h$parameter[h$verified])
}
# Why a likelihood-ratio test between two fits has no p-value because of residual variances at a verified boundary:
# "boundary_differs" (not the same cases at 0), "boundary_tested" (the same, but the tested parameters include
# parameters at that boundary: the test is about the boundary itself), NA (none: the test is as usual)
.boundary_reason <- function(fit0, fit1) {
  if (!.same_boundary(fit0, fit1)) "boundary_differs" else if (length(.boundary_tested(fit0, fit1))) "boundary_tested"
  else NA_character_
}
# a sentence on the verified boundaries of two fits for print.mofia_lrt() and anova(); NULL if there is none
.boundary_text <- function(fit0, fit1, nm = c("fit0", "fit1")) {
  l <- list(.heywood_label(fit0)[.heywood_verified(fit0)], .heywood_label(fit1)[.heywood_verified(fit1)])
  has <- lengths(l) > 0
  if (!any(has)) return(NULL)
  tested <- .boundary_tested(fit0, fit1)
  if (.same_boundary(fit0, fit1) && length(tested))
    return(sprintf(paste0("Both models have the residual variance of %s at 0 (a verified boundary), and the parameters ",
                          "tested include %s at that boundary: the test is about the boundary itself, whose reference ",
                          "distribution is not established, so there is no p-value (reason \"boundary_tested\")."),
                   paste(l[[1]], collapse = ", "), paste(tested, collapse = ", ")))
  if (.same_boundary(fit0, fit1))
    return(sprintf(paste0("Both models have the residual variance of %s at 0 (a verified boundary); the test compares ",
                          "the models with that variance at 0, a data-selected event."), paste(l[[1]], collapse = ", ")))
  sprintf(paste0("The models differ in their residual variances at 0 (a verified boundary: %s). Both maxima are ",
                 "verified, so the statistic is shown, but its reference distribution is not established when the ",
                 "boundary differs between the models: no p-value (reason \"boundary_differs\")."),
          paste(sprintf("%s in '%s'", vapply(l[has], paste, "", collapse = ", "), nm[has]), collapse = "; "))
}

#' @rdname mofia_lrt
#' @param x A `mofia_lrt` object.
#' @param digits Decimal places of the statistics (scaling factors: one more).
#' @param ... Not used.
#' @export
print.mofia_lrt <- function(x, digits = 3, ...) {
  if (!"test" %in% names(x) || !nrow(x) || anyNA(x$test)) return(NextMethod())
  scaled <- any(x$test != "Likelihood ratio")
  need <- c("test", "LR", "df", "statistic", "p_value", if (scaled) c("c0", "c1", "cd"))
  if (!all(need %in% names(x))) return(NextMethod())
  cat(if (scaled) "Scaled likelihood-ratio test (MLR)\n\n" else "Likelihood-ratio test\n\n")
  f <- function(v, d = digits) formatC(v, digits = d, format = "f")
  cols <- data.frame(LR = f(x$LR), df = as.character(x$df), stringsAsFactors = FALSE)
  if (scaled) { cols$c0 <- f(x$c0, digits + 1); cols$c1 <- f(x$c1, digits + 1); cols$cd <- f(x$cd, digits + 1)
                cols$statistic <- f(x$statistic) }
  cols$p_value <- format.pval(x$p_value, digits = 2, eps = 1e-4)
  if ("psi_at_bound" %in% names(x)) cols$psi_at_bound <- x$psi_at_bound
  .print_rows(x$test, cols)
  if (scaled) for (i in seq_len(nrow(x))) {
    if ("reason" %in% names(x) && !is.na(x$reason[i])) next      # no p-value for another reason (see below)
    note <- .cd_note(x$LR[i], x$df[i], x$c0[i], x$c1[i], x$cd[i], clustered = isTRUE(attr(x, "clustered")),
                     sb2010 = !isFALSE(attr(x, "sb2010_available")))
    if (!is.null(note)) cat(sprintf("%s: %s.\n", x$test[i], note))
  }
  bt <- attr(x, "boundary")
  if (!is.null(bt)) cat(bt, "\n", sep = "")
  nt <- attr(x, "note")                # e.g. the residual correlation at its bound in one model only (audit A1)
  if (!is.null(nt)) cat(nt, "\n", sep = "")
  if (scaled && any(!is.finite(x$cd) | x$cd <= 0) && !any(x$test == "Satorra-Bentler (2010)") &&
      !any(c("boundary_differs", "boundary_tested") %in% x$reason) && !isFALSE(attr(x, "sb2010_available")))
    cat("The strictly positive Satorra-Bentler (2010) version is available with sb2010 = TRUE (see ?mofia_lrt).\n")
  invisible(x)
}

# The scaling of the Satorra-Bentler (2001) difference test, cd = (p0 c0 - p1 c1) / (p0 - p1), is a difference of two
# large numbers. Far from the null hypothesis (a restricted model that fits much worse) c0 moves, and cd can become
# small or negative: the scaled statistic is then inflated or has no p-value, although the comparison is a clear
# rejection. A note with the unscaled test is given when cd is not positive or below half of the smaller of the two
# scaling factors (a heuristic threshold); NULL otherwise. With clustered data the unscaled test is not valid (it
# assumes independent cases), so the note points to the 2010 version instead, or, when that is not available for
# these fits ('sb2010' FALSE), says that no valid alternative is available.
.cd_note <- function(LR, df, c0, c1, cd, clustered = FALSE, sb2010 = TRUE) {
  if (!all(is.finite(c(LR, c0, c1)))) return(NULL)
  low <- !is.finite(cd) || cd <= 0
  if (!low && cd >= min(c0, c1) / 2) return(NULL)
  head <- sprintf(paste0("the scaling cd (%s) is %s the scaling factors of the two models (%.3f and %.3f), as when ",
                         "the restricted model fits much worse; the scaled statistic is %s"),
                  if (is.finite(cd)) sprintf("%.3f", cd) else "not finite",
                  if (low) "not positive, unlike" else "far below", c0, c1, if (low) "not defined" else "inflated")
  if (clustered)
    return(paste0(head, ". The unscaled likelihood-ratio test assumes independent cases",
                  if (sb2010) "; with clustered data, use the Satorra-Bentler (2010) version (sb2010 = TRUE)"
                  else paste0(", and the Satorra-Bentler (2010) version is not available for these fits (a residual ",
                              "variance at a verified boundary, or nesting not verified), so no valid test is available")))
  sprintf("%s. The unscaled likelihood-ratio test gives LR = %.2f, df = %d, p %s", head, LR, as.integer(df),
          { p <- stats::pchisq(LR, df, lower.tail = FALSE); if (p < 1e-4) "< 1e-4" else sprintf("= %.3g", p) })
}

# Whether the Satorra-Bentler (2010) test can be computed for these two fits (see mofia_lrt()): not for a fit with a
# residual variance at a verified boundary, and only with a verified mapping of the restricted estimates.
.sb2010_available <- function(fit0, fit1) is.null(fit0$boundary) && is.null(fit1$boundary) && is.null(.nest_why(fit0, fit1))

# which of two fits with a residual correlation have its variance at the bound 0 ("none", "fit0", "fit1", "both"):
# such comparisons are data-selected; see ?mofia_lrt
.bound_label <- function(fit0, fit1) {
  b <- c(length(fit0$at_bound) > 0, length(fit1$at_bound) > 0)
  c("none", "fit0", "fit1", "both")[1 + b[1] + 2 * b[2]]
}

# Can two fits be compared by a likelihood-ratio test? Stops with the reason if not.
.lrt_check <- function(fit0, fit1, nm = c("fit0", "fit1"), warn_separation = c(TRUE, TRUE)) {
  m0 <- fit0$model; m1 <- fit1$model; why <- NULL
  if (!setequal(m0$items, m1$items) || length(m0$items) != length(m1$items)) why <- "they use different items"
  else if (m0$N != m1$N) why <- "they were fitted to different numbers of cases"
  else {
    it <- m1$items
    Y0 <- m0$Y[, it, drop = FALSE]; Y1 <- m1$Y[, it, drop = FALSE]
    if (!identical(unname(m0$cont[it]), unname(m1$cont[it])))
      why <- "the items are treated differently (continuous vs categorical)"
    else if (!identical(is.na(Y0), is.na(Y1)) || any(Y0 != Y1, na.rm = TRUE) ||
             !identical(m0$levels[match(it, m0$items)], m1$levels))
      why <- "the item responses differ"
    else {
      extra <- setdiff(m0$moderators, m1$moderators)
      if (length(extra)) why <- paste0("the smaller model uses moderator(s) the larger one lacks: ", paste(extra, collapse = ", "))
      else if (length(m0$moderators)) {
        X0 <- m0$X; X1 <- m1$X[, m0$moderators, drop = FALSE]
        # per column, relative to that column's own size: a moderator in large (or small) units must not loosen the
        # check of the others or of itself (a 0/1 column is then compared practically exactly)
        tolc <- 1e-8 * apply(abs(X1), 2, max)
        if (any(apply(abs(X0 - X1), 2, max) > tolc))
          why <- "the moderator values differ (e.g. standardized in only one model)"
      }
    }
  }
  if (is.null(why) && any(!m1$cont) && !identical(fit0$link, fit1$link))
    why <- "they use different links, so their likelihoods are not nested"
  if (is.null(why) && !identical(m0$cluster$id, m1$cluster$id))
    why <- "they use different clusters (give both models the same 'cluster', or none)"
  # Names alone cannot detect a change of gap link. At *no* free gap slopes
  # the two forms give identical cutpoints, including for older model objects.
  if (is.null(why) && any(m0$par$block == "gap") &&
      (!any(m1$par$block == "gap") || !identical(m0$threshold_spacing, m1$threshold_spacing)))
    why <- "the smaller model has spacing slopes, so both models need the same threshold_spacing form with free slopes"
  # the same residual correlation: the same unordered pair and sign (reversing the items, or the residual factor's
  # direction for a negative pair, gives the same model)
  same_rc <- is.null(m0$rescor) == is.null(m1$rescor) &&
    (is.null(m0$rescor) || (setequal(m0$rescor$items, m1$rescor$items) && m0$rescor$sign == m1$rescor$sign))
  if (is.null(why) && !same_rc)
    why <- "they model different residual correlations (both models need the same pair and sign)"
  if (!is.null(why)) stop(sprintf("'%s' and '%s' cannot be compared: %s.", nm[1], nm[2], why), call. = FALSE)
  fits <- list(fit0, fit1)
  # a continuous member of the residual pair at T = 0: not a verified maximum (see mofia(), code review F1)
  for (k in 1:2) if (length(fits[[k]]$pair_heywood))
    .lrt_unavailable(sprintf(paste0("'%s' has the residual variance of %s, a member of the residual pair, practically 0, so ",
                                    "it is not a verified maximum (see ?mofia_rescor); the likelihood-ratio test is not ",
                                    "available."), nm[k], paste(sprintf("'%s'", fits[[k]]$pair_heywood), collapse = ", ")),
                     "pair_heywood")
  # a comparison needs the maximum (or supremum) of both models to be verified; otherwise it is not available, with an
  # error of class "mofia_lrt_unavailable" whose field 'reason' says why
  for (k in 1:2) if (!isTRUE(fits[[k]]$converged))
    .lrt_unavailable(sprintf("'%s' has not converged%s; a likelihood-ratio test needs the maximum of both models.",
                             nm[k], if (!is.null(fits[[k]]$se_note)) paste0(" (", fits[[k]]$se_note, ")") else ""),
                     "not_converged")
  # a residual correlation at its bound counts only as a verified maximum (positive definite information of the
  # other parameters, which needs compute_se = TRUE); an unverified point at the bound can be a saddle
  for (k in 1:2) if (identical(fits[[k]][["rescor"]][["status"]], "boundary_unverified"))
    .lrt_unavailable(sprintf(paste0("'%s' has its residual correlation at the bound (psi = 0), but that solution is not ",
                                    "verified as a maximum (see ?mofia_rescor); refit it with compute_se = TRUE."), nm[k]),
                     "boundary_unverified")
  # with compute_se = FALSE, convergence is judged on the gradient alone, which a saddle point also satisfies
  for (k in 1:2) if (is.null(fits[[k]][["status"]]))
    .lrt_unavailable(sprintf(paste0("'%s' was fitted with compute_se = FALSE, so it is not verified as a maximum (the ",
                                    "gradient alone cannot exclude a saddle point); refit it with compute_se = TRUE."),
                             nm[k]), "not_verified")
  # separation: the likelihood has no finite maximum, and the fit only approaches its supremum; that the reported
  # log-likelihood is the supremum is not verified (an optimizer status of "ok" does not establish it)
  for (k in 1:2) if (!is.null(fits[[k]]$separation))
    .lrt_unavailable(sprintf(paste0("'%s' has separation (%s; see $separation): its likelihood has no finite maximum, ",
                                    "and the supremum that the fit approaches is not verified, so the likelihood-ratio ",
                                    "test is not available. Remove that moderation, or combine groups or categories."),
                             nm[k], paste(unique(fits[[k]]$separation$item), collapse = ", ")), "separation")
  for (k in which(warn_separation)) if (length(fits[[k]]$heywood) && !.heywood_verified(fits[[k]]))
    warning(sprintf(paste0("'%s' has a Heywood case (residual variance of %s practically 0, possibly at the boundary; ",
                           "not verified for this model): tests of %s may not be valid."),
                    nm[k], paste(.heywood_label(fits[[k]]), collapse = ", "),
                    paste(.heywood_pars(fits[[k]]), collapse = ", ")), call. = FALSE)
  for (k in which(warn_separation)) if (!is.null(fits[[k]]$large_shift))
    warning(sprintf(paste0("'%s' has a large threshold shift (%s) that may diverge; if the responses are separated, ",
                           "the test is not valid."), nm[k], paste(fits[[k]]$large_shift$parameters, collapse = "; ")),
            call. = FALSE)
  if (!identical(fit0$nq, fit1$nq))
    warning(sprintf("'%s' and '%s' use different numbers of quadrature nodes; their log-likelihoods differ slightly in accuracy.",
                    nm[1], nm[2]), call. = FALSE)
  invisible(TRUE)
}

# A likelihood-ratio comparison that is not available: an error of class "mofia_lrt_unavailable" (also "error"), with
# field 'reason' ("not_converged", "boundary_unverified", "not_verified", "separation"), so that callers can tell it
# from a comparison that is impossible for other reasons (different data or items) without parsing the message.
.lrt_unavailable <- function(msg, reason)
  stop(structure(class = c("mofia_lrt_unavailable", "error", "condition"), list(message = msg, call = NULL, reason = reason)))

# scaling correction factors of a fitted model's specification at other parameter values
.scaling_at <- function(fit, theta) {
  nodes <- .mofia_nodes(fit$nq, fit$model$D)
  pseudo <- fit; pseudo$coefficients <- theta; pseudo$optimizer <- NULL   # not fit's optimizer result
  pseudo$adapt <- .mofia_adapt(theta, fit$model, fit$link, nodes)
  se <- suppressWarnings(.mofia_se(pseudo))           # a status other than "ok" is reported by mofia_lrt()
  list(scaling = se[["scaling"]], df = se[["npar_free"]] %||% length(theta), status = se[["status"]])
}

#' Wald test that a set of parameters is zero
#'
#' Give the parameters either by name (`params`) or, for moderation effects,
#' by `items`, `factors`, `moderators` and `type`.
#'
#' @param fit A fitted `mofia` object.
#' @param params Character vector of parameter names, as in `coef()` (e.g.
#'   `"beta[Aliens,Male]"`) or as labelled in [summary.mofia()] (e.g.
#'   `"Aliens ~ Male"`, `"UB =~ Aliens x Age"`); or (with `regex = TRUE`) a
#'   regular expression matching the names, e.g. `"^beta\\[DevilPossession,"`.
#' @param se Covariance type: `"MLR"` (default), `"ML"` or `"MLF"`. With
#'   clustered data (see `cluster` in [mofia_model()]) MLR is cluster-robust
#'   and needs more clusters than tested parameters, ML assumes independent
#'   cases (with a warning), and MLF is not available.
#' @param information `"default"` (exact), `"reduced"` or `"exact"`; see [mofia()].
#' @param regex Treat `params` as a regular expression? It matches anywhere in
#'   the names: `"^lambda1\\[y1"` also matches items `y10`, `y11`, ...; end the
#'   item name with its comma (`"^lambda1\\[y1,"`) to match it alone. The
#'   result lists the tested parameters.
#' @param items,factors,moderators,type Instead of `params`: test the
#'   moderation effects that meet all the conditions given. `type` is one or
#'   more of `"threshold"` (common threshold shift or intercept, `beta`),
#'   `"spacing"` (ordinal threshold spacings, `gap`), `"loading"`
#'   (`lambda1`), `"resvar"` (residual variances, `omega`), `"mean"` (factor
#'   means, `gamma`), `"var"` (factor variances, `delta`) and `"cor"` (factor
#'   correlations); default: all of them. `items` and `moderators` are names of
#'   items and moderators: columns of the moderator design (`$moderators` of the
#'   model) or terms of the moderator formula, such as a factor `AgeGroup` for
#'   all its dummy columns. `factors` selects the effects on these factors and on the
#'   items that load on them. For example, `items = "Aliens", type =
#'   "threshold"` tests Aliens' common shift. Use
#'   `type = c("threshold", "spacing")` for their joint test when both are fitted.
#' @return A data frame (class `mofia_wald`) with the Wald statistic, degrees
#'   of freedom, p-value and the tested parameters (internal names, as in
#'   `coef()`); the print method shows them with the labels of
#'   [summary.mofia()]. The fit must have converged; otherwise the test is
#'   refused. A test that includes a parameter with separation (`$separation`
#'   of the fit: no finite estimate, or not informed by the data) is refused as
#'   well, rather than tested without it, and so is one that includes a
#'   residual-variance parameter without a standard error (at a verified
#'   boundary, or held at its value; see [mofia()], *Residual variances at
#'   zero*).
#' @details With a continuous moderator, Wald tests of loading moderation and
#'   factor-variance moderation can reject a true null hypothesis too often in
#'   samples of a few hundred. For these effects, prefer a likelihood-ratio
#'   test ([mofia_lrt()], [anova.mofia()]) in such samples; see
#'   [summary.mofia()].
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession",
#'         "Sorcery", "HauntedPlaces")
#' fit <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male"),
#'                          threshold_moderation = "DevilPossession"))
#' mofia_wald(fit, "^beta\\[DevilPossession,", regex = TRUE)
#' mofia_wald(fit, items = "DevilPossession", type = "threshold")   # the same
#' @export
mofia_wald <- function(fit, params = NULL, se = c("MLR", "ML", "MLF"), information = c("default", "reduced", "exact"),
                       regex = FALSE, items = NULL, factors = NULL, moderators = NULL, type = NULL) {
  se <- match.arg(se)
  if (!isTRUE(fit$converged))
    stop("The fit has not converged; a Wald test needs the maximum-likelihood estimates.", call. = FALSE)
  nms <- names(fit$coefficients)
  by_role <- !is.null(items) || !is.null(factors) || !is.null(moderators) || !is.null(type)
  if (by_role && !is.null(params))
    stop("Give the parameters either as 'params' or by 'items', 'factors', 'moderators' and 'type', not both.",
         call. = FALSE)
  if (!by_role && is.null(params))
    stop("Give the parameters to test: 'params', or 'items', 'factors', 'moderators' or 'type'.", call. = FALSE)
  if (by_role) { params <- .wald_select(fit$model, nms, items, factors, moderators, type); regex <- FALSE }
  if (!regex) params <- .resolve_params(fit$model, params, known = nms)   # labels as in summary() are accepted too
  if (!regex && anyDuplicated(params))
    stop("Parameter(s) given more than once: ", paste(unique(params[duplicated(params)]), collapse = ", "),
         call. = FALSE)
  idx <- if (regex) grep(params, nms) else match(params, nms)
  if (regex && !length(idx)) stop("No parameter matches '", params, "'.")
  if (anyNA(idx)) stop("Unknown parameter(s): ", paste(params[is.na(idx)], collapse = ", "))
  if (any(fit$model$par$block[idx] == "psi"))
    stop("No Wald test of the residual-factor variance: under no residual correlation it is at its bound 0.", call. = FALSE)
  # a hypothesis about a coefficient that separation leaves without an estimate is not testable (it is refused, not
  # reduced: dropping it would change the question)
  s <- fit$separation; flagged <- intersect(nms[idx], s$parameters)
  if (length(flagged))
    stop(sprintf(paste0("No Wald test: %s %s no estimate because of separation (%s; see $separation), so a hypothesis ",
                        "about %s cannot be tested."), paste(flagged, collapse = ", "),
                 if (length(flagged) == 1) "has" else "have",
                 paste(unique(s$role[s$parameters %in% flagged]), collapse = ", "),
                 if (length(flagged) == 1) "it" else "them"), call. = FALSE)
  # a parameter at a verified boundary (residual variance 0) has no Wald test: the estimate is on the boundary, where
  # the Wald statistic has no chi-square reference; the same for one held at its value (unstable information)
  bnd <- intersect(nms[idx], .no_se_pars(fit))
  if (length(bnd))
    stop(sprintf(paste0("No Wald test: %s %s at the boundary of the parameter space (a residual variance of 0%s; see ",
                        "$heywood_parameters), so %s no standard error. A likelihood-ratio test (mofia_lrt()) compares ",
                        "models instead."), paste(bnd, collapse = ", "), if (length(bnd) == 1) "is" else "are",
                 if (.heywood_verified(fit)) ", verified by the likelihood at 0" else ", not verified",
                 if (length(bnd) == 1) "it has" else "they have"), call. = FALSE)
  .inference_notes(fit, nms[idx], "Wald tests")
  if (se == "MLR" && !is.null(why <- .cluster_too_few(fit$model, length(idx))))
    stop("No Wald test: ", why, ".", call. = FALSE)
  if (se == "ML" && !is.null(fit$model$cluster))
    warning("ML standard errors assume independent cases; with clustered data, use se = \"MLR\".", call. = FALSE)
  V <- vcov(fit, se, information)
  th <- fit$coefficients[idx]
  Vs <- V[idx, idx, drop = FALSE]
  # checked and solved on the correlation scale, so that the decision does not depend
  # on the units of the tested parameters; the statistic is unit-free anyway
  sv <- sqrt(diag(Vs))
  if (!all(is.finite(Vs)) || !all(is.finite(sv) & sv > 0))
    stop("The covariance matrix of the tested parameters is not positive definite; no Wald test.", call. = FALSE)
  R <- Vs / outer(sv, sv); R <- (R + t(R)) / 2
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= 1e-12 * max(abs(ev)))
    stop("The covariance matrix of the tested parameters is not positive definite; no Wald test.", call. = FALSE)
  W <- drop(t(th / sv) %*% solve(R, th / sv))
  structure(data.frame(statistic = W, df = length(idx), p_value = stats::pchisq(W, length(idx), lower.tail = FALSE),
                       parameters = paste(nms[idx], collapse = ", ")),
            labels = list(names = nms[idx], labels = .inline_labels(fit$model, nms[idx])),
            class = c("mofia_wald", "data.frame"))
}

# the names of the moderation effects selected by items, factors, moderators and type (see mofia_wald())
.wald_select <- function(model, nms, items, factors, moderators, type) {
  types <- c(threshold = "beta", loading = "lambda1", spacing = "gap", resvar = "omega",
             mean = "gamma", var = "delta", cor = "r1")
  chk <- function(x, what, valid, known) {
    if (is.null(x)) return(invisible())
    if (!is.character(x) || !length(x) || anyNA(x)) stop(sprintf("'%s' must be a character vector.", what), call. = FALSE)
    bad <- setdiff(x, valid)
    if (length(bad)) stop(sprintf("Unknown '%s': %s. %s: %s.", what, paste(bad, collapse = ", "), known,
                                  paste(valid, collapse = ", ")), call. = FALSE)
  }
  chk(type, "type", names(types), "Types")
  chk(items, "items", model$items, "The model's items")
  chk(factors, "factors", model$factors, "The model's factors")
  moderators <- .term_columns(moderators, model$moderators, model$design$term_columns)   # a factor stands for its dummies
  chk(moderators, "moderators", model$moderators, "The model's moderators")
  pt <- model$par
  keep <- pt$block %in% types[type %||% names(types)] & pt$name %in% nms
  if (!is.null(items)) keep <- keep & !is.na(pt$item) & model$items[pt$item] %in% items
  if (!is.null(moderators)) keep <- keep & !is.na(pt$mod) & model$moderators[pt$mod] %in% moderators
  if (!is.null(factors)) {
    on <- vapply(seq_len(nrow(pt)), function(r) {
      f <- if (pt$block[r] %in% c("beta", "gap", "omega")) model$factors[model$loadings[pt$item[r], ]]
           else if (pt$block[r] == "r1") model$factors[model$pairs[pt$pair[r], ]]
           else if (!is.na(pt$factor[r])) model$factors[pt$factor[r]] else character()
      any(f %in% factors)
    }, TRUE)
    keep <- keep & on
  }
  if (!any(keep)) {
    given <- Filter(Negate(is.null), list(items = items, factors = factors, moderators = moderators, type = type))
    stop(sprintf("No moderation effect in the model matches %s.",
                 paste(sprintf("%s = %s", names(given), vapply(given, function(v) paste(sprintf("\"%s\"", v),
                                                                                        collapse = ", "), "")),
                       collapse = "; ")), call. = FALSE)
  }
  pt$name[keep]
}

# parameters given by name (as in coef()) or by their label in summary() (lavaan style, e.g. "Aliens ~ Male",
# "UB =~ Aliens x Age"; spaces around ~, =~, ~~ and | do not matter): the names. Names in `known` (default: the
# parameter table's) are kept; labels are matched to the parameter table; anything else is returned as given, for
# the caller to report. A label of several parameters is an error.
.resolve_params <- function(model, x, known = model$par$name) {
  x <- as.character(x); todo <- which(!x %in% known)
  if (!length(todo)) return(x)
  norm <- function(s) gsub(" ?(=~|~~|~|\\|) ?", "\\1", gsub("[[:space:]]+", " ", trimws(s)))
  lab <- norm(.inline_labels(model, model$par$name))
  # summary() also prints a baseline variance under the item's or factor's own name (".y1", "UB", in its Variances
  # block), the same as an intercept's label: such a label is matched to both, and so is ambiguous for ".y1"
  alt <- rep(NA_character_, nrow(model$par)); v <- model$par$block %in% c("omega0", "delta0")
  if (any(v)) alt[v] <- norm(.par_labels(model$par[v, , drop = FALSE], model)$row)
  for (k in todo) {
    key <- norm(x[k]); hit <- which(lab == key | (!is.na(alt) & alt == key))
    if (length(hit) > 1)
      stop(sprintf("'%s' is the label of several parameters (%s); give one of these names instead.", x[k],
                   paste(model$par$name[hit], collapse = ", ")), call. = FALSE)
    if (length(hit) == 1) x[k] <- model$par$name[hit]
  }
  x
}

# labels of parameters as in summary() (lavaan style), for the parameters on the scale of coef(): the baseline
# variances are log variances there (summary() shows them as variances); a name without a row in the parameter table
# is kept
.inline_labels <- function(model, nms) {
  i <- match(nms, model$par$name); out <- nms; ok <- !is.na(i)
  if (any(ok)) {
    pt <- model$par[i[ok], , drop = FALSE]; lab <- .par_labels(pt, model)$inline
    lv <- pt$block %in% c("omega0", "delta0"); lab[lv] <- paste("log", lab[lv])
    out[ok] <- lab
  }
  out
}

#' @rdname mofia_wald
#' @param x A `mofia_wald` object.
#' @param digits Decimal places of the statistic.
#' @param ... Not used.
#' @export
print.mofia_wald <- function(x, digits = 3, ...) {
  if (!all(c("statistic", "df", "p_value", "parameters") %in% names(x)) || nrow(x) != 1) return(NextMethod())
  cat(sprintf("Wald test that %s %s 0:\n", if (x$df == 1) "this parameter" else sprintf("these %d parameters", x$df),
              if (x$df == 1) "is" else "are"))
  # the labels of summary(), if they belong to these parameters (not, e.g., after rbind() of two tests); the names
  # otherwise; wrapped at the separators
  lab <- attr(x, "labels")
  named <- is.list(lab) && is.character(lab$names) && is.character(lab$labels) &&
    length(lab$labels) == length(lab$names) && !anyNA(lab$labels) &&
    identical(paste(lab$names, collapse = ", "), x$parameters)
  p <- if (named) lab$labels else strsplit(x$parameters, ", ", fixed = TRUE)[[1]]
  line <- ""
  for (a in p) {
    if (nzchar(line) && nchar(line) + nchar(a) + 2 > getOption("width") - 2) { cat("  ", line, ",\n", sep = ""); line <- a }
    else line <- if (nzchar(line)) paste0(line, ", ", a) else a
  }
  cat("  ", line, "\n", sep = "")
  cat(sprintf("\nstatistic = %s, df = %d, p_value = %s\n", formatC(x$statistic, digits = digits, format = "f"), x$df,
              format.pval(x$p_value, digits = 2, eps = 1e-4)))
  invisible(x)
}
