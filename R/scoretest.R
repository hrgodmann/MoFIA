# Score (Lagrange multiplier) tests ---------------------------------------------------

#' Score tests for moderation effects not in the model
#'
#' Tests whether moderation effects that are absent from a fitted model should
#' be added, without refitting: for each candidate parameter (or group of
#' parameters), a score (Lagrange multiplier) test evaluated at the fitted
#' model's estimates. This makes it cheap to screen all items for DIF
#' (threshold/intercept and loading moderation) or to check structural
#' moderation, like modification indices in SEM.
#'
#' @section Statistics:
#' Let \eqn{U_a} be the score of the candidate parameters at the restricted
#' estimates, \eqn{A} the observed information of the extended model and
#' \eqn{B} the outer product of the per-person scores. With clustered data (see
#' `cluster` in [mofia_model()]) the robust version uses instead the
#' cross-product of the centered cluster sums of the scores, times
#' \eqn{G/(G-1)}, and a joint test of \eqn{q} parameters needs more than
#' \eqn{q} clusters (otherwise its robust statistic is `NA`, with the reason,
#' as when the clusters do not vary in these scores); which candidates are
#' testable, the model-based statistic
#' and the EPC do not depend on the clustering. The model-based statistic
#' is \eqn{\tilde U_a' M^{-1} \tilde U_a} with \eqn{M = A_{aa} - A_{a0}A_{00}^{-1}A_{0a}}
#' and \eqn{\tilde U_a = U_a - A_{a0}A_{00}^{-1}U_0} (\eqn{U_0 \approx 0}). The robust
#' version (Boos, 1992) replaces \eqn{M} by the variance of \eqn{\tilde U_a}
#' estimated from \eqn{B}, which stays valid when the model is misspecified;
#' it is the counterpart of MLR standard errors. Both are asymptotically
#' chi-square with df equal to the number of tested parameters. The expected
#' parameter change (EPC) \eqn{M^{-1}\tilde U_a} approximates the estimate the
#' parameter would get if it were added. The exact observed information is
#' used.
#'
#' @section What a screen can and cannot show:
#' Each test asks whether adding the effect improves the model as fitted: the
#' effects already in the model stay free, and every other effect counts as
#' absent (in the scalar model, all other items are treated as invariant). A
#' flag therefore says that an item differs from what the model assumes, given
#' the other items, not that it has DIF in an absolute sense:
#' \itemize{
#'   \item The moderated factor mean and variance are estimated from all items
#'     the model treats as invariant. If several items have DIF in the same
#'     direction, the factor mean absorbs part of it: invariant items can then
#'     be flagged (with DIF of the opposite sign), and items with DIF missed.
#'   \item The tests share one fit and are not independent; one item with large
#'     DIF also changes the statistics of the others.
#'   \item The screen does not refit after a flag: there is no iterative
#'     purification of the anchor set.
#'   \item A score test is local: it uses the slope and curvature of the
#'     log-likelihood at the fitted model. A large effect, especially when the
#'     fitted model is far from it, can be understated. A warning says when the
#'     observed information of a test is not positive definite there (then
#'     `statistic_ML` and `epc` are `NA`); refit with the effect added before
#'     concluding that there is none.
#'   \item Choosing anchors or effects from the screen and then testing them on
#'     the same data is post-selection inference; the follow-up p-values are too
#'     small. Choose anchors on substantive grounds or from independent data,
#'     treat flags as hypotheses, and report how much the conclusions depend on
#'     the anchors.
#' }
#'
#' @section Multiple testing:
#' `p_adj` adjusts across the rows returned, so the family is set by
#' `candidates` and `by`: `by = "item"` gives fewer tests with more degrees of
#' freedom than `by = "parameter"`. The default Holm adjustment controls the
#' familywise error rate and is conservative with many tests. For a screen, in
#' which some false flags are acceptable, `adjust = "BH"` controls the false
#' discovery rate under positive dependence, `"BY"` under any dependence. Each
#' adjustment keeps its error rate only if the individual p-values are
#' calibrated far in the tail (Holm: at \eqn{\alpha/m} for \eqn{m} tests); see
#' *Which statistic*.
#'
#' @section Which statistic:
#' Under a correct model both statistics have the same chi-square limit. The
#' robust statistic (default) keeps its chi-square limit when the distributional
#' assumptions are wrong (under the usual regularity conditions); it then tests
#' whether the effect is zero in the extended model that fits best. It is the
#' counterpart of MLR standard errors and scaled likelihood-ratio tests. A large
#' difference between `statistic` and `statistic_ML` points to misspecification
#' or to too little information for the asymptotic distribution.
#'
#' In a simulation without DIF (one factor, six ordinal or six continuous items,
#' a continuous and a binary moderator, moderated factor mean and variance;
#' N = 250, 500 and 1000; 1000 replications each), the robust statistic was
#' close to its nominal level or conservative for ordinal items: rejection rates
#' of single tests at .05 were .030 to .052 by parameter type, and Holm-adjusted
#' familywise error rates .021 to .058. For continuous items it was close to
#' nominal from N = 500 on (.048 to .061, the highest for residual-variance
#' moderation; familywise .043 to .048) and slightly liberal at N = 250 (.052 to
#' .068; familywise .065 to .066). For intercept moderation at N = 250 the
#' likelihood-ratio test was equally liberal (.058 in 3000 replications). The
#' model-based statistic was liberal for loading moderation of ordinal items up
#' to N = 500 (.059 to .072), more than the likelihood-ratio test (.059 at
#' N = 250), with familywise error rates up to .090. Use `se = "ML"` only with a
#' reason. With a residual correlation between two ordinal items in the model
#' (N = 500; \eqn{\rho} = .3, or \eqn{\rho} = 0 with its variance at the bound
#' in about half of the fits; 1000 replications each), the robust statistic's
#' rejection rates at .05 were .045 to .049, as without the pair, and the
#' Holm-adjusted familywise error rates .028 to .035. The simulation code and
#' results are in
#' `system.file("examples", "score_test_calibration", package = "MoFIA")`.
#'
#' @param fit A fitted `mofia` object (the restricted model).
#' @param candidates Character vector of parameter names to test (in the
#'   naming of [mofia_model()], e.g. `"beta[Aliens,Age]"`). Default: all
#'   moderation effects the model does not contain: loading and
#'   threshold/intercept moderation for every item, residual-variance
#'   moderation for continuous items, factor mean and variance moderation, and
#'   correlation moderation (two factors). Marker loadings are never
#'   candidates. Naming a spacing slope explicitly, e.g.
#'   `"gap[y2,2,x]"` for the first gap, opts into testing that slope.
#' @param by `"parameter"` (one 1-df test per candidate) or `"item"` (one test
#'   per item and parameter type, jointly over all moderators, e.g. all
#'   threshold moderation of one item). For spacing, this groups the
#'   requested gaps and moderators of each item into one test.
#' @param se `"MLR"` (robust, default) or `"ML"` statistic for the p-values.
#' @param adjust Method for adjusted p-values across the tests, passed to
#'   [stats::p.adjust()] (one of [stats::p.adjust.methods]).
#' @param include_spacing If `TRUE` and `candidates` is omitted, include all
#'   omitted ordinal spacing slopes, including those on anchors. The default
#'   `FALSE` preserves the original family of tests and multiplicity correction.
#' @return A data frame (class `mofia_score_test`) sorted by the statistic, with columns `test`,
#'   `parameters`, `df`, `statistic`, `p`, `p_adj`, `statistic_ML` and (for
#'   single parameters) `epc`, or (for item groups) `not_tested`: the
#'   parameters of the group that cannot be tested on their own (without
#'   information, or aliased with the fitted parameters) and were left out of
#'   its test, or all of them if the rest cannot be tested jointly either.
#'   `df` counts the tested parameters (0, with an `NA` statistic, if none).
#'   `reason` says why candidates were not tested because of separation in the
#'   data, judged in the model with the candidate added: one that would have
#'   no finite estimate or would not be informed by the data (see
#'   `separation` in [mofia_model()]), or whose addition would leave a fitted
#'   parameter without an estimate. It also flags a spacing block with
#'   insufficient support in the data (`""` otherwise). Its row is kept.
#'   Whether a parameter can be tested is judged from the per-person scores and
#'   does not depend on the units of its moderator, nor on its origin when the
#'   parameter's baseline is free. A factor-mean candidate (baseline fixed at
#'   0), or a factor-variance candidate under variance identification, can get
#'   `df` 0 with a moderator far from 0; center the moderator.
#'   `print()` shows the first `n` rows with lavaan-style labels (`Aliens ~ Male`
#'   for threshold/intercept moderation, `UB =~ Aliens x Age` for loading
#'   moderation, `UB ~ Age` for factor-mean moderation); `as.data.frame()`
#'   gives all columns with the parameter names.
#' @references
#' Boos, D. D. (1992). On generalized score tests. *The American Statistician,
#' 46*(4), 327--333.
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession",
#'         "Sorcery", "HauntedPlaces")
#' scalar <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male")))
#' mofia_score_test(scalar, by = "item")
#' @details The fit must have converged (see [mofia()]) and have no separation
#'   (`$separation`: its likelihood has no finite maximum, and that the fit
#'   reached its supremum is not verified); otherwise the test is
#'   refused. It is also refused for a fit with a residual variance at a
#'   verified boundary (see [mofia()], *Residual variances at zero*), at which
#'   the scores cannot be taken in the usual way. Each test (parameter or item group) is checked for identification
#'   given the fitted model. Parameters of an item group that are not identified
#'   on their own are left out of the group's test; a test is reported as `NA`
#'   if it is (still) not identified, or if
#'   the log-likelihood is not finite within a finite-difference step of the
#'   estimates in the direction of one of its parameters.
#'
#'   A model without spacing slopes is screened using additive changes in
#'   threshold gaps. With existing spacing slopes, tests and expected changes
#'   use the fitted form (gaps or log gaps). Individual tests are local
#'   directions in the full item-by-moderator spacing block. They are withheld
#'   if the block cannot be fitted because of rank or empty-category problems.
#'   The calibration study above did not include spacing tests.
#' @export
mofia_score_test <- function(fit, candidates = NULL, by = c("parameter", "item"), se = c("MLR", "ML"),
                             adjust = "holm", include_spacing = FALSE) {
  by <- match.arg(by); se <- match.arg(se); adjust <- match.arg(adjust, stats::p.adjust.methods)
  if (!isTRUE(include_spacing) && !identical(include_spacing, FALSE))
    stop("'include_spacing' must be TRUE or FALSE.", call. = FALSE)
  if (!inherits(fit, "mofia")) stop("'fit' must be a fitted mofia object.")
  if (is.null(fit$vcov)) stop("No information matrix available: ", fit$se_note %||% "fit with compute_se = TRUE", ".", call. = FALSE)
  if (!isTRUE(fit$converged))
    stop("The fit has not converged; score tests need the maximum of the restricted model.", call. = FALSE)
  if (!is.null(fit$separation))
    stop(sprintf(paste0("The fit has separation (%s; see $separation): its likelihood has no finite maximum, and the ",
                        "supremum that the fit approaches is not verified, so score tests (evaluated at the maximum of ",
                        "the restricted model) are not available."),
                 paste(unique(fit$separation$item), collapse = ", ")), call. = FALSE)
  if (!is.null(fit$boundary))
    stop(sprintf(paste0("The fit has the residual variance of %s at 0 (a verified boundary; see $heywood_parameters). ",
                        "Score tests differentiate the likelihood at the estimates, where these variances are held at ",
                        "the boundary; they are not available for such a fit in this version. A likelihood-ratio test ",
                        "(mofia_lrt()) compares the models instead."),
                 paste(.heywood_label(fit), collapse = ", ")), call. = FALSE)
  if (!is.null(fit$large_shift))
    warning(sprintf(paste0("The fit has a large threshold shift (%s) that may diverge; if the responses are ",
                           "separated, the score tests are not valid."),
                    paste(fit$large_shift$parameters, collapse = "; ")), call. = FALSE)
  model <- fit$model
  # A named candidate opts into that test even when the automatic screen excludes spacing.
  gaps <- if (is.null(candidates)) include_spacing else any(startsWith(as.character(candidates), "gap["), na.rm = TRUE)
  full <- .full_moderation(model, include_spacing = gaps)
  if (is.null(candidates)) candidates <- setdiff(full$par$name, model$par$name)
  candidates <- unique(candidates)
  if (!length(candidates)) stop("No candidate parameters to test.")
  inmod <- intersect(candidates, model$par$name)
  if (length(inmod)) stop("Already in the model: ", paste(inmod, collapse = ", "))
  ext <- .add_params(model, candidates, full)
  pc <- ext$par[match(candidates, ext$par$name), ]     # residual-variance moderation of an item at its boundary
  at_hw <- pc$block == "omega" & model$items[pc$item] %in% fit$heywood
  if (any(at_hw))
    warning(sprintf(paste0("Heywood case: the residual variance of %s is practically 0 (possibly at the boundary, not ",
                           "verified for this model), so the score test of %s may not be valid."),
                    paste(sprintf("'%s'", unique(model$items[pc$item[at_hw]])), collapse = ", "),
                    paste(candidates[at_hw], collapse = ", ")), call. = FALSE)
  miss <- setdiff(candidates, ext$par$name)
  if (length(miss)) stop("Not valid candidate parameter(s): ", paste(miss, collapse = ", "))

  th <- stats::setNames(numeric(nrow(ext$par)), ext$par$name)
  th[names(fit$coefficients)] <- fit$coefficients
  nodes <- .mofia_nodes(fit$nq, ext$D)
  # scores, or NULL where the likelihood is not finite (see .ll_ok)
  sc <- function(t) { v <- .mofia_ll(t, ext, fit$link, nodes, scores = TRUE, adapt = fit$adapt); if (.ll_ok(v)) attr(v, "scores") }
  S <- sc(th)
  if (is.null(S)) stop("The log-likelihood is not finite at the estimates of the fit; no score tests.", call. = FALSE)
  U <- colSums(S)
  p0 <- names(fit$coefficients)
  # columns of the Hessian in the candidate directions (central differences of the analytic gradient);
  # NA where the likelihood is not finite within a step, so that the tests of that candidate are NA
  H <- matrix(0, length(th), length(candidates), dimnames = list(names(th), candidates))
  hs <- stats::setNames(.fd_steps(th, ext), names(th))
  for (a in candidates) {
    h <- hs[[a]]; e <- stats::setNames(numeric(length(th)), names(th)); e[a] <- h
    sp <- sc(th + e); sm <- sc(th - e)
    H[, a] <- if (is.null(sp) || is.null(sm)) NA_real_ else (colSums(sp) - colSums(sm)) / (2 * h)
  }
  A00inv <- fit$vcov$exact$ML[p0, p0]
  Aa0 <- -t(H[p0, , drop = FALSE]); Aaa <- -H[candidates, , drop = FALSE]; Aaa <- (Aaa + t(Aaa)) / 2
  # B from the per-person scores decides which candidates are testable (identification and support do not depend on
  # clustering); with clustered data the robust statistic uses the cluster meat Bc instead (see .meat)
  B <- crossprod(S)
  Bc <- if (is.null(model$cluster)) B else .meat(S, model)
  if (se == "ML" && !is.null(model$cluster))
    warning("ML score tests assume independent cases; with clustered data, use se = \"MLR\".", call. = FALSE)

  # each candidate's score variance after removing its own baseline parameters, if they are in the model (thresholds
  # or intercept for threshold moderation, the baseline loading for loading moderation, the baseline log residual
  # variance, the baseline log factor variance under marker identification, the baseline correlation); adding a
  # constant to a moderator moves only that part. The residual is computed from the per-person scores by QR (not by
  # subtracting cross-products, which leaves rounding residue): a candidate explained exactly by its baseline, e.g.
  # an item answered only by cases with the same moderator value, is then recognised as not testable.
  pe <- ext$par; raw <- stats::setNames(diag(B)[candidates], candidates); own_var <- raw
  for (a in candidates) {
    k <- match(a, pe$name); b <- pe$block[k]
    base <- pe$name[pe$name %in% p0 & pe$item %in% pe$item[k] &
                    (if (b == "beta") pe$block %in% c("tau", "nu0")
                     else if (b == "gap") pe$block == "tau"
                     else if (b == "lambda1") pe$block == "lambda0" & pe$factor %in% pe$factor[k]
                     else if (b == "omega") pe$block == "omega0"
                     else if (b == "delta") pe$block == "delta0" & pe$factor %in% pe$factor[k]
                     else if (b == "r1") pe$block == "r0" & pe$pair %in% pe$pair[k] else FALSE)]
    if (length(base)) own_var[a] <- sum(qr.resid(qr(S[, base, drop = FALSE]), S[, a])^2)
  }
  explained <- own_var <= 1e-16 * raw                    # exactly explained by the baseline (rounding residue only)
  groups <- if (by == "parameter") as.list(candidates) else split(candidates, .candidate_group(candidates, full))
  # separation judged in the model with each group added: a candidate that would diverge or not be informed, or that
  # would leave a fitted parameter without an estimate, is not tested (its row stays, with the reason)
  sep_reason <- function(a) {
    fl <- .candidate_separation(model, ext, a); if (is.null(fl)) return(list(drop = character(0), why = ""))
    nuis <- setdiff(fl$parameters, a)
    if (length(nuis))
      return(list(drop = a, why = sprintf("adding it leaves %s without an estimate (separation)", paste(nuis, collapse = ", "))))
    hit <- intersect(a, fl$parameters)
    list(drop = hit, why = if (length(hit)) sprintf("%s: %s if added (separation)", paste(hit, collapse = ", "),
                                                    paste(unique(fl$role[fl$parameters %in% hit]), collapse = ", ")) else "")
  }
  one <- function(a) {
    K <- Aa0[a, , drop = FALSE] %*% A00inv                    # q x p0
    M <- Aaa[a, a, drop = FALSE] - K %*% t(Aa0[a, , drop = FALSE])
    Ut <- U[a] - drop(K %*% U[p0])
    Dm <- cbind(-K, diag(length(a)))
    V <- Dm %*% B[c(p0, a), c(p0, a)] %*% t(Dm)
    na <- list(df = length(a), MLR = NA_real_, ML = NA_real_, epc = NA_real_, not_tested = "", indefinite = FALSE,
               robust_why = "")
    if (!all(is.finite(V)) || !all(is.finite(M))) return(na)
    # Testability from the per-person scores, not from the observed curvature (which can be indefinite at the
    # restricted estimates of a misspecified model): a candidate aliased with the fitted parameters, or without any
    # information, has an efficient score of 0 for every person, so V is 0 in its direction. Relative to the
    # candidate's own score variance after removing its item's baseline parameters (own_var), which does not depend
    # on the units or the origin of its moderator.
    den <- own_var[a]; sb <- sqrt(pmax(den, 0)); ss <- outer(sb, sb)
    own <- !(den > 0) | explained[a] | diag(V) / den <= 1e-8   # not testable on its own
    if (any(own)) {                                       # test the others; say which were left out
      if (all(own)) { na$df <- 0; na$not_tested <- paste(a, collapse = ", "); return(na) }
      r <- one(a[!own]); r$not_tested <- paste(c(a[own], if (nzchar(r$not_tested)) r$not_tested), collapse = ", ")
      return(r)
    }
    Vs <- V / ss; Vs <- (Vs + t(Vs)) / 2; Us <- Ut / sb
    if (min(eigen(Vs, symmetric = TRUE, only.values = TRUE)$values) <= 1e-8) {   # only jointly not testable
      na$df <- 0; na$not_tested <- paste(a, collapse = ", "); return(na)
    }
    robust_why <- ""
    if (is.null(model$cluster)) {
      T_r <- tryCatch(drop(t(Us) %*% solve(Vs, Us)), error = function(e) NA_real_)
    } else {
      # cluster-robust: the covariance of the efficient cluster score sums, which needs enough independent clusters.
      # Singular relative to its own scale (rank), or relative to the per-person version Vs: the eigenvalues of
      # Vs^-1/2 Vc Vs^-1/2 are design effects, and one near 0 (e.g. clusters with the same score sums) is rounding
      # residue, which would give an arbitrarily large statistic; a check of Vc alone cannot see this for one parameter
      Vc <- Dm %*% Bc[c(p0, a), c(p0, a)] %*% t(Dm); Vc <- Vc / ss; Vc <- (Vc + t(Vc)) / 2
      deff <- function() {
        Ri <- backsolve(chol(Vs), diag(length(a)))
        min(eigen(crossprod(Ri, Vc %*% Ri), symmetric = TRUE, only.values = TRUE)$values)
      }
      robust_why <- .cluster_too_few(model, length(a)) %||%
        (if (!all(is.finite(Vc)) || min(eigen(Vc, symmetric = TRUE, only.values = TRUE)$values) <= 1e-8 *
             max(abs(diag(Vc))) || tryCatch(deff(), error = function(e) 0) <= 1e-8)
           "the cluster-robust covariance of these scores is singular (too few independent clusters, or no variation between them)"
         else "")
      T_r <- if (nzchar(robust_why)) NA_real_ else tryCatch(drop(t(Us) %*% solve(Vc, Us)), error = function(e) NA_real_)
    }
    # the model-based statistic and the EPC need the observed efficient information M to be positive definite
    Ms <- M / ss; Ms <- (Ms + t(Ms)) / 2
    pd <- min(eigen(Ms, symmetric = TRUE, only.values = TRUE)$values) > 1e-8
    T_ml <- if (pd) tryCatch(drop(t(Us) %*% solve(Ms, Us)), error = function(e) NA_real_) else NA_real_
    epc <- if (pd && length(a) == 1) tryCatch(drop(solve(Ms, Us)) / sb, error = function(e) NA_real_) else NA_real_
    list(df = length(a), MLR = unname(T_r), ML = unname(T_ml), epc = unname(epc), not_tested = "", indefinite = !pd,
         robust_why = robust_why)
  }
  res <- lapply(groups, function(a) {
    sr <- if (any(ext$spacing_mod)) .candidate_spacing_support(model, ext, a)
    remaining <- setdiff(a, sr$drop)
    if (length(remaining)) {
      sep <- sep_reason(remaining)
      if (is.null(sr)) sr <- sep
      else if (length(sep$drop)) {
        sr$drop <- c(sr$drop, sep$drop)
        sr$why <- paste(sr$why, sep$why, sep = "; ")
      }
    }
    if (!length(sr$drop)) return(c(one(a), reason = ""))
    if (all(a %in% sr$drop))
      return(list(df = 0, MLR = NA_real_, ML = NA_real_, epc = NA_real_, not_tested = paste(a, collapse = ", "),
                  indefinite = FALSE, reason = sr$why))
    r <- one(setdiff(a, sr$drop))
    r$not_tested <- paste(c(sr$drop, if (nzchar(r$not_tested)) r$not_tested), collapse = ", ")
    c(r, reason = sr$why)
  })
  lab <- if (by == "parameter") candidates else names(groups)
  indef <- lab[vapply(res, `[[`, TRUE, "indefinite")]
  if (length(indef))
    warning(sprintf(paste0("The observed information of %s is not positive definite at the estimates of the fit, so its ",
                           "model-based statistic and EPC are NA. The fitted model is then far from these effects, and ",
                           "the score test can understate them; check with a likelihood-ratio or Wald test of the ",
                           "model with the effect added."), paste(indef, collapse = ", ")), call. = FALSE)
  out <- data.frame(test = lab, parameters = vapply(groups, paste, "", collapse = ", "),
                    df = vapply(res, `[[`, 1, "df"), statistic = vapply(res, `[[`, 1, se),
                    statistic_ML = vapply(res, `[[`, 1, "ML"), epc = vapply(res, `[[`, 1, "epc"),
                    not_tested = vapply(res, `[[`, "", "not_tested"),
                    reason = vapply(res, function(r) paste(Filter(nzchar, c(r$reason, if (se == "MLR") r$robust_why)),
                                                           collapse = "; "), ""),
                    stringsAsFactors = FALSE)
  out$p <- stats::pchisq(out$statistic, out$df, lower.tail = FALSE)
  out$p_adj <- stats::p.adjust(out$p, method = adjust)
  out <- out[order(-out$statistic), c("test", "parameters", "df", "statistic", "p", "p_adj", "statistic_ML", "epc",
                                      "not_tested", "reason")]
  if (by == "item") out$epc <- NULL else out$not_tested <- NULL
  rownames(out) <- NULL
  # lavaan-style labels for print(), from the parameter table of the model with the candidates, of the tested
  # parameters of each group. The key (.score_key) holds the tested and the untested parameters, which determine
  # the label: a row of another result (rbind, bind_rows) can miss its label but cannot get a wrong one
  nt <- if (by == "item") vapply(res, `[[`, "", "not_tested") else rep("", length(res))
  labels <- stats::setNames(vapply(seq_along(groups), function(g) {
    a <- setdiff(groups[[g]], strsplit(res[[g]]$not_tested, ", ", fixed = TRUE)[[1]])
    if (!length(a)) a <- groups[[g]]                    # none tested (df 0): labelled by all of them
    r <- ext$par[match(a, ext$par$name), , drop = FALSE]
    if (r$block[1] == "gap" && length(unique(r$k)) > 1)
      return(paste(.par_labels(r, ext)$inline, collapse = ", "))
    .par_label(r$block[1], r$item[1], r$factor[1], r$pair[1], r$k[1],
               paste(ext$moderators[r$mod], collapse = " + "), ext, r$name[1])[3]
  }, ""), .score_key(vapply(groups, paste, "", collapse = ", "), nt))
  structure(out, se = se, adjust = adjust, n_tests = sum(!is.na(out$p)), labels = labels,
            class = c("mofia_score_test", "data.frame"))
}

.score_key <- function(parameters, not_tested) paste(parameters, not_tested, sep = " | ")

# the columns print.mofia_score_test() needs, per parameter or per item group
.score_cols <- function(x) {
  base <- c("test", "parameters", "df", "statistic", "p", "p_adj")
  all(base %in% names(x)) && xor("epc" %in% names(x), "not_tested" %in% names(x))
}

#' @rdname mofia_score_test
#' @param x A `mofia_score_test` object.
#' @param n Number of rows to print (the largest statistics first).
#' @param digits Decimal places of the expected parameter changes.
#' @param ... Not used.
#' @export
print.mofia_score_test <- function(x, n = 20, digits = 3, ...) {
  if (!.score_cols(x)) return(NextMethod())
  item <- "not_tested" %in% names(x)
  cat(sprintf("Score tests of moderation effects not in the model%s\n",
              if (item) ", per item and parameter type (jointly over the moderators)" else ""))
  if (!is.null(attr(x, "se")))
    cat(sprintf("%s statistic; p_adj: %s adjustment over the %d tests with a p-value\n", attr(x, "se"), attr(x, "adjust"),
                attr(x, "n_tests")))
  cat("\n")
  if (!nrow(x)) { cat("(no tests)\n"); return(invisible(x)) }
  k <- seq_len(max(0, min(nrow(x), n)))
  key <- .score_key(x$parameters, if (item) x$not_tested else "")
  lab <- unname(attr(x, "labels")[key]); lab[is.na(lab)] <- x$test[is.na(lab)]
  cols <- data.frame(statistic = formatC(x$statistic, digits = 2, format = "f"), stringsAsFactors = FALSE)
  if (item) cols$df <- as.character(x$df)
  cols$p <- format.pval(x$p, digits = 2, eps = 1e-4); cols$p_adj <- format.pval(x$p_adj, digits = 2, eps = 1e-4)
  if ("epc" %in% names(x)) cols$epc <- formatC(x$epc, digits = digits, format = "f")
  if (length(k)) .print_rows(lab[k], cols[k, , drop = FALSE])
  if (nrow(x) > length(k)) cat(sprintf("... %d more; print(x, n = Inf) shows all\n", nrow(x) - length(k)))
  # a row's reason: why (some of) its parameters were not tested (spacing support, separation) and, appended after
  # "; ", why its cluster-robust statistic was not computed (the ML statistic was); reported separately
  rs <- if ("reason" %in% names(x)) x$reason[k] else rep("", length(k))
  rs[is.na(rs)] <- ""
  parts <- strsplit(rs, "; ", fixed = TRUE)
  is_cl <- function(p) grepl("cluster-robust", p, fixed = TRUE)
  other <- vapply(parts, function(p) paste(p[!is_cl(p)], collapse = "; "), "")
  robust_row <- vapply(parts, function(p) any(is_cl(p)), NA)
  robust <- unique(unlist(lapply(parts, function(p) p[is_cl(p)])))
  nt <- if (item) x$not_tested[k][!is.na(x$not_tested[k]) & nzchar(x$not_tested[k])] else character(0)
  sep_rows <- other[nzchar(other)]
  nt <- setdiff(nt, nt[nt %in% x$not_tested[k][nzchar(other)]])
  if (length(nt)) cat("Not tested, as not identified on their own: ", paste(nt, collapse = ", "), "\n", sep = "")
  spacing <- startsWith(sep_rows, "spacing block")
  if (any(spacing)) cat("Insufficient support for ", paste(sep_rows[spacing], collapse = "; "), "\n", sep = "")
  if (any(!spacing)) cat("Not tested because of separation in the data: ", paste(sep_rows[!spacing], collapse = "; "), "\n", sep = "")
  if (length(robust))
    cat("No robust statistic: ", paste(robust, collapse = "; "), ". The model-based statistic (statistic_ML) is ",
        "still computed, but assumes independent cases.\n", sep = "")
  if (any(is.na(x$statistic[k]) & !is.na(x$test[k]) & !robust_row)) cat("NA: cannot be tested in this model, e.g. the effects of an anchor item, or a factor-mean or -variance",
      "effect of a moderator far from 0 (center it); see ?mofia_score_test.\n")
  more <- c(parameters = "the parameter names (column parameters)", statistic_ML = "the ML statistic (statistic_ML)")
  more <- more[names(more) %in% names(x)]
  if (length(more)) cat(sprintf("The result also holds %s.\n", paste(more, collapse = " and ")))
  invisible(x)
}

# subsets keep the attributes that print() uses; without the columns it needs, a plain data frame
#' @export
`[.mofia_score_test` <- function(x, ...) {
  a <- attributes(x)[c("se", "adjust", "n_tests", "labels")]
  out <- NextMethod()
  if (!is.data.frame(out)) return(out)
  if (!.score_cols(out)) return(.plain_score(out))
  for (k in names(a)) attr(out, k) <- a[[k]]
  out
}

.plain_score <- function(x) {
  x <- as.data.frame(x)
  for (k in c("se", "adjust", "n_tests", "labels")) attr(x, k) <- NULL
  x
}

# results of different calls (another family of tests, statistic or adjustment) do not form one result
#' @export
rbind.mofia_score_test <- function(..., deparse.level = 1)
  do.call(rbind, c(lapply(list(...), function(a) if (inherits(a, "mofia_score_test")) .plain_score(a) else a),
                   deparse.level = deparse.level))

# all moderation effects a model could have but does not
.full_moderation <- function(model, include_spacing = FALSE) {
  lm <- model$loading_mod; lm[] <- TRUE; lm <- lm & array(model$loadings, dim(lm))
  if (identical(model$identification, "marker"))
    for (d in seq_len(model$D)) lm[model$markers[d], d, ] <- FALSE
  tm <- model$threshold_mod; tm[] <- TRUE
  rm_ <- model$resvar_mod; rm_[model$cont, ] <- TRUE
  mm <- model$mean_mod; mm[] <- TRUE; vm <- model$var_mod; vm[] <- TRUE
  Dsub <- model$D - !is.null(model$rescor)           # the residual factor has no correlations to moderate
  cm <- model$cor_mod; if (Dsub == 2 || isTRUE(model$experimental_cor)) cm[] <- TRUE
  sm <- model$spacing_mod %||% (tm & FALSE)           # older models have no spacing fields
  form <- model$threshold_spacing %||% "constant"
  if (include_spacing && model$Q && any(model$K > 2L)) {
    if (!any(sm)) form <- "linear"
    sm[!model$cont & model$K > 2L, ] <- TRUE
  }
  .rebuild(model, loading_mod = lm, threshold_mod = tm, mean_mod = mm, var_mod = vm, cor_mod = cm,
           resvar_mod = rm_, spacing_mod = sm, threshold_spacing = form, check_identification = FALSE)
}

# model with the given moderation parameters added
# the model with the candidates added; their indices come from the parameter table of the fully moderated model
# (names are not parsed: items and formula terms may contain ',' or '[')
.add_params <- function(model, names, full = .full_moderation(model, any(startsWith(names, "gap[")))) {
  lm <- model$loading_mod; tm <- model$threshold_mod; mm <- model$mean_mod
  vm <- model$var_mod; cm <- model$cor_mod; rm_ <- model$resvar_mod
  sm <- model$spacing_mod %||% (tm & FALSE)
  pt <- full$par
  for (n in names) {
    k <- match(n, pt$name)
    if (is.na(k) || !pt$block[k] %in% c("lambda1", "beta", "gap", "gamma", "delta", "r1", "omega"))
      stop("Not a moderation parameter of this model: ", n, call. = FALSE)
    b <- pt$block[k]; j <- pt$item[k]; d <- pt$factor[k]; q <- pt$mod[k]
    if (b == "lambda1") lm[j, d, q] <- TRUE
    else if (b == "beta") tm[j, q] <- TRUE
    else if (b == "gap") sm[j, q] <- TRUE     # unrequested slopes in this block stay at zero
    else if (b == "gamma") mm[d, q] <- TRUE
    else if (b == "delta") vm[d, q] <- TRUE
    else if (b == "r1") cm[pt$pair[k], q] <- TRUE
    else rm_[j, q] <- TRUE
  }
  .rebuild(model, loading_mod = lm, threshold_mod = tm, mean_mod = mm, var_mod = vm, cor_mod = cm, resvar_mod = rm_,
           spacing_mod = sm, threshold_spacing = full$threshold_spacing, check_identification = FALSE)
}

# loadings fixed at 1 (not coefficients): markers, and the residual factor of a residual correlation (items x factors)
.fixed_loadings <- function(model) {
  f <- matrix(FALSE, model$P, model$D)
  if (identical(model$identification, "marker")) f[cbind(model$markers, seq_along(model$markers))] <- TRUE
  if (!is.null(model$rescor)) f[, model$rescor$factor] <- TRUE
  f
}

# The coefficients that separation would take from the model with the candidates 'a' added (see .separation_flags),
# judged on the extended pattern: a loading effect absent from the restricted model can lose its information only
# once added (when the item's thresholds depend on the moderator of an extreme group), and adding a threshold effect
# can make it diverge (and, with some codings, the item's thresholds too). NULL if nothing is flagged.
.candidate_separation <- function(model, ext, a) {
  tm <- model$threshold_mod; lm <- model$loading_mod; pt <- ext$par; touched <- integer(0)
  for (n in a) {
    k <- match(n, pt$name)
    if (pt$block[k] == "beta") tm[pt$item[k], pt$mod[k]] <- TRUE
    else if (pt$block[k] == "lambda1") lm[pt$item[k], pt$factor[k], pt$mod[k]] <- TRUE
    else next
    touched <- c(touched, pt$item[k])
  }
  # only the items the candidates change: the restricted fit has no separation (score tests refuse it otherwise)
  if (!length(touched)) return(NULL)
  .separation_flags(model$Y, model$X, tm, lm, model$loadings, .fixed_loadings(model), pt, model$items,
                    model$moderators, only = unique(touched))
}

# The full candidate model is for derivatives only. Judge the data support
# of one proposed block in the restricted model, including cases where it is
# the location effect that would make an existing gap block unsupported.
.candidate_spacing_support <- function(model, ext, a) {
  r <- ext$par[match(a, ext$par$name), , drop = FALSE]
  if (!r$block[1] %in% c("gap", "beta")) return(NULL)
  j <- r$item[1]
  tm <- model$threshold_mod
  sm <- model$spacing_mod %||% (tm & FALSE)
  if (r$block[1] == "beta" && !any(sm[j, ])) return(NULL)
  sm[-j, ] <- FALSE
  issue <- function(q) {
    if (r$block[1] == "gap") sm[j, q] <- TRUE else tm[j, q] <- TRUE
    z <- .spacing_issues(model$Y, model$X, tm, sm, model$items, model$moderators)
    paste(z$message[z$severity == "error"], collapse = " ")
  }
  q <- unique(r$mod)
  # Apply the same marginal exclusions to individual and grouped screens,
  # then check the remaining design for problems that arise only jointly.
  fail <- vapply(q, issue, "")
  bad <- nzchar(fail)
  drop <- a[r$mod %in% q[bad]]
  if (sum(!bad) > 1L) {
    joint <- issue(q[!bad])
    if (nzchar(joint)) { drop <- a; fail <- c(fail, joint) }
  }
  if (!length(drop)) return(NULL)
  list(drop = drop, why = paste0("spacing block ", paste(drop, collapse = ", "), " (",
                                 paste(unique(fail[nzchar(fail)]), collapse = "; "), ")"))
}

# group label: parameter type and item/factor (all moderators together)
# the by-item group of each candidate (item and parameter type), from the parameter table of the fully moderated model
.candidate_group <- function(names, full) {
  pt <- full$par[match(names, full$par$name), , drop = FALSE]; prefix <- sub("\\[.*", "", names)
  vapply(seq_along(names), function(i) switch(pt$block[i],
    lambda1 = sprintf("lambda1[%s,%s]", full$items[pt$item[i]], full$factors[pt$factor[i]]),
    r1 = sprintf("%s[%s]", prefix[i], rownames(full$cor_mod)[pt$pair[i]]),
    gamma = , delta = sprintf("%s[%s]", prefix[i], full$factors[pt$factor[i]]),
    sprintf("%s[%s]", prefix[i], full$items[pt$item[i]])), "")
}
