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
#' \eqn{B} the outer product of the per-person scores. The model-based statistic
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
#' Each test asks whether adding the effect improves the model as it is, with
#' every other item treated as invariant. A flag therefore says that an item
#' differs from the others, not that it has DIF in an absolute sense:
#' \itemize{
#'   \item The moderated factor mean and variance are estimated from all items
#'     the model treats as invariant. If several items have DIF in the same
#'     direction, the factor mean absorbs part of it: invariant items can then
#'     be flagged (with DIF of the opposite sign), and items with DIF missed.
#'   \item The tests share one fit and are not independent; one item with large
#'     DIF also changes the statistics of the others.
#'   \item The screen does not refit after a flag: there is no iterative
#'     purification of the anchor set.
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
#' robust statistic (default) also holds when the model is misspecified and
#' matches MLR standard errors and scaled likelihood-ratio tests. A large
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
#' reason. The simulation code and results are in
#' `system.file("examples", "score_test_calibration", package = "MoFIA")`.
#'
#' @param fit A fitted `mofia` object (the restricted model).
#' @param candidates Character vector of parameter names to test (in the
#'   naming of [mofia_model()], e.g. `"beta[Aliens,Age]"`). Default: all
#'   moderation effects the model does not contain: loading and
#'   threshold/intercept moderation for every item, residual-variance
#'   moderation for continuous items, factor mean and variance moderation, and
#'   correlation moderation (two factors). Marker loadings are never
#'   candidates.
#' @param by `"parameter"` (one 1-df test per candidate) or `"item"` (one test
#'   per item and parameter type, jointly over all moderators, e.g. all
#'   threshold moderation of one item).
#' @param se `"MLR"` (robust, default) or `"ML"` statistic for the p-values.
#' @param adjust Method for adjusted p-values across the tests, passed to
#'   [stats::p.adjust()].
#' @return A data frame sorted by the statistic, with columns `test`,
#'   `parameters`, `df`, `statistic`, `p`, `p_adj`, `statistic_ML` and (for
#'   single parameters) `epc`, or (for item groups) `not_tested`: the
#'   parameters of the group that are not identified on their own and were
#'   left out of its test (`df` counts the tested ones).
#' @references
#' Boos, D. D. (1992). On generalized score tests. *The American Statistician,
#' 46*(4), 327--333.
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession",
#'         "Sorcery", "HauntedPlaces")
#' scalar <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male")))
#' mofia_score_test(scalar, by = "item")
#' @details The fit must have converged (see [mofia()]); otherwise the test is
#'   refused. Each test (parameter or item group) is checked for identification
#'   given the fitted model. Parameters of an item group that are not identified
#'   on their own are left out of the group's test; a test is reported as `NA`
#'   if it is (still) not identified, or if
#'   the log-likelihood is not finite within a finite-difference step of the
#'   estimates in the direction of one of its parameters.
#' @export
mofia_score_test <- function(fit, candidates = NULL, by = c("parameter", "item"), se = c("MLR", "ML"),
                             adjust = "holm") {
  by <- match.arg(by); se <- match.arg(se)
  if (!inherits(fit, "mofia")) stop("'fit' must be a fitted mofia object.")
  if (is.null(fit$vcov)) stop("No information matrix available: ", fit$se_note %||% "fit with compute_se = TRUE", ".", call. = FALSE)
  if (!isTRUE(fit$converged))
    stop("The fit has not converged; score tests need the maximum of the restricted model.", call. = FALSE)
  if (!is.null(fit$separation))
    warning(sprintf("The fit has separation (%s): estimates that diverge, so the score tests are not valid.",
                    paste(unique(fit$separation$parameters), collapse = "; ")), call. = FALSE)
  model <- fit$model
  if (is.null(candidates)) candidates <- .all_candidates(model)
  candidates <- unique(candidates)
  if (!length(candidates)) stop("No candidate parameters to test.")
  inmod <- intersect(candidates, model$par$name)
  if (length(inmod)) stop("Already in the model: ", paste(inmod, collapse = ", "))
  ext <- .add_params(model, candidates)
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
  B <- crossprod(S)

  groups <- if (by == "parameter") as.list(candidates) else split(candidates, .candidate_group(candidates))
  one <- function(a) {
    K <- Aa0[a, , drop = FALSE] %*% A00inv                    # q x p0
    M <- Aaa[a, a, drop = FALSE] - K %*% t(Aa0[a, , drop = FALSE])
    Ut <- U[a] - drop(K %*% U[p0])
    Dm <- cbind(-K, diag(length(a)))
    V <- Dm %*% B[c(p0, a), c(p0, a)] %*% t(Dm)
    # Identification of the candidates given the fitted parameters: the information
    # left after conditioning (M) relative to the candidates' own information (Aaa),
    # i.e. M scaled by sqrt(diag(Aaa)), not by its own diagonal (which would hide a
    # candidate whose information is all explained by the fitted parameters). The
    # ratio does not depend on the units of the candidates or of the fitted parameters.
    na <- list(df = length(a), MLR = NA_real_, ML = NA_real_, epc = NA_real_, not_tested = "")
    sa <- diag(Aaa[a, a, drop = FALSE])
    if (!all(is.finite(M)) || !all(is.finite(sa) & sa > 0)) return(na)
    sa <- sqrt(sa); ss <- outer(sa, sa)
    Ms <- M / ss; Ms <- (Ms + t(Ms)) / 2
    if (min(eigen(Ms, symmetric = TRUE, only.values = TRUE)$values) <= 1e-8) {
      # not identified given the model. Candidates of a group that are not identified on their own (no information
      # left after conditioning on the fitted parameters, the criterion of a single-parameter test) are dropped and
      # the others tested; a group that is only jointly not identified is not tested
      own <- diag(Ms) <= 1e-8
      if (length(a) > 1 && any(own) && !all(own)) {
        r <- one(a[!own]); r$not_tested <- paste(a[own], collapse = ", "); return(r)
      }
      return(na)
    }
    Us <- Ut / sa; Vs <- V / ss
    T_ml <- tryCatch(drop(t(Us) %*% solve(Ms, Us)), error = function(e) NA_real_)
    T_r <- tryCatch(drop(t(Us) %*% solve(Vs, Us)), error = function(e) NA_real_)
    epc <- if (length(a) == 1) tryCatch(drop(solve(Ms, Us)) / sa, error = function(e) NA_real_) else NA_real_
    list(df = length(a), MLR = unname(T_r), ML = unname(T_ml), epc = unname(epc), not_tested = "")
  }
  res <- lapply(groups, one)
  lab <- if (by == "parameter") candidates else names(groups)
  out <- data.frame(test = lab, parameters = vapply(groups, paste, "", collapse = ", "),
                    df = vapply(res, `[[`, 1, "df"), statistic = vapply(res, `[[`, 1, se),
                    statistic_ML = vapply(res, `[[`, 1, "ML"), epc = vapply(res, `[[`, 1, "epc"),
                    not_tested = vapply(res, `[[`, "", "not_tested"), stringsAsFactors = FALSE)
  out$p <- stats::pchisq(out$statistic, out$df, lower.tail = FALSE)
  out$p_adj <- stats::p.adjust(out$p, method = adjust)
  out <- out[order(-out$statistic), c("test", "parameters", "df", "statistic", "p", "p_adj", "statistic_ML", "epc",
                                      "not_tested")]
  if (by == "item") out$epc <- NULL else out$not_tested <- NULL
  rownames(out) <- NULL
  attr(out, "se") <- se
  out
}

# all moderation effects a model could have but does not
.all_candidates <- function(model) {
  lm <- model$loading_mod; lm[] <- TRUE; lm <- lm & array(model$loadings, dim(lm))
  if (identical(model$identification, "marker"))
    for (d in seq_len(model$D)) lm[model$markers[d], d, ] <- FALSE
  tm <- model$threshold_mod; tm[] <- TRUE
  rm_ <- model$resvar_mod; rm_[model$cont, ] <- TRUE
  mm <- model$mean_mod; mm[] <- TRUE; vm <- model$var_mod; vm[] <- TRUE
  Dsub <- model$D - !is.null(model$rescor)           # the residual factor has no correlations to moderate
  cm <- model$cor_mod; if (Dsub == 2 || isTRUE(model$experimental_cor)) cm[] <- TRUE
  full <- .rebuild(model, loading_mod = lm, threshold_mod = tm, mean_mod = mm, var_mod = vm, cor_mod = cm,
                   resvar_mod = rm_, check_identification = FALSE)
  setdiff(full$par$name, model$par$name)
}

# model with the given moderation parameters added
.add_params <- function(model, names) {
  lm <- model$loading_mod; tm <- model$threshold_mod; mm <- model$mean_mod
  vm <- model$var_mod; cm <- model$cor_mod; rm_ <- model$resvar_mod
  for (n in names) {
    b <- sub("\\[.*", "", n); a <- strsplit(sub(".*\\[(.*)\\]", "\\1", n), ",")[[1]]
    ok <- tryCatch({
      if (b == "lambda1") lm[a[1], a[2], a[3]] <- TRUE
      else if (b == "beta") tm[a[1], a[2]] <- TRUE
      else if (b == "gamma") mm[a[1], a[2]] <- TRUE
      else if (b == "delta") vm[a[1], a[2]] <- TRUE
      else if (b %in% c("zcor1", "cov1")) cm[paste(a[1], a[2], sep = ","), a[3]] <- TRUE
      else if (b == "omega") rm_[a[1], a[2]] <- TRUE
      else stop()
      TRUE
    }, error = function(e) FALSE)
    if (!ok) stop("Not a moderation parameter of this model: ", n)
  }
  .rebuild(model, loading_mod = lm, threshold_mod = tm, mean_mod = mm, var_mod = vm, cor_mod = cm, resvar_mod = rm_,
           check_identification = FALSE)
}

# group label: parameter type and item/factor (all moderators together)
.candidate_group <- function(names) {
  b <- sub("\\[.*", "", names); a <- strsplit(sub(".*\\[(.*)\\]", "\\1", names), ",")
  vapply(seq_along(names), function(i) {
    k <- a[[i]]
    switch(b[i], lambda1 = sprintf("lambda1[%s,%s]", k[1], k[2]), zcor1 = , cov1 = sprintf("%s[%s,%s]", b[i], k[1], k[2]),
           sprintf("%s[%s]", b[i], k[1]))
  }, "")
}
