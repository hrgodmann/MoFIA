# Invariance sequence -----------------------------------------------------------------

#' Fit and compare the scalar, metric and configural models
#'
#' Fits the usual invariance sequence with the same anchor items and compares
#' the models with [anova.mofia()]:
#' \itemize{
#'   \item **scalar**: no loading or threshold/intercept depends on the
#'     moderators;
#'   \item **metric**: the common threshold shift or intercept of each
#'     non-anchor item depends on every moderator. Optionally the gaps
#'     between consecutive ordinal thresholds also depend on moderators.
#'   \item **configural**: in addition, the loadings of all items except the
#'     anchors depend on all moderators.
#' }
#' Everything else (factor means, variances and correlations, residual
#' variances of continuous items, identification) is specified once, through
#' `...`, and is the same in all three models.
#'
#' For ordinal items with the default `threshold_spacing = "constant"`, the
#' metric and configural models moderate one common shift of all thresholds
#' per item and moderator. This is not the multigroup ordinal metric model of
#' Mplus or lavaan, which frees every threshold in each group: the number of
#' parameters and the log-likelihoods differ. With a 0/1 group moderator and
#' one anchor per factor, `threshold_spacing = "linear"` or `"loglinear"` (the
#' two are equivalent for a 0/1 moderator) and the default `spacing_moderation`
#' fit that model: the anchor's invariant average threshold takes the place of
#' the fixed factor mean. A second anchor adds a restriction that the Mplus
#' sequence does not make (its average threshold, and in the configural model
#' its loading, invariant too). With several factors, the Mplus multigroup
#' models also let the factor correlations differ between the groups; set
#' `cor_moderation` to match. Whether the spacing is constant is itself a
#' hypothesis: compare a constant-spacing fit with a spacing fit
#' ([mofia_lrt()]), or screen with [mofia_score_test()] and
#' `include_spacing = TRUE`. With
#' constant spacing, a change in the spacing of an item's thresholds can show
#' up as loading DIF in the configural model. Freeing an anchor's gaps keeps
#' its average threshold invariant by construction (the gap effects are
#' centered), so the anchor still fixes the location; this alone does not
#' establish that the whole model is identified. `print()` and `summary()`
#' name the items with moderated spacing but invariant loading and average
#' threshold.
#'
#' The anchors define the scale on which the moderated factor means and
#' variances are compared, and all DIF effects are relative to them (see
#' [mofia_model()], *Identification*). Choose them on substantive grounds or
#' from independent data; choosing them from the same data (for example with
#' [mofia_score_test()]) is post-selection inference.
#'
#' @param data A data frame with the items and moderators.
#' @param anchors Names of the anchor items. Their loadings and average
#'   thresholds or intercepts are invariant in all three models. Each factor
#'   needs at least one anchor, and at least one item must not be an anchor.
#' @param ... Arguments of [mofia_model()] other than `loading_moderation` and
#'   `threshold_moderation`, which this function sets: `items`, `model` or `loadings`,
#'   `moderators`, `continuous`, `resvar_moderation`, `mean_moderation`, `var_moderation`, `cor_moderation`,
#'   `identification`, `markers`, and so on. With
#'   `identification = "marker"`, the markers must be anchors; by default each
#'   factor's first anchor is its marker.
#' @param fit_args A list of further arguments for [mofia()], used for all three
#'   models (e.g. `list(link = "probit", starts = 5, threads = 4)`).
#' @param scaled,information Passed to [anova.mofia()].
#' @param threshold_spacing `"constant"` (default) keeps threshold spacings
#'   invariant throughout. With `"linear"` or `"loglinear"` (see
#'   [mofia_model()]), the metric and configural models allow spacing DIF.
#'   The scalar model always fixes the spacing slopes to zero.
#' @param spacing_moderation Optional restriction on the spacing slopes of
#'   the metric and configural models, specified as in [mofia_model()].
#'   With a nonconstant spacing form the default here includes **all**
#'   ordinal items with at least three categories, including anchors.
#'   This lets an anchor define the origin by its average threshold while
#'   allowing its threshold spacings to change. To hold every threshold of
#'   an anchor invariant, specify only the eligible non-anchor items.
#' @return An object of class `mofia_invariance`: a list with the fits
#'   `scalar`, `metric` and `configural` (`NULL` if a model could not be
#'   fitted; the reason is in `errors`), `anova` (the comparison of the
#'   converged fits, or `NULL`), `comparison_note` (why there is no
#'   comparison), `anchors` and `errors` (why a model could not be built or
#'   fitted; the other models are kept). Warnings from fitting a model name
#'   that model.
#' @seealso [mofia_model()], [mofia()], [anova.mofia()], [mofia_score_test()]
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession",
#'         "Sorcery", "HauntedPlaces")
#' \donttest{
#' # fits three models
#' inv <- mofia_invariance(parabelief, anchors = "SpiritsGhosts", items = ub,
#'                         moderators = c("Age", "Male"))
#' inv
#' summary(inv$metric)
#' }
#' @export
mofia_invariance <- function(data, anchors, ..., fit_args = list(), scaled = TRUE,
                             information = c("default", "reduced", "exact"),
                             threshold_spacing = c("constant", "linear", "loglinear"),
                             spacing_moderation = NULL) {
  information <- match.arg(information)
  threshold_spacing <- match.arg(threshold_spacing)
  dots <- list(...)
  # Names after ... need to be spelled out. A partial match in ... would
  # otherwise pass the spacing mask to the scalar model as well.
  short <- Filter(function(n) nzchar(n) && any(startsWith(c("threshold_spacing", "spacing_moderation"), n)),
                  names(dots))
  if (length(short)) stop("Spell out 'threshold_spacing' and 'spacing_moderation' in mofia_invariance().",
                          call. = FALSE)
  if (threshold_spacing == "constant" && !is.null(spacing_moderation) && !identical(spacing_moderation, FALSE))
    stop("Set 'threshold_spacing' to 'linear' or 'loglinear' to specify 'spacing_moderation'.", call. = FALSE)
  dots$threshold_spacing <- threshold_spacing
  # also their abbreviations, which mofia_model() would match: loading_mod (old name), loading_moder, ...
  set <- Filter(function(n) any(startsWith(c("loading_moderation", "threshold_moderation"), n) &
                                  nchar(n) >= c(nchar("loading_mod"), nchar("threshold_mod"))), names(dots))
  if (length(set)) stop(sprintf("'%s' is set by mofia_invariance(); specify the anchors instead.", set[1]), call. = FALSE)
  if (!is.list(fit_args) || (length(fit_args) && (is.null(names(fit_args)) || any(names(fit_args) == ""))))
    stop("'fit_args' must be a named list of arguments for mofia().", call. = FALSE)
  if ("model" %in% names(fit_args)) stop("'fit_args' cannot contain 'model'.", call. = FALSE)
  if (!is.character(anchors) || !length(anchors) || anyNA(anchors))
    stop("'anchors' must be a character vector of item names.", call. = FALSE)
  anchors <- unique(anchors)

  build <- function(...) do.call(mofia_model, c(list(data), dots, list(...)))
  seen <- character()                                  # warnings about the data, given once (with the scalar model)
  m0 <- withCallingHandlers(build(), warning = function(w) seen <<- c(seen, conditionMessage(w)))
  bad <- setdiff(anchors, m0$items)
  if (length(bad)) stop(sprintf("Anchor(s) not among the items: %s.", paste(bad, collapse = ", ")), call. = FALSE)
  free <- setdiff(m0$items, anchors)
  if (!length(free)) stop("All items are anchors: no item's loading or average threshold could depend on the moderators.",
                          call. = FALSE)
  if (!m0$Q) stop("mofia_invariance() needs at least one moderator; without one the three models are the same.",
                  call. = FALSE)
  substantive <- seq_along(m0$factors) != (m0$rescor$factor %||% 0L)   # not the residual factor of a residual pair
  lo <- m0$loadings[, m0$factors[substantive], drop = FALSE]
  none <- colnames(lo)[colSums(lo[anchors, , drop = FALSE]) == 0]
  if (length(none)) stop(sprintf("No anchor loads on factor(s) %s; give each factor at least one anchor.",
                                 paste(none, collapse = ", ")), call. = FALSE)
  if (identical(m0$identification, "marker")) {
    if (is.null(dots$markers)) {                       # the same markers in all three models: each factor's first anchor
      dots$markers <- vapply(colnames(lo), function(f) anchors[lo[anchors, f]][1], "")
      m0 <- suppressWarnings(build())
    } else if (length(setdiff(unlist(dots$markers), anchors))) {
      stop("With marker identification, the markers must be anchors (their loadings are moderated otherwise).",
           call. = FALSE)
    }
  }
  quiet <- function(expr) withCallingHandlers(expr, warning = function(w)   # data warnings already given
    if (conditionMessage(w) %in% seen) invokeRestart("muffleWarning"))
  metric <- list(threshold_moderation = TRUE, anchors = anchors)
  if (threshold_spacing != "constant") metric$spacing_moderation <- spacing_moderation %||% any(m0$K >= 3L)
  specs <- list(scalar = list(), metric = metric, configural = c(metric, list(loading_moderation = TRUE)))

  # each model is built and fitted on its own: a model that cannot be built or fitted is reported in 'errors', and
  # the others are kept
  fits <- list(); errors <- character()
  for (k in names(specs)) {
    f <- tryCatch({
      mk <- if (k == "scalar") m0 else quiet(do.call(build, specs[[k]]))
      withCallingHandlers(do.call(mofia, c(list(mk), fit_args)), warning = function(w) {
        warning(sprintf("%s model: %s", k, conditionMessage(w)), call. = FALSE)
        invokeRestart("muffleWarning")
      })
    }, error = function(e) e)
    if (inherits(f, "error")) {
      msg <- conditionMessage(f)
      if (inherits(f, "mofia_identification_error") && sum(substantive) > 1)
        msg <- paste(msg, "With several factors, give each factor an anchor of its own: an anchor that loads on two",
                     "factors anchors only one of their mean (or variance) shifts.")
      errors[k] <- msg
      warning(sprintf("The %s model could not be built or fitted: %s", k, msg), call. = FALSE)
      fits[k] <- list(NULL)
    } else fits[[k]] <- f
  }
  ok <- names(fits)[vapply(fits, function(f) !is.null(f) && isTRUE(f$converged), TRUE)]
  skipped <- setdiff(names(fits), c(ok, names(errors)))
  if (length(skipped))
    warning(sprintf("Not converged, left out of the comparison: %s model.", paste(skipped, collapse = ", ")), call. = FALSE)
  tab <- NULL; why <- if (length(ok) < 2) "fewer than two models converged" else NULL
  if (length(ok) >= 2) {
    env <- list2env(fits[ok], parent = environment())
    tab <- tryCatch(do.call(anova.mofia, c(lapply(ok, as.name), list(scaled = scaled, information = information)),
                            envir = env),
                    error = function(e) {
                      why <<- conditionMessage(e)
                      warning("The models could not be compared: ", why, call. = FALSE); NULL
                    })
  }
  structure(c(fits, list(anova = tab, anchors = anchors, errors = errors, comparison_note = why)),
            class = "mofia_invariance")
}

#' @export
print.mofia_invariance <- function(x, ...) {
  cat(sprintf("Invariance sequence with anchor(s): %s\n\n", paste(x$anchors, collapse = ", ")))
  alt <- (x$metric %||% x$configural)$model
  if (any(alt$par$block == "gap")) {
    cat(sprintf("Threshold spacings in the metric and configural models use %s moderation.\n",
                alt$threshold_spacing))
    varying <- intersect(x$anchors, alt$items[rowSums(alt$spacing_mod) > 0])
    if (length(varying)) cat("Anchors with invariant mean threshold and varying spacings: ",
                             paste(varying, collapse = ", "), "\n", sep = "")
    cat("\n")
  }
  for (k in c("scalar", "metric", "configural")) {
    f <- x[[k]]
    cat(sprintf("  %-10s %s\n", k, if (is.null(f)) sprintf("not fitted: %s", x$errors[[k]] %||% "")
                else sprintf("%d parameters, logLik = %.3f, %s", f$npar, f$loglik,
                             if (isTRUE(f$converged)) "converged"
                             else if (!is.null(f$status) && f$status != "ok") sprintf("NOT converged (%s)", f$status)
                             else "NOT converged")))
  }
  cat("\n")
  if (is.null(x$anova)) cat(sprintf("No comparison: %s.\n", sub("[.]$", "", x$comparison_note %||% "not available")))
  else print(x$anova)
  invisible(x)
}
