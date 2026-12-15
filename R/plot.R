# Plots ---------------------------------------------------------------------------------

#' Plot a fitted moderated factor model
#'
#' Three views of how parameters change with a moderator:
#' \describe{
#'   \item{`"factors"`}{factor means and standard deviations across the values
#'     of a moderator, with pointwise confidence bands;}
#'   \item{`"loadings"`}{loadings of items with moderated loadings across a
#'     moderator, with pointwise confidence bands;}
#'   \item{`"items"`}{item response functions: the expected item score given
#'     the factor, at several values of a moderator. Curves that differ show
#'     DIF.}
#' }
#' Continuous moderators are shown over their observed range on the original
#' scale; binary and categorical ones at their values. The other moderators
#' are held at their mean (continuous) or at 0 / the reference level, unless
#' set with `at`. The bands are pointwise. Under variance identification the
#' factor mean and variance of the reference person (all moderators at 0) are
#' fixed, so the bands for the factors narrow to zero width there.
#' If threshold spacing is moderated, the item curves use each profile's
#' cutpoints. Plotting stops if a requested profile gives unordered or
#' non-finite cutpoints. With linear spacing, choose `values` and `at` within
#' the range for which the model gives ordered thresholds.
#' For the items of a residual correlation (`rescor` in [mofia_model()]), the
#' item curves hold the residual factor `.rc1` at 0: for a categorical item
#' they are conditional curves (titled "given the residual factor"): near the
#' thresholds they are steeper than the curves with `.rc1` integrated out,
#' which [predict.mofia()] uses (far from them they can be flatter); for
#' a continuous item the two coincide (the expected score does not depend on
#' `.rc1`'s variance).
#'
#' @param x A fitted `mofia` object.
#' @param type `"factors"`, `"loadings"` or `"items"`.
#' @param moderator The moderator variable to vary (a variable name, also for
#'   formula moderators). Default: the first.
#' @param items Items to show (`"loadings"`, `"items"`). Default: items with
#'   moderated loadings (`"loadings"`) or with any moderation (`"items"`; with
#'   `factor`, those that load on it), at most six.
#' @param values For `type = "items"`: moderator values at which to draw the
#'   curves. Default: mean - 1 SD, mean, mean + 1 SD for a continuous
#'   moderator, all values otherwise.
#' @param factor For `type = "items"`: the factor to vary. Default: for an item
#'   that loads on several factors, one panel per factor, each varying that
#'   factor with the others held at 0 (so that the moderation of every loading
#'   is shown); with `factor`, only that factor's panel.
#' @param at Named list of values for the other moderator variables (an
#'   unknown name is an error).
#' @param level Confidence level of the bands.
#' @param se Standard-error type for the bands; see [vcov.mofia()].
#' @param ... Further graphical parameters passed to [graphics::plot()].
#' @return Invisibly, a data frame with the plotted values.
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession",
#'         "Sorcery", "HauntedPlaces")
#' fit <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male"),
#'                          threshold_moderation = "DevilPossession"))
#' plot(fit, "factors", moderator = "Age")
#' plot(fit, "items", items = "DevilPossession", moderator = "Male")
#' @export
plot.mofia <- function(x, type = c("factors", "loadings", "items"), moderator = NULL, items = NULL,
                       values = NULL, at = list(), level = 0.95, se = c("MLR", "ML", "MLF"), factor = NULL, ...) {
  type <- match.arg(type); se <- match.arg(se)
  model <- x$model; des <- model$design
  if (!length(des$vars)) stop("The model has no moderators.")
  if (is.null(moderator)) moderator <- des$vars[1]
  if (!moderator %in% des$vars) stop("Unknown moderator variable: ", moderator, " (one of: ", paste(des$vars, collapse = ", "), ")")
  if (length(at)) {
    if (!is.list(at) || is.null(names(at)) || any(!nzchar(names(at))))
      stop("'at' must be a named list of values of moderator variables.", call. = FALSE)
    bad <- setdiff(names(at), des$vars)
    if (length(bad))
      stop("Unknown moderator variable(s) in 'at': ", paste(bad, collapse = ", "), " (one of: ",
           paste(des$vars, collapse = ", "), ").", call. = FALSE)
  }
  inf <- des$info[[moderator]]
  grid <- if (type == "items") {
    if (!is.null(values)) values
    else if (inf$type == "continuous") inf$mean + c(-1, 0, 1) * inf$sd
    else if (inf$type == "binary") inf$values else inf$levels
  } else if (inf$type == "continuous") seq(inf$range[1], inf$range[2], length.out = 60)
    else if (inf$type == "binary") inf$values else inf$levels
  nd <- .reference_data(des, length(grid), at); nd[[moderator]] <- grid
  X <- .design_X(model, nd)
  th <- x$coefficients; pt <- model$par
  cutpoints <- if (type == "items") .varying_cutpoints(th, model, X)   # only item curves use the cutpoints
  V <- if (type == "items") NULL else tryCatch(vcov(x, se), error = function(e) NULL)
  if (!is.null(V)) V[is.na(V)] <- 0                  # a parameter at a verified boundary: no band contribution
  if (type != "items" && is.null(V)) message("No standard errors available; the plot shows estimates without bands.")
  z <- stats::qnorm(1 - (1 - level) / 2)
  cont <- inf$type == "continuous"
  xs <- if (cont) grid else seq_along(grid)
  xlab_ <- moderator

  # linear combination X[, mods] %*% theta[idx] (+ theta[base]) with delta-method SEs
  lincomb <- function(idx_mod, base = NULL) {
    G <- matrix(0, nrow(X), length(th), dimnames = list(NULL, names(th)))
    for (r in which(!is.na(idx_mod))) G[, idx_mod[r]] <- X[, r]
    if (!is.null(base)) G[, base] <- 1
    est <- drop(G %*% th)
    s <- if (is.null(V)) rep(NA_real_, nrow(G)) else { v <- rowSums((G %*% V) * G); ifelse(is.finite(v) & v >= 0, sqrt(pmax(v, 0)), NA_real_) }
    cbind(est = est, lo = est - z * s, hi = est + z * s)
  }
  band <- function(xx, m, col) {
    if (cont) {
      graphics::polygon(c(xx, rev(xx)), c(m[, "lo"], rev(m[, "hi"])), col = grDevices::adjustcolor(col, 0.2), border = NA)
      graphics::lines(xx, m[, "est"], col = col, lwd = 2)
    } else {
      ok <- is.finite(m[, "hi"]) & is.finite(m[, "lo"]) & m[, "hi"] - m[, "lo"] > 1e-10
      if (any(ok)) graphics::arrows(xx[ok], m[ok, "lo"], xx[ok], m[ok, "hi"], angle = 90, code = 3, length = 0.05, col = col)
      graphics::points(xx, m[, "est"], pch = 19, col = col)
    }
  }
  cols <- grDevices::hcl.colors(max(3, model$D, length(items) %||% 6), "Dark 3")
  axis_x <- function() if (!cont) graphics::axis(1, at = xs, labels = grid)

  if (type == "factors") {
    out <- list(); op <- graphics::par(mfrow = c(1, 2)); on.exit(graphics::par(op))
    fs <- if (is.null(model$rescor)) seq_len(model$D) else setdiff(seq_len(model$D), model$rescor$factor)
    nf <- length(fs)                                   # substantive factors (the residual factor is not shown)
    res <- lapply(fs, function(d) {
      im <- match(sprintf("gamma[%s,%s]", model$factors[d], model$moderators), pt$name)
      iv <- match(sprintf("delta[%s,%s]", model$factors[d], model$moderators), pt$name)
      b0 <- if (identical(model$identification, "marker")) match(sprintf("delta0[%s]", model$factors[d]), pt$name) else NULL
      m <- lincomb(im); v <- lincomb(iv, b0)
      list(mean = m, sd = exp(v / 2))
    })
    rng <- function(k) range(unlist(lapply(res, function(r) r[[k]])), finite = TRUE)
    for (k in c("mean", "sd")) {
      graphics::plot(xs, xs, type = "n", ylim = rng(k), xlab = xlab_, xaxt = if (cont) "s" else "n",
                     ylab = if (k == "mean") "Factor mean" else "Factor SD", ...)
      axis_x()
      if (k == "mean") graphics::abline(h = 0, col = "grey80") else graphics::abline(h = 1, col = "grey80")
      for (d in seq_len(nf)) band(xs + if (cont) 0 else (d - (nf + 1) / 2) * 0.08, res[[d]][[k]], cols[d])
      if (nf > 1) graphics::legend("topright", model$factors[fs], col = cols[seq_len(nf)], lwd = 2, bty = "n")
    }
    out <- do.call(rbind, lapply(seq_len(nf), function(d)
      data.frame(factor = model$factors[fs[d]], value = grid, mean = res[[d]]$mean[, "est"], mean_lo = res[[d]]$mean[, "lo"],
                 mean_hi = res[[d]]$mean[, "hi"], sd = res[[d]]$sd[, "est"], sd_lo = res[[d]]$sd[, "lo"], sd_hi = res[[d]]$sd[, "hi"])))
    return(invisible(out))
  }

  if (type == "loadings") {
    lm <- model$loading_mod
    if (is.null(items)) items <- model$items[apply(lm, 1, any)]
    if (!length(items)) stop("No item has moderated loadings.")
    curves <- list()
    for (it in items) for (d in setdiff(which(model$loadings[it, ]), model$rescor$factor)) {
      im <- match(sprintf("lambda1[%s,%s,%s]", it, model$factors[d], model$moderators), pt$name)
      b0 <- match(sprintf("lambda0[%s,%s]", it, model$factors[d]), pt$name)
      m <- if (is.na(b0)) { r <- lincomb(im); r + 1 } else lincomb(im, b0)     # marker loading fixed to 1
      curves[[sprintf("%s (%s)", it, model$factors[d])]] <- m
    }
    yl <- range(unlist(curves), finite = TRUE)
    graphics::plot(xs, xs, type = "n", ylim = yl, xlab = xlab_, ylab = "Loading", xaxt = if (cont) "s" else "n", ...)
    axis_x()
    cols <- grDevices::hcl.colors(max(3, length(curves)), "Dark 3")
    for (k in seq_along(curves)) band(xs + if (cont) 0 else (k - (length(curves) + 1) / 2) * 0.06, curves[[k]], cols[k])
    graphics::legend("topright", names(curves), col = cols[seq_along(curves)], lwd = 2, bty = "n", cex = 0.8)
    out <- do.call(rbind, lapply(names(curves), function(n) data.frame(loading = n, value = grid, curves[[n]])))
    return(invisible(out))
  }

  # item response functions
  if (!is.null(factor) && !factor %in% model$factors) stop("Unknown factor: ", factor)
  if (is.null(items)) {                                 # default: the moderated items (of the chosen factor)
    on_f <- if (is.null(factor)) rep(TRUE, model$P) else model$loadings[, match(factor, model$factors)]
    modded <- (apply(model$loading_mod, 1, any) | apply(model$threshold_mod, 1, any) | lengths(cutpoints) > 0) & on_f
    items <- model$items[modded]
    if (!length(items)) items <- model$items[on_f]
  }
  # one panel per item and factor it loads on (or the chosen factor); the other factors are held at 0
  panels <- list()
  for (it in items) {
    j <- match(it, model$items); fs <- setdiff(which(model$loadings[j, ]), model$rescor$factor)
    if (!is.null(factor)) {
      if (!factor %in% model$factors[fs]) stop("Item ", it, " does not load on factor ", factor, ".")
      fs <- match(factor, model$factors)
    }
    multi <- length(setdiff(which(model$loadings[j, ]), model$rescor$factor)) > 1
    for (d in fs) panels[[length(panels) + 1]] <- list(it = it, j = j, d = d, multi = multi)
  }
  if (length(panels) > 6) {
    message("Showing the first 6 panels; choose others with 'items' or 'factor'."); panels <- panels[1:6]
  }
  pr <- .unpack(th, model)
  eta <- seq(-3, 3, length.out = 121)
  nr <- ceiling(length(panels) / 3); nc <- min(3, length(panels))
  op <- graphics::par(mfrow = c(nr, nc)); on.exit(graphics::par(op))
  cols <- grDevices::hcl.colors(max(3, length(grid)), "Dark 3")
  out <- list()
  for (pn in panels) {
    it <- pn$it; j <- pn$j; d <- pn$d
    E <- sapply(seq_along(grid), function(g) {
      Xg <- X[g, , drop = FALSE]
      etal <- lapply(seq_len(model$D), function(e) matrix(if (e == d) eta else 0, 1, length(eta)))
      A <- .item_lp(pr, j, Xg, etal, model$loadings)
      if (model$cont[j]) return(drop(A) + pr$nu0[j])
      tau <- if (is.null(cutpoints[[j]])) pr$tau[[j]] else cutpoints[[j]][g, ]
      pk <- .cat_probs(A, tau, x$link)
      Reduce(`+`, Map(function(p, l) p * l, pk, model$levels[[j]]))[1, ]
    })
    graphics::matplot(eta, E, type = "l", lty = 1, lwd = 2, col = cols[seq_along(grid)],
                      xlab = paste0("Factor ", model$factors[d], if (pn$multi) " (other factors at 0)" else ""),
                      ylab = "Expected score",
                      main = if (it %in% model$rescor$items && !model$cont[j]) paste(it, "(given the residual factor)") else it, ...)
    lab <- if (cont) format(signif(grid, 3)) else as.character(grid)
    graphics::legend("topleft", paste(moderator, "=", lab), col = cols[seq_along(grid)], lwd = 2, bty = "n", cex = 0.8)
    out[[length(out) + 1]] <- data.frame(item = it, factor = model$factors[d], eta = rep(eta, length(grid)),
                                         value = rep(grid, each = length(eta)), expected = as.vector(E))
  }
  invisible(do.call(rbind, out))
}

# reference values for the moderator variables (original scale)
.reference_data <- function(des, n, at) {
  nd <- list()
  for (v in des$vars) {
    inf <- des$info[[v]]
    nd[[v]] <- rep(if (!is.null(at[[v]])) at[[v]]
                   else if (inf$type == "continuous") inf$mean
                   else if (inf$type == "binary") inf$values[1]
                   else factor(inf$levels[1], levels = inf$levels), n)
  }
  as.data.frame(nd, stringsAsFactors = FALSE)
}
