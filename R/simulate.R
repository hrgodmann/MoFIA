#' Simulate data from a moderated factor model
#'
#' Draws item responses from a model at given parameter values, e.g. for power
#' analyses or to check a model's estimation.
#' For items with moderated threshold spacing the cutpoints depend on each
#' row of the design. Simulation stops if a row gives non-finite or unordered
#' cutpoints. Check the range of the moderators when using linear spacing.
#'
#' @param object A `mofia_model` or a fitted `mofia` object (whose estimates and
#'   link are then the defaults).
#' @param theta Named parameter vector (names as in `object$par$name`).
#' @param newdata Optional data frame with the moderator *variables* on their
#'   original scale (as for [predict.mofia()]). The returned data contain these
#'   variables, so they can be refitted with the same model specification
#'   (formula, standardization). As there, data-dependent expressions inside
#'   `I()` (e.g. `I(x - mean(x))`) are evaluated on `newdata`; compute such
#'   columns with the training constants instead.
#' @param X Alternatively, moderator values on the model's *design* scale: a
#'   matrix or data frame with the model's moderator columns (`m$moderators`;
#'   dummy codes, interactions, standardized values). The returned data then
#'   contain these design columns.
#' @param link `"logit"` or `"probit"` for categorical items.
#' @param seed Optional random seed. As in [stats::simulate()], the state of
#'   the random-number generator before the call is restored afterwards.
#' @return A data frame with the simulated items (categorical items in the
#'   original coding of the model's data) and the moderators. Without
#'   `newdata` and `X`, the moderator variables of the model's data are used
#'   and returned on their original scale. The simulated factor scores are
#'   attached as attribute `"eta"`, the design matrix used as attribute `"X"`.
#'   Cases are simulated independently from the fitted model, also for a
#'   model with clustered data (see `cluster` in [mofia_model()]): no cluster
#'   effects are generated and the cluster column is not returned, so such
#'   data do not reproduce the dependence within clusters.
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession")
#' fit <- mofia(mofia_model(parabelief, items = ub, moderators = "Male"))
#' sim <- mofia_simulate(fit, seed = 1)
#' head(sim)
#' @export
mofia_simulate <- function(object, theta = NULL, newdata = NULL, X = NULL, link = NULL, seed = NULL) {
  model <- if (inherits(object, "mofia")) object$model else object
  if (is.null(theta)) {
    if (!inherits(object, "mofia")) stop("Give 'theta'.")
    theta <- object$coefficients
  }
  if (is.null(link)) link <- if (inherits(object, "mofia")) object$link else "logit"
  link <- match.arg(link, c("logit", "probit"))
  miss <- setdiff(model$par$name, names(theta)); if (length(miss)) stop("Missing parameter(s): ", paste(miss, collapse = ", "))
  theta <- theta[model$par$name]
  if (!is.null(newdata) && !is.null(X)) stop("Give either 'newdata' (original scale) or 'X' (design scale), not both.")
  if (!is.null(X)) {
    X <- as.data.frame(X)
    miss <- setdiff(model$moderators, names(X))
    if (length(miss)) stop("'X' lacks the moderator column(s): ", paste(miss, collapse = ", "),
                           ". Give original-scale variables as 'newdata' instead.")
    X <- as.matrix(X[, model$moderators, drop = FALSE]); storage.mode(X) <- "double"
    modout <- as.data.frame(X, check.names = FALSE)
  } else if (!is.null(newdata)) {
    newdata <- as.data.frame(newdata)
    X <- .design_X(model, newdata)
    modout <- newdata[, model$design$vars, drop = FALSE]
  } else {
    X <- model$X
    modout <- model$moddata %||% as.data.frame(X, check.names = FALSE)
  }
  if (anyNA(X) || any(!is.finite(X))) stop("Moderator values must be finite.")
  cutpoints <- .varying_cutpoints(theta, model, X)
  if (!is.null(seed)) {                     # as stats::simulate(): the previous random-number state is restored
    if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1)
    old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
    set.seed(seed)
  }
  sp <- model; sp$X <- X; sp$N <- nrow(X); N <- nrow(X)
  pr <- .unpack(theta, sp); st <- .structural(pr, sp)
  if (!st$ok) stop("The parameters imply an invalid factor correlation for some moderator values.")
  z <- matrix(stats::rnorm(N * sp$D), N, sp$D)
  eta <- matrix(0, N, sp$D, dimnames = list(NULL, sp$factors))
  for (d in seq_len(sp$D)) {
    v <- if (sp$D == 1) z[, 1] else Reduce(`+`, lapply(seq_len(d), function(e) st$Lr[[d]][[e]] * z[, e]))
    eta[, d] <- st$mu[, d] + st$s[, d] * v
  }
  rerr <- if (link == "logit") stats::rlogis else stats::rnorm
  rcc <- .rescor_cont(sp, pr, link)                # continuous members of a residual pair (see .rescor_member)
  Y <- matrix(NA_real_, N, sp$P, dimnames = list(NULL, sp$items))
  for (j in seq_len(sp$P)) {
    a <- drop(X %*% pr$B[j, ])
    tv <- if (isTRUE(sp$cont[j])) exp(pr$Om0[j] + drop(X %*% pr$Om[j, ])) else NULL
    mb <- if (!is.null(rcc) && j %in% rcc$j) .rescor_member(tv, rcc$sg[match(j, rcc$j)], rcc$v, rcc$psi) else NULL
    for (d in seq_len(sp$D)) if (sp$loadings[j, d])
      a <- a + (if (!is.null(mb) && d == rcc$f) mb$a else pr$L0[j, d] + drop(X %*% pr$L1[j, d, ])) * eta[, d]
    if (isTRUE(sp$cont[j])) {
      Y[, j] <- a + pr$nu0[j] + stats::rnorm(N, 0, sqrt(if (is.null(mb)) tv else mb$rv))
    } else {
      response <- a + rerr(N)
      # Strict inequalities put observations on a cutpoint in the lower category.
      k <- if (is.null(cutpoints[[j]])) findInterval(response, pr$tau[[j]], left.open = TRUE)
           else rowSums(response > cutpoints[[j]])
      Y[, j] <- model$levels[[j]][k + 1]
    }
  }
  rownames(modout) <- NULL
  out <- data.frame(Y, modout, check.names = FALSE)
  attr(out, "eta") <- eta; attr(out, "X") <- X
  out
}
