# The selection is by item and moderator, with all K - 2 adjacent gaps free
# for each selected cell. A centered change of gaps leaves location unchanged.
.spacing_mask <- function(form, request, tm, K, items, moderators) {
  eligible <- K >= 3L
  if (is.null(request)) {
    sm <- tm
    sm[!eligible | form == "constant", ] <- FALSE
    return(sm)
  }
  all_items <- is.null(dim(request)) && isTRUE(unname(request))
  if (!length(moderators) && (all_items || (is.character(request) || is.list(request)) && length(request)))
    stop("'spacing_moderation' requires at least one moderator.", call. = FALSE)
  if (is.list(request) && anyDuplicated(names(request)))
    stop("Specify each item only once in 'spacing_moderation'.", call. = FALSE)
  # isTRUE() also accepts a 1 by 1 TRUE matrix. Always check dimensions.
  sm <- if (is.null(dim(request))) .item_mod(request, items, moderators, "spacing_moderation") else
    .named_logical(request, list(items, moderators), c("items", "moderators"), "spacing_moderation")
  if (anyNA(sm)) stop("'spacing_moderation' cannot contain missing values.", call. = FALSE)
  if (all_items) sm[!eligible, ] <- FALSE
  bad <- items[!eligible & rowSums(sm) > 0]
  if (length(bad))
    stop("'spacing_moderation' requires ordinal items with at least three observed categories. Check ",
         paste(bad, collapse = ", "), ".", call. = FALSE)
  if (form == "constant" && (all_items || any(sm)))
    stop("'spacing_moderation' requires threshold_spacing = \"linear\" or \"loglinear\".", call. = FALSE)
  if (all_items && !any(eligible))
    stop("'spacing_moderation = TRUE' needs an ordinal item with at least three observed categories.",
         call. = FALSE)
  sm
}

# Add the intercept and normalize the other columns on the item respondents.
# Full rank in the whole sample does not imply full rank after item nonresponse.
.spacing_design <- function(x) {
  if (!ncol(x)) return(matrix(1, nrow(x), 1L))
  z <- sweep(x, 2, colMeans(x))
  s <- sqrt(colMeans(z^2))
  s[s == 0] <- 1
  cbind(1, sweep(z, 2, s, "/"))
}

# One diagnostic per item, with an error taking precedence over a warning.
# A saturated spacing design lets each group change all its gaps independently,
# for both forms. An empty internal category allows its two bounding cutpoints
# to move toward each other, keeping their mean fixed. With both tails empty,
# the outer cutpoints can move apart. With only one tail empty, its cutpoint can
# move outward alone if that group's location can also change independently.
# In each case every observed category's probability increases or stays fixed
# pointwise in the factors. There is no unique interior maximum. Without these
# degrees of freedom an empty cell alone is inconclusive, so only warn.
#
# For nonsaturated designs check binary contrasts. An empty internal category in
# one level of a two-valued column is an error for both forms: that column's gap
# slope (with the baseline gaps for its other level) closes the category's gap in
# that level alone, at every value of the other columns (linear gaps exactly,
# log-linear gaps as the slope goes to minus infinity, where a fit would otherwise
# report a collapsed gap as a regular estimate). Other empty cells only warn. A
# complete separation check with continuous moderators or interactions is not
# attempted.
.spacing_issues <- function(Y, X, tm, spacing_mod, items, moderators, sparse = 0) {
  issues <- data.frame(item = character(), reason = character(), severity = character(),
                       message = character(), stringsAsFactors = FALSE)
  if (!any(spacing_mod)) return(issues)
  for (j in which(rowSums(spacing_mod) > 0)) {
    row <- function(reason, severity, msg)
      data.frame(item = items[j], reason = reason, severity = severity,
                 message = sprintf("Item '%s' %s", items[j], msg), stringsAsFactors = FALSE)
    obs <- !is.na(Y[, j])
    y <- Y[obs, j]
    K <- max(y) + 1L
    q <- which(spacing_mod[j, ])
    x <- X[, q, drop = FALSE]
    A <- .spacing_design(x[obs, , drop = FALSE])
    if (qr(A)$rank < ncol(A)) {
      issues <- rbind(issues, row("rank", "error", sprintf(
        "has a rank-deficient spacing design among its respondents. Check the intercept and %s.",
        paste(moderators[q], collapse = ", "))))
      next
    }

    # Match exact values before combining columns, to avoid grouping near ties
    # by printing precision. Saturation is checked on all fitted moderator rows.
    code <- lapply(seq_along(q), function(l) match(x[, l], unique(x[, l])))
    key <- do.call(paste, code)
    saturated <- length(unique(key)) == ncol(A)
    if (saturated) {
      groups <- list(seq_along(q))
      location <- .spacing_design(X[obs, tm[j, ], drop = FALSE])
    } else {
      groups <- as.list(which(vapply(code, max, 1L) == 2L))
    }
    found <- NULL
    for (cols in groups) {
      membership <- if (saturated) key[obs] else code[[cols]][obs]
      for (g in unique(membership)) {
        sel <- membership == g
        n <- tabulate(y[sel] + 1L, nbins = K)
        if (all(n > 0 & n >= sparse)) next
        pos <- which(obs)[which(sel)[1L]]
        at <- paste(sprintf("%s = %s", moderators[q[cols]], format(x[pos, cols])), collapse = ", ")
        if (any(n == 0)) {
          missing <- which(n == 0)
          msg <- sprintf("has empty category position(s) %s (counting from 1) at %s.",
                         paste(missing, collapse = ", "), at)
          if (saturated && (any(missing > 1 & missing < K) || length(missing) > 1 ||
                            .in_span(as.numeric(sel), location))) {
            found <- row("empty", "error", paste(msg, "The free threshold spacings in this group preclude",
                                                  "a unique interior maximum. Check the category coding or",
                                                  "restrict spacing moderation."))
            break
          }
          if (!saturated && any(missing > 1 & missing < K)) {
            found <- row("empty", "error", paste(msg, sprintf(paste(
              "The gap slopes of %s can close this category in that group alone (log-linear gaps in the limit),",
              "so there is no unique interior maximum. Remove %s from the item's spacing moderation or check the",
              "category coding."), moderators[q[cols]], moderators[q[cols]])))
            break
          }
          found <- row("empty", "warning", paste(msg, "Check the fitted gaps for a boundary solution."))
        } else if (is.null(found)) {
          found <- row("sparse", "warning", sprintf(
            "has a category with fewer than %s responses at %s. Its gap estimates can be unstable.", sparse, at))
        }
      }
      if (!is.null(found) && found$severity == "error") break
    }
    if (!is.null(found)) issues <- rbind(issues, found)
  }
  issues
}

.check_spacing_support <- function(Y, X, tm, sm, items, moderators, sparse) {
  # The union used to evaluate a set of score tests need not be estimable.
  # Screen each candidate in its own design in the score-test path instead.
  if (isFALSE(.mofia_state$check_identification)) sm[] <- FALSE
  issues <- .spacing_issues(Y, X, tm, sm, items, moderators, sparse)
  if (nrow(issues)) {
    err <- issues$severity == "error"
    details <- list(message = paste(if (any(err)) issues$message[err] else issues$message, collapse = " "),
                    call = NULL, issues = issues)
    if (any(err)) stop(structure(details, class = c("mofia_spacing_error", "error", "condition")))
    warning(structure(details, class = c("mofia_spacing_warning", "warning", "condition")))
  }
  issues
}

# Items whose spacing is moderated while their loading and average threshold are not (an anchor in
# mofia_invariance() with nonconstant spacing): named in print() and summary(), so that the anchor convention is visible
.spacing_only_items <- function(m) {
  if (is.null(m$spacing_mod) || !any(m$spacing_mod)) return(character(0))
  m$items[rowSums(m$spacing_mod) > 0 & !apply(m$threshold_mod, 1, any) & !apply(m$loading_mod, 1, any)]
}
