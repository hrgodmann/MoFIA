# Clustered data (mofia_model(cluster = )): cluster-robust standard errors and tests, as TYPE = COMPLEX in Mplus
# (Muthén & Satorra, 1995). The model and its estimates are those of independent cases; only the meat of the
# sandwich changes, from the per-person scores to their cluster sums.

# The cluster values of all rows of 'data' and the name to report, or NULL without clustering. 'cluster' is a column
# name of 'data' or a vector with one value per row.
.cluster_values <- function(cluster, data) {
  if (is.null(cluster)) return(NULL)
  name <- "cluster"
  if (is.character(cluster) && length(cluster) == 1 && nrow(data) != 1) {
    if (!cluster %in% names(data)) stop(sprintf("The cluster variable '%s' is not in the data.", cluster), call. = FALSE)
    name <- cluster; cluster <- data[[cluster]]
  }
  if (is.list(cluster) || !is.null(dim(cluster)) || length(cluster) != nrow(data))
    stop("'cluster' must be the name of a column of 'data' or a vector with one value per row of 'data'.", call. = FALSE)
  list(name = name, values = cluster)
}

# The clustering of the fitted cases ('keep'): name, cluster index per case (1..G, in order of appearance), G and the
# cluster sizes; NULL without clustering.
.cluster_spec <- function(cl, keep) {
  if (is.null(cl)) return(NULL)
  v <- cl$values[keep]
  id <- match(v, unique(v))
  G <- max(id)
  if (G < 2) stop("'cluster' must define at least two clusters among the fitted cases.", call. = FALSE)
  list(name = cl$name, id = id, G = G, sizes = tabulate(id, G))
}

# The meat of the sandwich: the cross-product of the per-person scores S (cases x parameters), or with clustered data
# the cross-product of their cluster sums, centered at their mean, times G/(G - 1) (the survey variance of the total
# score; G times their sample covariance). Mplus does the same: at a point that is not a maximum, e.g. the restricted estimates of the Satorra-Bentler
# (2010) test, it centers the cluster sums (TYPE = COMPLEX) but not the per-person scores (TYPE = GENERAL), checked
# with its zero-iteration evaluation (review of 25 Dec 2026). At a maximum the scores sum to 0 and centering changes
# nothing. With centering the meat has rank at most G - 1.
.meat <- function(S, model) {
  cl <- model$cluster
  if (is.null(cl)) return(crossprod(S))
  Sc <- rowsum(S, cl$id, reorder = FALSE)
  Sc <- sweep(Sc, 2L, colMeans(Sc))
  crossprod(Sc) * (cl$G / (cl$G - 1))
}

# A joint cluster-robust test of q parameters needs more than q clusters: the meat has rank at most G - 1, so with
# q >= G the covariance of the tested estimates (or scores) is singular and a statistic computed from it is
# meaningless. Returns the reason, or NULL when there are enough clusters (or no clustering).
.cluster_too_few <- function(model, q) {
  cl <- model$cluster
  if (is.null(cl) || q < cl$G) return(NULL)
  sprintf("a joint cluster-robust test of %d parameters needs more than %d clusters (there are %d)", q, q, cl$G)
}

# With at most as many clusters as free parameters, the cluster sums span at most G dimensions, so the meat and the
# robust covariance matrix are singular (Mplus warns as well).
.cluster_warning <- function(model, npar) {
  cl <- model$cluster
  if (is.null(cl) || cl$G > npar) return(invisible())
  warning(sprintf(paste0("The number of clusters (%d) is not larger than the number of free parameters (%d): the ",
                         "cluster-robust covariance matrix of the estimates is singular, and its standard errors and ",
                         "tests may not be trustworthy."), cl$G, npar), call. = FALSE)
}
