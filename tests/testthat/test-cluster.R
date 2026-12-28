# Cluster-robust standard errors and tests (mofia_model(cluster = )).

sim_clustered <- function(G = 60, m = 15, seed = 1, ordinal = FALSE) {
  set.seed(seed)
  cl <- rep(seq_len(G), each = m); N <- G * m
  w <- stats::rbinom(G, 1, 0.5)[cl]                       # a cluster-level moderator
  x <- round(stats::rnorm(N) + stats::rnorm(G, 0, 0.5)[cl], 4)
  eta <- 0.3 * x + 0.4 * w + stats::rnorm(G, 0, sqrt(0.4))[cl] + stats::rnorm(N)
  lam <- cbind(1, 0.8 + 0.2 * x, 0.9, 0.7, 1.1)
  y <- lam * eta + outer(0.3 * w, c(0, 0, 1, 0, 0)) + matrix(stats::rnorm(N * 5, 0, 0.6), N, 5)
  y[, 4] <- y[, 4] + stats::rnorm(G, 0, 0.3)[cl]          # some dependence beyond the factor
  if (ordinal) y <- apply(y, 2, function(v) findInterval(v, stats::quantile(v, c(0.3, 0.6, 0.85))))
  d <- as.data.frame(y); names(d) <- paste0("y", 1:5)
  d$x <- x; d$w <- w; d$school <- paste0("s", cl)
  d
}

clustered_model <- function(d, ..., ordinal = FALSE) {
  mofia_model(d, loadings = list(f = paste0("y", 1:5)), moderators = c("x", "w"),
              loading_moderation = list(y2 = "x"), threshold_moderation = list(y3 = c("x", "w")),
              continuous = !ordinal, ...)
}

test_that("clustering leaves estimates and log-likelihood unchanged and changes the robust standard errors", {
  d <- sim_clustered()
  f0 <- mofia(clustered_model(d))
  f1 <- mofia(clustered_model(d, cluster = "school"))
  expect_equal(coef(f1), coef(f0))
  expect_equal(f1$loglik, f0$loglik)
  expect_equal(vcov(f1, se = "ML"), vcov(f0, se = "ML"))        # model-based: no change
  expect_false(isTRUE(all.equal(vcov(f1), vcov(f0))))
  # the cluster-level moderator's effect on the factor mean is the most affected
  se <- function(f) sqrt(diag(vcov(f)))["gamma[f,w]"]
  expect_gt(se(f1), 1.2 * se(f0))
  expect_equal(f1$model$cluster$G, 60L)
  expect_equal(f1$model$cluster$sizes, rep(15L, 60))
})

test_that("one case per cluster reproduces the independent sandwich times N / (N - 1)", {
  # the cluster sums are centered; at the maximum their mean (the gradient / N) is practically 0
  for (ordinal in c(FALSE, TRUE)) {
    d <- sim_clustered(G = 40, m = 10, seed = 2, ordinal = ordinal)
    N <- nrow(d)
    f0 <- mofia(clustered_model(d, ordinal = ordinal))
    f1 <- mofia(clustered_model(d, ordinal = ordinal, cluster = seq_len(N)))
    for (info in c("exact", "reduced"))
      expect_equal(vcov(f1, information = info), vcov(f0, information = info) * N / (N - 1), tolerance = 1e-7)
    expect_equal(f1$scaling, f0$scaling * N / (N - 1), tolerance = 1e-7)
  }
})

test_that("the cluster-robust covariance is A^-1 B A^-1 with B from the centered cluster sums of the scores", {
  # shuffled rows, unequal clusters, exclusions for a missing moderator and a missing cluster value, and a residual
  # variance moderated by a two-valued moderator (computed in group log variances internally)
  d <- sim_clustered(G = 40, m = 12, seed = 12)
  set.seed(3); d <- d[sample(nrow(d)), ]
  d$school <- sample(paste0("c", 1:30), nrow(d), replace = TRUE, prob = 1:30)
  d$x[5] <- NA; d$school[9] <- NA
  f <- suppressWarnings(mofia(clustered_model(d, cluster = "school", resvar_moderation = list(y1 = "w"))))
  m <- f$model; cl <- m$cluster
  kept <- d$school[m$cases$index]
  expect_identical(cl$id, match(kept, unique(kept)))
  expect_true(length(unique(cl$sizes)) > 5)
  ll <- MoFIA:::.mofia_ll(coef(f), m, f$link, MoFIA:::.mofia_nodes(f$nq, m$D), scores = TRUE, adapt = f$adapt)
  Sc <- rowsum(attr(ll, "scores"), kept); Sc <- sweep(Sc, 2, colMeans(Sc))
  B <- crossprod(Sc) * cl$G / (cl$G - 1)
  Ai <- vcov(f, se = "ML")
  expect_equal(vcov(f), Ai %*% B %*% Ai, tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(f$scaling[["exact"]], sum(diag(Ai %*% B)) / f$npar_free, tolerance = 1e-8)
})

test_that("the 2010 scaling at the restricted estimates matches Mplus: centered with clusters, not without", {
  # Mplus 8, zero-iteration evaluation of the larger model at the restricted estimates (Web Note 12): scaling factor
  # 2.0958 with TYPE = COMPLEX (100 clusters), 1.3777 with TYPE = GENERAL (MoFIA tempAI/cluster-robust-20261225)
  d <- sim_clustered(G = 100, m = 15, seed = 11)
  small <- function(...) mofia_model(d, loadings = list(f = paste0("y", 1:5)), moderators = c("x", "w"),
                                     threshold_moderation = list(y3 = c("x", "w")), continuous = TRUE, ...)
  c10 <- function(...) {
    t <- suppressWarnings(mofia_lrt(mofia(small(...)), mofia(clustered_model(d, ...)), sb2010 = TRUE))
    t$c1[t$test == "Satorra-Bentler (2010)"]
  }
  expect_lt(abs(c10(cluster = "school") - 2.0958), 6e-5)
  expect_lt(abs(c10() - 1.3777), 6e-5)
})

test_that("joint cluster-robust tests need more clusters than tested parameters; ML results ignore the clustering", {
  d <- sim_clustered(G = 40, m = 10, seed = 13)
  f0 <- mofia(clustered_model(d))
  expect_warning(f <- mofia(clustered_model(d, cluster = rep(1:2, length.out = nrow(d)))), "number of clusters \\(2\\)")
  expect_error(mofia_wald(f, params = c("gamma[f,x]", "gamma[f,w]")), "needs more than 2 clusters")
  expect_no_error(mofia_wald(f, params = "gamma[f,x]"))
  expect_warning(mofia_wald(f, params = "gamma[f,x]", se = "ML"), "assume independent cases")
  s0 <- mofia_score_test(f0, by = "item")
  s1 <- mofia_score_test(f, by = "item"); s1 <- s1[match(s0$test, s1$test), ]
  expect_equal(s1$df, s0$df)                                   # testability from the per-person scores
  expect_equal(s1$statistic_ML, s0$statistic_ML)
  big <- s1$df >= 2
  expect_true(any(big))
  expect_true(all(is.na(s1$statistic[big])))
  expect_true(all(grepl("needs more than 2 clusters", s1$reason[big])))
  expect_warning(mofia_score_test(f, se = "ML"), "assume independent cases")
  # printed as a missing robust statistic, not as separation or an untestable effect
  out <- capture.output(print(s1, n = Inf))
  expect_true(any(startsWith(out, "No robust statistic: a joint cluster-robust test of 2 parameters needs more than 2")))
  expect_false(any(grepl("separation", out, fixed = TRUE)))
  expect_false(any(startsWith(out, "NA: cannot be tested")))
})

test_that("clusters with the same score sums give no robust score statistic, not an arbitrarily large one", {
  d <- sim_clustered(G = 10, m = 8, seed = 10)
  d <- d[rep(seq_len(nrow(d)), 20), ]; d$school <- rep(1:20, each = 80)   # 20 copies of the same cluster
  f <- mofia(mofia_model(d, items = paste0("y", 1:5), continuous = TRUE, moderators = "x",
                         mean_moderation = FALSE, var_moderation = FALSE, cluster = "school"))
  s <- mofia_score_test(f, candidates = "beta[y5,x]")
  expect_true(is.na(s$statistic))
  expect_match(s$reason, "no variation between them", fixed = TRUE)
  expect_true(is.finite(s$statistic_ML))                      # the model-based statistic does not need it
})

test_that("anova() and mofia_invariance() warn that the unscaled tests assume independent cases", {
  d <- sim_clustered(seed = 14)
  small <- mofia(mofia_model(d, loadings = list(f = paste0("y", 1:5)), moderators = c("x", "w"),
                             threshold_moderation = list(y3 = c("x", "w")), continuous = TRUE, cluster = "school"))
  big <- mofia(clustered_model(d, cluster = "school"))
  expect_warning(anova(small, big, scaled = FALSE), "unscaled likelihood ratio tests assume independent cases")
  expect_warning(mofia_invariance(d, anchors = "y1", loadings = list(f = paste0("y", 1:5)), moderators = c("x", "w"),
                                  continuous = TRUE, cluster = "school", scaled = FALSE),
                 "unscaled likelihood ratio tests assume independent cases")
})

test_that("a verified Heywood boundary fit keeps the warning about too few clusters", {
  set.seed(424); n <- 180L; it <- paste0("y", 1:3)              # the s5_data() of test-heywood-boundary.R
  Q <- qr.Q(qr(cbind(1, matrix(stats::rnorm(n * 3), n, 3))))[, -1] * sqrt(n)
  S <- matrix(c(1, .7, .7, .7, 1, .39, .7, .39, 1), 3, 3)
  d <- as.data.frame(Q %*% chol(S)); names(d) <- it
  set.seed(7); d$z <- round(stats::rnorm(n), 2)
  w <- character(0)
  f <- withCallingHandlers(
    mofia(mofia_model(d, items = it, continuous = TRUE, moderators = "z", mean_moderation = FALSE,
                      var_moderation = FALSE, cluster = rep(1:2, n / 2))),
    warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  expect_false(is.null(f$boundary))
  expect_true(any(grepl("^Heywood case", w)))
  expect_true(any(grepl("number of clusters \\(2\\) is not larger", w)))
})

test_that("a column name and a vector give the same clustering", {
  d <- sim_clustered(G = 30, m = 10, seed = 3)
  a <- mofia(clustered_model(d, cluster = "school"))
  b <- mofia(clustered_model(d, cluster = d$school))
  expect_equal(vcov(a), vcov(b))
  expect_identical(a$model$cluster$name, "school")
  expect_identical(b$model$cluster$name, "cluster")
  expect_error(clustered_model(d, cluster = "nope"), "not in the data")
  expect_error(clustered_model(d, cluster = 1:3), "one value per row")
  expect_error(clustered_model(d, cluster = rep(1, nrow(d))), "at least two clusters")
  d$pair <- cbind(d$school, d$school)                         # a matrix column
  expect_error(clustered_model(d, cluster = "pair"), "one value per row")
})

test_that("cases with a missing cluster value are removed", {
  d <- sim_clustered(G = 30, m = 10, seed = 4)
  d$school[c(3, 50)] <- NA
  expect_warning(m <- clustered_model(d, cluster = "school"), "2 case\\(s\\) with a missing cluster value removed")
  expect_identical(m$cases$excluded_cluster, c(3L, 50L))
  expect_equal(m$N, nrow(d) - 2)
  expect_equal(length(m$cluster$id), m$N)
})

test_that("likelihood ratio tests use the clusters and need the same clustering in both fits", {
  d <- sim_clustered(seed = 5)
  big <- function(...) clustered_model(d, ...)
  small <- function(...) mofia_model(d, loadings = list(f = paste0("y", 1:5)), moderators = c("x", "w"),
                                     threshold_moderation = list(y3 = c("x", "w")), continuous = TRUE, ...)
  f0 <- mofia(small()); f1 <- mofia(big())
  g0 <- mofia(small(cluster = "school")); g1 <- mofia(big(cluster = "school"))
  t_ind <- mofia_lrt(f0, f1); t_cl <- mofia_lrt(g0, g1)
  expect_equal(t_cl$LR, t_ind$LR)
  expect_false(isTRUE(all.equal(t_cl$statistic, t_ind$statistic)))
  expect_error(mofia_lrt(f0, g1), "different clusters")
  expect_warning(mofia_lrt(g0, g1, scaled = FALSE), "assumes independent cases")
  expect_true(attr(t_cl, "clustered")); expect_false(attr(t_ind, "clustered"))
})

test_that("AIC and BIC are not adjusted for the clustering, and print() and anova() say so", {
  d <- sim_clustered(seed = 5)
  small <- function(...) mofia_model(d, loadings = list(f = paste0("y", 1:5)), moderators = c("x", "w"),
                                     threshold_moderation = list(y3 = c("x", "w")), continuous = TRUE, ...)
  f0 <- mofia(small()); f1 <- mofia(clustered_model(d))
  g0 <- mofia(small(cluster = "school")); g1 <- mofia(clustered_model(d, cluster = "school"))
  expect_equal(c(AIC(g1), BIC(g1)), c(AIC(f1), BIC(f1)))
  expect_equal(BIC(g1), -2 * g1$loglik + g1$npar * log(nrow(d)))     # the number of cases, not of clusters
  expect_output(print(g1), "AIC and BIC ignore the clustering by school")
  expect_false(any(grepl("ignore the clustering", capture.output(print(f1)))))
  expect_true(any(grepl("AIC and BIC ignore the clustering", capture.output(print(anova(g0, g1))))))
  expect_false(any(grepl("ignore the clustering", capture.output(print(anova(f0, f1))))))
})

test_that("a non-positive 2001 scaling points to the 2010 test, not the unscaled one, with clustered data", {
  ind <- MoFIA:::.cd_note(100, 1, 1.5, 1.4, -2)
  cl <- MoFIA:::.cd_note(100, 1, 1.5, 1.4, -2, clustered = TRUE)
  expect_match(ind, "unscaled likelihood-ratio test gives LR = 100.00")
  expect_match(cl, "assumes independent cases; with clustered data, use the Satorra-Bentler \\(2010\\)")
  expect_no_match(cl, "gives LR")
  na10 <- MoFIA:::.cd_note(100, 1, 1.5, 1.4, -2, clustered = TRUE, sb2010 = FALSE)
  expect_match(na10, "2010\\) version is not available for these fits")
  expect_no_match(na10, "sb2010 = TRUE")
})

test_that("MLF standard errors are refused with clustered data", {
  d <- sim_clustered(G = 30, m = 10, seed = 6)
  f <- mofia(clustered_model(d, cluster = "school"))
  expect_null(f$vcov$MLF)
  expect_error(vcov(f, se = "MLF"), "assume independent cases")
  expect_error(summary(f, se = "MLF"), "assume independent cases")
  expect_no_error(summary(f, se = "ML"))
})

test_that("as many clusters as free parameters or fewer give a warning", {
  d <- sim_clustered(G = 8, m = 40, seed = 7)
  expect_warning(mofia(clustered_model(d, cluster = "school")), "number of clusters \\(8\\) is not larger")
})

test_that("robust score tests use the cluster sums of the scores", {
  d <- sim_clustered(seed = 8, ordinal = TRUE)
  f0 <- mofia(clustered_model(d, ordinal = TRUE))
  f1 <- mofia(clustered_model(d, ordinal = TRUE, cluster = "school"))
  s0 <- mofia_score_test(f0); s1 <- mofia_score_test(f1)
  s1 <- s1[match(s0$parameters, s1$parameters), ]
  expect_equal(s1$statistic_ML, s0$statistic_ML)             # model-based: no change
  expect_false(isTRUE(all.equal(s1$statistic, s0$statistic)))
})

test_that("printing reports the clustering", {
  d <- sim_clustered(G = 30, m = 10, seed = 9)
  f <- mofia(clustered_model(d, cluster = "school"))
  expect_output(print(f$model), "clustered by school: 30 clusters of 10 to 10 cases")
  expect_output(print(summary(f)), "cluster-robust \\(30 clusters of school\\)")
  expect_output(print(summary(f, se = "ML")), "ignore the clustering by school")
})

test_that("mofia_invariance passes the clustering to its models", {
  d <- sim_clustered(seed = 10)
  inv <- mofia_invariance(d, anchors = "y1", loadings = list(f = paste0("y", 1:5)), moderators = c("x", "w"),
                          continuous = TRUE, cluster = "school")
  fits <- Filter(function(f) inherits(f, "mofia"), unclass(inv))
  expect_length(fits, 3)
  expect_true(all(vapply(fits, function(f) identical(f$model$cluster$G, 60L), TRUE)))
  expect_false(is.null(inv$anova))
})
