################################################################################
# Calibration of mofia_score_test() without DIF
#
# What this script does
#   Simulates data without any DIF: one factor, six items, a continuous
#   moderator x ~ N(0, 1) and a binary moderator z ~ Bernoulli(.5); the factor
#   mean (0.3 x - 0.2 z) and SD (exp(0.1 x)) are moderated, as in the fitted
#   scalar model. Items are ordinal (5 categories, logit) or continuous.
#   1. Screen: fits the scalar model and runs mofia_score_test() by parameter
#      and by item. Reports the rejection rate of single tests at .05 and .01,
#      the rate below .05/m, and the familywise error rate (any rejection)
#      unadjusted, with Holm and with BH, for the robust (MLR) and the
#      model-based (ML) statistic.
#   2. Score vs likelihood-ratio tests: for items y1, y3, y5 and each 1-df
#      effect of x (threshold/intercept, loading, and residual variance for
#      continuous items), compares the score tests with the likelihood-ratio
#      test and the scaled likelihood-ratio test of the extended model.
#   The results reported in ?mofia_score_test and in results.txt come from
#   this script with the settings below (seeds are set per replication).
#
# Running time: about an hour with 8 cores. mclapply() runs serially on
# Windows; set cores <- 1 there.
################################################################################

library(MoFIA)
options(mofia.threads = 1)
cores <- 8

gen <- function(type, N, seed) {
  set.seed(seed); x <- rnorm(N); z <- rbinom(N, 1, .5)
  eta <- 0.3 * x - 0.2 * z + exp(0.1 * x) * rnorm(N)
  lam <- c(1.0, 1.2, 1.4, 1.6, 0.9, 1.3)
  Y <- if (type == "cat") sapply(1:6, function(j) findInterval(lam[j] * eta + rlogis(N), c(-1.5, -0.5, 0.5, 1.5) + 0.2 * (j - 3.5)))
       else sapply(1:6, function(j) 0.3 * j + lam[j] * eta + rnorm(N, sd = sqrt(0.5)))
  d <- data.frame(Y, x = x, z = z); names(d)[1:6] <- paste0("y", 1:6); d
}
model_for <- function(d, type, ...)
  suppressWarnings(mofia_model(d, items = paste0("y", 1:6), moderators = c("x", "z"),
                               continuous = if (type == "cont") paste0("y", 1:6) else NULL, ...))

############### 1. Screen
screen_one <- function(type, N, seed) {
  d <- gen(type, N, seed)
  tryCatch({
    f <- suppressWarnings(mofia(model_for(d, type)))
    if (!isTRUE(f$converged)) stop("not converged")
    tab <- function(s) data.frame(test = s$test, df = s$df, p_mlr = s$p, p_ml = pchisq(s$statistic_ML, s$df, lower.tail = FALSE))
    list(param = tab(suppressWarnings(mofia_score_test(f))), item = tab(suppressWarnings(mofia_score_test(f, by = "item"))))
  }, error = function(e) list(error = conditionMessage(e)))
}
screen_conditions <- list(c("cat", 500, 1000), c("cont", 500, 1000), c("cat", 250, 1000), c("cont", 250, 1000),
                          c("cat", 1000, 1000), c("cont", 1000, 1000))
screen <- list()
for (cd in screen_conditions) {
  type <- cd[1]; N <- as.integer(cd[2]); R <- as.integer(cd[3])
  screen[[paste(type, N, sep = "_")]] <- parallel::mclapply(seq_len(R), function(r)
    screen_one(type, N, 1e6 * (type == "cont") + 1e4 * N + r), mc.cores = cores)
}
screen_summary <- do.call(rbind, lapply(names(screen), function(k) {
  ok <- Filter(function(r) is.null(r$error), screen[[k]])
  do.call(rbind, lapply(c("param", "item"), function(by) do.call(rbind, lapply(c("p_mlr", "p_ml"), function(st) {
    P <- lapply(ok, function(r) r[[by]][[st]]); m <- length(P[[1]]); p <- unlist(P)
    fw <- function(adj) mean(vapply(P, function(q) any(p.adjust(q, adj) < .05), TRUE))
    data.frame(condition = k, reps = length(P), by = by, statistic = sub("p_", "", st), m = m,
               rej05 = mean(p < .05), rej01 = mean(p < .01), below_05_m = mean(p < .05 / m),
               fwer_none = fw("none"), fwer_holm = fw("holm"), fwer_bh = fw("BH"))
  }))))
}))
screen_by_type <- do.call(rbind, lapply(names(screen), function(k) {
  ok <- Filter(function(r) is.null(r$error), screen[[k]])
  do.call(rbind, lapply(c("param", "item"), function(by) do.call(rbind, lapply(c("p_mlr", "p_ml"), function(st) {
    p <- unlist(lapply(ok, function(r) r[[by]][[st]])); m <- nrow(ok[[1]][[by]])
    type <- sub("\\[.*", "", unlist(lapply(ok, function(r) r[[by]]$test)))
    do.call(rbind, lapply(unique(type), function(ty) data.frame(condition = k, by = by, statistic = sub("p_", "", st),
      type = ty, tests = sum(type == ty), rej05 = mean(p[type == ty] < .05), rej01 = mean(p[type == ty] < .01),
      below_05_m = mean(p[type == ty] < .05 / m))))
  }))))
}))

############### 2. Score vs likelihood-ratio tests
lr_one <- function(type, N, seed) {
  d <- gen(type, N, seed)
  tryCatch({
    f0 <- suppressWarnings(mofia(model_for(d, type))); if (!isTRUE(f0$converged)) stop("not converged")
    eff <- list()
    for (j in c("y1", "y3", "y5")) {
      eff[[sprintf("beta[%s,x]", j)]] <- list(threshold_moderation = setNames(list("x"), j))
      eff[[sprintf("lambda1[%s,eta,x]", j)]] <- list(loading_moderation = setNames(list("x"), j))
      if (type == "cont") eff[[sprintf("omega[%s,x]", j)]] <- list(resvar_moderation = setNames(list("x"), j))
    }
    st <- suppressWarnings(mofia_score_test(f0, candidates = names(eff)))
    p_ml <- setNames(pchisq(st$statistic_ML, st$df, lower.tail = FALSE), st$test); p_mlr <- setNames(st$p, st$test)
    do.call(rbind, lapply(names(eff), function(e) {
      f1 <- suppressWarnings(mofia(do.call(model_for, c(list(d, type), eff[[e]]))))
      lr <- if (isTRUE(f1$converged)) suppressWarnings(mofia_lrt(f0, f1)) else NULL
      data.frame(seed = seed, test = e, score_mlr = p_mlr[[e]], score_ml = p_ml[[e]],
                 lr = if (is.null(lr)) NA else pchisq(max(0, 2 * (f1$loglik - f0$loglik)), 1, lower.tail = FALSE),
                 lr_scaled = if (is.null(lr)) NA else lr$p_value)
    }))
  }, error = function(e) data.frame(seed = seed, test = NA, score_mlr = NA, score_ml = NA, lr = NA, lr_scaled = NA))
}
lr_conditions <- list(c("cont", 250, 3000), c("cat", 250, 3000), c("cont", 500, 2000))
lr_runs <- lapply(lr_conditions, function(cd) {
  type <- cd[1]; N <- as.integer(cd[2]); R <- as.integer(cd[3])
  x <- do.call(rbind, parallel::mclapply(seq_len(R), function(r) lr_one(type, N, 5e6 + 1e6 * (type == "cont") + 1e4 * N + r),
                                         mc.cores = cores))
  x$condition <- paste(type, N, sep = "_"); x
})
lr_summary <- do.call(rbind, lapply(lr_runs, function(x) {
  x <- x[!is.na(x$lr), ]; x$type <- sub("\\[.*", "", x$test)
  do.call(rbind, lapply(split(x, x$type), function(d) do.call(rbind, lapply(c("score_mlr", "score_ml", "lr", "lr_scaled"),
    function(s) data.frame(condition = d$condition[1], type = d$type[1], test = s, n = nrow(d),
                           rej05 = mean(d[[s]] < .05), rej01 = mean(d[[s]] < .01))))))
}))

print(screen_summary, digits = 3, row.names = FALSE)
print(screen_by_type, digits = 3, row.names = FALSE)
print(lr_summary, digits = 3, row.names = FALSE)
