################################################################################
# Coverage of MoFIA's standard errors in the E3 configural design
#
# In E3 configural the reduced information (Mplus's) is not positive definite;
# Mplus warns, adjusts it and reports larger standard errors (see README.md).
# This script checks MoFIA's default standard errors (MLR, exact information)
# in that design: 1000 data sets from the true model of simulate_and_fit.R
# (new moderators, responses and missing responses each), each fitted with the
# configural model, which contains the true model. It reports
#   * the coverage of 95% Wald intervals of all 93 parameters,
#   * the Monte Carlo SD of the estimates against the mean standard error,
#   * the mean scaling factor (near 1 for a correctly specified model),
#   * how often the reduced information is not positive definite,
#   * for the original data set (data/E3.dat): the standard errors of MoFIA and
#     Mplus against the Monte Carlo SDs.
# Its output is E3_coverage_results.txt. About 25 minutes on 8 cores.
#
# In R, from this folder: edge_dir <- "."; source("E3_coverage.R")
# (set options(mc.cores = ) for the number of parallel processes; on Windows
# the replications run one after the other).
################################################################################

library(MoFIA)
if (!exists("edge_dir")) edge_dir <- "."
R_reps <- 1000; cores <- getOption("mc.cores", 8L)

`%||%` <- function(a, b) if (is.null(a)) b else a
cs <- list(N = 800, missing = 0.2, dif = list(y3 = c(Male = 0.5), y8 = c(Age = -0.4)), ldif = list(y4 = c(Male = 0.4)))
items <- paste0("y", 1:10)
loadings <- list(F1 = paste0("y", 1:5), F2 = paste0("y", 6:10))

# the true values, as true_values() in simulate_and_fit.R; effects not in the true model are 0
true_values <- function(m) {
  pt <- m$par; th <- stats::setNames(numeric(nrow(pt)), pt$name)
  for (r in seq_len(nrow(pt))) {
    b <- pt$block[r]; j <- pt$item[r]; it <- m$items[j]; mod <- m$moderators[pt$mod[r]]
    th[r] <- switch(b,
      tau = seq(-1.6, 1.6, length.out = length(m$levels[[j]]) - 1)[pt$k[r]] + 0.15 * (j %% 3 - 1),
      lambda0 = 1.3 + 0.15 * (j %% 4), lambda1 = cs$ldif[[it]][[mod]] %||% 0, beta = cs$dif[[it]][[mod]] %||% 0,
      gamma = if (mod == "Age") -0.2 else -0.4, delta = if (mod == "Male") 0.2 else 0.05,
      r0 = atanh(0.4), r1 = if (mod == "Male") 0.2 else 0, 0)
  }
  th
}

# one data set: moderators, responses from the true model, missing responses (MAR: more with age)
simulate_e3 <- function(seed) {
  set.seed(seed)
  d0 <- data.frame(Age = round(stats::rnorm(cs$N), 3), Male = stats::rbinom(cs$N, 1, 0.5))
  for (it in items) d0[[it]] <- rep_len(1:5, cs$N)
  m_true <- suppressWarnings(mofia_model(d0, loadings = loadings, moderators = c("Age", "Male"),
                                         threshold_moderation = lapply(cs$dif, names),
                                         loading_moderation = lapply(cs$ldif, names), cor_moderation = TRUE))
  theta <- true_values(m_true)
  sim <- mofia_simulate(m_true, theta = theta, seed = seed + 1e6)
  set.seed(seed + 2e6)
  p <- stats::plogis(stats::qlogis(cs$missing) + 0.8 * sim$Age)
  for (it in items) sim[[it]][stats::runif(cs$N) < p] <- NA
  list(data = sim[rowSums(!is.na(sim[, items])) > 0, ], theta = theta)
}

configural <- function(data) {
  m <- suppressWarnings(mofia_model(data, loadings = loadings, moderators = c("Age", "Male"), cor_moderation = TRUE,
                                    threshold_moderation = TRUE, loading_moderation = TRUE, anchors = c("y1", "y6")))
  suppressWarnings(mofia(m, nq = 15))
}

one <- function(i) {
  s <- simulate_e3(10000 + i); f <- configural(s$data)
  se <- function(type, info) tryCatch(sqrt(diag(vcov(f, se = type, information = info))), error = function(e) NULL)
  list(ok = isTRUE(f$converged) && identical(f$status, "ok"), est = coef(f), theta = s$theta,
       mlr = se("MLR", "exact"), ml = se("ML", "exact"), mlr_red = se("MLR", "reduced"), scaling = f$scaling[["exact"]])
}
res <- if (.Platform$OS.type == "unix") parallel::mclapply(seq_len(R_reps), one, mc.cores = cores) else lapply(seq_len(R_reps), one)

############### Results
summ <- function(x) sprintf("median %.3f, range %.3f to %.3f", median(x), min(x), max(x))
ok <- Filter(function(r) r$ok, res)
cat(sprintf("E3 configural: %d data sets, %d converged with a positive-definite (exact) information\n", R_reps, length(ok)))
pars <- names(ok[[1]]$est)
truth <- vapply(pars, function(p) if (p %in% names(ok[[1]]$theta)) ok[[1]]$theta[[p]] else 0, 0)
mat <- function(field, rows = ok) do.call(rbind, lapply(rows, function(r) r[[field]][pars]))
est <- mat("est"); mlr <- mat("mlr"); ml <- mat("ml")
cover <- function(est, se) colMeans(abs(sweep(est, 2, truth)) <= 1.96 * se)
red <- vapply(ok, function(r) !is.null(r$mlr_red), TRUE)
cat(sprintf("Reduced information not positive definite: %d of %d data sets (%.1f%%)\n", sum(!red), length(ok), 100 * mean(!red)))
cat(sprintf("\nCoverage of 95%% Wald intervals, %d parameters (Monte Carlo SE of a 95%% coverage: %.3f)\n", length(pars),
            sqrt(.95 * .05 / nrow(est))))
cat("  MLR, exact information (MoFIA's default):", summ(cover(est, mlr)), "\n")
cat("  ML, exact information:                   ", summ(cover(est, ml)), "\n")
cat(sprintf("  MLR, reduced information (the %d data sets where it is positive definite): %s\n", sum(red),
            summ(cover(mat("est", ok[red]), mat("mlr_red", ok[red])))))
mcsd <- apply(est, 2, stats::sd)
cat("\nMonte Carlo SD / mean standard error (1: right on average)\n")
cat("  MLR, exact information:", summ(mcsd / colMeans(mlr)), "\n")
cat("  ML, exact information: ", summ(mcsd / colMeans(ml)), "\n")
cat("Bias of the estimates, in Monte Carlo SDs:", summ((colMeans(est) - truth) / mcsd), "\n")
sc <- vapply(ok, function(r) r$scaling, 0)
cat(sprintf("Scaling factor (MLR, exact information): mean %.3f, SD %.3f\n", mean(sc), stats::sd(sc)))

# the original data set (data/E3.dat, as Mplus reads it: missing = -99) and the Mplus output of its configural model
e3 <- utils::read.table(file.path(edge_dir, "data", "E3.dat"), col.names = c(items, "Age", "Male"))
e3[e3 == -99] <- NA
f <- configural(e3)
invisible(utils::capture.output(source(file.path(edge_dir, "compare_edge_cases.R"), local = TRUE)))
mp <- read_mplus_results(readLines(file.path(edge_dir, "MPLUS", "E3_conf.out")))
map <- utils::read.csv(file.path(edge_dir, "MPLUS", "E3_conf_map.csv"))
se_mplus <- stats::setNames(mp$se[match(toupper(map$where), mp$where)], map$mofia)[pars]
se_mofia <- sqrt(diag(vcov(f, se = "MLR", information = "exact")))[pars]
cat(sprintf("\nThe original data set (logLik %.3f): standard error / Monte Carlo SD\n", as.numeric(logLik(f))))
cat("  MoFIA (MLR, exact information):", summ(se_mofia / mcsd), "\n")
cat("  Mplus (MLR, adjusted):         ", summ(se_mplus / mcsd), "\n")
big <- which(se_mofia / mcsd > 1.3)
cat("Parameters where MoFIA's standard error is more than 1.3 Monte Carlo SDs, and the share of the simulated\n",
    "standard errors below it (this data set has little information in that direction):\n", sep = "")
print(data.frame(parameter = pars[big], MC_SD = round(mcsd[big], 3), SE_MoFIA = round(se_mofia[big], 3),
                 SE_Mplus = se_mplus[big], share_below = round(colMeans(sweep(mlr[, big, drop = FALSE], 2, se_mofia[big]) <= 0), 3)),
      row.names = FALSE)
k <- order(-se_mplus / se_mofia)[1:8]
cat("Largest Mplus/MoFIA ratios:\n")
print(data.frame(parameter = pars[k], MC_SD = round(mcsd[k], 3), SE_MoFIA = round(se_mofia[k], 3), SE_Mplus = se_mplus[k]),
      row.names = FALSE)
