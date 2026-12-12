################################################################################
# Edge cases for the comparison of MoFIA with Mplus: simulate, fit, write the
# Mplus inputs
#
# Six simulated data sets, each closer to a hard case than the four real data
# sets of the main comparison, but still like data people analyze:
#   E1  binary items, N = 300
#   E2  5-point items with sparse upper categories, small N (250)
#   E3  two factors with about 20% missing responses (MAR: more missing with age),
#       moderated factor correlation
#   E4  three factors, 4-point items (15^3 quadrature points; correlations not
#       moderated, which MoFIA allows only with two factors)
#   E5  a moderator formula: continuous x binary interaction and a 3-level factor
#   E6  mixed continuous and ordinal items, moderated residual variances and
#       factor correlation
# Each is simulated from a model with some DIF (threshold and loading
# moderation) and fitted as configural, metric and scalar model with
# mofia_invariance(). For each of the 18 models the script writes the Mplus
# input (MPLUS/<case>_<model>.inp), the map from MoFIA's parameter names to the
# rows of the Mplus output (MPLUS/<case>_<model>_map.csv) and the data
# (data/<case>.dat). The MoFIA results that compare_edge_cases.R needs
# (estimates, MLR standard errors, log-likelihoods, scaled LR tests) are saved to
# edge_cases_mofia.rds; the full fits and the true values to edge_cases_results.RData.
#
# Run it in an empty working directory; then run the .inp files with Mplus
# (from MPLUS/, as they read ../data/) and compare with compare_edge_cases.R.
################################################################################

library(MoFIA)

############### Paths
# The scripts are installed with the package. In a copy of the source repository,
# set edge_dir to its "inst/examples/comparisons/edge_cases" folder before sourcing.
if (!exists("edge_dir")) edge_dir <- system.file("examples", "comparisons", "edge_cases", package = "MoFIA")
source(file.path(edge_dir, "mplus_input.R"))
dir.create("data", showWarnings = FALSE); dir.create("MPLUS", showWarnings = FALSE)


############### The cases
# items: list factor = number of items; K: categories (NA = continuous), per factor;
# dif: true threshold/intercept DIF (item = c(moderator = value)); ldif: true loading DIF
cases <- list(
  E1 = list(N = 300, items = list(F1 = 6), K = 2, moderators = c("Age", "Male"),
            dif = list(y3 = c(Male = 0.6), y5 = c(Age = -0.4)), ldif = list(y4 = c(Age = 0.3))),
  E2 = list(N = 250, items = list(F1 = 6), K = 5, shift = 1.8, moderators = c("Age", "Male"),
            dif = list(y3 = c(Male = 0.6), y5 = c(Age = -0.4)), ldif = list(y4 = c(Age = 0.3))),
  E3 = list(N = 800, items = list(F1 = 5, F2 = 5), K = c(5, 5), moderators = c("Age", "Male"), missing = 0.2,
            dif = list(y3 = c(Male = 0.5), y8 = c(Age = -0.4)), ldif = list(y4 = c(Male = 0.4))),
  E4 = list(N = 1000, items = list(F1 = 4, F2 = 4, F3 = 4), K = c(4, 4, 4), moderators = c("Age", "Male"),
            dif = list(y2 = c(Male = 0.5), y7 = c(Age = 0.4), y11 = c(Male = -0.5)), ldif = list(y3 = c(Age = 0.3))),
  E5 = list(N = 600, items = list(F1 = 6), K = 5, moderators = ~ Age * Male + Region,
            dif = list(y3 = c(Regionsouth = 0.6), y5 = c("Age:Male" = 0.4)), ldif = list(y4 = c(Male = 0.4))),
  E6 = list(N = 500, items = list(F1 = 4, F2 = 4), K = c(NA, 4), moderators = c("Age", "Male"),
            resvar = list(y2 = c(Male = 0.4)),
            dif = list(y3 = c(Male = 0.4), y7 = c(Age = -0.4)), ldif = list(y6 = c(Male = 0.3)))
)

# moderators as people have them: standardized age, gender, a region with three levels
make_moderators <- function(N) {
  data.frame(Age = round(stats::rnorm(N), 3), Male = stats::rbinom(N, 1, 0.5),
             Region = factor(sample(c("north", "south", "west"), N, replace = TRUE, prob = c(0.4, 0.35, 0.25))))
}

# the true parameter values of a model
true_values <- function(m, cs) {
  pt <- m$par; th <- stats::setNames(numeric(nrow(pt)), pt$name)
  K <- vapply(seq_len(m$P), function(j) if (m$cont[j]) NA_integer_ else length(m$levels[[j]]), 1L)
  for (r in seq_len(nrow(pt))) {
    b <- pt$block[r]; j <- pt$item[r]; it <- m$items[j]; mod <- m$moderators[pt$mod[r]]
    th[r] <- switch(b,
      tau     = (if (K[j] == 2) 0.4 else seq(-1.6, 1.6, length.out = K[j] - 1)[pt$k[r]]) + (cs$shift %||% 0) +
                0.15 * (j %% 3 - 1),
      nu0     = 0.2 * (j %% 3 - 1),
      lambda0 = if (m$cont[j]) 0.6 + 0.05 * (j %% 4) else 1.3 + 0.15 * (j %% 4),
      omega0  = log(0.4),
      lambda1 = cs$ldif[[it]][[mod]],
      beta    = cs$dif[[it]][[mod]],
      omega   = cs$resvar[[it]][[mod]],
      gamma   = if (mod == "Age") -0.2 else if (mod == "Male") -0.4 else 0.15,
      delta   = if (mod == "Male") 0.2 else 0.05,
      r0      = atanh(0.4),
      r1      = if (mod == "Male") 0.2 else 0)
  }
  th
}
`%||%` <- function(a, b) if (is.null(a)) b else a

fits <- list(); truth <- list()
for (cn in names(cases)) {
  cs <- cases[[cn]]
  set.seed(match(cn, names(cases)))
  n_items <- unlist(cs$items); P <- sum(n_items)
  items <- paste0("y", seq_len(P))
  loadings <- split(items, rep(names(cs$items), n_items))[names(cs$items)]
  K <- rep(cs$K, n_items)
  continuous <- items[is.na(K)]
  # placeholder responses define the categories of the model to simulate from
  d0 <- make_moderators(cs$N)
  for (j in seq_len(P)) d0[[items[j]]] <- if (is.na(K[j])) stats::rnorm(cs$N) else rep_len(seq_len(K[j]), cs$N)
  m_true <- suppressWarnings(mofia_model(d0, loadings = loadings, moderators = cs$moderators,
                                         threshold_moderation = lapply(cs$dif, names),
                                         loading_moderation = lapply(cs$ldif, names),
                                         resvar_moderation = lapply(cs$resvar, names),
                                         continuous = continuous, cor_moderation = length(loadings) == 2))
  theta <- true_values(m_true, cs)
  sim <- mofia_simulate(m_true, theta = theta, seed = 100 + match(cn, names(cases)))
  if (!is.null(cs$missing)) {                      # MAR: older respondents skip more items
    p <- stats::plogis(stats::qlogis(cs$missing) + 0.8 * sim$Age)
    for (it in items) sim[[it]][stats::runif(cs$N) < p] <- NA
    sim <- sim[rowSums(!is.na(sim[, items])) > 0, ]
  }
  truth[[cn]] <- list(model = m_true, theta = theta, data = sim)

  # the three invariance models; the first item of each factor is its anchor
  anchors <- vapply(loadings, `[`, "", 1)
  args <- list(sim, anchors = anchors, loadings = loadings, moderators = cs$moderators, continuous = continuous,
               cor_moderation = length(loadings) == 2,
               resvar_moderation = if (length(continuous)) continuous else NULL,
               fit_args = if (length(continuous) < P) list(nq = 15) else list())
  cat(sprintf("%s: N = %d, %d items, %d factor(s) ... ", cn, nrow(sim), P, length(loadings)))
  t0 <- Sys.time()
  inv <- do.call(mofia_invariance, args)
  cat(sprintf("%.0f s\n", as.numeric(Sys.time() - t0, units = "secs")))
  fits[[cn]] <- inv

  # data and Mplus inputs
  utils::write.table(mplus_data(inv$scalar$model, sim), file.path("data", paste0(cn, ".dat")),
                     row.names = FALSE, col.names = FALSE)
  for (type in c("scalar", "metric", "configural")) {
    f <- inv[[type]]; if (is.null(f)) next
    short <- c(scalar = "scalar", metric = "metric", configural = "conf")[[type]]
    mi <- mplus_input(f$model, sprintf("../data/%s.dat", cn), sprintf("%s %s (edge_cases/simulate_and_fit.R)", cn, type))
    writeLines(mi$input, file.path("MPLUS", sprintf("%s_%s.inp", cn, short)))
    utils::write.csv(mi$map, file.path("MPLUS", sprintf("%s_%s_map.csv", cn, short)), row.names = FALSE)
  }
}

save(fits, truth, cases, file = "edge_cases_results.RData")

# what compare_edge_cases.R needs, without the fits; MLR standard errors with the
# reduced information for models with categorical items (as Mplus computes them)
# and the exact information for continuous-only models
mofia_results <- lapply(stats::setNames(names(fits), names(fits)), function(cn) {
  inv <- fits[[cn]]
  information <- if (all(inv$scalar$model$cont)) "exact" else "reduced"
  types <- c("scalar", "metric", "configural")
  models <- lapply(stats::setNames(types, types), function(type) {
    f <- inv[[type]]
    if (is.null(f)) return(NULL)
    # the reduced information need not be positive definite in a sample (see ?mofia); then no SEs
    se <- tryCatch(sqrt(diag(vcov(f, se = "MLR", information = information))), error = function(e) {
      message(sprintf("%s %s: %s", cn, type, conditionMessage(e)))
      stats::setNames(rep(NA_real_, length(coef(f))), names(coef(f)))
    })
    list(N = f$model$N, logLik = as.numeric(logLik(f)), estimate = coef(f), se = se, information = information)
  })
  lrt <- do.call(rbind, lapply(list(c("metric", "configural"), c("scalar", "metric")), function(pair) {
    # the statistic needs the scaling factors, which need the reduced information (see above)
    t <- tryCatch(mofia_lrt(inv[[pair[1]]], inv[[pair[2]]], scaled = TRUE, information = information)$statistic,
                  error = function(e) NA_real_)
    data.frame(test = paste(pair[1], "vs", pair[2]),
               df = length(coef(inv[[pair[2]]])) - length(coef(inv[[pair[1]]])), statistic = t)
  }))
  list(models = models, lrt = lrt)
})
saveRDS(mofia_results, "edge_cases_mofia.rds")
for (cn in names(fits)) { cat("\n", cn, "\n"); print(fits[[cn]]) }
