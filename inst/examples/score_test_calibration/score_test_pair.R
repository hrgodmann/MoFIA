################################################################################
# Calibration of mofia_score_test() without DIF, with a residual correlation
#
# What this script does
#   The design of score_test_null.R (screen part; six ordinal items with 5
#   categories, logit, N = 500), with a residual correlation between y1 and y2
#   (sign +): u ~ N(0, psi) is added to both latent responses, with
#   psi = v rho / (1 - rho) and v = pi^2 / 3. The scalar model with the pair is
#   fitted and screened by parameter and by item.
#     Cell A: rho = .3 (the pair is in the interior).
#     Cell B: rho = 0 (the pair's variance is at its bound, psi = 0, in about
#             half of the fits). The same data are also screened with the
#             scalar model without the pair (correctly specified), as a paired
#             reference.
#   Reports the rejection rate of single tests at .05 and .01, the rate below
#   .05/m, and the familywise error rate (any rejection) unadjusted, with Holm
#   and with BH, for the robust (MLR) and the model-based (ML) statistic; in
#   cell B also split by whether the pair is at its bound; and by parameter
#   type and whether the item belongs to the pair.
#   The results in results_pair.txt come from this script with the settings
#   below (seeds are set per replication).
#
# Running time: about half an hour with 8 cores. mclapply() runs serially on
# Windows; set cores <- 1 there.
################################################################################

library(MoFIA)
options(mofia.threads = 1)
cores <- 8
N <- 500L
R <- 1000L

gen <- function(N, seed, rho) {
  set.seed(seed); x <- rnorm(N); z <- rbinom(N, 1, .5)
  eta <- 0.3 * x - 0.2 * z + exp(0.1 * x) * rnorm(N)
  lam <- c(1.0, 1.2, 1.4, 1.6, 0.9, 1.3)
  psi <- (pi^2 / 3) * rho / (1 - rho); u <- if (psi > 0) rnorm(N, 0, sqrt(psi)) else rep(0, N)
  Y <- sapply(1:6, function(j) findInterval(lam[j] * eta + (j <= 2) * u + rlogis(N), c(-1.5, -0.5, 0.5, 1.5) + 0.2 * (j - 3.5)))
  d <- data.frame(Y, x = x, z = z); names(d)[1:6] <- paste0("y", 1:6); d
}
model_for <- function(d, pair)
  suppressWarnings(mofia_model(d, items = paste0("y", 1:6), moderators = c("x", "z"),
                               rescor = if (pair) list(items = c("y1", "y2"), sign = 1)))
tab <- function(s) data.frame(test = s$test, df = s$df, p_mlr = s$p, p_ml = pchisq(s$statistic_ML, s$df, lower.tail = FALSE))
screen <- function(f) list(param = tab(suppressWarnings(mofia_score_test(f))), item = tab(suppressWarnings(mofia_score_test(f, by = "item"))))

one <- function(cell, r) {
  rho <- c(A = .3, B = 0)[[cell]]
  seed <- 7e6 + 1e6 * (cell == "B") + 1e4 * N + r
  d <- gen(N, seed, rho)
  tryCatch({
    f <- suppressWarnings(mofia(model_for(d, TRUE)))
    if (!isTRUE(f$converged)) stop("not converged")
    rc <- mofia_rescor(f)
    x <- c(list(r = r, seed = seed, status = as.character(rc$status), rho_hat = rc$rho), screen(f))
    if (cell == "B") {
      f0 <- suppressWarnings(mofia(model_for(d, FALSE)))
      x$nopair <- if (isTRUE(f0$converged)) screen(f0) else list(error = "not converged")
    }
    x
  }, error = function(e) list(r = r, seed = seed, error = conditionMessage(e)))
}
runs <- lapply(c(A = "A", B = "B"), function(cell)
  parallel::mclapply(seq_len(R), function(r) one(cell, r), mc.cores = cores, mc.preschedule = FALSE))


############### Summary
rate <- function(P, m) {
  p <- unlist(P); fw <- function(adj) mean(vapply(P, function(q) any(p.adjust(q, adj) < .05), TRUE))
  c(rej05 = mean(p < .05), rej01 = mean(p < .01), below_05_m = mean(p < .05 / m), fwer_none = fw("none"),
    fwer_holm = fw("holm"), fwer_bh = fw("BH"))
}
rows <- list()
for (cell in c("A", "B")) {
  rs <- runs[[cell]]; err <- vapply(rs, function(r) !is.null(r$error), TRUE); ok <- rs[!err]
  status <- vapply(ok, `[[`, "", "status")
  cat(sprintf("Cell %s (rho = %s): %d replications, %d errors; pair status: %s; mean rho-hat %.3f (MC SE %.3f)\n",
              cell, if (cell == "A") ".3" else "0", length(rs), sum(err),
              paste(names(table(status)), table(status), sep = " ", collapse = ", "),
              mean(vapply(ok, `[[`, 0, "rho_hat")), sd(vapply(ok, `[[`, 0, "rho_hat")) / sqrt(length(ok))))
  splits <- c(list(all = rep(TRUE, length(ok))),
              if (cell == "B") list(interior = status == "interior", boundary = status != "interior"))
  for (sp in names(splits)) for (by in c("param", "item")) for (st in c("p_mlr", "p_ml")) {
    sel <- ok[splits[[sp]]]; if (!length(sel)) next
    P <- lapply(sel, function(r) r[[by]][[st]]); m <- length(P[[1]])
    rows[[length(rows) + 1]] <- data.frame(cell = cell, fit = "pair", split = sp, reps = length(P), by = by,
                                           statistic = sub("p_", "", st), m = m, t(rate(P, m)))
    if (cell == "B") {
      Q <- lapply(sel, function(r) if (is.null(r$nopair$error)) r$nopair[[by]][[st]] else NULL)
      keep <- !vapply(Q, is.null, TRUE)
      rows[[length(rows) + 1]] <- data.frame(cell = cell, fit = "no pair", split = sp, reps = sum(keep), by = by,
                                             statistic = sub("p_", "", st), m = m, t(rate(Q[keep], m)))
    }
  }
}
print(do.call(rbind, rows), digits = 3, row.names = FALSE)

by_type <- list()
for (cell in c("A", "B")) {
  ok <- Filter(function(r) is.null(r$error), runs[[cell]])
  for (st in c("p_mlr", "p_ml")) {
    p <- unlist(lapply(ok, function(r) r$param[[st]])); test <- unlist(lapply(ok, function(r) r$param$test))
    type <- sub("\\[.*", "", test); pair_item <- sub("^[a-z0-9]+\\[([^,]+),.*$", "\\1", test) %in% c("y1", "y2")
    for (ty in unique(type)) for (pi in c(TRUE, FALSE)) {
      s <- type == ty & pair_item == pi
      by_type[[length(by_type) + 1]] <- data.frame(cell = cell, statistic = sub("p_", "", st), type = ty,
                                                   items = if (pi) "pair items" else "other items", tests = sum(s),
                                                   rej05 = mean(p[s] < .05), rej01 = mean(p[s] < .01))
    }
  }
}
print(do.call(rbind, by_type), digits = 3, row.names = FALSE)
