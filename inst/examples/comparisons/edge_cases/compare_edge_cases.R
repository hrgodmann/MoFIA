############### Compare MoFIA with Mplus on the simulated edge cases
#
# Needs the MoFIA results (edge_cases_mofia.rds, written by simulate_and_fit.R)
# and the Mplus outputs: run every MPLUS/*.inp in Mplus, so that the .out files
# are next to the inputs. The script prints two tables:
#   1. per model: N, parameters, log-likelihoods, largest difference in the
#      estimates, and the range of the SE ratios (Mplus / MoFIA, as in
#      ../compare_MoFIA_Mplus.R);
#   2. the scaled likelihood-ratio tests between the nested models.
# Models whose Mplus output is missing are skipped with a message.
#
# Standard errors: MLR. For models with categorical items MoFIA uses the reduced
# information, which is what Mplus computes; for continuous-only models the exact
# information (see ../README.md). MoFIA is not needed to run this script.

if (!exists("edge_dir")) edge_dir <- "."      # the folder with MPLUS/ and edge_cases_mofia.rds
mplus_dir <- file.path(edge_dir, "MPLUS")
mofia <- readRDS(file.path(edge_dir, "edge_cases_mofia.rds"))


############### Read an Mplus output file (as in ../compare_MoFIA_Mplus.R)

mplus_value <- function(lines, label) {
  line <- grep(label, lines, fixed = TRUE, value = TRUE)[1]
  as.numeric(tail(strsplit(trimws(line), "\\s+")[[1]], 1))
}

read_mplus_results <- function(lines) {
  first <- grep("^MODEL RESULTS", lines) + 1
  headings <- grep("^[A-Z][A-Z ]+$", lines)
  last <- min(headings[headings > first]) - 1
  section <- ""
  rows <- data.frame()
  for (line in lines[first:last]) {
    if (trimws(line) == "") next
    parts <- strsplit(trimws(line), "\\s+")[[1]]
    if (startsWith(line, "    ") && length(parts) == 5) {
      rows <- rbind(rows, data.frame(where = toupper(paste(section, parts[1])),
                                     estimate = as.numeric(parts[2]), se = as.numeric(parts[3])))
    } else {
      section <- gsub("\\s+", " ", trimws(line))
    }
  }
  rows
}

read_mplus <- function(file) {
  lines <- readLines(file)
  if (!length(grep("^MODEL RESULTS", lines)))
    stop(sprintf("%s has no MODEL RESULTS (did Mplus stop with an error?)", basename(file)), call. = FALSE)
  list(N       = mplus_value(lines, "Number of observations"),
       npar    = mplus_value(lines, "Number of Free Parameters"),
       logLik  = mplus_value(lines, "H0 Value"),
       scaling = mplus_value(lines, "H0 Scaling Correction Factor"),
       results = read_mplus_results(lines))
}

# Satorra-Bentler (2001) scaled difference test from two Mplus outputs; model 0 is the smaller one
satorra_bentler <- function(small, large) {
  cd <- (small$npar * small$scaling - large$npar * large$scaling) / (small$npar - large$npar)
  -2 * (small$logLik - large$logLik) / cd
}


# A factor and its reflection (all its loadings, mean effects and correlations
# with the sign reversed) fit equally well, and the anchor loadings are free, so
# either program may return a factor the other way round. Before comparing, each
# MoFIA factor is turned to match Mplus, judged by its largest loading.
orient <- function(d) {
  block <- sub("\\[.*", "", d$name)
  args <- strsplit(gsub(".*\\[|\\]", "", d$name), ",")
  fac <- vapply(seq_along(args), function(i) switch(block[i], lambda0 = , lambda1 = args[[i]][2],
                                                     gamma = args[[i]][1], NA_character_), "")
  flip <- character(0)
  for (f in unique(fac[block == "lambda0"])) {
    k <- which(block == "lambda0" & fac == f)
    k <- k[which.max(abs(d$MoFIA[k]))]
    if (sign(d$MoFIA[k]) != sign(d$Mplus[k])) flip <- c(flip, f)
  }
  s <- ifelse(fac %in% flip, -1, 1)
  pair <- block %in% c("zcor0", "zcor1")
  s[pair] <- vapply(args[pair], function(a) if (xor(a[1] %in% flip, a[2] %in% flip)) -1 else 1, 1)
  d$MoFIA <- s * d$MoFIA
  attr(d, "flipped") <- flip
  d
}


############### Compare the models

types <- c(scalar = "scalar", metric = "metric", configural = "conf")
comparison <- data.frame()
mplus <- list()
for (cn in names(mofia)) {
  for (type in names(types)) {
    fit <- mofia[[cn]]$models[[type]]
    if (is.null(fit)) next
    out <- file.path(mplus_dir, sprintf("%s_%s.out", cn, types[[type]]))
    if (!file.exists(out)) { message("No Mplus output for ", cn, " ", type, ": skipped"); next }
    mp <- read_mplus(out)
    mplus[[paste(cn, type)]] <- mp
    map <- utils::read.csv(file.path(mplus_dir, sprintf("%s_%s_map.csv", cn, types[[type]])))

    est <- fit$estimate; se <- fit$se
    row <- match(map$where, mp$results$where)
    if (anyNA(row))
      stop(sprintf("%s %s: not in the Mplus output: %s", cn, type,
                   paste(map$where[is.na(row)], collapse = ", ")), call. = FALSE)
    if (!setequal(map$mofia, names(est)))
      stop(sprintf("%s %s: the map does not cover the MoFIA parameters", cn, type), call. = FALSE)
    d <- data.frame(name = map$mofia, MoFIA = est[map$mofia], Mplus = mp$results$estimate[row],
                    se_MoFIA = se[map$mofia], se_Mplus = mp$results$se[row])
    d <- orient(d)
    ok <- is.finite(d$se_MoFIA) & is.finite(d$se_Mplus) & d$se_MoFIA > 0   # MoFIA: NA if not available
    comparison <- rbind(comparison, data.frame(
      case = cn, model = type,
      N_MoFIA = fit$N, N_Mplus = mp$N,
      npar_MoFIA = length(est), npar_Mplus = mp$npar,
      logLik_MoFIA = round(fit$logLik, 3), logLik_Mplus = mp$logLik,
      max_abs_estimate_difference = round(max(abs(d$MoFIA - d$Mplus)), 4),
      se_ratio_min = if (any(ok)) round(min(d$se_Mplus[ok] / d$se_MoFIA[ok]), 3) else NA,
      se_ratio_max = if (any(ok)) round(max(d$se_Mplus[ok] / d$se_MoFIA[ok]), 3) else NA,
      information_MoFIA = fit$information,
      reflected = paste(attr(d, "flipped"), collapse = " ")))
  }
}
print(comparison, row.names = FALSE)


############### Scaled likelihood-ratio tests between the nested models

lr_tests <- data.frame()
for (cn in names(mofia)) {
  for (pair in list(c("metric", "configural"), c("scalar", "metric"))) {    # c(smaller, larger)
    small <- mplus[[paste(cn, pair[1])]]; large <- mplus[[paste(cn, pair[2])]]
    if (is.null(small) || is.null(large)) next
    test <- mofia[[cn]]$lrt[mofia[[cn]]$lrt$test == paste(pair[1], "vs", pair[2]), ]
    lr_tests <- rbind(lr_tests, data.frame(
      case = cn, test = test$test, df = test$df,
      chisq_MoFIA = round(test$statistic, 3), chisq_Mplus = round(satorra_bentler(small, large), 3)))
  }
}
print(lr_tests, row.names = FALSE)

# To save both tables, uncomment:
# write.csv(comparison, file.path(edge_dir, "edge_cases_models.csv"), row.names = FALSE)
# write.csv(lr_tests,   file.path(edge_dir, "edge_cases_lr_tests.csv"), row.names = FALSE)
