################################################################################
# Write the Mplus input for a MoFIA model, and the map from MoFIA's parameter
# names to the rows of the Mplus output
#
# Covers what the edge cases use: ordinal (logit), continuous and mixed items;
# identification by the factor variances (baseline means 0, variances 1);
# moderated loadings, thresholds/intercepts, residual variances (continuous
# items), factor means, variances and correlations (Fisher z). In the Mplus
# input, the items are called Y1, Y2, ..., the factors F1, F2, ... and the
# moderator columns M1, M2, ... (Mplus names have at most 8 characters).
#
# Parameters that MoFIA moderates are written in MODEL CONSTRAINT with
# names by position: L<item>_<factor>_<moderator> (loadings; _0 = baseline),
# W<item>_<moderator> (log residual variances), D<factor>_<moderator> (log
# factor variances), Z<factor><factor>_<moderator> (Fisher-z correlations).
################################################################################

# wrap a statement at spaces so that no line is longer than Mplus's 90 characters
mplus_wrap <- function(text, indent = "      ", width = 78) {
  words <- strsplit(text, " ", fixed = TRUE)[[1]]
  lines <- character(0); line <- ""
  for (w in words) {
    if (nchar(line) && nchar(line) + 1 + nchar(w) > width) { lines <- c(lines, line); line <- paste0(indent, w) }
    else line <- if (nchar(line)) paste(line, w) else w
  }
  c(lines, line)
}

# model: a mofia_model (variance identification); data_file: the .dat file as
# seen from the input; title: TITLE line. Returns list(input = lines, map =
# data frame mofia -> where, as read_mplus_results() names the rows).
mplus_input <- function(model, data_file, title) {
  if (!identical(model$identification, "variance")) stop("Only identification = \"variance\".")
  if (!is.null(model$rescor)) stop("Residual correlations are not covered.")
  P <- model$P; D <- model$D; Q <- model$Q
  Y <- paste0("Y", seq_len(P)); Fa <- paste0("F", seq_len(D)); M <- paste0("M", seq_len(Q))
  pt <- model$par
  cont <- model$cont
  has <- function(b) any(pt$block == b)
  lin <- function(prefix, rows) {          # "prefix_q*Mq + ..." for the moderation rows
    if (!nrow(rows)) return(character(0))
    sprintf("%s_%d*%s", prefix, rows$mod, M[rows$mod])
  }
  new <- character(0); con <- character(0); mdl <- character(0)
  map <- data.frame(mofia = character(0), where = character(0))
  add_map <- function(name, where) map <<- rbind(map, data.frame(mofia = name, where = toupper(where)))
  NEWP <- "New/Additional Parameters"

  # factors: means 0, variances 1 or exp(moderation)
  dlin <- character(D)
  for (f in seq_len(D)) {
    mdl <- c(mdl, sprintf("[%s@0];", Fa[f]))
    dr <- pt[pt$block == "delta" & pt$factor == f, ]
    if (nrow(dr)) {
      mdl <- c(mdl, sprintf("%s* (fv%d);", Fa[f], f))
      terms <- lin(sprintf("d%d", f), dr)
      new <- c(new, sprintf("d%d_%d*0", f, dr$mod))
      con <- c(con, sprintf("fv%d = EXP(%s);", f, paste(terms, collapse = " + ")))
      dlin[f] <- paste(terms, collapse = " + ")
      for (r in seq_len(nrow(dr))) add_map(dr$name[r], sprintf("%s D%d_%d", NEWP, f, dr$mod[r]))
    } else mdl <- c(mdl, sprintf("%s@1;", Fa[f]))
  }
  # loadings
  for (r in which(pt$block == "lambda0")) {
    j <- pt$item[r]; f <- pt$factor[r]
    l1 <- pt[pt$block == "lambda1" & pt$item == j & pt$factor == f, ]
    if (nrow(l1)) {
      lab <- sprintf("ld%d_%d", j, f); base <- sprintf("l%d_%d", j, f)
      mdl <- c(mdl, sprintf("%s BY %s* (%s);", Fa[f], Y[j], lab))
      new <- c(new, sprintf("%s_0*1", base), sprintf("%s_%d*0", base, l1$mod))
      con <- c(con, sprintf("%s = %s_0 + %s;", lab, base, paste(lin(base, l1), collapse = " + ")))
      add_map(pt$name[r], sprintf("%s %s_0", NEWP, base))
      for (k in seq_len(nrow(l1))) add_map(l1$name[k], sprintf("%s %s_%d", NEWP, base, l1$mod[k]))
    } else {
      mdl <- c(mdl, sprintf("%s BY %s*;", Fa[f], Y[j]))
      add_map(pt$name[r], sprintf("%s BY %s", Fa[f], Y[j]))
    }
  }
  # factor means
  for (f in seq_len(D)) {
    g <- pt[pt$block == "gamma" & pt$factor == f, ]
    if (nrow(g)) {
      mdl <- c(mdl, sprintf("%s ON %s;", Fa[f], paste(M[g$mod], collapse = " ")))
      for (r in seq_len(nrow(g))) add_map(g$name[r], sprintf("%s ON %s", Fa[f], M[g$mod[r]]))
    }
  }
  # factor correlations (Fisher z), scaled by the factor standard deviations
  if (D > 1) for (p in seq_len(nrow(model$pairs))) {
    a <- model$pairs[p, 1]; b <- model$pairs[p, 2]
    z0 <- pt[pt$block == "r0" & pt$pair == p, ]; z1 <- pt[pt$block == "r1" & pt$pair == p, ]
    if (!nrow(z0)) next
    if (!grepl("^zcor", z0$name)) stop("Only cov_param = \"fisherz\".")
    zl <- sprintf("z%d%d", a, b)
    mdl <- c(mdl, sprintf("%s WITH %s* (cv%d%d);", Fa[a], Fa[b], a, b))
    new <- c(new, sprintf("%s_0*0.3", zl), if (nrow(z1)) sprintf("%s_%d*0", zl, z1$mod))
    z <- paste(c(sprintf("%s_0", zl), lin(zl, z1)), collapse = " + ")
    sdterm <- paste(dlin[c(a, b)][nzchar(dlin[c(a, b)])], collapse = " + ")
    con <- c(con, sprintf("cv%d%d = (EXP(2*(%s)) - 1) / (EXP(2*(%s)) + 1)%s;", a, b, z, z,
                          if (nzchar(sdterm)) sprintf(" * EXP((%s)/2)", sdterm) else ""))
    add_map(z0$name, sprintf("%s %s_0", NEWP, zl))
    for (r in seq_len(nrow(z1))) add_map(z1$name[r], sprintf("%s %s_%d", NEWP, zl, z1$mod[r]))
  }
  # thresholds / intercepts and their moderation
  for (j in seq_len(P)) {
    b <- pt[pt$block == "beta" & pt$item == j, ]
    if (nrow(b)) {
      mdl <- c(mdl, sprintf("%s ON %s;", Y[j], paste(M[b$mod], collapse = " ")))
      for (r in seq_len(nrow(b))) add_map(b$name[r], sprintf("%s ON %s", Y[j], M[b$mod[r]]))
    }
    for (r in which(pt$block == "tau" & pt$item == j)) add_map(pt$name[r], sprintf("Thresholds %s$%d", Y[j], pt$k[r]))
    for (r in which(pt$block == "nu0" & pt$item == j)) add_map(pt$name[r], sprintf("Intercepts %s", Y[j]))
  }
  # residual variances of continuous items: always exp(w0 + moderation), so that w0 is comparable
  for (j in which(cont)) {
    w0 <- pt[pt$block == "omega0" & pt$item == j, ]; w <- pt[pt$block == "omega" & pt$item == j, ]
    mdl <- c(mdl, sprintf("%s* (rv%d);", Y[j], j))
    new <- c(new, sprintf("w%d_0*-0.5", j), if (nrow(w)) sprintf("w%d_%d*0", j, w$mod))
    con <- c(con, sprintf("rv%d = EXP(%s);", j, paste(c(sprintf("w%d_0", j), lin(sprintf("w%d", j), w)), collapse = " + ")))
    add_map(w0$name, sprintf("%s W%d_0", NEWP, j))
    for (r in seq_len(nrow(w))) add_map(w$name[r], sprintf("%s W%d_%d", NEWP, j, w$mod[r]))
  }
  unknown <- setdiff(pt$name, map$mofia)
  if (length(unknown)) stop("Not mapped to Mplus: ", paste(unknown, collapse = ", "))

  categorical <- Y[!cont]
  analysis <- c("TYPE = GENERAL;", "ESTIMATOR = MLR;", "INFORMATION = OBSERVED;",
                if (length(categorical)) c("LINK = LOGIT;", "ALGORITHM = INTEGRATION;", "INTEGRATION = 15;",
                                           "LOGCRITERION = 0.00001;")
                else c("ITERATIONS = 10000;", "CONVERGENCE = 1.0E-8;"))
  input <- c(sprintf("TITLE:    %s", title),
             sprintf("DATA:     FILE = \"%s\";", data_file),
             mplus_wrap(sprintf("VARIABLE: NAMES = %s;", paste(c(Y, M), collapse = " ")), "          "),
             mplus_wrap(sprintf("          USEVARIABLES = %s;", paste(c(Y, M), collapse = " ")), "          "),
             if (length(categorical)) mplus_wrap(sprintf("          CATEGORICAL = %s;", paste(categorical, collapse = " ")),
                                                 "          "),
             "          MISSING = ALL (-99);",
             mplus_wrap(sprintf("          CONSTRAINT = %s;", paste(M, collapse = " ")), "          "),
             paste0(c("ANALYSIS: ", rep("          ", length(analysis) - 1)), analysis),
             "MODEL:", paste0("  ", mdl),
             if (length(con)) c("MODEL CONSTRAINT:", mplus_wrap(sprintf("  NEW(%s);", paste(new, collapse = " "))),
                                unlist(lapply(con, function(s) mplus_wrap(paste0("  ", s))))))
  list(input = input, map = map)
}

# the data for Mplus: items (missing = -99) and the model's moderator columns, no header
mplus_data <- function(model, data) {
  Yd <- as.matrix(data[model$cases$index, model$items, drop = FALSE]); Yd[is.na(Yd)] <- -99
  cbind(Yd, model$X)
}
