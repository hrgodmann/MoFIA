# The 'anchors' argument of mofia_model(), the selection of moderation effects in mofia_wald() by item, factor,
# moderator and type, and the labels of summary() in the Wald print and in tidy().

skip_extended_on_cran()                 # see helper-extended.R

ub4 <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession")
syn4 <- "UB =~ SpiritsGhosts + GnomesElves + Aliens + DevilPossession"
free <- setdiff(ub4, "SpiritsGhosts")

test_that("anchors are taken out of TRUE and give the model with the other items listed", {
  data(parabelief)
  a <- mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"), threshold_moderation = TRUE,
                   loading_moderation = TRUE, anchors = "SpiritsGhosts")
  b <- mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"), threshold_moderation = free, loading_moderation = free)
  expect_identical(a$par, b$par)
  expect_identical(a$threshold_mod, b$threshold_mod); expect_identical(a$loading_mod, b$loading_mod)
  # only the TRUE specification is changed; the other one stays as given
  c1 <- mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"), threshold_moderation = TRUE,
                    loading_moderation = "Aliens", anchors = "SpiritsGhosts")
  expect_false(any(c1$threshold_mod["SpiritsGhosts", ]))
  expect_identical(rownames(c1$loading_mod)[apply(c1$loading_mod, 1, any)], "Aliens")
  # duplicated anchors and several anchors
  d <- mofia_model(parabelief, model = syn4, moderators = "Male", threshold_moderation = TRUE,
                   anchors = c("SpiritsGhosts", "Aliens", "SpiritsGhosts"))
  expect_identical(rownames(d$threshold_mod)[d$threshold_mod[, 1]], c("GnomesElves", "DevilPossession"))
  # without moderators, anchors change nothing
  e <- mofia_model(parabelief, model = syn4, anchors = "SpiritsGhosts")
  expect_identical(e$par, mofia_model(parabelief, model = syn4)$par)
})

test_that("anchors are checked", {
  data(parabelief)
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_moderation = TRUE, anchors = "Spirits"),
               "not among the items: Spirits")
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_moderation = TRUE, anchors = 1),
               "character vector")
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_moderation = TRUE,
                           anchors = character()), "character vector")
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_moderation = c("Aliens", "SpiritsGhosts"),
                           anchors = "SpiritsGhosts"), "Anchor SpiritsGhosts is moderated in 'threshold_moderation'")
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", loading_moderation = list(SpiritsGhosts = "Male",
                           Aliens = "Male"), anchors = c("SpiritsGhosts", "Aliens")),
               "Anchors SpiritsGhosts, Aliens are moderated in 'loading_moderation'")
  expect_error(mofia_model(parabelief, model = syn4, anchors = "Alienz", identification = "marker"),
               "not among the items: Alienz")                    # also without moderators
  # the identification error points to the argument
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_moderation = TRUE), "with 'anchors'")
})

test_that("with marker identification, the default marker is an anchor", {
  data(parabelief)
  m <- mofia_model(parabelief, model = syn4, moderators = "Age", threshold_moderation = TRUE, loading_moderation = TRUE,
                   anchors = "Aliens", identification = "marker")
  expect_identical(m$items[m$markers], "Aliens")
  m2 <- mofia_model(parabelief, model = syn4, moderators = "Age", identification = "marker", anchors = "Aliens")
  expect_identical(m2$items[m2$markers], "Aliens")
  m3 <- mofia_model(parabelief, model = syn4, moderators = "Age", identification = "marker")
  expect_identical(m3$items[m3$markers], "SpiritsGhosts")
  # the first anchor in the order given, as in mofia_invariance()
  m4 <- mofia_model(parabelief, model = syn4, moderators = "Age", identification = "marker",
                    anchors = c("Aliens", "SpiritsGhosts"))
  expect_identical(m4$items[m4$markers], "Aliens")
})

test_that("a matrix or array with one TRUE cell is an explicit specification, not TRUE", {
  data(parabelief)
  lm <- array(TRUE, c(1, 1, 1), dimnames = list("Aliens", "eta", "Male"))
  expect_error(suppressWarnings(mofia_model(parabelief, items = "Aliens", moderators = "Male", var_moderation = FALSE,
                                            mean_moderation = FALSE, loading_moderation = lm, anchors = "Aliens")),
               "Anchor Aliens is moderated in 'loading_moderation'")
})

test_that("mofia_wald() selects moderation effects by item, factor, moderator and type", {
  data(parabelief)
  fit <- mofia(mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"), threshold_moderation = TRUE,
                           loading_moderation = "Aliens", anchors = "SpiritsGhosts"))
  sel <- function(...) strsplit(mofia_wald(fit, ...)$parameters, ", ", fixed = TRUE)[[1]]
  expect_identical(sel(items = "Aliens", type = "threshold"), c("beta[Aliens,Age]", "beta[Aliens,Male]"))
  expect_identical(sel(moderators = "Age", type = "threshold"),
                   c("beta[GnomesElves,Age]", "beta[Aliens,Age]", "beta[DevilPossession,Age]"))
  expect_identical(sel(items = "Aliens"),
                   c("lambda1[Aliens,UB,Age]", "lambda1[Aliens,UB,Male]", "beta[Aliens,Age]", "beta[Aliens,Male]"))
  expect_identical(sel(type = c("mean", "var")), c("gamma[UB,Age]", "gamma[UB,Male]", "delta[UB,Age]", "delta[UB,Male]"))
  expect_identical(sel(type = "loading", moderators = "Male"), "lambda1[Aliens,UB,Male]")
  # the same statistic as with the names
  expect_equal(mofia_wald(fit, items = "Aliens", type = "threshold")$statistic,
               mofia_wald(fit, c("beta[Aliens,Age]", "beta[Aliens,Male]"))$statistic)
  # factors: the factor's own effects and those of its items; all moderation effects without other conditions
  expect_identical(sel(factors = "UB"), sel(type = c("threshold", "loading", "resvar", "mean", "var", "cor")))
  expect_false(any(grepl("^(tau|lambda0)\\[", sel(factors = "UB"))))
})

test_that("mofia_wald() checks the selection", {
  data(parabelief)
  fit <- mofia(mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"), threshold_moderation = "Aliens"))
  expect_error(mofia_wald(fit, items = "Alien"), "Unknown 'items': Alien. The model's items: SpiritsGhosts")
  expect_error(mofia_wald(fit, type = "thresholds"), "Unknown 'type': thresholds. Types: threshold, loading")
  expect_error(mofia_wald(fit, moderators = "age"), "Unknown 'moderators': age")
  expect_error(mofia_wald(fit, factors = "F"), "Unknown 'factors': F")
  expect_error(mofia_wald(fit, items = NA_character_), "character vector")
  expect_error(mofia_wald(fit, items = "GnomesElves", type = "threshold"),
               'No moderation effect in the model matches items = "GnomesElves"; type = "threshold"')
  expect_error(mofia_wald(fit, type = "loading"), "No moderation effect")
  expect_error(mofia_wald(fit, "beta[Aliens,Age]", items = "Aliens"), "not both")
  expect_error(mofia_wald(fit), "Give the parameters to test")
  # positional names still work
  expect_identical(mofia_wald(fit, "beta[Aliens,Age]")$df, 1L)
})

test_that("the Wald print and tidy() show the labels of summary(), the names stay in the data", {
  data(parabelief)
  fit <- mofia(mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"), threshold_moderation = "Aliens",
                           loading_moderation = "Aliens"))
  w <- mofia_wald(fit, items = "Aliens")
  out <- capture.output(print(w))
  expect_match(out[1], "^Wald test that these 4 parameters are 0:$")
  expect_true(any(grepl("UB =~ Aliens x Age, UB =~ Aliens x Male, Aliens ~ Age, Aliens ~ Male", out, fixed = TRUE)))
  expect_false(any(grepl("beta[", out, fixed = TRUE)))
  expect_false(any(grepl("as.data.frame", out, fixed = TRUE)))
  expect_identical(w$parameters, "lambda1[Aliens,UB,Age], lambda1[Aliens,UB,Male], beta[Aliens,Age], beta[Aliens,Male]")
  # without the labels (e.g. a rebuilt data frame), the names are printed
  w2 <- structure(as.data.frame(w), class = c("mofia_wald", "data.frame")); attr(w2, "labels") <- NULL
  o2 <- capture.output(print(w2))
  expect_true(any(grepl("beta[Aliens,Age]", o2, fixed = TRUE)))
  expect_false(any(grepl("Parameter names", o2)))
  # labels belong to their parameters: after rbind() of two tests of the same size, the second row prints its names
  a <- mofia_wald(fit, items = "Aliens", type = "threshold"); b <- mofia_wald(fit, type = "mean")
  o3 <- capture.output(print(rbind(a, b)[2L, , drop = FALSE]))
  expect_true(any(grepl("gamma[UB,Age], gamma[UB,Male]", o3, fixed = TRUE)))
  expect_false(any(grepl("Aliens", o3)))
  # baseline variances are tested and tidied on the log scale, and labelled so
  fm <- mofia(mofia_model(parabelief, model = syn4, moderators = "Male", identification = "marker"))
  expect_true(any(grepl("log var(UB)", capture.output(print(mofia_wald(fm, "delta0[UB]"))), fixed = TRUE)))
  # tidy(): a label column next to the names
  skip_if_not_installed("generics")
  td <- generics::tidy(fit)
  expect_identical(names(td)[1:3], c("term", "label", "type"))
  lab <- setNames(td$label, td$term)
  expect_identical(unname(lab[c("tau[SpiritsGhosts,1]", "lambda0[Aliens,UB]", "lambda1[Aliens,UB,Age]",
                                "beta[Aliens,Male]", "gamma[UB,Age]", "delta[UB,Male]")]),
                   c("SpiritsGhosts|t1", "UB =~ Aliens", "UB =~ Aliens x Age", "Aliens ~ Male", "UB ~ Age",
                     "log var(UB) ~ Male"))
  tm <- generics::tidy(fm)
  expect_identical(tm$label[tm$term == "delta0[UB]"], "log var(UB)")
})

test_that("the moderation arguments have new names; the old ones still work, with a warning", {
  data(parabelief)
  a <- mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"), threshold_moderation = list(Aliens = "Male"),
                   loading_moderation = "Aliens", mean_moderation = "Age", var_moderation = FALSE)
  expect_warning(b <- mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"),
                                  threshold_mod = list(Aliens = "Male"), loading_mod = "Aliens", mean_mod = "Age",
                                  var_mod = FALSE),
                 "'loading_mod', 'threshold_mod', 'mean_mod', 'var_mod' of mofia_model\\(\\) are deprecated")
  expect_identical(a$par, b$par)
  expect_warning(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_mod = "Aliens"),
                 "use 'threshold_moderation' instead")
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_mod = "Aliens",
                           threshold_moderation = "Aliens"), "not both")
  expect_no_warning(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_moderation = "Aliens"))
  # error messages use the new names
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_moderation = list(Alien = "Male")),
               "Unknown item in threshold_moderation: Alien")
  expect_error(mofia_invariance(parabelief, anchors = "Aliens", model = syn4, moderators = "Male",
                                threshold_mod = "Sorcery"), "'threshold_mod' is set by mofia_invariance")
  # mofia_drop() rebuilds through the new names, without warnings
  expect_no_warning(mofia_drop(a, "beta[Aliens,Male]"))
})

test_that("a term of the moderator formula stands for its columns wherever moderators are named", {
  data(parabelief)
  d <- parabelief
  d$AgeGroup <- cut(d$Age, c(-Inf, -0.5, 0.5, Inf), labels = c("young", "middle", "old"))
  m <- mofia_model(d, model = syn4, moderators = ~ AgeGroup * Male,
                   threshold_moderation = list(Aliens = "AgeGroup", DevilPossession = "AgeGroup:Male"),
                   mean_moderation = c("AgeGroup", "Male"), var_moderation = list(UB = "Male"))
  expect_identical(m$design$term_columns$AgeGroup, c("AgeGroupmiddle", "AgeGroupold"))
  expect_identical(colnames(m$threshold_mod)[m$threshold_mod["Aliens", ]], c("AgeGroupmiddle", "AgeGroupold"))
  expect_identical(colnames(m$threshold_mod)[m$threshold_mod["DevilPossession", ]],
                   c("AgeGroupmiddle:Male", "AgeGroupold:Male"))
  expect_identical(colnames(m$mean_mod)[m$mean_mod[1, ]], c("AgeGroupmiddle", "AgeGroupold", "Male"))
  expect_identical(colnames(m$var_mod)[m$var_mod[1, ]], "Male")
  # column names still work, alone or mixed with terms
  m2 <- mofia_model(d, model = syn4, moderators = ~ AgeGroup * Male,
                    threshold_moderation = list(Aliens = c("AgeGroupold", "Male")), mean_moderation = "AgeGroupold")
  expect_identical(colnames(m2$threshold_mod)[m2$threshold_mod["Aliens", ]], c("AgeGroupold", "Male"))
  expect_error(mofia_model(d, model = syn4, moderators = ~ AgeGroup + Male, threshold_moderation = list(Aliens = "Group")),
               "Unknown moderator")
  # the same in mofia_wald()
  fit <- mofia(mofia_model(d, model = syn4, moderators = ~ AgeGroup + Male,
                           threshold_moderation = list(Aliens = "AgeGroup")))
  expect_identical(strsplit(mofia_wald(fit, moderators = "AgeGroup", type = "threshold")$parameters, ", ")[[1]],
                   c("beta[Aliens,AgeGroupmiddle]", "beta[Aliens,AgeGroupold]"))
  expect_error(mofia_wald(fit, moderators = "Group"), "Unknown 'moderators': Group")
})

test_that("mofia_drop() and mofia_wald() accept the labels of summary()", {
  data(parabelief)
  fit <- mofia(mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"),
                           threshold_moderation = list(Aliens = TRUE, DevilPossession = "Age"),
                           loading_moderation = list(Aliens = "Age")))
  by_name <- mofia_drop(fit, c("beta[Aliens,Male]", "lambda1[Aliens,UB,Age]", "delta[UB,Male]"))
  by_label <- mofia_drop(fit, c("Aliens ~ Male", "UB =~ Aliens x Age", "log var(UB) ~ Male"))
  expect_identical(by_label$par, by_name$par)
  expect_identical(mofia_drop(fit, c("Aliens~Male", "  UB=~Aliens x Age", "log var(UB)~ Male"))$par, by_name$par)
  expect_error(mofia_drop(fit, "Aliens ~ Sex"), "Not a parameter of this model: Aliens ~ Sex")
  expect_error(mofia_drop(fit, "Aliens|t1"), "Only moderation effects can be dropped.*Aliens\\|t1 \\(tau\\[Aliens,1\\]\\)")
  w1 <- mofia_wald(fit, c("Aliens ~ Age", "Aliens ~ Male")); w2 <- mofia_wald(fit, c("beta[Aliens,Age]", "beta[Aliens,Male]"))
  expect_equal(w1$statistic, w2$statistic); expect_identical(w1$parameters, w2$parameters)
  expect_identical(mofia_wald(fit, "Aliens|t1")$parameters, "tau[Aliens,1]")
  expect_error(mofia_wald(fit, c("Aliens ~ Age", "beta[Aliens,Age]")), "more than once")
  expect_error(mofia_wald(fit, "Aliens ~ Sex"), "Unknown parameter")
  # a label of several parameters: an item named like the factor
  d <- parabelief; d$eta <- d$Aliens
  f2 <- mofia(mofia_model(d, items = c("SpiritsGhosts", "GnomesElves", "eta", "DevilPossession"), moderators = "Male",
                          threshold_moderation = "eta"))
  expect_error(mofia_drop(f2, "eta ~ Male"), "label of several parameters \\(beta\\[eta,Male\\], gamma\\[eta,Male\\]\\)")
  expect_error(mofia_wald(f2, "eta ~ Male"), "label of several parameters")
  expect_identical(mofia_wald(f2, "gamma[eta,Male]")$df, 1L)
})

test_that("continuous = TRUE makes all items continuous", {
  data(parabelief)
  a <- mofia_model(parabelief, model = syn4, moderators = "Male", continuous = TRUE)
  b <- mofia_model(parabelief, model = syn4, moderators = "Male", continuous = ub4)
  expect_identical(a$par, b$par); expect_true(all(a$cont))
  expect_false(any(mofia_model(parabelief, model = syn4, moderators = "Male", continuous = FALSE)$cont))
  expect_error(mofia_model(parabelief, model = syn4, continuous = c(TRUE, FALSE)), "TRUE, FALSE or the names")
  expect_error(mofia_model(parabelief, model = syn4, continuous = NA), "TRUE, FALSE or the names")
})

test_that("review cases: intercept or variance label, empty selector, term spelling, abbreviated arguments", {
  data(parabelief)
  # '.y' is the intercept's label and, in the Variances block, the residual variance's: ambiguous
  fc <- mofia(mofia_model(parabelief, model = syn4, moderators = "Male", continuous = TRUE))
  expect_error(mofia_wald(fc, ".Aliens"), "label of several parameters \\(nu0\\[Aliens\\], omega0\\[Aliens\\]\\)")
  expect_identical(mofia_wald(fc, "log var(.Aliens)")$parameters, "omega0[Aliens]")
  expect_identical(mofia_wald(fc, "nu0[Aliens]")$parameters, "nu0[Aliens]")
  # an empty selector selects nothing (not everything)
  d <- parabelief
  d$AgeGroup <- cut(d$Age, c(-Inf, -0.5, 0.5, Inf), labels = c("young", "middle", "old"))
  f <- mofia(mofia_model(d, model = syn4, moderators = ~ AgeGroup * Male,
                         threshold_moderation = list(Aliens = "AgeGroup")))
  expect_error(mofia_wald(f, moderators = character(0), type = "threshold"), "character vector")
  # terms in another spelling: spaces, the order of an interaction
  m <- mofia_model(d, model = syn4, moderators = ~ AgeGroup * Male,
                   threshold_moderation = list(Aliens = "Male:AgeGroup", DevilPossession = "Age Group"))
  expect_identical(colnames(m$threshold_mod)[m$threshold_mod["Aliens", ]], c("AgeGroupmiddle:Male", "AgeGroupold:Male"))
  expect_identical(colnames(m$threshold_mod)[m$threshold_mod["DevilPossession", ]], c("AgeGroupmiddle", "AgeGroupold"))
  # a column that is also another term's name is an error
  d$Group <- factor(rep(c("base", "A"), length.out = nrow(d)), levels = c("base", "A")); d$GroupA <- d$AgeGroup
  expect_error(mofia_model(d, model = syn4, moderators = ~ Group + GroupA, threshold_moderation = list(Aliens = "GroupA")),
               "'GroupA' is a moderator column and also the term 'GroupA'")
  # mofia_invariance() refuses abbreviations of the arguments it sets
  expect_error(mofia_invariance(parabelief, anchors = "Aliens", model = syn4, moderators = "Male",
                                loading_moder = "Sorcery"), "'loading_moder' is set by mofia_invariance")
})

test_that("a term given exactly is taken as is, and a loose spelling of several terms is an error", {
  data(parabelief)
  d <- parabelief; d$site <- rep(c("A B", "AB", "C"), length.out = nrow(d))
  m <- mofia_model(d, model = syn4, moderators = ~ I(site == "A B") + I(site == "AB"),
                   threshold_moderation = list(Aliens = 'I(site == "AB")'))
  expect_identical(colnames(m$threshold_mod)[m$threshold_mod["Aliens", ]], 'I(site == "AB")TRUE')
  expect_error(mofia_model(d, model = syn4, moderators = ~ I(site == "A B") + I(site == "AB"),
                           threshold_moderation = list(Aliens = 'I(site=="AB" )')), "could be the terms")
})
