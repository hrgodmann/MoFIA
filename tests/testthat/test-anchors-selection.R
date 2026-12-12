# The 'anchors' argument of mofia_model(), the selection of moderation effects in mofia_wald() by item, factor,
# moderator and type, and the labels of summary() in the Wald print and in tidy().

ub4 <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession")
syn4 <- "UB =~ SpiritsGhosts + GnomesElves + Aliens + DevilPossession"
free <- setdiff(ub4, "SpiritsGhosts")

test_that("anchors are taken out of TRUE and give the model with the other items listed", {
  data(parabelief)
  a <- mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"), threshold_mod = TRUE,
                   loading_mod = TRUE, anchors = "SpiritsGhosts")
  b <- mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"), threshold_mod = free, loading_mod = free)
  expect_identical(a$par, b$par)
  expect_identical(a$threshold_mod, b$threshold_mod); expect_identical(a$loading_mod, b$loading_mod)
  # only the TRUE specification is changed; the other one stays as given
  c1 <- mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"), threshold_mod = TRUE,
                    loading_mod = "Aliens", anchors = "SpiritsGhosts")
  expect_false(any(c1$threshold_mod["SpiritsGhosts", ]))
  expect_identical(rownames(c1$loading_mod)[apply(c1$loading_mod, 1, any)], "Aliens")
  # duplicated anchors and several anchors
  d <- mofia_model(parabelief, model = syn4, moderators = "Male", threshold_mod = TRUE,
                   anchors = c("SpiritsGhosts", "Aliens", "SpiritsGhosts"))
  expect_identical(rownames(d$threshold_mod)[d$threshold_mod[, 1]], c("GnomesElves", "DevilPossession"))
  # without moderators, anchors change nothing
  e <- mofia_model(parabelief, model = syn4, anchors = "SpiritsGhosts")
  expect_identical(e$par, mofia_model(parabelief, model = syn4)$par)
})

test_that("anchors are checked", {
  data(parabelief)
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_mod = TRUE, anchors = "Spirits"),
               "not among the items: Spirits")
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_mod = TRUE, anchors = 1),
               "character vector")
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_mod = TRUE,
                           anchors = character()), "character vector")
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_mod = c("Aliens", "SpiritsGhosts"),
                           anchors = "SpiritsGhosts"), "Anchor SpiritsGhosts is moderated in 'threshold_mod'")
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", loading_mod = list(SpiritsGhosts = "Male",
                           Aliens = "Male"), anchors = c("SpiritsGhosts", "Aliens")),
               "Anchors SpiritsGhosts, Aliens are moderated in 'loading_mod'")
  expect_error(mofia_model(parabelief, model = syn4, anchors = "Alienz", identification = "marker"),
               "not among the items: Alienz")                    # also without moderators
  # the identification error points to the argument
  expect_error(mofia_model(parabelief, model = syn4, moderators = "Male", threshold_mod = TRUE), "with 'anchors'")
})

test_that("with marker identification, the default marker is an anchor", {
  data(parabelief)
  m <- mofia_model(parabelief, model = syn4, moderators = "Age", threshold_mod = TRUE, loading_mod = TRUE,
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
  expect_error(suppressWarnings(mofia_model(parabelief, items = "Aliens", moderators = "Male", var_mod = FALSE,
                                            mean_mod = FALSE, loading_mod = lm, anchors = "Aliens")),
               "Anchor Aliens is moderated in 'loading_mod'")
})

test_that("mofia_wald() selects moderation effects by item, factor, moderator and type", {
  data(parabelief)
  fit <- mofia(mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"), threshold_mod = TRUE,
                           loading_mod = "Aliens", anchors = "SpiritsGhosts"))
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
  fit <- mofia(mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"), threshold_mod = "Aliens"))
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
  fit <- mofia(mofia_model(parabelief, model = syn4, moderators = c("Age", "Male"), threshold_mod = "Aliens",
                           loading_mod = "Aliens"))
  w <- mofia_wald(fit, items = "Aliens")
  out <- capture.output(print(w))
  expect_match(out[1], "^Wald test that these 4 parameters are 0:$")
  expect_true(any(grepl("UB =~ Aliens x Age, UB =~ Aliens x Male, Aliens ~ Age, Aliens ~ Male", out, fixed = TRUE)))
  expect_false(any(grepl("beta[", out, fixed = TRUE)))
  expect_true(any(grepl("Parameter names: as.data.frame(x).", out, fixed = TRUE)))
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
