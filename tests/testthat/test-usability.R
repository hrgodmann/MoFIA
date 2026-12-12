# Usability (Pfadt review, comment 5): mofia_invariance(), compute_se, the threads hint.

ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession", "Sorcery", "HauntedPlaces")

test_that("mofia_invariance() fits the same models as the manual sequence and compares them", {
  skip_on_cran()                                     # about 9 s
  inv <- mofia_invariance(parabelief, anchors = "SpiritsGhosts", items = ub, moderators = c("Age", "Male"))
  others <- setdiff(ub, "SpiritsGhosts")
  scalar <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male")))
  metric <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male"), threshold_moderation = others))
  configural <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male"), threshold_moderation = others,
                                  loading_moderation = others))
  expect_s3_class(inv, "mofia_invariance")
  expect_identical(coef(inv$scalar), coef(scalar))
  expect_identical(coef(inv$metric), coef(metric))
  expect_identical(coef(inv$configural), coef(configural))
  ref <- suppressWarnings(anova(scalar, metric, configural))
  expect_equal(as.data.frame(inv$anova), as.data.frame(ref))
  expect_identical(rownames(inv$anova), c("scalar", "metric", "configural"))
  expect_identical(inv$anchors, "SpiritsGhosts")
  expect_length(inv$errors, 0)
  out <- capture.output(print(inv))
  expect_true(any(grepl("anchor(s): SpiritsGhosts", out, fixed = TRUE)))
  expect_true(any(grepl("^  configural +54 parameters", out)))
})

test_that("mofia_invariance() uses anchors as markers and passes arguments to mofia()", {
  skip_on_cran()                                     # about 55 s
  L <- "UB =~ SpiritsGhosts + GnomesElves + Aliens\nEHB =~ DevilPossession + Sorcery + HauntedPlaces"
  inv <- mofia_invariance(parabelief, anchors = c("Aliens", "Sorcery"), loadings = L, moderators = ~ Male,
                          identification = "marker", fit_args = list(link = "probit"))
  for (k in c("scalar", "metric", "configural")) {
    expect_identical(unname(inv[[k]]$model$markers), c(3L, 5L))       # Aliens, Sorcery
    expect_identical(inv[[k]]$link, "probit")
  }
  expect_false(is.null(inv$anova))
  expect_error(mofia_invariance(parabelief, anchors = c("Aliens", "Sorcery"), loadings = L, moderators = ~ Male,
                                identification = "marker", markers = c(UB = "SpiritsGhosts", EHB = "Sorcery")),
               "markers must be anchors")
})

test_that("mofia_invariance() refuses unusable anchors and arguments", {
  L <- "UB =~ SpiritsGhosts + GnomesElves + Aliens\nEHB =~ DevilPossession + Sorcery + HauntedPlaces"
  expect_error(mofia_invariance(parabelief, anchors = "Aliens", loadings = L, moderators = ~ Male),
               "No anchor loads on factor\\(s\\) EHB")
  expect_error(mofia_invariance(parabelief, anchors = "Nope", items = ub, moderators = "Male"), "not among the items: Nope")
  expect_error(mofia_invariance(parabelief, anchors = ub, items = ub, moderators = "Male"), "All items are anchors")
  expect_error(mofia_invariance(parabelief, anchors = "Aliens", items = ub, moderators = "Male", threshold_moderation = "Sorcery"),
               "'threshold_moderation' is set by mofia_invariance")
  expect_error(mofia_invariance(parabelief, anchors = "Aliens", items = ub, moderators = "Male", fit_args = list(2)),
               "named list")
  expect_error(mofia_invariance(parabelief, anchors = 1, items = ub, moderators = "Male"), "character vector")
})

test_that("mofia_invariance() keeps going when a model fails or does not converge", {
  w <- character()
  inv <- withCallingHandlers(
    mofia_invariance(parabelief, anchors = "SpiritsGhosts", items = ub[1:4], moderators = "Male",
                     fit_args = list(link = "nope")),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_null(inv$scalar); expect_null(inv$configural); expect_null(inv$anova)
  expect_named(inv$errors, c("scalar", "metric", "configural"))
  expect_true(any(grepl("The metric model could not be built or fitted", w)))
  expect_true(any(grepl("No comparison", capture.output(print(inv)))))

  w <- character()
  inv <- withCallingHandlers(
    mofia_invariance(parabelief, anchors = "SpiritsGhosts", items = ub[1:4], moderators = "Male",
                     fit_args = list(control = list(iter.max = 0))),
    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_false(isTRUE(inv$configural$converged))
  expect_true(any(grepl("^configural model: ", w)))                 # warnings name their model
  expect_true(any(grepl("Not converged, left out of the comparison", w)))
})

test_that("compute_se replaces se in mofia(); se still works with a warning", {
  m <- mofia_model(parabelief, items = ub[1:4], moderators = "Male")
  f0 <- mofia(m, compute_se = FALSE)
  expect_null(f0$vcov)
  expect_warning(f1 <- mofia(m, se = FALSE), "'se' of mofia\\(\\) is deprecated; use 'compute_se'")
  expect_identical(coef(f1), coef(f0)); expect_null(f1$vcov)
  expect_error(mofia(m, se = "MLR"), "choose one \\(e.g. se = \"MLR\"\\) in summary")
  expect_error(mofia(m, compute_se = "yes"), "'compute_se' must be TRUE or FALSE")
  expect_error(vcov(f0), "compute_se = FALSE")
})

test_that("print() suggests more threads only for a slow serial fit on a build with OpenMP", {
  f <- mofia(mofia_model(parabelief, items = ub[1:4], moderators = "Male"), compute_se = FALSE)
  hint <- function(fit) any(grepl("on 1 thread; threads = ", capture.output(print(fit)), fixed = TRUE))
  f$time <- 95; f$threads <- c(requested = 1L, openmp = 8L, used = 1L)
  expect_true(hint(f))
  expect_true(any(grepl("Fitting took 95 s on 1 thread; threads = 8 in mofia()", capture.output(print(f)), fixed = TRUE)))
  f$threads <- c(requested = 1L, openmp = 0L, used = 1L); expect_false(hint(f))   # no OpenMP
  f$threads <- c(requested = 4L, openmp = 8L, used = 4L); expect_false(hint(f))   # already threaded
  f$threads <- c(requested = 1L, openmp = 8L, used = 1L); f$time <- 5; expect_false(hint(f))   # fast
  f$threads <- NULL; f$time <- 95; expect_false(hint(f))                         # older fit object
})
