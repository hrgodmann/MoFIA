# Complete categorical profiles make the support checks deterministic.
.spacing_profiles <- function() {
  d <- expand.grid(a = 1:4, b = 1:3, c = 0:1, g = 0:1, group = factor(c("A", "B", "C")))
  d$b <- ordered(d$b)
  d$z <- seq_len(nrow(d)) / 10
  d
}

test_that("a nonconstant spacing form follows threshold locations for eligible items by default", {
  d <- .spacing_profiles()
  make <- function(...) mofia_model(d, items = c("a", "b", "c", "z"), moderators = "g",
                                      continuous = "z", anchors = "b", threshold_moderation = TRUE,
                                      loading_moderation = TRUE, ...)
  old <- make()
  expect_identical(old$threshold_spacing, "constant")
  expect_false(any(old$spacing_mod))
  for (form in c("linear", "loglinear")) {
    m <- make(threshold_spacing = form)
    expect_identical(m$threshold_spacing, form)
    expect_identical(m$par[seq_len(nrow(old$par)), ], old$par)
    expect_identical(m$items[m$spacing_mod[, 1]], "a")
    expect_identical(tail(m$par$name, 2), c("gap[a,2,g]", "gap[a,3,g]"))
    expect_identical(tail(m$par$k, 2), 2:3)
    expect_identical(tail(m$par$mod, 2), c(1L, 1L))
    expect_output(print(m), paste("threshold spacing:", form))
    all <- make(threshold_spacing = form, spacing_moderation = TRUE)
    expect_identical(all$items[all$spacing_mod[, 1]], c("a", "b"))
    expect_identical(tail(all$par$name, 1), "gap[b,2,g]")
    expect_false(any(all$threshold_mod["b", ], all$loading_mod["b", , ]))
    expect_identical(make(threshold_spacing = form, spacing_moderation = FALSE)$par, old$par)
    expect_identical(mofia_drop(all, "gap[b,2,g]")$par, m$par)
    expect_identical(mofia_drop(m, tail(m$par$name, 2))$par, old$par)
  }
})

test_that("the spacing mask accepts terms, matrices and submodels independent of location", {
  d <- .spacing_profiles()
  make <- function(sp) mofia_model(d, items = c("a", "b", "c"), moderators = ~ group * g,
                                    threshold_moderation = list(b = "g"), threshold_spacing = "loglinear",
                                    spacing_moderation = sp)
  m <- make(list(a = "group", b = "g:group"))
  expect_identical(m$moderators[m$spacing_mod["a", ]], c("groupB", "groupC"))
  expect_identical(m$moderators[m$spacing_mod["b", ]], c("groupB:g", "groupC:g"))
  expect_identical(tail(m$par$name, 6), c("gap[a,2,groupB]", "gap[a,3,groupB]",
                                         "gap[a,2,groupC]", "gap[a,3,groupC]",
                                         "gap[b,2,groupB:g]", "gap[b,2,groupC:g]"))
  expect_identical(make(m$spacing_mod[3:1, 5:1])$par, m$par)
  expect_identical(mofia_drop(m, "beta[b,g]")$spacing_mod, m$spacing_mod)
  expect_identical(mofia_drop(m, c("log(a|t2-t1) ~ groupC", "gap[a,3,groupC]"))$par,
                   make(list(a = "groupB", b = "group:g"))$par)
  expect_error(mofia_drop(m, "gap[a,2,groupC]"), "all gap slopes")
  expect_error(make(list(a = "unknown")), "Unknown moderator")
  expect_error(make(list(a = "g", a = "group")), "only once")
  expect_error(make(NA), "missing")
})

test_that("spacing slopes do not provide an anchor for an otherwise unidentified location", {
  d <- .spacing_profiles()
  expect_error(mofia_model(d, items = c("a", "b", "c"), moderators = "g", threshold_spacing = "linear",
                           threshold_moderation = TRUE, spacing_moderation = TRUE),
               class = "mofia_identification_error")
  m <- mofia_model(d, items = c("a", "b", "c"), moderators = "g", threshold_spacing = "linear",
                   threshold_moderation = TRUE, spacing_moderation = TRUE, anchors = "a", identification = "marker")
  expect_identical(m$items[m$markers], "a")
  expect_true(m$spacing_mod["a", "g"])
  expect_false(m$threshold_mod["a", "g"])
  expect_identical(.rebuild(m)$par, m$par)
})

test_that("explicit gap effects need eligible items, moderators and a nonconstant form", {
  d <- .spacing_profiles()
  make <- function(sp, form = "linear") mofia_model(d, items = c("a", "b", "c", "z"), continuous = "z",
                                                     moderators = "g", threshold_spacing = form, spacing_moderation = sp)
  expect_error(make(TRUE, "constant"), "threshold_spacing")
  expect_error(make("a", "constant"), "threshold_spacing")
  expect_error(make("c"), "three observed categories")
  expect_error(make(list(z = "g")), "three observed categories")
  expect_error(make(matrix(c(1, 0, 0, 1), 4, 1)), "three observed categories")
  expect_error(make(matrix(TRUE, 1, 1)), "dimensions")
  expect_error(make("absent"), "Unknown item")
  expect_error(mofia_model(d, items = c("a", "b", "c"), threshold_spacing = "linear",
                           spacing_moderation = "a"), "at least one moderator")
  expect_identical(make(FALSE, "constant")$par, make(NULL, "constant")$par)
  expect_false(any(make(NULL)$spacing_mod))
})

test_that("older models and models with a residual pair retain their structure on rebuild", {
  d <- .spacing_profiles()
  d$v <- (d$a + d$c) %% 3
  m <- mofia_model(d, items = c("a", "b", "c", "v"), moderators = "g",
                   threshold_moderation = "a", rescor = list(items = c("a", "b"), sign = -1))
  old <- m
  old$spacing_mod <- old$threshold_spacing <- old$spacing_issues <- NULL
  expect_identical(mofia_drop(old, "beta[a,g]")$par, mofia_drop(m, "beta[a,g]")$par)
  ext <- .rebuild(m, threshold_spacing = "linear", spacing_mod = m$threshold_mod)
  expect_identical(mofia_drop(ext, c("gap[a,2,g]", "gap[a,3,g]"))$par, m$par)
  expect_identical(ext$rescor, m$rescor)
  expect_identical(ext$factors, m$factors)
})

test_that("rank of the gap design is checked among the item respondents", {
  d <- .spacing_profiles()
  d$a[d$g == 1] <- NA
  e <- tryCatch(mofia_model(d, items = c("a", "b", "c"), moderators = "g", threshold_spacing = "linear",
                            spacing_moderation = "a"), mofia_spacing_error = identity)
  expect_s3_class(e, "mofia_spacing_error")
  expect_identical(e$issues$reason, "rank")
  expect_match(e$message, "rank-deficient")
  d <- .spacing_profiles()
  d$x <- d$g + as.numeric(d$group == "B")
  d$a[d$group == "B"] <- NA
  expect_error(mofia_model(d, items = c("a", "b", "c"), moderators = c("x", "g"),
                           threshold_spacing = "loglinear", spacing_moderation = "a"),
               "rank-deficient")
})

test_that("empty categories are diagnosed by spacing group and freedom of location", {
  make <- function(empty, shift = FALSE, form = "linear", mods = "g") {
    d <- .spacing_profiles()
    d$a[d$g == 1 & d$a %in% empty] <- NA
    mofia_model(d, items = c("a", "b", "c"), moderators = mods, threshold_spacing = form,
                spacing_moderation = "a", threshold_moderation = if (shift) "a" else FALSE, sparse = 0)
  }
  for (f in c("linear", "loglinear")) {
    expect_error(make(2, FALSE, f), "empty category position.*2.*g = 1")
    expect_error(make(c(1, 4), FALSE, f), "unique interior maximum")
    expect_error(make(1, TRUE, f), "unique interior maximum")
    expect_error(make(4, TRUE, f), "unique interior maximum")
    expect_warning(m <- make(1, FALSE, f), class = "mofia_spacing_warning")
    expect_identical(m$spacing_issues$reason, "empty")
    expect_identical(m$spacing_issues$severity, "warning")
    # with a second, continuous spacing moderator the gap slopes of g still close the category in group 1 alone
    # (log-linear gaps in the limit, where a fit would report the collapsed gap as a regular estimate)
    expect_error(make(2, FALSE, f, c("g", "z")), "no unique interior maximum")
  }
  d <- .spacing_profiles()
  same <- which(d$g == 0 & d$a == 2)
  d$a[same[-1]] <- NA
  expect_warning(m <- mofia_model(d, items = c("a", "b", "c"), moderators = "g",
                                  threshold_spacing = "linear", spacing_moderation = "a"),
                 "fewer than 5 responses at g = 0")
  expect_identical(m$spacing_issues$reason, "sparse")
})

test_that("linear spacing warns when 0 lies clearly outside the data of a spacing moderator", {
  d <- .spacing_profiles()
  d$z <- d$z + 5                                       # z from 5.1 to 19.4: 0 lies outside by a third of the range
  d$z2 <- (d$z - mean(d$z))^2                          # a squared centred moderator: minimum just above 0, no warning
  make <- function(form, mods = "z", ...) mofia_model(d, items = c("a", "b", "c"), moderators = mods,
                                                      threshold_moderation = "a", threshold_spacing = form, sparse = 0, ...)
  warned <- function(expr) {
    w <- character()
    withCallingHandlers(expr, warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
    any(grepl("ordered at moderator value 0", w))
  }
  expect_true(warned(make("linear")))
  expect_false(warned(make("loglinear")))
  expect_false(warned(make("linear", standardize = TRUE)))
  expect_false(warned(make("linear", mods = "z2")))
})
