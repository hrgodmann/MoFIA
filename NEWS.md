# MoFIA (development version)

## New features

* Clustered data: `mofia_model(cluster = )` takes a column (or a vector) that
  identifies clusters, e.g. students in schools. On the same fitted cases the
  estimates do not change (cases with a missing cluster value are removed).
  The robust (MLR) standard errors, the Satorra-Bentler tests of `mofia_lrt()`
  (2001 and 2010) and the MLR versions of `mofia_wald()` and
  `mofia_score_test()` then use as the meat of the sandwich the cross-product
  of the cluster sums of the per-person scores, centered at their mean, times
  G/(G - 1), as Mplus does with `TYPE = COMPLEX` (Muthén & Satorra, 1995). A
  joint cluster-robust Wald or score test of q parameters needs more than q
  clusters and is otherwise not computed; a fit with no more
  clusters than free parameters warns. MLF standard errors are not available,
  and ML-based tests and the unscaled likelihood ratio test (also in `anova()`
  and `mofia_invariance()`) warn that they assume independent cases. Both
  models of a likelihood ratio test need the same clustering. AIC and BIC are
  not adjusted (they treat the cases as independent, and BIC uses the number
  of cases as its sample size); `print()` and `anova()` note this.

# MoFIA 0.2.0

## Statistical audit fixes (pre-CRAN)

* `mofia_lrt()` and `anova()`: when the residual correlation is at its bound
  (0) in exactly one of the two models, the Satorra-Bentler (2001) correction
  is not valid (its two traces cover different free parameters, and its
  scaling can approach 0: an audit example turned LR = 2.68 into p = 4.8e-7).
  The Satorra-Bentler (2010) test is then reported instead, also with
  `sb2010 = FALSE`, with a note in the printed output (attribute `note`; in
  `anova()` the heading). With `sb2010 = TRUE` the 2001 row stays, without a
  p-value (`reason` `"rescor_bound_one"`). If the 2010 test is not available,
  there is no p-value (`reason` `"sb2010_unavailable"`). The unscaled test is
  unchanged.
* `mofia_lrt()` and `anova()` check nesting beyond parameter names: items and
  factors are aligned by name, and both models need the same identification
  and markers, with every loading of the smaller model also in the larger
  one. A change of marker or of a cross-loading's place passed the name check
  before (an audit example gave p = 9e-24 for a non-nested pair); it is now
  refused (or, with `check_nested = FALSE`, compared with a warning and
  without the Satorra-Bentler (2010) test, which needs this mapping).
* `nq` in `mofia()` and `mofia_loglik()` must be a whole number of at least
  3. With `nq = 1` the quadrature check compared the rule with itself and
  passed (an audit fit was 5,300 log-likelihood units off); with `nq = 2` a
  continuous model's robust standard error was 53% too small. The check rule
  is now always finer than the fitted one.
* The adaptive quadrature no longer reports convergence when its iterations
  run out: the last measured change is compared (before, the value with
  itself), and a non-finite evaluation is told apart. `mofia_loglik()` then
  warns with that change (an audit example was 0.14 off without a warning),
  and a fit whose adaptation at the estimates does not settle is not
  converged (`$adapt_unsettled`).
* Separation: `vcov()` (ML, MLR, MLF) gives `NA` rows and columns for the
  parameters with separation, as `summary()` and `confint()` do (before, a
  diverging threshold shift had a finite variance); `glance()` has a column
  `separation`; the fit's warning says that Wald tests including those
  parameters are refused (tests of other parameters are not).
* `tidy()` of a fit that is not a verified maximum (e.g. a quadrature check
  that failed at its limit) gives `NA` for `statistic` and `p.value`, with a
  warning, as `mofia_wald()` refuses such a fit.
* Documentation (`?predict.mofia`, `?mofia_simulate`, `?mofia_model`):
  data-dependent expressions inside `I()` in the moderator formula, e.g.
  `I(x - mean(x))`, are evaluated on `newdata`, as in base R, so a case's
  prediction depends on the other rows given with it; compute such columns
  with the training constants.

## Ordinal threshold spacing

* The new `threshold_spacing` argument of `mofia_model()` and
  `mofia_invariance()` lets ordinal thresholds change their spacing linearly
  or log-linearly. The default `"constant"` keeps the common shift.
  `spacing_moderation` selects item and moderator pairs. A selected item with
  K categories has K - 2 additional slopes for each selected moderator.
* The likelihood, reduced information, simulation, predictions, factor
  scores and plots use the profile-specific cutpoints. Rank and empty-cell
  checks catch some designs without an interior maximum. Fitted ranges
  appear in `$spacing_range`.
* A model is refused before fitting when an internal category is empty in
  one level of a two-valued spacing moderator: there is no interior maximum.
  With linear spacing, `mofia_model()` warns when 0 lies clearly outside the
  data of a spacing moderator (the thresholds must also be ordered there); center it or
  use `standardize = TRUE`.
* `mofia_wald(type = "spacing")` tests the gap effects. Use
  `mofia_score_test(include_spacing = TRUE)` to add gap effects to the
  automatic screen. The default set of candidates is unchanged.
* In `mofia_invariance()` with nonconstant spacing, an anchor keeps its
  loading and average threshold invariant while its gaps may vary. With a 0/1
  group moderator and one anchor per factor this reproduces the multigroup
  ordinal metric and configural models of Mplus (log-likelihoods within 0.001
  in the comparison); each further anchor adds a restriction. With
  constant spacing the sequence tests the common-shift restriction, which
  Mplus and lavaan do not impose; the documentation now says so.

## Quadrature check

* The quadrature check could accept a fit that was not at the maximum. With
  very discriminating items (loadings of 6 to 9 logits), a fit could end at a
  point that is stable only for a coarse rule. Its total log-likelihood changed
  by less than `accuracy` with the finer rule only because the changes of
  different cases cancelled. On the data of two independent reviews (12 Dec
  2026), default fits were off by about 0.15 in the log-likelihood without a
  warning, with and without a residual correlation. The check now passes only
  when the cases' log-likelihoods change by at most `accuracy` summed in
  absolute value, and when a rule halfway between the two rules agrees as well.
* The rules now use the full budget of each number of dimensions: with two
  dimensions (one factor and a residual factor, or two factors) 15, 23, 35, 53
  and 91 nodes, with the cap raised from 61 to 91 and checked against 137;
  three and four dimensions now also fit their caps (25 and 13 nodes). There is
  no fixed limit on the number of refits; the schedule ends at the cap.
* A fit whose check fails on the cap is now reported as not converged, with
  `$quadrature_failed = TRUE` and a warning that gives the changes and the
  remedies (a larger `nq` or `accuracy`). Tests that need a verified maximum
  refuse it (`mofia_lrt()`), and a residual correlation at 0 is
  "boundary_unverified". Before, such a fit was converged, with a warning. A
  fit started with `nq` at or above the cap is now checked too; before, it was
  not checked at all.
* `$quadrature_checks` records every check: the rules, the change in total, the
  sum of the absolute per-case changes, the halfway rule and its change, and
  whether the check passed.
* On ordinary data nothing changes: in the reviews' fits of data like E7b's (N
  up to 20,000) the checks decided as before, with the same rules and
  log-likelihoods. Fits with very discriminating items take longer when they
  need finer rules.

## Residual variances at zero (Heywood cases)

* For models with only continuous items and no residual correlation, in which
  an item's residual variance is unmoderated or moderated by one two-valued
  moderator column, a residual variance at 0 is now decided by the likelihood
  at 0: an interior refit first, then a fit with the variance (of the group) at
  exactly 0 over the other parameters, verified when the likelihood has no
  ascent into the interior. Before, the optimizer only approached 0 on the log
  scale, and whether the fit got standard errors, converged or was
  "singular" depended on rounding, on the order of the rows and on which group
  was coded 0 (audit S5, S11, S12). Interior maxima that the first fit missed
  are now found (the four samples of the audit reach the exact maximum under
  both codings); a fit that ends not converged or not "ok" with a residual
  variance below 1e-2 of the item's is checked in the same way. A fit at a
  boundary takes longer than other fits, since its information comes from
  finite differences of the closed-form likelihood (about 25 s instead of 4 s
  for 48 parameters and 600 cases).
* A verified boundary is reported as a converged fit (`status = "ok"`) with
  `$heywood_parameters` (now a data frame: `parameter`, `item`, `moderator`,
  `value`, `verified`). The parameters at the boundary have no standard error,
  test or interval: `vcov()` gives `NA` rows and columns for them,
  `mofia_wald()` refuses them, and `summary()` shows their limits on the log
  scale (`-Inf`/`Inf`; the variance is 0). When the other group is not coded 0,
  `summary()` and `tidy()` add its residual variance as a row
  (`lv[item|moderator=value]`, type `"lv_group"`). `coef()` holds a
  computational convention for them (log of 1e-10 of the item's variance), so
  that predictions, scores and simulation stay finite. The other standard
  errors come from the boundary fit and do not depend on the order of the rows.
* `mofia_lrt()` and `anova()`: with the same residual variances at 0 in both
  models the test is as usual; when they differ, the statistic is shown with
  `p_value = NA` and `reason = "boundary_differs"` (its reference distribution
  is not established), and likewise (`"boundary_tested"`) when the tested
  parameters include parameters at the boundary. The Satorra-Bentler (2010) test and score tests are not
  available for a fit at a verified boundary.
* Elsewhere a residual variance practically 0 is a note (`verified = FALSE`,
  "possibly at the boundary, not verified") and inference is left alone,
  unless the information in that direction is numerically unstable: then those
  parameters have no standard error, and the others are computed with them
  held at their values (`$se_conditional`). The singularity check uses the two
  groups' log variances for an item moderated by one two-valued column, so it
  no longer depends on the coding of the groups.
* A fit whose optimizer stopped short of an interior maximum (positive
  definite information, Newton decrement between 1e-6 and 1e-2) now takes up
  to five Newton steps before it is reported as not converged (audit C10); the
  warning names `starts` and `control`.
* In a fit that is not converged or not `"ok"`, a group's factor variance below
  1e-2 of the other group's is named in `$extreme_estimates` (kind
  `"zero_factor_variance"`; audit S17). Such a boundary is not decided for
  factor variances.

## Separation, extreme estimates and the tests of such fits

* `$separation` (of the model and the fit) now lists every parameter that
  separation leaves without an estimate, one row per parameter, with a new
  column `role`: `"diverges"` for the threshold moderation effect and, when
  the other group is not coded 0 (e.g. the separated group is the reference
  level of a factor, or the moderator is coded 1/2), the item's thresholds;
  `"not_informed"` for loading coefficients that only the separated group
  informed, e.g. the item's loading moderation by that moderator (before, only
  the threshold moderation effect was named, and the loading effect got a
  standard error and a p-value from the robust sandwich although the data do
  not determine it). Which coefficients are flagged follows from the item's
  design on the cases outside the separated group, so interactions with the
  separating moderator and fixed marker loadings are handled.
* Separated groups are found among the distinct values of every subset of an
  item's two-valued threshold moderators, and count when the item's threshold
  design can move that group alone. So a level of a factor with three or more
  levels is recognized, the reference level included (before, only a group of a
  single two-valued column was examined, and separation in the reference level
  of a factor ended as "singular" with a note about a large threshold shift).
  This is a sufficient condition: a direction that moves several groups
  together (e.g. one cell of two moderators to its highest category and
  another to its lowest) is not detected.
* Separation along a moderator with more than two values is found when it is
  the only moderator of the item's thresholds: the item's categories in order
  along it without overlap (values where adjacent categories meet count). The
  thresholds and the effect are flagged as diverging, and the item's loadings
  are judged on the cases at the meeting values (all of them not informed when
  there are none). Before, such an item got only the note on a large threshold
  shift, and whether the fit had standard errors, and p-values of the order of
  1e-140 for the diverging estimates, depended on the moderator's units and
  origin. With further moderators of the item's thresholds this is not
  detected (the note on a large threshold shift remains).
* Known limitation until the fit of the limiting model is added: when the
  separated group is the reference group, or a two-group moderator is not coded
  0 and 1, the item's thresholds diverge as well, the information matrix is
  singular and the fit has no standard errors at all. The message says so; a
  coding with the separated group as 1 and the other as 0 (another reference
  level for a factor) gives standard errors for the other parameters.
* No standard error, test or interval is reported for flagged parameters;
  `mofia_wald()` refuses a test that includes one. Likelihood-ratio tests
  (`mofia_lrt()`, `anova()`) and score tests of a fit with separation are not
  available: the likelihood has no finite maximum, and that the fit reached its
  supremum is not verified. `mofia_lrt()` signals comparisons that are not
  available with an error of class `"mofia_lrt_unavailable"` and a field
  `reason`.
* A fit whose information matrix is singular because of separation says so (and
  that coding the separated group as 1 and the other as 0 gives an equivalent
  model with standard errors for the other parameters), instead of "not
  identified".
* Score tests judge each candidate in the model with the candidate added: a
  candidate that would diverge or not be informed, or would leave a fitted
  parameter without an estimate, keeps its row with `df` 0 and the reason in a
  new column `reason`.
* `mofia_model()` warns about an item that a group of a binary moderator
  answers in one category only when that moderator moderates the item's loading
  but not its thresholds (the likelihood may then have no finite maximum), and
  about groups of a binary moderator with fewer than 5 cases.
* New `$extreme_estimates` with a warning: estimates that may be diverging (an
  item that is practically a step function of a factor, a factor or residual
  variance that varies by more than a factor of e^10, a factor correlation above
  0.999). Inference is kept, with a note, and a saddle point with such estimates
  no longer advises other starting values.

## Audit of 11 December 2026: fixes

* Standard errors of the intercepts of continuous items whose mean is far from
  0 relative to their standard deviation were too small (at 10^6 SDs, about
  half the correct value, in a fit reported as converged): the
  finite-difference step of an intercept was relative to its value. It is now
  relative to the item's standard deviation; other standard errors do not
  change.
* Continuous items are optimized in standardized units, and the solution is
  mapped back to their own units (an exact change of parameters; under marker
  identification with a continuous marker, its factor is rescaled with it).
  Items in large or small units, such as reaction times in milliseconds or
  income, no longer stop short of the maximum and get reported as not
  converged; estimates, standard errors and the log-likelihood (up to the
  constant of the units) no longer depend on the units. With
  `compute_se = FALSE` the gradient check uses the standardized units.
* Start thresholds use cumulative proportions with a continuity correction,
  (count + 0.5) / (n + 1), instead of clamping them at 0.001 and 0.999, so two
  rare outermost categories no longer get equal start values (which ended in
  "Estimation failed" for large samples). The default start values are
  checked like user-supplied ones.
* `mofia_model()`: infinite item values are an error naming the items (before,
  an infinite value of a categorical item became a category of its own, and
  one of a continuous item ended in "Estimation failed"); a continuous item
  needs at least two distinct observed values. Ordered factors are accepted as
  categorical items, by the order of their levels; other non-numeric item
  columns are named in the error.
* `summary()`, `tidy()` and `confint()` give no standard error, z, p or
  interval for parameters with separation (`$separation`): they have no finite
  estimate, and their robust standard errors can be small.
* `anova()` and `print()` of `mofia_lrt()` add the unscaled likelihood-ratio
  test when the scaling `cd` of the scaled difference test is not positive or
  below half of the smaller of the two models' scaling factors (a heuristic):
  far from the null hypothesis, the scaled statistic is then inflated or has
  no p-value. The help no longer attributes a negative `cd` to small samples.
* `?summary.mofia`, `?mofia_wald` and `?mofia_model` say that Wald tests of
  loading and factor-variance moderation by a continuous moderator can reject
  a true null hypothesis too often in samples of a few hundred (far too often
  without an anchor item), and recommend likelihood-ratio tests for these
  effects; the vignette reports the simulation, with its design.
* `mofia()` warns before fitting when a model has more parameters than cases.
  The warning for a singular information matrix mentions moderators far from
  0 only when there are such moderators, and names them.
* `predict()` with `newdata` of zero rows returns results without rows (before:
  an error). `plot(at = )` with an unknown moderator name is an error (before:
  ignored). `mofia_lrt(check_nested = FALSE)` warns for models that are not
  nested by parameter names, as `anova()` does. `mofia_simulate(seed = )`
  restores the previous state of the random-number generator, as
  `stats::simulate()` does.

## Usability

* The moderation arguments of `mofia_model()` are renamed after what they
  specify: `threshold_moderation`, `loading_moderation`, `resvar_moderation`,
  `mean_moderation`, `var_moderation` and `cor_moderation` (before:
  `threshold_mod` etc.; still accepted with a deprecation warning). The
  components of the model object keep their names (`$threshold_mod` etc.).
* `mofia_model(continuous = TRUE)` treats all items as continuous. The README
  now says plainly that items are categorical unless declared continuous, the
  reverse of lavaan's `ordered` and Mplus's `CATEGORICAL`.
* With a moderator formula, a term stands for its columns wherever moderators
  are named: `threshold_moderation = list(Aliens = "AgeGroup")` moderates by all
  dummies of the factor `AgeGroup`, in the moderation arguments and in
  `mofia_wald(moderators = )`. Column names (`"AgeGroupold"`) still work.
* `mofia_drop()` and `mofia_wald()` accept the labels of `summary()` as well as
  the names of `coef()`: `mofia_drop(fit, "DevilPossession ~ Age")`,
  `mofia_wald(fit, c("UB =~ Aliens x Age", "Aliens ~ Male"))`. A label of
  several parameters is an error that lists their names.
* `mofia_model()` gains `anchors`: with `threshold_moderation = TRUE` or
  `loading_moderation = TRUE`, all items except the anchors are moderated
  (`threshold_moderation = TRUE, anchors = "SpiritsGhosts"`), so the moderated
  items need not be listed. An anchor named explicitly as moderated is an error, and
  with marker identification each factor's default marker is its first anchor.
  `mofia_invariance()` builds its models with it.
* `mofia_wald()` selects moderation effects by `items`, `factors`,
  `moderators` and `type` (`"threshold"`, `"loading"`, `"resvar"`, `"mean"`,
  `"var"`, `"cor"`), e.g. `mofia_wald(fit, moderators = "Age", type =
  "threshold")`, as an alternative to names and regular expressions. Its print
  shows the tested parameters with the labels of `summary()`
  (`DevilPossession ~ Age`); the names stay in the `parameters` column.
* `tidy()` has a `label` column with the labels of `summary()`, next to the
  parameter names in `term`.
* `mofia(se = )` is renamed `compute_se` (whether to compute the information
  matrix), so that `se` always means the type of standard error (`"MLR"`,
  `"ML"`, `"MLF"`), as in `summary()`, `vcov()`, `confint()` and the tests.
  `se = TRUE/FALSE` still works with a deprecation warning; `se = "MLR"` in
  `mofia()` is an error that says where to choose the type.
* New `mofia_invariance()`: fits the scalar, metric and configural models with
  the same anchor items and compares them with `anova()` in one call. A model
  that cannot be built or fitted is reported in `$errors`, and the others are
  kept.
* `?mofia` is about decisions: what to check after fitting (a table from
  `status` and the warnings to what to do), and when to change each argument.
  The estimation internals (quadrature, convergence and status, the residual
  correlation at its bound, `$optimizer`) moved to the new `?mofia_details`.
* `print()` of a fit that took more than 30 seconds on one thread suggests
  `threads` when the build has OpenMP.
* New argument `model` in `mofia_model()` for the factors in lavaan-style
  measurement syntax (`model = "UB =~ y1 + y2 + y3"`), as in lavaan.
  `loadings` keeps the list and matrix forms and still takes the string.
  The abbreviation `mod =` for `moderators` no longer works, as it also
  matches `model`.
* `summary()` prints its tables as lavaan does: `Aliens|t1` for thresholds,
  loadings under `UB =~`, threshold/intercept moderation under `Aliens ~`,
  factor-mean and variance moderation under `UB ~`, a dot for residuals of
  continuous items (`.y1`) and `A ~~ B` for factor correlations, with the
  columns of all blocks aligned. Baseline variances are shown on the variance
  scale (exp of `omega0`, `delta0`, delta-method standard errors) in a block
  "Variances (baseline)"; the moderation of variances stays on the log scale,
  now named in its heading. The returned table is unchanged.
* `mofia_score_test()`, `mofia_wald()` and `mofia_lrt()` return data frames
  with classes `mofia_score_test`, `mofia_wald` and `mofia_lrt` and print
  them readably: a header with the statistic and the adjustment, fixed
  decimals instead of scientific notation, and for the score tests one
  lavaan-style label per row (`Aliens ~ Male`, `UB =~ Aliens x Age`) and the
  first `n = 20` rows. Columns and values are unchanged; subsets of score
  tests keep their class while they keep the columns `print()` needs, and
  `rbind()` of score tests gives a plain data frame (results of different
  calls are not one family of tests).

## What fits, tests and predictions report

* Models that are not identified are refused in more cases
  (`"mofia_identification_error"`). The variance-vs-loadings check now covers
  every design in which the moderation of one factor's loadings, mean and (with
  `cov_param = "linear"`) covariances absorbs a rescaling of that factor, e.g. a
  saturated design of binary moderators and their interactions (`~ g * z`), or
  linear moderated covariances, also for moderators in large units (e.g.
  calendar years); before, only a single binary moderator with nothing else
  moderated was refused. Factor means are also checked jointly, which refuses
  e.g. an only anchor item that loads on two factors whose means are moderated.
  A joint rescaling of two factors at once (with a constant linear covariance)
  is not checked before fitting; the status after fitting reports such a model
  as `"singular"`. A single factor with fewer than three indicators, all
  continuous, is refused unless its mean, variance or loadings, or its items'
  residual variances, are moderated (then a warning says that its loadings are
  identified only through the moderation). With a categorical item, a warning
  says that only the logistic link's shape can identify the loadings; the
  status after fitting decides.
* The status of a fit separates "singular" from "saddle" more reliably: relative
  eigenvalues of the scaled information matrix within `1e-5` of zero count as
  zero (finite-difference noise had made unidentified models "saddle" points,
  or even "ok"). A clearly negative eigenvalue is a saddle only if the
  log-likelihood rises along it; with only continuous items (exact quadrature)
  very shallow saddles are found as well. A singular fit's message says that
  more starting values usually cannot help and gives the remedy for a
  moderator far from 0, which can make an identified model look singular:
  `mofia_model()` now warns about such moderators (e.g. calendar years or
  dates) and suggests centering them, which gives an equivalent model only if
  the parameters whose baselines move with the origin are free. A continuous
  item whose residual variance is practically 0 relative to its conditional
  variance, for all cases or in one group of a binary moderator of that
  variance (a Heywood case, a maximum at the boundary), is named with a warning
  and in `$heywood` at any status, instead of being called a saddle point or
  passing silently.
* Everything that reports tests or intervals of single parameters
  (`summary()`, `tidy()`, `confint()`, `mofia_wald()`, score and
  likelihood-ratio tests) says when separation, a large threshold shift or a
  Heywood case affects them.
* Separation is reported: a categorical item with all its observed responses
  in its lowest or highest category within a group of a binary moderator that
  moderates its thresholds gets a warning and an entry in `$separation` of the
  model and the fit (one row per parameter), a note in `print()`, and warnings
  in Wald, likelihood-ratio and score tests that involve it (once per model in
  `anova()`). A fitted threshold shift spanning more than 15 logit (9 probit)
  units over the cases that answered the item, which can be separation along a
  continuous moderator or a large finite effect, gets a note (`$large_shift`),
  a warning, and notes in the tests that involve it. Before, such fits were
  reported as converged without a warning.
* `anova()` stops for models not nested by parameter names, as `mofia_lrt()`
  does; `check_nested = FALSE` gives the previous behaviour (a warning).
* `mofia_lrt(sb2010 = TRUE)` warns when the scaling factor at the restricted
  estimates differs from the 2001 one by more than a factor of 1.5 (the 2010
  statistic is then unreliable, typically very conservative) or cannot be
  computed; the help says when to use it.
* `predict()` and `plot()`: a moderator formula with `scale()` or
  `base::scale()` (base R's, not a function of that name defined where the
  formula was written), also with explicit or positional `center`/`scale` arguments,
  keeps the training values of the parts applied (R's `makepredictcall()`
  recognises only an unqualified `scale()` and appends to positional arguments;
  models created before need to be rebuilt); a logical moderator and its 0/1
  coding give the same predictions either way; a moderator of a different kind
  in `newdata` than in the fitted data (e.g. numbers as text), non-finite
  moderator values, and terms that are not finite after a transformation (e.g.
  `1/x` at 0) are errors.
* Likelihood-ratio tests and `anova()` compare the moderator values of the two
  models column by column, so that a moderator in large units cannot hide
  changed values of another.

## Input checks and smaller fixes

* Factor moderators: levels without cases are dropped (before: an error about a
  constant moderator), and every factor, ordered ones too, is dummy-coded
  against its first level whatever `options("contrasts")` says (before:
  `contr.sum` or ordered factors changed the coding).
* `markers` named by factor are matched by name (before: by position).
* `cor_mod` with one factor is an error for any requested moderation (before:
  `TRUE` was ignored silently).
* An item used in a moderator term (e.g. `~ I(y1^2)` with item `y1`) is an
  error (before: accepted, and `mofia_simulate()` returned two `y1` columns).
* Items with non-consecutive codes (e.g. 0/10) get a warning that shows the
  recoding instead of listing codes "not observed".
* Start values are checked (finite, increasing thresholds, a valid factor
  covariance structure, a finite log-likelihood), with an error naming the
  problem; random starts that fail are listed in `$starts$dropped` (with an
  `NA` log-likelihood) and a message, instead of being dropped silently.
* If the first outer iteration is undone, `$optimizer` no longer reports the
  discarded run's convergence code, message and iterations.
* `mofia_score_test()`: whether a candidate can be tested is decided from the
  per-person scores (an aliased candidate, or one without information, has an
  efficient score of 0 for every person), not from the observed curvature, which
  can be indefinite when the fitted model is far from an effect. The robust
  statistic is then reported, the model-based statistic and the EPC are `NA`,
  and a warning suggests a likelihood-ratio test. With `by = "item"`, the
  parameters of an item that cannot be tested on their own are left out and the
  others tested (`not_tested`, `df` counting the tested ones, 0 if none);
  before, the whole item was `NA`. The decision does not depend on the units or
  the origin of the moderator (for item effects, and for factor-variance and
  correlation moderation whose baselines are free), and a candidate explained
  exactly by its baseline, e.g. for an item answered by one group only, is not
  tested. Candidates are found in the parameter table, so
  formula terms such as `I(x/x[1])` work; `mofia_model()` refuses item and
  moderator names whose commas would make two parameter names the same.
* `mofia_wald()` refuses duplicated names; `confint()` refuses unknown names or
  positions (before: an `NA` row).
* Likelihood-ratio tests and `anova()` refuse fits with `compute_se = FALSE` also
  unscaled: their maximum is not verified.
* `mofia_drop()` finds parameters in the parameter table (before: names with
  commas or brackets, e.g. an item `yes,no` or a term `I(x/x[1])`, failed).
* `plot(type = "items")` shows an item that loads on several factors in one
  panel per factor (the others held at 0), or the factor given by the new
  argument `factor` (by default for the moderated items that load on it);
  before, only the first factor was varied.

## Summaries, score tests and documentation

* `summary()` and `tidy()` no longer give z statistics and p-values for the
  baseline log variances (`omega0`, `delta0`); they tested a variance of 1,
  which depends on the scale. Their standard errors stay.
* `?mofia_score_test` describes what a screen can and cannot show (tests are
  relative to the other items, dependent and not purified; choosing anchors
  from them is post-selection inference), the multiple-testing family (set by
  `candidates` and `by`; Holm vs `"BH"`/`"BY"`), and the robust vs model-based
  statistic, with a simulation of their error rates without DIF (code and
  results in `inst/examples/score_test_calibration`). A second simulation
  adds a residual correlation between two ordinal items, interior or at its
  bound (`score_test_pair.R`, `results_pair.txt`).
* The comparison with Mplus now ships its results with provenance
  (`inst/examples/comparisons/comparison_results.txt`), and the README quotes
  them. A new README section describes related software (Mplus, OpenMx, mnlfa,
  regDIF, aMNLFA).

## Factor scores

* `mofia_scores()` and `predict(type = "scores")` gain `method = c("EAP", "WLE")`.
  `"WLE"` gives Warm's weighted likelihood estimates, which use no prior: the
  moderators enter only through the person's (DIF-corrected) item parameters,
  and the scores stay finite when every categorical item is answered in its
  lowest or highest category. With only continuous items they are Bartlett
  scores (closed form). Standard errors are 1/sqrt(test information). The
  roots are searched on a grid scaled by the items, so the scores do not depend
  on the units of the factor; with several maxima, the one with the largest
  weighted likelihood is returned (log L + log(I)/2 for logit; for probit the
  integral of Warm's adjusted score). WLE scores need each item to load on one factor and
  are not available for models with a residual correlation. EAP stays the default, and its results are
  unchanged. The help explains how the two kinds of score behave in later
  analyses (Skrondal & Laake, 2001).

## Residual correlations

* `mofia_model()` gains `rescor = list(items = c("i", "j"), sign = 1)`: a
  residual correlation between two items, binary, ordinal or continuous in
  any combination, as part of the model definition. It is a residual factor
  `.rc1` with correlations 0 with the other factors, no moderation, and
  variance `psi[.rc1]` ≥ 0 estimated on its natural scale; `psi = 0` is the
  model without the pair. The two items load on it with the multipliers 1
  (first item) and `sign` (second item): a categorical item with its multiplier
  as the loading, a continuous item j with its multiplier times
  `sqrt(T_j / (v + psi))` (the sign is applied once, to the second item); it keeps
  the conditional residual variance `T_j v / (v + psi)`, where `T_j` is its
  total residual variance (the parameter, possibly moderated, reported as
  without a pair) and `v` is 1 for a pair of continuous items and the variance
  of the link's error otherwise. The residual correlation is then
  `sign * psi / (v + psi)` for every kind of pair and at every value of the
  moderators (the covariance can vary), and it does not depend on the items'
  units; in a mixed pair it refers to the categorical item's latent response.
  Reversing the coding of one item reverses its sign.
* `psi` starts at `0.02 v` (a residual correlation of about .02) for every
  pair. From larger starts, strong pairs of continuous items could end far out
  at |rho| near 1, not converged: the first outer iteration followed the error
  of its fixed quadrature rule. A residual correlation above .99 in absolute
  value is flagged in `extreme_estimates` (`"residual_correlation"`).
* Known limitation: a strong dependence declared with the wrong sign is pulled
  to the model without the pair and can end there; that model can be degenerate (a diverging
  loading of a categorical pair item, or a continuous pair item's residual
  variance at 0). Such fits, and fits started at `psi = 0`, can take very long
  (in checks at a residual correlation of .85, fits of pairs with a categorical
  item were stopped by a 6-minute limit, so their final status is not known)
  and can end not converged or `"boundary_unverified"` (see *Residual
  correlation* in `?mofia_model`). A faster stop with a pointer to the sign is
  planned.
* With the logit link, a pair with a categorical item can keep a small
  estimate of the declared sign even when the data show no dependence in that
  direction: the normal residual factor also makes the item's logistic latent
  response slightly less logistic. With the probit link and for two
  continuous items the estimate is then 0 (see *Residual correlation* in
  `?mofia_model`).
* A continuous pair item whose total residual variance reaches (nearly) 0 has
  a loading of 0 on `.rc1`, so the pair's covariance vanishes there (a
  categorical partner's latent variance `v + psi` still changes) and the convergence
  checks could pass below the maximum (in a review, a start at `psi = 0` gave a
  likelihood-ratio test of 13.0 for an effect that is exactly 0, and a
  "boundary" 12.7 below the maximum). `mofia()` now refits such a fit from
  interior starting values (the default start; the estimates with that item's
  residual variance and `psi` at their default starts) and keeps the higher
  fit (`$optimizer$pair_restart`). If the item is still at 0, the fit is not
  converged, `mofia_rescor()` reports `"unverified"` (or
  `"boundary_unverified"`), and `mofia_lrt()` and `anova()` refuse it (reason
  `"pair_heywood"`). The check of residual variances near 0 uses an item's
  total residual variance, case by case over the cases that observe both
  items (a log-variance moderated by a continuous moderator can put the item
  near 0 for some cases only; in a re-review this gave a verified "boundary"
  and a likelihood-ratio test of 28 for an exactly zero effect). Where such
  cases exist, a small joint step of `psi` and that variance is evaluated: if
  it raises the log-likelihood by more than `1e-6`, the fit is refitted (also
  from that step), and if it still does, the fit is not verified; isolated
  cases near 0 where the step does not raise it trigger no refit. Refits are
  ranked only among candidates that passed their numerical checks (a failed
  quadrature check no longer wins), and the returned fit keeps the original
  call and random-start table.
* A fit from a supplied `start` (e.g. `coef()` of the model without the pair)
  with a continuous pair item could end at a verified local solution with the
  residual correlation at 0, far below the fit from the default start (in a
  second review, 13.5 and 14.1 log-likelihood units, which changed the result
  of `anova()`). Such a fit, ending at `psi = 0`, or near 0 (below the default
  start of `psi`) while the item's residual variance is practically 0 for some
  cases, is now compared once with a fit from the default start; the better
  fit (by the same ranking rules) is returned, with a message, and the
  comparison is in `$optimizer$pair_restart`. Fits from the default start are
  not affected; a genuine zero costs one extra fit and stays a verified
  boundary.
* Identification is guaranteed under a checked support: both items load on
  the same factor only, that factor has at least two further items that load
  on it only, and some cases observe both items and two such items together.
  Violations are errors of class `"mofia_rescor_error"` (with a `reason`);
  fewer than 50 such cases give a warning of class `"mofia_rescor_warning"`.
* A fit at the bound `psi = 0` (the model without the pair) is checked as a
  constrained maximum: `psi` is held fixed, and no ascent into `psi > 0` may be
  left (a non-positive score, or a positive one whose remaining gain
  `g^2 / (2I)`, with a positive forward-difference curvature `I`, is below
  `1e-6`). The other parameters' information, standard errors and Newton
  decrement are computed without `psi`. Such a fit counts as a verified
  maximum (`mofia_rescor()` status `"boundary"`) only with `compute_se = TRUE` and a
  positive definite information matrix; otherwise its status is
  `"boundary_unverified"`, and `mofia_lrt()` and `anova()` refuse it. At
  `psi = 0` the score is computed as its exact limit (a second-order term from
  the likelihood engine).
* The optimizer keeps `psi` either free, above a quarter of the value at which
  the quadrature was adapted, or held at 0: when it pushes `psi` to that
  temporary floor, the other parameters are fitted with `psi = 0`, and the
  bound is the solution if no ascent into `psi > 0` remains and it is not lower
  than the free point the trial started from (by more than `1e-6`); otherwise
  `psi` stays free or leaves the bound with a Newton step. Whenever the bound is
  returned and nothing else already makes the fit not converged, every positive
  `psi` accepted during the optimization (and one found higher on a coarser
  rule) is evaluated with the other parameters held at the bound's, and the
  quadrature check also requires no ascent at 0 with its finer rule; if either
  fails, the model is refitted with the finer rule, or the bound is reported as
  not verified. At `psi = 0` the residual coordinate's adapted rule is its
  standard normal prior, so the score there is exact. A free `psi` is not
  estimated below `1e-10`. The transitions are recorded in
  `$optimizer$psi_trials`; if the optimization stops with a trial of the bound
  unfinished, the bound is kept unless lower by more than `1e-6`. A fit is
  reported as not converged (`$optimizer$incomplete`, with a warning) when a
  trial was unfinished, `psi` stopped at a lower bound of the optimizer, the
  maximum appears to lie between 0 and `1e-10` (0 is returned unless lower by
  more than `1e-6`), no step can follow ascent at 0, or the bound cannot be
  verified. A start value with `psi[.rc1] < 0` is an error.
  With a continuous item in the pair the score of `psi` also contains
  `-sum_j (d logLik / d log T_j) / (v + psi)` (its loading and conditional
  variance depend on `psi` at fixed `T_j`), also at `psi = 0`.
* `mofia_rescor()` reports the residual correlation `rho = sign * psi / (v + psi)`
  (conditional on the substantive factors and moderators), whether it is at
  the bound, and whether it is poorly determined (`NA` when that was not
  assessed: no standard errors, or a fit that is not a verified maximum,
  including an unfinished fit inside the bound). No standard error, test or
  interval is reported for it. `summary()` and `tidy()` report it as one row
  `rho[item1,item2]` without standard error; `confint()` and `mofia_wald()`
  give none for `psi[.rc1]`.
* Factor scores, plots, score-test candidates, `mofia_drop()` and
  likelihood-ratio comparisons handle the residual factor: it is integrated
  over but not reported, rebuilt models keep the pair, and models with
  different pairs are not compared. Item curves (`plot(type = "items")`) hold
  `.rc1` at 0: for a categorical pair item they are conditional curves (steeper
  near the thresholds), unlike the marginal predictions of `predict()`.
* `mofia_lrt()` and `anova()` take the free parameters' traces for the
  Satorra-Bentler scaling, so comparing two fits at the bound equals comparing
  the models without the pair. For models with a pair, `mofia_lrt()` reports
  which fits are at the bound (`psi_at_bound`). Equivalent specifications (the
  pair in either order) are comparable.
* The quadrature check, when it reaches its limit after a refit, now confirms
  the last rule with one evaluation at the next finer rule and warns only if
  the log-likelihood changes by more than `accuracy`. Before, it warned
  without checking.
* Models without a residual correlation are unchanged, except that the
  quadrature check above no longer warns when the finer rule confirms the
  accuracy, and the corrections below.

## Corrections (code review of 15 Dec 2026)

* Standard errors no longer depend on the units of a continuous item: the
  finite-difference steps for loadings, their moderation and intercept
  moderation now scale with the item's SD (before, an item in very small units
  got larger standard errors, and could even be reported as singular). This
  also affects models without a residual correlation; items with an SD near 1
  are practically unchanged, categorical items not at all.
* `$extreme_estimates` is computed from the final estimates (Newton polishing
  could leave a flag of an earlier estimate).
* `mofia_loglik()` checks its `link` as `mofia()` does (any value other than
  `"logit"` was used as probit).

# MoFIA 0.1.1

## Continuous items with a residual variance near zero

* With only continuous items, the posterior of the factors that centres and
  scales the adaptive quadrature is now computed in square-root form (Givens
  rotations of the precision factor, no explicit inverse, no floor) for persons
  whose posterior is very concentrated (a posterior variance below about
  `1e-8`); for all other persons the computation is unchanged. Before, when a
  residual variance approached zero (a Heywood case, or an optimizer drifting
  there), forming and inverting the posterior precision lost precision, and an
  absolute floor of `1e-10` on the posterior variances made the rule far too
  wide. The reported log-likelihood could then be far too
  high (for example −2LL 4139.78 instead of 5517.21 for a three-factor scalar
  model, and 2707.51 instead of 4165.72 for a one-factor model whose maximum
  likelihood residual variance is zero), and the optimizer followed that
  error. The quadrature now agrees with the closed form to about `1e-8` down to
  residual variances of `1e-14`.
* At the estimates, the log-likelihood of a model with only continuous items
  is compared with its closed form (the normal density of the items). If they
  differ by more than `1e-6`, which rounding can cause only at residual
  variances of about `1e-18` or below, `mofia()` stops with
  "Estimation failed: ..." (class `"mofia_estimation_error"`).
* The optimizer's outer loop is monotone in the re-adapted log-likelihood: an
  outer iteration that lowers it (by more than `1e-6` with only continuous
  items, by more than `accuracy` otherwise) has its step halved, up to 10
  times, or, if that does not help, is undone and retried with a tenth of the
  optimizer's iterations (down to 2) before the optimization stops. Such
  actions are recorded in `$optimizer$monotone`, which is absent otherwise.
* With only continuous items, once the monotone loop has had to act, and while
  the posterior of the factors is very concentrated for some person (a
  residual variance near zero), the adaptation is recomputed at every
  evaluation, so that the optimizer maximizes the exact log-likelihood (the
  number of such outer iterations is `$optimizer$exact_outer`, absent if
  none). Identified models whose maximum has a residual variance of zero
  (Heywood cases) then reach the same −2LL as Mplus. Models that are not
  identified no longer diverge along their ridge: they reach it, typically
  with status `"saddle"` or `"singular"`, or, if their maximum lies on the
  boundary of positive definiteness, stop with the estimation error
  (`"mofia_estimation_error"`).
* Without either, the iterations and the result are those of the plain loop:
  fits whose posteriors are not that concentrated and in which the monotone
  loop does not act are unchanged, bit for bit. Mixed models keep their
  iterative adaptation (only its starting point, the posterior given the
  continuous items, is exact where it is concentrated); with a continuous
  residual variance below about `1e-12` their likelihood is inaccurate, which
  the quadrature check reports with a warning.

## Diverged fits

* When the log-likelihood is not finite within a finite-difference step of the
  estimates, `mofia()` now stops with "Estimation failed: ...", naming the
  parameters concerned and the optimizer's final state, instead of the
  meaningless "'x' must be an array of at least two dimensions". The
  estimates are then at the edge of the region where the likelihood can be
  evaluated, e.g. a residual variance at the limit of double precision after a
  diverged optimization of a three-factor model that is not identified, or a
  singular factor correlation matrix. The information matrix cannot be
  computed and the estimates are not a regular maximum, so no fit is returned,
  as already when the log-likelihood is not finite at the solution itself.
  Both errors have class
  `"mofia_estimation_error"`. The status values are unchanged; converged fits,
  saddle points and singular solutions are unchanged, and `se = FALSE` still
  returns the unconverged fit with a warning.
* `mofia_score_test()` reports a candidate as `NA` instead of failing when
  the log-likelihood is not finite within a step in its direction.
  `mofia_scores()` says that the log-likelihood is not finite at the estimates
  instead of failing with an indexing error.

## Numerical stability and compatibility

* The reduced information matrix is judged and inverted on the scale of the
  exact information's diagonal, not its own: where the constraint curvature
  cancels the exact information, the remaining finite-difference noise is no
  longer presented as information (reduced standard errors and scaling factors
  are then unavailable, as in 0.1.0). Exact information, MLF and well-scaled
  reduced information are unchanged.
* The mean/DIF alias check works on centred and scaled moderators with the
  products expanded exactly, so a continuous moderator far from its origin
  (e.g. 10000 + small variation) is classified like the centred one (identified
  only through the loading moderation) instead of being refused as exactly
  unidentified. Binary, interaction and quadratic aliases remain errors under
  any coding. The linear-dependence check of the moderators is conditioned the
  same way.
* For models created with 0.1.0 (no `$cases`), scores and predictions keep the
  row names stored in the model and no longer claim original positions
  (`"row_index"` is `NULL`).
* The documented way to attach scores to the data starts from a full-length
  `NA` column, so excluded cases (also trailing ones) stay missing.

## Inference and data handling

* Positive definiteness of the information matrix (status `"ok"`, `"saddle"`
  or `"singular"`) is judged on the matrix scaled to unit diagonal, and all
  inverses (exact and reduced ML/MLR, MLF), sandwich covariances, scaling
  factors and the Newton decrement are computed in these scaled coordinates
  and transformed back. A moderator in large units (e.g. age in years and its
  square) was wrongly reported as `"singular"`, with no standard errors or
  tests. Genuine singular and saddle points are still reported. The raw
  spectrum stays in `$information_eigen`; the scaled one is in
  `$information_eigen_scaled`. Wald tests check the covariance of the tested
  parameters on the correlation scale; score tests compare the information
  left after conditioning with the candidates' own information, so that
  neither depends on parameter units. Numerical second derivatives use steps
  relative to the scale of the moderator for moderation effects.
* Factor mean moderation together with threshold moderation of all items of
  the factor is refused also when loadings are moderated, if the products of
  the loading and mean moderators are absorbed by the thresholds (always for a
  binary moderator, z * z = z; for binary moderators and all their
  interactions; for `x` and `I(x^2)` both in the threshold moderation). Such
  models were only warned about, with a message suggesting identification
  through the functional form; they are exactly unidentified. Patterns
  identified only through moderated loadings now say so. Identification
  errors and warnings have classes `"mofia_identification_error"` and
  `"mofia_identification_warning"` and carry a data frame `$issues`; the
  warnings are also stored in `model$identification_issues`.
* Cases with missing moderator values and cases without any observed item
  response are both removed before moderator types, standardization and
  data-dependent formula terms are determined, so that these describe exactly
  the fitted cases (a case without responses could change the standardization
  or the classification of a moderator).
* `mofia_model()` records which input rows were fitted (`$cases`: positions,
  row names, number of input rows and the excluded rows of both kinds).
  `mofia_scores()` and `predict()` keep the number and type of their rows, but
  now carry the row names of the data and attribute `"row_index"` (positions
  in the data or in `newdata`); posterior covariance arrays are named likewise.
* `mofia(threads = n)` with `n > 1` on a build without OpenMP support says that
  it computes serially; the fit records requested and used threads in
  `$threads`.
* The citation year comes from the release date in DESCRIPTION, no longer from
  the current date. The documentation states that threshold moderation is one
  shift per item and moderator (no category-specific threshold moderation),
  and how to install from the private repository.
* New tests: the corrections above, and independent comparisons with lavaan
  and mirt (when installed), a closed-form likelihood and `integrate()`. The
  reference log-likelihood of the parabelief test is documented as a
  regression baseline.

# MoFIA 0.1.0

## Numerical accuracy and prediction

* Quadrature accuracy is checked after every fit: the log-likelihood at the
  estimates is recomputed with a finer rule, and the model is refitted with the
  finer rule when it changes by more than `accuracy` (default 0.005). Very
  discriminating items can need many more nodes than the default; the check is
  stored in `$quadrature` and printed.
* With only continuous items the posterior of the factors is normal, and the
  adaptive rule now uses it in closed form: the integration is exact also for
  very precise items (fewer nodes by default, faster fits). In mixed models it
  is the starting point of the adaptation. Adaptation that does not settle now
  gives a warning instead of a silently wrong likelihood.
* `predict()` computes marginal probabilities exactly for probit items and
  with an accurate one-dimensional rule for logit items (it used a coarse
  fixed grid that could be off by several percentage points).
* `mofia_score_test()` works again when all candidate effects together would
  not be identified (e.g. one binary moderator); each test is still checked on
  its own.
* `mofia_wald()` and `mofia_score_test()` refuse fits that have not converged;
  summaries and `confint()` of such fits carry a warning.
* `mofia_lrt(sb2010 = TRUE)` refuses models that are not nested by parameter
  names, instead of failing.
* Item plots work for items on the second or later factor and for
  cross-loading items, and no longer print a note about standard errors.
* `mofia_scores()` works with the R reference engine.

## Inference and input validation

* Robust (MLR) standard errors, scaled likelihood-ratio tests and Wald tests now
  use the exact observed information by default. The "reduced" information
  (which drops the curvature of the nonlinear parameter transformations and was
  the default for categorical items) is consistent only under correct
  specification; it remains available as `information = "reduced"`.
* `mofia_model()` refuses exactly unidentified moderation patterns (factor mean
  and the thresholds/intercepts of all its items moderated by the same
  moderator; factor variance and all loadings moderated by the same binary
  moderator) and warns about patterns identified only through the functional
  form. Constant, non-finite and linearly dependent moderators are refused.
* `mofia()` declares convergence only if the information matrix is positive
  definite. Saddle points and singular solutions get `status = "saddle"` or
  `"singular"`, a warning, and no standard errors or tests.
* Non-positive variance estimates give `NA` standard errors, intervals and
  plot bands instead of zero.
* Category probabilities and their derivatives are computed without
  cancellation or overflow in the tails (both links; C++ engine, R reference
  engine and predictions). The probability floor is gone.
* `mofia_lrt()` and `anova()` check that the models were fitted to the same
  cases and responses, with the same link and compatible moderator values, and
  that both converged; a clearly negative likelihood-ratio statistic is an
  error (no test in `anova()`).
* Cases without any observed item response are removed with a warning, so they
  no longer count in N and BIC.
* Specification matrices and arrays must have the exact dimensions; named ones
  are aligned by name, unnamed lists are refused, nothing is recycled.
* Data-dependent formula transformations (`scale()`, `poly()`) keep their
  training values for new data; commas in moderator names become semicolons.
* `print(summary(fit, se = "MLF"))` works.
* `mofia_simulate()` returns the moderator variables on their original scale
  (new argument `newdata`; `X` for design-scale values).

## Features

* Model syntax for the loading pattern (`"f1 =~ y1 + y2"`) and moderator
  formulas (`~ age * gender + group`) with automatic dummy coding,
  interactions, transformations and optional standardization (`standardize`).
* `mofia_score_test()`: model-based and robust score (Lagrange multiplier)
  tests with expected parameter changes, per parameter or per item.
* `mofia_scores()`: EAP factor scores with posterior SDs.
* `predict()` / `fitted()`: model-implied category probabilities and expected
  item scores for new moderator values; `confint()`; `tidy()` and `glance()`.
* `plot()`: factor means and SDs, moderated loadings and item response
  functions across a moderator.
* `mofia(starts = )`: random starts; warnings for sparse and unused categories;
  `mofia_collapse()` to merge sparse categories.

* First version: moderated nonlinear factor analysis by marginal maximum
  likelihood with adaptive Gauss-Hermite quadrature and analytic gradients in
  C++.
* Binary, ordinal (logit or probit), continuous and mixed items; moderation of
  loadings, thresholds/intercepts, residual variances, factor means, variances
  and (for two factors) correlations; any number of factors in principle (the
  quadrature cost grows exponentially; accuracy checked for up to three).
* ML, MLR and MLF standard errors; scaled likelihood-ratio tests (`anova()`,
  `mofia_lrt()`) and Wald tests (`mofia_wald()`).
* Simulation from fitted or specified models (`mofia_simulate()`).
* Example data `parabelief` (Hoogeveen et al., 2024).
