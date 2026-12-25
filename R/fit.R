# Estimation ----------------------------------------------------------------------

#' Estimation details of mofia()
#'
#' How [mofia()] computes standard errors, integrates over the factors, decides
#' convergence and status, and treats a residual correlation at its bound. For
#' what to set and what to do about the result, see [mofia()].
#'
#' @section Standard errors:
#' Three kinds are computed (with clustered data, see `cluster` in
#' [mofia_model()], MLR is cluster-robust and MLF is not computed): `"ML"`
#' (inverse observed information), `"MLR"`
#' (robust sandwich, the default in [summary.mofia()]) and `"MLF"` (outer
#' product of the per-person scores, valid only for a correctly specified
#' model). ML and MLR use the observed information, by default the full
#' Hessian of the log-likelihood (`information = "exact"`). This is the
#' derivative of the estimating equations, which the sandwich needs to be
#' robust to misspecification.
#'
#' `information = "reduced"` is available for comparison with software that
#' differentiates through the person-level parameters only: it omits the term
#' with the second derivatives of the nonlinear parameter transformations
#' (log-linear factor and residual variances, Fisher-z correlations and
#' log-linear threshold gaps). For log-linear gaps this includes both the
#' slope-by-slope and baseline-threshold-by-slope terms. Affine threshold
#' gaps have zero transformation curvature. The term omitted
#' has expectation zero when the model is correctly specified, so reduced ML
#' standard errors are consistent then. Under misspecification it does not
#' vanish, and reduced MLR standard errors and scaling factors are not robust;
#' use them only as a correct-specification check. In comparisons with Mplus
#' (MLR), its standard errors for models with log-linear gaps were reproduced
#' by keeping the gap term and omitting only the factor-variance term, so
#' neither `"reduced"` nor `"exact"` reproduces them exactly (`"reduced"`
#' differed by up to about 0.01); with linear gaps `"reduced"` agrees with
#' Mplus.
#'
#' @section Quadrature:
#' The factors are integrated out per person with adaptive Gauss-Hermite
#' quadrature: the nodes are centred and scaled at each person's posterior. With
#' only continuous items the posterior is normal and known in closed form, so
#' the adaptive rule is exact. Where the posterior is very concentrated (a
#' residual variance near zero, as in a Heywood case), it is computed in
#' square-root form, which keeps the rule exact. At the estimates, the log-likelihood
#' is also compared with its closed form (the normal density of the items); if
#' they differ by more than `1e-6`, which only rounding at residual variances
#' of about `1e-18` or below can cause, estimation fails (see *Convergence*).
#' With categorical items, after fitting, the log-likelihood at
#' the estimates is recomputed with a finer rule (each rule adapted at the
#' estimates). The check passes when the cases' log-likelihoods change by at most
#' `accuracy` summed over the cases in absolute value, so that changes of
#' opposite sign cannot cancel, and when the total on a rule halfway between the
#' two also agrees with the fitted rule's within `accuracy` (an error that the
#' two rules share). Otherwise the model is refitted with the finer rule. The
#' rules follow a schedule up to a cap for the number of dimensions (the
#' default 31 nodes for one dimension up to 241; the default 15 for two
#' dimensions, e.g. one factor and a residual factor, through 23, 35 and 53 up
#' to 91; 25 for three, 13 for four dimensions); the fit on the cap, or on a
#' rule chosen at or above it, is checked against the next rule by one
#' evaluation. If that check fails, the fit is not a verified maximum: it is
#' reported as not converged with a warning, `$quadrature_failed` is `TRUE`,
#' and tests that need a verified maximum refuse it; a larger `nq` or `accuracy`
#' resolves this. Very discriminating categorical items can need many more nodes
#' than the default. The nodes used and the checks are stored in `$nq`,
#' `$quadrature` (the log-likelihood at the estimates on the last two rules
#' compared, and on earlier fitted rules) and `$quadrature_checks` (one row per
#' check: the rules, the change in total, the sum of the absolute per-case
#' changes, the halfway rule and its change, and whether the check passed). With a residual correlation, the
#' variance of the residual factor is, during the optimization, either free or
#' held at its bound 0. While it is free, an optimization run cannot take it
#' below a quarter of the value at which the quadrature was adapted (the next
#' outer iteration re-adapts there). When the optimizer pushes it to that
#' temporary floor, the bound is tried: the other parameters are fitted with the
#' variance held at 0 (the model without the pair). There the residual
#' coordinate does not enter the likelihood, its adapted rule is its standard
#' normal prior, and the score of the variance at 0 is exact. The bound is the
#' solution if that score leaves no ascent into positive values (see
#' *Convergence*) and the log-likelihood is not lower than at the free point
#' the trial started from by more than `1e-6`; otherwise the variance stays
#' free (leaving the bound with a Newton step), and the bound is tried again
#' only when the variance reaches `1e-10`, below which it is not estimated.
#' Earlier iterates may have a higher log-likelihood, by up to the tolerance of
#' the outer loop per step, as in any fit (the solution is a fixed point of the
#' adapted quadrature). But the score at 0 is that of the prior rule, and on a
#' coarse rule the likelihood can still rise into positive values. So whenever
#' the optimization returns the bound and nothing else already makes the fit
#' not converged (also when it stops there at its iteration limit), every
#' positive variance accepted during the optimization, and one found higher on
#' a coarser rule, is evaluated with the other parameters held at their values
#' at the bound; if one is higher by more than `1e-6`, and with categorical
#' items also if the finer rule of the quadrature check shows ascent at 0, the
#' model is refitted with the finer rule. If that is not possible (the cap, the
#' third refit, or `accuracy = NULL`), the bound is reported as not verified. A
#' trial may lower the log-likelihood until it is resolved; the transitions are
#' recorded in `$optimizer$psi_trials`. If the optimization stops (after 20
#' outer iterations, or when no iteration improves) with a trial unfinished,
#' the bound is kept unless its log-likelihood is lower than the free point's
#' by more than `1e-6`. The fit is reported as not converged, with a warning
#' and the reason in `$optimizer$incomplete`, if a trial was unfinished, if the
#' variance stopped at a lower bound of the optimizer, if the maximum appears
#' to lie between 0 and `1e-10` (0 is returned unless its log-likelihood is
#' lower than at `1e-10` by more than `1e-6`), if the score at 0 shows ascent
#' that no step can follow, or if the bound is not verified (above).
#'
#' @section Threshold spacing:
#' With moderated spacing the baseline thresholds at the moderator origin
#' and the thresholds at every fitted profile must be strictly increasing.
#' This includes profiles with a missing response to the item. An invalid
#' trial has log-likelihood minus infinity. A solution too close to the
#' boundary for central differences fails when computing standard errors.
#' Inspect the fitted spacing ranges and the observed category counts.
#' An empty category, a nearly collapsed gap or a very large change in a
#' threshold may indicate that no regular interior maximum exists.
#'
#' @section Convergence:
#' A fit counts as converged when the information matrix at the solution is
#' positive definite (the solution is a maximum, not a saddle point, and the
#' model is identified by the data) and the Newton decrement, the
#' log-likelihood gain still available from one more Newton step
#' (\eqn{g'A^{-1}g/2}), is below `1e-6`. If the information matrix is not
#' positive definite, the fit is marked as not converged, `status` is
#' `"saddle"` or `"singular"`, and standard errors and tests are not reported.
#' Positive definiteness is judged on the information matrix scaled to unit
#' diagonal (smallest eigenvalue relative to the largest), so that it does not
#' depend on the units of the parameters (e.g. a moderator in years and its
#' square); the covariance matrices are transformed back to the parameters'
#' units. Scaling removes differences in units, not near linear dependence
#' among the parameters. The information matrix is a finite-difference
#' derivative at the point where the optimizer stopped, so a direction in which
#' the model is not identified does not give an exactly zero eigenvalue:
#' relative eigenvalues within `1e-5` of zero count as zero (`"singular"`: the
#' model is not identified, or not identified by these data; more starting
#' values usually cannot help). An identified model can also fall in this band
#' when it is very ill-conditioned, typically with a moderator far from 0
#' relative to its spread (e.g. calendar years or dates): [mofia_model()] warns
#' about such moderators. Centering them (or `standardize = TRUE`) removes the
#' problem; the centered model is equivalent only if every parameter whose
#' baseline moves with the moderator's origin is free (not, e.g., with the
#' factor mean fixed at 0 and invariant intercepts of items with moderated
#' loadings), otherwise it differs at the reference point. Inference is
#' withheld rather than given for a model that may not be identified. A clearly negative
#' eigenvalue is a `"saddle"` only if the log-likelihood rises along its
#' direction (evaluated at a few steps; with only continuous items, whose
#' quadrature is exact, down to gains of about `1e-7`); otherwise the fit is
#' `"singular"` as well. A continuous item whose residual variance is 0 or
#' practically 0 is a Heywood case; see [mofia()], section *Residual variances
#' at zero*. With `compute_se = FALSE` only the gradient is
#' checked (maximum absolute gradient below `1e-3`, which does depend on the
#' units of the moderators; for continuous items it is taken in their
#' standardized units, see below), and `status` is `NULL`.
#'
#' Continuous items are optimized in standardized units (minus the mean,
#' divided by the standard deviation of their observed values) and the solution
#' is mapped back to the items' own units. For this model that is an exact
#' change of parameters (under marker identification with a continuous marker,
#' its factor is rescaled with it), so the estimates are those of the model in
#' the original units, while convergence no longer depends on the items' units:
#' the optimizer's tolerances are absolute, and items in large or small units
#' (e.g. reaction times in milliseconds) otherwise stopped short of the
#' maximum. The log-likelihoods in `$quadrature`, `$starts` and `$optimizer`
#' are in the original units; with `verbose = TRUE` the progress messages show
#' those of the standardized items, which differ by a constant.
#'
#' The optimizer alternates between adapting the quadrature at the current
#' estimates and maximizing the log-likelihood with that adaptation held fixed
#' (outer iterations, at most 20). Away from the point where it was adapted a
#' fixed rule is no longer exact. So that the optimizer does not follow its
#' error, an outer iteration that lowers the re-adapted log-likelihood has its
#' step halved, up to 10 times, until it does not. If no halving helps, the
#' iteration is undone and retried with a tenth of the iterations of
#' [stats::nlminb()] (down to 2), which keeps it nearer to where the rule was
#' adapted; if that does not help either, the optimization stops there. A fall counts if it
#' exceeds `1e-6` with only continuous items (whose adaptive rule is exact) and
#' `accuracy` (default `0.005`) otherwise, the tolerance of the quadrature.
#' With only continuous items, once the loop has had to act, and while the
#' posterior of the factors is very concentrated for some person (a posterior
#' standard deviation below `1e-4`, e.g. a residual variance near zero), the
#' adaptation is instead recomputed at every evaluation, so that the optimizer
#' maximizes the exact log-likelihood.
#' These actions are recorded in `$optimizer$monotone`. A fit that stopped this
#' way is usually not at a maximum, which `status` and `converged` then show.
#'
#' With a residual correlation ([mofia_model()], `rescor`), the variance
#' \eqn{\psi} of the residual factor is bounded below by 0, and \eqn{\psi = 0}
#' is the model without the pair. A solution at the bound is checked as a
#' constrained maximum: there \eqn{\psi} is held fixed, and no ascent may be
#' left into \eqn{\psi > 0}: its score \eqn{g} is not positive, or it is
#' positive but so small that the gain still available in that direction,
#' \eqn{g^2 / (2I)} with \eqn{I} the forward-difference curvature (which must be
#' positive), is below `1e-6`, the tolerance of the Newton decrement. The
#' gradient, the Newton decrement, the information matrix and the standard
#' errors refer to the other parameters; the covariance matrices have zero rows
#' and columns for `psi[.rc1]`. The other parameters' standard errors are then
#' those of the model without the pair. Only with `compute_se = TRUE`, when the
#' information matrix of the other parameters is positive definite, is such a
#' solution verified as a maximum ([mofia_rescor()] status `"boundary"`;
#' otherwise `"boundary_unverified"`, which likelihood-ratio tests refuse). At
#' \eqn{\psi = 0} the score is computed as its
#' exact limit (half the expected second derivative in the residual
#' direction), where the chain rule through \eqn{\sqrt{\psi}} would be 0/0.
#' For a continuous item of the pair, whose loading on `.rc1` and conditional
#' residual variance depend on \eqn{\psi} at fixed total residual variance
#' \eqn{T_j}, the score of \eqn{\psi} also contains
#' \eqn{-\sum_j (\partial \ell / \partial \log T_j) / (v + \psi)}, at
#' \eqn{\psi = 0} as elsewhere.
#' With a strong dependence declared with the wrong sign, the model without
#' the pair can be degenerate, and such a fit can be slow and end unverified
#' (see *Residual correlation* in [mofia_model()]).
#'
#' Estimation fails, and `mofia()` stops with an error of class
#' `"mofia_estimation_error"` (message "Estimation failed: ..."), when the
#' log-likelihood is not finite at the solution or, with `compute_se = TRUE`, within a
#' finite-difference step of it, so that the information matrix cannot be
#' computed, and, with only continuous items, when the log-likelihood from
#' quadrature at the solution differs from its closed form (see *Quadrature*).
#' The estimates are then at the edge of the region where the
#' likelihood can be evaluated, typically in a model that is not identified:
#' for example, a residual variance at the limit of double precision (huge
#' after a diverged optimization, or near zero), or a singular factor
#' correlation matrix. The message
#' names the parameters concerned and the optimizer's final state. No fit is
#' returned: such estimates are not a regular maximum, and after a diverged
#' optimization their log-likelihood does not describe a solution.
#'
#' @section Optimizer record:
#' `$optimizer` of a fit contains the final [stats::nlminb()] run's `convergence`, `message`
#' and `iterations`, the number of `outer_iterations`, and, only if the
#' monotone outer loop acted, `monotone`: one row per such outer iteration
#' with the node count `nq`, its `iter_max` for [stats::nlminb()], the
#' re-adapted log-likelihood at its start and end, the number of step
#' `halvings` (`NA` if it was undone) and the resulting `loglik`; and, only
#' if there were any, `exact_outer`, the number of outer iterations in which
#' the adaptation was recomputed at every evaluation; with a residual
#' correlation, `psi_trials`, one row per transition between a free variance
#' and the bound (node count, outer iteration, action, variance and
#' re-adapted log-likelihood; a row records the point the action starts
#' from, i.e. the free point for `"floor; try psi = 0"` and the bound for a
#' `"return"`, except that a `"leave"` row records the point the variance
#' moves to, an `"accepted"` or `"kept"` row the point kept, a `"check"`
#' row the visited variance found higher at the bound's other parameters,
#' and a `"finer rule"` row, with `outer` `NA`, the bound with the rule of
#' the quadrature check), with a continuous item in the pair, if refits were
#' tried (see [mofia_rescor()]) or a fit from a supplied start was compared
#' with a fit from the default start (see `start` in [mofia()]),
#' `pair_restart`, one row per candidate: `run`
#' (`"original"` or `"retry"`), `start`, `nq`, `loglik`, `converged`,
#' `quadrature_failed`, `member_at_zero`, `failure` (why a candidate was not
#' ranked), `compared_loglik` (the value ranked) and `selected`; the returned
#' fit keeps the call and the random-start table `$starts` of the original
#' run; and
#' `incomplete`, why its optimization did not finish, if it did not.
#'
#' @seealso [mofia()]
#' @name mofia_details
NULL

#' Fit a moderated factor model
#'
#' Estimates a moderated (nonlinear) factor model by marginal maximum
#' likelihood, integrating out the factors by adaptive Gauss-Hermite
#' quadrature. The defaults suit most models. The sections below say what to
#' check after fitting and when to change an argument; how the estimation works
#' is described in [mofia_details].
#'
#' @section What to check after fitting:
#' `print(fit)` shows whether the fit converged and its status, and warnings say
#' what went wrong. Use estimates, standard errors and tests only from a
#' converged fit.
#' \describe{
#'   \item{Converged (`converged = TRUE`, `status = "ok"`)}{A maximum of the
#'     likelihood was found, and the model is identified by the data.}
#'   \item{`status = "saddle"`}{The optimizer stopped at a saddle point, not at
#'     a maximum. Use several starts (`starts = 10`) or other starting values
#'     (`start`).}
#'   \item{`status = "singular"`}{The model is not identified by these data:
#'     some parameters, or combinations of them, are not determined. More starts
#'     cannot help. Check that each factor keeps an anchor item for each
#'     moderator (see [mofia_model()], *Identification*) and simplify the
#'     moderation. If the warning names an item whose residual variance is
#'     practically 0 (a Heywood case, `$heywood`), the data may support no
#'     residual variance for that item, or the model may be misspecified.}
#'   \item{Warning "far from 0"}{([mofia_model()]) A moderator is far from 0
#'     relative to its spread (e.g. calendar years or dates). The information
#'     matrix can then be too ill-conditioned to tell an identified model from
#'     an unidentified one, and the fit may be reported as `"singular"`.
#'     Centering the moderator (or `standardize = TRUE`) helps; the centered
#'     model is equivalent only if the parameters whose baselines move with the
#'     origin are free, so check that it is the model you intend.}
#'   \item{Heywood warning}{A continuous item's residual variance is 0 at the
#'     maximum (verified), or practically 0 (not verified); see *Residual
#'     variances at zero*. The data may support no residual variance for the
#'     item (in that group), or the model may be misspecified.}
#'   \item{Not converged, `status = "ok"`}{The optimizer stopped before the
#'     maximum (warning "The model may not have converged"); a few Newton steps
#'     were already tried when the remaining gain was small. Use several starts,
#'     more optimizer iterations (`control`), or start from the estimates of a
#'     simpler model (`start = coef(simpler_fit)`).}
#'   \item{Quadrature check failed at its limit}{The quadrature check still
#'     fails on the largest rule that is fitted for this number of dimensions
#'     (or on a rule chosen at or above it), so the log-likelihood and the
#'     estimates may miss the requested accuracy. The fit is then not converged
#'     (`$quadrature_failed`), and tests that need a verified maximum refuse it.
#'     Very discriminating categorical items can need many nodes: increase `nq`
#'     (the warning names a rule), or `accuracy`.}
#'   \item{Separation warning}{A group of a binary moderator answers a
#'     categorical item in one category only, while the item's thresholds depend
#'     on that moderator: the moderation effect (and with some codings the
#'     item's thresholds) has no finite estimate, and loading effects that only
#'     that group informed are not informed by the data (`$separation`). No
#'     inference is given for them, and likelihood-ratio and score tests of the
#'     fit are not available. Remove that moderation, or combine groups or
#'     categories ([mofia_collapse()]). If the fit is `"singular"` because of
#'     it, coding the moderator so that the separated group is 1 and the other
#'     0 can help (see [mofia_model()]).}
#'   \item{Warning "Extreme estimates"}{Some estimates are so extreme that they
#'     may be diverging (`$extreme_estimates`), e.g. a loading at which an item
#'     is practically a step function of its factor. Other starting values are
#'     unlikely to help; check the data where the estimate is extreme. (For the
#'     residual variance of a continuous member of a residual pair, or a
#'     residual correlation near \eqn{\pm 1}, a fit from the default start can
#'     reach a higher maximum; the warning then says so.)}
#'   \item{Error "Estimation failed"}{The estimates reached the edge of the
#'     region where the likelihood can be computed, typically because the model
#'     is not identified. The message names the parameters concerned; simplify
#'     the model.}
#' }
#' With a residual correlation, [mofia_rescor()] reports whether its estimate
#' is at the bound 0 and whether that solution was verified.
#'
#' @section Residual variances at zero (Heywood cases):
#' A continuous item's residual variance can have its maximum at 0, the
#' boundary of the parameter space (a Heywood case). MoFIA estimates it on the
#' log scale, where 0 is a limit at minus infinity that the optimizer only
#' approaches. For models with only continuous items and no residual
#' correlation, in which the item's residual variance is unmoderated or
#' moderated by one two-valued moderator column (then the two groups'
#' variances are an exact reparameterization), the boundary is decided by the
#' likelihood at 0. A residual variance below `1e-3` of the item's conditional
#' variance given the moderators, for all cases or for one group, starts the
#' check (it decides nothing; below `1e-2` for a fit that ended not converged
#' or not `"ok"`): the model is refitted from an interior start (that variance
#' at `1e-2` of the item's variance; if that refit does not converge, from the
#' maximum of the closed-form likelihood found from there), and fitted with the
#' variance at exactly 0, with the closed-form Gaussian likelihood, over the
#' other parameters (for a group, the other group's log variance is free). The
#' boundary is a verified maximum when the boundary fit converged (Newton
#' decrement below `1e-6`, positive definite information over the free
#' parameters), the log-likelihood has no ascent into the interior at 0 (the
#' one-sided derivative on the variance scale, for each variance at 0, is not
#' positive, or the gain it allows is below `1e-6`), and the interior refit is
#' not higher by more than `1e-6`; otherwise the interior solution is reported
#' as an ordinary fit (if it converged with status `"ok"` and is not lower than
#' the first fit). The result does not depend on the coding of the groups or the
#' order of the rows. The boundary fit computes its information by finite
#' differences of the closed form, about \eqn{2p^2} likelihood evaluations for
#' \eqn{p} free parameters, so a fit at a boundary takes longer than other fits
#' (e.g. about 25 s instead of 4 s for 48 parameters and 600 cases).
#'
#' At a verified boundary, `$loglik` is the boundary log-likelihood, the fit is
#' converged with `status = "ok"`, and `$heywood_parameters` lists the
#' parameters at the boundary (`verified = TRUE`): the item's `omega0` for all
#' cases; for a group, its `omega` effect and, unless the other group is coded
#' 0, `omega0`. They have no standard error, test or interval
#' ([vcov.mofia()] gives `NA` rows and columns for them, [mofia_wald()] refuses
#' them); [summary.mofia()] shows their limits on the log scale (`-Inf` or
#' `Inf`; the variance is 0) and, when the other group is not coded 0, that
#' group's residual variance as a derived row. `coef()` holds a computational
#' convention for them, the log of `1e-10` of the item's variance concerned, so
#' that predictions, factor scores and simulation stay finite; do not use it as
#' an estimate. The other standard errors (ML, MLR, MLF, exact information)
#' come from the information and scores of the boundary fit over its free
#' parameters and are conditional on the boundary. Likelihood-ratio tests
#' ([mofia_lrt()], [anova.mofia()]) compare such fits as usual when both have
#' the same residual variances at 0; otherwise the statistic is shown without
#' a p-value (its reference distribution is not established). Score tests and
#' the Satorra-Bentler (2010) test are not available for such a fit.
#'
#' Elsewhere (categorical items in the model, a residual correlation, other
#' moderation of that residual variance), and when the check does not settle,
#' a residual variance below `1e-6` of the item's conditional variance for all
#' cases (or for all cases of a group of a two-valued moderator) is named in a
#' warning, in `$heywood` and in `$heywood_parameters` (`verified = FALSE`):
#' possibly a maximum at the boundary, not verified. Inference is left alone,
#' with a note that the standard errors of those parameters may not be valid,
#' unless the information in their direction is numerically unstable (the
#' finite differences disagree): then they have no standard error, the others
#' are computed with them held at their values and are conditional on that
#' (`$se_conditional`), or, if that information is not positive definite
#' either, the fit is `"singular"` without standard errors.
#'
#' @section Standard errors:
#' `mofia()` computes the information matrix once (unless `compute_se = FALSE`).
#' The type of standard error is chosen afterwards, in [summary.mofia()],
#' [vcov.mofia()], [confint.mofia()] and the tests: `"MLR"` (robust to
#' misspecification, the default), `"ML"` or `"MLF"`. Keep the default exact
#' information; `information = "reduced"` exists for comparison with other
#' software (see [mofia_details]).
#'
#' @section Quadrature:
#' The factors are integrated out with an adaptive rule centred at each
#' person's posterior. With only continuous items it is exact. With categorical
#' items, the log-likelihood at the estimates is recomputed with finer rules; if
#' it changes by more than `accuracy` (summed over the cases in absolute value),
#' the model is refitted with the finer rule, up to a cap for the number of
#' dimensions. If the check still fails there, the fit is reported as not
#' converged with a warning; then increase `nq` or `accuracy`. The nodes used and
#' the checks are stored in `$nq`, `$quadrature` and `$quadrature_checks`; see
#' [mofia_details].
#'
#' @param model A `mofia_model` from [mofia_model()].
#' @param link `"logit"` (default) or `"probit"` for categorical items (probit
#'   for a normal-ogive model); not used for continuous items.
#' @param nq Quadrature nodes per factor dimension (default 31, 15, 9, 7, 5, 4
#'   for 1 to 6 factors; 7, 7, 5, 5, 4, 3 for models with only continuous items,
#'   whose adaptive rule is exact). Increase it when the quadrature check
#'   warns; see *Quadrature*. A whole number of at least 3: with fewer nodes
#'   the check cannot use a finer rule, and the information matrix (standard
#'   errors) is inaccurate even where the log-likelihood is exact.
#' @param accuracy Tolerance of the quadrature check (log-likelihood units). `NULL`
#'   skips the check and its refits, which saves time but leaves the accuracy
#'   of the log-likelihood unchecked. See *Quadrature*.
#' @param start Optional named vector of starting values, e.g. the estimates of
#'   a simpler model (`coef(simpler_fit)`); names that are not parameters of
#'   the model are ignored. Use it when a fit does not converge from the
#'   default starting values. With a residual pair that has a continuous
#'   member, a fit from `start` whose residual correlation ends at 0, or near 0
#'   (\eqn{\psi} below its default start) while that member's residual variance
#'   is practically 0 for some cases, is compared once with a fit from the
#'   default start, and the better fit is returned, with a message (see
#'   `pair_restart` in [mofia_details]): such a start can end at a local
#'   solution well below the default fit's.
#' @param starts Number of starts. The first uses the default starting values;
#'   the others perturb them randomly (set a seed for reproducibility). The fit
#'   with the highest log-likelihood is returned; all log-likelihoods are kept
#'   in `$starts`. Use several when a fit ends at a saddle point or the model
#'   may have several local maxima.
#' @param compute_se Compute the information matrix and standard errors?
#'   Needed for standard errors, tests and the check that the solution is a
#'   maximum (`status`); `FALSE` saves one numerical differentiation of the
#'   gradient. The type of standard error is chosen later, in [summary.mofia()],
#'   [vcov.mofia()] and the tests.
#' @param se Deprecated name of `compute_se`.
#' @param control List of control options passed to [stats::nlminb()] in each
#'   outer iteration (see [mofia_details]); rarely needed.
#' @param verbose Print progress (useful for slow fits)?
#' @param threads Number of threads for the likelihood (OpenMP, where
#'   available). Default: `getOption("mofia.threads", 1)`. If the package was
#'   built without OpenMP support (for example with a compiler that lacks it),
#'   more than one thread cannot be used: a message says so and the likelihood
#'   is computed serially (`$threads` of the fit records requested and used
#'   threads). When a fit on one thread took more than 30 seconds on a build
#'   with OpenMP, `print()` suggests more threads.
#'
#' @return An object of class `mofia` with components including
#'   `coefficients`, `loglik`, `npar`, `nobs`, `converged`, `status` (`"ok"`,
#'   `"saddle"` or `"singular"`; `NULL` with `compute_se = FALSE`), `se_note` (why
#'   standard errors are not available, if they are not), `information_eigen`
#'   (smallest and largest eigenvalue of the information matrix, in the parameters' units),
#'   `information_eigen_scaled` (the same for the information matrix scaled to
#'   unit diagonal, which `status` is based on), `threads`, `quadrature` (log-likelihood at the
#'   estimates for the node counts compared), `quadrature_checks` (one row per
#'   quadrature check), `quadrature_failed` (`TRUE` when the check failed at its
#'   limit; absent otherwise), `adapt_unsettled` (`TRUE` when the adaptive
#'   quadrature did not settle at the estimates, which are then not a verified
#'   maximum; absent otherwise), `newton_decrement`, `vcov` (a list
#'   of covariance matrices), `scaling` (robust scaling correction factors),
#'   `optimizer` (the optimizer's final state; see
#'   [mofia_details]),
#'   `model`, `link`,
#'   `nq`, `at_bound` (names of parameters at a bound: `psi[.rc1]` when a
#'   residual correlation's variance is 0), with a residual correlation,
#'   `rescor` (see [mofia_rescor()]), and, if a group of a binary moderator
#'   answers a categorical item in one category only while the item's
#'   thresholds depend on that moderator, `separation`: the separation found in
#'   the data and the parameters it leaves without an estimate (see
#'   [mofia_model()]), with a warning. Their standard errors, tests and
#'   intervals are not reported; Wald tests of them are refused, and
#'   likelihood-ratio and score tests of the fit are not available. With some
#'   codings of the moderator the information matrix is then singular and the
#'   fit has no standard errors at all (see [mofia_model()]). And
#'   `extreme_estimates`, if some estimates are extreme in a way that may be a
#'   divergence: an item that is practically a step function of a factor, a
#'   factor or residual variance that varies by more than a factor of e^10
#'   across the cases, a factor correlation above 0.999 in absolute value, a
#'   residual correlation (see [mofia_rescor()]) above 0.99 in absolute value
#'   (`"residual_correlation"`), or,
#'   in a fit that is not converged or not `"ok"`, a factor variance below
#'   `1e-2` of the other group's in a group of a two-valued moderator
#'   (`"zero_factor_variance"`; a boundary that MoFIA does not decide for factor
#'   variances) (`kind`, `description`, `parameters`; one row per parameter),
#'   with a warning; inference is kept, with a note. With a Heywood case (see
#'   *Residual variances at zero*): `heywood` (the items), `heywood_parameters`
#'   (a data frame: `parameter`, `item`, `moderator`, `value` of the group, `NA`
#'   for all cases, and `verified`), `boundary` (a verified boundary fit: the
#'   variances at 0, the free coordinates and their covariance matrices) and
#'   `se_conditional` (parameters held at their values, see there). And
#'   `spacing_range` for items with moderated spacing, with the minimum and
#'   maximum fitted gap ending at threshold `k` for each `item`. A minimum
#'   below `1e-5` on the link scale is flagged in `extreme_estimates` as
#'   `"narrow_gap"` for inspection. This is a numerical warning, not a
#'   statistical test. And `large_shift`, if a moderated threshold spans
#'   more than 15 logit or
#'   9 probit units over the cases that answered the item (`item`, `span`,
#'   `parameters`; one row per parameter): its response probabilities are then
#'   practically 0 or 1 at some moderator values. That can be separation along
#'   a moderator (also a continuous one), which the fitted value cannot tell
#'   from a large finite effect, so it is reported as a note, with a warning,
#'   and repeated by tests that involve it.
#' @seealso [mofia_model()], [summary.mofia()], [anova.mofia()],
#'   [mofia_wald()], [mofia_simulate()]
#' @references
#' Bauer, D. J. (2017). A more general model for testing measurement
#' invariance and differential item functioning. *Psychological Methods,
#' 22*(3), 507--526. \doi{10.1037/met0000077}
#'
#' Bauer, D. J., & Hussong, A. M. (2009). Psychometric approaches for
#' developing commensurate measures across independent studies: Traditional and
#' new models. *Psychological Methods, 14*(2), 101--125.
#' \doi{10.1037/a0015583}
#' @examples
#' data(parabelief)
#' ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession",
#'         "Sorcery", "HauntedPlaces")
#' m <- mofia_model(parabelief, items = ub, moderators = c("Age", "Male"),
#'                  threshold_moderation = "DevilPossession")
#' fit <- mofia(m)
#' fit
#' summary(fit)
#' @export
mofia <- function(model, link = c("logit", "probit"), nq = NULL, start = NULL, compute_se = TRUE,
                  starts = 1, control = list(), verbose = FALSE, threads = NULL, accuracy = 0.005, se = NULL) {
  if (!inherits(model, "mofia_model")) stop("'model' must be created with mofia_model().")
  link <- match.arg(link)
  if (!is.null(se)) {                # deprecated name of compute_se (renamed after 0.1.1)
    if (is.character(se))
      stop("mofia() computes all standard-error types; choose one (e.g. se = \"", se[1], "\") in summary(), vcov(), ",
           "confint() or the tests. Use compute_se = TRUE or FALSE to compute standard errors or not.", call. = FALSE)
    warning("Argument 'se' of mofia() is deprecated; use 'compute_se' instead.", call. = FALSE)
    compute_se <- se
  }
  if (!isTRUE(compute_se) && !isFALSE(compute_se)) stop("'compute_se' must be TRUE or FALSE.", call. = FALSE)
  cont_only <- all(model$cont)
  if (cont_only) link <- "logit"   # irrelevant for continuous items
  if (!is.null(threads)) { old <- options(mofia.threads = threads); on.exit(options(old), add = TRUE) }
  thr <- .thread_use()
  .check_nq(nq)
  nq_arg <- nq                       # as given (for refits from other starts, see .pair_restart)
  if (is.null(nq)) nq <- .default_nq(model$D, continuous = cont_only)
  starts <- max(1L, as.integer(starts))
  call <- match.call()
  if (model$N < nrow(model$par))
    warning(sprintf(paste0("The model has more parameters (%d) than cases (%d). Such a model is rarely identified by ",
                           "the data: the fit may end at a saddle point or with a singular information matrix, and ",
                           "robust (MLR) standard errors are not available."), nrow(model$par), model$N), call. = FALSE)
  nodes <- .mofia_nodes(nq, model$D)
  # continuous items are optimized in standardized units and the solution is mapped back (see .cont_scaling); 'fm'
  # is the model the optimizer sees, and the start values are converted to its parameters
  sc <- .cont_scaling(model)
  fm <- if (is.null(sc)) model else sc$model
  st <- .mofia_start(fm, link)
  if (!is.null(start)) {
    if (is.null(names(start))) stop("'start' must be a named vector.")
    keep <- intersect(names(start), names(st))
    st[keep] <- if (is.null(sc)) start[keep] else .to_std(start[keep], sc)
    k <- model$par$block == "psi"
    if (any(k) && !(is.finite(st[k]) && st[k] >= 0))
      stop("The start value of psi[.rc1] (the variance of the residual factor) must be finite and non-negative.",
           call. = FALSE)
  }
  .check_start(st, fm, link, nodes)       # also the default start: a failure is then named here, not later
  model_orig <- model; model <- fm        # until the solution is mapped back below
  ctrl <- utils::modifyList(list(eval.max = 3000, iter.max = 2000, rel.tol = 1e-10), control)
  t0 <- proc.time()[[3]]
  runs <- vector("list", starts)
  tol <- .mono_tol(cont_only, accuracy)
  runs[[1]] <- .mofia_optimize(model, link, nodes, st, ctrl, verbose, tol)
  failed <- rep(NA_character_, starts)                # why a random start was dropped
  for (r in seq_len(starts)[-1]) {
    if (verbose) message(sprintf("random start %d", r))
    # runs[r] <- list(...): a failed start keeps its (NULL) slot; runs[[r]] <- NULL would delete it
    runs[r] <- list(tryCatch({
      sr <- .perturb_start(st, model)
      why <- tryCatch({ .check_start(sr, model, link, nodes); NULL }, error = function(e) conditionMessage(e))
      if (!is.null(why)) stop(why)
      .mofia_optimize(model, link, nodes, sr, ctrl, verbose, tol)
    }, error = function(e) { failed[r] <<- conditionMessage(e); NULL }))
  }
  if (any(!is.na(failed)))
    message(sprintf("%d of %d random starts were dropped (see $starts): %s", sum(!is.na(failed)), starts - 1,
                    paste(unique(failed[!is.na(failed)]), collapse = "; ")))
  lls <- vapply(runs, function(r) if (is.null(r)) NA_real_ else r$loglik, 1)
  best <- which.max(lls); run <- runs[[best]]
  if (starts > 1 && lls[best] - lls[1] > 1e-3)
    message(sprintf("Random start %d reached a higher log-likelihood than the default start (+%.4f).", best, lls[best] - lls[1]))
  theta <- run$theta; adapt <- run$adapt; opt <- run$opt; outer <- run$outer; mono <- run$monotone; n_exact <- run$exact_outer
  incomplete <- run$incomplete; trials <- run$psi_trials      # residual correlation only (see .mofia_optimize)
  conflict <- run$bound_check; bound_fine <- NULL             # boundary checks of a solution at psi = 0 (below)

  # quadrature accuracy: at the estimates, compare the fitted rule with a finer one (.quad_check: the per-case
  # log-likelihoods may change by at most 'accuracy' summed in absolute value, and a rule halfway between must agree
  # too); if the check fails, refit with the finer rule, up to the cap for the number of dimensions (.nq_finer).
  # Beyond the cap there is no refit: the fit on the cap (or on a rule the user chose at or above it) is checked
  # against the next rule by evaluation only, and if that check fails the fit is not a verified maximum (below).
  # Models with only continuous items use exact adaptation and need no check.
  # With psi at its bound 0, the finer rule must also leave no ascent into psi > 0 (a coarse rule can get the sign of
  # the score at 0 wrong while its log-likelihood agrees), and no psi > 0 visited on the fitted rule may be higher with
  # the other parameters held ($bound_check of .mofia_optimize); otherwise the model is refitted with the finer rule
  # too, and if that is not possible the bound is reported as not verified.
  quad <- NULL; checks <- NULL; quad_failed <- NULL
  check_bound <- function(nodes_f, adapt_f, llf) {
    ok <- .bound_finer(theta, model, link, nodes_f, adapt_f)
    if (!ok) trials <<- rbind(trials, data.frame(nq = nodes_f$nq, outer = NA_integer_, action = "psi = 0: ascent with the finer rule",
                                                 psi = 0, loglik = llf))
    bound_fine <<- if (ok) NULL else c(nq, nodes_f$nq)
    ok
  }
  if (!is.null(accuracy) && !cont_only) {
    quad <- data.frame(nq = integer(0), logLik = numeric(0))
    repeat {                         # ends: nq rises with every refit, and there is no refit beyond the cap
      adapt <- .mofia_adapt(theta, model, link, nodes, adapt)
      nqf <- .nq_finer(nq, model$D); last <- nqf > .nq_cap(model$D)      # last: a check only, no refit
      nodes_f <- .mofia_nodes(nqf, model$D); adapt_f <- .mofia_adapt(theta, model, link, nodes_f, adapt)
      chk <- .quad_check(theta, model, link, nodes, adapt, nodes_f, adapt_f, accuracy)
      quad <- rbind(quad[quad$nq != nq, ], data.frame(nq = c(nq, nqf), logLik = c(chk$ll0, chk$llf)))
      checks <- rbind(checks, chk$row)
      bf <- check_bound(nodes_f, adapt_f, chk$llf)
      if (chk$ok && bf && is.null(conflict)) break
      if (last) {
        if (!chk$ok) quad_failed <- chk$row
        break
      }
      if (verbose) message(if (!chk$ok) sprintf("quadrature check: log-likelihood changes by %.3g (%.3g summed over the cases in absolute value) with %d nodes; refitting with %d",
                                                chk$llf - chk$ll0, chk$row$abs_change, nqf, nqf)
                           else sprintf("quadrature check: psi = 0 is not verified with %d nodes; refitting with %d", nq, nqf))
      nq <- nqf; nodes <- nodes_f
      run <- .mofia_optimize(model, link, nodes, theta, ctrl, verbose, tol, probe = conflict$psi)
      theta <- run$theta; adapt <- run$adapt; opt <- run$opt; outer <- outer + run$outer; mono <- rbind(mono, run$monotone)
      n_exact <- n_exact + run$exact_outer; incomplete <- run$incomplete; trials <- rbind(trials, run$psi_trials)
      conflict <- run$bound_check
    }
    rownames(quad) <- NULL; rownames(checks) <- NULL
  }
  if (!is.null(conflict))
    incomplete <- c(incomplete, sprintf(paste0("psi = %.3g, visited, is higher than psi = 0 by %.2g with the other parameters ",
                                               "held (%d nodes per factor)"), conflict$psi, conflict$gain, nq))
  if (!is.null(bound_fine))
    incomplete <- c(incomplete, sprintf("the score of psi at 0 shows ascent with %d nodes per factor, the finer rule that checks the fit with %d",
                                        bound_fine[2], bound_fine[1]))
  # back to the items' own units: the parameters (an affine map), and the log-likelihoods recorded on the way (they
  # differ by the Jacobian of the standardization). The adaptation is in the standardized factor coordinates of each
  # person's posterior, which the map leaves unchanged.
  model <- model_orig
  if (!is.null(sc)) {
    theta <- .from_std(theta, sc); lls <- lls + sc$ll_shift
    if (!is.null(quad)) quad$logLik <- quad$logLik + sc$ll_shift
    if (!is.null(trials)) trials$loglik <- trials$loglik + sc$ll_shift
    if (!is.null(mono)) for (v in c("loglik_start", "loglik_end", "loglik")) mono[[v]] <- mono[[v]] + sc$ll_shift
  }
  adapt <- .mofia_adapt(theta, model, link, nodes, adapt)
  if (!isTRUE(attr(adapt, "converged")))
    warning(sprintf(paste0("The adaptive quadrature did not settle at the solution (%s); the log-likelihood may be ",
                           "inaccurate (very concentrated posteriors, e.g. near-deterministic items), so the fit is not ",
                           "a verified maximum."), .adapt_unsettled_text(adapt) %||% "it did not settle"), call. = FALSE)
  ll <- .mofia_ll(theta, model, link, nodes, scores = TRUE, adapt = adapt)
  if (!is.finite(ll)) .estimation_error("Estimation failed: the log-likelihood is not finite at the solution.")
  if (cont_only) .check_closed_form(as.numeric(ll), theta, model)
  g <- colSums(attr(ll, "scores"))
  fixed <- .psi_at_bound(theta, model)      # psi = 0 is a bound: held fixed, and no ascent may be left into psi > 0
  kkt <- .bound_ok(theta, model, link, nodes, adapt, g)
  # the gradient criterion (used with compute_se = FALSE) in the units the optimizer worked in, so that it does not
  # depend on the units of continuous items
  g_opt <- if (is.null(sc)) g else g * unname(sc$J)            # both in the order of model$par
  fit <- list(coefficients = theta, loglik = as.numeric(ll), npar = length(theta), nobs = model$N,
              gradient = g, max_abs_grad = max(abs(g[!fixed])), converged = max(abs(g_opt[!fixed])) < 1e-3 && kkt,
              at_bound = names(theta)[fixed],
              newton_decrement = NA_real_, optimizer = c(list(convergence = opt$convergence, message = opt$message,
              iterations = opt$iterations, outer_iterations = outer), if (!is.null(mono)) list(monotone = mono),
              if (n_exact > 0) list(exact_outer = n_exact), if (!is.null(trials)) list(psi_trials = trials),
              if (!is.null(incomplete)) list(incomplete = incomplete)),
              link = link, nq = nq, quadrature = quad, quadrature_checks = checks, adapt = adapt,
              time = unname(proc.time()[[3]] - t0), threads = thr,
              starts = if (starts > 1) data.frame(start = seq_len(starts), logLik = lls, dropped = failed) else NULL,
              model = model, call = call)
  class(fit) <- "mofia"
  # a continuous member of the residual pair whose total residual variance is (nearly) 0, for all cases or where a joint
  # step of psi and T improves the fit: refit from interior starting values and keep the higher fit (see .pair_suspect,
  # .pair_restart; code review of 15 Dec 2026, F1, and re-review, R1). Otherwise, a fit from a supplied start whose
  # residual correlation ends at or near 0 is compared once with a fit from the default start (.pair_near_zero; second
  # re-review, S1); default calls are not (the refits above already include the default start for a supplied start).
  in_restart <- isTRUE(.mofia_state$in_pair_restart)
  sus <- if (in_restart) NULL else .pair_suspect(fit)
  near0 <- !in_restart && !isTRUE(sus$suspect) && !is.null(start) && .pair_near_zero(fit, sus)
  if (isTRUE(sus$suspect) || near0) {
    alt <- .pair_restart(fit, model, link, start, list(nq = nq_arg, compute_se = compute_se, control = control,
                                                       verbose = verbose, threads = threads, accuracy = accuracy), sus,
                         orig_failed = if (!is.null(quad_failed)) "quadrature check failed at the cap"
                                       else if (!is.null(incomplete)) "optimization of psi unfinished",
                         default_only = near0)
    if (!is.null(alt$fit)) return(alt$fit)
    fit$optimizer$pair_restart <- alt$tried
  }
  fit$extreme_estimates <- .extreme_estimates(fit)     # before .mofia_se(), whose saddle message refers to it
  if (compute_se) {
    # a residual variance near 0 in a supported model is resolved with the likelihood at the boundary (R/boundary.R);
    # the warnings of the first fit are kept back until it is known which fit is reported
    # (a fit that ends not converged or not "ok" is checked from a wider trigger, .hw_trigger_unfinished: an interior
    # maximum close to the boundary can stop the optimizer there, audit S11)
    resolvable <- !isTRUE(.mofia_state$in_boundary) && .boundary_supported(model) &&
      !is.null(.boundary_candidates(fit$coefficients, model, .hw_trigger_unfinished))
    se_w <- character(0)
    fit <- withCallingHandlers(.mofia_se(fit, polish = TRUE), warning = function(w) {
      if (!resolvable) return()
      se_w <<- c(se_w, conditionMessage(w)); invokeRestart("muffleWarning") })
    trig <- if (isTRUE(fit$converged) && identical(fit$status, "ok")) .hw_trigger else .hw_trigger_unfinished
    if (resolvable && is.null(.boundary_candidates(fit$coefficients, model, trig))) {
      for (w in se_w) warning(w, call. = FALSE); resolvable <- FALSE
    }
    if (resolvable) {
      res <- .heywood_resolve(fit, list(link = link, accuracy = accuracy, control = control, threads = threads), trig)
      outcome <- attr(res, "outcome") %||% "unverified"; attr(res, "outcome") <- NULL
      if (identical(outcome, "unverified")) for (w in se_w) warning(w, call. = FALSE)
      if (identical(outcome, "interior"))                  # the notes below are given for the refit as for any fit
        for (w in attr(res, "warnings"))
          if (!grepl("^(Extreme estimates|Separation|Large threshold shift|The model may not have converged)", w))
            warning(w, call. = FALSE)
      attr(res, "warnings") <- NULL
      if (identical(outcome, "boundary"))
        warning(sprintf(paste0("Heywood case: the residual variance of %s is 0 at the maximum (a boundary, verified by ",
                               "the likelihood at 0): %s %s no standard error, test or interval, and the other standard ",
                               "errors are conditional on the boundary. The data may support no residual variance for ",
                               "the item (in that group), or the model may be misspecified."),
                        paste(.heywood_label(res), collapse = ", "),
                        paste(res$heywood_parameters$parameter, collapse = ", "),
                        if (nrow(res$heywood_parameters) == 1) "has" else "have"), call. = FALSE)
      # the warnings of the first fit were kept back: the boundary fit's own count of free parameters decides
      if (identical(outcome, "boundary")) .cluster_warning(model, res$npar_free)
      fit <- res
    }
  }
  # from the final estimates: Newton polishing (.mofia_se) or a boundary refit can move them across a threshold of
  # .extreme_estimates() (code review of 15 Dec 2026, F4); computed before .mofia_se() too, whose saddle message uses it
  fit$extreme_estimates <- .extreme_estimates(fit)
  if (!is.null(fit$extreme_estimates) && length(fit$heywood)) {   # a Heywood case has its own note
    ee <- fit$extreme_estimates[!fit$extreme_estimates$parameters %in% .heywood_pars(fit), , drop = FALSE]
    fit$extreme_estimates <- if (nrow(ee)) ee else NULL
  }
  if (!is.null(incomplete)) {          # the optimization of psi did not finish: not a verified maximum
    fit$converged <- FALSE
    warning(sprintf(paste0("The optimization of the residual correlation did not finish (%s); the estimates are not a ",
                           "verified maximum. Try other starting values (starts > 1) or more quadrature nodes."),
                    paste(incomplete, collapse = "; ")), call. = FALSE)
  }
  quad_only <- FALSE                   # the failed quadrature check is the fit's only defect
  if (!is.null(quad_failed)) {         # the quadrature check failed where no finer rule may be fitted
    quad_only <- isTRUE(fit$converged); fit$converged <- FALSE; fit$quadrature_failed <- TRUE
    warning(.quad_failed_message(quad_failed, accuracy), call. = FALSE)
  }
  # the adaptive quadrature at the reported estimates did not settle (warned above): the log-likelihood and its
  # derivatives may be inaccurate, so the fit is not a verified maximum (statistical audit, A4)
  if (isFALSE(attr(fit$adapt, "converged"))) { fit$converged <- FALSE; fit$adapt_unsettled <- TRUE }
  # a continuous pair member still at T = 0 for all cases (F1), or for some cases where the joint probe still gains
  # (R1), after the refits above: not a verified maximum, also not as a boundary at psi = 0
  ph <- .pair_heywood(fit); fs <- .pair_suspect(fit)
  if (isTRUE(fs$probe$gain > .pair_probe_tol)) ph <- union(ph, names(fs$tiny))
  if (length(ph)) {
    fit$converged <- FALSE; fit$pair_heywood <- ph
    if (isTRUE(fs$probe$gain > .pair_probe_tol)) fit$pair_probe_gain <- fs$probe$gain
    warning(sprintf(paste0("The residual variance of %s, a member of the residual pair, is practically 0%s. Its loading on ",
                           "the residual factor, s sqrt(T / (v + psi)), is then practically 0 too, so the fit can stop ",
                           "where the log-likelihood still rises with T and psi together%s: the fit is not a verified ",
                           "maximum (converged = FALSE; see ?mofia_rescor), and likelihood-ratio tests are not ",
                           "available.%s"),
                    paste(sprintf("'%s'", ph), collapse = ", "),
                    if (length(fs$tiny) && !length(.pair_heywood(fit))) " for some cases" else "",
                    if (isTRUE(fs$probe$gain > .pair_probe_tol))
                      sprintf(" (a small joint step raises it by %.3g)", fs$probe$gain) else "",
                    if (!is.null(fit$optimizer$pair_restart))
                      paste0(" Refits from interior starting values (see $optimizer$pair_restart) did not reach a higher ",
                             "log-likelihood; the data may support no residual variance for the item, or no residual ",
                             "correlation in the declared direction.")
                    else if (in_restart) " Refitting from interior starting values was not attempted within a refit."
                    else ""), call. = FALSE)   # no refit ran, and this fit is none (second re-review, S5)
  }
  if (!is.null(model$rescor)) fit$rescor <- .rescor_result(fit)
  sep <- model$separation                              # established by the data (see mofia_model())
  if (!is.null(sep)) {
    fit$separation <- sep
    div <- sep$parameters[sep$role == "diverges"]; uninf <- sep$parameters[sep$role == "not_informed"]
    by_item <- unique(sep[, c("item", "evidence")])
    warning(sprintf(paste0("Separation: %s. %s%s Their estimates and standard errors are not meaningful, Wald tests ",
                           "that include them are refused, and likelihood-ratio and score tests involving the fit are ",
                           "not available. Remove that moderation, or combine groups or categories."),
                    paste(sprintf("item '%s' (%s)", by_item$item, by_item$evidence), collapse = "; "),
                    if (length(div)) sprintf("No finite estimate (they diverge): %s.", paste(div, collapse = ", ")) else "",
                    if (length(uninf)) sprintf(" Not informed by the data (the separated group was their only source): %s.",
                                               paste(uninf, collapse = ", ")) else ""),
            call. = FALSE)
  }
  # a group's factor variance practically 0 in a fit that is not a verified maximum (audit S17; named only)
  if (!isTRUE(fit$converged) || !identical(fit$status %||% "ok", "ok")) {
    zf <- .zero_factor_variance(fit)
    if (!is.null(zf)) {
      zf <- zf[!zf$parameters %in% fit$extreme_estimates$parameters, , drop = FALSE]
      if (nrow(zf)) fit$extreme_estimates <- rbind(fit$extreme_estimates, zf)
    }
  }
  if (!is.null(fit$extreme_estimates)) {
    ee <- fit$extreme_estimates
    warning(sprintf(paste0("Extreme estimates: %s. Such an estimate may diverge (the likelihood may have no finite ",
                           "maximum), and its standard error and tests may not be valid; %s Check the data where the ",
                           "estimate is extreme (e.g. an item that a group answers in one category only)."),
                    paste(vapply(split(ee$parameters, factor(ee$description, unique(ee$description))), function(p)
                      paste0(ee$description[match(p[1], ee$parameters)], " (", paste(p, collapse = ", "), ")"), ""),
                      collapse = "; "),
                    if ("residual_correlation" %in% ee$kind) .rescor_retry_advice(model, link)
                    else if (.pair_member_extreme(ee, model)) .pair_member_advice
                    else "other starting values are unlikely to help."), call. = FALSE)
  }
  if (any(model$par$block == "gap"))
    fit$spacing_range <- .spacing_range(fit$coefficients, model)
  big <- .large_shift(fit)
  if (!is.null(big)) {
    fit$large_shift <- big
    warning(sprintf(paste0("Large threshold shift: %s, so the response probabilities are practically 0 or 1 at some ",
                           "moderator values. If the responses are separated there, the estimate diverges (no finite ",
                           "maximum) and tests of it are not valid; check the item's responses across the moderator."),
                    paste(vapply(split(big, factor(big$item, unique(big$item))), function(b)
                      sprintf("'%s' spans %.1f %s units over the cases that answered it (%s)", b$item[1], b$span[1],
                              fit$link, paste(b$parameters, collapse = ", ")), ""), collapse = "; ")), call. = FALSE)
  }
  # (not for a fit whose only defect is a failed quadrature check: other starts or iterations cannot help there)
  if (is.null(incomplete) && !quad_only && !isTRUE(fit$converged) && identical(fit$status %||% "ok", "ok"))
    warning("The model may not have converged (max |gradient| = ", signif(fit$max_abs_grad, 3),
            if (is.finite(fit$newton_decrement)) paste0(", Newton decrement = ", signif(fit$newton_decrement, 3)), ").",
            if (!is.null(fit$extreme_estimates) || !is.null(fit$separation))
              " Some estimates diverge or are extreme (see above), which can keep the optimizer from converging."
            else paste0(" Other starting values (starts > 1) or more optimizer iterations (control = list(iter.max = ",
                        "1000, eval.max = 2000)) may help."),
            call. = FALSE)
  fit
}

# The quadrature accuracy check of a fit (theta on 'nodes'): the log-likelihood at theta with the finer rule
# 'nodes_f' (each rule adapted at theta). The rule passes when the per-case log-likelihoods change by at most 'accuracy'
# summed over the cases in absolute value (so that changes of opposite sign cannot cancel, as they did in the
# quadrature reviews of 12 Dec 2026) and, for a rule that passes that, the total on the rule halfway between the two
# agrees with the fitted rule's within 'accuracy' too (an error that the two rules share). The halfway rule is
# evaluated only for a rule that would pass. Returns the two totals, the decision and one row of $quadrature_checks.
.quad_check <- function(theta, model, link, nodes, adapt, nodes_f, adapt_f, accuracy) {
  l0 <- .mofia_ll(theta, model, link, nodes, per_person = TRUE, adapt = adapt)
  lf <- .mofia_ll(theta, model, link, nodes_f, per_person = TRUE, adapt = adapt_f)
  ll0 <- sum(l0); llf <- sum(lf)                # -Inf when the likelihood cannot be evaluated
  S <- if (length(l0) == model$N && length(lf) == model$N) sum(abs(lf - l0)) else NA_real_
  ok <- is.finite(ll0) && is.finite(llf) && is.finite(S) && S <= accuracy
  nqm <- NA_integer_; dm <- NA_real_
  if (ok) {
    nqm <- as.integer(floor((nodes$nq + nodes_f$nq) / 2))
    if (nqm > nodes$nq && nqm < nodes_f$nq) {
      nodes_m <- .mofia_nodes(nqm, model$D); adapt_m <- .mofia_adapt(theta, model, link, nodes_m, adapt)
      dm <- as.numeric(.mofia_ll(theta, model, link, nodes_m, adapt = adapt_m)) - ll0
      ok <- is.finite(dm) && abs(dm) <= accuracy
    } else nqm <- NA_integer_
  }
  list(ll0 = ll0, llf = llf, ok = ok,
       row = data.frame(nq = as.integer(nodes$nq), nq_finer = as.integer(nodes_f$nq), change = llf - ll0, abs_change = S,
                        nq_mid = nqm, change_mid = dm, passed = ok))
}

# the warning of a quadrature check that failed where no finer rule may be fitted (a row of $quadrature_checks)
.quad_failed_message <- function(r, accuracy) {
  what <- if (!is.finite(r$change)) sprintf("the log-likelihood is not finite with %d or %d nodes per factor", r$nq, r$nq_finer)
          else sprintf(paste0("at the estimates, %d instead of %d nodes per factor change the log-likelihood by %.3g in ",
                              "total and by %.3g summed over the cases in absolute value%s"),
                       r$nq_finer, r$nq, r$change, r$abs_change,
                       if (is.finite(r$change_mid)) sprintf(", and %d nodes change it by %.3g", r$nq_mid, r$change_mid) else "")
  sprintf(paste0("The quadrature check failed at its limit: %s (accuracy = %g). The estimates are therefore not a ",
                 "verified maximum, and tests and comparisons that need one are not available. A larger nq (e.g. ",
                 "nq = %d) or a larger accuracy resolves this; very discriminating items can need many nodes."),
          what, accuracy, r$nq_finer)
}

# A large fitted threshold shift: a categorical item whose moderated threshold shift spans more than 15 logit units
# (9 probit units) over the cases that answered it, so that its response probabilities are practically 0 or 1 for
# some moderator values. That can be a diverging estimate (separation along a moderator, also a continuous one) or a
# large finite effect; a fitted value cannot tell which, so this is reported as a note, not as separation. Effects
# already known to diverge from the data (.separation_flags) are not repeated. One row per parameter; NULL if none.
.large_shift <- function(fit) {
  m <- fit$model; pr <- .unpack(fit$coefficients, m); lim <- if (fit$link == "logit") 15 else 9; out <- NULL
  known <- m$separation$parameters %||% character(0)
  for (j in which(!m$cont)) {
    tq <- which(m$threshold_mod[j, ]); o <- !is.na(m$Y[, j]); if (sum(o) < 2) next
    if (any(m$par$block == "gap" & m$par$item %in% j)) {
      X <- m$X[o, , drop = FALSE]
      Tj <- .item_cutpoints(fit$coefficients, m, j, X) - drop(X %*% pr$B[j, ])
      r <- max(apply(Tj, 2, function(x) diff(range(x))))
      par <- setdiff(m$par$name[m$par$block %in% c("beta", "gap") & m$par$item %in% j], known)
      if (r > lim && length(par))
        out <- rbind(out, data.frame(item = m$items[j], span = r, parameters = par, stringsAsFactors = FALSE))
      next
    }
    if (!length(tq)) next
    Xo <- m$X[o, tq, drop = FALSE]
    r <- diff(range(drop(Xo %*% pr$B[j, tq]))); if (r <= lim) next
    own <- abs(pr$B[j, tq]) * apply(Xo, 2, function(x) diff(range(x)))
    q <- if (any(own > lim)) tq[own > lim] else tq
    k <- which(m$par$block == "beta" & m$par$item == j & m$par$mod %in% q)
    par <- setdiff(m$par$name[k], known); if (!length(par)) next
    out <- rbind(out, data.frame(item = m$items[j], span = r, parameters = par, stringsAsFactors = FALSE))
  }
  out
}

# Extreme fitted estimates that may be diverging (a maximum at infinity that the optimizer only approaches): a
# categorical item that is practically a step function of a factor for some cases (its loading times the factor's SD
# above 15 logit / 9 probit units, the cut-offs of .large_shift); a factor variance or a residual variance that varies by
# more than a factor of e^10 across the cases; a factor correlation above 0.999 in absolute value for some case. A fitted
# value cannot tell a diverging estimate from a large finite one, so these are notes and inference is kept; they replace
# the advice to try other starting values, which cannot help if the estimate diverges. Parameters with separation are
# not repeated. NULL if there is none; otherwise one row per parameter: kind ("steep_loading", "variance_ratio",
# "correlation"), description (of the finding, shared by its parameters), parameters.
.extreme_estimates <- function(fit) {
  m <- fit$model; pt <- m$par; X <- m$X
  pr <- tryCatch(.unpack(fit$coefficients, m), error = function(e) NULL); if (is.null(pr)) return(NULL)
  st <- tryCatch(.structural(pr, m), error = function(e) NULL); if (is.null(st$s)) return(NULL)
  known <- m$separation$parameters %||% character(0); rcf <- m$rescor$factor %||% 0L; out <- NULL
  add <- function(kind, desc, pars) {
    pars <- setdiff(pars, known)
    if (length(pars)) out <<- rbind(out, data.frame(kind = kind, description = desc, parameters = pars,
                                                    stringsAsFactors = FALSE))
  }
  lim <- if (identical(fit$link, "probit")) 9 else 15
  for (j in which(!m$cont)) {
    o <- !is.na(m$Y[, j]); if (!any(o)) next
    if (any(pt$block == "gap" & pt$item %in% j)) {
      cut <- .item_cutpoints(fit$coefficients, m, j)
      b <- cut[, -1L, drop = FALSE] - cut[, -ncol(cut), drop = FALSE]
      for (k in which(apply(b, 2, min) < 1e-5) + 1L)
        add("narrow_gap", sprintf("item '%s' has a fitted gap before threshold %d as small as %.2g %s units",
                                 m$items[j], k, min(b[, k - 1L]), fit$link),
            pt$name[pt$item %in% j & ((pt$block == "gap" & pt$k %in% k) |
                                    (pt$block == "tau" & pt$k %in% c(k - 1L, k)))])
    }
    for (d in setdiff(which(m$loadings[j, ]), rcf)) {
      slope <- max(abs(pr$L0[j, d] + drop(X %*% pr$L1[j, d, ]))[o] * st$s[o, d])
      if (is.finite(slope) && slope > lim)
        add("steep_loading", sprintf(paste0("item '%s' is practically a step function of factor '%s' for some cases ",
                                            "(loading times factor SD up to %.0f %s units)"),
                                     m$items[j], m$factors[d], slope, fit$link),
            pt$name[pt$item %in% j & pt$factor %in% d & pt$block %in% c("lambda0", "lambda1")])
    }
  }
  for (d in setdiff(seq_len(m$D), rcf)) {
    r <- diff(range(2 * log(st$s[, d])))
    if (is.finite(r) && r > 10)
      add("variance_ratio", sprintf("the variance of factor '%s' varies by a factor of %.2g across the cases",
                                    m$factors[d], exp(r)), pt$name[pt$block == "delta" & pt$factor %in% d])
  }
  for (j in which(m$cont)) {
    o <- !is.na(m$Y[, j]); if (!any(o)) next
    r <- diff(range((pr$Om0[j] + drop(X %*% pr$Om[j, ]))[o]))
    if (is.finite(r) && r > 10)
      add("variance_ratio", sprintf("the residual variance of item '%s' varies by a factor of %.2g across the cases",
                                    m$items[j], exp(r)), pt$name[pt$block == "omega" & pt$item %in% j])
  }
  if (m$D >= 2 && !is.null(st$rho)) for (p in seq_len(nrow(m$pairs))) {
    if (any(m$pairs[p, ] == rcf)) next
    r <- max(abs(st$rho[, p]))
    if (is.finite(r) && r > 0.999)
      add("correlation", sprintf("the correlation of factors '%s' and '%s' reaches %.4f", m$factors[m$pairs[p, 1]],
                                 m$factors[m$pairs[p, 2]], r), pt$name[pt$block %in% c("r0", "r1") & pt$pair %in% p])
  }
  # a residual correlation near its limit: rho = s psi / (v + psi) above .99 in absolute value (psi above 99 v). The
  # likelihood is then nearly flat in psi, and the maximum may lie at |rho| -> 1 or the fit may not have reached it.
  if (!is.null(m$rescor)) {
    k <- which(pt$block == "psi"); psi <- unname(fit$coefficients[k])
    v <- tryCatch(.rescor_v(m, fit$link), error = function(e) NA_real_)
    if (length(k) == 1 && is.finite(psi) && is.finite(v) && psi / (v + psi) > 0.99)
      add("residual_correlation", sprintf("the residual correlation of items '%s' and '%s' reaches %.4f",
                                          m$rescor$items[1], m$rescor$items[2], m$rescor$sign * psi / (v + psi)),
          pt$name[k])
  }
  out
}

# A factor whose variance, moderated by a two-valued column, is practically 0 in one group: below 1e-2 of the other
# group's (largest within the group against the smallest in the other). The maximum may then be at the boundary (a
# variance of 0), which MoFIA does not decide for factor variances (audit S17); named in $extreme_estimates (kind
# "zero_factor_variance") when the fit is not a verified maximum. NULL if there is none.
.zero_factor_variance <- function(fit) {
  m <- fit$model; pt <- m$par; out <- NULL
  pr <- tryCatch(.unpack(fit$coefficients, m), error = function(e) NULL); if (is.null(pr)) return(NULL)
  st <- tryCatch(.structural(pr, m), error = function(e) NULL); if (is.null(st$s)) return(NULL)
  rcf <- m$rescor$factor %||% 0L
  for (d in setdiff(seq_len(m$D), rcf)) {
    k <- which(pt$block == "delta" & pt$factor %in% d)
    for (q in unique(pt$mod[k])) {
      vals <- sort(unique(m$X[, q])); if (length(vals) != 2) next
      v2 <- st$s[, d]^2
      for (a in 1:2) {
        ga <- m$X[, q] == vals[a]; gb <- !ga
        if (max(v2[ga]) < 1e-2 * min(v2[gb]))
          out <- rbind(out, data.frame(kind = "zero_factor_variance",
            description = sprintf(paste0("the variance of factor '%s' is practically 0 in group %s = %s (%.2g of the ",
                                         "other group's; possibly a maximum at the boundary, not decided)"),
                                  m$factors[d], m$moderators[q], format(vals[a]), max(v2[ga]) / min(v2[gb])),
            parameters = pt$name[k[pt$mod[k] %in% q]], stringsAsFactors = FALSE))
      }
    }
  }
  out
}

# threads requested (option mofia.threads / argument threads) and threads the build
# can use: without OpenMP support the likelihood is computed serially, which is said
# rather than silently ignoring the request
.thread_use <- function() {
  req <- .mofia_threads(); omp <- mofia_openmp_threads()
  if (req > 1 && omp < 1)
    message(sprintf("This build of MoFIA has no OpenMP support: %d threads were requested, the likelihood is computed serially.", req))
  c(requested = req, openmp = omp, used = if (omp < 1) 1L else req)
}

# Tolerance of the monotone outer loop (log-likelihood units), see .mofia_optimize(): with
# only continuous items the re-adapted log-likelihood is exact up to rounding; otherwise it
# carries quadrature error, and a fall within the quadrature's own tolerance ('accuracy' of
# mofia(), by default 0.005) is not evidence that the optimizer followed that error.
.mono_tol <- function(cont_only, accuracy) if (cont_only) 1e-6 else if (is.null(accuracy)) 0.005 else accuracy

# One optimization run from a given start. Each outer iteration adapts the quadrature at
# the current point and runs nlminb with that adaptation held fixed. Away from the point
# where it was adapted the fixed rule is no longer exact, and the optimizer can follow its
# error instead of the likelihood (e.g. a residual variance collapsing towards zero, which
# a fixed rule rewards). The outer loop is therefore monotone in the re-adapted
# log-likelihood: if it is lower at the end of an outer iteration than at its start (by more
# than 'tol', see .mono_tol), the step of that iteration is halved, up to 10 times, until it is not.
# If no halving is acceptable, the iteration is undone and retried from its start with a tenth
# of nlminb's iteration budget (staying nearer to where the rule was adapted), down to 2
# iterations; after that the loop stops. Each such action is a row of $monotone (NULL if
# there was none).
#
# With only continuous items, the fixed rule is fragile once the loop has had to act, and when
# some person's posterior is concentrated (a residual variance near zero): a small step then
# moves the posterior by many of its standard deviations, and the fixed rule rewards a
# collapsing residual variance. In those outer iterations the adaptation, the exact posterior,
# is recomputed at every evaluation, so that nlminb maximizes the exact log-likelihood;
# $exact_outer counts them. Without either, the iterations, the stopping rule and the result
# are those of the plain loop.
#
# With a residual correlation, psi (>= 0) is either free or held at its bound 0. A free psi is kept above a quarter
# of the value the run's rule was adapted at, and never below .psi_tiny (1e-10, above the score switch 1e-12): the
# rule, shifted and correlated in the residual coordinate, is then only evaluated where the likelihood is smooth in
# psi, and the score (d l / d s) / (2 s) is the exact derivative of the objective (a frozen asymmetric rule near
# psi = 0 would add a sqrt(psi) term). When a run ends with psi at that temporary floor, the bound is tried: psi is
# set to 0 and the other parameters are fitted with it held there (the model without the pair), where the rule is
# exactly symmetric in the residual coordinate (.adapt_rc_prior) and the score of psi at 0 is exact. Once they
# settle, the bound is compared with the free point it was tried from: if it is lower (by more than 1e-6, the gain
# tolerance of the convergence check), the loop returns to that point; otherwise it is the solution if no ascent
# into psi > 0 is left (.psi_kkt), and if there is ascent psi leaves the bound with a Newton step (halved until it
# does not lower the log-likelihood by more than 'tol'). The comparison is with the point the trial started from,
# whose other parameters it re-fits; earlier iterates may be higher jointly, by up to 'tol' per accepted step, as in
# any fit (the solution is a fixed point of the adapted rule). Whenever psi = 0 is returned without an incomplete
# reason (settled, or at the iteration limit or after an undone iteration), every psi > 0 accepted on this rule (and
# 'probe') is evaluated with the other parameters held at the zero's; a higher one (by more than
# 1e-6) is returned in $bound_check, and mofia() then refits with a finer rule or reports the bound as not verified
# (the score at 0 is that of the prior rule, and a coarse rule can miss ascent that the re-adapted likelihood shows).
# After a trial was rejected or left, psi stays free; a floor reached again
# lowers the floor, and only at the absolute floor .psi_tiny is the bound tried once more; if psi reaches it again,
# the maximum lies between 0 and .psi_tiny, and the higher of psi = .psi_tiny and the last settled psi = 0 is kept.
# A run that ends at a floor never stops the loop.
# The loop is monotone (as above) in its accepted steps; a trial of the bound may lower the re-adapted
# log-likelihood until it is resolved. Every way out of the loop (its stopping rule, the iteration limit, an
# iteration that cannot be improved or undone) first resolves an unfinished trial by keeping the higher of the two
# points; the point, its adaptation, its log-likelihood, its nlminb result and whether it is at a floor move together.
# If the loop ends with a trial unfinished, psi at a floor (also a start at .psi_tiny that no iteration could move),
# the maximum between 0 and .psi_tiny, or ascent at 0 that no step can follow, $incomplete says why, and mofia()
# reports the fit as not converged. Transitions are recorded in $psi_trials. For a fit with a pair, $loglik and
# $adapt belong to the returned point (re-adapted there).
.mofia_optimize <- function(model, link, nodes, start, ctrl, verbose, tol, probe = NULL) {
  raw <- .to_raw(start, model); ll_prev <- -Inf; mono <- NULL; opt_ok <- NULL; ctrl_run <- ctrl; n_exact <- 0L
  rc <- !is.null(model$rescor); kp <- which(model$par$block == "psi")
  # residual correlation (see above): the pending trial's free point, the last point where the other parameters
  # settled with psi = 0, whether a trial was rejected or left, whether the current free point is at the floor of
  # its run, whether the loop stopped by its own rule, the transitions
  tried <- NULL; zero <- NULL; tried_from <- Inf; left <- FALSE; retried <- FALSE; at_floor <- FALSE; settled <- FALSE
  trials <- NULL; unresolved <- FALSE; no_step <- FALSE
  visited <- numeric(0); bound_check <- NULL      # values of psi > 0 accepted on this rule; a higher one at psi = 0
  note <- function(outer, action, r, l)
    trials <<- rbind(trials, data.frame(nq = nodes$nq, outer = outer, action = action, psi = unname(r[kp]), loglik = l))
  if (rc && raw[kp] < .psi_tiny) raw[kp] <- 0
  ad_next <- .mofia_adapt(.to_nat(raw, model), model, link, nodes, NULL)
  ll_start <- as.numeric(.mofia_ll(.to_nat(raw, model), model, link, nodes, adapt = ad_next))
  # what an undone first outer iteration leaves: the start, and no nlminb run (not the discarded run's diagnostics)
  opt_ok <- list(par = raw, objective = -ll_start, convergence = NA_integer_, iterations = 0L,
                 message = "no optimizer run was kept: the first outer iteration was undone")
  if (rc && raw[kp] > 0) visited <- raw[kp]
  for (outer in seq_len(20)) {
    adapt <- ad_next
    exact <- all(model$cont) && (!is.null(mono) || .concentrated(adapt, model$D)); n_exact <- n_exact + exact
    # objective and gradient share one likelihood evaluation
    cache <- new.env(); cache$r <- NULL
    eval_at <- function(r) {
      if (is.null(cache$r) || !identical(r, cache$r)) {
        ll <- .mofia_ll(.to_nat(r, model), model, link, nodes, scores = TRUE,
                        adapt = if (exact) .mofia_adapt(.to_nat(r, model), model, link, nodes, adapt) else adapt)
        cache$r <- r; cache$v <- as.numeric(ll)
        cache$g <- if (is.finite(ll)) -.grad_raw(r, colSums(attr(ll, "scores")), model) else rep(0, length(r))
      }
      cache
    }
    fn <- function(r) { v <- -eval_at(r)$v; if (!is.finite(v)) 1e100 else v }
    gr <- function(r) eval_at(r)$g
    lo <- rep(-Inf, length(raw)); up <- rep(Inf, length(raw))
    if (rc) {
      if (raw[kp] <= 0) lo[kp] <- up[kp] <- 0       # held at the bound: the model without the pair
      else lo[kp] <- max(raw[kp] / 4, .psi_tiny)    # free: a quarter of the value the rule was adapted at
    }
    opt <- stats::nlminb(raw, fn, gr, control = ctrl_run, lower = lo, upper = up)
    # re-adapted at the end point (also the adaptation the next iteration starts from)
    ad_next <- .mofia_adapt(.to_nat(opt$par, model), model, link, nodes, adapt)
    ll_end <- as.numeric(.mofia_ll(.to_nat(opt$par, model), model, link, nodes, adapt = ad_next))
    if (!isTRUE(ll_end >= ll_start - tol)) {
      step <- opt$par - raw; h <- 0L; ok <- FALSE
      while (!ok && h < 10L) {
        h <- h + 1L; r <- raw + step / 2^h
        a <- .mofia_adapt(.to_nat(r, model), model, link, nodes, adapt)
        l <- as.numeric(.mofia_ll(.to_nat(r, model), model, link, nodes, adapt = a))
        ok <- isTRUE(l >= ll_start - tol)
      }
      mono <- rbind(mono, data.frame(nq = nodes$nq, outer = outer, iter_max = ctrl_run$iter.max, loglik_start = ll_start,
                                     loglik_end = ll_end, halvings = if (ok) h else NA_integer_, loglik = if (ok) l else ll_start))
      if (verbose) message(sprintf("outer %d: re-adapted logLik fell from %.6f to %.6f; %s", outer, ll_start, ll_end,
                                   if (ok) sprintf("step halved %d time(s)", h) else "iteration undone"))
      if (!ok) {                                       # undone: keep raw and its adaptation
        if (!is.null(opt_ok)) opt <- opt_ok
        ad_next <- adapt
        # a free psi kept at the lower bound of the run that could not move it (e.g. a start at .psi_tiny) is at a floor
        if (rc && raw[kp] > 0 && raw[kp] <= lo[kp] * (1 + 1e-6)) at_floor <- TRUE
        if (ctrl_run$iter.max <= 2) break
        ctrl_run$iter.max <- max(2, ctrl_run$iter.max %/% 10); ll_prev <- -Inf; next
      }
      opt$par <- r; opt$objective <- -l; ad_next <- a; ll_end <- l
    }
    raw <- opt$par; ll_start <- ll_end; opt_ok <- opt
    if (verbose) message(sprintf("outer %d: logLik %.6f (%d iterations)", outer, -opt$objective, opt$iterations))
    if (rc) {
      if (raw[kp] > 0) visited <- c(visited, raw[kp])
      at_floor <- raw[kp] > 0 && raw[kp] <= lo[kp] * (1 + 1e-6)
      if (at_floor) {
        absolute <- lo[kp] <= .psi_tiny * (1 + 1e-6)
        if (!left || (absolute && !retried && tried_from > .psi_tiny * (1 + 1e-6))) {
          # psi was pushed down to its temporary floor: try the bound, i.e. fit the other parameters with psi = 0
          if (left) retried <- TRUE
          tried <- list(raw = raw, adapt = ad_next, ll = ll_start, opt = opt); tried_from <- raw[kp]
          note(outer, "floor; try psi = 0", raw, ll_start)
          raw[kp] <- 0; ll_prev <- -Inf
          ad_next <- .mofia_adapt(.to_nat(raw, model), model, link, nodes, ad_next)
          ll_start <- as.numeric(.mofia_ll(.to_nat(raw, model), model, link, nodes, adapt = ad_next))
          if (verbose) message(sprintf("outer %d: psi at its temporary floor; trying psi = 0 (logLik %.6f)", outer, ll_start))
          next
        }
        if (absolute) { unresolved <- TRUE; break }   # between 0 and .psi_tiny, not resolved (reported below)
        ll_prev <- -Inf; next                    # a temporary floor is not a solution: continue below it
      }
      if (raw[kp] <= 0 && abs(-opt$objective - ll_prev) < 1e-8) {
        # the other parameters have settled with psi = 0
        zero <- list(raw = raw, adapt = ad_next, ll = ll_start, opt = opt)
        if (!is.null(tried) && ll_start < tried$ll - 1e-6) {
          # lower than the free point the bound was tried from: return there and keep psi free
          note(outer, "psi = 0 lower; return", raw, ll_start)
          raw <- tried$raw; ad_next <- tried$adapt; ll_start <- tried$ll; opt <- opt_ok <- tried$opt; tried <- NULL
          left <- TRUE; at_floor <- TRUE; ll_prev <- -Inf
          if (verbose) message(sprintf("outer %d: psi = 0 is lower; psi stays free", outer))
          next
        }
        tried <- NULL
        th <- .to_nat(raw, model)
        v <- .mofia_ll(th, model, link, nodes, scores = TRUE, adapt = ad_next)
        kk <- .psi_kkt(th, model, link, nodes, ad_next, colSums(attr(v, "scores")))
        if (kk$ok) { note(outer, "psi = 0 accepted", raw, ll_start); settled <- TRUE; break }
        # ascent into psi > 0: leave the bound with a Newton step, halved (not below 4 .psi_tiny) until it does not
        # lower the re-adapted log-likelihood by more than tol, and keep psi free
        p <- if (is.finite(kk$I) && kk$I > 0) kk$g / kk$I else unname(.mofia_start(model, link)[kp])
        ok <- FALSE
        for (q in unique(pmax(p / 2^(0:10), 4 * .psi_tiny))) {
          r <- raw; r[kp] <- q
          a <- .mofia_adapt(.to_nat(r, model), model, link, nodes, ad_next)
          l <- as.numeric(.mofia_ll(.to_nat(r, model), model, link, nodes, adapt = a))
          if (isTRUE(l >= ll_start - tol)) { ok <- TRUE; break }
        }
        if (!ok) { note(outer, "psi = 0: ascent, but no step helps", raw, ll_start); no_step <- TRUE; break }
        note(outer, "psi = 0: ascent; leave", r, l); visited <- c(visited, q)
        if (verbose) message(sprintf("outer %d: score of psi at 0 is %.4g; psi leaves the bound at %.4g", outer, kk$g, r[kp]))
        raw <- r; ad_next <- a; ll_start <- l; left <- TRUE; ll_prev <- -Inf
        next
      }
    }
    if (abs(-opt$objective - ll_prev) < 1e-8) { settled <- TRUE; break }
    ll_prev <- -opt$objective
  }
  incomplete <- NULL
  if (rc) {
    if (!is.null(tried)) {                       # a trial of the bound left unfinished: keep the higher point
      if (ll_start < tried$ll - 1e-6) {
        note(outer, "unfinished; psi = 0 lower; return", raw, ll_start)
        raw <- tried$raw; ad_next <- tried$adapt; ll_start <- tried$ll; opt <- tried$opt; at_floor <- TRUE
      } else note(outer, "unfinished; psi = 0 kept", raw, ll_start)
      incomplete <- "a trial of psi = 0 was not finished"
    }
    if (unresolved) {
      # psi at .psi_tiny after a trial was rejected or the bound left, so the other parameters have settled with
      # psi = 0 before ('zero'): keep the higher of the two ends (psi = 0 unless lower by more than 1e-6)
      d <- if (is.null(zero)) -Inf else zero$ll - ll_start
      if (d >= -1e-6) {
        note(outer, "unresolved; psi = 0 kept", zero$raw, zero$ll)
        raw <- zero$raw; ad_next <- zero$adapt; ll_start <- zero$ll; opt <- zero$opt; at_floor <- FALSE
      } else note(outer, sprintf("unresolved; psi = %g kept", .psi_tiny), raw, ll_start)
      incomplete <- c(incomplete, sprintf(paste0("the maximum in psi appears to lie between 0 and %g, where psi is not ",
                                                 "estimated; of the two ends, psi = %s is returned (log-likelihood %+.3g ",
                                                 "relative to the other)"), .psi_tiny, if (raw[kp] > 0) format(.psi_tiny) else "0",
                                          if (raw[kp] > 0) -d else d))
    } else if (!settled && raw[kp] > 0 && at_floor)
      incomplete <- c(incomplete, sprintf("psi stopped at a lower bound of the optimizer (psi = %g), not at a solution", raw[kp]))
    if (no_step)
      incomplete <- c(incomplete, "the score of psi at 0 shows ascent, but no step off the bound raised the log-likelihood")
    if (raw[kp] <= 0 && is.null(incomplete)) {
      # psi = 0 is returned and may be certified by mofia() (settled here, or the loop ended there: the iteration
      # limit, an undone iteration). Its score is that of the prior rule, and on a coarse rule the re-adapted
      # likelihood can still rise into psi > 0. So every psi > 0 accepted on this rule (and 'probe', found higher on a
      # coarser one) is evaluated with the other parameters held at this zero's: if one is higher by more than 1e-6,
      # the bound is not verified on this rule ($bound_check; mofia() refits with a finer one or reports it)
      for (q in unique(c(probe, visited))) {
        r <- raw; r[kp] <- q
        l <- as.numeric(.mofia_ll(.to_nat(r, model), model, link, nodes,
                                  adapt = .mofia_adapt(.to_nat(r, model), model, link, nodes, ad_next)))
        if (is.finite(l) && l > ll_start + 1e-6 && (is.null(bound_check) || l - ll_start > bound_check$gain))
          bound_check <- list(psi = q, gain = l - ll_start, loglik = l)
      }
      if (!is.null(bound_check)) {
        r <- raw; r[kp] <- bound_check$psi
        note(outer, "check: a visited psi is higher at psi = 0's other parameters", r, bound_check$loglik)
      }
    }
  }
  theta <- .to_nat(raw, model); names(theta) <- model$par$name
  list(theta = theta, loglik = if (rc) ll_start else if (is.null(mono) && !n_exact) -opt$objective else ll_start,
       adapt = if (rc) ad_next else adapt, opt = opt, outer = outer, monotone = mono, exact_outer = n_exact,
       incomplete = incomplete, psi_trials = trials, bound_check = bound_check)
}

# Is some person's posterior concentrated, with a standard deviation (Cholesky pivot) of at
# most 1 / sqrt(.cont_qmax), where .cont_posterior() switches to the square-root form?
.concentrated <- function(adapt, D) {
  if (is.null(adapt$Lc)) return(FALSE)
  piv <- adapt$Lc[, vapply(seq_len(D), function(d) .lt_index(d, d), 1), drop = FALSE]
  !all(piv > 1 / sqrt(.cont_qmax))
}

# random perturbation of the default starting values
.perturb_start <- function(theta, model) {
  pt <- model$par; th <- theta
  for (j in seq_len(model$P)) {
    s <- which(pt$block == "tau" & pt$item %in% j); if (!length(s)) next
    r <- .to_raw(th, model)[s]
    r <- r + c(stats::rnorm(1, 0, 0.5), stats::rnorm(length(s) - 1, 0, 0.25))
    th[s] <- cumsum(c(r[1], exp(r[-1])))
  }
  b <- pt$block
  th[b == "lambda0"] <- th[b == "lambda0"] * stats::runif(sum(b == "lambda0"), 0.5, 1.5)
  mod <- b %in% c("lambda1", "beta", "gamma", "delta", "omega", "r1")
  th[mod] <- stats::rnorm(sum(mod), 0, 0.1)
  th[b == "gap"] <- 0    # feasible after perturbing the baseline thresholds
  th[b == "delta0"] <- stats::rnorm(sum(b == "delta0"), 0, 0.2)
  if (!is.null(model$rescor)) { k <- b == "psi"; th[k] <- max(theta[k], 1e-3) * exp(stats::rnorm(sum(k), 0, 0.5)) }
  th[b == "r0"] <- stats::rnorm(sum(b == "r0"), 0.3, 0.2)
  th[b %in% c("nu0", "omega0")] <- th[b %in% c("nu0", "omega0")] + stats::rnorm(sum(b %in% c("nu0", "omega0")), 0, 0.1)
  th
}

# ---- standard errors -----------------------------------------------------------
# Relative eigenvalue threshold below which the information matrix counts as
# singular (min eigenvalue / max eigenvalue of the equilibrated matrix, see
# .info_inverse()); negative beyond it: saddle point.
.pd_tol <- 1e-8

# The same threshold for the status of a fit (.mofia_se()). Its information is a finite-difference Hessian at a
# point where the optimizer stopped, so an exactly zero eigenvalue (a direction in which the model is not
# identified) does not come out as zero: in MoFIA's tests and reviews, unidentified models gave smallest scaled
# eigenvalues of -1.6e-7, +1.5e-7 and -3.7e-5, identified ones at least 7.3e-4 (real-data comparisons: at least
# 0.012). Eigenvalues within this band count as zero (singular); a clearly negative one is a saddle only if the
# log-likelihood actually rises along it (.saddle_ascent()). An identified model can also fall in the band when it is
# ill-conditioned (e.g. a moderator in calendar years); mofia_model() warns about such moderators, and the message of a
# singular fit gives the remedy (centering).
.zero_tol <- 1e-5

# Positive-definiteness classification and inverse of a symmetric information-type
# matrix that do not depend on the units of the parameters. With s = sqrt(|diag(I)|)
# (1 where the diagonal is 0), the equilibrated matrix C = I / (s s') has the same
# inertia as I (Sylvester's law), so a positive diagonal change of parameter units
# changes neither the classification nor the inverse, I^-1 = C^-1 / (s s'). The
# spectrum of C is compared with the relative tolerance: "ok" (positive definite),
# "saddle" (clearly negative eigenvalue) or "singular" (otherwise, including
# non-finite entries). Equilibration removes differences in units, not near linear
# dependence: an exact or numerical rank deficiency stays visible in C.
#
# 'scale' gives the reference scale explicitly (instead of the matrix's own diagonal).
# The reduced information is I_exact + (constraint curvature): where these cancel, the
# reduced diagonal is rounding and finite-difference noise, which its own diagonal would
# blow up to 1 and present as information. It is therefore scaled by the diagonal of
# the exact information, which transforms with the parameter units in the same way
# (s -> |d| s), so the decision stays unit-invariant while a reduced matrix that has
# lost (almost) all information in some direction relative to the exact one is
# reported as singular.
.info_inverse <- function(I, tol = .pd_tol, scale = NULL) {
  out <- list(status = "singular", eigen = c(min = NA_real_, max = NA_real_), s = NULL, Cinv = NULL, inverse = NULL)
  if (!is.matrix(I) || !length(I) || !all(is.finite(I))) return(out)
  I <- (I + t(I)) / 2
  s <- if (is.null(scale)) sqrt(abs(diag(I))) else scale
  if (length(s) != nrow(I) || !all(is.finite(s))) return(out)
  s[s == 0] <- 1
  e <- eigen(I / outer(s, s), symmetric = TRUE)
  ev <- e$values; out$eigen <- c(min = min(ev), max = max(ev))
  thr <- tol * max(abs(ev))
  if (min(ev) > thr) {
    Ci <- e$vectors %*% (t(e$vectors) / ev); Ci <- (Ci + t(Ci)) / 2
    V <- Ci / outer(s, s); dimnames(V) <- dimnames(I)
    out$status <- "ok"; out$s <- s; out$Cinv <- Ci; out$inverse <- V
  } else if (min(ev) < -thr) out$status <- "saddle"
  out
}

# A start (natural scale) must be finite, with strictly increasing thresholds, a valid factor covariance structure
# and a finite log-likelihood; stops with the reason (the optimizer would otherwise fail later and obscurely).
.check_start <- function(theta, model, link, nodes) {
  bad <- names(theta)[!is.finite(theta)]
  if (length(bad)) stop("Start values must be finite numbers; not finite: ", paste(bad, collapse = ", "), call. = FALSE)
  pr <- .unpack(theta, model)
  uo <- model$items[vapply(seq_len(model$P), function(j) is.unsorted(pr$tau[[j]], strictly = TRUE), TRUE)]
  if (length(uo))
    stop("The start thresholds of each item must be strictly increasing; they are not for: ",
         paste(uo, collapse = ", "), call. = FALSE)
  if (is.null(.gap_design(theta, model)))
    stop("Start thresholds must be finite and strictly increasing at every fitted moderator value. ",
         "Check the spacing slopes.", call. = FALSE)
  if (!.structural(pr, model)$ok)
    stop("The start values give no valid factor covariance matrix (a correlation of 1 or more in absolute value, or ",
         "not positive definite for some cases).", call. = FALSE)
  # the adapted likelihood, as the optimizer evaluates it (a non-adaptive rule can underflow where it is finite)
  a <- tryCatch(.mofia_adapt(theta, model, link, nodes, NULL), error = function(e) NULL)
  ll <- if (is.null(a)) NA_real_
        else tryCatch(as.numeric(.mofia_ll(theta, model, link, nodes, adapt = a)), error = function(e) NA_real_)
  if (!isTRUE(is.finite(ll)))
    .estimation_error("Estimation failed: the log-likelihood is not finite at the start values.")
  invisible(TRUE)
}

# Continuous items whose (total) residual variance is practically 0 (below 1e-6 of the item's conditional variance given the
# moderators: common variance lambda' Sigma lambda plus residual variance; not its observed variance, which a modeled
# mean shift inflates) for every case, or for every case of a group of a binary moderator of that residual variance
# (an independently modeled group at its boundary): a Heywood case, a maximum at the boundary of the parameter space.
# Attribute "where": "all cases" or the group (e.g. "z = 1"), by item. Attribute "pars": the residual-variance
# parameters at the boundary, by item: all of the item's for all cases; for a group, the group's contrast
# omega[item, z], and the baseline omega0[item] unless the other group is coded 0 (then the baseline is that group's
# log variance, estimated from its cases alone).
.heywood_items <- function(fit, thr = 1e-6) {
  m <- fit$model; out <- character(0); where <- character(0); pars <- list(); groups <- list()
  none <- structure(out, where = where, pars = pars, groups = groups)
  if (!any(m$cont)) return(none)
  ei <- .engine_inputs(fit$coefficients, m, fit$link); if (is.null(ei)) return(none)
  P <- m$P; D <- m$D; pt <- m$par
  for (j in which(m$cont)) {
    tiny <- .resvar_share(ei, m, j)$share < thr
    if (!all(is.finite(tiny))) next
    rv <- pt$block %in% c("omega0", "omega") & pt$item %in% j
    gr <- NULL
    if (all(tiny)) { w <- "all cases"; pj <- pt$name[rv] } else {
      g <- character(0); pj <- character(0)
      for (q in which(m$resvar_mod[j, ])) {
        vals <- unique(m$X[, q]); if (length(vals) != 2) next
        for (k in 1:2) if (all(tiny[m$X[, q] == vals[k]])) {
          g <- c(g, sprintf("%s = %s", m$moderators[q], format(vals[k])))
          pj <- c(pj, pt$name[rv & pt$block == "omega" & pt$mod %in% q],
                  if (vals[3 - k] != 0) pt$name[rv & pt$block == "omega0"])
          gr <- rbind(gr, data.frame(q = q, value = vals[k], other = vals[3 - k]))
        }
      }
      w <- paste(g, collapse = ", ")
    }
    if (nzchar(w)) {
      out <- c(out, m$items[j]); where <- c(where, w); pars[[m$items[j]]] <- unique(pj); groups[m$items[j]] <- list(gr)
    }
  }
  structure(out, where = stats::setNames(where, out), pars = pars, groups = groups)
}

# The share of continuous item j's total residual variance in its variance given the moderators, by case: TV over
# common + RV, where common = || C' lambda ||^2 over all factors (C the Cholesky factor of Sigma_i) includes the pair's
# part a^2 psi, so that common + RV = (common part of the substantive factors) + TV. The total residual variance TV is
# used because for a continuous member of a residual pair the conditional variance RV = T v / (v + psi) can be tiny at
# a large psi while T is not (code review 15 Dec 2026, F2). list(share, den) with den = common + RV (N-vectors).
.resvar_share <- function(ei, m, j) {
  P <- m$P; common <- numeric(m$N)
  for (e in seq_len(m$D)) {
    v <- numeric(m$N)
    for (d in e:m$D) v <- v + ei$LAM[, j + P * (d - 1)] * ei$CL[, .lt_index(d, e)]
    common <- common + v^2
  }
  den <- common + ei$RV[, j]
  list(share = ei$TV[, j] / den, den = den)
}

# The cases at which a continuous member of the residual pair has a total residual variance share below 'thr', among
# the cases that observe both members (only there does the pair enter the likelihood): a named list of logical
# N-vectors, one per such member (an empty list if there is none). Case by case, so that a concentration of such cases
# under a continuous moderator is seen (re-review of 15 Dec 2026, R1), not only all cases or a whole group of a binary
# moderator (.heywood_items).
.pair_tiny_cases <- function(fit, thr) {
  m <- fit$model; rc <- m$rescor
  if (is.null(rc) || !any(m$cont[rc$idx])) return(list())
  ei <- .engine_inputs(fit$coefficients, m, fit$link); if (is.null(ei)) return(list())
  both <- !is.na(m$Y[, rc$idx[1]]) & !is.na(m$Y[, rc$idx[2]]); out <- list()
  for (j in rc$idx[m$cont[rc$idx]]) {
    sh <- .resvar_share(ei, m, j)$share
    tiny <- both & is.finite(sh) & sh < thr
    if (any(tiny)) out[[m$items[j]]] <- tiny
  }
  out
}

# The joint probe (re-review of 15 Dec 2026, R1). Where a continuous member's total residual variance T is near 0, its
# loading on the residual factor is near 0 too, so the pair's covariance vanishes there and the likelihood can rise only
# when psi and that T rise together: the psi-only check of the bound (.psi_kkt) and a check with T held cannot see it.
# The probe takes three small joint steps from the fit: psi raised to a residual correlation rq of .01, .05 and .1 (if
# it is lower), and the member's log T raised, at the cases in 'tiny', to log((rq / 2)^2 den) with den the item's
# variance given the moderators (a residual SD of rq / 2 relative to the item's SD: the pair covariance and the change
# of T are then of the same order, as in the re-review's construction, where psi = .05 with T = .000625 gained .031),
# the member's log-variance coefficients being the least-squares fit of those values over the cases that observe the
# member (so a log T moderated by any design can follow; elsewhere T does not enter the likelihood). Each step is evaluated with a re-adapted rule on the fit's nodes. Returns the
# best gain over the fit (re-evaluated the same way), its parameters and psi. The steps only decide whether the point is
# a maximum: any gain above .pair_probe_tol disproves it, whatever the step size.
.pair_probe_tol <- 1e-6                    # the gain tolerance of the boundary check (.psi_kkt) and the Newton decrement
.pair_probe <- function(fit, tiny) {
  m <- fit$model; link <- fit$link; theta <- fit$coefficients; pt <- m$par; v <- .rescor_v(m, link)
  kp <- which(pt$block == "psi"); nodes <- .mofia_nodes(fit$nq, m$D)
  ll_at <- function(th) {
    ad <- tryCatch(.mofia_adapt(th, m, link, nodes, fit$adapt), error = function(e) NULL)
    if (is.null(ad)) return(-Inf)
    as.numeric(tryCatch(.mofia_ll(th, m, link, nodes, adapt = ad), error = function(e) -Inf))
  }
  ll0 <- ll_at(theta); ei <- .engine_inputs(theta, m, link); best <- list(gain = -Inf, theta = NULL, psi = NA_real_)
  if (!is.finite(ll0) || is.null(ei)) return(best)
  for (rq in c(.01, .05, .1)) {
    th <- theta; th[kp] <- max(theta[kp], v * rq / (1 - rq))
    for (j in names(tiny)) {
      jj <- match(j, m$items); k0 <- which(pt$block == "omega0" & pt$item == jj)
      ks <- which(pt$block == "omega" & pt$item == jj)
      D <- cbind(1, m$X[, pt$mod[ks], drop = FALSE]); lt <- drop(D %*% theta[c(k0, ks)])
      den <- .resvar_share(ei, m, jj)$den; i <- tiny[[j]]
      z <- lt; z[i] <- pmax(lt[i], log((rq / 2)^2 * den[i]))
      o <- !is.na(m$Y[, jj])                              # T enters the likelihood only where the item is observed
      cf <- tryCatch(qr.coef(qr(D[o, , drop = FALSE]), z[o]), error = function(e) NULL)
      if (!is.null(cf) && !anyNA(cf)) th[c(k0, ks)] <- cf
    }
    ll <- ll_at(th)
    if (is.finite(ll) && ll - ll0 > best$gain) best <- list(gain = ll - ll0, theta = th, psi = unname(th[kp]))
  }
  best
}

# Whether a fit with a continuous pair member is suspect (R1; F1): such a member's total residual variance share below
# .hw_trigger for all cases or a group (.pair_heywood, as in F1), or for some cases with both members observed while a
# joint step (.pair_probe) raises the log-likelihood by more than .pair_probe_tol. NULL if no case is below .hw_trigger.
.pair_suspect <- function(fit) {
  tiny <- .pair_tiny_cases(fit, .hw_trigger); if (!length(tiny)) return(NULL)
  collapse <- .pair_heywood(fit, .hw_trigger); probe <- .pair_probe(fit, tiny)
  list(members = union(collapse, names(tiny)[if (probe$gain > .pair_probe_tol) seq_along(tiny) else 0]),
       collapse = collapse, tiny = tiny, probe = probe,
       suspect = length(collapse) > 0 || probe$gain > .pair_probe_tol)
}

# Continuous members of the residual pair whose total residual variance is practically 0 (.heywood_items with
# threshold 'thr'): there the member's loading on the residual factor, s sqrt(T / (v + psi)), is practically 0 too, so
# the pair's covariance vanishes (a categorical partner's latent variance v + psi still changes) and the likelihood can
# still rise with T and psi together while every check that holds one
# of them passes (code review of 15 Dec 2026, F1). character(0) without such a member.
.pair_heywood <- function(fit, thr = 1e-6) {
  rc <- fit$model$rescor
  if (is.null(rc) || !any(fit$model$cont[rc$idx])) return(character(0))
  intersect(as.vector(.heywood_items(fit, thr)), rc$items[fit$model$cont[rc$idx]])
}

# Refits for a fit with such a member (below .hw_trigger): from MoFIA's default start (if the fit came from a given
# start), and from the fit's estimates with the member's log total residual variance (and its moderation) at the
# default start and psi at its default start (0.02 v). The refits run with these checks switched off; their warnings are
# held back. Returns list(fit, tried): 'fit' the refit with the highest log-likelihood if it is higher than the fit's
# (by more than 1e-6; its warnings are then given, with a message), else NULL; 'tried' a data frame of the refits.
# With default_only = TRUE (a supplied start ending at or near psi = 0, .pair_near_zero; second re-review, S1) the only
# refit is from the default start, ranked by the same rules, and a message says which fit is returned.
.pair_restart <- function(fit, model, link, start, args, sus, orig_failed = NULL, default_only = FALSE) {
  old <- .mofia_state$in_pair_restart; .mofia_state$in_pair_restart <- TRUE
  on.exit(.mofia_state$in_pair_restart <- old)
  members <- if (default_only) character(0) else sus$members
  st0 <- .mofia_start(model, link); pt <- model$par
  if (default_only) starts <- list("default start" = NULL)
  else {
    s2 <- fit$coefficients
    for (j in members) {
      k <- pt$item %in% match(j, model$items)
      s2[k & pt$block == "omega0"] <- st0[k & pt$block == "omega0"]; s2[k & pt$block == "omega"] <- 0
    }
    s2[pt$block == "psi"] <- st0[pt$block == "psi"]
    starts <- c(if (!is.null(start)) list("default start" = NULL),
                list("estimates with T of the member(s) and psi at their default starts" = s2),
                if (sus$probe$gain > .pair_probe_tol) list("the joint step of the probe (psi and T raised together)" = sus$probe$theta))
  }
  # every candidate is finalized (a complete fit, with its quadrature check) before the ranking (re-review R2); the
  # original is the fit being checked, with its own check's outcome ('orig_failed')
  cand <- list(fit); ws <- list(character(0))
  tried <- data.frame(run = "original", start = if (is.null(start)) "default start" else "supplied start",
                      nq = fit$nq, loglik = fit$loglik, converged = NA,
                      quadrature_failed = identical(orig_failed, "quadrature check failed at the cap"),   # not psi (S4)
                      member_at_zero = if (default_only) length(.pair_heywood(fit)) > 0 else TRUE,
                      failure = orig_failed %||% NA_character_)
  for (nm in names(starts)) {
    w <- character(0); err <- NULL
    f <- withCallingHandlers(tryCatch(do.call(mofia, c(list(model = model, link = link, start = starts[[nm]]), args)),
                                      error = function(e) { err <<- conditionMessage(e); NULL }),
                             warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") })
    cand <- c(cand, list(f)); ws <- c(ws, list(w))
    qf <- !is.null(f) && isTRUE(f$quadrature_failed)
    tried <- rbind(tried, data.frame(run = "retry", start = nm, nq = if (is.null(f)) NA_integer_ else f$nq,
                                     loglik = if (is.null(f)) NA_real_ else f$loglik,
                                     converged = if (is.null(f)) NA else isTRUE(f$converged), quadrature_failed = qf,
                                     member_at_zero = if (is.null(f)) NA else length(f$pair_heywood) > 0,
                                     failure = if (!is.null(err)) substr(err, 1, 200) else if (qf) "quadrature check failed at the cap"
                                               else if (!is.null(f) && !is.null(f$optimizer$incomplete)) "optimization of psi unfinished"
                                               else NA_character_))
  }
  # ranking: only candidates with a finite log-likelihood and no failed numerical evaluation (a failed quadrature check
  # or an unfinished psi optimization) take part; their log-likelihoods are accurate to 'accuracy' on their own rules,
  # so two within that distance on different rules are re-evaluated at the finer rule before they are ranked
  valid <- is.finite(tried$loglik) & is.na(tried$failure)
  tried$compared_loglik <- ifelse(valid, tried$loglik, NA_real_); tried$selected <- FALSE
  # no reliable comparison (every candidate failed a numerical check, or the re-evaluation below failed): the original
  # is kept, with a warning
  unreliable <- function(why) {
    tried$selected[1] <- TRUE
    attr(tried, "note") <- paste0("no reliable comparison: ", why, "; the original is kept")
    warning(paste0("The residual pair's refits from interior starting values (see $optimizer$pair_restart) could not ",
                   "be compared reliably: ", why, ". The original fit is kept",
                   if (!valid[1]) "; it is not a verified maximum." else "."), call. = FALSE)
    list(fit = NULL, tried = tried)
  }
  if (!any(valid)) return(unreliable("every candidate failed a numerical check"))
  o <- order(-tried$compared_loglik); top <- o[valid[o]]
  acc <- args$accuracy %||% 0
  if (length(top) >= 2 && abs(tried$loglik[top[1]] - tried$loglik[top[2]]) <= acc && tried$nq[top[1]] != tried$nq[top[2]]) {
    nqf <- max(tried$nq[top[1:2]]); nodes <- .mofia_nodes(nqf, model$D)
    for (i in top[1:2]) {             # adaptation and evaluation can fail (second re-review, S2): NA then
      f <- cand[[i]]; ad <- tryCatch(.mofia_adapt(f$coefficients, model, link, nodes, f$adapt), error = function(e) NULL)
      ll <- if (is.null(ad) || !isTRUE(attr(ad, "converged"))) NA_real_     # unsettled: may be inaccurate
            else tryCatch(as.numeric(.mofia_ll(f$coefficients, model, link, nodes, adapt = ad)), error = function(e) NA_real_)
      tried$compared_loglik[i] <- if (isTRUE(is.finite(ll))) ll else NA_real_
    }
    attr(tried, "note") <- sprintf("the two best candidates were compared at %d nodes", nqf)
    # eligibility checked again: both need a value on the common rule (their own-rule values are not comparable)
    if (!all(is.finite(tried$compared_loglik[top[1:2]])))
      return(unreliable(sprintf(paste0("the two best candidates, within the quadrature accuracy of each other, could ",
                                       "not both be evaluated with %d nodes"), nqf)))
    o <- order(-tried$compared_loglik); top <- o[valid[o] & is.finite(tried$compared_loglik[o])]
  }
  win <- top[1]
  # a retry replaces a valid original only if it is higher by more than 1e-6
  if (valid[1] && win != 1 && !(tried$compared_loglik[win] > tried$compared_loglik[1] + 1e-6)) win <- 1
  tried$selected[win] <- TRUE
  if (default_only) {                  # S1: say which fit is returned, and why the comparison was made
    k <- pt$block == "psi"; psi <- unname(fit$coefficients[k]); v <- .rescor_v(model, link)
    ended <- sprintf("From the supplied start, the residual correlation of the pair ended %slog-likelihood %.4f%s)",
                     if (psi <= 0) "at its bound 0 (" else sprintf("near 0 (rho = %.3g, ", model$rescor$sign * psi / (v + psi)),
                     fit$loglik, if (!is.null(orig_failed)) paste0("; ", orig_failed) else "")
    message(if (win == 1)
              sprintf(paste0("%s; a fit from the default start, compared once, %s, so the fit from the supplied start is ",
                             "kept (see $optimizer$pair_restart)."), ended,
                      if (is.na(tried$failure[2])) sprintf("reached %.4f", tried$loglik[2])
                      else paste0("was not ranked (", tried$failure[2], ")"))
            else sprintf(paste0("%s; a fit from the default start reached %.4f, which is returned (see ",
                                "$optimizer$pair_restart)."), ended, tried$loglik[win]))
  }
  if (win == 1) return(list(fit = NULL, tried = tried))
  best <- cand[[win]]
  # the refit replaces the original's results, but not its history: the call and the table of its random starts
  # (starts > 1) are kept; $optimizer$pair_restart marks the original run and the retries (re-review R6)
  best$call <- fit$call; best$starts <- fit$starts; best$optimizer$pair_restart <- tried
  for (w in ws[[win]]) warning(w, call. = FALSE)
  if (!default_only)
    message(sprintf(paste0("The residual variance of %s, a member of the residual pair, was practically 0 at the ",
                           "solution reached (log-likelihood %.4f%s); a refit from the %s reached %.4f, which is ",
                           "returned (see $optimizer$pair_restart)."), paste(sprintf("'%s'", members), collapse = ", "),
                    fit$loglik, if (!is.null(orig_failed)) paste0("; ", orig_failed, ", so not comparable") else "",
                    tried$start[win], best$loglik))
  list(fit = best, tried = tried)
}

# Whether a fit from a supplied start is compared once with a fit from the default start (second re-review of 15 Dec
# 2026, S1): the pair has a continuous member, and psi is at its bound 0, or inside it but below its default start
# (0.02 v, .mofia_start: closer to the model without the pair than the point from which the default fit grows the
# pair) while some case observing both members has a tiny residual-variance share ('sus', the result of
# .pair_suspect, is not NULL exactly then; the existing signal of R1, .hw_trigger). Such a start (e.g. coef() of a
# model without the pair) can end at a verified local solution far below the default fit's: in the review, 13.5 and
# 14.1 log-likelihood units, one without any tiny share. No condition on a moderated residual variance: the
# comparison costs one fit, and it keeps the better reliable fit (.pair_restart's ranking), so it cannot make the
# result worse; a genuine zero costs that one fit and stays a verified boundary.
.pair_near_zero <- function(fit, sus) {
  m <- fit$model; rc <- m$rescor
  if (is.null(rc) || !any(m$cont[rc$idx])) return(FALSE)
  k <- m$par$block == "psi"; psi <- unname(fit$coefficients[k])
  isTRUE(psi <= 0) || (isTRUE(psi < .mofia_start(m, fit$link)[k]) && !is.null(sus))
}

# The Heywood cases of a fit as a data frame, one row per residual-variance parameter at the boundary: parameter,
# item, moderator (NA: all cases), value (of the group), verified (FALSE: the size of the variance only, see
# .mofia_se; TRUE: decided by the likelihood at 0, see R/boundary.R). NULL if there is none.
.heywood_frame <- function(fit, verified = FALSE) {
  hw <- .heywood_items(fit); if (!length(hw)) return(NULL)
  pars <- attr(hw, "pars"); gr <- attr(hw, "groups"); m <- fit$model; out <- NULL
  for (it in as.vector(hw)) {
    g <- gr[[it]]
    if (is.null(g)) { out <- rbind(out, data.frame(parameter = pars[[it]], item = it, moderator = NA_character_,
                                                   value = NA_real_, verified = verified)); next }
    for (r in seq_len(nrow(g))) {
      pt <- m$par; j <- match(it, m$items)
      p <- c(pt$name[pt$block == "omega" & pt$item %in% j & pt$mod %in% g$q[r]],
             if (g$other[r] != 0) pt$name[pt$block == "omega0" & pt$item %in% j])
      out <- rbind(out, data.frame(parameter = p, item = it, moderator = m$moderators[g$q[r]], value = g$value[r],
                                   verified = verified))
    }
  }
  out <- out[!duplicated(out$parameter), , drop = FALSE]; rownames(out) <- NULL
  out
}

# Positions, among the free coordinates 'nms' of .mofia_se, of the residual-variance directions of Heywood items to
# hold: all of an item's for all cases; for a group, with the group-variance coordinates (has_T, see
# .group_variance_transform) the group's log variance (the position of omega0 for the lower value, of omega for the
# higher), else the group's effect omega[item, moderator].
.heywood_coords <- function(model, hw, groups, nms, has_T) {
  pt <- model$par; out <- integer(0)
  for (it in hw) {
    j <- match(it, model$items); g <- groups[[it]]
    k0 <- pt$name[pt$block == "omega0" & pt$item %in% j]
    if (is.null(g)) { out <- c(out, match(pt$name[pt$block %in% c("omega0", "omega") & pt$item %in% j], nms)); next }
    for (r in seq_len(nrow(g))) {
      k1 <- pt$name[pt$block == "omega" & pt$item %in% j & pt$mod %in% g$q[r]]
      out <- c(out, match(if (has_T && g$value[r] < g$other[r]) k0 else k1, nms))
    }
  }
  unique(out[!is.na(out)])
}

# Coordinates for .mofia_se in which the residual variance of a continuous item moderated by one two-valued column
# is parameterized by its two group log variances (lower value at the position of omega0, higher at that of omega)
# instead of (omega0, omega), which depend on the coding of the groups. A matrix T with phi = T theta over the free
# parameters 'nms', or NULL if no item has that pattern.
.group_variance_transform <- function(model, nms) {
  pt <- model$par; Tm <- diag(length(nms)); dimnames(Tm) <- list(nms, nms); any_t <- FALSE
  for (j in which(model$cont)) {
    q <- which(model$resvar_mod[j, ]); if (length(q) != 1) next
    vals <- sort(unique(model$X[!is.na(model$Y[, j]), q])); if (length(vals) != 2) next
    i0 <- match(pt$name[pt$block == "omega0" & pt$item %in% j], nms)
    i1 <- match(pt$name[pt$block == "omega" & pt$item %in% j & pt$mod %in% q], nms)
    if (is.na(i0) || is.na(i1)) next
    Tm[i0, ] <- 0; Tm[i0, i0] <- 1; Tm[i0, i1] <- vals[1]
    Tm[i1, ] <- 0; Tm[i1, i0] <- 1; Tm[i1, i1] <- vals[2]
    any_t <- TRUE
  }
  if (any_t) Tm
}

# names of the residual-variance parameters at the boundary in the Heywood cases of a fit (their standard errors are
# not valid)
.heywood_pars <- function(fit) {
  if (!length(fit$heywood)) return(character(0))
  if (is.data.frame(fit$heywood_parameters)) return(unique(fit$heywood_parameters$parameter))
  unique(unlist(attr(.heywood_items(fit), "pars"), use.names = FALSE))
}

# Is the boundary of the fit's Heywood case verified (decided by the likelihood at 0, R/boundary.R)?
.heywood_verified <- function(fit) isTRUE(any(fit$heywood_parameters$verified))

# parameters without a standard error: those at a verified boundary (R/boundary.R), and those held at their value
# because their information was numerically unstable (.mofia_se, unverified Heywood case)
.no_se_pars <- function(fit) {
  h <- fit$heywood_parameters
  unique(c(if (is.data.frame(h)) h$parameter[h$verified], fit$se_conditional))
}

# The residual-variance parameters at a verified boundary as their limits on the log scale, by name (coef() holds a
# computational convention instead, see R/boundary.R): the item's log variance is -Inf where it is 0. For a group v
# at 0 and the other group w, the log variance is linear in the moderator, lv(x) = lv_w + (lv_v - lv_w)(x - w)/(v - w),
# so the effect omega is -Inf if v > w and Inf if v < w, and the baseline omega0 = lv(0) is -Inf or Inf by the sign
# of -w / (v - w) (finite, the other group's log variance, if w = 0; it is then not at the boundary). An effect of an
# item at 0 in both groups is not determined (NA). Empty if the fit has no verified boundary.
.boundary_limits <- function(fit) {
  b <- fit$boundary; out <- numeric(0); if (is.null(b)) return(out)
  m <- fit$model; pt <- m$par; face <- b$face
  for (j in unique(face$item)) {
    rows <- face[face$item == j, , drop = FALSE]
    k0 <- pt$name[pt$block == "omega0" & pt$item %in% j]
    if (is.na(rows$q[1])) { out[k0] <- -Inf; next }
    k1 <- pt$name[pt$block == "omega" & pt$item %in% j & pt$mod %in% rows$q[1]]
    if (nrow(rows) == 2) { out[k0] <- -Inf; out[k1] <- NA_real_; next }
    v <- rows$value; w <- rows$other
    out[k1] <- if (v > w) -Inf else Inf
    if (w != 0) out[k0] <- if (-w / (v - w) > 0) -Inf else Inf
  }
  out
}

# The other group's residual variance of an item at a verified boundary in one group, when it is not a parameter of
# the model (the other group not coded 0): a free coordinate of the boundary fit, reported as a derived row of
# summary(). A data frame (name, item, moderator, value, label, estimate: the log variance, se: of it, by type), or
# NULL.
.boundary_groups <- function(fit, se = "MLR") {
  b <- fit$boundary; if (is.null(b)) return(NULL)
  face <- b$face; out <- NULL
  for (j in unique(face$item)) {
    rows <- face[face$item == j, , drop = FALSE]
    if (is.na(rows$q[1]) || nrow(rows) == 2 || rows$other == 0) next
    mod <- fit$model$moderators[rows$q]; it <- fit$model$items[j]
    nm <- sprintf("lv[%s|%s=%s]", it, mod, format(rows$other))
    V <- b$vcov[[se]]; v <- if (is.null(V)) NA_real_ else V[nm, nm]
    out <- rbind(out, data.frame(name = nm, item = it, moderator = mod, value = rows$other,
                                 label = sprintf(".%s (%s = %s)", it, mod, format(rows$other)),
                                 estimate = unname(b$phi[[nm]]), se = if (is.finite(v) && v > 0) sqrt(v) else NA_real_,
                                 stringsAsFactors = FALSE))
  }
  out
}

# the Heywood items of a fit with where they are at the boundary, e.g. "'y1' (z = 1)"
.heywood_label <- function(fit) {
  if (!length(fit$heywood)) return(character(0))
  h <- fit$heywood_parameters
  if (is.data.frame(h)) {
    h <- h[!duplicated(h[, c("item", "moderator", "value")]), , drop = FALSE]
    return(sprintf("'%s' (%s)", h$item, ifelse(is.na(h$moderator), "all cases", sprintf("%s = %s", h$moderator, format(h$value)))))
  }
  hw <- .heywood_items(fit); w <- attr(hw, "where"); hw <- as.vector(hw)
  sprintf("'%s' (%s)", hw, w[hw])
}

# Notes on parameters whose inference the fit already knows to be invalid or doubtful: separation established by the
# data, a large fitted threshold shift (possibly diverging), a Heywood boundary. 'what' names the inference, plural
# (e.g. "Wald tests"). Used by every function that reports tests or intervals of single parameters.
.inference_notes <- function(fit, params, what) {
  s <- fit$separation
  div <- intersect(params, s$parameters[s$role %in% "diverges"])
  uninf <- intersect(params, s$parameters[s$role %in% "not_informed"])
  if (length(div) || length(uninf))
    warning(sprintf("Separation: %s, so their %s are not available.",
                    paste(c(if (length(div)) sprintf("%s diverge (no finite estimate)", paste(div, collapse = ", ")),
                            if (length(uninf)) sprintf("%s are not informed by the data", paste(uninf, collapse = ", "))),
                          collapse = "; "), what), call. = FALSE)
  ee <- fit$extreme_estimates
  if (!is.null(ee) && any(hit <- ee$parameters %in% params))
    warning(sprintf("Extreme estimates: %s; such an estimate may diverge, so the %s of %s may not be valid.",
                    paste(unique(ee$description[hit]), collapse = "; "), what,
                    paste(ee$parameters[hit], collapse = ", ")), call. = FALSE)
  big <- intersect(params, fit$large_shift$parameters %||% character(0))
  if (length(big))
    warning(sprintf("Large threshold shift: %s may diverge (see $large_shift); if the responses are separated, their %s are not valid.",
                    paste(big, collapse = ", "), what), call. = FALSE)
  hw <- intersect(params, .heywood_pars(fit)); none <- intersect(hw, .no_se_pars(fit))
  if (length(none))
    warning(sprintf(paste0("Heywood case: %s %s at the boundary (residual variance 0, %s), so %s no standard error ",
                           "and no %s."), paste(none, collapse = ", "), if (length(none) == 1) "is" else "are",
                    if (.heywood_verified(fit)) "verified by the likelihood at 0" else "not verified; held at its value",
                    if (length(none) == 1) "it has" else "they have", what), call. = FALSE)
  hw <- setdiff(hw, none)
  if (length(hw))
    warning(sprintf(paste0("Heywood case: the residual variance of %s is practically 0 (possibly at the boundary, not ",
                           "verified for this model), so the %s of %s may not be valid."),
                    paste(.heywood_label(fit), collapse = ", "), what, paste(hw, collapse = ", ")), call. = FALSE)
  invisible()
}

# Does the log-likelihood rise along the direction of most negative curvature of the information I (over the free
# parameters 'free')? A saddle point has such ascent; a ridge of equal likelihood (a direction in which the model is
# not identified), whose zero eigenvalue the finite differences or a stop short of the ridge displaced below zero,
# has not. The direction d is the eigenvector of the smallest eigenvalue lambda of the scaled information
# (d = v / s), and kappa = lambda / |d|^2 the curvature along the unit vector d / |d|. Steps along it (both signs) are
# chosen so that the quadratic model predicts gains of 1e-4, 1e-3, 1e-2 and 0.1 (step sqrt(2 gain / |kappa|)), which
# does not depend on how the information is scaled (near a saddle its diagonal can be close to zero). The likelihood
# is evaluated with the quadrature re-adapted. Ascent: an observed gain of at least half the predicted one and above
# 1e-6 (the Newton-decrement tolerance), so that quadrature differences between nearby points are not taken for it.
# With only continuous items the adapted quadrature is exact: predicted gains from 1e-7 and observed gains above
# rounding (1e-9, or 1e-12 of |logLik|).
.saddle_ascent <- function(fit, I, free) {
  s <- sqrt(abs(diag(I))); s[s == 0] <- 1
  e <- eigen(I / outer(s, s), symmetric = TRUE); k <- which.min(e$values)
  d <- e$vectors[, k] / s; nd <- sqrt(sum(d^2)); u <- d / nd; kappa <- e$values[k] / nd^2
  if (!is.finite(kappa) || kappa >= 0) return(FALSE)
  model <- fit$model; nodes <- .mofia_nodes(fit$nq, model$D); th0 <- fit$coefficients
  ll <- function(th) {
    a <- tryCatch(.mofia_adapt(th, model, fit$link, nodes, fit$adapt), error = function(e) NULL)
    if (is.null(a)) return(-Inf)
    v <- tryCatch(as.numeric(.mofia_ll(th, model, fit$link, nodes, adapt = a)), error = function(e) -Inf)
    if (is.finite(v)) v else -Inf
  }
  l0 <- ll(th0)
  if (!is.finite(l0)) return(TRUE)                     # cannot tell: keep the saddle classification
  # with only continuous items the adapted quadrature is exact, so much smaller gains can be told from rounding: a
  # shallow saddle (a total gain of 3e-5 at a zero-loading point) is then found as well
  exact <- all(model$cont)
  preds <- if (exact) c(1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1) else c(1e-4, 1e-3, 1e-2, 0.1)
  floor_gain <- if (exact) max(1e-9, 1e-12 * abs(l0)) else 1e-6
  for (pred in preds) for (sg in c(-1, 1)) {
    th <- th0; th[free] <- th0[free] + sg * sqrt(2 * pred / abs(kappa)) * u
    gain <- ll(th) - l0
    if (gain > floor_gain && gain >= pred / 2) return(TRUE)
  }
  FALSE
}

# central-difference step for each parameter: relative to the parameter, and for
# moderation effects relative to the scale of their moderator (a coefficient of a
# moderator measured in large units, e.g. age^2 in years, lives on a small scale).
# The intercept of a continuous item is a location: its step is relative to the item's
# standard deviation, not to its value, which for an item whose mean is far from 0
# relative to its SD (e.g. a time stamp) would be a step of many SDs and give a wrong
# information matrix (with a mean 10^6 SDs from 0, intercept SEs about half too small).
.fd_steps <- function(theta, model) {
  base <- rep(1, length(theta)); q <- model$par$mod
  if (model$Q && any(!is.na(q))) {
    rms <- sqrt(colMeans(model$X^2))
    base[!is.na(q)] <- pmin(1, 1 / rms[q[!is.na(q)]])
  }
  # in the items' units (code review of 15 Dec 2026, F3): loadings, their moderation and intercept moderation of a
  # continuous item scale with its SD (and, under marker identification, factor-mean moderation and linear covariances
  # with a continuous marker's), as in .cont_scaling(); without this, an item in very small units got steps far larger
  # than its loading, and SEs and statuses changed with the units
  J <- .unit_jacobian(model); if (!is.null(J)) base <- base * abs(unname(J[model$par$name]))
  h <- 1e-5 * pmax(base, abs(theta))
  k <- which(model$par$block == "nu0")
  if (length(k)) {
    sdj <- vapply(model$par$item[k], function(j) stats::sd(model$Y[, j], na.rm = TRUE), 1)
    h[k] <- 1e-5 * ifelse(is.finite(sdj) & sdj > 0, sdj, pmax(1, abs(theta[k])))
  }
  h
}

# A likelihood evaluation that the information matrix can be built from: a finite
# log-likelihood that carries its score matrix. The likelihood is returned as a bare
# -Inf without scores when the parameters are invalid or a person's log-likelihood is
# not finite (e.g. a residual variance at the limit of double precision).
.ll_ok <- function(ll) length(ll) == 1 && is.finite(ll) && !is.null(attr(ll, "scores"))

# Estimation failure: an error of class "mofia_estimation_error" (also used when the
# log-likelihood is not finite at the solution, see mofia()).
.estimation_error <- function(msg) stop(structure(class = c("mofia_estimation_error", "error", "condition"),
                                                  list(message = msg, call = NULL)))

# With only continuous items the log-likelihood is also known in closed form
# (.cont_loglik). The adaptive quadrature is exact up to rounding, but that rounding grows
# as a residual variance approaches zero and the posterior of the factors collapses (below
# about 1e-18 it can exceed .cont_ll_tol). A solution at which the two disagree is not
# returned: the gradient, the information and the standard errors come from the same
# quadrature.
.cont_ll_tol <- 1e-6
.check_closed_form <- function(ll, theta, model) {
  cf <- .cont_loglik(theta, model)
  if (is.finite(cf) && abs(ll - cf) <= .cont_ll_tol) return(invisible(cf))
  rv <- .engine_inputs(theta, model)$RV; k <- which(rv == min(rv), arr.ind = TRUE)[1, 2]
  .estimation_error(sprintf(paste0(
    "Estimation failed: at the solution the log-likelihood from quadrature (%.6f) differs from its exact value (%s), ",
    "so the estimates and standard errors cannot be trusted. The smallest residual variance is %.3g (item %s); as a ",
    "residual variance approaches zero (a Heywood case), the posterior of the factors becomes too concentrated for ",
    "the quadrature. The model may not be identified (check the anchor items), or the item may be (nearly) redundant."),
    ll, if (is.finite(cf)) sprintf("%.6f", cf) else "not computable", min(rv), model$items[k]))
}

# The information matrix cannot be formed because the likelihood is not finite at, or
# within a finite-difference step of, the estimates: they are at the edge of the region
# where the likelihood can be evaluated (a variance at the limit of double precision after
# a diverged optimization, or a singular factor correlation matrix), not at a regular
# maximum. No fit is returned (as when the log-likelihood is not finite at the solution).
.se_failed <- function(fit, why, advice = NULL) {
  op <- fit$optimizer
  .estimation_error(paste0(
    "Estimation failed: ", why, ", so the information matrix cannot be computed",
    if (!is.null(op$message)) sprintf(" (the optimizer stopped with '%s' after %d outer iteration(s); max |gradient| %.3g)",
                                      op$message, as.integer(op$outer_iterations), fit$max_abs_grad),
    advice %||% paste0(
      ". The estimates are at the edge of the region where the likelihood can be evaluated (e.g. a variance at the limit ",
      "of double precision, or a singular factor correlation matrix). The model may not be identified (check the anchor ",
      "items), or other starting values may help (starts > 1).")))
}

.mofia_se <- function(fit, check = TRUE, polish = FALSE) {
  model <- fit$model; theta <- fit$coefficients; link <- fit$link; adapt <- fit$adapt
  nodes <- .mofia_nodes(fit$nq, model$D)
  ll <- .mofia_ll(theta, model, link, nodes, scores = TRUE, adapt = adapt)
  if (!.ll_ok(ll)) .se_failed(fit, "the log-likelihood is not finite at the estimates")
  S <- attr(ll, "scores")
  # observed information: central differences of the analytic gradient. A step at which
  # the likelihood is not finite leaves the information undefined (see .se_failed).
  gfun <- function(th) {
    v <- .mofia_ll(th, model, link, nodes, scores = TRUE, adapt = adapt)
    if (.ll_ok(v)) colSums(attr(v, "scores")) else NULL
  }
  np <- length(theta); h <- .fd_steps(theta, model); H <- matrix(0, np, np); bad <- integer(0)
  # psi at its bound (0) is held fixed: no information, standard error or Newton step in its direction; within a
  # step of the bound, a forward difference (the likelihood is undefined for psi < 0)
  fixed <- .psi_at_bound(theta, model); free <- which(!fixed); g0 <- NULL
  for (k in free) {
    e <- replace(numeric(np), k, h[k])
    if (model$par$block[k] == "psi" && theta[k] - h[k] < 0) {
      if (is.null(g0)) g0 <- gfun(theta)
      gp <- gfun(theta + e)
      if (is.null(gp) || is.null(g0)) { bad <- c(bad, k); next }
      H[, k] <- (gp - g0) / h[k]; next
    }
    gp <- gfun(theta + e); gm <- gfun(theta - e)
    if (is.null(gp) || is.null(gm)) { bad <- c(bad, k); next }
    H[, k] <- (gp - gm) / (2 * h[k])
  }
  if (length(bad)) {
    if (any(model$par$block == "gap") && any(model$par$block[bad] %in% c("gap", "tau")))
      .se_failed(fit, sprintf("the likelihood is not finite within a finite-difference step of %s",
                              paste(names(theta)[bad], collapse = ", ")),
                 advice = paste0(". A threshold gap is (nearly) zero at some fitted profile: check for response ",
                                 "categories that are empty in a group",
                 if (identical(model$threshold_spacing, "linear"))
                   paste0(". With linear spacing a gap can also reach zero at the edge of the moderator range ",
                          "(threshold_spacing = \"loglinear\" keeps every gap positive), or at moderator value 0 ",
                          "when 0 lies outside the data (center the moderators or use standardize = TRUE)"),
                 "."))
    .se_failed(fit, sprintf("the log-likelihood is not finite within a finite-difference step of the estimates of %s",
                            paste(sprintf("%s (%.6g)", names(theta)[bad], theta[bad]), collapse = ", ")))
  }
  H_raw <- H                                          # before symmetrizing: its asymmetry measures the differences' error
  H <- (H + t(H)) / 2
  dn_all <- list(names(theta), names(theta))
  W <- attr(ll, "phi_scores"); attr(W, "resvar") <- attr(ll, "resvar_scores")
  Cc <- .constraint_curvature(theta, model, W)
  # everything below on the free parameters; padded back with zero rows/columns for a parameter at its bound
  H <- H[free, free, drop = FALSE]; S <- S[, free, drop = FALSE]; Cc <- Cc[free, free, drop = FALSE]
  dn <- list(names(theta)[free], names(theta)[free]); np_free <- length(free)
  # The status is judged, and the covariance matrices are computed, with the residual variance of an item moderated
  # by one two-valued column parameterized by its two group log variances instead of (omega0, omega): that pair
  # depends on the coding of the groups, and with the group near the boundary as the reference group its equilibrated
  # information looked singular although the solution is an ordinary maximum (audit S12; review of 12 Dec 2026:
  # eigenvalue ratio 4.9e-6 against 9.4e-3 in the group log variances). Matrices in those coordinates are mapped back.
  Tm <- .group_variance_transform(model, names(theta)[free])
  Ti <- if (is.null(Tm)) NULL else solve(Tm)
  back <- function(V) if (is.null(V) || is.null(Ti)) V else { V <- Ti %*% V %*% t(Ti); dimnames(V) <- dn; (V + t(V)) / 2 }
  H_theta <- H
  if (!is.null(Ti)) { H <- t(Ti) %*% H %*% Ti; Cc <- t(Ti) %*% Cc %*% Ti; S <- S %*% Ti }
  pad <- function(V) { V <- back(V); if (is.null(V)) return(NULL); if (np_free == np) return(V)
                       F <- matrix(0, np, np, dimnames = dn_all); F[free, free] <- V; F }
  B <- .meat(S, model); dimnames(B) <- dn            # cluster sums of the scores with clustered data (see .meat)
  I_exact <- -H
  I_red <- -H + Cc
  g <- colSums(S)

  # curvature: a maximum needs a positive-definite information matrix. The decision
  # uses the equilibrated matrix (independent of parameter units, see .info_inverse);
  # the raw spectrum is kept as a diagnostic.
  dimnames(I_exact) <- dimnames(I_red) <- dn
  ex <- .info_inverse(I_exact, tol = .zero_tol)
  flat <- FALSE
  if (identical(ex$status, "saddle") && !.saddle_ascent(fit, -H_theta, free)) { ex$status <- "singular"; flat <- TRUE }
  # A residual variance practically 0 (.heywood_items): possibly a maximum at the boundary. Here it is not verified
  # (the boundary is decided in R/boundary.R where supported): a note, and inference is left alone, unless the
  # information in the direction of that variance is numerically unstable (its two central differences disagree by
  # more than 1e-3 relative): the instability would reach every standard error through the inverse, so the others
  # then come from the information without that direction (the variance held at its value), labelled conditional, if
  # that is positive definite; otherwise there are none.
  hw <- .heywood_items(fit); hw_where <- attr(hw, "where"); hw_groups <- attr(hw, "groups")
  hw_pars <- unique(unlist(attr(hw, "pars"), use.names = FALSE)); hw <- as.vector(hw)
  use <- seq_len(np_free); held <- character(0)
  if (length(hw)) {
    fit$heywood <- hw; fit$heywood_parameters <- .heywood_frame(fit, verified = FALSE)
    kt <- which(free %in% match(hw_pars, names(theta)))
    unstable <- length(kt) > 0 && any(vapply(kt, function(i) {
      fi <- free[i]; s <- sqrt(abs(diag(H_raw)[free] * H_raw[fi, fi]))
      max(abs(H_raw[free, fi] - H_raw[fi, free]) / pmax(s, .Machine$double.xmin)) > 1e-3 }, TRUE))
    if (unstable) {
      hold <- .heywood_coords(model, hw, hw_groups, dn[[1]], !is.null(Tm))
      keep <- setdiff(seq_len(np_free), hold)
      ek <- if (length(keep)) .info_inverse(I_exact[keep, keep, drop = FALSE], tol = .zero_tol) else list(status = "singular")
      if (identical(ek$status, "ok")) { use <- keep; held <- dn[[1]][hold]; ex <- ek }
      else ex$status <- "singular"
    } else if (!identical(ex$status, "ok")) ex$status <- "singular"
  }
  ev <- if (all(is.finite(H_theta))) eigen(-H_theta, symmetric = TRUE, only.values = TRUE)$values else NA_real_
  fit$information_eigen <- c(min = min(ev), max = max(ev))
  fit$information_eigen_scaled <- ex$eigen
  pd <- identical(ex$status, "ok")
  fit$status <- ex$status
  if (check && !pd) {
    fit$converged <- FALSE; fit$vcov <- NULL; fit$scaling <- NULL; fit$npar_free <- NULL; fit$newton_decrement <- NA_real_
    pt_tau <- model$par[model$par$block == "tau", , drop = FALSE]                   # thresholds flagged by separation
    sep_tau <- pt_tau$name %in% (model$separation$parameters %||% character(0))
    fit$se_note <- if (fit$status == "saddle")
      sprintf("the solution is a saddle point, not a maximum (smallest eigenvalue of the scaled information matrix %.3g)", ex$eigen[["min"]])
    else if (length(hw))
      sprintf(paste0("the residual variance of %s is practically 0 (possibly a maximum at the boundary of the parameter ",
                     "space, not verified for this model), and the information matrix is not positive definite or not ",
                     "stable in that direction (smallest eigenvalue of the scaled information matrix %.3g)"),
              paste(sprintf("'%s'", hw), collapse = ", "), ex$eigen[["min"]])
    else if (any(sep_tau))
      sprintf(paste0("the information matrix is singular because of separation (smallest eigenvalue of the scaled ",
                     "information matrix %.3g): the thresholds of %s diverge together with the moderation effect, since ",
                     "the group with the extreme responses is not coded 1 against 0 (see $separation)"),
              ex$eigen[["min"]], paste(sprintf("'%s'", unique(model$items[pt_tau$item[sep_tau]])), collapse = ", "))
    else sprintf(paste0("the information matrix is singular (smallest eigenvalue of the scaled information matrix %.3g, ",
                        "largest %.3g%s): the model is not identified, or not identified by these data"),
                 ex$eigen[["min"]], ex$eigen[["max"]],
                 if (flat) "; the log-likelihood does not rise along the direction of negative curvature" else "")
    warning("Standard errors and tests are not available: ", fit$se_note, ". ",
            if (fit$status == "saddle" && "residual_correlation" %in% fit$extreme_estimates$kind)
              sub("^for", "For", .rescor_retry_advice(model, link))
            else if (fit$status == "saddle" && .pair_member_extreme(fit$extreme_estimates, model))
              sub("^for", "For", .pair_member_advice)
            else if (fit$status == "saddle" && !is.null(fit$extreme_estimates))
              "Other starting values are unlikely to help: some estimates are extreme (see $extreme_estimates)."
            else if (fit$status == "saddle") "Try other starting values (starts > 1)."
            else if (length(hw) && length(intersect(hw, model$rescor$items[model$cont[model$rescor$idx]])))
              paste0("For a member of the residual pair other starting values can reach a better solution; mofia() ",
                     "refits such fits from interior starting values when that variance is practically 0 for all ",
                     "cases or a group, or a small joint step of it and psi raises the likelihood (see ",
                     "$optimizer$pair_restart).")
            else if (length(hw)) paste0("More starting values cannot help; the data may support no residual variance ",
                                        "for that item, or the model may be misspecified.")
            else if (any(sep_tau))
              paste0("Another reference group gives them: coding the moderator so that the separated group is 1 and ",
                     "the other group 0 (for a factor, another reference level) gives an equivalent model (if every ",
                     "parameter whose baseline moves with that coding is free) in which only the moderation effects ",
                     "diverge, with standard errors for the other parameters; or remove that ",
                     "moderation, or combine groups or categories.")
            else paste0("More starting values usually cannot help (a very shallow saddle point can look like this); ",
                        "check the anchor items and the moderation.",
                        if (length(far <- .far_moderators(model)))
                          paste0(if (length(far) == 1) " Moderator " else " Moderators ",
                                 paste(sprintf("'%s'", far), collapse = ", "),
                                 if (length(far) == 1) " is far from 0 relative to its spread"
                                 else " are far from 0 relative to their spread",
                                 " (e.g. calendar years or dates), so the model may be identified but too ",
                                 "ill-conditioned for this check: centering ", if (length(far) == 1) "it" else "them",
                                 " (or standardize = TRUE) can help, but gives an equivalent model only if every ",
                                 "parameter whose baseline moves with the origin is free, so check that the centered ",
                                 "model is the one you intend.")),
            call. = FALSE)
    return(fit)
  }
  if (check && length(hw))
    warning(sprintf(paste0("The residual variance of %s is practically 0: possibly a maximum at the boundary of the ",
                           "parameter space (a Heywood case), not verified for this model. %s The data may support no ",
                           "residual variance for the item (in that group), or the model may be misspecified."),
                    paste(sprintf("'%s' (%s)", hw, hw_where[hw]), collapse = ", "),
                    if (length(held))
                      sprintf(paste0("Its information is numerically unstable, so %s %s no standard error, and the ",
                                     "other standard errors are conditional on %s held at its value."),
                              paste(hw_pars, collapse = ", "), if (length(hw_pars) == 1) "has" else "have",
                              if (length(hw) == 1) "that variance" else "those variances")
                    else sprintf("The standard errors of %s may not be meaningful.", paste(hw_pars, collapse = ", "))),
            call. = FALSE)

  # sandwich, scaling factor and Newton decrement in equilibrated coordinates, then
  # back to the parameter units: A^-1 B A^-1 = (C^-1 (B/ss') C^-1) / ss'; over the coordinates in use (all, or
  # without those held above), the others padded with zero rows and columns
  Bu <- B[use, use, drop = FALSE]; du <- dn[[1]][use]
  sandwich <- function(e) if (is.null(e$inverse)) NULL else {
    Ci <- e$Cinv; V <- Ci %*% (Bu / outer(e$s, e$s)) %*% Ci; V <- (V + t(V)) / 2 / outer(e$s, e$s)
    dimnames(V) <- list(du, du); V
  }
  sub <- function(V) { if (is.null(V)) return(NULL); F <- matrix(0, np_free, np_free, dimnames = dn); F[use, use] <- V; F }
  trace_AB <- function(e) if (is.null(e$inverse)) NA_real_ else sum(e$Cinv * (Bu / outer(e$s, e$s))) / length(use)
  red <- .info_inverse(I_red[use, use, drop = FALSE], scale = sqrt(abs(diag(I_exact)))[use])
  fit$vcov <- list(exact = list(ML = pad(sub(ex$inverse)), MLR = pad(sub(sandwich(ex)))),
                   reduced = if (is.null(red$inverse)) NULL else list(ML = pad(sub(red$inverse)), MLR = pad(sub(sandwich(red)))),
                   # the outer product of the scores estimates the information only for independent cases
                   MLF = if (is.null(model$cluster)) pad(sub(.info_inverse(Bu)$inverse)))
  fit$scaling <- c(exact = trace_AB(ex), reduced = trace_AB(red))
  fit$npar_free <- length(use)               # scaling * npar_free = trace over the free parameters (for SB tests)
  if (check) .cluster_warning(model, length(use))
  fit$information <- "exact"
  fit$se_conditional <- if (length(held)) hw_pars
  fit$newton_decrement <- if (is.null(ex$inverse)) NA_real_ else { gs <- g[use] / ex$s; 0.5 * sum(gs * (ex$Cinv %*% gs)) }
  kkt <- .bound_ok(theta, model, link, nodes, adapt, colSums(attr(ll, "scores")))   # no ascent into psi > 0
  fit$converged <- pd && is.finite(fit$newton_decrement) && fit$newton_decrement < 1e-6 && kkt
  # an interior maximum that the optimizer stopped short of (audit C10): Newton steps before reporting it
  if (polish && check && pd && !length(held) && !any(fixed) && is.finite(fit$newton_decrement) &&
      fit$newton_decrement >= 1e-6 && fit$newton_decrement < 1e-2) fit <- .newton_polish(fit)
  fit
}

# Newton steps from a fit whose information is positive definite and whose Newton decrement is above the tolerance
# but small (the optimizer stopped short; audit C10): up to five steps with the inverse information, each halved until
# the re-adapted log-likelihood rises, kept while the Newton decrement falls. Returns the improved fit (standard errors
# recomputed), or the fit itself.
.newton_polish <- function(fit, steps = 5) {
  m <- fit$model; nodes <- .mofia_nodes(fit$nq, m$D)
  for (s in seq_len(steps)) {
    if (!isTRUE(fit$newton_decrement >= 1e-6) || is.null(fit$vcov$exact$ML)) break
    d <- drop(fit$vcov$exact$ML %*% fit$gradient); l0 <- fit$loglik; a <- 1; acc <- NULL
    for (h in 0:10) {
      th <- fit$coefficients + a * d
      ad <- tryCatch(.mofia_adapt(th, m, fit$link, nodes, fit$adapt), error = function(e) NULL)
      ll <- if (is.null(ad)) NULL else .mofia_ll(th, m, fit$link, nodes, scores = TRUE, adapt = ad)
      if (!is.null(ll) && .ll_ok(ll) && as.numeric(ll) >= l0) { acc <- list(th = th, ad = ad, ll = ll); break }
      a <- a / 2
    }
    if (is.null(acc)) break
    new <- fit; new$coefficients <- acc$th; new$adapt <- acc$ad; new$loglik <- as.numeric(acc$ll)
    new$gradient <- colSums(attr(acc$ll, "scores")); new$max_abs_grad <- max(abs(new$gradient))
    new <- tryCatch(suppressWarnings(.mofia_se(new)), error = function(e) NULL)
    if (is.null(new) || !identical(new$status, "ok") || !isTRUE(new$newton_decrement < fit$newton_decrement)) break
    fit <- new
  }
  fit
}

# the residual-factor variance psi at its lower bound 0
.psi_at_bound <- function(theta, model) model$par$block == "psi" & theta <= 0

# At the bound psi = 0, the maximum may leave no ascent into psi > 0: a non-positive score, or a positive score so
# small that the gain still available in the psi direction, g^2 / (2 I) with I the (forward-difference) curvature,
# is below the tolerance of the Newton decrement (1e-6). TRUE when no parameter is at the bound.
.bound_ok <- function(theta, model, link, nodes, adapt, g, tol = 1e-6) .psi_kkt(theta, model, link, nodes, adapt, g, tol)$ok
# the same check with another (finer) rule and its adaptation at theta (TRUE when no parameter is at the bound)
.bound_finer <- function(theta, model, link, nodes, adapt) {
  if (!any(.psi_at_bound(theta, model))) return(TRUE)
  v <- .mofia_ll(theta, model, link, nodes, scores = TRUE, adapt = adapt)
  .ll_ok(v) && .bound_ok(theta, model, link, nodes, adapt, colSums(attr(v, "scores")))
}
# the same check, with the score g of psi at 0 and the curvature I (NA if not needed)
.psi_kkt <- function(theta, model, link, nodes, adapt, g, tol = 1e-6) {
  k <- which(.psi_at_bound(theta, model))
  if (!length(k)) return(list(ok = TRUE, g = NA_real_, I = NA_real_))
  gk <- unname(g[k])
  if (gk <= 0) return(list(ok = TRUE, g = gk, I = NA_real_))
  h <- .fd_steps(theta, model)[k]; th <- theta; th[k] <- h
  v <- .mofia_ll(th, model, link, nodes, scores = TRUE, adapt = adapt)
  if (!.ll_ok(v)) return(list(ok = FALSE, g = gk, I = NA_real_))
  I <- unname(-(colSums(attr(v, "scores"))[k] - gk) / h)
  list(ok = is.finite(I) && I > 0 && gk^2 / (2 * I) < tol, g = gk, I = I)
}

# Above this internal standard error of the residual correlation (exact ML information), the estimate is
# flagged as poorly determined (plan D20; threshold fixed in validation E3).
.rescor_se_note <- 0.10

# Advice for a residual correlation near +-1 (an extreme estimate, or a saddle there): a start too far out can end
# there (start study, code review F7), so a refit from a small positive psi is worth trying before concluding.
.rescor_retry_advice <- function(model, link)
  sprintf(paste0("for a residual correlation near +-1, a refit from a small positive start, e.g. start = ",
                 "c(\"psi[.rc1]\" = %.3g) (the default), can reach a higher maximum and is worth trying before ",
                 "concluding."), 0.02 * .rescor_v(model, link))

# Extreme estimates of a continuous pair member's residual variance (second re-review, S6): a start can end where that
# variance runs to 0 while the default start reaches a higher maximum (S1), so the advice that other starting values
# are unlikely to help is not given for them.
.pair_member_extreme <- function(ee, model) {
  rc <- model$rescor; if (is.null(rc) || is.null(ee)) return(FALSE)
  pt <- model$par
  any(ee$parameters %in% pt$name[pt$block %in% c("omega0", "omega") & pt$item %in% rc$idx[model$cont[rc$idx]]])
}
.pair_member_advice <- paste0("for the residual variance of a member of the residual pair, a fit from the default start ",
                              "(start = NULL) can reach a higher maximum and is worth trying before concluding.")

# the residual correlation of a fit: estimate, boundary status and the poorly-determined flag
.rescor_result <- function(fit) {
  rc <- fit$model$rescor; k <- which(fit$model$par$block == "psi")
  psi <- unname(fit$coefficients[k]); v <- .rescor_v(fit$model, fit$link)
  bound <- psi <= 0; se <- NA_real_
  V <- fit$vcov$exact$ML
  if (!bound && !is.null(V) && is.finite(V[k, k]) && V[k, k] > 0) se <- sqrt(V[k, k]) * v / (v + psi)^2
  # a boundary solution counts as such only when it is a verified constrained maximum (converged, with a positive
  # definite information matrix of the free parameters); otherwise the bound is merely where the optimizer stopped
  verified <- isTRUE(fit$converged) && identical(fit$status, "ok")
  list(items = rc$items, sign = rc$sign, factor = rc$on, rho = rc$sign * psi / (v + psi), psi = psi,
       status = if (length(fit$pair_heywood)) (if (bound) "boundary_unverified" else "unverified")
                else if (!bound) "interior" else if (verified) "boundary" else "boundary_unverified",
       # NA when not assessed: no standard error, or a point that is not a verified maximum (code review F8; re-review
       # R5: also an unfinished interior fit, whose standard error is that of a point that is not a maximum)
       poorly_determined = if (length(fit$pair_heywood) || !verified) NA else if (bound) FALSE
                           else if (is.finite(se)) se > .rescor_se_note else NA,
       verified = verified,
       se = se)
}

# ---- reparameterisation (ordered thresholds) -------------------------------------
.to_raw <- function(theta, spec) {
  raw <- theta; pt <- spec$par
  for (j in seq_len(spec$P)) {
    s <- which(pt$block == "tau" & pt$item %in% j); if (!length(s)) next
    t <- theta[s]; raw[s] <- c(t[1], log(diff(t)))
  }
  raw
}
.to_nat <- function(raw, spec) {
  theta <- raw; pt <- spec$par
  for (j in seq_len(spec$P)) {
    s <- which(pt$block == "tau" & pt$item %in% j); if (!length(s)) next
    r <- raw[s]; theta[s] <- cumsum(c(r[1], exp(r[-1])))
  }
  theta
}
.grad_raw <- function(raw, g_nat, spec) {
  g <- g_nat; pt <- spec$par
  for (j in seq_len(spec$P)) {
    s <- which(pt$block == "tau" & pt$item %in% j); if (!length(s)) next
    ts <- rev(cumsum(rev(g_nat[s])))
    g[s] <- c(ts[1], exp(raw[s][-1]) * ts[-1])
  }
  g
}

# ---- continuous items in standardized units during the optimization --------------------
# The optimizer's tolerances are absolute (log-likelihood units, parameter steps), so continuous items in large or
# small units (reaction times in ms, income) stopped short of the maximum: restarting did not help, and the fit was
# reported as not converged. mofia() therefore optimizes the model for the standardized items y* = (y - m) / s (m, s:
# mean and SD of the observed values) and maps the solution back. For this model that is an affine change of
# parameters and exact: nu0 = m + s nu0*, intercept moderation beta = s beta*, loadings lambda = s lambda* / f,
# omega0 = omega0* + 2 log s; residual-variance moderation is unchanged. Under marker identification a continuous
# marker's loading is fixed at 1, so its factor is rescaled with it (eta* = eta / f, f = the marker's s): factor-mean
# moderation gamma = f gamma*, delta0 = delta0* + 2 log f, and linear factor covariances scale by f_d f_e (Fisher-z
# correlations and variance moderation are unchanged). Categorical items and their thresholds are not affected. The
# log-likelihoods differ by the Jacobian, ll = ll* - sum over observed continuous responses of log s. The posterior of
# each person's standardized factors (the adaptation of the quadrature) is the same in both parameterizations.
# Returns NULL without continuous items; otherwise the standardized model, the map (theta = J theta* + shift, named by
# parameter) and ll_shift.
# The item means m and SDs s of the continuous items, the marker scales f, and the Jacobian J of the map to the items'
# own units (theta = J theta* + shift; see .cont_scaling), named by parameter; NULL without continuous items. With
# full = FALSE only J (used for the finite-difference steps, .fd_steps).
.unit_jacobian <- function(model, full = FALSE) {
  if (!any(model$cont)) return(NULL)
  P <- model$P; m <- numeric(P); s <- rep(1, P)
  for (j in which(model$cont)) {
    y <- model$Y[!is.na(model$Y[, j]), j]; m[j] <- mean(y); s[j] <- stats::sd(y)
  }
  s[!is.finite(s) | s <= 0] <- 1
  f <- rep(1, model$D)
  if (identical(model$identification, "marker"))
    for (d in seq_along(model$markers)) if (model$cont[model$markers[[d]]]) f[d] <- s[model$markers[[d]]]
  pt <- model$par; b <- pt$block; j <- pt$item; d <- pt$factor
  J <- rep(1, nrow(pt))
  k <- b == "nu0";                     J[k] <- s[j[k]]
  k <- b == "beta";                    J[k] <- s[j[k]]
  k <- b %in% c("lambda0", "lambda1"); J[k] <- s[j[k]] / f[d[k]]
  k <- b == "gamma";                   J[k] <- f[d[k]]
  k <- b %in% c("r0", "r1")
  if (identical(model$cov_param, "linear") && any(k)) {
    pr <- model$pairs[pt$pair[k], , drop = FALSE]; J[k] <- f[pr[, 1]] * f[pr[, 2]]
  }
  J <- stats::setNames(J, pt$name)
  if (full) list(m = m, s = s, f = f, J = J) else J
}
.cont_scaling <- function(model) {
  if (!any(model$cont)) return(NULL)
  u <- .unit_jacobian(model, full = TRUE); m <- u$m; s <- u$s; f <- u$f
  pt <- model$par; b <- pt$block; j <- pt$item; d <- pt$factor
  J <- rep(1, nrow(pt)); shift <- numeric(nrow(pt))
  k <- b == "nu0";                     J[k] <- s[j[k]]; shift[k] <- m[j[k]]
  k <- b == "beta";                    J[k] <- s[j[k]]                # 1 for categorical items
  k <- b %in% c("lambda0", "lambda1"); J[k] <- s[j[k]] / f[d[k]]
  k <- b == "omega0";                  shift[k] <- 2 * log(s[j[k]])
  k <- b == "gamma";                   J[k] <- f[d[k]]
  k <- b == "delta0";                  shift[k] <- 2 * log(f[d[k]])
  k <- b %in% c("r0", "r1")
  if (identical(model$cov_param, "linear") && any(k)) {
    pr <- model$pairs[pt$pair[k], , drop = FALSE]; J[k] <- f[pr[, 1]] * f[pr[, 2]]
  }
  std <- model
  for (jj in which(model$cont)) std$Y[, jj] <- (model$Y[, jj] - m[jj]) / s[jj]
  nobs <- colSums(!is.na(model$Y))
  list(model = std, J = stats::setNames(J, pt$name), shift = stats::setNames(shift, pt$name),
       ll_shift = -sum(nobs[model$cont] * log(s[model$cont])))
}
.from_std <- function(theta, sc) theta * sc$J[names(theta)] + sc$shift[names(theta)]
.to_std   <- function(theta, sc) (theta - sc$shift[names(theta)]) / sc$J[names(theta)]

.mofia_start <- function(spec, link = "logit") {
  pt <- spec$par; theta <- numeric(nrow(pt)); names(theta) <- pt$name
  q <- if (link == "logit") stats::qlogis else stats::qnorm
  for (j in seq_len(spec$P)) {
    if (isTRUE(spec$cont[j])) next
    y <- spec$Y[, j]; y <- y[!is.na(y)]
    # cumulative proportions with a continuity correction, (count + 0.5) / (n + 1): every category is observed (see
    # mofia_model()), so they are strictly decreasing and the start thresholds strictly increasing, also when the
    # outermost categories are rare (clamping the proportions at 0.001 and 0.999 made two rare categories tie)
    cum <- (vapply(seq_len(spec$K[j] - 1), function(k) sum(y >= k), 1) + 0.5) / (length(y) + 1)
    theta[pt$block == "tau" & pt$item %in% j] <- -q(cum) * 1.2
  }
  theta[pt$block == "lambda0"] <- if (link == "logit") 1 else 0.6
  for (j in which(spec$cont)) {
    y <- spec$Y[, j]; v <- stats::var(y, na.rm = TRUE)
    theta[pt$block == "nu0" & pt$item %in% j] <- mean(y, na.rm = TRUE)
    theta[pt$block == "omega0" & pt$item %in% j] <- log(v / 2)
    theta[pt$block == "lambda0" & pt$item %in% j] <- sqrt(v / 2)
  }
  if (spec$D >= 2) theta[pt$block == "r0"] <- 0.3
  # psi: 0.02 v for every pair (rho about .02), so that the fit grows the pair from near the model without it. From
  # 0.2 v, the first outer iteration's frozen rule overstated the likelihood at large psi for strong continuous pairs,
  # and the fit ended far out at |rho| -> 1, not converged (start study and review of 15 Dec 2026). Categorical pairs
  # reached the same optimum from either start in the start study (60 data sets at rho 0, .5 and .85) and in the
  # review's matched fits, but not always: in one ordinal case of the review (N = 125, 15 nodes without the
  # quadrature check) 0.2 v ended singular at rho .9999997 and 0.02 v converged.
  if (!is.null(spec$rescor))
    theta[pt$block == "psi"] <- 0.02 * .rescor_v(spec, link)
  theta
}
