# Model specification -----------------------------------------------------------

#' Specify a moderated factor model
#'
#' Sets up a moderated (nonlinear) factor model: which items load on which
#' factors, which moderators act on which item and factor parameters, and how
#' the model is identified. The result is passed to [mofia()] for estimation.
#'
#' @section Model:
#' For person \eqn{i} with moderator values \eqn{x_i} (no intercept column),
#' factors \eqn{\eta_i \mid x_i \sim N(\mu_i, \Sigma_i)} with
#' \itemize{
#'   \item factor means \eqn{\mu_{id} = x_i'\gamma_d} (baseline mean 0);
#'   \item factor variances \eqn{\sigma^2_{id} = \exp(\delta_{0d} + x_i'\delta_d)},
#'     where \eqn{\delta_{0d} = 0} under variance identification;
#'   \item factor correlations \eqn{\rho_i = \tanh(\zeta_0 + x_i'\zeta_1)}
#'     (`cov_param = "fisherz"`) or covariances \eqn{\psi_i = c_0 + x_i'c_1}
#'     (`cov_param = "linear"`).
#' }
#' Item \eqn{j} has loadings \eqn{\lambda_{ijd} = \lambda_{0jd} + x_i'\lambda_{1jd}}
#' and a moderator shift \eqn{\nu_{ij} = x_i'\beta_j}. For a categorical item
#' (binary or ordinal) with \eqn{K} categories,
#' \deqn{P(y_{ij} \ge k \mid \eta_i) = F(\nu_{ij} + \lambda_{ij}'\eta_i - \tau_{jk}),}
#' with \eqn{F} the logistic or standard normal distribution function, so a
#' positive \eqn{\beta} shifts all thresholds of the item down (uniform DIF).
#' By default this is the only threshold moderation. The optional
#' spacing model below also allows the distances between adjacent thresholds
#' to vary. A test of \eqn{\beta} alone concerns only their average location.
#' A continuous item is normal with mean \eqn{\nu_{0j} + \nu_{ij} + \lambda_{ij}'\eta_i}
#' and residual variance \eqn{\exp(\omega_{0j} + x_i'\omega_j)}.
#'
#' @section Ordinal threshold spacing:
#' An item with \eqn{K \ge 3} observed categories has \eqn{K-1} thresholds and
#' \eqn{K-2} gaps. For gap \eqn{k}, between thresholds \eqn{k-1} and \eqn{k},
#' let \eqn{d_k = \tau_k - \tau_{k-1}} be the gap at the moderator origin.
#' The gap at \eqn{x} is \eqn{d_k + x'g_k} for `"linear"` and
#' \eqn{d_k \exp(x'g_k)} for `"loglinear"`. The thresholds are reconstructed
#' from these gaps so their average, before the common shift, remains the
#' average of the baseline thresholds. Thus the effective average threshold
#' changes by \eqn{-x'\beta}. Setting all \eqn{g_k} to zero recovers the
#' common-shift model. With a binary moderator, free shift and gap effects allow
#' any two ordered sets of thresholds at moderator values 0 and 1.
#'
#' Linear gaps must stay positive at the fitted moderator values and can cross
#' zero when extrapolating. Loglinear gaps are positive for every finite linear
#' predictor in exact arithmetic. Their slopes are log gap ratios per unit of
#' the moderator. These two forms generally differ for continuous moderators.
#'
#' The design of the gap effects, including an intercept, must have full rank
#' among respondents to the item. When each distinct spacing profile has its
#' own free gaps (a saturated design), an empty interior category permits its
#' two cutpoints to move together without changing their average. The fit then
#' lacks a unique interior optimum. Empty tails are checked as well. These
#' checks are sufficient to flag some failures and cannot detect every form
#' of separation. In particular, sparse or empty categories within a group of
#' a more complex design warrant checking the fitted gaps and their sensitivity.
#'
#' @section Specifying moderation:
#' Item-level moderation (`loading_moderation`, `threshold_moderation`, `resvar_moderation`) can be
#' given as `FALSE`/`NULL` (none), `TRUE` (all items by all moderators), a
#' character vector of item names (these items, by all moderators), a named
#' list mapping items to moderators (e.g. `list(item3 = "age")`), or a logical
#' items x moderators matrix. `loading_moderation` also accepts an items x factors x
#' moderators array. Moderators are named by their columns (`$moderators` of
#' the model) or, with a moderator formula, by its terms: a factor `AgeGroup`
#' stands for all its dummy columns, an interaction `Age:Male` for its column(s).
#' To moderate all items except a few anchors, give `TRUE`
#' together with `anchors`, e.g. `threshold_moderation = TRUE, anchors = "item1"`.
#'
#' Factor-level moderation (`mean_moderation`, `var_moderation`) can be `TRUE`/`FALSE`, a
#' character vector of moderators (applied to all factors), a named list
#' mapping factors to moderators, or a logical factors x moderators matrix.
#' `cor_moderation` can be `TRUE`/`FALSE`, a character vector of moderators (applied
#' to all factor pairs), or a logical pairs x moderators matrix.
#'
#' Matrices and arrays must have exactly the model's dimensions. If they carry
#' dimension names (items, factors, moderators, factor pairs such as
#' `"f1,f2"`), these must match the model's names and are used to align the
#' entries; without names the entries are taken in the model's order. Nothing is
#' recycled.
#'
#' @section Identification:
#' Fixing the baseline factor mean and variance (or a marker loading) does not
#' identify every moderation pattern. If a factor's mean and the
#' threshold locations or intercepts of *all* its items depend on the same moderator, a
#' shift of the factor mean cannot be told apart from equal shifts of all
#' items; likewise for the factor variance and *all* loadings. Keep at least
#' one anchor item per factor and moderator whose parameters are not moderated.
#'
#' Patterns that are exactly unidentified are refused with an error. For the
#' factor mean this includes models whose loadings are moderated as well, when
#' the products of the loading moderators with the mean moderators are
#' themselves absorbed by the threshold moderation: for a binary moderator
#' \eqn{z}, \eqn{\gamma \to \gamma + c} and
#' \eqn{\beta_j \to \beta_j - c(\lambda_{0j} + \lambda_{1j})} leave the
#' likelihood unchanged because \eqn{z^2 = z} (likewise for binary moderators
#' and all their interactions, or for `x` and `I(x^2)` both moderating the
#' thresholds). Patterns identified only through the moderated loadings (a
#' mean shift that is absorbed unless those loading effects are not zero), or
#' only through the functional form of the moderation (for example,
#' exponential variance against linear loadings for a continuous moderator)
#' give a warning. Such a model can be fitted without any sign of trouble
#' (converged, positive definite information), but tests of the parameters
#' concerned can reject a true null hypothesis far too often, Wald tests more
#' than likelihood-ratio tests (the vignette reports a simulation). Keep an
#' anchor item. These checks look at each factor separately and are
#' sufficient conditions, not a proof of identification: [mofia()]
#' additionally checks that the information matrix at the solution is positive
#' definite. Which items are invariant is an
#' assumption: choosing anchors from the same data (for example with
#' [mofia_score_test()]) and then testing on those data is a form of
#' post-selection inference.
#'
#' Cases without any observed item response are removed with a warning (they
#' do not contribute to the likelihood). Cases with some observed responses
#' contribute the likelihood of their observed items (missing at random).
#'
#' @section Parameter names:
#' `tau[item,k]` thresholds; `nu0[item]` intercepts of continuous items;
#' `lambda0[item,factor]` baseline loadings; `lambda1[item,factor,moderator]`
#' loading moderation; `beta[item,moderator]` threshold/intercept moderation
#' (DIF); `gap[item,k,moderator]` slope of the gap (or log gap) ending at
#' threshold `k`; `omega0[item]`, `omega[item,moderator]` log residual variances of
#' continuous items; `gamma[factor,moderator]` factor-mean moderation;
#' `delta0[factor]` baseline log factor variance (marker identification only);
#' `delta[factor,moderator]` factor-variance moderation; `zcor0[f1,f2]`,
#' `zcor1[f1,f2,moderator]` Fisher-z factor correlation (or `cov0`, `cov1` for
#' the linear covariance); `psi[.rc1]` the variance of the residual factor of a
#' residual correlation (see *Residual correlation*).
#'
#' @section Residual correlation:
#' `rescor = list(items = c("i", "j"), sign = 1)` adds a residual correlation
#' between two items (categorical, continuous, or one of each) as part of the
#' model definition. It is represented by a residual factor `.rc1` with mean 0,
#' correlations 0 with all other factors, no moderation and variance
#' \eqn{\psi \ge 0}, estimated on its natural scale (`psi[.rc1]`;
#' \eqn{\psi = 0} is the model without the pair). A categorical item loads on
#' `.rc1` with a loading fixed at 1 (item i) or `sign` (item j); its loadings
#' and thresholds are conditional on `.rc1`. A continuous item keeps its total
#' residual variance \eqn{T} as its parameter (`omega0`, `omega`, moderated as
#' without the pair) and loads on `.rc1` with \eqn{s_k\sqrt{T/(v + \psi)}}
#' (\eqn{s_k} = 1 or `sign`), its remaining residual variance being
#' \eqn{T v/(v + \psi)}. For every kind of pair, the residual correlation,
#' conditional on the substantive factors and moderators (with `.rc1`
#' integrated out), is
#' \deqn{\rho = s\,\psi / (v + \psi),}
#' with \eqn{s} the declared sign and \eqn{v} the variance of the link's error
#' (\eqn{\pi^2/3} for logit, 1 for probit) if the pair has a categorical item,
#' and \eqn{v = 1} for two continuous items; see [mofia_rescor()]. It is the
#' correlation of the items' residuals (latent-response residuals for
#' categorical items); with a moderated residual variance the correlation stays
#' constant and the covariance can vary. It does not depend on the units of a
#' continuous item. Its sign depends on the items' coding: reversing the coding
#' of one item reverses it (a correlation of 0 stays 0), reversing both keeps
#' it. The sign is part of the specification. With the probit link, and for two
#' continuous items, the residual factor changes only the pair's dependence, so
#' the estimate is 0 if the data show no dependence in the declared direction.
#' With the logit link, adding the normal residual factor to a categorical
#' item's logistic error also makes its latent response slightly less logistic
#' (a logistic-normal mixture). A pair with a categorical item can therefore keep
#' a small estimate of the declared sign even when the data show no dependence in
#' that direction: such an estimate can reflect the shape of the latent response
#' rather than a residual dependence. Comparing it with the probit link, or with
#' the other sign, shows which it is.
#'
#' A wrong sign can be costly when the dependence is strong. The fit is then
#' pulled to the bound \eqn{\psi = 0}, the model without the pair, and can end
#' there; with a strong
#' dependence that model can be degenerate: a categorical pair item's loading
#' can diverge (the item absorbs the dependence), or a continuous pair item's
#' residual variance can go to 0. The other parameters then do not settle at
#' \eqn{\psi = 0}, and the fit can take very long (refits with ever finer
#' quadrature) and end not converged or with status `"boundary_unverified"`.
#' In checks with a residual correlation of .85, the fits of pairs with a
#' categorical item declared with the wrong sign (three mixed and two ordinal
#' pairs) were stopped by a time limit of 6 minutes, so their final status is
#' not known; with the version before continuous pairs, one such ordinal pair
#' was still running after 20 minutes. Pairs of continuous items, and pairs with
#' a residual correlation of .5, ended at the bound within seconds. A start at
#' \eqn{\psi = 0} (`start` in [mofia()]) can do the same with the right sign;
#' fits from the default start (\eqn{\psi = 0.02 v}) with the right sign did not.
#' With a continuous item in the pair, a start at \eqn{\psi = 0} can also end
#' at a misleading interior estimate, with that item's residual variance at 0
#' (where its loading on `.rc1` is 0 too, so the pair's covariance vanishes; a
#' categorical partner's latent variance \eqn{v + \psi} still changes): [mofia()]
#' then refits from interior starting values and keeps the higher fit, when that
#' variance is practically 0 for all cases (or a group), or, checked case by case
#' (a log-variance moderated by a continuous moderator can put the item near 0
#' for some cases only), when a small joint step of \eqn{\psi} and that variance
#' raises the likelihood. Isolated cases near 0 where the step does not raise it
#' (e.g. at a maximum) trigger no refit. If the item is still at 0, or the step
#' still raises the likelihood, the fit is not a verified maximum (status
#' `"unverified"`, or `"boundary_unverified"` at the bound; see
#' [mofia_rescor()]). A fit from a supplied `start` that ends at or near
#' \eqn{\psi = 0} is also compared once with a fit from the default start (see
#' `start` in [mofia()]). If a fit with a pair is slow or ends unverified, check
#' the declared sign against the items' coding.
#'
#' `mofia_model()` checks a support under which the residual correlation is
#' identified (given an identified model without the pair and anchors that are
#' related to the factor): both items load on the same factor F only; F has at least two further items that load on F only ("pure
#' anchors"; other items of F may cross-load); and some cases observe both items
#' and the same two pure anchors together (the count reported is the largest
#' over pairs of pure anchors). The rule is sufficient, not necessary: some
#' models outside it are identified, but with fewer items, cross-loading anchors
#' or never-observed combinations a model can be unidentified even with complete
#' data, so they are refused. Violations are errors of class
#' `"mofia_rescor_error"` (field `reason`); fewer than 50 such cases give a
#' warning of class `"mofia_rescor_warning"`. Identification is not precision:
#' with weakly related anchors the estimate can be poorly determined, which
#' [mofia_rescor()] flags. Choosing the pair from the same data (for example
#' from observed-minus-implied residual correlations, which are descriptive and
#' not the same quantity) makes later inference conditional on that choice.
#'
#' @param data A data frame containing the items and moderators. Categorical
#'   items are integer-coded or ordered factors (taken by the order of their
#'   levels); continuous items are numeric, with at least two distinct observed
#'   values. Infinite item values are an error (recode them as `NA`).
#' @param items Character vector of item names. Can be omitted when `loadings`
#'   is a named list.
#' @param moderators The moderators: a character vector of numeric columns, or
#'   a one-sided formula such as `~ age + gender + age:gender + I(age^2)`. With a
#'   formula, factor and character variables are dummy-coded against their first
#'   level (treatment contrasts, also for ordered factors and whatever
#'   `options("contrasts")` says; levels without cases are dropped), and
#'   interactions and transformations are allowed; the resulting
#'   model-matrix columns are the moderators (a comma in a column name, as in
#'   `poly(age, 2)1`, becomes a semicolon). Data-dependent transformations such
#'   as `scale()` or `poly()` keep the values learned from the fitted data when
#'   new data are predicted; expressions inside `I()`, e.g. `I(x - mean(x))`,
#'   are evaluated on the new data, as in base R (see [predict.mofia()]):
#'   compute such columns in the data with the training constants. Cases with
#'   missing moderator values are removed
#'   with a warning; moderators must be finite, non-constant and not linearly
#'   dependent.
#' @param loadings Which items load on which factors: a named list mapping
#'   factor names to item names (e.g. `list(f1 = c("y1", "y2"), f2 = ...)`), a
#'   logical items x factors matrix, or measurement syntax as in `model`. `NULL`
#'   (and no `model`) gives one factor measured by all items.
#' @param factors Factor names; taken from `loadings` when it is a list.
#' @param loading_moderation,threshold_moderation Moderation of loadings and of
#'   thresholds/intercepts; see *Specifying moderation*. Default: none.
#' @param mean_moderation,var_moderation Moderation of factor means and variances. Default:
#'   all moderators.
#' @param cor_moderation Moderation of the factor correlations (two or more factors;
#'   with one factor any moderation requested here is an error). Default: none.
#' @param cov_param `"fisherz"` (moderated correlation on the Fisher-z scale,
#'   recommended) or `"linear"` (linearly moderated covariance).
#' @param identification `"variance"`: baseline factor variances fixed to 1 and
#'   all loadings free. `"marker"`: one loading per factor fixed to 1 and the
#'   baseline log variance `delta0` estimated.
#' @param markers With `identification = "marker"`: one item per factor whose
#'   loading is fixed to 1 (it must not be moderated), named by factor (e.g.
#'   `c(f1 = "y1", f2 = "y4")`) or, unnamed, in the order of the factors.
#'   Default: the first item with an unmoderated loading.
#' @param continuous Which items are continuous (normal): their names, or
#'   `TRUE` for all items. All other items are categorical (binary or ordinal;
#'   any integer coding). Note that this is the reverse of lavaan's `ordered`:
#'   by default every item is categorical.
#' @param resvar_moderation Moderation of the residual variances of continuous items.
#' @param standardize Standardize continuous moderators (z-scores) before the
#'   model is built? `TRUE` standardizes all continuous moderator variables
#'   (those with more than two distinct values), a character vector only the
#'   named ones. Baseline parameters then refer to a person at the mean, and
#'   moderation effects are per standard deviation. New data for [predict()] and
#'   plots are given on the original scale.
#' @param sparse Warn when a category of a categorical item has fewer than this
#'   many responses (0 = never). Categories never chosen are always reported.
#' @param experimental_cor With three or more factors, moderated correlations
#'   are refused unless `TRUE`: independent pairwise Fisher-z correlations do
#'   not guarantee a positive-definite correlation matrix for all moderator
#'   values, and this case is not methodologically established. The residual
#'   factor of `rescor` does not count (its correlations are fixed at 0).
#' @param rescor A residual correlation between two items:
#'   `list(items = c("i", "j"), sign = 1)` with `sign` 1 (positive, default) or
#'   -1 (negative). One pair (categorical or continuous items), variance identification; see
#'   *Residual correlation*.
#' @param model The factors in lavaan-style measurement syntax, e.g.
#'   `"f1 =~ y1 + y2 + y3; f2 =~ y4 + y5"` (statements separated by `;` or new
#'   lines). Items are then taken from the syntax. The same as giving the string
#'   as `loadings`; give one of the two.
#' @param anchors Names of anchor items: items whose loadings and
#'   average thresholds or intercepts do not depend on the moderators. With
#'   `loading_moderation = TRUE` or `threshold_moderation = TRUE`, all items except the
#'   anchors are moderated; an anchor that `loading_moderation` or `threshold_moderation`
#'   names explicitly is an error. With marker identification, each factor's
#'   default marker is its first anchor. Residual variances (`resvar_moderation`)
#'   and explicitly selected spacing effects can still vary. See
#'   *Identification* and [mofia_invariance()].
#' @param threshold_spacing `"constant"` (default), `"linear"` or `"loglinear"`.
#'   See *Ordinal threshold spacing* for the interpretation and restrictions.
#' @param spacing_moderation With nonconstant spacing, `NULL` follows
#'   `threshold_moderation` for ordinal items with at least three observed
#'   categories, after excluding anchors. `TRUE` selects all such items,
#'   including anchors. To choose a subset, give item names, a named list
#'   or an items by moderators matrix as for `threshold_moderation`. Each
#'   selected item and moderator contributes one slope for every gap.
#'   `FALSE` selects none. Spacing slopes require nonconstant
#'   `threshold_spacing` and cannot be specified for binary or continuous items.
#'   [mofia_invariance()] has the opposite default: there the anchors' gaps
#'   vary too, and an anchor keeps only its loading and average threshold
#'   invariant.
#' @param cluster Clustered data (e.g. students in schools): the name of a
#'   column of `data`, or a vector with one value per row of `data`, that
#'   identifies the clusters. The model and its likelihood stay those of
#'   independent cases, so on the same fitted cases the estimates do not
#'   change (cases with a missing cluster value are removed, which can change
#'   the fitted cases). Every case contributes once, so larger clusters weigh
#'   more; the model does not separate within- and between-cluster structures.
#'   The robust (MLR) standard errors, the Satorra-Bentler tests of
#'   [mofia_lrt()], and the MLR versions of [mofia_wald()] and
#'   [mofia_score_test()] then treat the clusters, not the cases, as
#'   independent (Muthén & Satorra, 1995; as `TYPE = COMPLEX` in Mplus): the
#'   meat of the sandwich is the cross-product of the cluster sums of the
#'   per-person scores, centered at their mean, times \eqn{G/(G-1)} for \eqn{G}
#'   clusters. It has rank at most \eqn{G-1}, so a joint Wald or score test of
#'   \eqn{q} parameters needs more than \eqn{q} clusters (otherwise its robust
#'   version is not computed), and with at most as many
#'   clusters as free parameters a warning is given. With few clusters (fewer
#'   than about 50) the robust standard errors tend to be too small. ML
#'   (model-based) standard errors and tests, MLF standard errors (not
#'   computed) and the unscaled likelihood ratio test assume independent cases,
#'   as do the factor scores of [predict.mofia()] and the data simulated by
#'   [mofia_simulate()]. AIC and BIC are not adjusted either: they treat the
#'   cases as independent, and BIC uses the number of cases, not of clusters,
#'   as its sample size (`print()` and [anova.mofia()] note this).
#' @param loading_mod,threshold_mod,mean_mod,var_mod,cor_mod,resvar_mod
#'   Deprecated names of `loading_moderation`, `threshold_moderation`,
#'   `mean_moderation`, `var_moderation`, `cor_moderation` and
#'   `resvar_moderation` (still accepted, with a warning).
#'
#' @return An object of class `mofia_model`. Among its components:
#'   \describe{
#'     \item{`threshold_spacing`, `spacing_mod`}{The spacing form and the
#'       logical items by moderators matrix of selected spacing effects.}
#'     \item{`spacing_issues`}{A data frame of spacing support warnings,
#'       empty when none are found. Warnings of class `"mofia_spacing_warning"`
#'       and errors of class `"mofia_spacing_error"` carry the diagnostics in
#'       `$issues`.}
#'     \item{`cases`}{Which input rows were fitted: `index` (positions in
#'       `data`, in the order of the fitted cases), `names` (their row names),
#'       `n_input` (rows of `data`), `excluded_moderator`, `excluded_cluster`
#'       and `excluded_response` (positions of the cases removed for missing
#'       moderator values, for a missing cluster value and for having no
#'       observed item response).}
#'     \item{`cluster`}{With clustered data: `name` (the column, or
#'       `"cluster"` for a vector), `id` (the cluster of each fitted case, as
#'       integers 1 to `G`), `G` (the number of clusters) and `sizes` (the
#'       number of fitted cases per cluster); otherwise `NULL`.}
#'     \item{`rescor`}{For a residual correlation: the items, the sign, the factor
#'       (`on`), the pure anchors and the number of cases that observe both items
#'       and two pure anchors (`n_quartet`); otherwise `NULL`.}
#'     \item{`identification_issues`}{A data frame (columns `factor`,
#'       `parameter`, `moderators`, `status`, `message`) of the patterns that are
#'       identified only weakly (`status` `"identified_by_loading_moderation"`,
#'       `"identified_by_moderation"` or `"identified_by_functional_form"`, e.g.
#'       a single factor with two indicators whose loadings are identified only
#'       through moderation or the logistic link); empty if there are none. The
#'       same data frame is attached as `$issues` to the warning (class
#'       `"mofia_identification_warning"`) and, for exactly unidentified
#'       patterns (`status` `"not_identified"`), to the error (class
#'       `"mofia_identification_error"`), so that callers can handle them
#'       without parsing messages.}
#'     \item{`separation`}{Groups of cases in which a categorical item has all
#'       its observed responses in its lowest or in its highest category, while
#'       the item's thresholds can move that group alone (separation), and the
#'       coefficients this takes from the model. Groups are sought among the
#'       distinct values of the item's two-valued threshold moderators and of
#'       their combinations: a group of a binary moderator, or a level of a
#'       factor, the reference level included. When a single moderator with more
#'       than two values moderates the item's thresholds, separation along it is
#'       also found: the item's categories in order along the moderator without
#'       overlap (values where adjacent categories meet are allowed); then the
#'       item's thresholds and the effect diverge, and its loadings are judged
#'       on the cases at the meeting values. These are sufficient conditions: a
#'       direction that moves several groups together (e.g. one group to its
#'       highest and another to its lowest category), or separation along a
#'       moderator when further moderators also moderate the item's thresholds,
#'       is not detected. A data frame with one row
#'       per parameter (`item`, `moderator`, `evidence`, `parameters`, `source`,
#'       `role`), `NULL` if there are none. [mofia()] reports it with a
#'       warning. The likelihood then has no finite maximum: the group's
#'       threshold location moves outward without bound, and in the limit its
#'       responses to the item carry no information. Role `"diverges"`: the
#'       threshold moderation effect, and the item's thresholds when the other
#'       group is not coded 0 (e.g. when the separated group is the reference
#'       level of a factor, or the moderator is coded 1/2). Role
#'       `"not_informed"`: loading coefficients of the item that only the
#'       separated group informed, e.g. its loading moderation by that
#'       moderator. Which coefficients are flagged follows from the item's
#'       design on the cases outside the separated group, so interactions and
#'       other moderators are covered; a combination of flagged coefficients can
#'       still be estimable (such as the other group's loading). No standard
#'       error, test or interval is given for flagged parameters. When the
#'       thresholds are flagged, the information matrix is singular and the fit
#'       has no standard errors at all (a limitation until the fit of the
#'       limiting model is added); coding the moderator so that the separated
#'       group is 1 and the other 0, or choosing another reference level for a
#'       factor, gives an equivalent model in which only the moderation effects
#'       are flagged. An extreme group of a
#'       moderator that moderates the item's loading but not its thresholds is
#'       not separation; `mofia_model()` warns about it.}
#'   }
#' @seealso [mofia()], [mofia_drop()]
#' @examples
#' data(parabelief)
#' m <- mofia_model(parabelief,
#'   loadings = list(EHA = c("HealingHands", "LifeCoursePossessions", "Graphology",
#'                           "Dowsing", "MindReading", "Willpower",
#'                           "SeeingFuture", "SeeingEvents"),
#'                   UB = c("SpiritsGhosts", "GnomesElves", "Aliens",
#'                          "DevilPossession", "Sorcery", "HauntedPlaces")),
#'   moderators = c("Age", "Male"),
#'   threshold_moderation = c("Dowsing", "DevilPossession"), cor_moderation = TRUE)
#' m
#'
#' # the same, with measurement syntax and a moderator formula
#' m2 <- mofia_model(parabelief,
#'   model = "EHA =~ HealingHands + LifeCoursePossessions + Graphology + Dowsing +
#'                      MindReading + Willpower + SeeingFuture + SeeingEvents
#'               UB =~ SpiritsGhosts + GnomesElves + Aliens + DevilPossession +
#'                     Sorcery + HauntedPlaces",
#'   moderators = ~ Age * Male, threshold_moderation = c("Dowsing", "DevilPossession"),
#'   cor_moderation = TRUE)
#' m2$moderators
#'
#' # not identified: the factor means and all thresholds depend on Age and Male
#' try(mofia_model(parabelief, loadings = list(UB = c("SpiritsGhosts", "Aliens",
#'                 "Sorcery")), moderators = c("Age", "Male"), threshold_moderation = TRUE))
#' # identified with an anchor: all thresholds except those of SpiritsGhosts
#' mofia_model(parabelief, model = "UB =~ SpiritsGhosts + Aliens + Sorcery",
#'             moderators = c("Age", "Male"), threshold_moderation = TRUE,
#'             anchors = "SpiritsGhosts")
#' @export
mofia_model <- function(data, items = NULL, moderators = NULL, loadings = NULL, factors = NULL,
                        loading_moderation = NULL, threshold_moderation = NULL,
                        mean_moderation = TRUE, var_moderation = TRUE, cor_moderation = FALSE,
                        cov_param = c("fisherz", "linear"),
                        identification = c("variance", "marker"), markers = NULL,
                        continuous = NULL, resvar_moderation = NULL, standardize = FALSE,
                        sparse = 5, experimental_cor = FALSE, rescor = NULL, model = NULL, anchors = NULL,
                        loading_mod, threshold_mod, mean_mod, var_mod, cor_mod, resvar_mod,
                        threshold_spacing = c("constant", "linear", "loglinear"), spacing_moderation = NULL,
                        cluster = NULL) {
  cov_param <- match.arg(cov_param); identification <- match.arg(identification)
  threshold_spacing <- match.arg(threshold_spacing)
  # the names before 0.2 (`threshold_mod` etc.): still accepted, with a deprecation warning
  dep <- c(loading_mod = "loading_moderation", threshold_mod = "threshold_moderation", mean_mod = "mean_moderation",
           var_mod = "var_moderation", cor_mod = "cor_moderation", resvar_mod = "resvar_moderation")
  given <- names(as.list(match.call())[-1])
  old <- intersect(names(dep), given)
  both <- old[dep[old] %in% given]
  if (length(both)) stop(sprintf("Give '%s' only (the new name of '%s'), not both.", dep[both[1]], both[1]), call. = FALSE)
  if (length(old))
    warning(sprintf("%s of mofia_model() %s deprecated; use %s instead.",
                    paste(sprintf("'%s'", old), collapse = ", "), if (length(old) == 1) "is" else "are",
                    paste(sprintf("'%s'", dep[old]), collapse = ", ")), call. = FALSE)
  # below, the old names are the local names of the specifications
  loading_mod <- if ("loading_mod" %in% old) loading_mod else loading_moderation
  threshold_mod <- if ("threshold_mod" %in% old) threshold_mod else threshold_moderation
  mean_mod <- if ("mean_mod" %in% old) mean_mod else mean_moderation
  var_mod <- if ("var_mod" %in% old) var_mod else var_moderation
  cor_mod <- if ("cor_mod" %in% old) cor_mod else cor_moderation
  resvar_mod <- if ("resvar_mod" %in% old) resvar_mod else resvar_moderation
  if (!is.null(anchors) && (!is.character(anchors) || !length(anchors) || anyNA(anchors)))
    stop("'anchors' must be a character vector of item names.", call. = FALSE)
  if (!is.null(model)) {
    if (!is.null(loadings)) stop("Give the factors either as 'model' or as 'loadings', not both.", call. = FALSE)
    if (!is.character(model) || length(model) != 1 || !grepl("=~", model, fixed = TRUE))
      stop("'model' must be one string of measurement syntax, such as \"f1 =~ y1 + y2 + y3\"; ",
           "give a list or a matrix as 'loadings'.", call. = FALSE)
    loadings <- model
  }
  if (!is.data.frame(data)) data <- as.data.frame(data)
  n_input <- nrow(data); input_names <- rownames(data)

  # ---- items, factors and the loading pattern ----
  if (is.character(loadings) && length(loadings) == 1 && grepl("=~", loadings, fixed = TRUE))
    loadings <- .parse_loadings(loadings)
  if (is.list(loadings) && !is.data.frame(loadings)) {
    if (is.null(names(loadings)) || any(names(loadings) == "")) stop("'loadings' must be a named list (factor = items).")
    if (anyDuplicated(names(loadings))) stop("Duplicated factor names in 'loadings'.")
    if (is.null(factors)) factors <- names(loadings)
    bad <- setdiff(names(loadings), factors)
    if (length(bad) || length(factors) != length(names(loadings)))
      stop("'factors' must contain exactly the factor names of 'loadings'.")
    if (is.null(items)) items <- unique(unlist(loadings, use.names = FALSE))
    lp <- matrix(FALSE, length(items), length(factors), dimnames = list(items, factors))
    for (f in names(loadings)) {
      bad <- setdiff(loadings[[f]], items); if (length(bad)) stop("Unknown item(s) in loadings$", f, ": ", paste(bad, collapse = ", "))
      lp[loadings[[f]], f] <- TRUE
    }
    loadings <- lp
  }
  if (is.null(items) && is.matrix(loadings) && !is.null(rownames(loadings))) items <- rownames(loadings)
  if (is.null(items)) stop("Give 'items', or 'loadings' as a named list.")
  items <- as.character(items)
  if (is.logical(continuous)) {                      # TRUE: all items continuous; FALSE: none
    if (length(continuous) != 1 || is.na(continuous))
      stop("'continuous' must be TRUE, FALSE or the names of the continuous items.", call. = FALSE)
    continuous <- if (continuous) items else NULL
  }
  if (is.null(factors)) factors <- if (is.null(loadings)) "eta" else (colnames(loadings) %||% paste0("f", seq_len(ncol(as.matrix(loadings)))))

  # ---- cases: both exclusions come first, before anything is learned from the data
  # (moderator types, standardization, data-dependent formula terms), so that these
  # describe exactly the fitted cases ----
  mvars <- .moderator_vars(moderators)
  miss <- setdiff(c(items, mvars), names(data))
  if (length(miss)) stop("Not in the data: ", paste(miss, collapse = ", "))
  nax <- if (length(mvars)) !stats::complete.cases(data[, mvars, drop = FALSE]) else rep(FALSE, n_input)
  if (any(nax)) warning(sum(nax), " case(s) with missing moderator values removed.", call. = FALSE)
  cl <- .cluster_values(cluster, data)
  nacl <- if (is.null(cl)) rep(FALSE, n_input) else !nax & is.na(cl$values)
  if (any(nacl)) warning(sum(nacl), " case(s) with a missing cluster value removed.", call. = FALSE)
  # cases without any observed item response carry no information
  empty <- !nax & !nacl & rowSums(!is.na(as.matrix(data[, items, drop = FALSE]))) == 0
  if (any(empty))
    warning(sum(empty), " case(s) without any observed item response removed (they carry no information).", call. = FALSE)
  keep <- !nax & !nacl & !empty
  if (!any(keep)) stop(if (all(nax)) "No cases with complete moderator values."
                       else if (all(nax | nacl)) "No cases with a cluster value."
                       else "No cases with observed item responses.")
  data <- data[keep, , drop = FALSE]
  cases <- list(index = unname(which(keep)), names = input_names[keep], n_input = n_input,
                excluded_moderator = unname(which(nax)), excluded_cluster = unname(which(nacl)),
                excluded_response = unname(which(empty)))
  cluster <- .cluster_spec(cl, keep)

  # ---- moderators: columns or a formula; standardization ----
  des <- .moderator_design(data, moderators, standardize)
  data <- des$data; moderators <- des$moderators; moddata <- des$raw
  # a formula term (e.g. a factor "AgeGroup") named as a moderator stands for its columns ("AgeGroupmiddle", ...)
  tc <- des$design$term_columns
  per_item <- function(x) if (is.list(x) && !is.data.frame(x)) lapply(x, .term_columns, moderators, tc) else x
  per_factor <- function(x) if (is.character(x) && is.null(dim(x))) .term_columns(x, moderators, tc) else per_item(x)
  loading_mod <- per_item(loading_mod); threshold_mod <- per_item(threshold_mod); resvar_mod <- per_item(resvar_mod)
  spacing_moderation <- per_item(spacing_moderation)
  mean_mod <- per_factor(mean_mod); var_mod <- per_factor(var_mod); cor_mod <- per_factor(cor_mod)

  P <- length(items); Q <- length(moderators); D <- length(factors)
  miss <- setdiff(c(items, moderators), names(data))
  if (length(miss)) stop("Not in the data: ", paste(miss, collapse = ", "))
  if (anyDuplicated(items)) stop("Duplicated item names.")
  if (anyDuplicated(factors)) stop("Duplicated factor names.")
  if (is.null(loadings)) {
    if (D > 1) stop("Give the loading pattern ('loadings') for more than one factor.")
    loadings <- matrix(TRUE, P, 1)
  }
  loadings <- .named_logical(loadings, list(items, factors), c("items", "factors"), "loadings")
  if (any(rowSums(loadings) == 0)) stop("Item(s) without a loading: ", paste(items[rowSums(loadings) == 0], collapse = ", "))
  # ---- residual correlation (see "Residual correlation"): checked here; its residual factor '.rc1' is added
  # after the moderation patterns, which refer to the substantive factors only ----
  rc <- NULL
  if (!is.null(rescor)) {
    if (any(startsWith(factors, ".rc")))
      .rescor_error("Factor names starting with '.rc' are reserved for residual correlations.", "reserved_name")
    rc <- .rescor_spec(rescor, items, factors, loadings, continuous, identification,
                       !is.na(as.matrix(data[, items, drop = FALSE])))
  }

  # the variables the moderator specification uses (a formula term such as I(y1^2) uses y1), not only its column names
  if (any(c(moderators, mvars) %in% items))
    stop("Items cannot also be moderators (or be used in a moderator term): ",
         paste(intersect(c(moderators, mvars), items), collapse = ", "))

  # ---- moderation patterns ----
  lm <- array(FALSE, c(P, D, Q), dimnames = list(items, factors, moderators))
  if (length(dim(loading_mod)) == 3) {
    lm[] <- .named_logical(loading_mod, list(items, factors, moderators), c("items", "factors", "moderators"),
                           "loading_moderation")
  } else {
    m2 <- .item_mod(loading_mod, items, moderators, "loading_moderation")
    for (d in seq_len(D)) lm[, d, ] <- m2 & loadings[, d]
  }
  lm <- lm & array(loadings, c(P, D, Q))
  tm <- .item_mod(threshold_mod, items, moderators, "threshold_moderation")
  # anchors: taken out of a TRUE specification ("all items"); named explicitly as moderated, they are an error
  if (!is.null(anchors)) {
    anchors <- unique(anchors)
    bad <- setdiff(anchors, items)
    if (length(bad)) stop("Anchor(s) not among the items: ", paste(bad, collapse = ", "), call. = FALSE)
  }
  if (!is.null(anchors) && Q) {
    all_items <- function(x) is.null(dim(x)) && isTRUE(unname(x))   # TRUE, not a matrix or array with one cell
    if (all_items(loading_mod)) lm[anchors, , ] <- FALSE
    if (all_items(threshold_mod)) tm[anchors, ] <- FALSE
    clash <- function(m, what) {
      hit <- anchors[apply(m[anchors, , drop = FALSE], 1, any)]
      if (length(hit)) stop(sprintf(paste0("%s %s %s moderated in '%s'. Anchors are not moderated: remove %s from '%s', ",
                                           "or give '%s' as TRUE (all items except the anchors)."),
                                    if (length(hit) == 1) "Anchor" else "Anchors", paste(hit, collapse = ", "),
                                    if (length(hit) == 1) "is" else "are", what, if (length(hit) == 1) "it" else "them",
                                    what, what), call. = FALSE)
    }
    clash(matrix(apply(lm, c(1, 3), any), P, dimnames = list(items, NULL)), "loading_moderation")
    clash(tm, "threshold_moderation")
  }
  mean_mod <- .factor_mod(mean_mod, factors, moderators, "mean_moderation")
  var_mod <- .factor_mod(var_mod, factors, moderators, "var_moderation")

  # identification
  mk_idx <- NULL
  if (identification == "marker") {
    # markers named by factor are matched by name; unnamed ones are taken in the order of the factors
    if (!is.null(markers) && !is.null(names(markers)) && any(nzchar(names(markers)))) {
      nm <- names(markers)
      if (!all(nzchar(nm)) || anyDuplicated(nm)) stop("Name every marker once by its factor, or name none.")
      bad <- setdiff(nm, factors)
      if (length(bad)) stop("Unknown factor(s) in 'markers': ", paste(bad, collapse = ", "))
      miss <- setdiff(factors, nm)
      if (length(miss)) stop("No marker given for factor(s): ", paste(miss, collapse = ", "))
      markers <- markers[factors]
    }
    mk_idx <- integer(D)
    for (d in seq_len(D)) {
      if (!is.null(markers)) {
        mk_idx[d] <- match(markers[[d]], items)
        if (is.na(mk_idx[d]) || !loadings[mk_idx[d], d]) stop("Marker ", markers[[d]], " does not load on ", factors[d], ".")
      } else {
        cand <- which(loadings[, d] & !apply(lm[, d, , drop = FALSE], 1, any))
        if (!length(cand)) stop("No item with an unmoderated loading on ", factors[d], " to use as marker.")
        anc <- intersect(match(anchors, items), cand)     # the first anchor (in the order given), as in mofia_invariance()
        mk_idx[d] <- if (length(anc)) anc[1] else cand[1]
      }
      if (any(lm[mk_idx[d], d, ])) stop("The marker loading (", items[mk_idx[d]], " on ", factors[d], ") must not be moderated.")
    }
    names(mk_idx) <- factors
  }

  # factor pairs (1,2), (1,3), ..., (D-1,D)
  pairs <- if (D >= 2) t(utils::combn(D, 2)) else matrix(integer(0), 0, 2)
  npair <- nrow(pairs)
  cmat <- matrix(FALSE, npair, Q, dimnames = list(if (npair) paste(factors[pairs[, 1]], factors[pairs[, 2]], sep = ",") else NULL, moderators))
  if (npair && Q && !is.null(cor_mod) && !identical(cor_mod, FALSE)) {
    if (isTRUE(cor_mod)) cmat[] <- TRUE
    else if (is.character(cor_mod)) {
      bad <- setdiff(cor_mod, moderators); if (length(bad)) stop("Unknown moderator(s) in cor_moderation: ", paste(bad, collapse = ", "))
      cmat[, cor_mod] <- TRUE
    } else if (is.null(dim(cor_mod))) {
      cmat[] <- matrix(.per_moderator(cor_mod, moderators, "cor_moderation"), npair, Q, byrow = TRUE)
    } else cmat[] <- .named_logical(cor_mod, dimnames(cmat), c("factor pairs", "moderators"), "cor_moderation")
  } else if (!npair && !is.null(cor_mod) && length(cor_mod) && !identical(cor_mod, FALSE) &&
             !(is.logical(cor_mod) && !any(cor_mod, na.rm = TRUE)))
    stop("'cor_moderation' needs at least two factors.")
  cor_mod <- cmat
  if (D >= 3 && any(cor_mod) && !isTRUE(experimental_cor))
    stop("Moderated factor correlations with 3 or more factors are not methodologically established ",
         "(pairwise Fisher-z correlations need not form a positive-definite matrix). Use unmoderated ",
         "correlations (cor_moderation = FALSE), or set experimental_cor = TRUE to fit them anyway.")

  # ---- the residual factor of a residual correlation: loadings fixed at 1 and the sign, no moderation, and
  # correlations fixed at 0 (so it forms a block of its own: the rule above about moderated correlations with
  # three or more factors concerns the substantive factors) ----
  rc_pair <- rep(FALSE, npair)
  if (!is.null(rc)) {
    loadings <- cbind(loadings, .rc1 = FALSE); loadings[rc$idx, ".rc1"] <- TRUE
    factors <- c(factors, ".rc1"); D <- D + 1L; rc$factor <- D
    lm_new <- array(FALSE, c(P, D, Q), dimnames = list(items, factors, moderators)); lm_new[, -D, ] <- lm; lm <- lm_new
    no_mod <- matrix(FALSE, 1, Q, dimnames = list(".rc1", moderators))
    mean_mod <- rbind(mean_mod, no_mod); var_mod <- rbind(var_mod, no_mod)
    pairs <- t(utils::combn(D, 2)); npair <- nrow(pairs)
    pn <- paste(factors[pairs[, 1]], factors[pairs[, 2]], sep = ",")
    cm_new <- matrix(FALSE, npair, Q, dimnames = list(pn, moderators))
    if (nrow(cor_mod)) cm_new[rownames(cor_mod), ] <- cor_mod
    cor_mod <- cm_new
    rc_pair <- pairs[, 1] == D | pairs[, 2] == D
  }

  # ---- items: continuous or categorical ----
  bad <- setdiff(continuous, items); if (length(bad)) stop("Unknown continuous item(s): ", paste(bad, collapse = ", "))
  cont <- stats::setNames(items %in% (if (is.null(continuous)) character(0) else continuous), items)
  rm_ <- .item_mod(resvar_mod, items, moderators, "resvar_moderation")
  if (any(rm_[!cont, ])) stop("Residual-variance moderation is only defined for continuous items.")
  # ordered factors are categorical items, by the codes of their levels in order (levels no case chose are, as for
  # numeric codes, not categories of the model); other columns must be numeric or logical
  ord <- items[vapply(items, function(it) is.ordered(data[[it]]), TRUE)]
  if (length(bad <- intersect(ord, items[cont])))
    stop("Continuous items cannot be ordered factors: ", paste(bad, collapse = ", "), ".", call. = FALSE)
  for (it in ord) data[[it]] <- as.integer(data[[it]])
  bad <- items[!vapply(items, function(it) is.numeric(data[[it]]) || is.logical(data[[it]]), TRUE)]
  if (length(bad))
    stop("Items must be numeric (integer-coded categories, or continuous) or ordered factors; not: ",
         paste(sprintf("%s (%s)", bad, vapply(bad, function(it) class(data[[it]])[1], "")), collapse = ", "), ".",
         call. = FALSE)
  Y <- as.matrix(data[, items, drop = FALSE])
  storage.mode(Y) <- "double"
  inf <- items[colSums(is.infinite(Y)) > 0]
  if (length(inf))
    stop("Items with infinite values: ", paste(inf, collapse = ", "), ". Recode them as missing (NA) or as valid values.",
         call. = FALSE)
  K <- integer(P); levels_list <- vector("list", P); gaps <- sparse_items <- character(0)
  for (j in seq_len(P)) {
    if (cont[j]) {
      if (length(unique(Y[!is.na(Y[, j]), j])) < 2)
        stop("Continuous item ", items[j], " has fewer than 2 distinct observed values (no variance).", call. = FALSE)
      K[j] <- 1L; next
    }
    yj <- Y[!is.na(Y[, j]), j]
    if (any(yj != round(yj))) stop("Categorical item ", items[j], " must be integer-coded (or declare it continuous).")
    lv <- sort(unique(yj)); levels_list[[j]] <- lv
    Y[, j] <- match(Y[, j], lv) - 1L; K[j] <- length(lv)
    if (K[j] < 2) stop("Item ", items[j], " has fewer than 2 observed categories.")
    if (length(lv) > 1 && any(diff(lv) > 1))
      gaps <- c(gaps, sprintf("%s (%s -> %s)", items[j], paste(lv, collapse = ", "),
                              paste(seq_along(lv) - 1, collapse = ", ")))
    cnt <- tabulate(Y[!is.na(Y[, j]), j] + 1L, K[j])
    if (sparse > 0 && any(cnt < sparse))
      sparse_items <- c(sparse_items, sprintf("%s (%s)", items[j],
                        paste(sprintf("%s: %d", lv[cnt < sparse], cnt[cnt < sparse]), collapse = ", ")))
  }
  if (length(gaps))
    warning("Item codes that are not consecutive integers were recoded, in their order, to consecutive categories ",
            "(codes in between that no case chose are not categories of the model): ", paste(gaps, collapse = "; "),
            call. = FALSE)
  if (length(sparse_items))
    warning("Categories with fewer than ", sparse, " responses: ", paste(sparse_items, collapse = "; "),
            ". Estimates of their thresholds can be unstable; see mofia_collapse().", call. = FALSE)
  X <- matrix(as.numeric(as.matrix(data[, moderators, drop = FALSE])), nrow(data), Q, dimnames = list(NULL, moderators))
  .check_moderators(X)
  # K counts observed categories after row exclusions. Spacing affects deviations
  # around the threshold average, so only tm participates in the location checks.
  sm <- .spacing_mask(threshold_spacing, spacing_moderation, tm, K, items, moderators)
  spacing_issues <- .check_spacing_support(Y, X, tm, sm, items, moderators, sparse)
  # linear gaps: the thresholds must also be ordered at the origin (all moderators 0). If 0 lies clearly outside the data
  # of a spacing moderator, that restricts the gaps beyond the data, and a fit can fail at a gap that is positive
  # wherever there are data (e.g. age 20 to 80). "Clearly": by more than 5% of the moderator's range, so that a squared
  # centred moderator (minimum just above 0) does not warn. Not repeated when a model is rebuilt internally.
  if (threshold_spacing == "linear" && any(sm) && !isFALSE(.mofia_state$check_identification)) {
    used <- which(colSums(sm) > 0)
    lo <- apply(X[, used, drop = FALSE], 2, min); hi <- apply(X[, used, drop = FALSE], 2, max)
    tol <- 0.05 * (hi - lo)
    off <- lo > tol | hi < -tol
    if (any(off))
      warning(sprintf(paste0("With linear spacing the thresholds must also be ordered at moderator value 0, which lies ",
                             "outside the data of %s. This restricts the gaps beyond the data, and the fit can fail at ",
                             "a gap that is positive wherever there are data. Center the moderator(s) or use ",
                             "standardize = TRUE."),
                      paste(sprintf("'%s' (%s to %s)", moderators[used][off], format(signif(lo[off], 3)),
                                    format(signif(hi[off], 3))), collapse = ", ")), call. = FALSE)
  }
  # a moderator far from 0 relative to its spread (e.g. calendar years or dates) makes the information matrix so
  # ill-conditioned that an identified model can look unidentified after fitting (status "singular"); not repeated
  # when a model is rebuilt internally
  if (Q && !isFALSE(.mofia_state$check_identification)) {
    far <- .far_moderators(list(X = X, moderators = moderators))
    if (length(far))
      warning(sprintf(paste0("Moderator(s) %s are far from 0 relative to their spread (e.g. calendar years or dates). ",
                             "Baseline parameters then refer to a value far outside the data, and the information ",
                             "matrix can be too ill-conditioned to tell an identified model from an unidentified one. ",
                             "Centering them (or standardize = TRUE) helps. The centered model is equivalent only if ",
                             "every parameter whose baseline moves with the origin is free (not, e.g., with the factor ",
                             "mean fixed at 0 and invariant intercepts of items with moderated loadings); otherwise it ",
                             "changes the model at the reference point, so check that it is the model you intend."),
                      paste(sprintf("'%s'", far), collapse = ", ")), call. = FALSE)
  }
  sub <- if (is.null(rc)) seq_len(D) else setdiff(seq_len(D), rc$factor)      # substantive factors
  few <- .check_few_indicators(loadings, sub, factors, lm, mean_mod, var_mod, rm_, cont)
  id_issues <- .check_identification(loadings[, sub, drop = FALSE], lm[, sub, , drop = FALSE], tm,
                                     mean_mod[sub, , drop = FALSE], var_mod[sub, , drop = FALSE], X, identification,
                                     cov_param, pairs[!rc_pair, , drop = FALSE], cor_mod[!rc_pair, , drop = FALSE])
  id_issues <- rbind(few, id_issues)
  extreme <- .extreme_groups(Y, X, cont)                 # groups of binary moderators with all responses extreme
  if (Q && !isFALSE(.mofia_state$check_identification)) {
    .warn_small_groups(Y, X, tm | sm, lm, rm_, items, moderators)
    .warn_loading_only_extreme(extreme, tm, lm, items, moderators, Y)
  }

  # ---- parameter table ----
  rows <- list()
  add <- function(n, b, j = NA, d = NA, q = NA, k = NA, pr = NA)
    rows[[length(rows) + 1]] <<- list(name = n, block = b, item = j, factor = d, mod = q, k = k, pair = pr)
  for (j in seq_len(P)) {
    if (cont[j]) add(sprintf("nu0[%s]", items[j]), "nu0", j)
    else for (k in seq_len(K[j] - 1)) add(sprintf("tau[%s,%d]", items[j], k), "tau", j, k = k)
  }
  for (j in seq_len(P)) for (d in seq_len(D)) if (loadings[j, d] && !(identification == "marker" && mk_idx[[d]] == j) &&
                                                 !(!is.null(rc) && d == rc$factor))
    add(sprintf("lambda0[%s,%s]", items[j], factors[d]), "lambda0", j, d)
  for (j in seq_len(P)) for (d in seq_len(D)) for (q in seq_len(Q)) if (lm[j, d, q])
    add(sprintf("lambda1[%s,%s,%s]", items[j], factors[d], moderators[q]), "lambda1", j, d, q)
  for (j in seq_len(P)) for (q in seq_len(Q)) if (tm[j, q])
    add(sprintf("beta[%s,%s]", items[j], moderators[q]), "beta", j, q = q)
  for (j in which(cont)) {
    add(sprintf("omega0[%s]", items[j]), "omega0", j)
    for (q in which(rm_[j, ])) add(sprintf("omega[%s,%s]", items[j], moderators[q]), "omega", j, q = q)
  }
  for (d in seq_len(D)) for (q in seq_len(Q)) if (mean_mod[d, q])
    add(sprintf("gamma[%s,%s]", factors[d], moderators[q]), "gamma", d = d, q = q)
  for (d in seq_len(D)) for (q in seq_len(Q)) if (var_mod[d, q])
    add(sprintf("delta[%s,%s]", factors[d], moderators[q]), "delta", d = d, q = q)
  if (identification == "marker") for (d in seq_len(D)) add(sprintf("delta0[%s]", factors[d]), "delta0", d = d)
  if (!is.null(rc)) add(sprintf("psi[%s]", factors[rc$factor]), "psi", d = rc$factor)
  pre <- if (cov_param == "fisherz") "zcor" else "cov"
  for (p in seq_len(npair)) {
    if (rc_pair[p]) next
    f1 <- factors[pairs[p, 1]]; f2 <- factors[pairs[p, 2]]
    add(sprintf("%s0[%s,%s]", pre, f1, f2), "r0", pr = p)
    for (q in which(cor_mod[p, ])) add(sprintf("%s1[%s,%s,%s]", pre, f1, f2, moderators[q]), "r1", q = q, pr = p)
  }
  for (j in which(rowSums(sm) > 0)) for (q in which(sm[j, ])) for (k in 2:(K[j] - 1L))
    add(sprintf("gap[%s,%d,%s]", items[j], k, moderators[q]), "gap", j, q = q, k = k)
  pt <- data.frame(name = vapply(rows, `[[`, "", "name"), block = vapply(rows, `[[`, "", "block"),
                   item = vapply(rows, function(r) as.integer(r$item), 1L),
                   factor = vapply(rows, function(r) as.integer(r$factor), 1L),
                   mod = vapply(rows, function(r) as.integer(r$mod), 1L),
                   k = vapply(rows, function(r) as.integer(r$k), 1L),
                   pair = vapply(rows, function(r) as.integer(r$pair), 1L), stringsAsFactors = FALSE)
  dup <- unique(pt$name[duplicated(pt$name)])
  if (length(dup))
    stop(sprintf(paste0("Parameter names would be ambiguous (%s): item and moderator names that contain commas ",
                        "combine into the same name. Rename them."), paste(dup, collapse = ", ")), call. = FALSE)
  # separation and the coefficients it takes from the model (reported by mofia())
  fixed_l0 <- matrix(FALSE, P, D)
  if (identification == "marker") fixed_l0[cbind(mk_idx, seq_along(mk_idx))] <- TRUE
  if (!is.null(rc)) fixed_l0[, rc$factor] <- TRUE
  separation <- .separation_flags(Y, X, tm, lm, loadings, fixed_l0, pt, items, moderators)
  structure(list(Y = Y, X = X, K = K, levels = levels_list, items = items, moderators = moderators,
                 factors = factors, P = P, Q = Q, D = D, N = nrow(Y), loadings = loadings,
                 loading_mod = lm, threshold_mod = tm, mean_mod = mean_mod, var_mod = var_mod,
                 threshold_spacing = threshold_spacing, spacing_mod = sm, spacing_issues = spacing_issues,
                 cor_mod = cor_mod, pairs = pairs, npair = npair, cov_param = cov_param,
                 identification = identification, markers = mk_idx, cont = cont, resvar_mod = rm_,
                 experimental_cor = isTRUE(experimental_cor), design = des$design, moddata = moddata, par = pt,
                 cases = cases, identification_issues = id_issues, rescor = rc, separation = separation,
                 cluster = cluster),
            class = "mofia_model")
}

# Moderator columns far from 0 relative to their spread (|mean| > 10 SD, e.g. calendar years or dates): they make the
# information matrix ill-conditioned (see mofia_model()). 'm' needs X and moderators.
.far_moderators <- function(m) {
  if (is.null(m$X) || !ncol(m$X)) return(character(0))
  m$moderators[apply(m$X, 2, function(x) { s <- stats::sd(x); is.finite(s) && s > 0 && abs(mean(x)) > 10 * s })]
}

# ---- residual correlation ---------------------------------------------------------
# Below this many cases observing both items of the pair and two of its pure anchors, a warning is given.
.rescor_min_quartet <- 50

.rescor_error <- function(msg, reason)
  stop(structure(class = c("mofia_rescor_error", "error", "condition"), list(message = msg, call = NULL, reason = reason)))

# Checks a residual-correlation specification against the support for which identification is guaranteed (see
# "Residual correlation" in ?mofia_model): one pair of items that load only on the same factor F; F
# has at least two further items that load only on F ("pure anchors"); some cases observe both items and two
# pure anchors together. 'obs' is the observed-response indicator of the fitted cases.
.rescor_spec <- function(rescor, items, factors, loadings, continuous, identification, obs) {
  if (!is.list(rescor) || is.null(rescor$items))
    .rescor_error("'rescor' must be a list with element 'items' (two item names) and, optionally, 'sign' (1 or -1).", "specification")
  if (anyDuplicated(names(rescor)))
    .rescor_error("'rescor' has duplicated elements; give 'items' and 'sign' once.", "specification")
  bad <- setdiff(names(rescor), c("items", "sign"))
  if (length(bad))
    .rescor_error(paste0("Unknown element(s) of 'rescor': ", paste(bad, collapse = ", "),
                         ". Give 'items' and, optionally, 'sign'; the residual correlation is not moderated."), "specification")
  it <- as.character(rescor$items)
  if (length(it) != 2 || anyNA(it) || it[1] == it[2]) .rescor_error("'rescor$items' must name two different items.", "items")
  miss <- setdiff(it, items)
  if (length(miss)) .rescor_error(paste0("Not an item of the model: ", paste(miss, collapse = ", "), "."), "items")
  sg <- if (is.null(rescor$sign)) 1 else rescor$sign
  if (!is.numeric(sg) || length(sg) != 1 || is.na(sg) || !sg %in% c(-1, 1))
    .rescor_error("'rescor$sign' must be the number 1 (a positive residual correlation) or -1 (a negative one).", "sign")
  sg <- as.numeric(sg)
  if (identification != "variance")
    .rescor_error("A residual correlation needs variance identification (identification = \"variance\").", "identification")
  # continuous items are allowed: a continuous member loads on the residual factor with a loading scaled by its residual
  # SD (see .rescor_member in R/likelihood.R), so that rho = s psi / (v + psi) for every kind of pair
  ri <- match(it, items); nf <- rowSums(loadings)
  if (any(nf[ri] != 1))
    .rescor_error(sprintf("Both items of a residual correlation must load on exactly one factor; %s loads on %s.",
                          it[nf[ri] != 1][1], paste(factors[loadings[ri[nf[ri] != 1][1], ]], collapse = " and ")), "cross_loading")
  f <- which(loadings[ri[1], ])
  if (!loadings[ri[2], f])
    .rescor_error(sprintf("Both items of a residual correlation must load on the same factor (%s loads on %s, %s on %s).",
                          it[1], factors[f], it[2], factors[which(loadings[ri[2], ])]), "different_factors")
  pure <- setdiff(which(loadings[, f] & nf == 1), ri)
  if (length(pure) < 2)
    .rescor_error(sprintf(paste0("The residual correlation of %s and %s needs at least two further items that load only on ",
                                 "factor %s (found %d). MoFIA fits a pair only under this sufficient condition for ",
                                 "identification."), it[1], it[2], factors[f], length(pure)),
                  "too_few_pure_anchors")
  both <- obs[, ri[1]] & obs[, ri[2]]
  nq <- max(apply(utils::combn(pure, 2), 2, function(kl) sum(both & obs[, kl[1]] & obs[, kl[2]])))
  if (nq == 0)
    .rescor_error(sprintf(paste0("No case observes %s, %s and two of the items that load only on %s (%s) together. MoFIA ",
                                 "fits a pair only when some case does (a sufficient condition for identification)."), it[1], it[2], factors[f],
                          paste(items[pure], collapse = ", ")), "quartet_not_observed")
  if (nq < .rescor_min_quartet)
    warning(structure(class = c("mofia_rescor_warning", "warning", "condition"), list(
      message = sprintf(paste0("Only %d case(s) observe %s, %s and two of the items that load only on %s together; the ",
                               "residual correlation is poorly determined by these data."), nq, it[1], it[2], factors[f]),
      call = NULL, reason = "few_quartet_observations", n = nq)))
  list(items = it, idx = ri, sign = sg, factor = NA_integer_, on = factors[f], anchors = items[pure], n_quartet = nq)
}

# ---- input validation ------------------------------------------------------------
# A logical array with the given dimension names. Named inputs must carry exactly
# these names on every axis (in any order) and are reordered; unnamed inputs must
# have exactly the right dimensions. Nothing is recycled.
.named_logical <- function(x, dn, axes, what) {
  x <- if (is.null(dim(x)) && length(dn) == 2) as.matrix(x) else x
  if (is.data.frame(x)) x <- as.matrix(x)
  d <- dim(x); target <- lengths(dn)
  if (length(d) != length(target) || any(d != target))
    stop(sprintf("'%s' must be a %s array/matrix (%s); got dimensions %s.", what, paste(axes, collapse = " x "),
                 paste(target, collapse = " x "), paste(d, collapse = " x ")), call. = FALSE)
  xdn <- dimnames(x)
  if (!is.null(xdn)) for (k in seq_along(dn)) {
    nk <- xdn[[k]]
    if (is.null(nk)) next
    if (anyDuplicated(nk) || !setequal(nk, dn[[k]]) || length(nk) != length(dn[[k]]))
      stop(sprintf("The %s names of '%s' do not match the model's %s: %s.", sub("s$", "", axes[k]), what, axes[k],
                   paste(dn[[k]], collapse = ", ")), call. = FALSE)
  }
  if (!is.null(xdn)) {
    idx <- lapply(seq_along(dn), function(k) if (is.null(xdn[[k]])) seq_along(dn[[k]]) else match(dn[[k]], xdn[[k]]))
    x <- do.call(`[`, c(list(x), idx, list(drop = FALSE)))
  }
  v <- as.vector(x)
  if (is.numeric(v) && all(v %in% c(0, 1))) v <- v == 1
  if (!is.logical(v) || anyNA(v)) stop("'", what, "' must contain only TRUE/FALSE (or 0/1).", call. = FALSE)
  array(v, target, dimnames = dn)
}

# a per-moderator logical vector: length 1, or one value per moderator (by name if named)
# moderator names, with each formula term that is not itself a column replaced by its columns (see .moderator_design()).
# Terms are matched without spaces and with the factors of an interaction in any order ("Male:AgeGroup" for
# "AgeGroup:Male", "poly(Age,2)" for "poly(Age, 2)"); a name that is a column and also another term's name is an error.
.term_columns <- function(x, moderators, term_columns) {
  if (!is.character(x) || !length(x) || !length(term_columns)) return(x)
  key <- function(a) vapply(a, function(s) paste(sort(strsplit(gsub("[[:space:]]", "", s), ":", fixed = TRUE)[[1]]),
                                                   collapse = ":"), "", USE.NAMES = FALSE)
  tk <- key(names(term_columns))
  unique(unlist(lapply(x, function(a) {
    t <- which(names(term_columns) == a)                # the exact term first; the loose spelling only if unique
    if (!length(t)) {
      t <- which(tk == key(a))
      if (length(t) > 1)
        stop(sprintf("'%s' could be the terms %s; give the term exactly as in the formula.", a,
                     paste(sprintf("'%s'", names(term_columns)[t]), collapse = ", ")), call. = FALSE)
    }
    if (a %in% moderators) {
      if (length(t) && !identical(term_columns[[t[1]]], a))
        stop(sprintf("'%s' is a moderator column and also the term '%s' (columns %s); rename one of the variables.",
                     a, names(term_columns)[t[1]], paste(term_columns[[t[1]]], collapse = ", ")), call. = FALSE)
      a
    } else if (length(t)) term_columns[[t[1]]] else a
  }), use.names = FALSE))
}

.per_moderator <- function(x, moderators, what) {
  if (!is.logical(x) || anyNA(x)) stop("'", what, "' must be TRUE/FALSE, moderator names, a named list or a matrix.", call. = FALSE)
  if (length(x) == 1) return(rep(x, length(moderators)))
  if (length(x) != length(moderators))
    stop("A logical '", what, "' vector needs one value per moderator (", length(moderators), ").", call. = FALSE)
  if (!is.null(names(x))) {
    if (!setequal(names(x), moderators)) stop("The names of '", what, "' do not match the moderators.", call. = FALSE)
    x <- x[moderators]
  }
  unname(x)
}

.check_moderators <- function(X) {
  if (!ncol(X)) return(invisible())
  nf <- colnames(X)[colSums(!is.finite(X)) > 0]
  if (length(nf)) stop("Moderators must be finite numbers; not finite in: ", paste(nf, collapse = ", "), call. = FALSE)
  const <- colnames(X)[apply(X, 2, function(v) max(v) - min(v) == 0)]
  if (length(const)) stop("Constant moderator(s) (no variation in the data): ", paste(const, collapse = ", "), call. = FALSE)
  # rank with the intercept, on centred and scaled columns (same span): a moderator far
  # from its origin (x = 10000 + small variation, with I(x^2)) is not taken for dependent
  Xs <- sweep(X, 2, colMeans(X)); Xs <- sweep(Xs, 2, sqrt(colMeans(Xs^2)), "/")
  q <- qr(cbind(1, Xs))
  if (q$rank < ncol(X) + 1) {
    dep <- colnames(X)[q$pivot[(q$rank + 1):(ncol(X) + 1)] - 1]
    stop("The moderators are linearly dependent (together with the intercept); remove: ",
         paste(dep[dep != ""], collapse = ", "), call. = FALSE)
  }
  invisible()
}

# Identification of the moderation effects. Fixing the baseline factor mean and
# variance (or a marker loading) does not identify every moderation pattern.
#
#  * mean / DIF. Shifting the mean moderation of factor d by c (gamma_d -> gamma_d + c)
#    changes the linear predictor of item j by lambda_jd(x) * x'c, with
#    lambda_jd(x) = lambda0_jd + x'lambda1_jd. Only the item's thresholds/intercept and
#    its threshold moderation (span of 1 and the moderators in tm[j, ]) can absorb
#    such a shift. If, for some c != 0 and every item j of the factor, x'c and the
#    products x_p * x'c (p = moderators of the item's loading on d) all lie in that
#    span over the observed moderator values, the shift is offset exactly for all
#    parameter values: the model is not identified (error). Example: a binary z with
#    mean, all thresholds and loadings moderated by z (z * z = z); the same holds for
#    saturated sets of binary moderators and their interactions, or x and I(x^2)
#    both in the threshold moderation. If x'c lies in every span but some product
#    does not, the mean is identified only through the loading moderation (only if
#    those loading effects are not zero): warning. Checked per factor here, and jointly
#    below.
#  * scale: if the factor variance and all loadings of the factor depend on the same
#    moderator, a larger factor SD equals smaller loadings. Rescaling the factor by
#    k(x) = exp(g x_q) (absorbed by the variance moderation) is offset exactly when every
#    item's loading lambda(x) / k(x), the factor mean mu(x) k(x) and, with linear
#    covariances, every covariance cov(x) k(x) of the factor stay in the spans of their
#    moderation over the observed moderator values (.scale_alias): e.g. a binary moderator,
#    or a saturated design of binary moderators and their interactions, that moderates all
#    of these (error). Otherwise, e.g. for a continuous moderator, the model is identified
#    only through the different functional forms, exp() vs linear, if at all (warning).
#  * means jointly: a shift of several factors' means can be offset although no single
#    factor's can, e.g. when the only item whose threshold is not moderated loads on two
#    factors. The changes sum_d lambda_jd(x) c_d(x) of the items' linear predictors are
#    checked jointly for shifts the thresholds/intercepts cannot absorb (.joint_mean_alias;
#    error).
#
# Exact aliases are errors (class "mofia_identification_error"), the others
# warnings (class "mofia_identification_warning"); both carry the data frame
# $issues. At least one anchor item per factor and moderator avoids all of them.
# These rules are sufficient conditions for the patterns they name, not a complete
# proof of global identification; mofia() additionally checks the information matrix.
.mofia_state <- new.env(parent = emptyenv())   # internal switches (not user options)

.check_identification <- function(loadings, lm, tm, mean_mod, var_mod, X, identification, cov_param,
                                  pairs = matrix(integer(0), 0, 2), cor_mod = matrix(FALSE, 0, ncol(X))) {
  D <- ncol(loadings); Q <- ncol(X)
  none <- .identification_issues()
  if (!Q || isFALSE(.mofia_state$check_identification)) return(invisible(none))
  factors <- colnames(loadings); mods <- colnames(X)
  binary <- apply(X, 2, function(v) length(unique(v)) == 2)
  iss <- list()
  add <- function(d, par, q, status, msg)
    iss[[length(iss) + 1]] <<- .identification_issues(factors[d], par, paste(mods[q], collapse = ", "), status, msg)
  for (d in seq_len(D)) {
    on_d <- which(loadings[, d])
    # mean / DIF
    Md <- which(mean_mod[d, ])
    if (length(Md)) {
      exact <- .mean_alias(X, Md, on_d, tm, lm[, d, , drop = FALSE], products = TRUE)
      if (length(exact)) {
        prod <- any(lm[on_d, d, ])
        add(d, "mean", exact, "not_identified", sprintf(paste0(
          "the mean of factor '%s' and the thresholds/intercepts of all its items depend on %s, and a shift of ",
          "this mean is offset exactly by shifts of all items' thresholds/intercepts%s"), factors[d],
          .quote_mods(mods[exact]),
          if (prod) " (the moderated loadings do not help: their products with these moderators are absorbed as well, e.g. z * z = z for a binary z)" else ""))
      } else {
        lin <- .mean_alias(X, Md, on_d, tm, products = FALSE)
        if (length(lin))
          add(d, "mean", lin, "identified_by_loading_moderation", sprintf(paste0(
            "the mean of factor '%s' and the thresholds/intercepts of all its items depend on %s; this is ",
            "identified only through the moderated loadings, i.e. only if those loading effects are not zero ",
            "(weakly if they are small)"), factors[d], .quote_mods(mods[lin])))
      }
    }
    # scale (exact aliases of one factor reported together)
    cand <- which(var_mod[d, ] & vapply(seq_len(Q), function(q) all(lm[on_d, d, q]), TRUE))
    ex <- cand[vapply(cand, function(q) .scale_alias(X, d, q, on_d, lm, mean_mod, pairs, cor_mod, cov_param), TRUE)]
    if (length(ex)) {
      one_binary <- length(ex) == 1 && binary[ex]
      add(d, "variance", ex, "not_identified", sprintf(paste0(
        "the variance of factor '%s' and the loadings of all its items depend on %s, ",
        "and a larger factor SD for some values of %s is offset exactly by smaller loadings%s"), factors[d],
        if (one_binary) sprintf("the binary moderator '%s'", mods[ex]) else .quote_mods(mods[ex]),
        if (length(ex) == 1) "it" else "them",
        if (any(lm[on_d, d, -ex]) || any(mean_mod[d, ]) || (D > 1 && cov_param == "linear"))
          paste0(" (the moderation of the factor's other parameters absorbs the rescaling as well, e.g. in a ",
                 "saturated design)")
        else ""))
    }
    for (q in setdiff(cand, ex))
      add(d, "variance", q, "identified_by_functional_form", sprintf(paste0(
        "the variance of factor '%s' and the loadings of all its items depend on '%s'; this is identified ",
        "only through the functional form of the moderation (exponential variance vs linear loadings), ",
        "if at all"), factors[d], mods[q]))
  }
  # means jointly (only if no single factor's mean is already an exact alias)
  if (!any(vapply(iss, function(i) i$status == "not_identified" && i$parameter == "mean", TRUE))) {
    ja <- .joint_mean_alias(X, loadings, lm, tm, mean_mod)
    if (!is.null(ja))
      iss[[length(iss) + 1]] <- .identification_issues(paste(factors[ja$factors], collapse = ", "), "mean",
        paste(mods[ja$mods], collapse = ", "), "not_identified", sprintf(paste0(
          "the means of factors %s depend on %s, and a joint shift of these means is offset exactly by shifts of ",
          "their items' thresholds/intercepts (the items whose thresholds/intercepts do not depend on it cannot pin ",
          "down each factor's shift, e.g. an item loading on several factors)"),
          paste(sprintf("'%s'", factors[ja$factors]), collapse = " and "), .quote_mods(mods[ja$mods])))
  }
  issues <- if (length(iss)) do.call(rbind, iss) else none
  rownames(issues) <- NULL
  errs <- issues$status == "not_identified"
  if (any(errs))
    stop(structure(class = c("mofia_identification_error", "error", "condition"), list(
      message = paste0("The model is not identified: ", paste(issues$message[errs], collapse = "; "),
                       ". Keep at least one anchor item per factor whose parameters do not depend on that moderator ",
                       "(e.g. with 'anchors'), or drop the factor-level moderation (mean_moderation / var_moderation)."),
      call = NULL, issues = issues)))
  if (nrow(issues))
    warning(structure(class = c("mofia_identification_warning", "warning", "condition"), list(
      message = paste0("Possibly not identified: ", paste(issues$message, collapse = "; "),
                       ". Estimates can be unstable and depend on that assumption. Consider keeping an anchor item."),
      call = NULL, issues = issues)))
  invisible(issues)
}

# A single factor with fewer than three indicators. With only continuous items, their covariances (normal-theory
# moments) cannot determine the loadings and residual variances separately; only moderation of the factor's mean,
# variance or loadings, or of its items' residual variances, can identify them. Without any such moderation the
# model is refused; with it, a warning says that identification rests on the moderation. With a categorical item and
# no such moderation, the shape of the logistic link can identify the loadings (the probit link cannot, nor can two
# binary items): a warning, and mofia()'s information check decides (such unidentified fits are "singular").
# Several factors are left to the information check (a two-indicator factor is identified through its correlations
# with the others). Returns the issue for model$identification_issues (empty if there is none).
.check_few_indicators <- function(loadings, sub, factors, lm, mean_mod, var_mod, rm_, cont) {
  none <- .identification_issues()
  if (length(sub) != 1 || isFALSE(.mofia_state$check_identification)) return(none)
  d <- sub; on_d <- which(loadings[, d]); if (length(on_d) >= 3) return(none)
  moderated <- any(mean_mod[d, ]) || any(var_mod[d, ]) || any(lm[on_d, d, ]) || any(rm_[on_d, ])
  msg <- sprintf("factor '%s' has only %d indicator(s)", factors[d], length(on_d))
  if (!moderated && all(cont[on_d]))
    stop(structure(class = c("mofia_identification_error", "error", "condition"), list(
      message = paste0("The model is not identified: ", msg, ", all continuous, and neither its mean, its variance, ",
                       "its loadings nor its items' residual variances are moderated, so the loadings and residual ",
                       "variances cannot be told apart. Use at least three indicators."), call = NULL,
      issues = .identification_issues(factors[d], "loadings", "", "not_identified", msg))))
  status <- if (moderated) "identified_by_moderation" else "identified_by_functional_form"
  iss <- .identification_issues(factors[d], "loadings", "", status, msg)
  warning(structure(class = c("mofia_identification_warning", "warning", "condition"), list(
    message = paste0("Possibly not identified: ", msg, "; its loadings are identified only through ",
                     if (moderated) "the moderation of its mean, variance or loadings, or of its items' residual variances"
                     else "the shape of the logistic link (not with link = \"probit\", nor with two binary items)",
                     ". Estimates can be unstable; check the status and standard errors of the fit."),
    call = NULL, issues = iss)))
  iss
}

.identification_issues <- function(factor = character(0), parameter = character(0), moderators = character(0),
                                   status = character(0), message = character(0))
  data.frame(factor = factor, parameter = parameter, moderators = moderators, status = status, message = message,
             stringsAsFactors = FALSE)

.quote_mods <- function(m) if (length(m) == 1) sprintf("'%s'", m) else
  sprintf("the moderators %s", paste(sprintf("'%s'", m), collapse = ", "))

# Moderators (indices into the columns of X) involved in a mean shift c != 0 of a
# factor (supported on Md) that the items' thresholds/intercepts absorb exactly:
# for every item j of the factor, X c (and, with products = TRUE, x_p * X c for the
# moderators p of item j's loading) must lie in the column span S_j of
# [1, X[, tm[j, ]]]. Solved as the null space of the stacked residuals; integer(0)
# if there is none.
#
# Numerical conditioning. A moderator far from its origin (x = 10000 + small variation)
# makes x * x nearly, but not exactly, a combination of 1 and x; measured against the
# raw products such a residual is lost in rounding. The moderators are therefore
# centred and scaled, x_q = m_q + s_q xs_q, which leaves every span containing the
# intercept unchanged, and the products are expanded exactly. With b = s * c (the
# shift in standardized units) and mu = m / s,
#   X c = Xs b + mu'b,   x_p * (X c) / s_p = xs_p * (Xs b) + xs_p (mu'b) + (m_p / s_p) (X c).
# The last term lies in S_j whenever X c does (the product-free condition, which is
# also required), so the conditions are
#   resid_j(Xs) b = 0   and   (resid_j(xs_p * Xs) + resid_j(xs_p) mu') b = 0.
# All residuals are of standardized, well-conditioned vectors; resid_j(xs_p) is set
# to exactly zero when xs_p lies in S_j (relative residual below 1e-10), so that a
# large origin (mu) cannot magnify its rounding error. The rank is taken from the
# singular values of the stacked, row-normalized conditions (no squaring), relative
# to the size of the standardized products. An exact alias (zero up to rounding) is
# thus told apart from a small but real residual, and the classification depends on
# the origin and units of the moderators only through the actual model spaces (the
# factor mean has no intercept, so its origin is part of the model).
.mean_alias <- function(X, Md, on_d, tm, lm_d = NULL, products = TRUE, tol = 1e-8) {
  m <- colMeans(X); sdv <- sqrt(colMeans(sweep(X, 2, m)^2))
  if (any(!is.finite(sdv) | sdv == 0)) return(integer(0))       # refused elsewhere
  Xs <- sweep(sweep(X, 2, m), 2, sdv, "/")
  XM <- Xs[, Md, drop = FALSE]; k <- length(Md); mu <- m[Md] / sdv[Md]
  Rt <- matrix(0, 0, k); nb <- 0
  add <- function(M, ref) if (is.finite(ref) && ref > 0) {
    q <- qr(rbind(Rt, M / ref))                        # keep only the k x k triangle
    Rt <<- qr.R(q)[, order(q$pivot), drop = FALSE]     # (undo qr()'s column pivoting)
    nb <<- nb + 1
  }
  for (j in on_d) {
    qrj <- qr(cbind(1, Xs[, tm[j, ], drop = FALSE]))
    add(qr.resid(qrj, XM), sqrt(sum(XM^2) / k))
    if (products && !is.null(lm_d)) for (p in which(lm_d[j, 1, ])) {
      A <- Xs[, p] * XM; a <- Xs[, p]
      r <- qr.resid(qrj, a); if (sqrt(sum(r^2)) <= 1e-10 * sqrt(sum(a^2))) r[] <- 0
      add(qr.resid(qrj, A) + outer(r, mu), sqrt((sum(A^2) + sum(a^2)) / (k + 1)))
    }
  }
  if (!nb) return(integer(0))
  sv <- svd(Rt, nu = 0, nv = k)
  d <- c(sv$d, rep(0, k - length(sv$d)))
  null <- which(d <= tol * sqrt(nb))
  if (!length(null)) return(integer(0))
  v <- abs(sv$v[, null, drop = FALSE])
  Md[apply(v, 1, max) > 1e-6]
}

# ---- separation ----------------------------------------------------------------------
# Extreme groups in the data: for a categorical item and a moderator column with two values among the cases that
# answered the item (a binary moderator, e.g. a dummy of a factor), a group in which every observed response is in
# the item's lowest or in its highest category. One row per item, moderator and group (indices: item, mod; the group's
# value, the other group's value, the number of responses, which extreme); NULL if there is none. Along a continuous
# moderator separation can only be suspected after fitting (a large threshold shift, .large_shift).
.extreme_groups <- function(Y, X, cont) {
  out <- NULL
  for (j in which(!cont)) {
    o <- !is.na(Y[, j]); if (!any(o)) next              # only the cases in which the item was answered
    K <- max(Y[o, j]) + 1
    for (q in seq_len(ncol(X))) {
      vals <- sort(unique(X[o, q])); if (length(vals) != 2) next
      for (v in vals) {
        y <- Y[o & X[, q] == v, j]
        ext <- if (all(y == 0)) "lowest" else if (all(y == K - 1)) "highest" else next
        out <- rbind(out, data.frame(item = j, mod = q, value = v, other = vals[vals != v], n = length(y),
                                     extreme = ext))
      }
    }
  }
  out
}

# Separated groups of one categorical item (responses y, coded 0..K-1): sets of cases, defined by values of the item's
# two-valued threshold moderators, in which every observed response is in the lowest (or every one in the highest)
# category, and which the item's threshold design At can move alone (the group's indicator lies in the span of At on
# the observed rows o): only then can the group's threshold location go to infinity without changing the other cases,
# which is separation. Candidate groups are the distinct rows of every subset of those columns (one column: a group of
# a binary moderator; all dummies of a factor: each level, the reference level included; with another binary moderator
# also moderating the item, the reference level across its values). This is a sufficient condition: a direction that
# moves several groups together, e.g. one to its lowest and another to its highest category, is not found. Groups
# contained in a larger separated group are not listed again. NULL if there is none; otherwise the rows of all
# separated groups (logical), their evidence, and the columns (of Xq) that define them. With more than 10 two-valued
# columns, only single columns and all of them together are examined.
.separated_groups <- function(y, Xq, At, o, max_cols = 10) {
  two <- which(apply(Xq[o, , drop = FALSE], 2, function(x) length(unique(x)) == 2))
  if (!length(two)) return(NULL)
  K <- max(y[o]) + 1
  subsets <- if (length(two) <= max_cols)
    unlist(lapply(seq_along(two), function(k) utils::combn(two, k, simplify = FALSE)), recursive = FALSE)
  else c(as.list(two), list(two))
  Ao <- At[o, , drop = FALSE]; s <- sqrt(colSums(Ao^2)); s[!(s > 0)] <- 1
  qa <- qr(sweep(Ao, 2, s, "/"))
  groups <- list()
  for (S in subsets) {
    key <- do.call(paste, c(lapply(S, function(k) format(Xq[, k], digits = 15)), sep = "\r"))
    for (v in unique(key[o])) {
      g <- o & key == v
      ext <- if (all(y[g] == 0)) "lowest" else if (all(y[g] == K - 1)) "highest" else next
      ind <- as.numeric(g[o])
      if (sum(qr.resid(qa, ind)^2) > 1e-10 * sum(ind)) next          # the design cannot move this group alone
      if (any(vapply(groups, function(h) identical(h$rows, g), TRUE))) next
      r <- which(g)[1]
      groups[[length(groups) + 1]] <- list(rows = g, cols = S, n = sum(g), extreme = ext,
                                           where = paste(sprintf("%s = %s", colnames(Xq)[S], format(Xq[r, S])),
                                                         collapse = ", "))
    }
  }
  if (!length(groups)) return(NULL)
  inner <- vapply(seq_along(groups), function(a) any(vapply(seq_along(groups), function(b)
    b != a && groups[[b]]$n > groups[[a]]$n && all(groups[[b]]$rows[groups[[a]]$rows]), TRUE)), TRUE)
  groups <- groups[!inner]
  list(rows = Reduce(`|`, lapply(groups, `[[`, "rows")),
       evidence = vapply(groups, function(h) sprintf("all %d responses with %s in the %s category", h$n, h$where,
                                                     h$extreme), ""),
       columns = sort(unique(unlist(lapply(groups, `[[`, "cols")))))
}

# Separation along a single moderator with more than two values (x; the only moderator of the item's thresholds): the
# item's categories are in order along x without overlap, increasing or decreasing (every category's largest x is at
# most the next category's smallest; values shared by adjacent categories, ties, are allowed). The item's threshold
# location then diverges with its slope, and only the cases at the shared values keep a response probability between
# 0 and 1, so they are the rows that stay informative. NULL if not separated (also with x two-valued, which
# .separated_groups covers); otherwise the uninformative rows, the evidence, and along = TRUE. A sufficient condition
# like that of .separated_groups; an item whose thresholds depend on further moderators is not examined.
.separated_along <- function(y, x, o, name) {
  xx <- x[o]; if (length(unique(xx)) <= 2) return(NULL)
  yy <- y[o]; K <- max(yy) + 1; f <- factor(yy, levels = 0:(K - 1))
  lo <- tapply(xx, f, min); hi <- tapply(xx, f, max)
  if (anyNA(lo) || K < 2) return(NULL)
  inc <- all(hi[-K] <= lo[-1]); dec <- all(lo[-K] >= hi[-1])
  if (!inc && !dec) return(NULL)
  ties <- unname(if (inc) hi[-K][hi[-K] == lo[-1]] else lo[-K][lo[-K] == hi[-1]])
  list(rows = o & !(x %in% ties), columns = 1L, along = TRUE,
       evidence = sprintf("the %d responses are ordered by %s without overlap (%s)%s", sum(o), name,
                          if (inc) "higher categories at higher values" else "higher categories at lower values",
                          if (length(ties)) sprintf("; adjacent categories meet at %s = %s", name,
                                                    paste(format(ties), collapse = ", ")) else ""))
}

# Directions in the coefficients of a design that the rows of A_inf leave undetermined but the rows of A_all
# determine: the null space of A_inf, without the part that is also in the null space of A_all (aliases that do not
# come from the dropped rows). Columns are compared after scaling them to unit length on A_all, so the result does not
# depend on the units of the moderators; the returned directions are in the coefficients' own units (one per column).
.lost_directions <- function(A_all, A_inf, tol = 1e-8) {
  p <- ncol(A_all); if (!p) return(matrix(0, 0, 0))
  s <- sqrt(colSums(A_all^2)); s[!(s > 0)] <- 1
  nb <- function(A) {
    if (!nrow(A)) return(diag(p))
    sv <- svd(sweep(A, 2, s, "/"), nu = 0, nv = p); d <- c(sv$d, rep(0, p - length(sv$d)))
    sv$v[, d <= tol * max(d[1], 1), drop = FALSE]
  }
  N0 <- nb(A_all); N1 <- nb(A_inf)
  if (!ncol(N1)) return(matrix(0, p, 0))
  R <- if (ncol(N0)) N1 - N0 %*% crossprod(N0, N1) else N1
  sv <- svd(R); L <- sv$u[, sv$d > 1e-6, drop = FALSE]
  L[abs(L) < 1e-8] <- 0                                 # rounding in the null space is not a component
  L / s
}

# Separation and what it takes from the model. When a group of cases answers a categorical item in one extreme
# category only, and the item's threshold design can move that group's threshold location alone (see
# .separated_groups: a group of a binary moderator, a level of a factor, the reference level included), the likelihood
# rises without bound as that location moves outward (no finite maximum): in the limit the group's responses to the
# item have probability 1 and carry no information. What the data can no longer determine follows from the item's design on the
# rows that stay informative (the cases that answered the item, outside every such group): a direction in the item's
# threshold coefficients (all thresholds together, and the threshold moderation effects) or in its loading coefficients
# on a factor that leaves every informative row unchanged, and is determined on all observed rows (not an alias that
# exists without separation). A coefficient is flagged when it has a component in such a direction; a combination of
# flagged coefficients can still be estimable (e.g. the ordinary group's loading). Threshold coefficients get role
# "diverges" (they move with the group's diverging location), loading coefficients "not_informed" (the separated group
# was their only source of information). A loading fixed at 1 (a marker) is not a coefficient. With one binary
# moderator, values a (ordinary group) and b (separated), the moderation effect is always flagged; the thresholds (and
# the baseline loading) only if a != 0, e.g. when the separated group is the reference level or the moderator is coded
# 1/2. An extreme group of a moderator that does not moderate the item's thresholds is not separation (its loading
# stays finite; see .warn_loading_only_extreme).
# Returns one row per flagged parameter (item, moderator, evidence, parameters, source, role), with attribute "lost":
# per item, the undetermined directions over its threshold coefficients and over its loading coefficients on each
# factor (rows named by parameter); NULL if there is no separation.
.separation_flags <- function(Y, X, tm, lm, loadings, fixed_l0, pt, items, moderators, only = NULL) {
  out <- NULL; lost <- list()
  for (j in intersect(which(rowSums(tm) > 0), only %||% seq_len(nrow(tm)))) {
    if (!any(pt$block == "tau" & pt$item %in% j)) next             # categorical items only
    qt <- which(tm[j, ]); o <- !is.na(Y[, j])
    At <- cbind(1, X[, qt, drop = FALSE])                           # threshold design: all thresholds, then effects
    s <- .separated_groups(Y[, j], X[, qt, drop = FALSE], At, o)
    # separation along a single moderator with more than two values (S13): the item's categories in order along it
    if (is.null(s) && length(qt) == 1) s <- .separated_along(Y[, j], X[, qt], o, moderators[qt])
    if (is.null(s)) next
    inf <- o & !s$rows
    ev <- paste(s$evidence, collapse = "; ")
    smod <- paste(unique(moderators[qt[s$columns]]), collapse = ", ")
    flag <- function(names, role, mod) data.frame(item = items[j], moderator = mod, evidence = ev, parameters = names,
                                                  source = "data", role = role, stringsAsFactors = FALSE)
    tau <- pt$name[pt$block == "tau" & pt$item %in% j]
    beta <- vapply(qt, function(q) pt$name[pt$block == "beta" & pt$item %in% j & pt$mod %in% q], "")
    if (isTRUE(s$along)) {
      # along a moderator the location diverges with the slope (the thresholds over the slope tend to the points where
      # the categories meet), so the thresholds and the effect are all flagged
      out <- rbind(out, flag(tau, "diverges", smod), flag(beta, "diverges", smod))
    } else {
      # thresholds: one column for all thresholds together (they shift together), one per threshold moderation effect
      Lt <- .lost_directions(At[o, , drop = FALSE], At[inf, , drop = FALSE])
      on <- rowSums(abs(Lt)) > 0
      if (ncol(Lt)) {
        rownames(Lt) <- c("tau", beta); lost[[items[j]]]$thresholds <- Lt
        if (on[1]) out <- rbind(out, flag(tau, "diverges", smod))
        for (k in which(on[-1])) out <- rbind(out, flag(beta[k], "diverges", moderators[qt[k]]))
      }
    }
    # loadings on each factor: the baseline loading (unless fixed) and the loading moderation effects
    for (d in which(loadings[j, ])) {
      ql <- which(lm[j, d, ])
      Al <- cbind(if (!fixed_l0[j, d]) 1, X[, ql, drop = FALSE])
      if (!ncol(Al)) next
      Ll <- .lost_directions(Al[o, , drop = FALSE], Al[inf, , drop = FALSE])
      if (!ncol(Ll)) next
      l0 <- if (!fixed_l0[j, d]) pt$name[pt$block == "lambda0" & pt$item %in% j & pt$factor %in% d]
      l1 <- vapply(ql, function(q) pt$name[pt$block == "lambda1" & pt$item %in% j & pt$factor %in% d & pt$mod %in% q], "")
      rownames(Ll) <- c(l0, l1); lost[[items[j]]]$loadings[[as.character(d)]] <- Ll
      onl <- rowSums(abs(Ll)) > 0
      if (length(l0) && onl[1]) out <- rbind(out, flag(l0, "not_informed", smod))
      for (k in which(onl[length(l0) + seq_along(l1)])) out <- rbind(out, flag(l1[k], "not_informed", moderators[ql[k]]))
    }
  }
  if (is.null(out)) return(NULL)
  rownames(out) <- NULL
  structure(out, lost = lost)
}

# A warning, when the model is built, for an item that one group of a binary moderator answers entirely in its lowest
# or in its highest category, while that moderator moderates the item's loading but not its thresholds. This is not
# separation, and the loading in that group stays finite, but the likelihood may have no finite maximum: the item's
# loading in the other group can grow without bound (the item becomes a step function of the factor there), with the
# shared thresholds following. Fitted values cannot always tell this from a finite solution, so it is a warning.
.warn_loading_only_extreme <- function(extreme, tm, lm, items, moderators, Y) {
  if (is.null(extreme)) return(invisible())
  k <- !tm[cbind(extreme$item, extreme$mod)] &
    vapply(seq_len(nrow(extreme)), function(r) any(lm[extreme$item[r], , extreme$mod[r]]), TRUE)
  if (!any(k)) return(invisible())
  e <- extreme[k, , drop = FALSE]
  warning(sprintf(paste0("%s: the loading depends on that moderator but the thresholds do not. The likelihood may then ",
                         "have no finite maximum (the loading in the other group can grow without bound); if the fit ",
                         "reports a saddle point or extreme loadings, consider moderating the item's thresholds by that ",
                         "moderator as well (a different model, in which this is separation; see ?mofia_model)."),
                  paste(sprintf("Item '%s' has all %d responses with %s = %s in its %s category", items[e$item], e$n,
                                moderators[e$mod], format(e$value), e$extreme), collapse = "; ")), call. = FALSE)
}

# A warning, when the model is built, for a group of a binary moderator with fewer than 5 cases, overall or among the
# cases that answered an item that this moderator moderates: the effects of that moderator then rest on very few
# cases, and their estimates and tests are unreliable (with a single case, a factor-variance effect can get a tiny
# p-value). A descriptive threshold: the counts alone show neither divergence nor non-identification.
.small_group_n <- 5
.warn_small_groups <- function(Y, X, tm, lm, rm_, items, moderators) {
  msg <- character(0)
  for (q in seq_len(ncol(X))) {
    vals <- sort(unique(X[, q])); if (length(vals) != 2) next
    n <- vapply(vals, function(v) sum(X[, q] == v), 1)
    parts <- if (any(n < .small_group_n))
      sprintf("%d case(s) with %s = %s", n[n < .small_group_n], moderators[q], format(vals[n < .small_group_n]))
    for (j in which(tm[, q] | apply(lm[, , q, drop = FALSE], 1, any) | rm_[, q])) {
      nj <- vapply(vals, function(v) sum(X[, q] == v & !is.na(Y[, j])), 1)
      small <- nj < .small_group_n & n >= .small_group_n
      if (any(small))
        parts <- c(parts, sprintf("%d response(s) to item '%s' with %s = %s", nj[small], items[j], moderators[q],
                                  format(vals[small])))
    }
    if (length(parts)) msg <- c(msg, paste(parts, collapse = ", "))
  }
  if (length(msg))
    warning(sprintf(paste0("Very small groups of a binary moderator (%s). Effects of that moderator rest on so few cases ",
                           "that their estimates and tests are unreliable."), paste(msg, collapse = "; ")), call. = FALSE)
  invisible()
}

# deterministic values without special structure for the generic rank checks below (no random-number side effects)
.generic <- function(n, k = 1) { x <- sin(seq_len(n) * 12.9898 + k * 78.233) * 43758.5453; x - floor(x) - 0.5 }

# Is the vector y (over the observed moderator cells) in the column span of B? Relative to its norm, after
# normalizing y; a vector that is not finite cannot be judged and counts as not in the span (no alias is declared).
.in_span <- function(y, B, tol = 1e-8) {
  if (!all(is.finite(y)) || !all(is.finite(B))) return(FALSE)
  m <- max(abs(y)); if (m == 0) return(TRUE)
  y <- y / m; ny <- sqrt(sum(y^2))
  if (!ncol(B)) return(FALSE)
  sqrt(sum(qr.resid(qr(B), y)^2)) <= tol * ny
}

# Scale alias (see .check_identification): is a rescaling of factor d by k(x) = exp(g x_q) offset exactly, for generic
# parameter values, by the loadings of all its items, its mean and (linear parameterization) its covariances? Over the
# distinct observed moderator rows. The log-variance and the mean have no free intercept (x = 0 is the reference), so
# k(0) = 1 and the mean stays in the span of its moderators alone; loadings and covariances have an intercept. Columns
# are scaled (not centred) first, which changes no span.
.scale_alias <- function(X, d, q, on_d, lm, mean_mod, pairs, cor_mod, cov_param) {
  Xc <- unique(X); sdv <- apply(Xc, 2, stats::sd); sdv[!is.finite(sdv) | sdv == 0] <- 1
  Xc <- sweep(Xc, 2, sdv, "/"); one <- rep(1, nrow(Xc))
  # bases with an intercept span the same space with centered columns, which keeps a moderator far from 0 (e.g. coded
  # 20240101/20240102) numerically stable; the mean's basis has no intercept and keeps its columns as they are. The
  # rescaling exp(c x_q) is centered too: a constant factor does not change span membership, and exp() of a moderator
  # far from 0 would otherwise under- or overflow.
  Xi <- sweep(Xc, 2, colMeans(Xc))
  k <- exp(0.4 * Xi[, q] * (1 + abs(.generic(1, 5))))
  for (j in on_d) {
    B <- cbind(one, Xi[, lm[j, d, ], drop = FALSE])
    lam <- drop(B %*% (c(1, rep(0, ncol(B) - 1)) + 0.3 * .generic(ncol(B), 10 + j)))
    if (!.in_span(lam / k, B)) return(FALSE)
  }
  Md <- which(mean_mod[d, ])
  if (length(Md)) {
    B <- Xc[, Md, drop = FALSE]; mu <- drop(B %*% (0.5 + .generic(ncol(B), 20)))
    if (!.in_span(mu * k, B)) return(FALSE)
  }
  if (cov_param == "linear") for (p in which(pairs[, 1] == d | pairs[, 2] == d)) {
    B <- cbind(one, Xi[, cor_mod[p, ], drop = FALSE])
    cv <- drop(B %*% (c(0.3, rep(0, ncol(B) - 1)) + .generic(ncol(B), 30 + p)))
    if (!.in_span(cv * k, B)) return(FALSE)
  }
  TRUE
}

# Joint mean alias (see .check_identification): shifts c_dm of the moderated factor means (columns (d, m) with
# mean_mod[d, m]) change item j's linear predictor by sum_dm lambda_jd(x) x_m c_dm, with generic loadings
# lambda_jd(x) = lambda0 + x' lambda1 over the item's loading moderators; item j absorbs the part in the span of 1 and
# its threshold/intercept moderators. If the stacked unabsorbed parts have a null space, a joint shift is offset
# exactly: returns the factors and moderators involved (NULL if none). The moderators are scaled but not centred
# (centring would change lambda_jd(x) x_m by a multiple of lambda_jd(x), which need not be absorbed).
.joint_mean_alias <- function(X, loadings, lm, tm, mean_mod, tol = 1e-8) {
  cols <- which(mean_mod, arr.ind = TRUE); if (!nrow(cols)) return(NULL)
  cols <- cols[order(cols[, 1], cols[, 2]), , drop = FALSE]
  Xc <- unique(X); sdv <- apply(Xc, 2, stats::sd); sdv[!is.finite(sdv) | sdv == 0] <- 1
  Xc <- sweep(Xc, 2, sdv, "/"); one <- rep(1, nrow(Xc))
  M <- NULL
  for (j in seq_len(nrow(loadings))) {
    if (!any(loadings[j, cols[, 1]])) next
    qj <- qr(cbind(one, Xc[, tm[j, ], drop = FALSE]))
    blk <- vapply(seq_len(nrow(cols)), function(c) {
      d <- cols[c, 1]; m <- cols[c, 2]; if (!loadings[j, d]) return(numeric(nrow(Xc)))
      B <- cbind(one, Xc[, lm[j, d, ], drop = FALSE])
      lam <- drop(B %*% (c(1, rep(0, ncol(B) - 1)) + 0.3 * .generic(ncol(B), 40 + 7 * j + d)))
      qr.resid(qj, lam * Xc[, m])
    }, numeric(nrow(Xc)))
    M <- rbind(M, matrix(blk, nrow(Xc)))
  }
  if (is.null(M)) return(NULL)
  nrm <- sqrt(colSums(M^2))
  if (any(nrm == 0)) { z <- which(nrm == 0)[1]; return(list(factors = cols[z, 1], mods = cols[z, 2])) }
  sv <- svd(sweep(M, 2, nrm, "/"), nu = 0)
  d <- c(sv$d, rep(0, ncol(M) - length(sv$d)))
  null <- which(d <= tol * max(d))
  if (!length(null)) return(NULL)
  v <- abs(sv$v[, null, drop = FALSE]); inv <- apply(v, 1, max) > 1e-6
  list(factors = sort(unique(cols[inv, 1])), mods = sort(unique(cols[inv, 2])))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# items x moderators logical matrix from the flexible input forms
.item_mod <- function(x, items, moderators, what) {
  m <- matrix(FALSE, length(items), length(moderators), dimnames = list(items, moderators))
  if (is.null(x) || identical(x, FALSE)) return(m)
  if (isTRUE(x)) { m[] <- TRUE; return(m) }
  if (is.character(x) && is.null(dim(x))) {
    bad <- setdiff(x, items); if (length(bad)) stop("Unknown item(s) in ", what, ": ", paste(bad, collapse = ", "))
    m[x, ] <- TRUE; return(m)
  }
  if (is.list(x) && !is.data.frame(x)) {
    if (length(x) && (is.null(names(x)) || any(names(x) == "")))
      stop("'", what, "' given as a list must be named (item = moderators).", call. = FALSE)
    for (r in names(x)) {
      if (!r %in% items) stop("Unknown item in ", what, ": ", r)
      if (is.null(x[[r]]) || identical(x[[r]], FALSE)) next
      mods <- if (isTRUE(x[[r]])) moderators else x[[r]]
      if (!is.character(mods)) stop("Entries of '", what, "' must be moderator names or TRUE: ", r, call. = FALSE)
      bad <- setdiff(mods, moderators); if (length(bad)) stop("Unknown moderator(s) in ", what, ": ", paste(bad, collapse = ", "))
      m[r, mods] <- TRUE
    }
    return(m)
  }
  if (is.logical(x) && is.null(dim(x)) && length(x) == 1) { m[] <- x; return(m) }
  .named_logical(x, dimnames(m), c("items", "moderators"), what)
}

# factors x moderators logical matrix
.factor_mod <- function(x, factors, moderators, what) {
  m <- matrix(FALSE, length(factors), length(moderators), dimnames = list(factors, moderators))
  if (is.null(x) || identical(x, FALSE) || !length(moderators)) return(m)
  if (isTRUE(x)) { m[] <- TRUE; return(m) }
  if (is.character(x) && is.null(dim(x))) {
    bad <- setdiff(x, moderators); if (length(bad)) stop("Unknown moderator(s) in ", what, ": ", paste(bad, collapse = ", "))
    m[, x] <- TRUE; return(m)
  }
  if (is.list(x) && !is.data.frame(x)) {
    if (length(x) && (is.null(names(x)) || any(names(x) == "")))
      stop("'", what, "' given as a list must be named (factor = moderators).", call. = FALSE)
    for (f in names(x)) {
      if (!f %in% factors) stop("Unknown factor in ", what, ": ", f)
      if (is.null(x[[f]]) || identical(x[[f]], FALSE)) next
      mods <- if (isTRUE(x[[f]])) moderators else x[[f]]
      if (!is.character(mods)) stop("Entries of '", what, "' must be moderator names or TRUE: ", f, call. = FALSE)
      bad <- setdiff(mods, moderators); if (length(bad)) stop("Unknown moderator(s) in ", what, ": ", paste(bad, collapse = ", "))
      m[f, mods] <- TRUE
    }
    return(m)
  }
  if (is.null(dim(x))) {
    m[] <- matrix(.per_moderator(x, moderators, what), length(factors), length(moderators), byrow = TRUE)
    return(m)
  }
  .named_logical(x, dimnames(m), c("factors", "moderators"), what)
}

# ---- moderators: columns or a one-sided formula -------------------------------------
# Returns the data (cases with missing moderator values already removed) with (i) the
# chosen variables standardized, and (ii) for a formula, the model-matrix columns
# (dummies, interactions, transformations) added; plus the design needed to rebuild
# the moderator matrix for new data.
# the raw variables a moderator specification uses (character vector or formula)
.moderator_vars <- function(moderators) {
  if (is.null(moderators)) return(character(0))
  if (inherits(moderators, "formula")) {
    if (length(moderators) != 2) stop("The moderator formula must be one-sided, e.g. ~ age + male.")
    return(all.vars(moderators))
  }
  as.character(moderators)
}

.moderator_design <- function(data, moderators, standardize) {
  if (is.null(moderators)) moderators <- character(0)
  is_f <- inherits(moderators, "formula")
  vars <- .moderator_vars(moderators)
  miss <- setdiff(vars, names(data))
  if (length(miss)) stop("Not in the data: ", paste(miss, collapse = ", "))
  if (length(vars)) {
    # cases with missing moderator values were removed by mofia_model()
    if (!all(stats::complete.cases(data[, vars, drop = FALSE]))) stop("Missing moderator values.")
    nf <- vars[vapply(vars, function(v) is.numeric(data[[v]]) && any(!is.finite(data[[v]])), TRUE)]
    if (length(nf)) stop("Moderators must be finite numbers; not finite in: ", paste(nf, collapse = ", "), call. = FALSE)
  }
  raw <- data[, vars, drop = FALSE]                    # moderator variables on their original scale
  rownames(raw) <- NULL
  # description of each raw variable (on its original scale), used for plots and new data
  info <- lapply(vars, function(v) {
    x <- data[[v]]
    if (is.numeric(x) || is.logical(x)) {
      ux <- sort(unique(as.numeric(x)))
      c(if (length(ux) <= 2) list(type = "binary", values = ux)
        else list(type = "continuous", mean = mean(x), sd = stats::sd(x), range = range(x)),
        list(logical = is.logical(x)))                  # new data are given the same class (see .design_X)
    } else list(type = "factor", levels = levels(droplevels(factor(x))))
  })
  names(info) <- vars
  std <- if (isTRUE(standardize)) vars[vapply(info, function(i) i$type == "continuous", TRUE)]
         else if (is.character(standardize)) standardize else character(0)
  bad <- setdiff(std, vars[vapply(info, function(i) i$type == "continuous", TRUE)])
  if (length(bad)) stop("Only continuous moderators can be standardized: ", paste(bad, collapse = ", "))
  scaling <- list()
  for (v in std) {
    scaling[[v]] <- c(mean = info[[v]]$mean, sd = info[[v]]$sd)
    data[[v]] <- (data[[v]] - info[[v]]$mean) / info[[v]]$sd
  }
  if (!is_f) {
    for (q in vars) if (!is.numeric(data[[q]]) && !is.logical(data[[q]]))
      stop("Moderator '", q, "' is not numeric. Give the moderators as a formula (e.g. ~ ", q,
           ") to dummy-code it automatically.")
    for (q in vars) data[[q]] <- as.numeric(data[[q]])
    return(list(data = data, moderators = vars, raw = raw,
                design = list(type = "columns", vars = vars, info = info, scaling = scaling)))
  }
  tt <- stats::terms(moderators)
  if (attr(tt, "intercept") == 0) stop("The moderator formula must keep the intercept (do not use '- 1' or '+ 0').")
  if (!length(attr(tt, "term.labels"))) stop("The moderator formula has no terms.")
  mf <- stats::model.frame(tt, data, na.action = stats::na.pass)
  # factor moderators: levels without cases are dropped (they would give constant dummy columns), and every factor,
  # ordered ones too, is coded by dummies against its first level, whatever options(contrasts) says
  fac <- names(mf)[vapply(mf, function(v) is.factor(v) || is.character(v), TRUE)]
  for (v in fac) mf[[v]] <- droplevels(as.factor(mf[[v]]))
  # the model frame's terms carry 'predvars': data-dependent transformations such as
  # scale() or poly() are re-applied to new data with the training values
  tt <- .fix_predvars(stats::terms(mf), mf)
  mm <- stats::model.matrix(tt, mf, contrasts.arg = if (length(fac))
    stats::setNames(rep(list("contr.treatment"), length(fac)), fac))
  xlev <- stats::.getXlevels(tt, mf); contr <- attr(mm, "contrasts")
  asg <- attr(mm, "assign")[colnames(mm) != "(Intercept)"]
  mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  # commas separate the indices in parameter names; terms such as poly(x, 2) get ';'
  mods <- gsub(",[[:space:]]*", "; ", colnames(mm))
  # the columns of each term of the formula (a factor's dummies, an interaction's products): a term's name, such as
  # "AgeGroup", stands for all its columns wherever moderators are named
  tl <- attr(tt, "term.labels")
  term_columns <- split(mods, factor(tl[asg], levels = tl))
  for (k in seq_along(mods)) data[[mods[k]]] <- unname(mm[, k])
  list(data = data, moderators = mods, raw = raw,
       design = list(type = "formula", formula = moderators, terms = tt, xlevels = xlev, contrasts = contr,
                     vars = vars, info = info, scaling = scaling, term_columns = term_columns))
}

# stats::makepredictcall() keeps the training centre and scale of scale() in 'predvars' only for calls written
# 'scale(...)' (stats:::makepredictcall.default compares the name), and only by appending named arguments (a call with
# positional ones, scale(x, TRUE, FALSE), then fails). A workaround for that R limitation: every call to base::scale,
# qualified or not, is rebuilt from the original term with its arguments matched to scale()'s formals, and each
# component that was applied (center, scale) is frozen at its training value, taken from the attributes of its
# model-frame column; a component that was switched off (FALSE) stays off.
.fix_predvars <- function(tt, mf) {
  pv <- attr(tt, "predvars"); vars <- attr(tt, "variables"); if (is.null(pv) || is.null(vars)) return(tt)
  env <- environment(tt) %||% baseenv()                  # where the formula was written: a scale() defined there is not base's
  is_scale <- function(f) tryCatch(identical(eval(f, env), base::scale), error = function(e) FALSE)
  for (i in seq_along(vars)[-1]) {
    e <- vars[[i]]
    if (!is.call(e) || !is_scale(e[[1]])) next
    m <- tryCatch(match.call(base::scale, e), error = function(err) NULL); if (is.null(m)) next
    v <- mf[[i - 1]]
    for (a in c("center", "scale")) {
      z <- attr(v, paste0("scaled:", a))
      if (!is.null(z)) m[[a]] <- unname(z) else if (is.null(m[[a]]) || !isFALSE(m[[a]])) m[[a]] <- FALSE
    }
    pv[[i]] <- m
  }
  attr(tt, "predvars") <- pv
  tt
}

# moderator matrix for new data (raw variables on their original scale)
.design_X <- function(model, newdata) {
  d <- model$design
  newdata <- as.data.frame(newdata)
  miss <- setdiff(d$vars, names(newdata))
  if (length(miss)) stop("'newdata' lacks the moderator variable(s): ", paste(miss, collapse = ", "))
  # each moderator variable of the same kind as in the fitted data (a number given as text would otherwise become a
  # factor, and a factor given as numbers a single numeric column), and finite
  for (v in d$vars) {
    x <- newdata[[v]]; typ <- d$info[[v]]$type %||% NA_character_
    if (typ %in% c("binary", "continuous") && !(is.numeric(x) || is.logical(x)))
      stop(sprintf("Moderator '%s' is numeric in the fitted data but of class '%s' in 'newdata'.", v, class(x)[1]),
           call. = FALSE)
    if (identical(typ, "factor") && is.numeric(x))
      stop(sprintf("Moderator '%s' is a factor in the fitted data; give it as a factor or as text in 'newdata'.", v),
           call. = FALSE)
    if (is.numeric(x) && any(is.infinite(x)))
      stop(sprintf("Moderator values in 'newdata' must be finite; '%s' has infinite values.", v), call. = FALSE)
    # the class of the fitted data: in a formula, a logical variable gives a dummy column and a numeric one itself
    if (isTRUE(d$info[[v]]$logical) && is.numeric(x)) {
      if (any(!x %in% c(0, 1, NA))) stop(sprintf("Moderator '%s' is logical in the fitted data; give TRUE/FALSE (or 1/0) in 'newdata'.", v), call. = FALSE)
      newdata[[v]] <- as.logical(x)
    } else if (identical(d$info[[v]]$logical, FALSE) && is.logical(x)) newdata[[v]] <- as.numeric(x)
  }
  for (v in names(d$scaling)) newdata[[v]] <- (newdata[[v]] - d$scaling[[v]][["mean"]]) / d$scaling[[v]][["sd"]]
  if (d$type == "columns") {
    X <- as.matrix(newdata[, model$moderators, drop = FALSE])
  } else {
    tt <- stats::delete.response(d$terms)
    mf <- stats::model.frame(tt, newdata, xlev = d$xlevels, na.action = stats::na.pass)
    X <- stats::model.matrix(tt, mf, contrasts.arg = d$contrasts)
    X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  }
  X <- matrix(as.numeric(X), nrow(newdata), length(model$moderators), dimnames = list(NULL, model$moderators))
  if (anyNA(newdata[, d$vars, drop = FALSE])) stop("Missing moderator values in 'newdata'.")
  bad <- colnames(X)[colSums(!is.finite(X)) > 0]
  if (length(bad))
    stop(sprintf("The moderator term(s) %s are not finite for some rows of 'newdata' (e.g. a transformation such as 1/x at 0).",
                 paste(sprintf("'%s'", bad), collapse = ", ")), call. = FALSE)
  X
}

# lavaan-style measurement syntax: "f1 =~ y1 + y2 + y3; f2 =~ y4 + y5" (statements may
# span several lines; a new statement starts at "<name> =~")
.parse_loadings <- function(txt) {
  txt <- gsub("#[^\n]*", "", txt)
  txt <- gsub("[\r\n\t]", " ", txt)
  txt <- gsub("([A-Za-z.][A-Za-z0-9._]*[[:space:]]*=~)", ";\\1", txt, perl = TRUE)
  stm <- trimws(unlist(strsplit(txt, ";", fixed = TRUE)))
  stm <- stm[nzchar(stm)]
  if (!length(stm)) stop("No measurement statements ('factor =~ items') found.")
  out <- list()
  for (l in stm) {
    parts <- strsplit(l, "=~", fixed = TRUE)[[1]]
    if (length(parts) != 2) stop("Cannot read the measurement statement: ", l)
    f <- trimws(parts[1]); its <- trimws(strsplit(parts[2], "+", fixed = TRUE)[[1]]); its <- its[nzchar(its)]
    if (!nzchar(f) || !length(its)) stop("Cannot read the measurement statement: ", l)
    out[[f]] <- unique(c(out[[f]], its))
  }
  out
}

#' Remove moderation effects from a model
#'
#' Returns the model with selected moderation parameters removed, e.g. to build
#' the restricted model for a likelihood-ratio test.
#'
#' @param model A `mofia_model` (or a fitted `mofia` object, whose model is used).
#' @param drop The parameters to remove: names as in `coef()` (e.g.
#'   `"beta[Aliens,Male]"`) or labels as in [summary.mofia()] (e.g.
#'   `"Aliens ~ Male"`, `"UB =~ Aliens x Age"`, `"log var(UB) ~ Male"`; spaces
#'   around `~`, `=~` and `~~` do not matter). Only moderation effects can be
#'   removed: `lambda1`, `beta`, `gamma`, `delta`, `zcor1`/`cov1`, `omega` and
#'   `gap` parameters. Drop all gap slopes for a given item and moderator
#'   together. Dropping its common shift (`beta`) leaves its gap slopes intact.
#' @return A `mofia_model`.
#' @examples
#' data(parabelief)
#' m1 <- mofia_model(parabelief, items = c("SpiritsGhosts", "GnomesElves", "Aliens",
#'                   "DevilPossession", "Sorcery", "HauntedPlaces"),
#'                   moderators = c("Age", "Male"), threshold_moderation = "DevilPossession")
#' m0 <- mofia_drop(m1, c("beta[DevilPossession,Age]", "beta[DevilPossession,Male]"))
#' # the same with the labels of summary()
#' m0b <- mofia_drop(m1, c("DevilPossession ~ Age", "DevilPossession ~ Male"))
#' @export
mofia_drop <- function(model, drop) {
  if (inherits(model, "mofia")) model <- model$model
  lm <- model$loading_mod; tm <- model$threshold_mod; mm <- model$mean_mod
  vm <- model$var_mod; cm <- model$cor_mod; rm_ <- model$resvar_mod
  sm <- model$spacing_mod
  # the parameter table holds the indices; names are not parsed (items and formula terms may contain ',' or '[')
  pt <- model$par
  given <- as.character(drop)
  drop <- .resolve_params(model, given)         # names or labels as in summary()
  for (i in seq_along(drop)) {
    n <- drop[i]; shown <- if (identical(n, given[i])) n else sprintf("%s (%s)", given[i], n)
    k <- match(n, pt$name); if (is.na(k)) stop("Not a parameter of this model: ", n)
    b <- pt$block[k]; j <- pt$item[k]; d <- pt$factor[k]; q <- pt$mod[k]
    if (b == "lambda1") lm[j, d, q] <- FALSE
    else if (b == "beta") tm[j, q] <- FALSE
    else if (b == "gamma") mm[d, q] <- FALSE
    else if (b == "delta") vm[d, q] <- FALSE
    else if (b == "r1") cm[pt$pair[k], q] <- FALSE
    else if (b == "omega") rm_[j, q] <- FALSE
    else if (b == "gap") {
      needed <- pt$name[pt$block == "gap" & pt$item %in% j & pt$mod %in% q]
      if (!all(needed %in% drop))
        stop("Drop all gap slopes for an item and moderator together: ", paste(needed, collapse = ", "), call. = FALSE)
      sm[j, q] <- FALSE
    } else stop("Only moderation effects can be dropped (lambda1, beta, gamma, delta, zcor1/cov1, omega, gap): ", shown)
  }
  .rebuild(model, loading_mod = lm, threshold_mod = tm, mean_mod = mm, var_mod = vm, cor_mod = cm,
           resvar_mod = rm_, spacing_mod = sm)
}

# rebuild a model from its own data with changed moderation patterns. With
# check_identification = FALSE the model is only used to evaluate scores (e.g. the
# union of all score-test candidates, which need not be identified jointly).
.rebuild <- function(model, ..., check_identification = TRUE) {
  if (!check_identification) {
    old <- .mofia_state$check_identification; .mofia_state$check_identification <- FALSE
    on.exit(.mofia_state$check_identification <- old)
  }
  Y <- model$Y
  for (j in seq_len(model$P)) if (!model$cont[j]) Y[, j] <- model$levels[[j]][Y[, j] + 1]
  dat <- data.frame(Y, model$X, check.names = FALSE)
  args <- list(data = dat, items = model$items, moderators = model$moderators, loadings = model$loadings,
               factors = model$factors, loading_mod = model$loading_mod, threshold_mod = model$threshold_mod,
               threshold_spacing = model$threshold_spacing %||% "constant", spacing_mod = model$spacing_mod,
               mean_mod = model$mean_mod, var_mod = model$var_mod, cor_mod = model$cor_mod,
               cov_param = model$cov_param, identification = model$identification,
               markers = if (identical(model$identification, "marker")) model$items[model$markers] else NULL,
               continuous = model$items[model$cont], resvar_mod = model$resvar_mod,
               experimental_cor = model$experimental_cor, sparse = 0)
  args <- utils::modifyList(args, list(...))
  # internally the old names of the specifications (those of the model's components); mofia_model() takes the new ones
  dep <- c(loading_mod = "loading_moderation", threshold_mod = "threshold_moderation", mean_mod = "mean_moderation",
           var_mod = "var_moderation", cor_mod = "cor_moderation", resvar_mod = "resvar_moderation",
           spacing_mod = "spacing_moderation")
  rc <- model$rescor
  if (!is.null(rc)) {      # the residual factor is added again by mofia_model(): pass the substantive parts only
    keep <- setdiff(seq_len(model$D), rc$factor); rcp <- model$pairs[, 1] == rc$factor | model$pairs[, 2] == rc$factor
    args$loadings <- args$loadings[, keep, drop = FALSE]; args$factors <- args$factors[keep]
    args$loading_mod <- args$loading_mod[, keep, , drop = FALSE]
    args$mean_mod <- args$mean_mod[keep, , drop = FALSE]; args$var_mod <- args$var_mod[keep, , drop = FALSE]
    args$cor_mod <- args$cor_mod[!rcp, , drop = FALSE]
    args$rescor <- list(items = rc$items, sign = rc$sign)
  }
  k <- names(args) %in% names(dep); names(args)[k] <- dep[names(args)[k]]
  new <- suppressWarnings(do.call(mofia_model, args))
  new$design <- model$design; new$moddata <- model$moddata; new$cases <- model$cases
  new$cluster <- model$cluster                       # the same fitted cases, so the same clusters
  new
}

#' @export
print.mofia_model <- function(x, ...) {
  nc <- sum(x$cont); cat("Moderated factor model\n")
  cat(sprintf("  N = %d; %d item(s) (%s); %d factor(s): %s\n", x$N, x$P,
              paste(c(if (x$P - nc) sprintf("%d categorical", x$P - nc), if (nc) sprintf("%d continuous", nc)), collapse = ", "),
              x$D - !is.null(x$rescor),
              paste(if (is.null(x$rescor)) x$factors else x$factors[-x$rescor$factor], collapse = ", ")))
  cat(sprintf("  moderators: %s\n", if (x$Q) paste(x$moderators, collapse = ", ") else "none"))
  if (length(x$design$scaling)) cat(sprintf("  standardized: %s\n", paste(names(x$design$scaling), collapse = ", ")))
  if (!is.null(cl <- x$cluster))
    cat(sprintf("  clustered by %s: %d clusters of %d to %d cases\n", cl$name, cl$G, min(cl$sizes), max(cl$sizes)))
  cat(sprintf("  identification: %s; %d free parameters\n", x$identification, nrow(x$par)))
  if (any(x$spacing_mod)) cat(sprintf("  threshold spacing: %s (centered on the average threshold)\n", x$threshold_spacing))
  if (length(sp <- .spacing_only_items(x)))
    cat(sprintf("  invariant loading and average threshold, moderated spacing: %s\n", paste(sp, collapse = ", ")))
  tab <- table(factor(x$par$block, levels = c("tau", "nu0", "lambda0", "lambda1", "beta", "omega0", "omega",
                                              "gamma", "delta0", "delta", "r0", "r1", "psi", "gap")))
  lab <- c(tau = "thresholds", nu0 = "intercepts", lambda0 = "loadings", lambda1 = "loading moderation",
           beta = "threshold/intercept moderation", omega0 = "residual variances", omega = "residual-variance moderation",
           gamma = "factor-mean moderation", delta0 = "baseline factor variances", delta = "factor-variance moderation",
           r0 = "factor correlations", r1 = "correlation moderation", psi = "residual-factor variance",
           gap = "threshold spacing moderation")
  tab <- tab[tab > 0]
  for (b in names(tab)) cat(sprintf("    %-32s %d\n", lab[[b]], tab[[b]]))
  if (!is.null(rc <- x$rescor))
    cat(sprintf("  residual correlation: %s and %s (declared sign %s), on %s; pure anchors %s; observed together with two anchors in %d case(s)\n",
                rc$items[1], rc$items[2], if (rc$sign > 0) "+" else "-", rc$on, paste(rc$anchors, collapse = ", "), rc$n_quartet))
  invisible(x)
}

# ---- internal: unpack the parameter vector -------------------------------------
.unpack <- function(theta, spec) {
  pt <- spec$par; P <- spec$P; Q <- spec$Q; D <- spec$D
  tau <- lapply(seq_len(P), function(j) theta[pt$block == "tau" & pt$item %in% j])
  L0 <- matrix(0, P, D); L1 <- array(0, c(P, D, Q)); B <- matrix(0, P, Q)
  np <- spec$npair
  G <- matrix(0, D, Q); Dl <- matrix(0, D, Q); r1 <- matrix(0, np, Q); r0 <- numeric(np)
  s <- pt$block == "lambda0"; L0[cbind(pt$item[s], pt$factor[s])] <- theta[s]
  s <- pt$block == "lambda1"; L1[cbind(pt$item[s], pt$factor[s], pt$mod[s])] <- theta[s]
  s <- pt$block == "beta";    B[cbind(pt$item[s], pt$mod[s])] <- theta[s]
  s <- pt$block == "gamma";   G[cbind(pt$factor[s], pt$mod[s])] <- theta[s]
  s <- pt$block == "delta";   Dl[cbind(pt$factor[s], pt$mod[s])] <- theta[s]
  s <- pt$block == "r0";      r0[pt$pair[s]] <- theta[s]
  s <- pt$block == "r1";      r1[cbind(pt$pair[s], pt$mod[s])] <- theta[s]
  Dl0 <- numeric(D); s <- pt$block == "delta0"; Dl0[pt$factor[s]] <- theta[s]
  nu0 <- numeric(P); s <- pt$block == "nu0"; nu0[pt$item[s]] <- theta[s]
  Om0 <- numeric(P); s <- pt$block == "omega0"; Om0[pt$item[s]] <- theta[s]
  Om <- matrix(0, P, Q); s <- pt$block == "omega"; Om[cbind(pt$item[s], pt$mod[s])] <- theta[s]
  if (identical(spec$identification, "marker")) L0[cbind(spec$markers, seq_len(D))] <- 1
  psi <- NULL
  if (!is.null(spec$rescor)) { L0[spec$rescor$idx[1], spec$rescor$factor] <- 1
                               L0[spec$rescor$idx[2], spec$rescor$factor] <- spec$rescor$sign
                               psi <- unname(theta[pt$block == "psi"]) }
  list(tau = tau, L0 = L0, L1 = L1, B = B, G = G, Dl = Dl, Dl0 = Dl0, r0 = r0, r1 = r1,
       nu0 = nu0, Om0 = Om0, Om = Om, psi = psi)
}

# person-level structural quantities: mu (N x D), s (N x D) factor means / SDs,
# rho (N x npair) correlations (cv: covariances for cov_param = "linear"), Lr:
# lower-triangular Cholesky factor of the correlation matrix ([[i]][[j]] N-vectors)
.lt_index <- function(i, j) i * (i - 1) / 2 + j                     # 1-based, i >= j
.chol_batch <- function(Rf, D, N) {                                   # Rf(i, j) -> N-vector, i > j
  L <- lapply(seq_len(D), function(i) vector("list", i)); ok <- rep(TRUE, N)
  for (j in seq_len(D)) {
    d <- 1 - (if (j > 1) Reduce(`+`, lapply(seq_len(j - 1), function(k) L[[j]][[k]]^2)) else 0)
    ok <- ok & (d > 1e-12); L[[j]][[j]] <- sqrt(pmax(d, 1e-12))
    if (j < D) for (i in (j + 1):D) {
      v <- Rf(i, j) - (if (j > 1) Reduce(`+`, lapply(seq_len(j - 1), function(k) L[[i]][[k]] * L[[j]][[k]])) else 0)
      L[[i]][[j]] <- v / L[[j]][[j]]
    }
  }
  list(L = L, ok = ok)
}
.structural <- function(pr, spec) {
  X <- spec$X; D <- spec$D; N <- nrow(X)
  mu <- X %*% t(pr$G)
  s <- exp((X %*% t(pr$Dl) + matrix(pr$Dl0, N, D, byrow = TRUE)) / 2)
  rcf <- spec$rescor$factor
  if (!is.null(rcf)) {                       # the residual factor's SD is sqrt(psi), psi >= 0
    if (!length(pr$psi) || !is.finite(pr$psi) || pr$psi < 0) return(list(mu = mu, s = s, rho = NULL, ok = FALSE))
    s[, rcf] <- sqrt(pr$psi)
  }
  out <- list(mu = mu, s = s, rho = NULL, ok = TRUE)
  if (D >= 2) {
    pairs <- spec$pairs
    U <- sapply(seq_len(nrow(pairs)), function(p) pr$r0[p] + drop(X %*% pr$r1[p, ])); U <- matrix(U, N)
    if (spec$cov_param == "fisherz") out$rho <- tanh(U)
    else { out$cv <- U; out$rho <- U / (s[, pairs[, 1], drop = FALSE] * s[, pairs[, 2], drop = FALSE]) }
    if (!is.null(rcf)) out$rho[, pairs[, 1] == rcf | pairs[, 2] == rcf] <- 0   # fixed zero (0/0 at psi = 0 otherwise)
    if (any(!is.finite(out$rho)) || any(abs(out$rho) >= 1 - 1e-10)) { out$ok <- FALSE; return(out) }
    pidx <- matrix(0L, D, D); pidx[pairs] <- seq_len(nrow(pairs)); pidx <- pidx + t(pidx)
    ch <- .chol_batch(function(i, j) out$rho[, pidx[i, j]], D, N)
    if (!all(ch$ok)) { out$ok <- FALSE; return(out) }
    out$Lr <- ch$L; out$pidx <- pidx; out$pairs <- pairs
  }
  out
}
