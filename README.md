# MoFIA: Moderated Factor and Item Analysis

MoFIA is an open-source R package for **moderated nonlinear factor analysis
(MNLFA)**: factor models in which item and factor parameters can depend on
moderators such as age or gender.

* **Test measurement invariance and differential item functioning (DIF)
  without forming groups.** Any number of moderators, continuous or
  categorical, can shift loadings, thresholds/intercepts and (for continuous
  items) residual variances, so you see which items work differently for
  whom.
* **Compare latent means and variances on a common scale** across the same
  moderators.
* **Binary, ordinal, continuous and mixed items**, with one or more factors.
* **Screen for DIF from one fit**: score tests point to candidate effects
  without refitting the model. They compare each item with the others, so
  treat flags as hypotheses (see `?mofia_score_test`); scaled likelihood-ratio
  and Wald tests compare the models you specify.
* **Open source, compared with established software (Mplus)** on 12 models:
  log-likelihoods within 0.022 and estimates within 0.0021; with MoFIA's
  reduced information for ordinal and exact information for continuous items,
  standard errors within 2%
  ([details](https://github.com/hrgodmann/MoFIA/tree/main/inst/examples/comparisons)).

## Installation

```r
install.packages("MoFIA")
```

The development version is on GitHub:

```r
# install.packages("remotes")
remotes::install_github("hrgodmann/MoFIA")
```

Installing from GitHub or from source needs a C++ compiler (Rtools on
Windows, the Xcode command line tools on macOS). See
[Installation details](#installation-details) for reproducible installs and
multithreading.

## Example

Do six items on belief in unearthly beings work the same across age and
gender?

```r
library(MoFIA)
data(parabelief)

model <- "UB =~ SpiritsGhosts + GnomesElves + Aliens + DevilPossession +
                Sorcery + HauntedPlaces"

scalar <- mofia(mofia_model(parabelief, model = model, moderators = ~ Age + Male))
metric <- mofia(mofia_model(parabelief, model = model, moderators = ~ Age + Male,
                            threshold_moderation = TRUE, anchors = "SpiritsGhosts"))

anova(scalar, metric)                            # threshold DIF?
mofia_score_test(scalar, by = "item")            # which items? (one fit)
mofia_wald(metric, items = "DevilPossession", type = "threshold")
summary(metric)
plot(metric, "items", moderator = "Male", items = "DevilPossession")
```

The model is written in lavaan-style syntax, which also handles several
factors, and the moderators as a formula, which allows interactions
(`~ Age * Male`), factors and transformations. For one factor there is a
shorter form, which fits the same scalar model:

```r
ub <- c("SpiritsGhosts", "GnomesElves", "Aliens", "DevilPossession",
        "Sorcery", "HauntedPlaces")
scalar <- mofia(mofia_model(parabelief, items = ub, moderators = c("Age", "Male")))
```

The factor is then called `eta` instead of `UB`, so specify all models you
compare in the same way.

**Items are categorical by default.** In lavaan and Mplus, items are
continuous unless declared ordered/categorical. MoFIA does the reverse: every
item is categorical (binary or ordinal, one category per distinct value)
unless it is listed in `continuous`. For continuous items, say so:
`continuous = TRUE` for all items, or `continuous = c("y5", "y6")` for some. A
non-integer item that is not declared continuous is an error, but an
integer-valued scale (say, a sum score from 0 to 40) is otherwise fitted as an
ordinal item with many thresholds. The header of `summary()` and `print()` shows how
the items were treated (`6 item(s) (6 categorical)`).

See `vignette("MoFIA")` for a walk-through of this example. `install_github()`
skips the vignette by default; to get it with the development version, install
with `remotes::install_github("hrgodmann/MoFIA", build_vignettes = TRUE)`.

## Features in detail

* Binary, ordinal (logit or probit link), continuous and mixed items.
* Moderation of loadings, thresholds/intercepts, residual variances, factor
  means, factor variances and factor correlations (Fisher-z or linear
  covariance). By default a moderator shifts all thresholds of an item
  together. It can also change the distance between successive ordinal
  thresholds, on a linear or log scale.
* A residual correlation between two items (binary, ordinal or continuous),
  e.g. items with shared wording (`rescor = list(items = c("y1", "y2"))`; not
  moderated), reported by `mofia_rescor()`. At its bound 0 the model is the
  model without the pair.
* One or more factors (the cost of the quadrature grows exponentially with the
  number of factors; accuracy has been checked for up to three); variance or
  marker-item identification; missing item responses (full information,
  assuming missingness at random).
* Marginal maximum likelihood with adaptive Gauss-Hermite quadrature (exact for
  continuous items; checked against a finer rule and refined automatically
  otherwise) and analytic gradients in C++ (multithreaded with OpenMP where
  available).
* ML, robust (MLR, sandwich with the exact observed information) and
  score-based (MLF) standard errors.
* Scaled likelihood-ratio tests (Satorra-Bentler), Wald tests, and score
  (Lagrange multiplier) tests that screen all items for DIF from one fit;
  `mofia_invariance()` fits and compares the scalar, metric and configural
  models in one call.
* Model syntax (`"f1 =~ y1 + y2"`) and moderator formulas with factors,
  interactions and optional standardization.
* EAP and WLE factor scores (for continuous items the WLE is the Bartlett
  score), model-implied predictions, confidence intervals, broom-style
  `tidy()`/`glance()`, and plots of moderated parameters and item response
  functions.
* Safeguards: unidentified moderation patterns are refused, saddle points and
  singular information matrices are reported instead of standard errors,
  likelihood-ratio tests check that the models are comparable; random starts,
  warnings for sparse categories and a helper to collapse them.
* Simulation of data from any model.

## Ordinal threshold spacing

For an item with four response categories, three thresholds separate the
categories. The `threshold_moderation` argument moves all three
together. To let the two distances between them change as well, use
`threshold_spacing = "linear"` (additive changes) or `"loglinear"`
(multiplicative changes). The default is `"constant"`.

```r
flex <- mofia(mofia_model(parabelief, items = ub, moderators = "Age",
                          threshold_moderation = "SpiritsGhosts",
                          threshold_spacing = "loglinear"))
flex$spacing_range
mofia_wald(flex, items = "SpiritsGhosts", type = "spacing")
```

With either extension, `spacing_moderation` selects which gaps vary by item
and moderator. In `mofia_model()` it follows the location effects by default.
A positive `beta` lowers the average threshold. A positive `gap` slope widens
the corresponding interval. Linear gaps can cross zero when extrapolating.
Log-linear gaps stay positive mathematically and imply a different response
curve for a continuous moderator. A model in which an interior category is
empty in one group of a two-valued spacing moderator is refused before
fitting, since it has no interior maximum.

In `mofia_invariance()` with nonconstant spacing, an anchor keeps its loading
and average threshold invariant while its gaps may vary. With a 0/1 group
moderator and one anchor per factor, the metric and configural models then
reproduce the multigroup ordinal models of Mplus (log-likelihoods within 0.001
in our checks); each further anchor adds a restriction. With the default
constant spacing, these models also restrict all thresholds of an item to shift
together, which multigroup models in Mplus and lavaan do not. See
`?mofia_model` and `?mofia_invariance` for the anchor rules.

## Installation details

For reproducible results, install a fixed version, a CRAN release or a GitHub
commit or tag:

```r
remotes::install_version("MoFIA", version = "0.2.0")
remotes::install_github("hrgodmann/MoFIA", ref = "<commit or tag>")
```

Multithreading needs a compiler with OpenMP support; the default Apple clang on
macOS has none, and the package then computes serially (`mofia()` says so when
several threads are requested).

## Comparison with Mplus

The folder `inst/examples/comparisons` (installed at
`system.file("examples", "comparisons", package = "MoFIA")`) fits 12 models
with MoFIA and with Mplus: four model specifications for three data sets with
ordinal and continuous items, each as configural, metric and scalar model. A
script compares the log-likelihoods, estimates, standard errors and scaled
likelihood-ratio tests of the two programs. The README in that folder describes
the models and data and how to rerun the comparison.

Its stored results (`comparison_results.txt`, with the versions used): the
log-likelihoods of the continuous models agree to the three decimals Mplus
prints, and those of the ordinal models differ by at most 0.022. The largest
difference between estimates is 0.0005 to 0.0021 per model. For the standard
errors and scaled likelihood-ratio tests, the comparison uses MoFIA's exact
information for continuous items and its reduced information for ordinal items,
which reproduces Mplus: the ratios of the standard errors are then 0.987 to
1.018, and the scaled statistics differ by at most 0.25 (776.41 vs 776.16 on
24 df). With MoFIA's default (exact) information, the robust standard errors of
the ordinal models differ more (Mplus/MoFIA ratios 0.90 to 1.54), and so do the
scaled statistics (by up to 2.65): the reduced information is robust only when
the model is correctly specified (see `?mofia_details`).

## Related software

* **Mplus** fits MNLFA by writing the item and factor parameters as functions of
  the moderators (`MODEL CONSTRAINT`), as in the comparison above. It is
  commercial.
* **OpenMx** (R) fits general structural equation models; its definition
  variables let parameters vary with observed person-level variables, so an
  MNLFA can be specified by hand.
* **mnlfa** (R, CRAN) fits MNLFA for one factor and dichotomous items (1PL or
  2PL) by an EM algorithm on a fixed grid, with lasso, SCAD or MCP
  regularization of the DIF effects.
* **regDIF** (R, CRAN) detects DIF by regularization (penalized EM; Belzak &
  Bauer, 2020) in IRT and CFA models with one latent variable and many
  covariates.
* **aMNLFA** (R) automated MNLFA model building in Mplus; it was archived on
  CRAN in October 2026, and CRAN suggests regDIF instead.

MoFIA adds, without a commercial program: several factors with moderated
correlations, mixed binary, ordinal and continuous items, moderated spacing of
ordinal thresholds, residual correlations between items, adaptive
quadrature with an accuracy check, robust (MLR) standard errors and tests, and
score tests.
Regularized DIF detection, which selects DIF effects and anchor items in one
procedure, is not available yet; until then, use mnlfa or regDIF for it.

## Data

The example data `parabelief` are a subset of the data of Hoogeveen, S.,
Borsboom, D., Kucharský, Š., Marsman, M., Molenaar, D., de Ron, J., Sekulovski,
N., Visser, I., van Elk, M., & Wagenmakers, E.-J. (2024). Prevalence, patterns
and predictors of paranormal beliefs in The Netherlands: A several-analysts
approach. *Royal Society Open Science, 11*(9), 240049.
<https://doi.org/10.1098/rsos.240049>. Please cite this article when you use
the data.

## References

* Bauer, D. J., & Hussong, A. M. (2009). Psychometric approaches for developing
  commensurate measures across independent studies: Traditional and new
  models. *Psychological Methods, 14*(2), 101–125.
  <https://doi.org/10.1037/a0015583>
* Bauer, D. J. (2017). A more general model for testing measurement invariance
  and differential item functioning. *Psychological Methods, 22*(3), 507–526.
  <https://doi.org/10.1037/met0000077>
* Belzak, W., & Bauer, D. J. (2020). Improving the assessment of measurement
  invariance: Using regularization to select anchor items and identify
  differential item functioning. *Psychological Methods, 25*(6), 673–690.
  <https://doi.org/10.1037/met0000253>

## Citation

If you use MoFIA in published work, please cite it. `citation("MoFIA")` gives
the reference for the installed version:

Godmann, H., & Pfadt, J. M. (2026). MoFIA: Moderated Factor and Item Analysis.
R package version 0.2.0. <https://github.com/hrgodmann/MoFIA>

```bibtex
@Manual{MoFIA,
  title = {{MoFIA}: Moderated Factor and Item Analysis},
  author = {Henrik Godmann and Julius M. Pfadt},
  year = {2026},
  note = {R package version 0.2.0},
  url = {https://github.com/hrgodmann/MoFIA},
}
```

## License

GPL (>= 3)
