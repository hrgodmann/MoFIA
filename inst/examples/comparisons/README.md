# Comparison of MoFIA with Mplus

This folder compares MoFIA with Mplus (estimator MLR with the observed
information) on four model specifications for three data sets. Each
specification is fitted as a configural, a metric and a scalar model, which
gives 12 models.

| Model  | Data       | Factors                                  | Items        | Moderators  | Anchor items                |
|--------|------------|------------------------------------------|--------------|-------------|-----------------------------|
| Model1 | ParaNormal | EHB, UB                                  | 14 ordinal   | Age, Male   | HealingHands, SpiritsGhosts |
| Model2 | HS39       | Visual, Speed (x9 loads on both)         | 6 continuous | school      | x1, x7                      |
| Model3 | HS39       | Visual, Textual, Speed (x9 loads on Visual and Speed) | 9 continuous | school | x1, x4, x7         |
| Model4 | BFI2       | Anxiety, Depression                      | 8 ordinal    | Age, Gender | i4, i9                      |

* **configural**: the loadings and thresholds/intercepts of all non-anchor items
  depend on the moderators;
* **metric**: only the thresholds/intercepts of the non-anchor items depend on
  the moderators;
* **scalar**: no loading or threshold/intercept depends on the moderators.

In all models, the factor means and variances depend on the moderators, and so
do the factor correlations, except in Model3. In Model2 and Model3, the
residual variances of all items depend on school. Ordinal items use the logit
link in both programs.

## Files

* `MoFIA/MoFIA_Comp.R` fits the 12 models with MoFIA and saves the results to
  `MoFIA_Comp_results.RData` in the working directory.
* `MPLUS/` contains the Mplus inputs (`.inp`) and outputs (`.out`) for the same
  models.
* `compare_MoFIA_Mplus.R` reads both and reports, for each model, the number of
  cases and of free parameters, the log-likelihood, the largest difference
  between the estimates and the range of the standard-error ratios, and, for
  each specification, the scaled likelihood-ratio tests between the nested
  models.
* `comparison_results.txt` is the output of `compare_MoFIA_Mplus.R`, with the
  MoFIA, R and Mplus versions that produced it.
* `datasets/` contains the data: `paranormal_beliefs_all_cleanedFull.csv`,
  read by `MoFIA_Comp.R`, and the `.dat` files read by the Mplus inputs.
  `MoFIA_Comp.R` takes HS39 and BFI2 from the R packages lavaan and
  ShinyItemAnalysis.

## Results

In `comparison_results.txt`: the log-likelihoods of the continuous models
(Model2, Model3) agree to the three decimals Mplus prints; those of the ordinal
models differ by at most 0.022. The largest difference between the estimates of
a model is 0.0005 to 0.0021. For the continuous models this is the size of the
rounding of the Mplus output (3 decimals); for the ordinal models it is larger.

The standard errors and scaled likelihood-ratio tests use MoFIA's exact
information for continuous items and its reduced information for ordinal items
(column `information_MoFIA`; `compare_MoFIA_Mplus.R` chooses it), which
reproduces Mplus: the ratios of the standard errors (Mplus/MoFIA) are 0.986 to
1.018, and the scaled statistics differ by at most 0.25 (Model1 scalar vs
metric: 776.41 in MoFIA, 776.16 in Mplus, 24 df). With MoFIA's default exact
information, the ordinal models' ratios are 0.90 to 1.54 and the scaled
statistics differ by up to 2.65. The reduced information is robust only when
the model is correctly specified (see `?mofia_details`).

## Edge cases

`edge_cases/` adds six simulated data sets that are harder for the estimation:
binary items, sparse categories with small N, missing responses, three
factors, a moderator formula with an interaction and a factor, and mixed
continuous and ordinal items. It contains the data, the Mplus inputs and
outputs, and the MoFIA results. The two programs agree closely in 17 of the 18
models (standard-error ratios 0.967 to 1.018, scaled statistics within 0.036).
In E3 configural the reduced information is not positive definite: MoFIA then
gives no standard errors with it, while Mplus warns, adjusts the information
matrix and reports standard errors a median 1.88 times MoFIA's exact ones. A
simulation of that design shows MoFIA's default standard errors to be
calibrated (coverage 93.7% to 97.0%), and Mplus's for that data set to be
about twice the true sampling SDs. See `edge_cases/README.md`.

## Rerunning the comparison

Mplus is not needed, because its outputs are included. Install the packages
lavaan and ShinyItemAnalysis, then run both scripts in the same working
directory:

```r
dir <- system.file("examples", "comparisons", package = "MoFIA")
source(file.path(dir, "MoFIA", "MoFIA_Comp.R"))   # fits the 12 models
source(file.path(dir, "compare_MoFIA_Mplus.R"))   # compares them with Mplus
```

Fitting the models can take more than half an hour; the comparison itself
takes seconds.

In a copy of the source repository, set `comparisons_dir` at the top of both
scripts to its `inst/examples/comparisons` folder instead.

## Data sources

Please cite the original sources when you use these data.

* **ParaNormal**: Hoogeveen, S., Borsboom, D., Kucharský, Š., Marsman, M.,
  Molenaar, D., de Ron, J., Sekulovski, N., Visser, I., van Elk, M., &
  Wagenmakers, E.-J. (2024). Prevalence, patterns and predictors of paranormal
  beliefs in The Netherlands: A several-analysts approach. *Royal Society Open
  Science, 11*(9), 240049. <https://doi.org/10.1098/rsos.240049>. The same 14
  items and moderators as the package data `parabelief`, for 2,610
  respondents; the 2,608 with at least one item response are analyzed.
* **HS39**: Holzinger, K., & Swineford, F. (1939). *A study in factor analysis:
  The stability of a bifactor solution* (Supplementary Educational Monograph
  No. 48). University of Chicago Press. Taken from lavaan
  (`HolzingerSwineford1939`: 301 children, the nine tests and the school).
* **BFI2**: Hřebíčková, M., Jelínek, M., Květon, P., Benkovič, A., Botek, M.,
  Sudzina, F., Soto, C. J., & John, O. P. (2020). Big Five Inventory 2 (BFI-2):
  Hierarchický model s 15 subškálami [Big Five Inventory 2 (BFI-2):
  Hierarchical model with 15 subscales]. *Československá psychologie, 64*,
  437–460. Taken from ShinyItemAnalysis (`BFI2`: 1,733 respondents); the eight
  anxiety and depression items, Age (standardized) and Gender.
