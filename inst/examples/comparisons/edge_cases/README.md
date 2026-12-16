# Edge cases for the comparison with Mplus

The main comparison (`../README.md`) uses three real data sets with large
samples, few missing responses and two moderators. This folder adds six
simulated data sets that are harder for the estimation but still like data
people analyze. Each is fitted as a scalar, metric and configural model, which
gives 18 models.

| Case | N    | Items                                    | Factors | Moderators              | What it tests |
|------|------|------------------------------------------|---------|-------------------------|---------------|
| E1   | 300  | 6 binary                                 | 1       | Age, Male               | binary items, small N |
| E2   | 250  | 6 five-point, skewed (rarest category 5–8% of cases) | 1 | Age, Male          | sparse categories, small N |
| E3   | 800  | 10 five-point, about 20% missing (MAR: more with age) | 2 | Age, Male         | missing responses, moderated factor correlation |
| E4   | 1000 | 12 four-point                            | 3       | Age, Male               | three factors: 15³ quadrature points |
| E5   | 600  | 6 five-point                             | 1       | `~ Age * Male + Region` | a formula: interaction and a 3-level factor (5 columns) |
| E6   | 500  | 4 continuous + 4 four-point              | 2       | Age, Male               | mixed items, moderated residual variances and factor correlation |

The data are simulated with `mofia_simulate()` from models with threshold and
loading DIF in two or three items, so the true values are known. The first item
of each factor is the anchor. Moderated factor correlations are used with two
factors only, because MoFIA does not allow them with three.

## Files

* `simulate_and_fit.R` simulates the data, fits the 18 models with
  `mofia_invariance()` (15 quadrature points per factor, as in Mplus; MoFIA's
  quadrature check raises this to 29 in E1 configural) and writes everything
  below. It takes about 11 minutes, almost all of it E4.
* `mplus_input.R` writes an Mplus input for a fitted MoFIA model (used by
  `simulate_and_fit.R`).
* `data/<case>.dat`: the data as Mplus reads them (missing = -99); the
  moderator columns M1, M2, ... are MoFIA's design matrix.
* `MPLUS/<case>_<model>.inp`: the Mplus inputs (MLR, observed information,
  logit link, 15 integration points).
* `MPLUS/<case>_<model>_map.csv`: for each MoFIA parameter, the section and row
  of the Mplus output where Mplus prints it.
* `MPLUS/<case>_<model>.out`: the Mplus outputs (Mplus 8, Mac).
* `edge_cases_mofia.rds`: the MoFIA results the comparison needs (estimates,
  MLR standard errors, log-likelihoods, scaled likelihood-ratio tests).
* `compare_edge_cases.R` reads the Mplus outputs and `edge_cases_mofia.rds`
  and prints the same tables as `../compare_MoFIA_Mplus.R`. It needs no MoFIA.
* `comparison_results.txt` is the output of `compare_edge_cases.R`, with the
  MoFIA, R and Mplus versions that produced it.
* `E3_coverage.R` simulates 1000 data sets of the E3 design and checks MoFIA's
  standard errors in the configural model (see below); its output is
  `E3_coverage_results.txt`. About 25 minutes on 8 cores.

## Running the comparison

Mplus is not needed, because its outputs are included. In R, from this folder:
`edge_dir <- "."; source("compare_edge_cases.R")`.

To rerun Mplus, run every `MPLUS/*.inp` from the `MPLUS/` folder (the inputs
read `../data/`), so that the `.out` files end up next to the inputs. Models
without an output file are skipped, so the comparison can be run case by case.

## Results

In `comparison_results.txt`: all 18 models have the same number of parameters
in both programs, and their log-likelihoods differ by at most 0.003. The
largest difference between the estimates of a model is 0.0007 to 0.0061, except
in E1 configural (binary items, N = 300): 0.0079, for the Male effect on the
loading of y3, whose standard error is 1.24 (0.006 standard errors). With
MoFIA's reduced information, the ratios of the standard errors (Mplus/MoFIA)
are 0.970 to 1.016 and the scaled likelihood-ratio statistics differ by at most
0.042. The exception is E3 configural, where the reduced information is not
positive definite (below).

## What to look out for

* **E3 configural:** both programs reach the same maximum (log-likelihoods
  −8888.076 and −8888.078), but the reduced information, which Mplus computes,
  is not positive definite there. The model has one weakly informed direction:
  the Age effect on the variance of F1 against the Age effects on the loadings
  of the moderated F1 items (y2–y5), which only the anchor y1 separates. The
  reduced information leaves out the curvature of the variance and correlation
  transformations (exp and Fisher z); in that direction this term is larger
  than the information that remains, so the reduced matrix has a negative
  eigenvalue. The missing responses are not the cause: the same model fitted to
  the complete data (before the responses were removed) has one as well. MoFIA
  therefore stores no standard errors and no scaled metric-vs-configural test
  with the reduced information. Its default, the exact information, is
  positive definite (the solution is a maximum) and gives 19.28 for that test
  (16 df, p = .25). Mplus warns that the estimation "has reached a saddle point
  or a point where the observed and the expected information matrices do not
  match", makes "an adjustment to the estimation of the information matrix"
  (condition number −0.006), and reports standard errors a median 1.88 times
  MoFIA's exact ones (0.64 to 15.45) and a scaling correction factor of 2.15
  (MoFIA, exact information: 1.04). Its scaled metric-vs-configural statistic
  is therefore 3.09 (p = .9998).

  `E3_coverage.R` checks which standard errors are right. In 1000 data sets
  from the true model, fitted with the configural model (which contains it),
  MoFIA's default standard errors are calibrated: the 95% intervals of all 93
  parameters cover 93.7% to 97.0% (Monte Carlo SE 0.7%), the Monte Carlo SDs
  are 0.89 to 1.05 times the mean standard errors, and the scaling factor
  averages 1.016. For the original data set, MoFIA's standard errors are a
  median 1.08 times the Monte Carlo SDs; they are larger (up to 2.7 times) only
  in the weakly informed direction, where this data set carries unusually
  little information (its standard errors there are larger than 91% to 99.9% of
  the simulated ones). Mplus's are a median 2.14 times the Monte Carlo SDs (up
  to 13 times: 1.92 for the Male effect on the mean of F1, whose Monte Carlo SD
  is 0.15). The reduced information is not positive definite in 8.3% of the
  simulated data sets, so with this design Mplus would warn in about one data
  set in twelve; where it is positive definite, its standard errors cover as
  well (94.2% to 97.9%).
* **E4** is the slowest case in both programs (15³ = 3,375 quadrature points
  per person). On an Apple M5, MoFIA fits its three models in about 8 minutes;
  Mplus 8 (an Intel build, run through Rosetta) took 9, 11 and 32 minutes for
  the scalar, metric and configural model.
* **Quadrature rules differ.** As in the main comparison, the inputs use
  Mplus's default integration (`INTEGRATION = 15`, type STANDARD: an adaptive
  rectangular rule), while MoFIA uses adaptive Gauss–Hermite quadrature. Both
  integrate the same model, but the log-likelihoods can differ by a few
  hundredths for that reason alone: at the E4 configural estimates, changing
  only the rule moves MoFIA's log-likelihood by 0.027.
* **Factor orientation.** A factor and its reflection fit equally well. If
  Mplus returns a factor the other way round, `compare_edge_cases.R` turns
  MoFIA's factor to match before comparing and names it in the column
  `reflected`.
