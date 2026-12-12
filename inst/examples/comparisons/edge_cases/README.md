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
  `mofia_invariance()` (15 quadrature points per factor, as in Mplus) and
  writes everything below. It takes about 11 minutes, almost all of it E4.
* `mplus_input.R` writes an Mplus input for a fitted MoFIA model (used by
  `simulate_and_fit.R`).
* `data/<case>.dat`: the data as Mplus reads them (missing = -99); the
  moderator columns M1, M2, ... are MoFIA's design matrix.
* `MPLUS/<case>_<model>.inp`: the Mplus inputs (MLR, observed information,
  logit link, 15 integration points).
* `MPLUS/<case>_<model>_map.csv`: for each MoFIA parameter, the section and row
  of the Mplus output where Mplus prints it.
* `edge_cases_mofia.rds`: the MoFIA results the comparison needs (estimates,
  MLR standard errors, log-likelihoods, scaled likelihood-ratio tests).
* `compare_edge_cases.R` reads the Mplus outputs and `edge_cases_mofia.rds`
  and prints the same tables as `../compare_MoFIA_Mplus.R`. It needs no MoFIA.

## Running the comparison

The Mplus outputs are not included yet. With Mplus:

1. Run every `MPLUS/*.inp` from the `MPLUS/` folder (the inputs read
   `../data/`), so that the `.out` files end up next to the inputs.
2. In R, from this folder: `edge_dir <- "."; source("compare_edge_cases.R")`.

Models without an output file are skipped, so the comparison can be run case by
case.

The script was tested with synthetic Mplus outputs built from MoFIA's own
estimates, which checks the parsing and the maps; the inputs themselves have not
yet been run in Mplus.

## What to look out for

* **E3 configural:** MoFIA's reduced information (the one that reproduces
  Mplus's standard errors for ordinal items) is not positive definite, so no
  standard errors and no scaled metric-vs-configural test are stored for it.
  The exact information is positive definite. Whether Mplus reports standard
  errors here, or warns about them, is part of what the case shows.
* **E4** is the slowest case in both programs (15³ = 3,375 quadrature points
  per person).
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
