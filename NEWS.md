# cointegrationtools 0.3.1

Fixes from the second audit (29 November 2026); each has a regression test.

* `coint_ecm()` printout: the signed speed of adjustment and its direction
  (towards equilibrium, overshooting, or away from it for b > 0) instead of
  "|b|% of a disequilibrium is corrected"; the sign alone is not presented as
  evidence of stable dynamics.
* `gh_test()`: an error when `trim` leaves fewer than two break dates; a
  warning when `trim` is not 0.15, the trim of the published tables; break
  dates where the regression is rank-deficient or fits exactly are left out
  and reported (`$dropped`); the lag arguments get the checks of
  `unitroottools::adf()` for every criterion.
* `ecm_test(max_p = 0)` now equals `p = 0`.
* `eg_test()`, `ecm_test()`, `po_test()`: p-values beyond the tables are
  recorded as censored below or above (`p_censored`), with no decision when
  that leaves it undetermined; a statistic equal to a tabulated quantile gets
  exactly its probability.
* Exact-fit check scaled by the conditioning of the regression, so small but
  real equilibrium errors are tested.
* `coint_reg()`: a regressor may be called `trend` unless the model has one.
* `simulate_coint()`: break settings checked before drawing.
* `coint_wald_test()`: exactly one `=` per restriction, at least one
  restriction, finite coefficients.
* Documentation: assumptions of `eg_test()` (rank, pretest uncertainty),
  `coint_weak_exogeneity_test()`, the speed of adjustment and the
  Gregory-Hansen trim; vignette wording.

# cointegrationtools 0.3.0

* `gh_test()`: the Gregory-Hansen tests (ADF\*, Z_t\*, Z_alpha\*) for
  cointegration with one break at an unknown date, models C, C/T, C/S and
  C/S/T, with the asymptotic critical values of Gregory and Hansen (1996a, b)
  and the interval of the p-value; `plot()` draws the statistics over the
  break dates.
* `po_test()`: the Phillips-Ouliaris Z_t and Z_alpha tests, with critical
  values and p-values from the package's own response surfaces (2 to 6
  variables, cases n, c and ct).
* Vignette: Gregory-Hansen and Phillips-Ouliaris in Step 5.

# cointegrationtools 0.2.0

* `ecm_test()`: the error-correction test for cointegration (Kremers,
  Ericsson and Dolado, 1992; Ericsson and MacKinnon, 2002), plain-OLS t ratio
  of y(-1) in the unrestricted ECM, with critical values and p-values from
  the package's own response surfaces for 2 to 6 variables, constant or
  constant and trend, and p = 0 to 4 lagged differences (BIC by default);
  reports the implied long-run coefficients.
* `simulate_eg()` also shows the ECM-test critical values.
* Vignette: Steps 4 (ECM test and ECM) and 5 (recursive estimates, CUSUM).

* `coint_ecm()`: the Engle-Granger two-step error-correction model on any
  `coint_reg()` fit, returned as an adltools model, so its diagnostics,
  CUSUM, Chow, Hansen and outlier tools apply directly; prints the speed of
  adjustment. `coint_weak_exogeneity_test()`: weak exogeneity of a regressor
  for the cointegrating vector (Urbain, 1992).
* `simulate_eg()`: the chapter's Monte Carlo of the ADF, Engle-Granger and
  ECM statistics under the null, with the package's EG critical values for
  comparison, and a density plot.
* `coint_recursive()`: recursive (growing-sample) or rolling estimates of the
  cointegrating regression with confidence bands, and a `plot()` method, for
  checking the stability of the long-run relation.

# cointegrationtools 0.1.1

Fixes from the audit of 26 November 2026 (details in `DESIGN.md`, section 13):

* `eg_test()` stops when the cointegrating regression fits exactly, states
  the I(1) assumption in its output, and gives no decision when the p-value
  is only a bound below `alpha`.
* `coint_reg(method = "D")`: when only `lags` or only `leads` is given, the
  other is selected with it held fixed; infeasible orders are refused.
* `coint_wald_test()`: text restrictions are parsed as linear expressions
  (never evaluated); named `R` columns are matched by name.
* Time columns given as text must be ISO dates and are checked for gaps.
* Formulas are evaluated in their own environment; regressors named
  `trend` or `(Intercept)` are refused; levels and simulator arguments are
  validated; p-values equal the level exactly at the tabulated critical
  values.

# cointegrationtools 0.1.0

* `integration_order()`: order of integration of each variable from
  `unitroottools::ur_strategy()` on the differences and the levels, read from
  the highest order down (Dickey and Pantula, 1987); BIC lag selection.
* `simulate_coint()`: the chapter's data-generating processes (cointegrated
  with AR(1) error and optional endogeneity, independent random walks, slope
  break). `simulate_spurious()`: the spurious-regression Monte Carlo, with a
  `plot()` method.
* `term_structure`: monthly TB3MS and GS10 from FRED (`data-raw/term_structure.R`).
* Vignette "Cointegration in the term structure of interest rates".

* `coint_reg()`: cointegrating regression by static OLS, fully modified OLS
  (Phillips and Hansen, 1990), dynamic OLS (Saikkonen, 1991; Stock and
  Watson, 1993) and integrated modified OLS (Vogelsang and Wagner, 2014),
  with one formula interface and one result class (`print()`, `summary()`,
  `coef()`, `vcov()`, `residuals()`, `fitted()`, `nobs()`). Own
  implementation, checked against cointReg. DOLS chooses leads and lags on a
  common sample. Inputs: ts, zoo/xts, data frames, tibbles, tsibbles.
* `eg_test()`: Engle-Granger two-step test. Step 2 is `unitroottools::adf()`
  without deterministic terms on the Step 1 residuals, lags chosen by BIC by
  default (MAIC, `adf()`'s default, costs power on cointegrating residuals);
  critical values and p-values from the package's own response surfaces for
  2 to 6 variables and Step 1 with none, a constant or a constant and trend
  (simulated in `data-raw/`, checked against MacKinnon 1996 and by size in
  fresh simulations). `normalisations = TRUE` repeats the test with each
  variable as the dependent one.
* `coint_wald_test()`: Wald tests of linear restrictions on the cointegrating
  vector, written as text (`"x = 1"`) or as `R` and `r`.
* Package skeleton: DESCRIPTION, help page, tests, R CMD check on GitHub
  Actions.
