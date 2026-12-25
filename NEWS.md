# refund (development version)

* Functional terms without any penalty, i.e. `lf()`, `af()` and `lf.vd()` with
  `fx = TRUE` and `ff()` and `sff()` with `splinepars = list(fx = TRUE)`, work
  with all versions of mgcv (#165); they failed with "subscript out of bounds"
  for mgcv 1.9-2 to 1.9-5. Fits do not change compared to those with mgcv 1.9-1
  (relative differences below 1e-10 for `gam()`), except for
  `bam(discrete = TRUE)`, where the integral is now computed from a different
  discretization of the data. The label of such a term is always `s(...)`, also
  if its basis is a tensor product. `fx = TRUE` now also works for
  `basistype = "t2"` in `lf.vd()`, `ff()` and `sff()` and for the transformations
  `"noInteraction"`, `"linear"` and `"quadratic"` in `lf.vd()`. It can no longer
  be combined with an `id`.
* `fpc(penalize = FALSE)` works for the fitters `gamm()`, `gamm4()` and
  `bam(method = "fREML")` if there are other smooth terms (#165).
  **Numerical results change slightly** for `method = "REML"` (the default) if
  there are other smooth terms: their smoothing parameters were estimated as if
  the coefficients of the `fpc()` term were penalized. In an example with `n =
  150` and 4 components, the effective degrees of freedom of a smooth effect
  changed from 6.76 to 6.73. The results are now those of a model that contains
  the scores as linear effects.
* `pffr_simulate()` with `scenario` (and `pffrSim()`) drew one indicator too few for
  missing values if `propmissing * n * nygrid` was not a whole number and recycled
  the first one, with a warning. The number of missing values is now rounded to a
  whole number. This changes the data simulated for a given seed in this case only.
* Restored 230 links in the help pages (#151), e.g. to `gam()`, `lf()` and
  `predict.gam()`, that were lost in version 0.1-37. Links to topics in other
  packages now name the package.
* `lf()` and `af()` terms in `pfr()` and `fgam()` now work for `fd` objects, as
  documented (#160); they failed with "'names' attribute must be the same length
  as the vector". For `lf()`, `af()`, `fpc()` and `peer()`, `argvals` can be a
  matrix with one row per curve for `fd` objects as well, the default grid has 401
  points if the `fd` object has no names for its evaluation points (as if created
  by `fd()`; `fpc()` failed and `peer()` used a single point), and `newdata` for
  `predict()` can contain `fd` objects, which are evaluated on the grid of the fit.
  `lf.vd()` and the deprecated `lf_old()` and `af_old()` only accept matrices and
  now say so. Results for matrices do not change.
* The variational Bayes fitters behind `bayes_fosr(est.method = "VB")` now
  iterate until convergence (#161), with new arguments `min.iter`, `max.iter` and
  `tol`, a warning if `max.iter` is reached, and `iterations` and `converged` in
  the result. `vb_mult_fpca()` and `vb_cs_fpca()` always used 9 iterations,
  `vb_cs_wish()` always used `min.iter`. **Numerical results of default calls
  change**. In the examples in `?bayes_fosr`, coefficient functions change by up
  to 6% of their maximum without random effects. For the `DTI2` example with
  `re(id)`, the coefficient function of `pasat` changes by 28% (together with the
  corrections for #163). Changes can be much larger if there are large differences
  between subjects. After 9 iterations, `vb_mult_fpca()` and `vb_cs_fpca()` also
  use faster joint updates, because the previous ones can need more than 1000
  iterations. `min.iter = 9, tol = Inf` gives the previous results of
  `vb_cs_fpca()`. In the Wishart fitters, `max.iter` is now the actual number of
  iterations (it was 2 more) with default 1000 (was 50).
* `vb_mult_fpca()` (default of `bayes_fosr()` with random intercepts `re(id)`)
  used wrong posterior variances in the updates of the FPCs, their scores, the
  residual variance and the variance of the random intercepts (#163). The
  variances of the FPCs were too small (0.11 instead of 0.18 on average in a
  simulation), and the variation between curves was partly attributed to the
  subjects. The variance of the random intercepts depended on which subject was
  the last one. **Numerical results change**.
* `vb_mult_wish()` (`bayes_fosr(Y ~ x + re(id), cov.method = "Wishart")`) ignored
  the posterior covariances between the coefficients of different fixed effects
  in the update of the variance of the random effects (#162). The variance was
  too large for correlated covariates and for covariates with a mean far from 0
  (up to a factor of 10 in simulations), and credible intervals were up to 80%
  too wide. **Numerical results change**, mostly the credible intervals. They now
  agree with those of `gibbs_mult_wish()`.
* `vb_cs_wish()` (`bayes_fosr(cov.method = "Wishart")` without random effects)
  used the number of curves instead of the cross product of the design matrix in
  the update of the residual covariance (#163). The residual covariance was too
  large, by orders of magnitude for covariates with values much smaller than 1,
  which also distorted the estimated coefficients. **Numerical results change**.
  Changes are small for a single covariate with mean 0 and variance 1. Credible
  intervals now agree with those of `gibbs_cs_wish()`.
* `lf()`, `af()`, `lf.vd()` and the deprecated `lf_old()` and `af_old()` used
  Simpson weights for equidistant grids also if `argvals` were not equidistant
  (#145). For `argvals = u^2` with equidistant `u`, `f(t) = t` was integrated to
  1/3 instead of 1/2. As in `ff()`, the default rule is now replaced by the
  trapezoidal rule for such grids, with a message. **Numerical results change**
  for non-equidistant `argvals` without user-defined `L`, but not for equidistant ones.
  `lf.vd()` chooses the rule separately for the observed domain of each curve.
  `integration = "simpson_legacy"` still gives the old weights, with a warning.
  `ff()` and `sff()` now use the same check. It no longer mistakes some
  equidistant grids (81 or 401 points on `[0, 1]`) for irregular ones, and finds
  small irregularities of grids with more than about 100 points: `pffr()` results
  change slightly in these cases.
* `af()` surfaces are now identified (#144). Adding a function of `t` to
  `F(x, t)` does not change the model, and the default second order penalty did
  not determine linear functions of `t`: default fits were rank deficient, with
  huge standard errors for the surface (up to 5.7e6 for `pasat ~ af(cca)` in
  `DTI`, now 73). Functions of `t` are now removed from the basis by
  constraints: the average of the estimated surface over the observed curves
  has no component in the span of the marginal basis for `t`. **Estimated surfaces, their standard
  errors, coefficients and the intercept change.** The model for the response is
  the same: for given smoothing parameters, fitted values do not change, and
  neither do the smoothing parameters selected by GCV. With `method = "REML"`
  they change slightly, because `mgcv::gam()` counted the undetermined direction as
  a coefficient (`pasat ~ af(cca)`: fitted values change by at most 0.08, their
  standard deviation is 4.3). `basistype = "s"` and `"t2"` only remove the
  unpenalized functions of `t`. `af()` terms now also work with
  `fitter = "gamm"`, and `bam(discrete = TRUE)` agrees with `bam()`. The
  deprecated interface with `splinepars` is unchanged.
* `bayes_fosr()` and its fitting functions (`ols_cs()`, `gls_cs()`, `vb_*()`,
  `gibbs_*()`) no longer warn "non-list contrasts argument ignored" on every
  call (#143). Results do not change.
* `bayes_fosr()` with random intercepts `re(id)` (`vb_mult_fpca()`,
  `vb_mult_wish()`, `gibbs_mult_fpca()`, `gibbs_mult_wish()`) no longer needs
  rows sorted by the levels of `id` (#142). Curves were assigned to the wrong
  subjects otherwise, e.g. also for contiguous subjects with character ids that
  are not in alphabetical order, or the call failed for unequal group sizes.
  **Numerical results change** for such data; results for data sorted by the
  levels of `id` are identical. Missing ids are now a clear error, and the
  Wishart fitters warn if covariates vary within subjects, because they only use
  the values in the first row of each subject.
* `peer()` terms with `k` smaller than the number of grid points used a wrong
  basis for the coefficient function (#152): the right singular vectors `V` of
  `X %*% solve(L)`, instead of `solve(L) %*% V` as in `peer_old()`. In addition,
  the integration weights in the design matrix were ignored. With the corrected
  basis, estimates for `k` at least as large as the number of curves are
  identical to those for the default `k`, apart from numerical error, and curves
  with missing values no longer cause an error. **Numerical results change for
  terms with `k` smaller than the number of grid points**; the default is not
  affected. For the `DTI` example in `?peer` with `k = 30`, the coefficient
  function differed from the estimate for the default `k` by 25% (root mean
  square), and now differs by 0.004%.
  `?peer` now explains the penalty of `pentype = "D"`: it includes the values at
  the right end of the domain, so that `L` is invertible, and is the same as in
  `peer_old()` and `lpeer()`. It has not changed.

* `pve` in `fpc()` and `fpcr()` is now the proportion of variance explained
  (#146). For `fpcr()` and `fpc(method = "svd")` (the default), it was compared
  to sums of singular values instead of squared singular values, in `fpc()`
  also without centering, and it was ignored for `fpc(method = "fpca.ssvd")`.
  **Fits change for calls without `ncomp`**, usually to fewer components; calls
  with `ncomp` are not affected. For `pasat ~ fpc(cca)` with the 229 complete
  scans of the `DTI` data, 14 instead of 25 components are used: fitted values
  change by 0.37 (root mean square; their standard deviation is 4.4, and the
  correlation of old and new fitted values is 0.997), the coefficient
  function by 27% in root mean square but by less than its standard error at each
  point, and the REML criterion from 878.2 to 877.9. `fpcr()` uses 14 instead of
  33 components (fitted values change by 0.39, REML criterion 877.7 for both).
  `fpc(method = "fpca.ssvd")` uses 14 components instead of 1;
  `pve = NULL` gives the previous choice. Set `ncomp` to reproduce earlier fits.

* `fpc()` terms with a single component failed in `pfr()` (#147): always for
  `method = "svd"`, and with `penalize = FALSE` (the default) for the other
  methods. For `method = "fpca.ssvd"` this included calls without `ncomp` for
  which one component was selected. Unpenalized `fpc()` terms no longer have
  a penalty with smoothing parameter 0 but none at all. Their coefficients,
  fitted values and standard errors do not change, but **the p-values in
  `summary()` do**: they were those of a test for random effects and usually
  exactly 0, and are now those of the F-test in the linear model. The value of
  the REML criterion of such models changes as well.

* Methods for `af()` and repeated terms in `pfr()` and `fgam()` (#154):
    * `coef(fit, Qtransform = TRUE)` works for `af(Qtransform = TRUE)` terms.
    * Variables called `x0` or `t0` in the workspace no longer break
      `plot(fit, Qtransform = TRUE)`, and `"dt"` smooths with a user-defined
      transformation no longer write such variables to the workspace, where two
      smooths using the same function overwrote each other's data.
    * `predict.pfr(type = "lpmatrix")` works for new data. It returns one row per
      observation, as `predict.fgam()` does, no longer one row per observed point
      of the curves when `newdata` has attributes `"L"` and `"tmat"`.
    * Models with a repeated term without any coefficients, such as
      `lf(A) + lf(A, bs = "tp")`, now stop with an error in `pfr()` and `fgam()`.
      `predict()`, `summary()` and `plot()` failed for such fits.
    * `fgam()` stops if terms need different data under the same name, e.g.
      `af(X) + lf(X)`, as `pfr()` does. One of the terms used the wrong data.
    * `predict.fgam()` presmooths new curves only once if there are several terms
      for the same covariate.
    * Predictions for new data with `Qtransform = TRUE` in the old `af()` interface
      used wrong quantiles. **These predictions change**; models fit with earlier
      versions have to be refit.
* `vis.pfr()` plots the estimated surface itself (#153) and shares its code with
  `vis.fgam()`. **The plotted values change**: slices no longer include an offset
  (the sum of the column means of the design matrix), `deriv2 = TRUE` gives the
  second derivative in the direction of the functional covariate, as the labels
  say, instead of rounding error in the direction of `t`, perspective plots no
  longer include the other terms of the model, bands include the uncertainty about
  the intercept, and terms with `Qtransform = TRUE` are shown on the quantile
  scale. The plotted values are returned invisibly.
  levels of `id` are identical.
* `bayes_fosr()` now fits models with a single fixed effect, e.g.
  `Y ~ 1 + re(id)` or `Y ~ 0 + x`, and models with a single FPC (`Kp = 1`)
  (#158). They stopped with "non-conformable arrays". Other results do not
  change.
* `bayes_fosr()` with random intercepts `re(id)` drops rows with missing values
  in the response, the covariates or `id` (#159). Such data gave an obscure
  error. `Yhat`, `ranef` and the FPC scores have `NA` rows for the dropped
  curves. Variables that are not in `data` are now looked up in the environment
  of the formula, also for the grouping variable.
* `bayes_fosr(cov.method = "Wishart")` with random intercepts `re(id)`
  (`vb_mult_wish()`, `gibbs_mult_wish()`) uses the covariate values of each curve
  (#157). Only the values in the first row of each subject were used, so that the
  effects of covariates that vary within subjects were wrong (e.g. estimates of
  0.4 for a true coefficient of 2). **Numerical results change** for models with
  such covariates, and `Yhat` then differs between the curves of a subject.
  Results are identical if all covariates are constant within subjects.
* `fosr(method = "GLS", cov.method = "naive")` now warns that its standard errors
  are too small if there are fewer than five curves per grid point (or basis
  function, for `fdobj`) (#148). The formula is correct for a known residual
  covariance, but not for the noisy estimate used here. `?fosr` gives coverage
  rates from simulations and recommends `method = "OLS"` in such cases. Results
  do not change.
* `fpca.face()` for curves with missing values (#156): the smoothing splines used
  as starting values for the imputation could take huge values within gaps, from
  which the iterations did not recover (`sigma2 = 0` and useless fits, without a
  warning). They are now limited to the range of the observed values of the
  curve. **Results change** if this limit is exceeded: e.g. with 30% of the values
  of `DTI$cca` missing at random, the prediction error for these values was 0.46
  standard deviations in one draw and is 0.17; for `DTI$cca` and `DTI$rcst` as they are
  (0.1% and 3.5% missing), fitted values change by less than 0.01%.
  There is now a warning for data with long gaps (more than 40% of the grid in
  more than 10% of the curves), for which the method is not suited. The
  percentages of explained variance in the example of `?fpca.face` and the
  description of the spline bases in `?mfpca.sc` were wrong.
* `fpca.lfda()` (#150):
    * `LongiModel.method = "lme"` failed for balanced designs ("object 'subj' not
      found").
    * `funcArg` is now also used in the marginal FPCA. **Results change** for
      values of `funcArg` that are not equidistant.
    * Visits were assigned to the wrong subjects, or the function failed, if the
      rows of `Y` were not sorted by subject. Subjects are now numbered in the
      order of their first appearance in `subject.index`; results for sorted
      data do not change.
* `pffr_simulate()` (#155): a numeric effect for `c(x)` is now the slope of `x`,
  as for the varying coefficient `x`; it was the value of the effect, i.e.
  only shifted the intercept. All covariates of `s(x1, x2)` are used, the second
  one was ignored. The "historical" preset for `ff()` terms is zero for
  `s >= t` also without `limits`. The truth of the deprecated scenarios contains
  the coefficient functions `beta`. Terms that were misinterpreted now give an
  error: interactions (`x1:x2`), transformations (`log(x)`), `c(1)`, `offset()`
  and `by`-variables. **Simulated data change** for formulas with one of the
  first three terms or effects.
* `pffr()` models with a smooth constant effect and a varying linear effect of
  the same covariate, like `~ c(s(x)) + x`, were not identifiable: the linear
  effect of `x` averaged over the index of the response is in both terms (#155).
  As for `~ c(x) + x`, the varying coefficient is now centred over the index in
  this case. Fitted values do not change (beyond numerical error), but
  **estimates and standard errors of both terms change**. Models fitted with
  `algorithm = "gamm4"` are not changed.
* `predict()` for `pffr()` fits was wrong for a single new curve if the model
  contains a concurrent functional covariate: only the first value of the
  covariate was used, for all values of the index of the response (#149).
  **Predictions change** for `newdata` with one curve. Functional covariates in
  `newdata` that do not have one column per point of the response now give an
  error.
* The help pages of `pfr()`, `lf()`, `af()`, `fpc()`, `peer()`, `fpcr()`,
  `pffr()`, `ff()`, `fosr()` and `fpca.sc()` now give the model equation, what
  is penalized, and on which scale estimates are returned (#13). Statements
  that did not match the code were corrected: the penalty of `peer(pentype = "DECOMP")` is the square of the
  documented operator; curves with missing values are dropped by `lf()`,
  `af()` and `peer()` terms; `fpca.sc()` does not use B-splines; `pfr()`
  switches to `bam()` for more than 1e5 observations; the CL2 covariance of
  `pffr()` contains the factor `G / (G - 1)`. No code changes.

* Three new vignettes (#18) state the models behind the main functions in
  formulas and check them against the output: "Functional principal components
  and covariance estimation" (`fpca`), "Scalar-on-function regression with
  pfr()" (`scalar-on-function`) and "Function-on-scalar and function-on-function
  regression with pffr()" (`function-on-scalar`).
* Corrections to the expansion of linear terms with `model.matrix()` in `pffr()`
  (#72):
    * `predict()` for new data was wrong if a dummy variable had the same name as
      a covariate (e.g. level `"2"` of a factor `trt` and a covariate `trt2`). The
      two coefficient functions are now also labelled differently.
    * Models with constant and varying effects of the same covariate, e.g.
      `~ -1 + c(g) + g` (once the recommended way to include factors) or
      `~ c(x) + x`, were rank deficient, so that the constant effects were not
      interpretable. The varying effects are now centred over the index of the
      response in this case. This does not change the fitted values
      (beyond numerical error), but **estimates and standard errors of the
      constant and varying effects change**. `c(g)` is not needed: `~ g` includes
      constant differences.
    * Factor levels without data are dropped, as in `lm()`. If the first level was
      unused, the last one silently became the reference level. `predict()` stops
      for factor levels that were not used in the fit.
    * `offset()` terms in the formula were silently ignored. They are now used in
      the fit and in `predict()`. **Numerical results change** for such models.
    * `?pffr` now says that ordered factors get polynomial contrasts by default,
      that collinear covariates are dropped with a warning, and that `~ 0 + g` and
      `~ g` use different spline bases for the level curves.
* Fewer packages are needed to install refund (#14). `gamm4`, `ggplot2`,
  `grpreg`, `lattice`, `lme4`, `pbs` and `RLRsim` moved from Imports to Suggests
  and `magic` is no longer used. The following now stop with an informative
  message if the package they need is not installed: `pffr(algorithm = "gamm4")`,
  `pfr()` and `fgam()` with `fitter = "gamm4"`, `fpca.sc(random.int = TRUE)`
  (all `gamm4`), `fpca.lfda(LongiModel.method = "lme")` (`lme4`), `fosr.vs()` with
  a group selection method (`grpreg`), `plot()` for `fosr.vs()` fits (`ggplot2`),
  `gls_cs()` and `ols_cs()` with `basis = "pbs"` (`pbs`), `rlrt.pfr()`
  (`RLRsim`), and `vis.fgam()` and `vis.pfr()` with `plot.type = "contour"`
  (`lattice`). Results do not change.
* `fosr(method = "GLS", cov.method = "mod.chol")` prewhitened responses and
  design matrix with the transpose of the required root of the estimated
  precision matrix. The root from the modified Cholesky decomposition is not
  symmetric, so the transformed residuals were still correlated and the fit was
  not the GLS fit. **Numerical results change** for `cov.method = "mod.chol"`
  only; `cov.method = "naive"` (the default) uses a symmetric root and is
  unchanged. For the `CanadianWeather` example on the help page with
  `cov.method = "mod.chol"`, coefficient functions change by at most 2.7 degrees
  (root mean square 0.9), and their mean standard error from 1.49 to 1.05 (in
  addition to the change of the smoothing parameter criterion below).

* `fosr()` now uses `gam.method` to select smoothing parameters. The argument
  was only stored in `fit$method` and never passed to `mgcv`, so that the
  documented default `"REML"` in fact used generalized cross-validation (or
  `"fREML"` for more than 10000 observations, where `bam()` is used).
  **Numerical results change** for `method = "GLS"` and `method = "mix"`,
  including `fosr.perm()` with these methods, unless `gam.method = "GCV.Cp"`
  was specified and there are at most 10000 observations. `gam.method =
  "GCV.Cp"` gives the previous results for up to 10000 observations.
  `method = "OLS"` (the default) is not affected: its smoothing parameter is
  given or chosen by cross-validation. For the `CanadianWeather` example on the
  help page with `method = "GLS"`, coefficient functions change by at most 3.3
  degrees (root mean square 1.1), and their mean standard error from 1.00 to
  0.77; with `method = "mix"`, where GCV had left one coefficient function
  nearly unpenalized, by at most 10 degrees (root mean square 4.2) and from
  1.77 to 0.97.

* `fpca.face(var = TRUE)` computes the covariance of the fitted curve from the
  grid points at which the respective curve was observed, like `fpca.sc()`. It
  used the complete grid for every curve, so variances were too small for curves
  with missing values. **Numerical results change**: `VarMats`, `diag.var` and
  `crit.val` for curves with missing values in `Y` (unless `Y.pred` is given);
  results for complete curves and all other components do not change. In a
  simulation with 60% missing values at random, the mean variance was 0.05
  before and is 0.14 now, for a mean squared error of 0.17; pointwise 95%
  intervals covered the true curves at 76% of all points before and at 93% now.

* `fpca.face(var = TRUE)` no longer fails with "system is computationally
  singular" if `npc` exceeds the numerical rank of the smoothed covariance, i.e.
  if one of the returned `evalues` is numerically zero. This error was
  introduced by the correction of the variances below (#97) and does not occur
  in released versions. Results in all other cases are unchanged up to rounding
  error (relative differences up to about 1e-6 if the B-spline basis is not
  identified on the grid).

* `predict()` for `pffr()` fits with `family = gaulss()` returns the predictions
  of both linear predictors (#55), as a list with entries `mean` and `scale` for
  `type = "link"` and `"response"` (and one such list each for `fit`, `se.fit`,
  `crit` and `df` if `se.fit = TRUE`). It used to return a single matrix with
  the predictions for the mean and silently lost those for the scale, with a
  warning about data lengths. As in mgcv, `scale` is the inverse standard
  deviation on the response scale; the documentation of `fitted()` for such
  fits wrongly called it the log standard deviation. `coef()` labels the terms
  and constant coefficients of the scale predictor correctly, the latter as in
  `summary()` (`log(SD): (Intercept)` instead of `(Intercept).1`). **Numerical
  results change** for `gaulss()` fits only: critical values and df from
  `predict(se.fit = TRUE)` for fits with `sandwich = TRUE` combined the
  contrasts for both predictors, and standard errors of centred terms from
  `coef()` with `seWithMean = TRUE` (the default) included the uncertainty of
  the other linear predictor. Other families with several linear predictors,
  e.g. `gammals()`, never worked and now give an informative error.

* The documentation of the `plot()` and `coef()` methods for `pffr()` fits now
  says on which grid coefficient functions are evaluated if `yind` is not
  equidistant, and that the standard errors returned by `plot()` are already
  multiplied by 2 (#91).

* `ff()` terms with isotropic bases (`basistype = "s"`, e.g. thin plate splines)
  no longer trigger warnings about the number of basis functions along `s`
  (#93): `k` is the total number of bivariate basis functions for such terms and
  can't be compared to the effective rank of the functional covariate. The
  identifiability checks for marginal bases are skipped, see `?ff`.
* `?pffr` explains how to fit effects of scalar covariates without
  sum-to-zero constraints (#80): `~ -1 + ti(z, mc = FALSE)` estimates `f(z, t)`
  including the mean function. No new argument is needed, and results of
  existing models do not change. `pffr()` warns if unconstrained `ti()` terms
  are combined with a functional intercept or with each other, as these are not
  identifiable.

* The `truth` attribute of data from `pffr_simulate()` now contains the terms as
  `pffr()` identifies them (#71). Effects of `te()`, `ti()`, `t2()` and
  constant smooth terms like `c(s(x))` and `c(te(x1, x2))` are centred over the
  observations at each `t`, effects of factors are differences to the reference
  level (or whatever the contrasts of the factor imply) and `c(x)` terms are
  zero at `x = 0`. The remainders are part of the intercept in
  `truth$etaTerms` and `truth$beta`. Main effects in the effect of a
  `ti(x1, x2)` term are moved to the terms for `x1` and `x2`. `truth$beta` now
  contains centred functions for smooth terms and a matrix of coefficient
  functions for factors (before: the string `"factor"`). For the deprecated
  scenarios, `truth$etaTerms$int` is the intercept that was used for the
  response. The simulated data for a given seed **do not change**, with one
  exception: for the formula interface with `limits`, the coefficient surface of
  `ff()` terms is no longer centred, as this made it nonzero outside of the
  limits. `c(x)` and `c(s(x))` terms now have a default effect (`"linear"`)
  instead of failing with `Unknown preset`.

* `plot()` works again for `pfr()` fits with `re()` terms. In 0.1-40 it failed
  with "'min' not meaningful for factors" because the plot method for random
  effect smooths had been removed; refund now has its own copy.
* `fosr.vs()` no longer fails with `Dimensions of group is not compatible with
  X` for `nbasis < 4` (#108). A cubic B-spline basis has at least four basis
  functions, so `splines::bs()` silently used four while the penalty groups
  were still built for `nbasis` columns. `nbasis < 4` is now set to 4 with a
  warning. `fosr.vs()` also works again when `method` is not specified
  (least squares, `"ls"`); this failed with `the condition has length > 1`
  in R >= 4.2. Results for `nbasis >= 4` are unchanged.

* `fosr()` now uses all penalties when more than one smoothing parameter is
  estimated (#85). The internal fitter `amc()` passed only the first penalty
  matrix to `mgcv`, so `method = "GLS"` with the default `multi.sp = TRUE` and
  `method = "mix"` failed with `subscript out of bounds` unless constraints
  (`con`) were given. With constraints, the fits ran but penalized only the
  first coefficient function, and for `method = "mix"` left the random
  effects unpenalized. **Numerical results change** for `method = "GLS"` with
  `multi.sp = TRUE` and for `method = "mix"` whenever `con` is supplied.
  Results for `method = "OLS"` and for `multi.sp = FALSE` with
  `method = "GLS"` are unchanged.
* `?pfr_old` now explains that its first-order penalty shrinks coefficient
  functions towards a constant (where `pfr()` with `lf()` shrinks towards a
  linear function by default) and how the scale of `BetaHat` relates to the
  coefficient function of `pfr()`. No code changes; tests compare `pfr_old()`
  with scalar covariates to `pfr()` (#109).

* New `predict()` method for `fpcr()` objects, for new functional predictors
  given as a matrix or array (`xfuncs`) or as an `fd` object (`fdobj`), and
  new scalar covariates (`covt`), with `type = "response"` or `"link"`. Without
  new data it returns the fitted values. `fpcr()` objects now also contain
  `mean.signal.term` and, with `store.gam = FALSE`, `family`. `fpcr()` no
  longer fails for `mean.signal.term = TRUE` together with a `covt` matrix that
  has column names (#102).

* `predict()` for `pfr()` models now works with `newdata` for `lf.vd()` terms
  (default or user-supplied `vd`, common `argvals`); before, it failed with
  "object 'X.arg' not found". For `type = "terms"`, the columns keep their
  names, and the name of a functional covariate can be used in `terms`. The
  default `type` in the signature of `predict.pfr()` is now `"link"`: this is
  what was always returned when `type` was not given, although the signature
  said `"response"`. No predictions change (#63).

* `pfr()` now stops with an error if two terms need different data under the
  same internal name, e.g. `lf(A) + af(A)` or `lf(A, argvals = w) + fpc(A)`.
  Before, the data of one term silently replaced those of the other and the
  fit was wrong. `fpc()` terms no longer fail for curves with missing values:
  such curves are left out of the principal components and of the fit, as
  documented. Tests now compare models with several `fpc()` terms to models
  set up by hand (#62).
* `vis.fgam()` and `predict.fgam()` work again for models fit by `fgam()` (#116).
  Both failed for every model with an `af()` term because they relied on
  components of the fitted object that `af()` no longer provides.
  `vis.fgam()` now plots the estimated surface itself for all plot types and
  invisibly returns the plotted values. Changes in what is plotted compared to
  the last working version: slices no longer include an arbitrary constant
  (the sum of the column means of the design matrix), their bands include the
  uncertainty about the overall mean as in `plot.gam(seWithMean = TRUE)`,
  second derivatives use central differences with a wider interval and
  are taken with respect to the first argument of the surface in both
  kinds of slices, and surfaces of terms with `Qtransform = TRUE` are shown on
  the quantile scale. `predict.fgam()` now returns the usual design matrix with
  one row per observation for `type = "lpmatrix"`, keeps the term labels for
  `type = "terms"`, accepts covariate names in `terms`, sets scalar covariates
  that are missing in `newdata` to their means as documented, and stops with
  an informative error if a functional covariate is missing.

* The examples for `fgam()`, `vis.fgam()`, `predict.fgam()` and `af()`, which
  were commented out or not run since version 0.1-23, are run again, with the
  current `af()` interface (#95).
* `fpca.lfda()` works again with its default `LongiModel.method`: the
  two-element default was compared with `==` inside `if ()`, which is an
  error since R 4.2.0. It is now resolved with `match.arg()`, i.e. the default
  is `"fpca.sc"` as documented.

* The normalization of `efunctions`, `evalues` and `scores` returned by
  `fpca.sc()`, `fpca.face()`, `fpca.ssvd()`, `fpca2s()`, `mfpca.sc()`,
  `mfpca.face()` and `fpca.lfda()` is now documented in a common section
  "Scaling of eigenfunctions, eigenvalues and scores" on each help page and
  pinned by tests (#65). No returned values change: each function is
  internally consistent (`Yhat` is `mu` plus `scores %*% t(efunctions)`,
  `evalues` are on the scale of the score variances), but the conventions
  still differ between functions (L2-orthonormal for `fpca.sc()` and
  `mfpca.sc()`, unit Riemann norm for `fpca.ssvd()` and `fpca2s()`,
  orthonormal vectors for `fpca.face()`, unit mean square for `mfpca.face()`
  and `fpca.lfda()`); the section gives the conversion factors.
  `fpca.ssvd()`, `mfpca.sc()` and `mfpca.face()` now also return `argvals`.

* `fpca.face(var = TRUE)` returned variances of the fitted curves that were
  too small (#97): the covariance in `VarMats` and `diag.var` was computed as
  `sigma2 * Phi (Phi'Phi + sigma2 * Lambda / J)^-1 Phi'` instead of
  `sigma2 * Phi (Phi'Phi + sigma2 * Lambda^-1)^-1 Phi'`, with `Lambda` the
  returned `evalues` and `J` the number of grid points. **`VarMats`,
  `diag.var` and `crit.val` change**; `Yhat`, `scores`, `efunctions`,
  `evalues` and `sigma2` do not. In a simulation with two components and
  error standard deviation 2, pointwise 95% intervals `Yhat +/- 1.96 *
  sqrt(diag.var)` covered the true curves at 46% of all points before and at
  about 92% after the fix; the result now agrees with `fpca.sc(var = TRUE)`.

* `fpca.face()` now has a Details section describing what is estimated, the
  role of the smoothing arguments, the selection of the number of components,
  and the handling of missing values (#97). Supplying `ydata` is now an error
  that points to `fpca.sc()` and `face::face.sparse()`: irregular data were
  never supported, `ydata` was silently ignored if `Y` was also given.
  `efunctions` and `scores` are now always matrices (they were vectors for a
  single component), and `argvals` is returned. The documentation of `npc` described a rule the
  function does not use.

* The trapezoidal rule is now implemented once, in the internal helper
  `quadWeights()`, for `fpca.sc()`, `mfpca.sc()`, `mfpca.face()`, the
  cross-validation criterion of `fosr()`, and `integration = "trapezoidal"` in
  `ff()`, `sff()`, `lf()`, `af()` and `lf.vd()` (#33). FPCA results are
  unchanged; the trapezoidal weights of the regression terms change only by
  floating point rounding (relative differences below 1e-14). Trapezoidal
  weights for a single curve (a one-row `xind` in the internal
  `compute_integration_weights()`) and for grids of two points are now
  correct; `fpca.sc()` and `mfpca.sc()` stop with an error for
  `integration = "midpoint"` instead of returning `NaN` eigenfunctions. The
  rules that genuinely differ between FPCA and regression terms (Simpson and
  `"riemann"` only for regression terms, Riemann-type scaling in `fpca.ssvd()`
  and `fpca2s()`) are unchanged and documented in `?quadWeights` and
  `?compute_integration_weights`.
* `pffr()` now sets up linear ("parametric") terms like `lm()` does (#72):
  factors, interactions such as `~ x * g` or `~ g:h` and transformations such as
  `~ I(x^2)` are expanded with `model.matrix()`, and every column except the
  intercept gets its own coefficient function over the index of the response.
  Interactions used to fail ("object 'x:g' not found"), also because special
  terms were located by position, which is wrong for formulas with
  interactions. Contrasts of factors are respected, `predict()` codes new data
  as in the fit, and unidentifiable columns (e.g. empty cells) are dropped with
  a warning. **This changes the fit of every model with a factor as a linear
  term.** `~ g` used to be fitted as `s(t) + s(t, by = g)`, in which mgcv
  centres the curve of each level, so that the model contained no differences
  in the mean level of the response between the levels of `g` unless `c(g)` was
  added by hand; it now is the functional intercept (reference level) plus an
  uncentred difference curve for each other level, labelled as before
  (`gb(yindex)`, ...; there no longer is a curve for the reference level).
  Fits of models with only numeric linear terms are unchanged.

* `pffr()` now accepts `ti()` terms of scalar (or concurrent) covariates, e.g.
  `~ ti(z1) + ti(z2) + ti(z1, z2)` (#51). Such terms used to fail because their
  covariates were not expanded to the long format of the response. They become
  `ti(<covariates>, <index of the response>)` terms with sum-to-zero
  constraints on the covariate margins (as given by `mc`, default all `TRUE`)
  and no constraint over the index of the response.

* `pfr()` and `fgam()` no longer write the columns of `data` into the formula's
  environment, usually the global environment, where they overwrote variables
  of the same name (#101; based on a proposal by Mark Colley, #135). Variables
  in all arguments of a term are now looked up in `data` first, then in the
  formula's environment, so that e.g. `s(z, by = u)`, `s(z, k = K)` and
  `poly(x = z, degree = 2)` can also be fitted inside functions. `weights`, `subset`
  and `offset` are looked up in the same order, as in `mgcv::gam()`. `data` is
  evaluated only once: with, e.g., `data = d[sample(nrow(d)), ]`, the response
  and scalar covariates used to come from different samples.

* `mfpca.sc()` now groups curves by subject internally and returns fitted curves and visit scores in input order (#92). Level 1 scores are labelled by ID in factor level order. With `twoway = TRUE`, visit means now follow supplied labels even when subjects skip visits.

* **`pffr()` inference now implements one procedure.** By default
  (`sandwich = TRUE`) standard errors and intervals use the curve-clustered
  CL2 sandwich with the full-block leverage adjustment in its Bayesian form,
  and pointwise intervals from `coef()`, `predict(se.fit = TRUE)` (which now
  returns `crit` and `df`) and the new `pffr_predict_ci()` use Satterthwaite
  critical values with a separate df for every point. `sandwich = FALSE`
  gives the model-based intervals, which are invalid under within-curve
  dependence. `cluster =` clusters several curves per subject; `vcov()`
  returns the fit's covariance. The previous `G <= 150` / `max D_g <= 500`
  limits are gone. pffr warns below 40 curves (the procedure was evaluated
  down to 20), messages once per session that intervals for intercepts and
  coefficient functions of scalar covariates of binary responses can
  undercover, and messages once that intervals around NCV estimates are not
  for inference (use NCV for the shape of coefficient surfaces, REML for
  intervals). Families without a cluster score path, `gamm`/`gamm4` and AR(1)
  fits fall back to model-based intervals with a message.
  Removed (never released): `sandwich = "auto"`, `cl2_adjustment`,
  `dof_correction`, `edf_type`, `crit`, `ci_ref`, `df_gram`, `bias_ref`,
  `se_method`, `pffr_jackknife_se()`, `pffr_dependence_check()`,
  `pffr_upgrade_fit()` and the `refund.pffr.autopolicy` option. Deprecated:
  the character values `"cluster"`, `"hc"`, `"cl2"`, `"none"` of `sandwich`
  (the first two now give CL2), `coef(freq = )`, and `pffr_coefboot()` /
  `coefboot.pffr()` (valid but 1.4-1.6 times wider intervals at a much higher
  cost). `ffpc()` now keeps the FPCs explaining 95% of the covariate's
  variance (`pve = 0.95`, was 0.99, which gave very noisy estimates).
* `pffr(method = "NCV")` now leaves out whole curves (or `cluster` groups)
  by default. `ncv_blocks = "point"` provides pointwise comparisons; explicit
  `nei` takes precedence. Dual mgcv neighbourhood names, a cached behavioural
  check, and model-frame alignment checks prevent silent pointwise fallbacks.
  NCV supports `algorithm = "gam"` (the default even for large data) and
  explicit `algorithm = "bam"`, which sets `discrete = TRUE` and rejects
  `discrete = FALSE`. Both use retained model-frame row indices for `nei`;
  bam requires `a/ma/d/md` names. Discrete NCV inverts a neighbourhood-sized
  matrix per neighbourhood and is usually slower than gam for whole-curve
  blocks; `nei$sample` allows sub-sampling. Nonzero AR1 `rho` is unavailable
  with NCV and errors. With bam, neighbourhoods must have equal size (mgcv's
  discrete NCV corrupts memory otherwise), so missing responses and irregular
  grids need `algorithm = "gam"`.

## Breaking changes

* **The default sandwich option for `pffr()` is now `sandwich = "cluster"`
  (previously `"none"`).** Existing code calling `pffr()` without explicit
  `sandwich=` will now get cluster-robust standard errors and confidence
  intervals. Set `sandwich = "none"` to restore the previous behavior.
  A one-time informational `message()` is printed when `sandwich` is not
  explicitly supplied.
* **`pffrGLS()` / `pffr_gls()` are deprecated and now error.** Their
  GLS-based covariance correction produced poorly calibrated inference.
  Use `pffr()` with `sandwich = "cluster"` (default) or `sandwich = "cl2"`
  instead.
* `lf()`, `af()`, `lf_old()` and `af_old()` now use the same corrected Simpson
  weights as `ff()` on equally spaced grids (#125). This also affects
  `peer()` through `lf()`. On odd grids the weights increase by a factor
  of n/(n-1), changing the coefficient scale. On even grids the relative
  weights also change. For irregular grids, specify `integration = "trapezoidal"`.
  `lf.vd()` uses the corrected even-grid pattern
  and still normalizes weights within each observed domain. Use
  `integration = "simpson_legacy"` to reproduce earlier fits.
* **The Simpson integration weights used by `ff()` and `sff()` are fixed.**
  The `integration = "simpson"` weights were scaled by
  `(b - a) / (3 * nxgrid)` instead of `(b - a) / (3 * (nxgrid - 1))`, and for
  even `nxgrid` the `[1, 4, 2, ..., 4, 1]` alternation ended in `2` before the
  closing `1`, which composite Simpson does not allow. The weights therefore
  summed to less than the length of the integration domain: a constant on
  `[0, 1]` integrated to 0.956 at `nxgrid = 30`, 0.968 at `nxgrid = 31`, 0.978
  at `nxgrid = 60`, 0.984 at `nxgrid = 61` and 0.989 at `nxgrid = 93` (the DTI
  CCA grid) instead of 1. Estimated `ff()` coefficient surfaces were rescaled
  by the reciprocal of that factor, i.e. inflated by up to ~4.5% on typical
  grids. Simulation studies in which the same weights generated *and* fitted
  the data are unaffected; real-data fits are. The weights now implement
  composite Simpson's rule with `h = (b - a) / (nxgrid - 1)`, using Simpson's
  3/8 rule on the last three intervals when `nxgrid` is even, so that a
  constant integrates to exactly `b - a` and cubics are integrated exactly for
  every `nxgrid >= 3`. The old behaviour is still reachable as
  `integration = "simpson_legacy"` for reproducing results from earlier
  versions; it is deprecated and should not be used for new analyses.

## Function renames (old names deprecated)

* `pffrSim()` → `pffr_simulate()` (old name warns via `.Deprecated()`)
* `coefboot.pffr()` → `pffr_coefboot()`
* `qq.pffr()` → `pffr_qq()`
* `pffr.check()` → `pffr_check()`

## New features

* `pffr()` modularization: internal refactor into prepare → fit → postprocess
  pipeline (`pffr_prepare()`, `pffr_build_label_map()`, etc.) for better
  maintainability.
* `pffr_simulate()` (formerly `pffrSim()`) now supports a formula-based
  interface for specifying simulation models (e.g.,
  `pffr_simulate(Y ~ ff(X1) + xlin, effects = list(X1 = "cosine"))`).
  The new interface provides:
  - Customizable effect functions via preset libraries or user-defined functions
  - Access to true coefficient functions via the `truth` attribute
  - Support for non-Gaussian responses via the `family` argument
* The `scenario` argument in `pffr_simulate()` is deprecated. Use the formula
  interface instead. Legacy code using `scenario` will continue to work but
  will emit a deprecation warning.
* `pffr(..., sandwich = "cl2")` and `coef.pffr(..., sandwich = "cl2")` now
  support leverage-adjusted cluster-robust covariance (Bell-McCaffrey style
  CL2), including for `family = mgcv::gaulss()`.
* `coef.pffr()` now supports confidence intervals via `ci = "pointwise"` or
  `ci = "simultaneous"` in addition to standard errors. Simultaneous intervals
  are computed with a coefficient-level Gaussian simulation and max-|t|
  calibration over each smooth term's evaluation grid.
* The CL2 sandwich now checks the penalized hat matrix against its own bounds
  (`0 <= h_ii <= 1`, `0 <= eigen(H_gg) <= 1`, and positive semi-definiteness of
  the exact Bell--McCaffrey block) and **warns** when they are violated by more
  than round-off. Such a violation means the model-based bread and the weighted
  design have become numerically inconsistent -- a barely converged or
  extremely ill-conditioned fit -- so the cluster-robust covariance is
  meaningless however plausible it looks. Previously this produced silently
  exploded standard errors (interval widths up to 1e133 were observed on
  degenerate Poisson fits, with nothing to distinguish them from a legitimately
  wide interval). The covariance is still returned, now carrying
  `max_obs_leverage` and `hat_invariant_violation` attributes. Inspect and
  refit the model.
* `ff(..., check.ident = TRUE)` (the default) now also warns when the
  effective rank of the functional covariate's covariance is below
  `1.5 * k_s`, where `k_s` is the marginal basis dimension along `s`. The
  previous check only fired at the much weaker `rank < k_s`, so designs in
  which a sizeable part of the coefficient surface lies outside the span of
  the observed curves -- a bias floor that affects point estimates and
  interval coverage alike, without any fitting failure -- passed silently.
  The hard `rank < k_s` case is now reported as part of the same warning.
  See the "Effective rank and weak identifiability" section of `?ff` and the
  `ff-identifiability` vignette.
* The functional covariate simulated by `pffr_simulate()`'s legacy
  `scenario =` path is now drawn from a 12- rather than 7-dimensional spline
  basis, **doubling its effective rank from 5 to 10**. At the old rank the
  package's own simulated covariate was weakly identified against `ff()`'s
  default `k = 5` (which wants at least 7.5) and tripped the new warning
  above. The formula interface was already well clear of the threshold
  (effective rank 13-22, depending on `nxgrid`) and is unchanged. Simulated
  data from the `scenario =` path therefore differ from earlier versions.
* AR(1) support improvements: `pffr()` now automatically switches to
  `algorithm = "bam"` and `method = "fREML"` when `rho` is supplied, and
  sets `discrete = TRUE` for non-Gaussian families.
## Bug fixes

* Fixed OLS cross-validation in `fosr()` (#96). Previously scores could be
  NA when curves outnumbered grid points. Scores now average integrated
  squared errors over curves and no longer depend on row order. The score
  scale and selected smoothing parameters may change.
* **Fixed double application of sandwich corrections on recomputation.**
  Since `pffr()` defaults to `sandwich = "cluster"`, fitted objects carry
  robust matrices in `Vp`/`Vc`/`Ve` — which the sandwich estimators also use
  as their (penalized) bread. Recomputing via `coef(fit, sandwich = ...)` or
  `coef(fit, cluster = ...)` therefore applied the correction on top of
  itself (SEs inflated ~1.5-2x on a small test example), and
  `coef(fit, sandwich = "none")` silently returned robust instead of
  model-based SEs. `pffr()` now keeps `$Vp`/`$Vc`/`$Ve` model-based and
  stores the robust covariance in `$pffr$Vsandwich`. Objects fitted with
  refund 0.1-40 lack the model-based matrices; their stored covariance is used
  with Gaussian critical values and a warning; refit for the current
  intervals.
* `pffr_coefboot(type = "norm")` returned all-NA intervals because
  `boot::boot.ci()` names its result element `$normal`, not `$norm`; the
  element names are now mapped correctly. `type = "stud"` errors up front
  (the bootstrap statistic provides no replicate variances) instead of
  silently yielding all-NA intervals.
* `coef.pffr(cluster = ...)` with a single cluster now errors cleanly
  instead of dividing by zero in the small-sample factor.
* `peer()` terms in `pfr()` work again. Since refund 0.1-37 they failed with
  "no applicable method for 'smooth.construct'" because the basis constructor
  `smooth.construct.peer.smooth.spec()` had accidentally been renamed to
  `.smooth.spec()`. The name and its S3 registration are restored, and the
  unintended export `.smooth.spec()` is gone. `predict()` with `newdata` now
  works for `peer()` terms if all curves share the same `argvals`, and models
  with `peer()` terms for several covariates no longer use the data of the last
  one for all of them. For this, the terms are now labelled by covariate, as for
  `lf()`: e.g. `coef()` returns a column `cca.argvals` instead of `X.argvals`
  for `peer(cca)`.
* `pfr()` models with `fpc()` terms for several covariates no longer use the
  curves of the last one for all of them, which silently gave wrong fits, e.g.
  for `pfr(y ~ fpc(A) + fpc(B))`. `predict()` with `newdata` now works for
  `fpc()` terms of plain covariates (not expressions such as `log(A)`) if all
  curves share the same `argvals` and integration weights, and gives an error
  otherwise. The terms are now labelled by covariate: for `fpc(cca)`, `coef()`
  returns a column `cca.argvals` instead of `X.argvals`, and the smooth is
  called `s(cca.tmat):L_fpc.cca` instead of `s(X.tmat):L.X`. For `peer(cca)`,
  it is called `s(cca.tmat):L_peer.cca`.
* `predict()` for `pfr()` models no longer fails with "$ operator is invalid for
  atomic vectors" if the name of one functional covariate is a suffix of
  another one's, as in `lf(X) + lf(preX)`, or if a covariate is used in several
  terms. In the latter case, it gives an error if these terms need different
  data under the same name, which also makes the fit itself unreliable.

# refund 0.1-40

## Breaking changes

* **The default sandwich option for `pffr()` is now `sandwich = "cluster"`
  (previously `"none"`).** Existing code calling `pffr()` without explicit
  `sandwich=` will now get cluster-robust standard errors and confidence
  intervals. Set `sandwich = "none"` to restore the previous behavior.
  A one-time informational `message()` is printed when `sandwich` is not
  explicitly supplied.
* **`pffrGLS()` / `pffr_gls()` are deprecated and now error.** Their
  GLS-based covariance correction produced poorly calibrated inference.
  Use `pffr()` with `sandwich = "cluster"` (default) or `sandwich = "cl2"`
  instead.

## Function renames (old names deprecated)

* `pffrSim()` → `pffr_simulate()` (old name warns via `.Deprecated()`)
* `coefboot.pffr()` → `pffr_coefboot()`
* `qq.pffr()` → `pffr_qq()`
* `pffr.check()` → `pffr_check()`

## New features

* `pffr()` modularization: internal refactor into prepare → fit → postprocess
  pipeline (`pffr_prepare()`, `pffr_build_label_map()`, etc.) for better
  maintainability.
* `pffr_simulate()` (formerly `pffrSim()`) now supports a formula-based
  interface for specifying simulation models (e.g.,
  `pffr_simulate(Y ~ ff(X1) + xlin, effects = list(X1 = "cosine"))`).
  The new interface provides:
  - Customizable effect functions via preset libraries or user-defined functions
  - Access to true coefficient functions via the `truth` attribute
  - Support for non-Gaussian responses via the `family` argument
* The `scenario` argument in `pffr_simulate()` is deprecated. Use the formula
  interface instead. Legacy code using `scenario` will continue to work but
  will emit a deprecation warning.
* `pffr(..., sandwich = "cl2")` and `coef.pffr(..., sandwich = "cl2")` now
  support leverage-adjusted cluster-robust covariance (Bell-McCaffrey style
  CL2), including for `family = mgcv::gaulss()`.
* `coef.pffr()` now supports confidence intervals via `ci = "pointwise"` or
  `ci = "simultaneous"` in addition to standard errors. Simultaneous intervals
  are computed with a coefficient-level Gaussian simulation and max-|t|
  calibration over each smooth term's evaluation grid.
* AR(1) support improvements: `pffr()` now automatically switches to
  `algorithm = "bam"` and `method = "fREML"` when `rho` is supplied, and
  sets `discrete = TRUE` for non-Gaussian families.
* Removed dependency on `mgcv::plot.random.effect`

# refund 0.1-37

* Fixed invalid email address for Yakuan Chen

# refund 0.1-36

* Fix threshold for small sigma2 in mfpca.face function to ensure accurate score estimation for level1 scores
* Added parameters npc2 and pve2 to mfpca.face to allow for user to specify separate npc or pve for level 2 decomposition


# refund 0.1-35

* One line fix to pfr that allows pfr to be called from within another function
* Pull request on URL updates in documentation

# refund 0.1-34

* Added pve to what is returned by mfpca.face
* Change names in list of what is returned by mfpca.face to be the same as mfpca.sc
* Updated email address for Erjia Cui
* Changed Erjia from contributor to author


# refund 0.1-33

* Added pve to what is returned by fpca.sc and fpca.face

# refund 0.1-32

* Simon Wood removed "pers" argument from mgcv::plot.random.effect. Removed reference to pers from plot_pfr.gam to avoid documentation and code being inconsistent.

# refund 0.1-31

* added COVID19 datasets
* minor bug fix for mfpca.face
* updated email address for package maintainer


# refund 0.1-30

* removed import lattice::qq from pffr-methods.R

# refund 0.1-28	

* added periodic spline option for `fpca.face`
* changed if(class(object) != "string") to if(!inherits(object, "string")) in `ccb.fpc.R` and `fosr.perm.test.R` files to fix Note.


# refund 0.1-27	

* bug fix for `pfr` models without intercept (thx, @ZheyuanLi)

# refund 0.1-26	

* New function, `mfpca.face`, which is a faster version of `mfpca.sc`


# refund 0.1-25	

* Minor bug fixes in `fpca.face` to patch error when npc = 1


# refund 0.1-24	

* Minor bug fixes in `pfr` to patch error in R version 4.1
* Updated documentation URLs

# refund 0.1-23

* Minor bug fixes in `fgam` examples for upcoming R release

# refund 0.1-22

* Fixes bugs 
  * Commented out option `useSymm = TRUE` in tests for `fpca.sc`

# refund 0.1-21

* Fixes a bug in `fpc()` due to release of R 4.0.0 that changes the following:

```
 R> class(matrix(1 : 4, 2, 2))
 [1] "matrix" "array" 

(and no longer just "matrix" as before), and that conditions of length
greater than one in 'if' and 'while' statements executing in the package
being checked give an error.
```

* change email address for maintainer

# refund 0.1-20

* fix minor bug in rlrt.pfr.R

* change maintainer from Rayman Huang to Julia Wrobel 

# refund 0.1-19


* updates for compatibility with mgcv 1.8-23  (#69 etc.)

* fixed fpcr for scalar covariates (#76)

* now re-exports cmdscale_lanczos

# refund 0.1-15

* homogenized inputs/outputs to most fpca.XXX functions

* fix documentation for fpca.face

* added pco ridge regression see ?poridge

# refund 0.1-14

* add `fpca.lfda()` function

* add functions and data set from refund.shiny package

# refund 0.1-13

* add `mfpca.sc()` function.

* add example for DTI data.

* export `pfr_old()`.

* fix documentation and add warning message for `rlrt.pfr()`.

# refund 0.1-12

* new `pfr()` function. The new `pfr()` function merged the old pfr and fgam functionality.

* Switch to roxygen2 documentation

* allow an "argvals" argument to all relevant functions for consistent strucuture throughout the package

* refactor input and output argument for `fosr()`.

* add vignettes.

* bug fix in `fpca.face()`.

* export `expand.call()`.

* add cross-sectional FoSR using GLS, variational Bayes and Gibbs sampler
