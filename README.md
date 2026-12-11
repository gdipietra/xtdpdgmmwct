# xtdpdgmmwct 0.4.0

> **Alpha — working version, untested outside the development environment.**

`xtdpdgmmwct` fits dynamic panel difference GMM with covariates' trends (CT) in Stata 18 or later. The within-CT (WCT) transformation projects the required level variables on a time intercept and time-invariant baseline covariates separately by date. The command supports linear Arellano–Bond (AB) moments, optional terminal Ahn–Schmidt (AS) moments, and a paired Hausman-type comparison of structural coefficients.

[Download the ZIP](https://github.com/gdipietra/xtdpdgmmwct/archive/refs/heads/main.zip) · [Stata Brasil 2026 talk (PDF)](docs/stata-brasil-2026-12-11-official.pdf) · [Runnable synthetic example](examples/xtdpdgmmwct_example.do)

Send feedback to Giovanni Di Pietra at [di.pietra.giovanni@gmail.com](mailto:di.pietra.giovanni@gmail.com).

## Install in Stata

Install any missing dependencies first. The versions used for the local release check are `xtdpdgmm` **2.7.2**, `reghdfe` **6.14.1**, `ftools` **2.50.0**, and `require` **1.4.0**. The `reghdfe` version used here requires at least `require` 1.3.1 and `ftools` 2.50.0.

```stata
net install require, from("https://raw.githubusercontent.com/sergiocorreia/stata-require/master/src/")
net install ftools, from("https://raw.githubusercontent.com/sergiocorreia/ftools/master/src/")
ftools, compile
mata: mata mlib index
net install reghdfe, from("https://raw.githubusercontent.com/sergiocorreia/reghdfe/master/src/")
net install xtdpdgmm, from("https://www.kripfganz.de/stata/")
```

The wrapper uses Sebastian Kripfganz's `xtdpdgmm` for native GMM estimation and comparisons, and Sergio Correia and Noah Constantine's `reghdfe` for the dated projections. Kripfganz also distributes `xtdpdgmm` through `ssc install xtdpdgmm`. `which xtdpdgmm`, `which reghdfe`, `which ftools`, and `which require` show which copies Stata finds. [xtdpdgmm](https://kripfganz.de/stata/xtdpdgmm.html) · [reghdfe](https://github.com/sergiocorreia/reghdfe#install) · [ftools](https://github.com/sergiocorreia/ftools) · [require](https://github.com/sergiocorreia/stata-require)

Extract the ZIP and use the folder containing `xtdpdgmmwct.pkg` as the installation source. Stata normally installs to your user-level `PLUS` directory. Use `net set ado PERSONAL` before `net install` if you prefer the separate `PERSONAL` directory shown by `sysdir`.

```stata
net install xtdpdgmmwct, from("C:/path/to/xtdpdgmmwct-main")
which xtdpdgmmwct
help xtdpdgmmwct
do "C:/path/to/xtdpdgmmwct-main/examples/xtdpdgmmwct_example.do"
```

The do-file generates a balanced panel from a fixed seed and clears the dataset currently in memory. Run it in a fresh Stata session or save your work first. For a session-only setup, add the extracted folder with `adopath ++ "C:/path/to/xtdpdgmmwct-main"`, then run `which`, `help`, and the do-file as above. [Stata's `net` manual](https://www.stata.com/manuals/rnet.pdf)

## Linear Arellano–Bond models

Use `cte(baseline_vars)` for dated WCT projections, `te` for time intercepts alone, or `cte(baseline_vars, explicit)` for the comparison fit that estimates the dated CT coefficients in the level equation. The explicit route normalizes these coefficients at the first modeled level date. `gmmiv()` and `iv()` supply instruments. Choose instrument lags for the timing assumptions in your model.

For linear AB, the author's practical preference is `igmm vce(robust, dc)` after estimating each dated WCT projection once. With the default `wctupdate(matched)`, those projections stay fixed. At each GMM stage the command recovers the dated CT loadings and updates the weight from the implied full-model panel scores. On matching nonsingular branches, this reproduces the structural coefficients and corrected covariance of the corresponding explicit CT fit. The two fits must align on the sample, nuisance space, instruments, weights, and covariance convention.

`wctupdate(projected)` updates the weight from the projected residuals. Its structural estimates can differ from the matched fit from the third stage onward. One conjecture is that continuing to iterate can attenuate the effect of projection on structural estimates even without recovering new CT loadings. `vce(robust, dc)` controls the variance calculation, including the estimated projection and weight feedback for the chosen route. Linear IGMM defaults to `vce(robust, wc)` if you omit the correction choice.

The example stores the fit with CT as `withct`, fits the time-only model, and runs `estat hausman withct (L.y)` to compare persistence. The test uses the cross covariance of the paired panel contributions. The fits need the same panels, equation dates, moment family, estimator route, step convention, and correction. Keep the source data in memory for reconstruction. The null concerns equality of the selected structural probability limits.

## Nonlinear Ahn–Schmidt moments

Add `nl(noserial, weight(0))` for the terminal AS products, with `twostep` or `igmm` and an explicit choice of `vce(robust, wc)` or `vce(robust, dc)`. The preliminary fit uses AB alone. Updated weights use both moment blocks and their cross covariances. The projected and explicit fits can give different subsequent estimates and covariances in finite samples. `wctupdate()` applies only to linear AB IGMM. The validity of the AS restrictions depends on the error and timing assumptions.

## Data and diagnostics

Use `xtset` with numeric panel identifiers and the same complete, unit-spaced dates for every panel. Supply all initial and lag-support observations, at least two usable differenced equations, and finite baseline covariates that are constant within panels. `if` and `in` must select whole panels. `e(sample)` marks the differenced equations only. Use the original complete panel when fitting or reconstructing a model.

The wrapper reports a Stata error for unsupported specifications, missing required values, deficient ranks, and failed convergence. `e(wct_igmm_history)` and `e(wct_igmm_diagnostics)` describe a successful linear IGMM solution. See `help xtdpdgmmwct` for syntax, moment collapse, covariance options, and saved results.

## Local validation

The package installed from a local copy into a clean personal ado directory under Stata/SE 18 on Windows (20 December 2023 build), using isolated copies of the upstream versions listed above. Batch Stata located and translated the installed help to text, and the two commands in its quick example ran successfully. The interactive Viewer was outside this check.

On the shipped synthetic panel, matched and explicit CT IGMM both converged in eight stages. Their structural coefficients and covariance agreed within an absolute tolerance of `1e-8`. Ordinary projected IGMM converged in seven stages. The paired persistence test gave χ²(1) = 6.97134 (*p* = 0.00828), and the two-step AB+AS fit used three terminal moments with `dc` inference. These checks cover the recorded software versions and synthetic specifications. Empirical instrument validity, confidence-interval coverage, and portability to other Stata environments remain unverified.

## References

- Ahn, S. C., and P. Schmidt (1995). Efficient estimation of models for dynamic panel data. *Journal of Econometrics* 68, 5–27. [Publisher](https://www.sciencedirect.com/science/article/abs/pii/030440769401641C)
- Arellano, M., and S. Bond (1991). Some tests of specification for panel data: Monte Carlo evidence and an application to employment equations. *Review of Economic Studies* 58, 277–297. [Paper](https://doi.org/10.2307/2297968)
- Hansen, B. E., and S. Lee (2021). Inference for iterated GMM under misspecification. *Econometrica* 89, 1419–1447. [Publisher](https://onlinelibrary.wiley.com/doi/abs/10.3982/ECTA16274)
- Hausman, J. A. (1978). Specification tests in econometrics. *Econometrica* 46, 1251–1271. [Paper](https://www.jstor.org/stable/1913827)
- Hwang, J., B. Kang, and S. Lee (2022). A doubly corrected robust variance estimator for linear GMM. *Journal of Econometrics* 229, 276–298. [Publisher](https://www.sciencedirect.com/science/article/pii/S0304407621000166)
- Windmeijer, F. (2005). A finite sample correction for the variance of linear efficient two-step GMM estimators. *Journal of Econometrics* 126, 25–51. [Paper](https://doi.org/10.1016/j.jeconom.2004.02.005)
- Kripfganz, S. (2019). Generalized method of moments estimation of linear dynamic panel data models. London Stata Conference. [`xtdpdgmm` presentation](https://www.stata.com/meeting/uk19/slides/uk19_kripfganz.pdf)
- Correia, S. (2017). Linear models with high-dimensional fixed effects: An efficient and feasible estimator. Working paper. [`reghdfe` citation](https://www.scorreia.com/software/reghdfe/cite.html)
