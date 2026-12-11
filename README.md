# xtdpdgmmwct 0.4.0

> **Alpha — working version, untested outside the development environment.**

`xtdpdgmmwct` fits dynamic panel models with covariates' trends (CT) by difference GMM in Stata 18 or later. It requires complete, balanced panels. The within-CT (WCT) transformation projects each required level variable on an intercept and time-invariant baseline covariates separately at each date. The command supports linear Arellano–Bond (AB) moments, optional terminal Ahn–Schmidt (AS) moments, and a paired Hausman-type test for structural coefficients.

[Download the ZIP](https://github.com/gdipietra/xtdpdgmmwct/archive/refs/heads/main.zip) · [Stata Brasil 2026 talk (PDF)](docs/stata-brasil-2026-12-11-official.pdf) · [Runnable synthetic example](examples/xtdpdgmmwct_example.do)

Send feedback to Giovanni Di Pietra at [di.pietra.giovanni@gmail.com](mailto:di.pietra.giovanni@gmail.com).

## Install in Stata

Install any missing dependencies from the upstream sources below. The local checks used `xtdpdgmm` 2.7.2, `reghdfe` 6.14.1, `ftools` 2.50.0, and `require` 1.4.0. The tested `reghdfe` version requires `require` 1.3.1 or later and `ftools` 2.50.0 or later. The commands below install the versions currently distributed by each upstream source.

```stata
net install require, from("https://raw.githubusercontent.com/sergiocorreia/stata-require/master/src/")
net install ftools, from("https://raw.githubusercontent.com/sergiocorreia/ftools/master/src/")
ftools, compile
mata: mata mlib index
net install reghdfe, from("https://raw.githubusercontent.com/sergiocorreia/reghdfe/master/src/")
net install xtdpdgmm, from("https://www.kripfganz.de/stata/")
```

The wrapper calls Sebastian Kripfganz's `xtdpdgmm` for GMM estimation and comparisons. It uses Sergio Correia and Noah Constantine's `reghdfe` for the dated projections. You can also install `xtdpdgmm` with `ssc install xtdpdgmm`. Use Stata's `which` command with each package name to check which copy Stata will load. [xtdpdgmm](https://kripfganz.de/stata/xtdpdgmm.html) · [reghdfe](https://github.com/sergiocorreia/reghdfe#install) · [ftools](https://github.com/sergiocorreia/ftools) · [require](https://github.com/sergiocorreia/stata-require)

Extract the ZIP and replace the example path below with the folder containing `xtdpdgmmwct.pkg`. Stata normally installs packages into your user-level `PLUS` directory. To install into the `PERSONAL` directory shown by `sysdir`, first run `net set ado PERSONAL`. [Stata's `net` manual](https://www.stata.com/manuals/rnet.pdf)

```stata
net install xtdpdgmmwct, from("C:/path/to/xtdpdgmmwct-main")
which xtdpdgmmwct
help xtdpdgmmwct
```

Run the example in a fresh Stata session or save your work first. The do-file clears the data in memory and generates a balanced panel using a fixed seed.

```stata
do "C:/path/to/xtdpdgmmwct-main/examples/xtdpdgmmwct_example.do"
```

For a session-only setup, add the extracted folder with `adopath ++ "C:/path/to/xtdpdgmmwct-main"`, then check the command and run the example as shown above.

## Linear Arellano–Bond models

Use `cte(baseline_vars)` for WCT with baseline covariates and `te` for time intercepts alone. Use `cte(baseline_vars, explicit)` to estimate the dated CT coefficients in the level equation, normalizing them at the first modeled level date. Supply at least one `gmmiv()` or `iv()` block and choose lags that fit your model's timing and exogeneity assumptions.

### Iterated GMM

For linear AB, Giovanni Di Pietra recommends `igmm vce(robust, dc)` after fitting each dated WCT projection once. The two update rules differ in how they form the next GMM weighting matrix.

- `wctupdate(matched)` is the default. It keeps the WCT projections fixed and recovers the dated CT loadings at each stage to compute the full-model panel scores used in the update. On a common nonsingular branch, matched WCT and explicit CT give the same structural coefficients and corrected covariance when the sample, nuisance space, instruments, weighting scheme, and covariance convention align.
- `wctupdate(projected)` forms the next weighting matrix from the projected residuals. Its structural estimates can differ from the matched estimates starting at the third stage. The author conjectures that continued iteration may reduce the effect of projection on the structural estimates even without recovering new CT loadings.

The `vce()` option selects the covariance calculation. For WCT, the double correction in `vce(robust, dc)` accounts for estimation of the projections and feedback through the weight updates. Linear IGMM defaults to the Windmeijer-style correction, `vce(robust, wc)`.

### Paired comparison

The example stores the fit with baseline trends as `withct`, fits a time-intercept-only model, and runs `estat hausman withct (L.y)`. This tests whether the two persistence estimates have the same probability limit by using the cross covariance of their paired panel contributions.

Use the same panels, equation dates, moment family, estimation route, step convention, and covariance correction in both fits. Keep the original data in memory so Stata can reconstruct the panel contributions.

## Nonlinear Ahn–Schmidt moments

To add terminal AS moments, specify `nl(noserial, weight(0))`, choose `twostep` or `igmm`, and specify `vce(robust, wc)` or `vce(robust, dc)`. These moments pair the terminal level residual with admissible earlier differenced residuals. Their validity depends on the model's error and timing assumptions.

The preliminary fit uses AB moments alone. Subsequent weights use both moment blocks and their cross covariance. At these later stages, projected and explicit CT fits can give different estimates and covariances in finite samples. The `wctupdate()` option is reserved for linear AB IGMM.

## Data and diagnostics

Declare the panel with `xtset`. Each panel needs a numeric identifier, the same consecutive dates one time unit apart, and enough initial and lagged observations for at least two usable differenced equations. Baseline covariates must be finite and constant within each panel. When using `if` or `in`, select whole panels. `e(sample)` marks the differenced equations, so retain the complete histories when fitting or reconstructing a model.

Stata reports an error if the specification is unsupported, required values are missing, the system is rank deficient, or the fit fails to converge. After a successful linear IGMM fit, inspect `e(wct_igmm_history)` and `e(wct_igmm_diagnostics)`. See `help xtdpdgmmwct` for full syntax, options for collapsing moments, covariance choices, and saved results.

## Local validation

Installation from the GitHub ZIP into a clean personal ado directory passed in Stata/SE 18 for Windows (20 December 2023 build). The check used isolated local copies of the dependencies listed above. Stata rendered the installed help as text in batch mode, and the quick example ran successfully.

On the 300-unit synthetic panel, matched and explicit CT IGMM converged in eight stages. Their structural coefficients and covariance matrix agreed within an absolute tolerance of `1e-8`. The ordinary projected fit converged in seven stages. The paired test returned χ²(1) = 6.97134 (*p* = 0.00828). The two-step AB+AS fit used three terminal moments with `dc` inference.

These checks cover one synthetic panel and one Stata build. Empirical instrument validity, confidence-interval coverage, and portability to other Stata environments remain unverified.

## References

- Ahn, S. C., and P. Schmidt (1995). Efficient estimation of models for dynamic panel data. *Journal of Econometrics* 68, 5–27. [Publisher](https://www.sciencedirect.com/science/article/abs/pii/030440769401641C)
- Arellano, M., and S. Bond (1991). Some tests of specification for panel data: Monte Carlo evidence and an application to employment equations. *Review of Economic Studies* 58, 277–297. [Paper](https://doi.org/10.2307/2297968)
- Hansen, B. E., and S. Lee (2021). Inference for iterated GMM under misspecification. *Econometrica* 89, 1419–1447. [Publisher](https://onlinelibrary.wiley.com/doi/abs/10.3982/ECTA16274)
- Hausman, J. A. (1978). Specification tests in econometrics. *Econometrica* 46, 1251–1271. [Paper](https://www.jstor.org/stable/1913827)
- Hwang, J., B. Kang, and S. Lee (2022). A doubly corrected robust variance estimator for linear GMM. *Journal of Econometrics* 229, 276–298. [Publisher](https://www.sciencedirect.com/science/article/pii/S0304407621000166)
- Windmeijer, F. (2005). A finite sample correction for the variance of linear efficient two-step GMM estimators. *Journal of Econometrics* 126, 25–51. [Paper](https://doi.org/10.1016/j.jeconom.2004.02.005)
- Kripfganz, S. (2019). Generalized method of moments estimation of linear dynamic panel data models. London Stata Conference. [`xtdpdgmm` presentation](https://www.stata.com/meeting/uk19/slides/uk19_kripfganz.pdf)
- Correia, S. (2017). Linear models with high-dimensional fixed effects: An efficient and feasible estimator. Working paper. [`reghdfe` citation](https://www.scorreia.com/software/reghdfe/cite.html)
