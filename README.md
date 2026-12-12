# xtdpdgmmwct 0.7.0

> **Alpha — working version, untested outside the development environment.**

`xtdpdgmmwct` estimates dynamic panel models with covariates' trends in Stata 18 or later. Use Arellano–Bond (AB) moments for difference GMM or add Blundell–Bond (BB) level moments for system GMM. The command also supports terminal Ahn–Schmidt (AS) moments and a paired Hausman-type test for structural coefficients. It requires complete, balanced panels.

[Download the ZIP](https://github.com/gdipietra/xtdpdgmmwct/archive/refs/heads/main.zip) · [Stata Brasil 2026 talk (PDF)](docs/stata-brasil-2026-12-11-official.pdf) · [Full synthetic example](examples/xtdpdgmmwct_example.do)

Send feedback to Giovanni Di Pietra at [di.pietra.giovanni@gmail.com](mailto:di.pietra.giovanni@gmail.com).

## Install in Stata

Install any missing dependencies from their upstream sources. The local checks used `xtdpdgmm` 2.7.2, `reghdfe` 6.14.1, `ftools` 2.50.0, and `require` 1.4.0. The tested `reghdfe` version requires `ftools` 2.50.0 or later and `require` 1.3.1 or later.

```stata
net install require, from("https://raw.githubusercontent.com/sergiocorreia/stata-require/master/src/")
net install ftools, from("https://raw.githubusercontent.com/sergiocorreia/ftools/master/src/")
ftools, compile
mata: mata mlib index
net install reghdfe, from("https://raw.githubusercontent.com/sergiocorreia/reghdfe/master/src/")
net install xtdpdgmm, from("https://www.kripfganz.de/stata/")
```

The wrapper calls Sebastian Kripfganz's `xtdpdgmm` for GMM estimation and comparisons. It uses Sergio Correia and Noah Constantine's `reghdfe` for the dated projections. You can also install `xtdpdgmm` with `ssc install xtdpdgmm`. Use Stata's `which` command with each package name to check which copy Stata will load. [xtdpdgmm](https://www.kripfganz.de/stata/xtdpdgmm.html) · [reghdfe](https://github.com/sergiocorreia/reghdfe#install) · [ftools](https://github.com/sergiocorreia/ftools) · [require](https://github.com/sergiocorreia/stata-require)

Extract the ZIP and substitute the folder containing `xtdpdgmmwct.pkg` for the example path below. Stata normally installs into `PLUS`. To use the `PERSONAL` directory shown by `sysdir`, first run `net set ado PERSONAL`. [Stata's `net` manual](https://www.stata.com/manuals/rnet.pdf)

```stata
net install xtdpdgmmwct, from("C:/path/to/xtdpdgmmwct-main")
which xtdpdgmmwct
help xtdpdgmmwct
```

If you already installed an earlier version from the same location, add `replace` to `net install`. Use a fresh Stata session after updating. For a session-only setup, add the extracted folder with `adopath ++ "C:/path/to/xtdpdgmmwct-main"`.

## Quick AB+BB example

Save your work or start a fresh Stata session. The first line replaces the data in memory with a synthetic panel and declares it with `xtset`. Run this block from the extracted folder using Stata's Do-file Editor.

```stata
do "examples/xtdpdgmmwct_example.do" setup
xtdpdgmmwct y L.y x, ///
    gmmiv(y, lagrange(2 2) model(diff)) ///
    gmmiv(x, lagrange(1 1) model(diff)) ///
    gmmiv(y, lagrange(1 1) difference model(level)) ///
    cte(baseline) twostep vce(cluster id, dc)
```

The first two blocks use lagged levels of `y` and `x` as instruments for the differenced equation. The third uses last period's change in `y` as an instrument for the level equation. `model()` selects the equation and `difference` transforms the instrument source. The wrapper defaults to `model(diff)` for blocks with no target when you omit the global `model()` option. To run every example, run `do "examples/xtdpdgmmwct_example.do"` without the `setup` argument.

## Baseline characteristics and specification tests

This example uses three regions and a continuous baseline characteristic. Each date has its own region differences and a common slope on `baseline`. Run it after the `setup` line above.

```stata
generate byte region = 1 + mod(id-1, 3)
xtdpdgmmwct y L.y x, gmmiv(y, lag(2 2)) gmmiv(x, lag(1 1)) ///
    cte(i.region c.baseline) twostep vce(robust, dc)
estat ctmap
estat ctwald
estat ctdistance
estat overid
```

Use `cte(i.region##c.baseline)` to allow a separate slope in each region. `estat ctmap` links each date and factor term to the saved projection rows and any explicit coefficient names. It reports the rank and condition number of the baseline matrix. The command identifies constant or dependent terms if the requested coefficients cannot be estimated separately.

The Wald and common-weight distance tests assess whether the nonconstant loadings are equal across dates. Both allow a different intercept at each date. `estat overid` reports Hansen statistics with the estimation weight and with a weight rebuilt at the reported coefficients. A joint loading test requires sufficient rank even when the structural estimate exists. The chi-square approximations assume fixed dimensions, valid moments and regular identification.

To test only the regional differences or only the common slope, use `terms()`. Other loadings remain unrestricted. The example below gives eight restrictions on regional differences and four on the common slope.

```stata
estat ctwald, terms(i.region)
estat ctdistance, terms(c.baseline)
estat ctloadings
estat ctloadings, differences
predict double y_wct, wct
predict double ct_component, ct
```

In this matched linear AB example, `estat ctloadings` recovers the dated coefficients with the first modeled loading set to zero. The `differences` option reports changes between consecutive dates. Explicit level fits leave every loading free. For projected updates and WCT fits with BB or AS moments, the command reports dated projections. Use `r(method)` to identify the calculation.

`predict, wct` residualizes the outcome on all projection dates, including the initial observation. `predict, ct` evaluates the dated baseline component, including the intercept, on the modeled level dates. In a WCT fit, request `estat ctloadings, projection` or `predict double ct_projected, ct projection` for the dated projection including its common component.

## Choose how to handle covariates' trends

The command lets time-invariant baseline covariates have different coefficients, or loadings, at each date. Each specification also allows a separate intercept at each modeled date, subject to the normalization below.

- **Projected WCT (`cte(baseline)` or `te`).** Use within-CT (WCT) to partial out the dated baseline terms and estimate the structural coefficients from the projected histories. The command fits each required level variable on an intercept and the baseline covariates separately at each date. Use `te` for projections on time intercepts alone.
- **Explicit level CT (`cte(baseline, explicit level)` or `cte(baseline, explicit)`).** Use this route to estimate and report the dated loadings jointly with the structural coefficients. The dated columns instrument themselves in the level equation. The first modeled date has a free loading, so its common baseline component can be absorbed by the dated loadings.
- **Explicit difference CT (`cte(baseline, explicit diff)`).** Use this route to reproduce the first-date normalization that bare `explicit` used in 0.4.0. The first modeled loading is fixed at zero and the nuisance instruments enter the differenced equation. A common loading cancels in first differences. The first-date baseline component remains in the level residual, where it affects what the BB instrument must be orthogonal to.

For BB, justify the level moments separately from the AB difference moments. A lagged change must be orthogonal to the level error under the chosen CT specification, including the part of the unit effect left in that error. This requires an appropriate restriction on the initial conditions as well as valid instrument timing. The corresponding projected and explicit level restrictions can agree in population under the maintained assumptions. The projected and explicit fits can differ in finite samples. The normalized explicit difference specification can change the population restriction itself. [Blundell and Bond (1998)](https://www.sciencedirect.com/science/article/pii/S0304407698000098)

## Weight updates and inference

For **linear AB without structural level instruments**, Giovanni Di Pietra recommends `igmm vce(robust, dc)` after fitting each dated WCT projection once. The default `wctupdate(matched)` keeps those projections fixed and recovers the dated CT loadings at each step to form the full-model panel scores. On a common nonsingular branch, with aligned samples, instruments, weights, nuisance spaces and covariance conventions, the structural coefficients and corrected covariance match those from `cte(..., explicit diff)`. The optional `wctupdate(projected)` uses projected scores. Estimates can differ from the matched fit starting at the third stage. The author conjectures that further projected iteration can reduce the effect of projection even without updating the CT loadings.

For **WCT system GMM**, the weight updates use projected panel scores, the rule selected by `wctupdate(projected)`. The joint update uses both the difference and level moments. Explicit system fits estimate the dated loadings jointly and use scores from the fitted explicit model.

Corrected two-step and iterated fits support the Windmeijer-style correction, `vce(robust, wc)`, and the full double correction, `vce(robust, dc)`. Both account for estimation of the dated projections in WCT weight updates. `dc` follows the full estimation path, including changes in the preliminary fit, moment Jacobians and updated weights. `vce(cluster id, dc)` uses `id` as the declared panel identifier.

The full example fits a linear AB model with and without baseline trends, then runs `estat hausman withct (L.y)`. The test uses the cross covariance of the paired panel contributions to test whether the two persistence estimates have the same probability limit. Both fits must share panel IDs, equation dates, moment family, estimation route, step convention and covariance correction. Keep the original data available so Stata can reconstruct those contributions.

## Sample and additional moments

Declare the panel with `xtset`. Use numeric panel IDs, identical consecutive dates one time unit apart, and enough initial and lagged observations for at least two usable differenced equations. Use finite baseline covariates that are constant within each panel. `if` and `in` must select whole panels. Retain complete histories for estimation and postestimation because `e(sample)` marks only the differenced rows. Supply structural instruments for both equations when fitting a system, and check that the moment set identifies the structural coefficients and gives nonsingular weights.

Add terminal AS moments with `nl(noserial, weight(0))`, `twostep` or `igmm`, and an explicit choice of `wc` or `dc`. These moments multiply the terminal level residual by admissible earlier differenced residuals. A rich BB instrument set can already span an AS product and make the moment covariance singular, so the weight update fails. See `help xtdpdgmmwct` for instrument construction, moment counts and convergence diagnostics.

## Local validation

The installation check uses a clean personal ado directory in Stata/SE 18 for Windows. It renders the installed help, runs the complete synthetic example and checks mixed factor terms and collinearity diagnostics. Empirical instrument validity, finite-sample coverage and portability to other environments remain unverified.

## Estimation time on the PSID example

The tables report **median seconds per fit across 20 timed calls** to each specification. The benchmark uses version 0.7.0 and [Richard Williams’s PSID example](https://academicweb.nd.edu/~rwilliam/dynamic/) with 595 individuals observed over seven dates. The AR(1) model for log weeks worked allows the intercept and the coefficients on sex, race, education and initial experience to vary over time. Every fit requests `vce(robust, dc)`.

### Linear Arellano–Bond moments

| AB instruments | Two-step explicit | Two-step WCT | Iterated explicit | Iterated WCT |
|---|---:|---:|---:|---:|
| Lags 2–6 by date (15) | 6.96 | 4.33 | 6.83 | 1.60 |
| Lag 2 by date (5) | 5.72 | 2.95 | 3.17 | 1.47 |
| Lags 2–6 collapsed (5) | 5.56 | 3.23 | 3.50 | 1.56 |

The explicit times include constructing five date indicators and 20 interactions and fitting `xtdpdgmm` with the controls as their own instruments in differences. This sets the loadings to zero at the first modeled date, as in `cte(..., explicit diff)`. Bare `explicit` uses level instruments in 0.7.0. The WCT times include dated projections and corrected inference in `xtdpdgmmwct`. With matched updates, the persistence coefficients and corrected standard errors agreed within `1e-8` in all six comparisons.

The times compare complete workflows. For iterated GMM, native `xtdpdgmm` used `igmmiterate(1000) igmmeps(1e-12) igmmweps(1e-12)`. The wrapper used its default `igmmiterate(500) igmmeps(1e-10)` and its own convergence checks. Both the stopping rules and the cost per iteration affect elapsed time.

### Adding terminal Ahn–Schmidt moments

| AB moments | AS moments | Iterated explicit | Iterated WCT |
|---|---|---:|---:|
| 15 dated | 4 dated | 0/20 fits | 5.79 |
| 5 collapsed | 4 dated | 0/20 fits | 4.03 |
| 15 dated | 1 collapsed | 12.99 | 5.85 |
| 5 collapsed | 1 collapsed | 12.12 | 3.92 |

Both routes used `xtdpdgmmwct` with lags 2–6 and iterated GMM. With four dated AS moments, the explicit difference fit stopped at the line search for dated AB instruments and reached the 500-stage limit for collapsed AB instruments. The counts show successful fits out of 20 attempts. With AS collapsed, both routes converged and gave different persistence estimates. The linear equivalence result applies to the first table.

**Timing protocol.** Stata ran 20 complete rounds on one fixed sample, with one warm-up per configuration at the start of each session. After an interruption during round 17, the second session repeated that entire round and finished the batch. The incomplete round is excluded. Each configuration occupied each position once. The timer excluded data loading, panel setup and postestimation. Linear AB ran quietly. Both AB + AS routes logged their output. Times varied across rounds. For iterated GMM with 15 dated AB moments, the middle 50% of times spanned 6.26–7.97 seconds for explicit CT and 1.04–2.47 seconds for WCT.

**Test system.** Intel Core i7-1255U (10 cores, 12 logical processors), 16 GB RAM, 64-bit Windows 11 Home (build 26300.10251 for rounds 1–16 and 26300.10253 for rounds 17–20), Stata/SE 18 (20 December 2023), `xtdpdgmm` 2.7.2 and `reghdfe` 6.14.1.

## AI assistance

Giovanni Di Pietra used OpenAI Codex to help derive and check econometric results, write and revise Stata and Mata code, design and run numerical checks, and prepare the examples and documentation. The author is responsible for the econometric claims and the released software.

## References

- Ahn, S. C., and P. Schmidt (1995). Efficient estimation of models for dynamic panel data. *Journal of Econometrics* 68, 5–27. [Publisher](https://www.sciencedirect.com/science/article/abs/pii/030440769401641C)
- Arellano, M., and S. Bond (1991). Some tests of specification for panel data: Monte Carlo evidence and an application to employment equations. *Review of Economic Studies* 58, 277–297. [Paper](https://doi.org/10.2307/2297968)
- Blundell, R., and S. Bond (1998). Initial conditions and moment restrictions in dynamic panel data models. *Journal of Econometrics* 87, 115–143. [Publisher](https://www.sciencedirect.com/science/article/pii/S0304407698000098)
- Hansen, B. E., and S. Lee (2021). Inference for iterated GMM under misspecification. *Econometrica* 89, 1419–1447. [Publisher](https://onlinelibrary.wiley.com/doi/abs/10.3982/ECTA16274)
- Hausman, J. A. (1978). Specification tests in econometrics. *Econometrica* 46, 1251–1271. [Paper](https://www.jstor.org/stable/1913827)
- Hwang, J., B. Kang, and S. Lee (2022). A doubly corrected robust variance estimator for linear GMM. *Journal of Econometrics* 229, 276–298. [Publisher](https://www.sciencedirect.com/science/article/pii/S0304407621000166)
- Windmeijer, F. (2005). A finite sample correction for the variance of linear efficient two-step GMM estimators. *Journal of Econometrics* 126, 25–51. [Paper](https://doi.org/10.1016/j.jeconom.2004.02.005)
- Kripfganz, S. (2019). Generalized method of moments estimation of linear dynamic panel data models. London Stata Conference. [`xtdpdgmm` presentation](https://www.stata.com/meeting/uk19/slides/uk19_kripfganz.pdf)
- Correia, S. (2017). Linear models with high-dimensional fixed effects: An efficient and feasible estimator. Working paper. [`reghdfe` citation](https://www.scorreia.com/software/reghdfe/cite.html)
