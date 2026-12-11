{smcl}
{* *! public alpha 0.4.0 11dec2026}{...}
{title:xtdpdgmmwct -- Balanced difference GMM with covariates' trends}

{pstd}{bf:Alpha — working version, untested outside the development environment.}
Version 0.4.0 for Stata 18. Send feedback to {browse "mailto:di.pietra.giovanni@gmail.com":di.pietra.giovanni@gmail.com}.

{title:Quick example}
{pstd}After installation, run these lines from the extracted ZIP folder. The
first line replaces the data in memory with a synthetic balanced panel.

{phang2}{cmd:do examples/xtdpdgmmwct_example.do setup}{p_end}
{phang2}{cmd:local iv gmmiv(y, lagrange(2 2)) gmmiv(x, lagrange(1 1))}{p_end}
{phang2}{cmd:xtdpdgmmwct y L.y x, cte(baseline) `iv'}{p_end}

{pstd}Omit {cmd:setup} to run the full example, including the explicit CT fit,
iterated GMM with corrected inference, and the paired Hausman-type test.

{title:Installation}
{pstd}Download and extract the ZIP from the
{browse "https://github.com/gdipietra/xtdpdgmmwct":package repository}.
Use the absolute path of the extracted folder containing {cmd:stata.toc}.

{phang2}{cmd:net set ado PERSONAL}{p_end}
{phang2}{cmd:net install xtdpdgmmwct, from("/path/to/extracted-folder")}{p_end}
{phang2}{cmd:which xtdpdgmmwct}{p_end}

{pstd}Install the upstream commands separately. Follow the
{browse "https://github.com/sergiocorreia/reghdfe":reghdfe installation instructions}
for {cmd:require}, {cmd:ftools}, and {cmd:reghdfe}. Get {cmd:xtdpdgmm}
from {browse "https://www.kripfganz.de/stata/":Sebastian Kripfganz's Stata page}.

{title:Syntax}
{p 8 12 2}
{cmd:xtdpdgmmwct} {it:y} {it:regressors} {ifin},
{cmd:cteffects(}{it:baseline_fvvarlist} [{cmd:, explicit}]{cmd:)}{cmd:|teffects}
[{cmd:gmmiv(}{it:varlist}{cmd:, lagrange(}{it:lower upper}{cmd:)} [{cmd:collapse}]{cmd:)}]
[{cmd:iv(}{it:varlist} [{cmd:, lagrange(}{it:lower upper}{cmd:)} {cmd:difference}]{cmd:)}]
[{cmd:onestep}|{cmd:twostep}|{cmd:igmm}] [{cmd:wctupdate(matched}|{cmd:projected)}]
[{cmd:collapse}] [{cmd:nl(noserial, weight(0)} [{cmd:collapse}|{cmd:nocollapse}]{cmd:)}]
[{cmd:vce(robust}[{cmd:, wc}|{cmd:dc}|{cmd:nocorrection}]{cmd:)}]

{pstd}{cmd:cte()} abbreviates {cmd:cteffects()}. Use {cmd:teffects} (or {cmd:te})
for time-only WCT. Free time intercepts are included in every dictionary.
{cmd:cte(, explicit)} fits time effects explicitly. Supply at least one
{cmd:gmmiv()} or {cmd:iv()} block. Multiple blocks and global/per-GMM-block
collapse are supported.

{pstd}{cmd:cte(z1 z2)} partials out dated projections on (1,z1,z2).
{cmd:cte(z1 z2, explicit)} estimates dated CT coefficients in the LEVEL
equation, normalized at the first modeled level date, then differences that
equation. Baseline variables must be finite and constant within panel.
Factor variables are allowed in the baseline dictionary. Structural and
instrument variables accept ordinary lags, not leads or nonlinear transforms;
create intended transforms as variables before calling the command.

{title:Model, sample and weights}
{pstd}The data must be xtset, with numeric IDs, identical complete consecutive
unit-spaced dates and at least two usable FD equations after lag support.
if/in selects whole panels, including initial observations. Required values
may not be missing. No automatic complete-case selection or regularization is
performed. Instrument dates remain the researcher's responsibility.

{pstd}Only model(difference) is supported; this is the wrapper default.
The initial covariance is the panel mean of Z_i'H_D Z_i, with H_D diagonal 2
and adjacent entries -1. The second-step covariance is the uncentered mean
of preliminary panel-score outer products. Instruments are materialized
from the common specification and supplied as equivalent standard columns
to native xtdpdgmm. Free dated nuisance instruments belong to the FD model.

{pstd}For linear AB, one-step is the default and uses panel-robust covariance. Two-step uses
full w unless vce(robust,dc) is specified. vce(robust,nocorrection) reports
the conventional uncorrected two-step covariance H_2 inverse / N. w uses preliminary moments in
both terms and uncentered contribution products. dc includes empirical
Jacobian/weight and projection variation and only removes numerical mean
roundoff. Coefficient covariance is sum of contribution outer products / N^2.

{pstd}BB/system GMM, CUE, custom initial weights, centered
weight updates, small-sample scaling, observation weights, other clustering,
and unbalanced panels are outside the supported scope. The command stops
with a Stata error when it rejects an option, a sample, or a rank-deficient
fit. Exact full/WCT equality requires matching samples, nuisance spaces,
moments, weights and nonsingular full and reduced systems.

{title:Linear iterated GMM}

{pstd}For linear AB the author's practical preference is
{cmd:igmm vce(robust, dc)} after fitting each dated WCT projection once.
{cmd:igmm} uses the unadjusted FD initial metric and uncentered panel-score
outer products. The default {cmd:wctupdate(matched)} holds the projection
fits fixed, recovers the dated nuisance loadings at each stage, and rebuilds
the weight from the implied full panel residuals. On matching nonsingular branches, its structural
estimates and corrected covariance reproduce explicit level CT. With
{cmd:cte(z1 z2, explicit) igmm}, the full model also posts its dated loadings.

{pstd}{cmd:igmm wctupdate(projected)} uses projected residuals for every
score covariance update and omits dated CT loading recovery in those updates.
The structural estimates can differ from matched iteration beginning at stage
three. Iteration may attenuate the effect of WCT on the structural estimates
in some applications. That is a conjecture about the projected update.
This route needs the projected system to have full rank. Its covariance
includes first-stage projection variation. Use {cmd:wctupdate(projected)}
with the WCT specification.

{pstd}For linear {cmd:igmm}, {cmd:vce(robust, wc)} (alias {cmd:w}) is the
default. {cmd:vce(robust, dc)} uses complete empirical panel derivatives.
The finite iterates and rebuilt-weight equations must converge on an
attracting regular branch. {cmd:igmmiterate(500)} and {cmd:igmmeps(1e-10)}
are the default iteration cap and tolerance. A binding cap returns an error.
The paired test requires matching update rules and corrections.

{pstd}{cmd:e(wct_update)} identifies the matched, projected or explicit
route. {cmd:e(wct_realized_stages)}, {cmd:e(wct_igmm_history)} and
{cmd:e(wct_igmm_diagnostics)} describe the numerical solution. The combined fit and inference time is recorded in {cmd:e(wct_fit_and_inference_seconds)}. The diagnostics
report changes in parameters and weights, the rebuilt equations, the update
spectral radius and the implicit-Jacobian condition. {cmd:e(wct_W1)} contains
the reported final metric inverse on the moment coordinates for that route.

{title:AB with terminal Ahn-Schmidt moments}

{pstd}{cmd:nl(noserial, weight(0))} adds products of the terminal level residual
and each earlier admissible differenced residual. The difference ending at the
terminal date is excluded. The preliminary estimate uses AB alone. Choose
{cmd:twostep} or {cmd:igmm} and specify {cmd:vce(robust, wc)} (alias {cmd:w}) or
{cmd:vce(robust, dc)}. Each updated weight includes the AB-AS cross covariances.
The AS restrictions require the maintained error and timing assumptions.

{pstd}{cmd:te} or {cmd:cte(z1 z2)} fits ordinary projected AB+AS.
{cmd:cte(, explicit)} or {cmd:cte(z1 z2, explicit)} fits the normalized dated
CT model in levels. Their structural first steps agree on aligned data. The
subsequent estimates can differ in finite samples. {cmd:wctupdate()} selects
an update rule for linear AB IGMM only.

{pstd}The reported {cmd:e(V)} uses the selected route's panel contributions.
Projected {cmd:wc} includes the estimated-projection response in the weight.
{cmd:dc} differentiates the full estimation path including curvature and
weight feedback. {cmd:e(wct_native_b)} and {cmd:e(wct_native_V)} store the
native marginal comparison. On projected inputs native covariance conditions
on the supplied residual histories. {cmd:e(wct_as_history)} and
{cmd:e(wct_as_diagnostics)} record the stages and fixed-point checks.

{title:Collapsing instruments and moments}

{pstd}With dated instruments, each available lag and equation date contributes
a separate AB column. {cmd:gmmiv(..., collapse)} pools dates within each
variable and lag. {cmd:nl(noserial, weight(0) collapse)} sums the eligible
AS products within panel before computing weights and standard errors.
Global {cmd:collapse} applies both operations. A local {cmd:nocollapse}
keeps its block dated. Explicit dated CT nuisance instruments retain their
original columns. Collapsing changes the restrictions used for estimation
and can change identification. The initial AB block must identify the slopes.

{pstd}In AB+AS fits {cmd:e(wct_m_ab)}, {cmd:e(wct_m_ct)} and {cmd:e(wct_m_nl)}
give the AB, nuisance and AS counts. {cmd:e(wct_as_collapsed)} records the
AS choice. {cmd:e(wct_moments)} gives the resulting order for both weights
and inference, with {cmd:e(wct_W0)} restricted to the preliminary linear block.

{title:Saved results and paired inference}
{pstd}e(b) and e(V) contain structural coefficients and the selected covariance;
the explicit route also reports the dated CT coefficients. e(sample) marks FD
equation rows only. Earlier observations still supply projection/lag support;
if e(sample) is not a valid way to refit this complete-panel command.
e(wct_b1), e(wct_W0), e(wct_W1), dictionary/moment names, selected IDs,
source-data signature, and serializable replay specification describe the fit.

{pstd}e(wct_projection) stores dated OLS projection coefficients for each
original source variable (columns), including all initial/lag-support dates.
Rows are wave-major: intercept, then the expanded baseline dictionary.
e(wct_support_firstdate) and e(wct_support_waves) identify these dates;
e(wct_sources) and e(wct_dictionary) identify the columns and baseline order.
These projections are not the full model's final structural CT loadings.

{pstd}e(wct_full_fits) is zero on the WCT route and one for explicit fits.
Stage runtimes are recorded in seconds with one-second clock resolution.
e(f) is the mean-moment quadratic criterion; e(wct_native_f) retains the native
criterion for one- and two-step normalization checks.

{p 8 12 2}{cmd:estat hausman} {it:stored_estimates} [{cmd:(}{it:structural_coefficients}{cmd:)}] [{cmd:, nonested}]
{pstd}Tests equality of selected structural probability limits using the
paired unit contributions and their cross covariance. Both fits must have
the same units, FD dates, number of steps and covariance convention. The
default compares all structural coefficients. No efficiency-difference
covariance or nesting restriction is assumed; nonested is accepted for
familiar syntax and does not change the calculation. A singular or nearly
degenerate difference covariance is rejected. The no-CT loading null is a
different hypothesis. Comparing identical WCT/explicit specifications is
a numerical equivalence check, not a valid nondegenerate Hausman test.

{pstd}Source data must remain unchanged for reconstruction after estimates
store/restore or save/use; row order may change. The command uses the saved
panel IDs and original-variable specification, not private native Mata handles.
Other estat commands and predict are deliberately rejected until mapped.

{title:Examples}
{pstd}After the example's {cmd:setup} step, use a common instrument list:

{phang2}{cmd:local iv gmmiv(y, lagrange(2 2)) gmmiv(x, lagrange(1 1))}{p_end}

{pstd}Linear AB with matched WCT and corrected iterated inference:
{phang2}{cmd:xtdpdgmmwct y L.y x, `iv' cte(baseline) igmm vce(robust, dc)}{p_end}
{phang2}{cmd:estimates store withct}{p_end}

{pstd}Explicit CT comparison and projected weight update:
{phang2}{cmd:xtdpdgmmwct y L.y x, `iv' cte(baseline, explicit) igmm vce(robust, dc)}{p_end}
{phang2}{cmd:xtdpdgmmwct y L.y x, `iv' cte(baseline) igmm wctupdate(projected) vce(robust, dc)}{p_end}

{pstd}Same-route test of persistence with and without baseline trends:
{phang2}{cmd:xtdpdgmmwct y L.y x, `iv' teffects igmm vce(robust, dc)}{p_end}
{phang2}{cmd:estat hausman withct (L.y)}{p_end}

{pstd}AB with terminal AS moments:
{phang2}{cmd:xtdpdgmmwct y L.y x, `iv' cte(baseline) nl(noserial, weight(0)) twostep vce(robust, dc)}{p_end}

{title:References}
{pstd}Arellano, M., and S. Bond (1991). Some tests of specification for panel
data: Monte Carlo evidence and an application to employment equations.
{it:Review of Economic Studies} 58, 277–297.
{browse "https://doi.org/10.2307/2297968":Article}.

{pstd}Ahn, S. C., and P. Schmidt (1995). Efficient estimation of models for
dynamic panel data. {it:Journal of Econometrics} 68, 5–27.
{browse "https://doi.org/10.1016/0304-4076(94)01641-C":Article}.

{pstd}Windmeijer, F. (2005). A finite sample correction for the variance of
linear efficient two-step GMM estimators. {it:Journal of Econometrics} 126, 25–51.
{browse "https://doi.org/10.1016/j.jeconom.2004.02.005":Article}.

{pstd}Hwang, J., B. Kang, and S. Lee (2022). A doubly corrected robust variance
estimator for linear GMM. {it:Journal of Econometrics} 229, 276–298.
{browse "https://doi.org/10.1016/j.jeconom.2020.09.010":Article}.

{pstd}Hansen, B. E., and S. Lee (2021). Inference for iterated GMM under
misspecification. {it:Econometrica} 89, 1419–1447.
{browse "https://doi.org/10.3982/ECTA16274":Article}.

{pstd}Kripfganz, S. (2019). Generalized method of moments estimation of linear
dynamic panel data models. {browse "https://www.stata.com/meeting/uk19/slides/uk19_kripfganz.pdf":London Stata Conference slides for xtdpdgmm}.

{pstd}Correia, S. (2017). Linear models with high-dimensional fixed effects:
An efficient and feasible estimator. {browse "https://www.scorreia.com/software/reghdfe/cite.html":reghdfe citation and working paper}.

{pstd}Weesie, J. (1999). Seemingly unrelated estimation and the cluster-adjusted sandwich estimator.
{it:Stata Technical Bulletin} 52, 34–47. {browse "https://www.stata.com/products/stb/journals/stb52.pdf":Bulletin}.
