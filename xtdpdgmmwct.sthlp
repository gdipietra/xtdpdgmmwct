{smcl}
{* *! public alpha 0.5.1 12dec2026}{...}
{title:xtdpdgmmwct -- Balanced dynamic panel GMM with covariates' trends}

{pstd}{bf:Alpha — working version, untested outside the development environment.}
Version 0.5.1 for Stata 18. Send feedback to {browse "mailto:di.pietra.giovanni@gmail.com":di.pietra.giovanni@gmail.com}.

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
{cmd:cteffects(}{it:baseline_fvvarlist} [{cmd:, explicit} [{cmd:level}|{cmd:difference}]]{cmd:)}|{cmd:teffects}
[{cmd:gmmiv(}{it:varlist} [{cmd:,} {it:block_options}]{cmd:)}]
[{cmd:iv(}{it:varlist} [{cmd:,} {it:block_options}]{cmd:)}]
[{cmd:onestep}|{cmd:twostep}|{cmd:igmm}] [{cmd:wctupdate(matched}|{cmd:projected)}]
[{cmd:model(level}|{cmd:difference)}] [{cmd:collapse}] [{cmd:curtail(}{it:#}{cmd:)}]
[{cmd:nl(noserial, weight(0)} [{cmd:collapse}|{cmd:nocollapse}]{cmd:)}]
[{cmd:vce(robust}[{cmd:, wc}|{cmd:dc}|{cmd:nocorrection}]{cmd:)}]

{pstd}{cmd:cte()} abbreviates {cmd:cteffects()}. Use {cmd:teffects} (or {cmd:te})
for time-only WCT. Free time intercepts are included in every dictionary.
{cmd:cte(, explicit)} fits time effects explicitly. Supply at least one
{cmd:gmmiv()} or {cmd:iv()} block. Multiple blocks and global/per-GMM-block
collapse are supported.

{pstd}{cmd:cte(z1 z2)} partials out dated projections on (1,z1,z2).
{cmd:cte(z1 z2, explicit)} and {cmd:cte(z1 z2, explicit level)} estimate
one coefficient per dictionary column at every modeled level date. The
dated columns instrument themselves in level equations. With only time
intercepts this spans native {cmd:xtdpdgmm, teffects}. The date-specific
loadings include the common projection of the individual effect onto the
dictionary. Their differences identify changes in the CT coefficients.
{cmd:cte(z1 z2, explicit difference)} (abbreviated {cmd:diff}) sets the
first loading to zero and uses the differenced dated columns as instruments
in the difference equations. This reproduces the 0.4.0 explicit specification.
Outer {cmd:nolevel} with unqualified {cmd:explicit} also selects difference,
and conflicts with {cmd:explicit level}. A qualifier requires {cmd:explicit}.
Both routes retain the structural AB instruments in differences, including
under {cmd:model(diff)}. Baseline variables must be finite and constant within panel.
Factor variables are allowed in the baseline dictionary. Structural and
instrument variables accept ordinary lags, not leads or nonlinear transforms;
create intended transforms as variables before calling the command.

{title:Model, sample and weights}
{pstd}The data must be xtset, with numeric IDs, identical complete consecutive
unit-spaced dates and at least two usable FD equations after lag support.
if/in selects whole panels, including initial observations. Required values
may not be missing. No automatic complete-case selection or regularization is
performed. Instrument dates remain the researcher's responsibility.

{title:Difference and level equations}

{pstd}Both block types accept {cmd:lagrange()}, {cmd:difference} and
{cmd:model(level)} or {cmd:model(difference)}. GMM blocks also accept
{cmd:collapse} or {cmd:nocollapse}. Supply at least one difference-equation instrument block. The wrapper
defaults to {cmd:model(difference)}. A global {cmd:model(level)} changes the
default for blocks without a local {cmd:model()}. A block's {cmd:difference}
suboption differences the source variable. Its {cmd:model()} selects the equation.

{phang2}{cmd:xtdpdgmmwct y L.y, gmmiv(y, lagrange(2 2) model(diff)) gmmiv(y, lagrange(1 1) difference model(level)) cte(z) twostep vce(robust, dc)}{p_end}
{pstd}This example uses lagged y for the difference equation and lagged
first differences of y for the level equation. The latter require orthogonality
to the level error, including the residual unit effect. The corresponding
initial-condition restriction must be justified for the selected CT model.
{cmd:e(wct_m_ab)}, {cmd:e(wct_m_level)}, {cmd:e(wct_m_ct)} and
{cmd:e(wct_m_nl)} count difference, structural level, CT and nonlinear moments.

{pstd}With {cmd:cte(z)} or {cmd:te}, the system uses the projected histories
and updates the weight from their panel scores. This is {cmd:wctupdate(projected)}. Its w and dc corrections
account for estimating the dated projections. With {cmd:explicit level}, the
level instruments use the residual after all dated loadings are estimated.
With {cmd:explicit diff} the first dated loading is fixed to zero. A paired
test compares fits on the same supported estimation route.
With normalized difference CT, the common component of the first-date loading
remains in the level residual. In an AR(1), a sufficiently rich set of BB and
CT instruments can span a terminal AS product exactly, making the updated
score covariance singular. Choose an identified set of moments.

{pstd}{cmd:curtail(#)} caps an open GMM lag range. With {cmd:gmmiv()}, a single
lag argument is a lower bound. With {cmd:iv()}, that argument selects one lag.
{cmd:vce(cluster} {it:panelvar}{cmd:, dc)} uses the panel-level correction.

{pstd}The structural AB instrument block uses {cmd:model(difference)}.
Let D be the first-difference matrix. For FD instruments Z the initial
covariance averages Z'DD'Z across panels. With explicit level CT the
joint instruments on modeled levels stack D'Z, any structural level
instruments, and the dated CT columns.
The initial covariance averages F'F, including the cross terms.
Each subsequent update uses uncentered outer products of the full panel scores.

{pstd}For linear AB, one-step is the default and uses panel-robust covariance. Two-step uses
full w unless vce(robust,dc) is specified. vce(robust,nocorrection) reports
the conventional uncorrected two-step covariance H_2 inverse / N. w uses preliminary moments in
both terms and uncentered contribution products. dc includes empirical
Jacobian/weight and projection variation and only removes numerical mean
roundoff. Coefficient covariance is sum of contribution outer products / N^2.

{pstd}CUE, custom initial weights, centered
weight updates, small-sample scaling, observation weights, other clustering,
and unbalanced panels are outside the supported scope. The command stops
with a Stata error when it rejects an option, a sample, or a rank-deficient
fit. Exact full/WCT equality requires matching samples, nuisance spaces,
moments, weights and nonsingular full and reduced systems.

{title:Linear Arellano-Bond iterated GMM}

{pstd}For linear AB the author's practical preference is
{cmd:igmm vce(robust, dc)} after fitting each dated WCT projection once.
{cmd:igmm} uses the unadjusted FD initial metric and uncentered panel-score
outer products. The default {cmd:wctupdate(matched)} holds the projection
fits fixed, recovers the dated nuisance loadings at each stage, and rebuilds
the weight from the implied full panel residuals. On matching nonsingular branches, its structural
estimates and corrected covariance reproduce {cmd:explicit difference}. With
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
On the explicit level route the scaled first-order condition is evaluated in
the fitted QR coordinates. The fixed-point Jacobian condition number is reported
in the original coefficient coordinates.

{title:AB with terminal Ahn-Schmidt moments}

{pstd}{cmd:nl(noserial, weight(0))} adds products of the terminal level residual
and each earlier admissible differenced residual. The difference ending at the
terminal date is excluded. The preliminary estimate uses the linear FD, any structural level, and
explicit CT moments, assigning zero weight to AS. Choose
{cmd:twostep} or {cmd:igmm} and specify {cmd:vce(robust, wc)} (alias {cmd:w}) or
{cmd:vce(robust, dc)}. Each updated weight includes the cross covariances between all retained moments.
The AS restrictions require the maintained error and timing assumptions.

{pstd}{cmd:te} or {cmd:cte(z1 z2)} fits ordinary projected AB+AS.
{cmd:cte(z1 z2, explicit level)} estimates every dated loading, including the
first. The terminal residual then contains the estimated common loading, which
can change AS products and subsequent estimates relative to {cmd:explicit diff}.
{cmd:wctupdate()} selects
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
and can change identification. The preliminary linear system must identify the slopes.

{pstd}In AB+AS fits {cmd:e(wct_m_ab)}, {cmd:e(wct_m_ct)} and {cmd:e(wct_m_nl)}
give the AB, nuisance and AS counts. {cmd:e(wct_as_collapsed)} records the
AS choice. {cmd:e(wct_moments)} gives the resulting order for both weights
and inference, with {cmd:e(wct_W0)} restricted to the preliminary linear block.

{title:Saved results and paired inference}
{pstd}e(b) and e(V) contain structural coefficients and the selected covariance;
the explicit route also reports the dated CT coefficients. e(sample) marks FD
equation rows only. Earlier observations still supply projection/lag support;
if e(sample) is not a valid way to refit this complete-panel command.
{cmd:e(wct_ct_spec)} records wct, explicit_level or explicit_difference.
{cmd:e(wct_firstlevel)}, {cmd:e(wct_lastdate)} and {cmd:e(wct_N_level)}
record the modeled level support. Dates in coefficient names count waves from
the start of the balanced history. Level nuisance instruments have prefix iv_L_.
{cmd:e(wct_ct_coefficients)} and {cmd:e(wct_ct_moments)} list the dated columns.
On the mixed level route both weights contain all linear instruments and their
cross blocks. The preliminary weight excludes nonlinear coordinates.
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
panel IDs and original-variable specification. Saved 0.4.0 explicit fits
reconstruct with difference instruments. A level-mode pair requires both
estimates to use explicit level instruments.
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
