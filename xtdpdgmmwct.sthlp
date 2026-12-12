{smcl}
{* *! public alpha 0.7.0 12dec2026}{...}
{title:xtdpdgmmwct -- Balanced dynamic panel GMM with covariates' trends}

{pstd}{bf:Alpha — working version, untested outside the development environment.}
Version 0.7.0 for Stata 18. Send feedback to {browse "mailto:di.pietra.giovanni@gmail.com":di.pietra.giovanni@gmail.com}.{p_end}

{title:Quick example}
{pstd}After installation, run these lines from the extracted ZIP folder. The
first line replaces the data in memory with a synthetic balanced panel.{p_end}

{phang2}{cmd:do examples/xtdpdgmmwct_example.do setup}{p_end}
{phang2}{cmd:local iv gmmiv(y, lagrange(2 2)) gmmiv(x, lagrange(1 1))}{p_end}
{phang2}{cmd:xtdpdgmmwct y L.y x, cte(baseline) `iv'}{p_end}

{pstd}Omit {cmd:setup} to run the full example, including the explicit CT fit,
iterated GMM with corrected inference, and the paired Hausman-type test.{p_end}

{title:Installation}
{pstd}Download and extract the ZIP from the
{browse "https://github.com/gdipietra/xtdpdgmmwct":package repository}.
Use the absolute path of the extracted folder containing {cmd:stata.toc}.{p_end}

{phang2}{cmd:net set ado PERSONAL}{p_end}
{phang2}{cmd:net install xtdpdgmmwct, from("/path/to/extracted-folder")}{p_end}
{phang2}{cmd:which xtdpdgmmwct}{p_end}

{pstd}Install the upstream commands separately. Follow the
{browse "https://github.com/sergiocorreia/reghdfe":reghdfe installation instructions}
for {cmd:require}, {cmd:ftools}, and {cmd:reghdfe}. Get {cmd:xtdpdgmm}
from {browse "https://www.kripfganz.de/stata/":Sebastian Kripfganz's Stata page}.{p_end}

{title:Syntax}
{p 8 12 2}
{cmd:xtdpdgmmwct} {it:y} {it:regressors} {ifin},
{cmd:cteffects(}{it:baseline_fvvarlist} [{cmd:, explicit} [{cmd:level}|{cmd:difference}]]{cmd:)}|{cmd:teffects}
[{cmd:gmmiv(}{it:varlist} [{cmd:,} {it:block_options}]{cmd:)}]
[{cmd:iv(}{it:varlist} [{cmd:,} {it:block_options}]{cmd:)}]
[{cmd:onestep}|{cmd:twostep}|{cmd:igmm}] [{cmd:wctupdate(matched}|{cmd:projected)}]
[{cmd:model(level}|{cmd:difference)}] [{cmd:collapse}] [{cmd:curtail(}{it:#}{cmd:)}]
[{cmd:nl(noserial, weight(0)} [{cmd:collapse}|{cmd:nocollapse}]{cmd:)}]
[{cmd:vce(robust}[{cmd:, wc}|{cmd:dc}|{cmd:nocorrection}]{cmd:)}]{p_end}

{pstd}{cmd:cte()} abbreviates {cmd:cteffects()}. {cmd:teffects} (or {cmd:te})
replaces it for time-only WCT. Free time intercepts are included in every
dictionary. {cmd:cte(, explicit)} fits time effects explicitly. Multiple
instrument blocks and global/per-GMM-block collapse are supported.{p_end}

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
create intended transforms as variables before calling the command.{p_end}

{title:Model, sample and weights}
{pstd}The data must be xtset, with numeric IDs, identical complete consecutive
unit-spaced dates and at least two usable FD equations after lag support.
if/in selects whole panels, including initial observations. Required values
may not be missing. No automatic complete-case selection or regularization is
performed. Instrument dates remain the researcher's responsibility.{p_end}

{title:Difference and level equations}

{pstd}Both block types accept {cmd:lagrange()}, {cmd:difference} and
{cmd:model(level)} or {cmd:model(difference)}. GMM blocks also accept
{cmd:collapse} or {cmd:nocollapse}. Supply at least one difference-equation instrument block. The wrapper
defaults to {cmd:model(difference)}. A global {cmd:model(level)} changes the
default for blocks without a local {cmd:model()}. A block's {cmd:difference}
suboption differences the source variable. Its {cmd:model()} selects the equation.{p_end}

{phang2}{cmd:xtdpdgmmwct y L.y, gmmiv(y, lagrange(2 2) model(diff)) gmmiv(y, lagrange(1 1) difference model(level)) cte(z) twostep vce(robust, dc)}{p_end}
{pstd}This example uses lagged y for the difference equation and lagged
first differences of y for the level equation. The latter require orthogonality
to the level error, including the residual unit effect. The corresponding
initial-condition restriction must be justified for the selected CT model.
{cmd:e(wct_m_ab)}, {cmd:e(wct_m_level)}, {cmd:e(wct_m_ct)} and
{cmd:e(wct_m_nl)} count difference, structural level, CT and nonlinear moments.{p_end}

{pstd}With {cmd:cte(z)} or {cmd:te}, the system uses the projected histories
and updates the weight from their panel scores. This is {cmd:wctupdate(projected)}. Its w and dc corrections
account for estimating the dated projections. With {cmd:explicit level}, the
level instruments use the residual after all dated loadings are estimated.
With {cmd:explicit diff} the first dated loading is fixed to zero. A paired
test compares fits on the same supported estimation route.
With normalized difference CT, the common component of the first-date loading
remains in the level residual. In an AR(1), a sufficiently rich set of BB and
CT instruments can span a terminal AS product exactly, making the updated
score covariance singular. Choose an identified set of moments.{p_end}

{pstd}{cmd:curtail(#)} caps an open GMM lag range. With {cmd:gmmiv()}, a single
lag argument is a lower bound. With {cmd:iv()}, that argument selects one lag.
{cmd:vce(cluster} {it:panelvar}{cmd:, dc)} uses the panel-level correction.{p_end}

{pstd}The structural AB instrument block uses {cmd:model(difference)}.
Let D be the first-difference matrix. For FD instruments Z the initial
covariance averages Z'DD'Z across panels. With explicit level CT the
joint instruments on modeled levels stack D'Z, any structural level
instruments, and the dated CT columns.
The initial covariance averages F'F, including the cross terms.
Each subsequent update uses uncentered outer products of the full panel scores.{p_end}

{pstd}For linear AB, one-step is the default and uses panel-robust covariance. Two-step uses
full w unless vce(robust,dc) is specified. vce(robust,nocorrection) reports
the conventional uncorrected two-step covariance H_2 inverse / N; it is not
a sandwich formed from final residual scores. w uses preliminary moments in
both terms and uncentered contribution products. dc includes empirical
Jacobian/weight and projection variation and only removes numerical mean
roundoff. Coefficient covariance is sum of contribution outer products / N^2.{p_end}

{pstd}CUE, custom initial weights, centered
weight updates, small-sample scaling, observation weights, other clustering,
and unbalanced panels are not supported. Exact full/WCT equality requires
matching samples, nuisance spaces, moments, weights and nonsingular full
and reduced systems. This does not assert validity of empirical instruments
or finite-sample coverage.{p_end}

{title:Linear Arellano-Bond iterated GMM}

{pstd}{cmd:igmm} uses the unadjusted FD initial metric and uncentered panel-score
outer products. The default {cmd:wctupdate(matched)} recovers the dated
nuisance loadings at each stage and rebuilds the weight from the implied
full panel residuals. On matching nonsingular branches, its structural
estimates and corrected covariance reproduce {cmd:explicit difference}.
The full level specification also estimates the common loading. With linear
AB and a regular matched weight, profiling this loading gives the same
structural estimate. A Hansen statistic using a rebuilt weight at fixed
two-step coefficients can differ across the two specifications.{p_end}

{pstd}{cmd:igmm wctupdate(projected)} uses projected residuals for every
score covariance update. The structural estimates can diverge from matched
iteration from stage three onward. This route needs the projected system
to have full rank. Its covariance includes first-stage projection variation.
The {cmd:explicit} specification and {cmd:wctupdate(projected)} cannot be combined.{p_end}

{pstd}For linear {cmd:igmm}, {cmd:vce(robust, wc)} (alias {cmd:w}) is the
default. {cmd:vce(robust, dc)} uses complete empirical panel derivatives.
The finite iterates and rebuilt-weight equations must converge on an
attracting regular branch. {cmd:igmmiterate(500)} and {cmd:igmmeps(1e-10)}
are the default iteration cap and tolerance. A binding cap returns an error.
The paired test requires matching update rules and corrections.{p_end}

{pstd}{cmd:e(wct_update)} identifies the matched, projected or explicit
route. {cmd:e(wct_realized_stages)}, {cmd:e(wct_igmm_history)} and
{cmd:e(wct_igmm_diagnostics)} describe the numerical solution. The combined fit and inference time is recorded in {cmd:e(wct_fit_and_inference_seconds)}. The diagnostics
report changes in parameters and weights, the rebuilt equations, the update
spectral radius and the implicit-Jacobian condition. {cmd:e(wct_W1)} contains
the reported final metric inverse on the moment coordinates for that route.
On the explicit level route the scaled first-order condition is evaluated in
the fitted QR coordinates. The fixed-point Jacobian condition number is reported
in the original coefficient coordinates.{p_end}

{title:AB with terminal Ahn-Schmidt moments}

{pstd}{cmd:nl(noserial, weight(0))} adds products of the terminal level residual
and each earlier admissible differenced residual. The difference ending at the
terminal date is excluded. The preliminary estimate uses the linear FD, any structural level, and
explicit CT moments, assigning zero weight to AS. Choose
{cmd:twostep} or {cmd:igmm} and specify {cmd:vce(robust, wc)} (alias {cmd:w}) or
{cmd:vce(robust, dc)}. Each updated weight includes the cross covariances between all retained moments.
The AS restrictions require the maintained error and timing assumptions.{p_end}

{pstd}{cmd:te} or {cmd:cte(z1 z2)} fits ordinary projected AB+AS.
{cmd:cte(z1 z2, explicit level)} estimates every dated loading, including the
first. The terminal residual then contains the estimated common loading, which
can change AS products and subsequent estimates relative to {cmd:explicit diff}.
{cmd:wctupdate()} selects
an update rule for linear AB IGMM only.{p_end}

{pstd}The reported {cmd:e(V)} uses the selected route's panel contributions.
Projected {cmd:wc} includes the estimated-projection response in the weight.
{cmd:dc} differentiates the full estimation path including curvature and
weight feedback. {cmd:e(wct_native_b)} and {cmd:e(wct_native_V)} store the
native marginal comparison. On projected inputs native covariance conditions
on the supplied residual histories. {cmd:e(wct_as_history)} and
{cmd:e(wct_as_diagnostics)} record the stages and fixed-point checks.{p_end}

{title:Collapsing instruments and moments}

{pstd}With dated instruments, each available lag and equation date contributes
a separate AB column. {cmd:gmmiv(..., collapse)} pools dates within each
variable and lag. {cmd:nl(noserial, weight(0) collapse)} sums the eligible
AS products within panel before computing weights and standard errors.
Global {cmd:collapse} applies both operations. A local {cmd:nocollapse}
keeps its block dated. Explicit dated CT nuisance instruments retain their
original columns. Collapsing changes the restrictions used for estimation
and can change identification. The preliminary linear system must identify the slopes.{p_end}

{pstd}In AB+AS fits {cmd:e(wct_m_ab)}, {cmd:e(wct_m_ct)} and {cmd:e(wct_m_nl)}
give the AB, nuisance and AS counts. {cmd:e(wct_as_collapsed)} records the
AS choice. {cmd:e(wct_moments)} gives the resulting order for both weights
and inference, with {cmd:e(wct_W0)} restricted to the preliminary linear block.{p_end}

{title:Testing dated covariate loadings and instrument restrictions}

{phang}{cmd:estat ctwald} [{cmd:, terms(}{it:selectors}{cmd:)} {cmd:projection}]{p_end}
{pstd}Tests equality over dates of each nonconstant baseline loading. A free
intercept is allowed at each date. The default uses the posted joint coefficient
covariance after explicit CT. For matched linear AB it recovers the joint dated
loadings and propagates the selected covariance correction through their recovery.
For ordinary projected estimators, the dated-projection Wald combines the panel
influence of the projections with that of the reported structural coefficients.
{cmd:, projection} requests that construction on a WCT fit. Returns
{cmd:r(chi2)}, {cmd:r(df)}, {cmd:r(p)}, {cmd:r(h)}, {cmd:r(V_h)} and {cmd:r(method)}.{p_end}

{phang}{cmd:estat ctdistance} [{cmd:, terms(}{it:selectors}{cmd:)} {cmd:level}|{cmd:difference}]{p_end}
{pstd}Tests the same loading restrictions by minimizing the unrestricted and
restricted criteria on one augmented moment vector with one efficient weight.
Returns {cmd:r(J_U)}, {cmd:r(J_R)}, their difference {cmd:r(chi2)}, {cmd:r(df)}
and {cmd:r(p)}. {cmd:r(ct_system)} identifies the CT normalization and
{cmd:r(weight_source)} identifies the pilot used for the full score covariance.
The default uses difference-normalized CT for WCT with FD structural instruments
alone and saturated level CT when WCT adds structural level instruments. An
explicit fit retains its posted normalization. With WCT and FD-only instruments
one can select the level or difference-normalized CT system. With structural
level instruments a difference normalization changes the BB restriction and
requires the corresponding explicit fit. Linear loadings are profiled
by least squares. Terminal AS products require an outer optimization. The test
requires full rank of the augmented score covariance even when WCT estimates
the structural coefficients on a smaller set of moments.
{cmd:r(reused_U)} records whether the affine unrestricted structural estimate
satisfies the common-weight first-order conditions and can be reused.
{cmd:r(reused_loadings_U)} records whether the full dated loading path also
passed that check. With AS, the implementation evaluates several starting
points and selects the lowest regular criterion it finds.{p_end}

{pstd}Both tests use all nonconstant terms by default. With {cmd:terms()},
only the selected loadings are restricted. Others can vary over dates.
For h differences and s selected columns, the test has h times s restrictions.
The distance uses the same full score covariance as the omnibus test.
{cmd:r(terms)} lists the tested columns and {cmd:r(indices)} gives their
positions in the fitted dictionary after the intercept.{p_end}

{pstd}For a model with {cmd:cte(i.region##c.education)}, the following tests
use the factor coding recorded at estimation.{p_end}
{phang2}{cmd:estat ctwald, terms(i.region)} tests the region differences at education zero.{p_end}
{phang2}{cmd:estat ctdistance, terms(c.education)} tests the reference region's slope.{p_end}
{phang2}{cmd:estat ctwald, terms(i.region#c.education)} tests the differences in slopes relative to that region.{p_end}
{phang2}{cmd:estat ctdistance, terms(c.education i.region#c.education)} tests all regional slopes jointly.{p_end}
{pstd}An individual nonreference category, such as {cmd:terms(3.region)},
selects one fitted column. Use {cmd:estat ctmap} to check the coding.{p_end}

{phang}{cmd:estat overid} [{cmd:, norecovered}]{p_end}
{pstd}Reports the criterion at the estimation weight and its value after
rebuilding the weight at the same estimates. With two-step GMM the estimation
weight uses preliminary scores. The rebuilt weight uses final scores.
At a regular IGMM fixed point these statistics agree within convergence
tolerance on the same estimation route. {cmd:r(J)} contains the displayed
rows. {cmd:r(chi2_J)} and {cmd:r(chi2_J_u)} refer to the fitted route.
Affine WCT can also report results at recovered joint CT loadings.
For affine FD one- and two-step WCT, the rows with recovered difference and
level CT loadings correspond to distinct augmented moment systems. Their
updated values are {cmd:r(chi2_J_u_recovered)} and
{cmd:r(chi2_J_u_level_recovered)} when available.
Use {cmd:norecovered} to request only the fitted route. With one-step GMM,
{cmd:J_robust} removes the estimated parameter directions before chi-square
calibration. Exact identification has zero overidentifying degrees of freedom.{p_end}

{pstd}CT tests need at least one nonconstant baseline covariate.
The chi-square references assume valid moments, fixed dimensions, appropriate
rank and regular identification. A rank failure is reported explicitly.{p_end}

{title:Absorbing categorical CT}
{pstd}{cmd:cte(i.covgroup)} supplies a time-invariant categorical variable
with a complete set of nonreference categories. The projection absorbs a
group effect within each date. {cmd:e(wct_absorbed_groups)} and
{cmd:e(wct_projection_backend)} identify the implementation. The saved
projection coefficients use the requested Stata reference category.
Specifying selected levels of a category retains the corresponding restricted
dictionary. Complete additive factors retain separate effects. Examples of
interactions include {cmd:cte(i.region##i.sector)} and
{cmd:cte(i.region##c.age0)}. Postestimation reuses the saved projection
coefficients. A singleton cell supplies no within-cell variation.{p_end}

{pstd}Examples include {cmd:cte(i.region##c.education i.sector c.age0)},
{cmd:cte(i.region##c.(education age0))} and
{cmd:cte(i.region##c.education##c.age0)}. Complete blocks of group
intercepts and slopes are absorbed together when possible. Selected category
indicators and partial interactions retain their individual columns.
{cmd:e(wct_absorbed_factorial)} identifies grouped interactions. The baseline
dictionary includes an intercept and must have full column rank on the fitted
panels. A failed rank check identifies constant or dependent terms.{p_end}

{phang}{cmd:estat ctmap}{p_end}
{pstd}Lists the calendar date, CT coefficient name, saved projection row and
expanded factor term. In an explicit fit {cmd:ct3_2} denotes the second
nonconstant term on the third wave of the original panel. {cmd:r(map)} gives
the date, wave, term number (0 for the intercept), projection row number and
column of {cmd:e(b)}. A column of 0 marks a fixed reference loading and
a missing column marks a partialled-out loading. {cmd:r(terms)} gives the
nonconstant terms in fitted order. {cmd:e(wct_rank)} and
{cmd:e(wct_k_condition)} give baseline rank and the singular-value condition
number after normalizing each column to unit Euclidean length.{p_end}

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
source-data signature, and serializable replay specification describe the fit.{p_end}

{pstd}e(wct_projection) stores dated OLS projection coefficients for each
original source variable (columns), including all initial/lag-support dates.
Rows are wave-major: intercept, then the expanded baseline dictionary.
e(wct_support_firstdate) and e(wct_support_waves) identify these dates;
e(wct_sources) and e(wct_dictionary) identify the columns and baseline order.
These projections are not the full model's final structural CT loadings.{p_end}

{pstd}e(wct_full_fits) is zero on the WCT route and one for explicit fits.
Stage runtimes are recorded in seconds with one-second clock resolution.
e(f) is the mean-moment quadratic criterion; e(wct_native_f) retains the native
criterion for one- and two-step normalization checks.{p_end}

{p 8 12 2}{cmd:estat hausman} {it:stored_estimates} [{cmd:(}{it:structural_coefficients}{cmd:)}] [{cmd:, nonested}]{p_end}
{pstd}Tests equality of selected structural probability limits using the
paired unit contributions and their cross covariance. Both fits must have
the same units, FD dates, number of steps and covariance convention. The
default compares all structural coefficients. No efficiency-difference
covariance or nesting restriction is assumed; nonested is accepted for
familiar syntax and does not change the calculation. A singular or nearly
degenerate difference covariance is rejected. The no-CT loading null is a
different hypothesis. Comparing identical WCT/explicit specifications is
a numerical equivalence check, not a valid nondegenerate Hausman test.{p_end}

{pstd}Source data must remain unchanged for reconstruction after estimates
store/restore or save/use; row order may change. The command uses the saved
panel IDs and original-variable specification. Saved 0.4.0 explicit fits
reconstruct with difference instruments. A level-mode pair requires both
estimates to use explicit level instruments.
{cmd:e(wct_structural_if)} stores one structural influence row per panel when
the number of panels fits in a Stata matrix. Matched linear IGMM also stores
{cmd:e(wct_matched_state)} and {cmd:e(wct_gamma_recovered)}. These support
postestimation after {cmd:estimates save} and {cmd:estimates use}.{p_end}

{title:Recovering loadings and predicting CT components}

{phang}{cmd:estat ctloadings} [{cmd:, differences projection}]{p_end}
{pstd}Reports one row per modeled level date, with the intercept followed by
the expanded terms. {cmd:differences} reports adjacent changes labeled by
the later date. Returns {cmd:r(loadings)}, {cmd:r(dates)}, {cmd:r(dictionary)},
{cmd:r(method)} and {cmd:r(normalization)}. For explicit fits the path uses
the estimated CT coefficients and their original normalization. Matched
linear AB WCT recovers the joint difference-CT path, with the first modeled
loading set to zero. Ordinary projected fits use the projected outcome
loading minus the fitted structural slopes times the regressor loadings.
This projection path includes the common component. On any WCT fit,
{cmd:projection} selects that path explicitly.{p_end}

{pstd}Stata may display a factor column with the {cmd:bn.} marker.
Long interactions use {cmd:ct_term_}{it:j} when the matrix name would
exceed 32 characters. The {it:j}th term of {cmd:r(dictionary)} gives the
original label, counting from one after the intercept.{p_end}

{phang}{cmd:predict} {it:type newvar} {ifin}{cmd:, wct}{p_end}
{pstd}Returns the outcome residualized on the dated baseline dictionary.
This default prediction covers the original support, including initial
observations needed to construct lags.{p_end}

{phang}{cmd:predict} {it:type newvar} {ifin}{cmd:, ct} [{cmd:projection}]{p_end}
{pstd}Returns the inner product of the baseline row and the loading path
from {cmd:estat ctloadings}, including the dated intercept, on modeled
level dates. Both predictions use the original saved panel sample.
Observations outside the relevant support or the specified subset receive
missing values. Existing variables are preserved.{p_end}

{title:Examples}
{pstd}After the example's {cmd:setup} step, use a common instrument list:{p_end}

{phang2}{cmd:local iv gmmiv(y, lagrange(2 2)) gmmiv(x, lagrange(1 1))}{p_end}

{pstd}Linear AB with matched WCT and corrected iterated inference:{p_end}
{phang2}{cmd:xtdpdgmmwct y L.y x, `iv' cte(baseline) igmm vce(robust, dc)}{p_end}
{phang2}{cmd:estimates store withct}{p_end}

{pstd}Explicit CT comparison and projected weight update:{p_end}
{phang2}{cmd:xtdpdgmmwct y L.y x, `iv' cte(baseline, explicit) igmm vce(robust, dc)}{p_end}
{phang2}{cmd:xtdpdgmmwct y L.y x, `iv' cte(baseline) igmm wctupdate(projected) vce(robust, dc)}{p_end}

{pstd}Same-route test of persistence with and without baseline trends:{p_end}
{phang2}{cmd:xtdpdgmmwct y L.y x, `iv' teffects igmm vce(robust, dc)}{p_end}
{phang2}{cmd:estat hausman withct (L.y)}{p_end}

{pstd}AB with terminal AS moments:{p_end}
{phang2}{cmd:xtdpdgmmwct y L.y x, `iv' cte(baseline) nl(noserial, weight(0)) twostep vce(robust, dc)}{p_end}

{pstd}Mixed baseline characteristics, partial tests and recovery:{p_end}
{phang2}{cmd:generate byte region = 1 + mod(id-1, 3)}{p_end}
{phang2}{cmd:xtdpdgmmwct y L.y x, `iv' cte(i.region c.baseline) twostep vce(robust, dc)}{p_end}
{phang2}{cmd:estat ctmap}{p_end}
{phang2}{cmd:estat ctwald, terms(i.region)}{p_end}
{phang2}{cmd:estat ctdistance, terms(c.baseline)}{p_end}
{phang2}{cmd:estat ctloadings, differences}{p_end}
{phang2}{cmd:predict double y_wct, wct}{p_end}
{phang2}{cmd:predict double ct_component, ct}{p_end}

{title:References}
{pstd}Arellano, M., and S. Bond (1991). Some tests of specification for panel
data: Monte Carlo evidence and an application to employment equations.
{it:Review of Economic Studies} 58, 277–297.
{browse "https://doi.org/10.2307/2297968":Article}.{p_end}

{pstd}Ahn, S. C., and P. Schmidt (1995). Efficient estimation of models for
dynamic panel data. {it:Journal of Econometrics} 68, 5–27.
{browse "https://doi.org/10.1016/0304-4076(94)01641-C":Article}.{p_end}

{pstd}Windmeijer, F. (2005). A finite sample correction for the variance of
linear efficient two-step GMM estimators. {it:Journal of Econometrics} 126, 25–51.
{browse "https://doi.org/10.1016/j.jeconom.2004.02.005":Article}.{p_end}

{pstd}Hwang, J., B. Kang, and S. Lee (2022). A doubly corrected robust variance
estimator for linear GMM. {it:Journal of Econometrics} 229, 276–298.
{browse "https://doi.org/10.1016/j.jeconom.2020.09.010":Article}.{p_end}

{pstd}Hansen, B. E., and S. Lee (2021). Inference for iterated GMM under
misspecification. {it:Econometrica} 89, 1419–1447.
{browse "https://doi.org/10.3982/ECTA16274":Article}.{p_end}

{pstd}Kripfganz, S. (2019). Generalized method of moments estimation of linear
dynamic panel data models. {browse "https://www.stata.com/meeting/uk19/slides/uk19_kripfganz.pdf":London Stata Conference slides for xtdpdgmm}.{p_end}

{pstd}Correia, S. (2017). Linear models with high-dimensional fixed effects:
An efficient and feasible estimator. {browse "https://www.scorreia.com/software/reghdfe/cite.html":reghdfe citation and working paper}.{p_end}

{pstd}Weesie, J. (1999). Seemingly unrelated estimation and the cluster-adjusted sandwich estimator.
{it:Stata Technical Bulletin} 52, 34–47. {browse "https://www.stata.com/products/stb/journals/stb52.pdf":Bulletin}.{p_end}
