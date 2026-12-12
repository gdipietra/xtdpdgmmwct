* Synthetic balanced panel for xtdpdgmmwct 0.7.0.
* This example replaces the data in memory. Save your work before running it.
* Run with the argument setup to generate only the panel used in the help.
version 18.0
args mode
clear
set rng mt64
set seed 20261211

quietly {
    set obs 300
    generate long id = _n
    generate double baseline = rnormal()
    generate double effect = 0.4 * baseline + rnormal()
    expand 6
    bysort id: generate int t = _n - 1
    xtset id t

    generate double x_innovation = rnormal()
    generate double y_innovation = rnormal()
    generate double x = 0.6 * baseline + x_innovation if t == 0
    generate double y = effect + y_innovation if t == 0
    forvalues date = 1/5 {
        replace x = 0.65 * L.x + 0.15 * baseline + x_innovation if t == `date'
        replace y = 0.42 * L.y + 0.55 * x + 0.16 * t * baseline + effect + y_innovation if t == `date'
    }
    keep id t baseline y x
}

if "`mode'" == "setup" exit

* 1. Linear AB. The default matched update fixes the dated projections.
local instruments gmmiv(y, lagrange(2 2)) gmmiv(x, lagrange(1 1))
xtdpdgmmwct y L.y x, `instruments' cte(baseline) igmm vce(robust, dc)
assert "`e(wct_update)'" == "matched" & "`e(wct_correction)'" == "dc"
matrix list e(wct_igmm_diagnostics)
assert e(wct_realized_stages) >= 2 & e(wct_realized_stages) < .
estimates store withct
tempname matchedb matchedV
matrix `matchedb' = e(b)
matrix `matchedV' = e(V)

* 2. Explicit dated CT. Verify equality for the structural coefficients and V.
xtdpdgmmwct y L.y x, `instruments' cte(baseline, explicit diff) igmm vce(robust, dc)
assert "`e(wct_update)'" == "explicit"
mata: assert(max(abs(st_matrix("e(b)")[1,1..2] - st_matrix("`matchedb'"))) < 1e-8)
mata: assert(max(abs(st_matrix("e(V)")[1..2,1..2] - st_matrix("`matchedV'"))) < 1e-8)
display as text "Matched WCT and explicit CT structural coefficients and covariance agree."

* 3. Ordinary projected update. Keep the same moments and correction.
xtdpdgmmwct y L.y x, `instruments' cte(baseline) igmm wctupdate(projected) vce(robust, dc)
assert "`e(wct_update)'" == "projected" & "`e(wct_correction)'" == "dc"
assert e(wct_realized_stages) >= 2 & e(wct_realized_stages) < .
matrix list e(wct_igmm_diagnostics)

* 4. Paired test of persistence with and without baseline trends.
xtdpdgmmwct y L.y x, `instruments' teffects igmm vce(robust, dc)
estat hausman withct (L.y)
assert r(df) == 1 & inrange(r(p), 0, 1) & r(chi2) >= 0 & r(chi2) < .
matrix list r(V_joint)

* 5. AB plus terminal Ahn-Schmidt moments uses its own nonlinear update.
xtdpdgmmwct y L.y x, `instruments' cte(baseline) nl(noserial, weight(0)) twostep vce(robust, dc)
assert "`e(wct_moment_family)'" == "AB_AS" & e(wct_m_nl) == 3
matrix list e(wct_as_diagnostics)

* 6. Free loadings in levels, including the first modeled wave.
xtdpdgmmwct y L.y x, `instruments' cte(baseline, explicit level) twostep vce(robust, dc)
assert "`e(wct_ct_spec)'" == "explicit_level" & e(wct_m_ct) == 10
assert e(wct_N_level) == 1500 & e(N) == 1200
display "First-date intercept " _b[time2] " and baseline loading " _b[ct2_1]

* 7. Add a lagged first difference for the level equation.
local bb gmmiv(y, lagrange(1 1) difference model(level))
xtdpdgmmwct y L.y x, `instruments' `bb' cte(baseline) twostep vce(cluster id, dc)
assert e(wct_m_ab)==8 & e(wct_m_level)==4 & e(wct_m_ct)==0
assert "`e(wct_moment_family)'"=="AB_BB"

* 8. Three groups, a common continuous slope and a free time intercept.
generate byte region = 1 + mod(id-1, 3)
xtdpdgmmwct y L.y x, `instruments' cte(i.region c.baseline) twostep vce(robust, dc)
estat ctmap
assert r(rank)==4 & r(condition)<.
estat ctwald
assert r(df)==12 & r(full_fits)==0 & inrange(r(p),0,1)
estat ctdistance
assert r(df)==12 & r(full_fits)==0 & inrange(r(p),0,1)
estat overid
assert r(df_J)==6 & r(chi2_J)<. & r(chi2_J_u)<.

* 9. Let the other baseline loadings vary freely while testing one block.
estat ctwald, terms(i.region)
assert r(df)==8 & r(full_fits)==0 & inrange(r(p),0,1)
estat ctdistance, terms(c.baseline)
assert r(df)==4 & r(full_fits)==0 & inrange(r(p),0,1)
estat ctloadings
assert rowsof(r(loadings))==5 & colsof(r(loadings))==4
assert "`r(method)'"=="joint_recovered" & r(full_fits)==0
estat ctloadings, differences
assert rowsof(r(loadings))==4 & r(differences)==1
estat ctloadings, projection
assert "`r(method)'"=="dated_projection" & r(full_fits)==0
predict double y_wct, wct
predict double ct_component, ct
assert y_wct<.
assert missing(ct_component) if t<1
assert ct_component<. if t>=1
assert abs(ct_component)<1e-8 if t==1

display as result "XTDPDGMMWCT_EXAMPLE_COMPLETE"
