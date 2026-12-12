*! xtdpdgmmwct paired panel inference 03dec2026
program define xtdpdgmmwct_post, rclass
    version 18.0
    gettoken subcommand rest : 0, parse(" ,")
    if inlist("`subcommand'","ctwald","ctdistance","overid","ctmap","ctloadings") {
        if "`e(cmd)'"!="xtdpdgmmwct" error 301
        xtwct_`subcommand' `rest'
        return add
        exit
    }
    if !inlist("`subcommand'","haus","hausm","hausma","hausman") {
        display as error "Available: estat ctwald, estat ctdistance, estat overid, estat ctmap, estat ctloadings and estat hausman."
        exit 198
    }
    _xtwct_hausman `rest'
    return add
end

program define _xtwct_hausman, rclass
    version 18.0
    if "`e(cmd)'"!="xtdpdgmmwct" error 301
    quietly xtdpdgmmwct _initialize
    syntax anything(name=spec) [, noNEsted]
    gettoken other terms : spec, match(paren) bind
    gettoken terms leftover : terms, match(paren) bind
    if `"`leftover'"'!="" error 198
    if "`terms'"=="" local terms "`e(wct_structural)'"
    preserve
    quietly xtset `e(ivar)' `e(tvar)'
    capture tsunab terms : `terms'
    local termrc=_rc
    restore
    if `termrc' exit `termrc'
    tempname active pR pU idsR idsU bR bU VR VU C joint delta VD H
    estimates store `active'
    local preserved=0
    capture noisily {
        local side=0
        foreach model in `other' `active' {
            local ++side
            quietly estimates restore `model'
            if "`e(cmd)'"!="xtdpdgmmwct" error 322
            local structural "`e(wct_structural)'"
            local absent : list terms - structural
            if "`absent'"!="" {
                display as error "Selected structural coefficients absent: `absent'"
                error 111
            }
            local positions
            tempname selectedb expectedb expectedb1
            matrix `expectedb'=e(b)
            matrix `expectedb1'=e(wct_b1)
            foreach term of local terms {
                local pos : list posof "`term'" in structural
                local positions "`positions' `pos'"
                matrix `selectedb'=(nullmat(`selectedb'),_b[`term'])
            }
            local family`side' "`e(wct_moment_family)'"
            local route`side' "`e(wct_route_kind)'"
            local ctspec`side' "`e(wct_ct_spec)'"
            local legacy
            if "`ctspec`side''"=="" & ///
                regexm("`e(wct_version)'","^0\.[1-4]\.[0-9]+($|-)") local legacy "_legacyct"
            local correction`side' "`e(wct_correction)'"
            local stages`side'=e(wct_steps)
            local idlist`side' "`e(wct_ids)'"
            local firsteq`side'=e(wct_firsteq)
            local lastdate`side'=e(wct_lastdate)
            local signature "`e(wct_signature)'"
            local replay `"`e(wct_replay)'"'
            local panel "`e(ivar)'"
            local date "`e(tvar)'"
            mata: st_local("storedrows", strofreal(rows(st_matrix("e(wct_structural_if)"))))
            if `storedrows'>0 {
                quietly xtwct_postdata
                mata: xtwct_pd.phi=st_matrix("e(wct_structural_if)")
                mata: assert(rows(xtwct_pd.phi)==xtwct_pd.n & cols(xtwct_pd.phi)==xtwct_pd.p)
                mata: assert(mreldif(quadcross(xtwct_pd.phi,xtwct_pd.phi)/xtwct_pd.n^2, ///
                    st_matrix("e(V)")[1..xtwct_pd.p,1..xtwct_pd.p])<1e-8)
                if `side'==1 {
                    matrix `bR'=`selectedb'
                    mata: `pR'=xtwct_pd.phi[,strtoreal(tokens("`positions'"))]
                }
                else {
                    matrix `bU'=`selectedb'
                    mata: `pU'=xtwct_pd.phi[,strtoreal(tokens("`positions'"))]
                }
                continue
            }
            preserve
            local preserved=1
            tempvar keep originalrow
            quietly generate byte `keep'=0
            mata: st_store(.,"`keep'",xtwct_members(st_data(.,"`panel'"),strtoreal(tokens(st_local("idlist`side'")))))
            quietly keep if `keep'
            quietly xtset `panel' `date'
            quietly generate long `originalrow'=_n
            quietly xtdpdgmmwct _reconstruct `replay' _obs(`originalrow') `legacy'
            if "`ctspec`side''"=="" local ctspec`side' "`e(wct_ct_spec)'"
            if "`ctspec`side''"!="`e(wct_ct_spec)'" error 459
            if "`e(wct_signature)'"!="`signature'" {
                display as error "Required data or complete-panel support changed since estimation."
                error 459
            }
            if inlist("`family`side''","AB_AS","AB_BB","AB_BB_AS","AB_LEVEL","AB_LEVEL_AS") | "`ctspec`side''"=="explicit_level" {
                mata: assert(max(abs(st_matrix("`expectedb'")'-xtwas_last.b):/(1:+abs(xtwas_last.b)))<=1e-8)
                mata: assert(max(abs(st_matrix("`expectedb1'")'-xtwas_last.b1[1..cols(st_matrix("`expectedb1'"))]):/(1:+abs(st_matrix("`expectedb1'")')))<=1e-8)
                local score "xtwas_last.phi"
                if "`correction`side''"=="w" local score "xtwas_last.phi_w_generated"
                if "`correction`side''"=="robust" local score "xtwas_last.phi_robust"
                if "`correction`side''"=="uncorrected" local score "xtwas_last.phi_conventional"
            }
            else if "`family`side''"=="AB" & "`e(wct_algorithm)'"=="igmm" {
                mata: assert(max(abs(st_matrix("`expectedb'")'-xtwli_last.b):/(1:+abs(xtwli_last.b)))<=1e-8)
                mata: assert(max(abs(st_matrix("`expectedb1'")'-xtwli_last.b1):/(1:+abs(xtwli_last.b1)))<=1e-8)
                local score "xtwli_last.phi"
            }
            else {
                local score "xtwct_last.phi"
                mata: xtwct_check_stages("`expectedb'","`expectedb1'")
            }
            if `side'==1 {
                matrix `bR'=`selectedb'
                mata: `pR'=`score'[,strtoreal(tokens("`positions'"))]
            }
            else {
                matrix `bU'=`selectedb'
                mata: `pU'=`score'[,strtoreal(tokens("`positions'"))]
            }
            restore
            local preserved=0
        }
        if "`family1'"!="`family2'" | "`route1'"!="`route2'" | ///
            ("`ctspec1'"!="`ctspec2'" & (inlist("explicit_level","`ctspec1'","`ctspec2'") | ///
            inlist("`family1'","AB_BB","AB_BB_AS","AB_LEVEL","AB_LEVEL_AS"))) {
            display as error "Paired models must use the same moment family and estimator route."
            error 459
        }
        if "`correction1'"!="`correction2'" | `stages1'!=`stages2' {
            display as error "Paired models must use the same correction and number of steps."
            error 459
        }
        if "`idlist1'"!="`idlist2'" | `firsteq1'!=`firsteq2' | `lastdate1'!=`lastdate2' {
            display as error "Paired models must use identical units and equation dates."
            error 459
        }
        mata: xtwct_pair(`pR',`pU',st_matrix("`bR'"),st_matrix("`bU'"), ///
            "`VR'","`VU'","`C'","`joint'","`delta'","`VD'","`H'")
    }
    local rc=_rc
    if `preserved' restore
    quietly estimates restore `active'
    quietly estimates drop `active'
    capture mata: mata drop `pR' `pU'
    if `rc' exit `rc'
    local df : word count `terms'
    matrix colnames `delta'=`terms'
    matrix colnames `VD'=`terms'
    matrix rownames `VD'=`terms'
    return scalar chi2=`H'[1,1]
    return scalar df=`df'
    return scalar p=chi2tail(`df',`H'[1,1])
    return local correction "`correction1'"
    return local null "Selected structural probability limits are equal"
    return matrix b_R=`bR'
    return matrix b_U=`bU'
    return matrix V_R=`VR'
    return matrix V_U=`VU'
    return matrix C_RU=`C'
    return matrix V_joint=`joint'
    return matrix delta=`delta'
    return matrix V_delta=`VD'
    if inlist("`family1'","AB_BB","AB_BB_AS","AB_LEVEL","AB_LEVEL_AS") display as text "Hausman-type test with paired `route1' system-GMM `correction1' contributions"
    else if "`family1'"=="AB_AS" display as text "Hausman-type test with paired `route1' AB+AS `correction1' contributions"
    else if "`family1'"=="AB" display as text "Hausman-type test with paired `route1' IGMM `correction1' contributions"
    else display as text "Hausman-type test with paired full-`correction1' contributions" 
    display as text "H0: selected structural probability limits are equal"
    display as text "chi2(`df') = " as result %12.9f `H'[1,1] ///
        as text "   p = " as result %10.7f chi2tail(`df',`H'[1,1])
end
