*! Common-efficient-weight restriction test for dated covariate loadings
program define xtwct_ctdistance, rclass
    version 18
    syntax [, LEVEL DIFFerence *]
    // Once the route options are removed, a supplied terms() must be nonempty.
    if strtrim(`"`options'"')!="" {
        local 0 `", `options'"'
        syntax , TERMS(string asis)
        if strtrim(`"`terms'"')=="" error 198
    }
    if "`e(cmd)'"!="xtdpdgmmwct" error 301
    if e(wct_d)<=1 {
        display as error "The time-only specification has no nonconstant CT loading to test."
        exit 498
    }
    if "`level'"!="" & "`difference'"!="" error 198
    local ct_request=cond("`level'"!="","level",cond("`difference'"!="","difference",""))
    if "`ct_request'"!="" {
        if "`e(wct_ct_spec)'"=="" {
            display as error "The saved fit predates explicit CT equation metadata. Use its default normalized distance or refit to select an equation."
            exit 198
        }
        if "`e(wct_ct_spec)'"=="explicit_level" & "`ct_request'"!="level" error 198
        if "`e(wct_ct_spec)'"=="explicit_difference" & "`ct_request'"!="difference" error 198
        if "`e(wct_ct_spec)'"=="wct" & "`ct_request'"=="difference" & ///
            e(wct_m_level)>0 & e(wct_m_level)<. {
            display as error "Normalized difference CT changes the BB level residual. Fit explicit difference CT to test that specification."
            exit 198
        }
    }
    quietly xtwct_terms, terms(`terms')
    local indices "`r(indices)'"
    local selected "`r(terms)'"
    quietly xtwct_postdata
    capture mata: assert(xtwct_dist_version()==3)
    if _rc {
        quietly findfile xtwct_ctdistance.mata
        quietly do "`r(fn)'"
    }
    tempname summary unrestricted restricted
    mata: xtwct_dist_run("`summary'", "`unrestricted'", "`restricted'", strtoreal(tokens(st_local("indices")))')
    local names "`e(wct_structural)'"
    local first=cond("`ct_system'"=="explicit level CT",1,2)
    local T=e(wct_h)+1
    forvalues t=`first'/`T' {
        local names "`names' eq`t'_cons"
        forvalues j=1/`=e(wct_d)-1' {
            local names "`names' eq`t'_ct`j'"
        }
    }
    matrix colnames `unrestricted'=`names'
    matrix colnames `restricted'=`names'
    return scalar chi2 = `summary'[1,1]
    return scalar df = `summary'[1,2]
    return scalar p = chi2tail(`summary'[1,2],`summary'[1,1])
    return scalar J_U = `summary'[1,3]
    return scalar J_R = `summary'[1,4]
    return scalar N_g = e(N_g)
    return scalar moments = `summary'[1,5]
    return scalar df_U = `summary'[1,5]-colsof(`unrestricted')
    return scalar df_R = `summary'[1,5]-colsof(`unrestricted')+`summary'[1,2]
    return scalar outer_U = `summary'[1,6]
    return scalar outer_R = `summary'[1,7]
    return scalar reused_U = `summary'[1,8]
    return scalar reused_loadings_U = `summary'[1,9]
    return scalar full_fits = 0
    return local weight_source "`weight_source'"
    return local ct_system "`ct_system'"
    return local indices "`indices'"
    return local terms "`selected'"
    return local null "Equality over dates of selected baseline loadings"
    return matrix b_U = `unrestricted'
    return matrix b_R = `restricted'
    display as text "CT distance, common efficient weight (`ct_system')"
    display as text "H0: selected baseline loadings are equal across dates"
    display as text "Tested terms: " as result "`selected'"
    display as text "J unrestricted = " as result %11.6f `summary'[1,3] as text "   J restricted = " as result %11.6f `summary'[1,4]
    display as text "chi2(" `summary'[1,2] ") = " as result %11.6f `summary'[1,1] as text "   p = " as result %9.6f chi2tail(`summary'[1,2],`summary'[1,1])
end
