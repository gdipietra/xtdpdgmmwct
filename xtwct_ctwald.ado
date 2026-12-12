*! CT loading constancy Wald test, balanced-panel xtdpdgmmwct
program define xtwct_ctwald, rclass
    version 18.0
    if "`e(cmd)'"!="xtdpdgmmwct" error 301
    syntax [, PROJection *]
    // Once the route options are removed, a supplied terms() must be nonempty.
    if strtrim(`"`options'"')!="" {
        local 0 `", `options'"'
        syntax , TERMS(string asis)
        if strtrim(`"`terms'"')=="" error 198
    }
    local d=e(wct_d)
    if `d'<=1 {
        display as error "A time-only dictionary has no nonconstant CT loadings to test."
        exit 498
    }
    local h=e(wct_h)
    quietly xtwct_terms, terms(`terms')
    local indices "`r(indices)'"
    local selected "`r(terms)'"
    local nterms : word count `indices'
    local corr "`e(wct_correction)'"
    local maxrank=e(N_g)-inlist("`corr'","robust","dc")
    if `h'*`nterms'>`maxrank' {
        display as error "CT restrictions exceed the available panel contribution rank (`maxrank')."
        exit 498
    }
    local structural "`e(wct_structural)'"
    local p : word count `structural'
    local ct "`e(wct_ct_spec)'"
    if "`ct'"=="" {
        local ct=cond(strpos("`e(wct_route)'","explicit")>0,"explicit_difference","wct")
    }
    local family "`e(wct_moment_family)'"
    local dictionary "`e(wct_dictionary)'"
    quietly xtdpdgmmwct _initialize
    capture mata: assert(xtwli_version()=="1.0.0")
    if _rc {
        quietly findfile xtwct_linear_igmm.mata
        quietly do "`r(fn)'"
    }
    capture mata: assert(xtwct_cw_version()=="1.2.0")
    if _rc {
        quietly findfile xtwct_ctwald.mata
        quietly do "`r(fn)'"
    }
    tempname contrast V H
    if "`ct'"!="wct" {
        if "`projection'"!="" {
            display as error "The projection option applies to WCT estimates."
            exit 198
        }
        local level=("`ct'"=="explicit_level")
        local method "joint_explicit"
        mata: xtwct_cw_explicit(`p',`d',`h',`level',strtoreal(tokens(st_local("indices")))' :+ 1, ///
                                "`contrast'","`V'","`H'")
    }
    else {
        local matched=(inlist("`family'","","AB") & "`e(wct_update)'"!="projected")
        local joint=(`matched' & "`projection'"=="" & e(wct_steps)!=1)
        if `joint' & e(wct_m)+`h'*`d'>e(N_g) {
            display as error "The unrestricted joint score covariance is singular: more moments than panels."
            display as error "Use estat ctwald, projection to test the dated projection contrasts when estimable."
            exit 498
        }
        quietly xtwct_postdata
        if `joint' {
            local method "joint_recovered"
            mata: xtwct_cw_matched(xtwct_pd.K,xtwct_pd.y,xtwct_pd.X,xtwct_pd.yp,xtwct_pd.Xp,xtwct_pd.Zp,xtwct_pd.Pi, ///
                                   st_numscalar("e(wct_steps)"),"`corr'",strtoreal(tokens(st_local("indices")))' :+ 1, ///
                                   "`contrast'","`V'","`H'")
        }
        else {
            local method "dated_projection"
            * At the affine first step the joint nuisance tilt is zero and
            * the robust coefficient influence equals the dated OLS functional.
            if `matched' & "`projection'"=="" local method "joint_recovered"
            quietly xtwct_postphi
            mata: xtwct_cw_projection(xtwct_pd.K,xtwct_pd.Pi,xtwct_pd.yp,xtwct_pd.Xp,xtwct_pd.phi, ///
                                      strtoreal(tokens(st_local("indices")))' :+ 1,"`contrast'","`V'","`H'")
        }
    }
    local names
    forvalues j=1/`h' {
        foreach k of local indices {
            local names "`names' t`j'_c`k'"
        }
    }
    matrix colnames `contrast'=`names'
    matrix colnames `V'=`names'
    matrix rownames `V'=`names'
    local df=`h'*`nterms'
    return scalar chi2=`H'
    return scalar df=`df'
    return scalar p=chi2tail(`df',`H')
    return scalar full_fits=0
    return scalar first_level=e(wct_firstlevel)
    return scalar last_level=e(wct_lastdate)
    return local method "`method'"
    return local correction "`corr'"
    return local dictionary "`dictionary'"
    return local indices "`indices'"
    return local terms "`selected'"
    return local null "Selected baseline loadings are equal across modeled level dates"
    return matrix h=`contrast'
    return matrix V_h=`V'
    display as text "Wald test of constant CT loadings (`method', `corr')"
    display as text "Tested terms: " as result "`selected'"
    display as text "chi2(`df') = " as result %12.6f `H' ///
        as text "   p = " as result %9.6f chi2tail(`df',`H')
end
