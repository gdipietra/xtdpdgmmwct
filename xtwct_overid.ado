*! xtdpdgmmwct route-specific overidentification tests
program define xtwct_overid, rclass
    version 18.0
    if "`e(cmd)'"!="xtdpdgmmwct" error 301
    syntax [, noRECovered]
    quietly xtwct_postdata
    capture mata: assert(xtwoi_version()=="1.1.0")
    if _rc {
        quietly findfile xtwct_overid.mata
        quietly do "`r(fn)'"
    }
    local jrecrow 0
    local jlevelrow 0
    tempname table
    mata: xtwoi_report("`table'", "`recovered'"=="")
    matrix colnames `table'=df J p J_updated p_updated J_robust p_robust updated_ok
    matrix rownames `table'=`jrnames'
    display as text "Hansen overidentification statistics, panel moments"
    tempname shown
    if e(wct_steps)==1 matrix `shown'=`table'[1...,1..7]
    else matrix `shown'=`table'[1...,1..5]
    matlist `shown', format(%11.5g) border(rows) rowtitle(Route)
    if e(wct_steps)==1 display as text "One-step: J_robust projects the rebuilt quadratic off the estimated parameter directions."
    if e(wct_steps)==1 display as text "The two unprojected quadratics are descriptive with an unadjusted one-step weight."
    if `table'[1,8]==0 display as text "Rebuilt score covariance is rank deficient; its statistic is unavailable."
    if `jrecrow' | `jlevelrow' display as text "Matched rows use recovered dated CT loadings at the reported structural estimate."
    if `jrecrow' {
        if `table'[`jrecrow',8]==0 display as text "The recovered difference-CT statistic is unavailable."
    }
    if `jlevelrow' {
        if `table'[`jlevelrow',8]==0 display as text "The recovered level-CT statistic is unavailable."
    }
    if `table'[1,1]==0 display as text "Exactly identified model: no overidentifying restrictions."
    return scalar full_fits=0
    return scalar df_J=`table'[1,1]
    return scalar chi2_J=`table'[1,2]
    return scalar p_J=`table'[1,3]
    return scalar chi2_J_u=`table'[1,4]
    return scalar p_J_u=`table'[1,5]
    return scalar chi2_J_robust=`table'[1,6]
    return scalar p_J_robust=`table'[1,7]
    if `jrecrow' {
        return scalar chi2_J_recovered=`table'[`jrecrow',2]
        return scalar chi2_J_u_recovered=`table'[`jrecrow',4]
        return scalar p_J_u_recovered=`table'[`jrecrow',5]
    }
    if `jlevelrow' {
        return scalar chi2_J_level_recovered=`table'[`jlevelrow',2]
        return scalar chi2_J_u_level_recovered=`table'[`jlevelrow',4]
        return scalar p_J_u_level_recovered=`table'[`jlevelrow',5]
    }
    return local route "`jroute'"
    return matrix J=`table'
end
