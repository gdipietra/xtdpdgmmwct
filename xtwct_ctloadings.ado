*! Dated CT coefficients, xtdpdgmmwct 0.7.0
program define xtwct_ctloadings, rclass
    version 18.0
    if "`e(cmd)'"!="xtdpdgmmwct" error 301
    if "`0'"=="_prepare" {
        _xtwctl_prepare
        exit
    }
    syntax [, DIFFerences PROJection]
    local spec "`e(wct_ct_spec)'"
    if "`spec'"=="" local spec=cond(strpos(lower("`e(wct_route)'"),"explicit"),"explicit_difference","wct")
    if "`projection'"!="" & "`spec'"!="wct" {
        display as error "The projection option applies to WCT estimates."
        exit 198
    }
    local method "joint_explicit"
    if "`spec'"=="wct" {
        local method "dated_projection"
        if "`projection'"=="" & inlist("`e(wct_moment_family)'","","AB") & ///
            "`e(wct_update)'"!="projected" local method "joint_recovered"
    }
    local level=("`spec'"=="explicit_level")
    local diff=("`differences'"!="")
    local title=cond(`diff',"Adjacent changes in CT loadings","Dated CT loadings")
    local normalization "first modeled level loading set to zero"
    if `level' local normalization "all modeled level loadings free"
    if "`method'"=="dated_projection" local normalization "dated linear projections including the common component"
    quietly _xtwctl_prepare
    tempname path dates
    mata: xtwctl_table("`path'","`dates'","`method'",`level',`diff')
    matrix colnames `dates'=date
    display as text "`title' (`method')"
    display as text "Normalization: `normalization'"
    matlist `path', format(%12.6g) border(rows) rowtitle(Date)
    return local method "`method'"
    return local normalization "`normalization'"
    return local dictionary "`e(wct_dictionary)'"
    return scalar first_level=e(wct_firstlevel)
    return scalar last_level=e(wct_lastdate)
    return scalar differences=`diff'
    return scalar full_fits=0
    return matrix loadings=`path'
    return matrix dates=`dates'
end

program define _xtwctl_prepare
    version 18.0
    quietly xtwct_postdata
    capture mata: assert(xtwoi_version()=="1.1.0")
    if _rc {
        quietly findfile xtwct_overid.mata
        quietly do "`r(fn)'"
    }
    capture mata: assert(xtwctl_version()==1)
    if _rc {
        quietly findfile xtwct_ctloadings.mata
        quietly do "`r(fn)'"
    }
end
