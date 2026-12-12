*! Aligned WCT outcomes and dated CT contributions, xtdpdgmmwct 0.7.0
program define xtdpdgmmwct_p
    version 18.0
    if "`e(cmd)'"!="xtdpdgmmwct" error 301
    syntax newvarname [if] [in] [, WCT CT PROJection]
    if "`ct'"!="" & "`wct'"!="" {
        display as error "Choose one prediction, wct or ct."
        exit 198
    }
    if "`projection'"!="" & "`ct'"=="" {
        display as error "Specify ct with projection to predict the dated projection component."
        exit 198
    }
    if substr("`typlist'",1,3)=="str" error 109
    marksample touse, novarlist
    tempvar values
    quietly generate double `values'=.
    if "`ct'"!="" {
        quietly xtwct_ctloadings, `projection'
        tempname loadings
        matrix `loadings'=r(loadings)
        local label "Dated CT contribution, `r(method)'"
    }
    else {
        quietly xtwct_ctloadings _prepare
        local label "WCT residualized outcome, `e(depvar)'"
    }
    mata: xtwctl_predict("`values'","`touse'","`loadings'")
    quietly generate `typlist' `varlist'=`values'
    label variable `varlist' "`label'"
end
