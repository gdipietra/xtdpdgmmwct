*! Shared xtdpdgmmwct estimation, 12dec2026
program define xtdpdgmmwct_core, eclass
    version 18.0
    gettoken internal remaining : 0
    if "`internal'"=="_initialize" {
        _xtwct_load
        exit
    }
    if "`internal'"=="_reconstruct" {
        _xtwct_run `remaining' _rebuild
        exit
    }
    if "`internal'"=="_postdesign" {
        _xtwct_run `remaining' _onlydesign
        exit
    }
    if replay() {
        if "`e(cmd)'"!="xtdpdgmmwct" error 301
        _xtwct_display
        exit
    }
    local call `"`0'"'
    syntax anything(name=modelvars) [if] [in] [, *]
    tempvar requested
    marksample requested, novarlist
    tempname previous
    _estimates hold `previous', nullok
    tempvar originalrow posted_sample
    quietly generate long `originalrow'=_n
    quietly generate byte `posted_sample'=0
    preserve
    capture noisily {
        local panel : char _dta[_TSpanel]
        local date : char _dta[_TStvar]
        if "`panel'"=="" | "`date'"=="" error 459
        sort `panel' `date'
        _xtwct_run `modelvars' if `requested', `options' _obs(`originalrow')
    }
    local rc=_rc
    restore
    if `rc' {
        _estimates unhold `previous'
        exit `rc'
    }
    if inlist("`e(wct_moment_family)'","AB_AS","AB_BB","AB_BB_AS","AB_LEVEL","AB_LEVEL_AS") mata: xtwas_mark_sample("`posted_sample'")
    else mata: xtwct_mark_sample("`posted_sample'")
    ereturn repost, esample(`posted_sample')
    ereturn local cmdline `"xtdpdgmmwct `call'"'
    ereturn local wct_call `"`call'"'
    ereturn local cmd "xtdpdgmmwct"
    ereturn local predict "xtdpdgmmwct_p"
    ereturn local estat_cmd "xtdpdgmmwct_estat"
    _estimates drop `previous'
    _xtwct_display
end

program define _xtwct_display
    if e(wct_m_level)>0 & e(wct_m_level)<. {
        display as text "Balanced system GMM -- `e(wct_route)'"
        display as text "Structural FD instruments: " as result e(wct_m_ab) ///
            as text "   Structural level instruments: " as result e(wct_m_level) ///
            as text "   Terminal AS products: " as result e(wct_m_nl)
    }
    else if "`e(wct_moment_family)'"=="AB_AS" display as text "Balanced difference GMM with terminal AS products -- `e(wct_route)'"
    else display as text "Balanced linear difference GMM -- `e(wct_route)'" 
    display as text "Panel units: " as result e(N_g) as text "   FD dates: " as result e(wct_h) ///
        as text "   Baseline dimension: " as result e(wct_d)
    if "`e(wct_moment_family)'"=="AB_AS" | "`e(wct_algorithm)'"=="igmm" | ///
        (e(wct_m_level)>0 & e(wct_m_level)<.) {
        display as text "`e(wct_algorithm)' (`e(wct_realized_stages)' stages), `e(wct_inference_scope)'"
        if "`e(wct_ct_instrument_equation)'"!="" ///
            display as text "Dated CT instruments: `e(wct_ct_instrument_equation)' equations"
    }
    else display as text "Covariance: `e(wct_correction)'; `e(wct_steps)'-step; unit-panel normalization" 
    ereturn display
    if e(wct_m_ct)>0 & e(wct_m_ct)<. {
        display as text "Wave 1 corresponds to `e(tvar)' = " as result e(wct_support_firstdate)
        local j=0
        foreach term in `e(wct_dictionary)' {
            local ++j
            display as text "  ct<wave>_`j'    " as result "`term'"
        }
        display as text "Use {cmd:estat ctmap} for dated coefficient names."
    }
end

program define _xtwct_ctparse, rclass
    syntax [varlist(fv default=none)] [, EXPLICIT LEVEL DIFFerence]
    if "`level'`difference'"!="" & ("`explicit'"=="" | "`level'"!="" & "`difference'"!="") {
        display as error "Choose explicit level or explicit difference inside cteffects()."
        exit 198
    }
    return local variables "`varlist'"
    return local explicit "`explicit'"
    return local equation "`level'`difference'"
end

program define _xtwct_term, rclass
    args term role
    _ms_parse_parts `term'
    if "`r(type)'"!="variable" {
        display as error "Structural and instrument terms must be numeric variables or ordinary lags."
        error 198
    }
    local base "`r(name)'"
    local op "`r(ts_op)'"
    local diff=0
    if "`role'"=="instrument" & strpos("`op'","D") {
        if !regexm("`op'","^(L[0-9]*)?D$|^D(L[0-9]*)?$") error 198
        local op=subinstr("`op'","D","",1)
        local diff=1
    }
    local lag=0
    if "`op'"!="" {
        if !regexm("`op'","^L[0-9]*$") {
            display as error "Only ordinary lag operators are supported: `term'"
            error 198
        }
        local num=substr("`op'",2,.)
        local lag=cond("`num'"=="",1,real("`num'"))
    }
    confirm numeric variable `base'
    return local base "`base'"
    return scalar lag=`lag'
    return scalar difference=`diff'
end

program define _xtwct_group, rclass
    syntax varlist(numeric ts) [, Lagrange(numlist min=1 max=2 integer >=0 missing) ///
        Model(string) Difference noRESCale *]
    * Stata's special no-option syntax would alias both settings to one macro.
    * Parse the two overrides explicitly so the global default can be retained.
    local collapse
    local nocollapse
    foreach item of local options {
        local item=lower("`item'")
        if strlen("`item'")>=1 & substr("collapse",1,strlen("`item'"))=="`item'" local collapse collapse
        else if strlen("`item'")>=3 & substr("nocollapse",1,strlen("`item'"))=="`item'" local nocollapse nocollapse
        else error 198
    }
    if "`model'"!="" {
        local model=lower("`model'")
        if strpos("difference","`model'")==1 local model difference
        else if strpos("level","`model'")==1 local model level
        else error 198
    }
    if "`collapse'"!="" & "`nocollapse'"!="" error 198
    tsunab terms : `varlist'
    return local variables "`terms'"
    return local lagrange "`lagrange'"
    return local collapse "`collapse'"
    return local nocollapse "`nocollapse'"
    return local difference "`difference'"
    return local model "`model'"
end

program define _xtwct_initial_metric
    syntax [anything(name=metric)] [, Ratio(real 0)]
    local metric=lower(strtrim("`metric'"))
    if `ratio'!=0 | ("`metric'"!="" & (strlen("`metric'")<2 | strpos("unadjusted","`metric'")!=1)) {
        display as error "The supported initial metric is wmatrix(unadjusted, ratio(0))."
        exit 198
    }
end

program define _xtwct_as_options, rclass
    syntax anything(name=family), Weight(real) [*]
    local family=lower("`family'")
    if strlen("`family'")<5 | substr("noserial",1,strlen("`family'"))!="`family'" | `weight'!=0 {
        display as error "AB+AS requires nl(noserial, weight(0))."
        error 198
    }
    local override=lower(strtrim("`options'"))
    if strlen("`override'")>=1 & substr("collapse",1,strlen("`override'"))=="`override'" local override collapse
    if strlen("`override'")>=3 & substr("nocollapse",1,strlen("`override'"))=="`override'" local override nocollapse
    if !inlist("`override'", "", "collapse", "nocollapse") {
        display as error "Specify at most one of collapse or nocollapse inside nl()."
        error 198
    }
    return local override "`override'"
end

program define _xtwct_load
    capture which xtdpdgmm
    if _rc error 111
    capture which reghdfe
    if _rc error 111
    * Autoload the native dependency before defining wrapper Mata functions.
    capture quietly program list reghdfe
    if _rc {
        capture quietly reghdfe
        if !inlist(_rc,0,301) error _rc
    }
    capture mata: assert(xtwct_version()=="0.6.1")
    if _rc {
        quietly findfile xtdpdgmmwct_mata.mata
        quietly do "`r(fn)'"
    }
    capture mata: assert(xtwct_export_guard_version()==3)
    if _rc {
        quietly findfile xtdpdgmmwct_export_guard.mata
        quietly do "`r(fn)'"
    }
end

program define _xtwct_absorption, rclass
    args wave terms values
    // Classify the expanded, nonomitted columns. This works for grouped
    // varlists, changed base levels and independent blocks in any order.
    local candidates
    local blocks
    local j=0
    foreach term of local terms {
        local ++j
        local v : word `j' of `values'
        _ms_parse_parts `term'
        if "`r(type)'"=="factor" {
            local group "`r(name)'"
            local candidates : list candidates | group
            local i : list posof "`group'" in candidates
            local main`i' "`main`i'' `v'"
        }
        if "`r(type)'"!="interaction" continue
        local factors
        local continuous
        forvalues k=1/`r(k_names)' {
            if "`r(op`k')'"=="c" local continuous "`continuous' c.`r(name`k')'"
            else local factors "`factors' `r(name`k')'"
        }
        local nf : word count `factors'
        if !inlist(`nf',1,2) continue
        if `nf'==2 & "`continuous'"!="" continue
        local key : subinstr local continuous " " "#", all
        local g : word 1 of `factors'
        local h : word 2 of `factors'
        local product=substr("`key'",2,.)
        if wordcount("`continuous'")==1 local product=substr("`product'",3,.)
        local block "`g':`h':`product'"
        local blocks : list blocks | block
        local b : list posof "`block'" in blocks
        local group`b' "`g'"
        local second`b' "`h'"
        local product`b' "`product'"
        local cross`b' "`cross`b'' `v'"
    }

    // The expanded K has passed its rank check. With an intercept,
    // G-1 independent group indicators span the full categorical space.
    local groups
    local slopes "`values'"
    local i=0
    foreach group of local candidates {
        local ++i
        quietly fvexpand i.`group'
        local count`i'=wordcount("`r(varlist)'")-1
        if wordcount("`main`i''")!=`count`i'' continue
        local groups "`groups' `group'"
        local slopes : list slopes - main`i'
    }

    // A complete interaction with a continuous product supplies G-1
    // deviations plus the common slope. Two categorical effects require
    // (G-1)(H-1) deviations. Keep incomplete interactions as literal columns.
    local absorb
    local factorial
    local covered
    local b=0
    foreach block of local blocks {
        local ++b
        local g "`group`b''"
        local h "`second`b''"
        if !(`: list g in groups') continue
        local i : list posof "`g'" in candidates
        local n : word count `cross`b''
        if "`h'"!="" {
            if !(`: list h in groups') continue
            local j : list posof "`h'" in candidates
            if `n'!=`count`i''*`count`j'' continue
            local absorb "`absorb' `wave'#`g'#`h'"
            local factorial "`factorial' `g'#`h'"
            local covered "`covered' `g' `h'"
        }
        else {
            local product "`product`b''"
            local pos : list posof "`product'" in terms
            if !`pos' | `n'!=`count`i'' continue
            local v : word `pos' of `values'
            local bygroup`i' "`bygroup`i'' `v'"
            local slopes : list slopes - v
            local label=cond(strpos("`product'","#"),"`product'","c.`product'")
            local factorial "`factorial' `g'##`label'"
        }
        local slopes : list slopes - cross`b'
    }
    foreach g of local groups {
        local i : list posof "`g'" in candidates
        local x=strtrim("`bygroup`i''")
        if wordcount("`x'")>1 local x "(`x')"
        if "`x'"!="" local absorb "`absorb' `wave'#`g'##c.`x'"
        else if !(`: list g in covered') local absorb "`absorb' `wave'#`g'"
    }
    if "`absorb'"=="" local absorb "`wave'"
    foreach v of local slopes {
        local absorb "`absorb' `wave'#c.`v'"
    }
    return local absorb = strtrim("`absorb'")
    return local groups = strtrim("`groups'")
    return local factorial = strtrim("`factorial'")
    return scalar cellcache=(wordcount("`groups'")==1 & strtrim("`slopes'")=="" & "`factorial'"=="")
end

program define _xtwct_header, rclass
    args command
    quietly findfile `command'.ado
    tempname input
    file open `input' using "`r(fn)'", read text
    file read `input' header
    file close `input'
    return local header `"`header'"'
end

program define _xtwct_run, eclass
    version 18.0
    syntax varlist(numeric ts min=2) [if] [in], _OBS(varname) ///
        [CTEffects(string asis) TEffects Model(string) ONEstep TWOstep VCE(string asis) ///
         IGMM WCTUPdate(string) NL(string asis) IGMMITerate(integer 500) IGMMEPS(real 1e-10) ///
         Collapse CURtail(numlist max=1 integer >=0 missing) noCONStant noLEVEL noRESCale Wmatrix(string) _REBuild _LEGACYct ///
         _ONLYDesign _POSTPI(name) _POSTSIG(string) _POSTDICT(string asis) _POSTHASH(real -1) *]
    local started=clock("`c(current_date)' `c(current_time)'","DMYhms")
    if "`cteffects'`teffects'"=="" {
        display as error "Specify cteffects(baselines) or teffects for time-only WCT."
        error 198
    }
    if "`onestep'"!="" & "`twostep'"!="" error 198
    local steps=cond("`twostep'"=="",1,2)
    local model=lower("`model'")
    if "`model'"=="" | strpos("difference","`model'")==1 local model difference
    else if strpos("level","`model'")==1 local model level
    else error 198
    if "`model'"=="level" & "`level'"=="nolevel" error 198
    if "`wmatrix'"!="" _xtwct_initial_metric `wmatrix'
    quietly xtset
    local id "`r(panelvar)'"
    local time "`r(timevar)'"
    // The panel-cluster sandwich is the robust covariance on this balanced panel.
    local vcanonical=strtrim(`"`vce'"')
    gettoken vcmain vcsub : vcanonical, parse(",")
    gettoken vtype clvar : vcmain
    local cluster_requested=(strlen("`vtype'")>=2 & strpos("cluster",lower("`vtype'"))==1)
    if `cluster_requested' {
        if strtrim("`clvar'")!="`id'" {
            display as error "The clustering variable must be the xtset panel identifier."
            error 198
        }
        local vce "robust`vcsub'"
    }
    else if "`vtype'"!="" & strpos("robust",lower("`vtype'"))==1 & strtrim("`clvar'")=="" local vce "robust`vcsub'"
    local asmode=(`"`nl'"'!="")
    local linearig=("`igmm'"!="" & !`asmode')
    if `linearig' {
        if "`onestep'`twostep'"!="" error 198
        if "`wctupdate'"!="" & !inlist(lower("`wctupdate'"),"matched","projected") error 198
        if `igmmiterate'<2 | `igmmeps'<=0 | `igmmeps'>=1 error 198
        local update=cond("`wctupdate'"=="","matched",lower("`wctupdate'"))
        local steps=0
    }
    if `asmode' {
        _xtwct_as_options `nl'
        local ascollapsed=("`collapse'"!="")
        if "`r(override)'"!="" local ascollapsed=("`r(override)'"=="collapse")
        local asopt=cond(`ascollapsed'," collapse","")
        if ("`onestep'"!="") | ("`twostep'`igmm'"=="") | ("`twostep'"!="" & "`igmm'"!="") error 198
        if !inlist(lower(subinstr(`"`vce'"'," ","",.)),"robust,dc","robust,wc","robust,w") {
            display as error "Specify vce(robust, dc) or vce(robust, wc) for AB+AS."
            error 198
        }
        if `igmmiterate'<2 | `igmmeps'<=0 | `igmmeps'>=1 error 198
        if "`igmm'"!="" local steps=0
    }
    local vc=lower(strtrim(`"`vce'"'))
    local correction=cond(`steps'==1,"robust","w")
    if "`vc'"!="" {
        gettoken vctype vcopts : vc, parse(",")
        local vctype=strtrim("`vctype'")
        local vcopts=subinstr("`vcopts'",",","",1)
        local vcopts=strtrim("`vcopts'")
        if !inlist("`vctype'","robust","r") error 198
        if !inlist("`vcopts'","","wc","w","dc","nocorrection") error 198
        if `steps'==1 & !inlist("`vcopts'","","nocorrection") {
            display as error "w and dc require twostep or igmm."
            error 198
        }
        if `linearig' & "`vcopts'"=="nocorrection" error 198
        if "`vcopts'"=="dc" local correction "dc"
        if "`vcopts'"=="nocorrection" & `steps'==2 local correction "uncorrected"
    }
    quietly xtset
    local id "`r(panelvar)'"
    local time "`r(timevar)'"
    if "`id'"=="" | "`time'"=="" error 459
    if `r(tdelta)'!=1 {
        display as error "Version 0.1 requires consecutive unit-spaced dates."
        error 459
    }
    local baseline
    local explicit
    local ctspec wct
    if `"`cteffects'"'!="" {
        _xtwct_ctparse `cteffects'
        local baseline "`r(variables)'"
        local explicit "`r(explicit)'"
        local cteq "`r(equation)'"
        if "`explicit'"!="" {
            if "`cteq'"=="level" & "`level'"=="nolevel" {
                display as error "explicit level conflicts with nolevel."
                exit 198
            }
            if "`cteq'"=="" local cteq=cond("`level'"=="nolevel" | "`_legacyct'"!="","difference","level")
            local ctspec explicit_`cteq'
        }
    }
    local levelct=("`ctspec'"=="explicit_level")
    if `linearig' & "`explicit'"!="" {
        if "`update'"=="projected" {
            display as error "Explicit dated loadings require the full linear IGMM weight update."
            error 198
        }
        local update "explicit"
    }
    marksample eligible, novarlist
    bysort `id': assert `eligible'==`eligible'[1]
    quietly keep if `eligible'
    isid `id' `time'
    sort `id' `time'
    quietly summarize `time', meanonly
    local firstdate=r(min)
    local lastdate=r(max)
    local waves=`lastdate'-`firstdate'+1
    if `waves'<4 error 459
    by `id': assert _N==`waves' & `time'==`firstdate'+_n-1
    tempvar wave first
    quietly by `id': generate int `wave'=_n
    quietly generate byte `first'=(`wave'==1)
    quietly count if `first'
    local panels=r(N)
    gettoken dep rhs : varlist
    confirm numeric variable `dep'
    tsunab rhs : `rhs'
    local allbases "`dep'"
    local maxrhs=0
    local p=0
    foreach term of local rhs {
        _xtwct_term `term'
        local ++p
        local rb`p' "`r(base)'"
        local rl`p'=r(lag)
        local maxrhs=max(`maxrhs',r(lag))
        local allbases "`allbases' `r(base)'"
    }
    * Parse repeated instrument blocks individually, preserving parentheses.
    local ninst=0
    local haslevel=0
    local hasfd=0
    local allbb=1
    local canonicalinstruments
    local maxiv=0
    local rest `"`options'"'
    while strtrim(`"`rest'"')!="" {
        gettoken token rest : rest, bind
        local opening=strpos(`"`token'"',"(")
        if `opening'<=1 | substr(`"`token'"',-1,1)!=")" {
            display as error `"Unsupported option: `token'"'
            error 198
        }
        local option=lower(substr(`"`token'"',1,`opening'-1))
        if !inlist("`option'","iv","gmm","gmmi","gmmiv") {
            display as error "Unsupported option: `option'"
            error 198
        }
        local kind=cond("`option'"=="iv","iv","gmm")
        local argument=substr(`"`token'"',`opening'+1,strlen(`"`token'"')-`opening'-1)
        _xtwct_group `argument'
        local gvars "`r(variables)'"
        local lr "`r(lagrange)'"
        local collapsed=("`collapse'"!="")
        if "`r(collapse)'"!="" local collapsed=1
        if "`r(nocollapse)'"!="" local collapsed=0
        if "`kind'"=="iv" local collapsed=1
        local diff=("`r(difference)'"!="")
        local target=cond("`r(model)'"=="","`model'","`r(model)'")
        if "`kind'"=="iv" & "`r(collapse)'`r(nocollapse)'"!="" error 198
        local low=("`kind'"=="gmm" & "`target'"=="difference")
        local high=cond("`kind'"=="gmm",.,0)
        if "`lr'"!="" {
            local low : word 1 of `lr'
            local high : word 2 of `lr'
            if "`high'"=="" local high=cond("`kind'"=="iv",`low',.)
        }
        if "`curtail'"!="" {
            if !missing(`curtail') & `curtail'>`waves'-1-`diff' error 125
            if "`kind'"=="gmm" & missing(`low') & !missing(`curtail') local low=0
        }
        if missing(`low') {
            display as error "A finite nonnegative lower instrument lag is required."
            error 198
        }
        if `high'<`low' error 198
        if "`curtail'"!="" & "`kind'"=="gmm" & missing(`high') {
            local high=`curtail'
            if `high'<`low' error 198
        }
        local collapseoption=cond("`kind'"=="gmm" & `collapsed',"collapse","")
        local differenceoption=cond(`diff',"difference","")
        local groupcommand=cond("`kind'"=="gmm","gmmiv","iv")
        local canonicalinstruments "`canonicalinstruments' `groupcommand'(`gvars', lagrange(`low' `high') `collapseoption' `differenceoption' model(`target'))"
        foreach term of local gvars {
            _xtwct_term `term' instrument
            local ++ninst
            local ib`ninst' "`r(base)'"
            local ilow`ninst'=`low'+r(lag)
            local ihigh`ninst'=cond(missing(`high'),`waves'-1,`high'+r(lag))
            local icoll`ninst'=`collapsed'
            local idiff`ninst'=`diff'+r(difference)
            if `idiff`ninst''>1 error 198
            local ilevel`ninst'=("`target'"=="level")
            if `ilevel`ninst'' {
                local haslevel=1
                if !`idiff`ninst'' | `ilow`ninst''==0 local allbb=0
            }
            else local hasfd=1
            local ikind`ninst' "`kind'"
            if !missing(`high') & `ihigh`ninst''>`waves'-1-`idiff`ninst'' {
                display as error "Finite instrument lag bound exceeds available panel history."
                error 198
            }
            if "`kind'"=="iv" & missing(`high') {
                display as error "Standard IV blocks require a finite upper lag bound in version 0.1."
                error 198
            }
            local allbases "`allbases' `r(base)'"
            if "`kind'"=="iv" & !`ilevel`ninst'' local maxiv=max(`maxiv',`ihigh`ninst''+`idiff`ninst'')
        }
    }
    if `ninst'==0 {
        display as error "At least one iv() or gmmiv() block is required."
        error 198
    }
    if !`hasfd' {
        display as error "A system fit requires a structural difference-equation instrument block."
        error 198
    }
    if `haslevel' & "`level'"=="nolevel" {
        display as error "Structural level instruments conflict with nolevel."
        error 198
    }
    if `haslevel' & "`wctupdate'"!="" & ("`ctspec'"!="wct" | lower("`wctupdate'")!="projected") {
        display as error "For system moments wctupdate(projected) is available on the WCT route."
        error 198
    }
    if !`haslevel' & "`wctupdate'"!="" & !`linearig' error 198
    if `haslevel' & "`ctspec'"=="wct" local update "projected"
    local allbases : list uniq allbases
    foreach v of local allbases {
        assert !missing(`v')
    }
    if "`baseline'"!="" {
        fvrevar `baseline', list
        foreach v in `r(varlist)' {
            assert !missing(`v')
            by `id': assert `v'==`v'[1]
        }
    }
    local kvals
    local knames
    if "`baseline'"!="" {
        fvexpand `baseline'
        local expanded "`r(varlist)'"
        foreach term of local expanded {
            _ms_parse_parts `term'
            if r(omit) continue
            if "`r(type)'"=="variable" local k "`r(name)'"
            else {
                // fvrevar can reuse a dummy left by the caller even after its
                // underlying category was changed. Evaluate the current data.
                tempvar k
                quietly generate double `k'=`term'
            }
            local kvals "`kvals' `k'"
            local knames "`knames' `term'"
        }
    }
    _xtwct_load
    if "`_postpi'"!="" {
        quietly _datasignature `id' `time' `allbases' `kvals', nonames
        if "`r(datasignature)'"!="`_postsig'" | strtrim("`knames'")!=strtrim("`_postdict'") {
            display as error "Required panel histories or factor-variable dictionary changed since estimation."
            error 459
        }
        local pisources : colnames `_postpi'
        if "`pisources'"!="`allbases'" error 503
        if `_posthash'>=0 & `_posthash'<. {
            mata: st_local("intact",strofreal(hash1(st_matrix("`_postpi'"),.,1)==`_posthash'))
            if !`intact' {
                display as error "Stored dated projection coefficients differ from the saved fit."
                error 459
            }
        }
    }
    tempname kcondition
    mata: xtwct_dictionary("`kvals'","`first'","`knames'","`kcondition'")
    // Mixed native systems keep all eligible levels; unavailable IV entries are zero.
    local levelstart=cond(`haslevel',`maxrhs'+1,max(`maxrhs'+1,`maxiv'))
    local eqstart=`levelstart'+1
    local h=`waves'-`eqstart'+1
    if `h'<2 {
        display as error "At least two common FD equations must remain after lag support."
        error 459
    }
    tempvar levels equations
    quietly generate byte `levels'=(`wave'>=`levelstart')
    quietly generate byte `equations'=(`wave'>=`eqstart')
    _xtwct_absorption "`wave'" "`knames'" "`kvals'"
    local absorb "`r(absorb)'"
    local fegroups "`r(groups)'"
    local fefactorial "`r(factorial)'"
    local cellcache=r(cellcache)
    local projectionbackend "dated_slopes"
    local keepsingles
    if "`fegroups'"!="" {
        local projectionbackend "dated_group_fe"
        // A singleton group is a zero residual, still on the panel's support.
        local keepsingles keepsingletons nowarn
    }
    if "`_postpi'"!="" local projectionbackend "saved_coefficients"
    local j=0
    local projectedbases
    local projectionstart=clock("`c(current_date)' `c(current_time)'","DMYhms")
    foreach v of local allbases {
        local ++j
        tempvar projection`j'
        if "`_postpi'"!="" {
            quietly generate double `projection`j''=.
        }
        else {
            quietly reghdfe `v', absorb(`absorb') residuals(`projection`j'') tolerance(1e-13) `keepsingles'
            assert e(sample)==1
            assert !missing(`projection`j'')
        }
        local projectedbases "`projectedbases' `projection`j''"
    }
    if "`_postpi'"!="" {
        mata: xtwct_postres_all("`allbases'","`projectedbases'","`kvals'","`first'",`waves',"`_postpi'",`cellcache')
        if `_posthash'<0 | missing(`_posthash') {
            mata: xtwct_postverify("`allbases'","`projectedbases'","`kvals'","`first'",`waves')
        }
    }
    local projectionseconds=(clock("`c(current_date)' `c(current_time)'","DMYhms")-`projectionstart')/1000
    local pos : list posof "`dep'" in allbases
    local py : word `pos' of `projectedbases'
    local loadcols "`pos'"
    local loadlags 0
    local rawxs
    local partxs
    local rawdxs
    local partdxs
    forvalues j=1/`p' {
        local base "`rb`j''"
        local lag=`rl`j''
        local pos : list posof "`base'" in allbases
        local loadcols "`loadcols' `pos'"
        local loadlags "`loadlags' `lag'"
        local pv : word `pos' of `projectedbases'
        tempvar rx`j' px`j' rdx`j' pdx`j'
        quietly generate double `rx`j''=L`lag'.`base'
        quietly generate double `px`j''=L`lag'.`pv'
        quietly generate double `rdx`j''=D.`rx`j'' if `equations'
        quietly generate double `pdx`j''=D.`px`j'' if `equations'
        local rawxs "`rawxs' `rx`j''"
        local partxs "`partxs' `px`j''"
        local rawdxs "`rawdxs' `rdx`j''"
        local partdxs "`partdxs' `pdx`j''"
    }
    tempvar rawdy partdy
    quietly generate double `rawdy'=D.`dep' if `equations'
    quietly generate double `partdy'=D.`py' if `equations'
    local rawzs
    local partzs
    local znames
    local levelnames
    local rawlevelzs
    local partlevelzs
    local mlevel=0
    local m=0
    forvalues group=1/`ninst' {
        local base "`ib`group''"
        local pos : list posof "`base'" in allbases
        local pv : word `pos' of `projectedbases'
        local lo=`ilow`group''
        local hi=min(`ihigh`group'',`waves'-1-`idiff`group'')
        if `haslevel' & `hi'<`lo' {
            display as error "Instrument block `group' has no supported lag on this panel."
            error 459
        }
        if `hi'<`lo' continue
        local start=cond(`ilevel`group'',`levelstart',`eqstart')
        local mask=cond(`ilevel`group'',"`levels'","`equations'")
        forvalues lag=`lo'/`hi' {
            local from=cond(`icoll`group'',`start',max(`start',`lag'+1+`idiff`group''))
            local to=cond(`icoll`group'',`start',`waves')
            forvalues date=`from'/`to' {
                tempvar zr zp
                local op "L`lag'."
                if `idiff`group'' local op "D.L`lag'."
                local cond "`mask' & `wave'>`lag'+`idiff`group''"
                if !`icoll`group'' local cond "`cond' & `wave'==`date'"
                quietly generate double `zr'=cond(`cond',`op'`base',0)
                quietly generate double `zp'=cond(`cond',`op'`pv',0)
                assert !missing(`zr',`zp')
                local span=cond(`icoll`group'',"pooled","t`date'")
                if `ilevel`group'' {
                    local ++mlevel
                    local rawlevelzs "`rawlevelzs' `zr'"
                    local partlevelzs "`partlevelzs' `zp'"
                    local levelnames "`levelnames' lev_g`group'_l`lag'_`span'"
                }
                else {
                    local ++m
                    local rawzs "`rawzs' `zr'"
                    local partzs "`partzs' `zp'"
                    local znames "`znames' g`group'_l`lag'_`span'"
                }
            }
        }
    }
    if "`_onlydesign'"!="" {
        mata: xtwct_postcapture("`id'","`first'","`levels'","`equations'","`kvals'","`dep'","`rawxs'", ///
            "`py'","`partxs'","`rawzs'","`partzs'","`rawlevelzs'","`partlevelzs'",`h')
        mata: xtwct_pd.Pi=xtwct_postloadings(st_matrix("`_postpi'"),strtoreal(tokens("`loadcols'")), ///
            strtoreal(tokens("`loadlags'")),xtwct_pd.d,`levelstart',`h'+1)
        exit
    }
    tempname b V b1 W0 W1 info Pi asinfo ashistory nativeb nativeV
    local prepsteps=cond(`asmode' | `linearig',1,`steps')
    local prepcorr=cond(`asmode' | `linearig',"robust","`correction'")
    local inferstart=clock("`c(current_date)' `c(current_time)'","DMYhms")
    if `levelct' | `haslevel' {
        mata: xtwct_level_support("`kvals'","`id'","`first'","`equations'","`_obs'",`h',`m',"`info'")
    }
    else mata: xtwct_from_stata("`partdy'","`partdxs'","`partzs'", ///
        "`rawdy'","`rawdxs'","`rawzs'","`kvals'","`id'","`equations'","`first'", ///
        "`_obs'",`h',`prepsteps',"`prepcorr'","`b'","`V'","`b1'","`W0'","`W1'","`info'")
    capture mata: assert(xtwctp_version()==1)
    if _rc {
        quietly findfile xtwct_projection_cache.mata
        quietly do "`r(fn)'"
    }
    mata: xtwctp_cache("`allbases'","`projectedbases'",`waves',"`Pi'",`cellcache',"`_postpi'")
    local pinames
    forvalues date=1/`waves' {
        local pinames "`pinames' wave`date'_cons"
        if `info'[1,4]>1 {
            forvalues column=1/`=`info'[1,4]-1' {
                local pinames "`pinames' wave`date'_ct`column'"
            }
        }
    }
    matrix rownames `Pi'=`pinames'
    matrix colnames `Pi'=`allbases'
    local inferseconds=(clock("`c(current_date)' `c(current_time)'","DMYhms")-`inferstart')/1000
    local route "WCT"
    local nativey "`py'"
    local nativex "`partxs'"
    local nativez "`partzs'"
    local nativelevelz "`partlevelzs'"
    local nuisance
    local nuisancenames
    if "`explicit'"!="" & ("`_rebuild'"=="" | `asmode' | `linearig' | `levelct' | `haslevel') {
        local route "explicit CT in levels"
        local nativey "`dep'"
        local nativex "`rawxs'"
        local nativez "`rawzs'"
        local nativelevelz "`rawlevelzs'"
        local index=0
        local ctstart=cond(`levelct',`levelstart',`eqstart')
        forvalues date=`ctstart'/`waves' {
            local ++index
            tempvar ct`index' dz`index'
            quietly generate double `ct`index''=(`wave'==`date')
            quietly generate double `dz`index''=D.`ct`index'' if `equations'
            quietly replace `dz`index''=0 if !`equations'
            local nuisance "`nuisance' `ct`index''"
            if !`levelct' local nativez "`nativez' `dz`index''"
            local nuisance_dx "`nuisance_dx' `dz`index''"
            local nuisancenames "`nuisancenames' time`date'"
            local kc=0
            foreach k of local kvals {
                local ++kc
                local ++index
                tempvar ct`index' dz`index'
                quietly generate double `ct`index''=(`wave'==`date')*`k'
                quietly generate double `dz`index''=D.`ct`index'' if `equations'
                quietly replace `dz`index''=0 if !`equations'
                local nuisance "`nuisance' `ct`index''"
                if !`levelct' local nativez "`nativez' `dz`index''"
                local nuisance_dx "`nuisance_dx' `dz`index''"
                local nuisancenames "`nuisancenames' ct`date'_`kc'"
            }
        }
        local nativex "`nativex' `nuisance'"
    }
    if `asmode' | `levelct' | `haslevel' {
        capture mata: assert(xtwas_version()=="1.4.0")
        if _rc {
            quietly findfile xtwct_as_mata.mata
            quietly do "`r(fn)'"
        }
        tempvar terminal
        quietly generate byte `terminal'=(`wave'==`waves')
        if `levelct' | `haslevel' {
            local aspool=0
            if `asmode' local aspool=`ascollapsed'
            local xs=cond("`explicit'"!="","`rawxs'","`partxs'")
            local fdstruct=cond("`explicit'"!="","`rawzs'","`partzs'")
            local projectk=cond("`explicit'"!="","","`kvals'")
            local ctfd=("`ctspec'"=="explicit_difference")
            mata: xtwas_level_from_stata("`nativey'","`xs'","`fdstruct'","`nuisance'", ///
                "`id'","`levels'","`equations'","`first'","`_obs'",`steps',`igmmiterate', ///
                `igmmeps',`asmode',`aspool',"`correction'","`b'","`V'","`b1'","`W0'","`W1'","`asinfo'","`ashistory'", ///
                "`nativelevelz'","`projectk'",`ctfd')
        }
        else if "`explicit'"=="" {
            mata: xtwas_from_stata("`partdy'","`partdxs'","`partzs'","`py' `partxs'", ///
                "`kvals'","`id'","`equations'","`first'","`terminal'","`_obs'", ///
                `steps',`igmmiterate',`igmmeps',"`b'","`V'","`b1'","`W0'","`W1'","`asinfo'","`ashistory'",`ascollapsed')
        }
        else {
            mata: xtwas_raw_from_stata("`rawdy'","`rawdxs' `nuisance_dx'","`nativez'","`dep' `nativex'", ///
                "`id'","`equations'","`first'","`terminal'","`_obs'", ///
                `steps',`igmmiterate',`igmmeps',"`b'","`V'","`b1'","`W0'","`W1'","`asinfo'","`ashistory'",`ascollapsed')
        }
        if "`correction'"=="w" mata: st_matrix("`V'",xtwas_last.V_w_generated)
        mata: st_matrix("`b1'",xtwas_last.b1[1..`p']')
        if !`levelct' mata: xtwct_last.correction="as_support"
        matrix `info'[1,5]=`asinfo'[1,5]
        local inferseconds=(clock("`c(current_date)' `c(current_time)'","DMYhms")-`inferstart')/1000
    }
    if `linearig' & !`levelct' & !`haslevel' {
        capture mata: assert(xtwli_version()=="1.0.0")
        if _rc {
            quietly findfile xtwct_linear_igmm.mata
            quietly do "`r(fn)'"
        }
        mata: xtwli_from_cache("`update'","`correction'",`igmmiterate',`igmmeps', ///
            "`b'","`V'","`b1'","`W0'","`W1'","`asinfo'","`ashistory'")
        mata: xtwct_last.correction="linear_igmm_support"
        matrix `info'[1,5]=`asinfo'[1,5]
        local inferseconds=(clock("`c(current_date)' `c(current_time)'","DMYhms")-`inferstart')/1000
    }
    local estseconds=0
    local nativeobjective=.
    if "`_rebuild'"=="" & !`linearig' {
        local eststart=clock("`c(current_date)' `c(current_time)'","DMYhms")
        local stage=cond(`steps'==0,"igmm",cond(`steps'==1,"onestep","twostep"))
        local nativevc "robust"
        if `steps'!=1 {
            local opt=cond("`correction'"=="w","wc",cond("`correction'"=="dc","dc","nocorrection"))
            local nativevc "robust, `opt'"
        }
        local nativeas
        local leveliv
        if `levelct' local leveliv "iv(`nativelevelz' `nuisance', model(level))"
        else if `haslevel' local leveliv "iv(`nativelevelz', model(level))"
        if `asmode' local nativeas "nl(noserial, weight(0)`asopt') igmmiterate(`igmmiterate') igmmeps(`igmmeps') igmmweps(`igmmeps')"
        quietly xtdpdgmm `nativey' `nativex' if `levels', ///
            iv(`nativez', model(difference)) `leveliv' model(difference) noconstant ///
            `stage' `nativeas' norescale vce(`nativevc') iterate(1000) ///
            tolerance(1e-14) ltolerance(1e-14) nrtolerance(1e-12)
        assert e(converged)==1 & e(N_g)==`panels'
        local nativeobjective=e(f)
        matrix `nativeb'=e(b)
        matrix `nativeV'=e(V)
        local nativehandle "`e(mopt)'"
        if "`nativehandle'"!="" mata: rmexternal("`nativehandle'")
        if `levelct' | (`haslevel' & "`explicit'"!="") {
            mata: assert(max(abs(st_matrix("`nativeb'")-st_matrix("`b'")):/(1:+abs(st_matrix("`b'"))))<=1e-6)
            assert abs(`nativeobjective'-`info'[1,5])/(1+abs(`info'[1,5]))<=1e-6
            mata: assert(max(abs(st_matrix("`nativeV'")-st_matrix("`V'")):/(1:+abs(st_matrix("`V'"))))<=1e-6)
            local estseconds=(clock("`c(current_date)' `c(current_time)'","DMYhms")-`eststart')/1000
        }
        else if `asmode' | `haslevel' {
            mata: assert(max(abs(st_matrix("`nativeb'")-st_matrix("`b'")):/(1:+abs(st_matrix("`b'"))))<=1e-6)
            assert abs(`nativeobjective'-`info'[1,5])/(1+abs(`info'[1,5]))<=1e-6
            if "`correction'"=="w" {
                mata: assert(max(abs(st_matrix("`nativeV'")-xtwas_last.V_w_conditional):/(1:+abs(xtwas_last.V_w_conditional)))<=1e-6)
            }
            else if "`correction'"=="dc" {
                mata: assert(max(abs(st_matrix("`nativeV'")-xtwas_last.V_dc_conditional):/(1:+abs(xtwas_last.V_dc_conditional)))<=1e-6)
            }
            else mata: assert(max(abs(st_matrix("`nativeV'")-st_matrix("`V'")):/(1:+abs(st_matrix("`V'"))))<=1e-6)
            local estseconds=(clock("`c(current_date)' `c(current_time)'","DMYhms")-`eststart')/1000
        }
        else {
        mata: xtwct_check_native("`nativeb'","`nativeV'","`b'","`V'",`p',0)
        local estseconds=(clock("`c(current_date)' `c(current_time)'","DMYhms")-`eststart')/1000
        if "`explicit'"!="" {
            mata: xtwct_check_native("`nativeb'","`nativeV'","`b'","`V'",`p',1)
            matrix `b'=`nativeb'
            matrix `V'=`nativeV'
        }
        else {
            matrix `b'=`nativeb'
        }
        }
    }
    matrix colnames `b'=`rhs' `nuisancenames'
    matrix colnames `V'=`rhs' `nuisancenames'
    matrix rownames `V'=`rhs' `nuisancenames'
    matrix colnames `b1'=`rhs'
    quietly _datasignature `id' `time' `allbases' `kvals', nonames
    local signature "`r(datasignature)'"
    mata: st_local("selectedids",invtokens(strofreal(xtwct_last.ids',"%24.17g")))
    local savedcte=cond("`explicit'"=="","`baseline'","`baseline', explicit `cteq'")
    local savedct "teffects"
    if `"`cteffects'"'!="" local savedct "cteffects(`savedcte')"
    local savedvce=cond("`correction'"=="uncorrected","robust, nocorrection", ///
        cond("`correction'"=="dc","robust, dc","robust"))
    local savedstage=cond(`steps'==0,"igmm",cond(`steps'==1,"onestep","twostep"))
    local savedas
    if `asmode' {
        local savedvce=cond("`correction'"=="w","robust, wc","robust, dc")
        local savedas "nl(noserial, weight(0)`asopt') igmmiterate(`igmmiterate') igmmeps(`igmmeps')"
    }
    if `linearig' {
        local savedvce=cond("`correction'"=="w","robust, wc","robust, dc")
        local savedas "igmmiterate(`igmmiterate') igmmeps(`igmmeps')"
        if "`update'"!="explicit" local savedas "wctupdate(`update') `savedas'"
    }
    if `cluster_requested' local savedvce=subinstr("`savedvce'","robust","cluster `id'",1)
    local ivprefix=cond(`levelct',"iv_L_","iv_D_")
    local ctivnames
    foreach nv of local nuisancenames {
        local ctivnames "`ctivnames' `ivprefix'`nv'"
    }
    if `levelct' | `haslevel' {
        local firstnames "`znames' `levelnames' `ctivnames'"
        local finalnames "`firstnames'"
        if `asmode' {
            if `ascollapsed' local finalnames "`finalnames' AS_sum_T`lastdate'"
            else {
                forvalues j=1/`=`h'-1' {
                    local t=`firstdate'+`eqstart'+`j'-2
                    local finalnames "`finalnames' AS_t`t'_T`lastdate'"
                }
            }
        }
        matrix rownames `W0'=`firstnames'
        matrix colnames `W0'=`firstnames'
        matrix rownames `W1'=`finalnames'
        matrix colnames `W1'=`finalnames'
    }
    ereturn post `b' `V', obs(`=`panels'*`h'') depname(`dep')
    ereturn matrix wct_b1=`b1'
    ereturn matrix wct_W0=`W0'
    ereturn matrix wct_W1=`W1'
    ereturn matrix wct_projection=`Pi'
    tempname phash
    mata: st_numscalar("`phash'",hash1(st_matrix("e(wct_projection)"),.,1))
    ereturn scalar wct_pi_checksum=`phash'
    ereturn scalar N_g=`panels'
    ereturn scalar wct_h=`h'
    ereturn scalar wct_N_level=`panels'*(`h'+1)
    ereturn scalar wct_d=`info'[1,4]
    ereturn scalar wct_rank=`info'[1,4]
    ereturn scalar wct_k_condition=`kcondition'
    ereturn scalar wct_m=`m'
    ereturn scalar wct_m_ab=`m'
    ereturn scalar wct_m_level=0
    ereturn scalar wct_m_ct=0
    ereturn scalar wct_m_nl=0
    ereturn scalar wct_as_collapsed=0
    ereturn scalar wct_steps=`steps'
    ereturn scalar wct_firstlevel=`firstdate'+`levelstart'-1
    ereturn scalar wct_support_firstdate=`firstdate'
    ereturn scalar wct_support_waves=`waves'
    ereturn scalar wct_firsteq=`firstdate'+`eqstart'-1
    ereturn scalar wct_lastdate=`lastdate'
    ereturn scalar f=`info'[1,5]
    ereturn scalar wct_native_f=`nativeobjective'
    ereturn scalar wct_projection_seconds=`projectionseconds'
    ereturn local wct_projection_backend "`projectionbackend'"
    ereturn local wct_absorbed_groups "`fegroups'"
    ereturn local wct_absorbed_factorial "`fefactorial'"
    ereturn scalar wct_estimation_seconds=`estseconds'
    ereturn scalar wct_inference_seconds=`inferseconds'
    ereturn scalar wct_total_seconds=(clock("`c(current_date)' `c(current_time)'","DMYhms")-`started')/1000
    ereturn scalar wct_full_fits=("`explicit'"!="" & "`_rebuild'"=="")
    ereturn local wct_signature "`signature'"
    ereturn local wct_ids "`selectedids'"
    ereturn local wct_replay `"`dep' `rhs', `savedct' model(diff) `savedstage' vce(`savedvce') `canonicalinstruments' `savedas'"'
    ereturn local wct_structural "`rhs'"
    ereturn local wct_baseline "`baseline'"
    ereturn local wct_dictionary "`knames'"
    ereturn local wct_moments "`znames'"
    ereturn local wct_sources "`allbases'"
    ereturn local wct_correction "`correction'"
    ereturn local wct_route "`route'"
    ereturn local ivar "`id'"
    ereturn local tvar "`time'"
    ereturn local wct_ct_spec "`ctspec'"
    ereturn local wct_version "0.7.0"
    if "`explicit'"=="" & `linearig' & !`haslevel' & "`update'"=="matched" {
        tempname recovered matched
        mata: st_matrix("`recovered'",xtwli_gamma(xtwct_last,xtwli_last))
        mata: st_matrix("`matched'",xtwli_last.state)
        ereturn matrix wct_gamma_recovered=`recovered'
        ereturn matrix wct_matched_state=`matched'
    }
    * Preserve structural contributions for postestimation and .ster replay.
    if `panels'<=c(max_matdim) {
        tempname structuralif
        if `asmode' | `haslevel' | `levelct' {
            local score "xtwas_last.phi"
            if "`correction'"=="w" local score "xtwas_last.phi_w_generated"
            if "`correction'"=="robust" local score "xtwas_last.phi_robust"
            if "`correction'"=="uncorrected" local score "xtwas_last.phi_conventional"
        }
        else if `linearig' local score "xtwli_last.phi"
        else local score "xtwct_last.phi"
        mata: st_matrix("`structuralif'",`score'[,1..`p'])
        matrix colnames `structuralif'=`rhs'
        ereturn matrix wct_structural_if=`structuralif'
    }
    if "`explicit'"!="" & (`levelct' | `asmode' | `linearig') {
        local momentnames "`znames'"
        foreach nv of local nuisancenames {
            local momentnames "`momentnames' `ivprefix'`nv'"
        }
        local nct : word count `nuisancenames'
        ereturn local wct_moments "`momentnames'"
        ereturn scalar wct_m_ab=`m'
        ereturn scalar wct_m_ct=`nct'
        ereturn scalar wct_m_nl=0
        ereturn scalar wct_m=`m'+`nct'
    }
    if "`explicit'"!="" {
        local nct : word count `nuisancenames'
        ereturn scalar wct_m_ct=`nct'
        ereturn local wct_ct_instrument_equation "`cteq'"
        ereturn local wct_ct_moments "`ctivnames'"
        ereturn local wct_ct_coefficients "`nuisancenames'"
        ereturn local wct_route "explicit CT, `cteq' instruments"
    }
    if `asmode' {
        local routekind=cond("`explicit'"=="","projected","explicit")
        local momentnames "`znames'"
        if "`explicit'"!="" {
            foreach nv of local nuisancenames {
                local momentnames "`momentnames' `ivprefix'`nv'"
            }
        }
        local lin : word count `momentnames'
        local endas=cond(`ascollapsed',1,`h'-1)
        if `ascollapsed' local momentnames "`momentnames' AS_sum_T`lastdate'"
        else {
            forvalues j=1/`endas' {
                local t=`firstdate'+`eqstart'+`j'-2
                local momentnames "`momentnames' AS_t`t'_T`lastdate'"
            }
        }
        local rankpar : word count `rhs' `nuisancenames'
        matrix colnames `asinfo'=N h moments projection_dim objective stages foc coefficient_change weight_change spectral_radius jacobian_condition
        local hnames
        forvalues j=1/`rankpar' {
            local hnames "`hnames' b`j'"
        }
        matrix colnames `ashistory'=stage `hnames' objective foc coefficient_change weight_change
        ereturn scalar wct_as_collapsed=`ascollapsed'
        ereturn local wct_route "`routekind' AB+AS"
        ereturn local wct_route_kind "`routekind'"
        ereturn local wct_moment_family "AB_AS"
        ereturn local wct_engine "Mata nonlinear root; xtdpdgmm comparator"
        local scope=cond("`correction'"=="dc","complete `routekind' empirical derivative", ///
            cond("`explicit'"=="","projected Windmeijer-type with generated projections","explicit Windmeijer-type"))
        ereturn local wct_inference_scope "`scope'"
        ereturn local wct_normalization "first modeled level reference; no common level intercept or mean moment"
        ereturn local wct_algorithm "`savedstage'"
        ereturn local wct_moments "`momentnames'"
        ereturn scalar wct_m_ab=`m'
        ereturn scalar wct_m_ct=`lin'-`m'
        ereturn scalar wct_m_nl=`endas'
        ereturn scalar wct_m=`lin'+`endas'
        ereturn scalar wct_terminal_date=`lastdate'
        ereturn scalar wct_igmmiterate=`igmmiterate'
        ereturn scalar wct_igmmeps=`igmmeps'
        ereturn scalar wct_realized_stages=`asinfo'[1,6]
        if "`_rebuild'"=="" {
            matrix colnames `nativeb'=`rhs' `nuisancenames'
            matrix colnames `nativeV'=`rhs' `nuisancenames'
            matrix rownames `nativeV'=`rhs' `nuisancenames'
            ereturn matrix wct_native_b=`nativeb'
            ereturn matrix wct_native_V=`nativeV'
        }
        ereturn matrix wct_as_diagnostics=`asinfo'
        ereturn matrix wct_as_history=`ashistory'
    }
    if `linearig' {
        local scope=cond("`correction'"=="dc","complete empirical derivative","Windmeijer-type correction")
        if `levelct' | `haslevel' matrix `asinfo'[1,4]=`info'[1,4]
        matrix colnames `asinfo'=N h m d objective stages rebuilt_foc parameter_change weight_change spectral_radius jacobian_condition
        if `levelct' | `haslevel' {
            local i=colsof(`ashistory')-3
            mata: st_matrix("`ashistory'",st_matrix("`ashistory'")[,(1,`i',`i'+2,`i'+3,`i'+1)])
        }
        matrix colnames `ashistory'=stage objective parameter_change weight_change rebuilt_foc
        ereturn local wct_route_kind "`update'"
        ereturn local wct_route "`update' linear IGMM"
        ereturn local wct_update "`update'"
        ereturn local wct_algorithm "igmm"
        ereturn local wct_moment_family "AB"
        ereturn local wct_inference_scope "`update' `scope'"
        ereturn local wct_engine "Mata linear IGMM"
        ereturn scalar wct_fit_and_inference_seconds=`inferseconds'
        ereturn scalar wct_estimation_seconds=.
        ereturn scalar wct_inference_seconds=.
        ereturn scalar wct_igmmiterate=`igmmiterate'
        ereturn scalar wct_igmmeps=`igmmeps'
        ereturn scalar wct_realized_stages=`asinfo'[1,6]
        ereturn scalar wct_m_ab=`m'
        local nct : word count `nuisancenames'
        ereturn scalar wct_m_ct=`nct'
        ereturn scalar wct_m=`m'+`nct'
        ereturn scalar wct_m_nl=0
        local momentnames "`znames'"
        foreach nv of local nuisancenames {
            local momentnames "`momentnames' `ivprefix'`nv'"
        }
        ereturn local wct_moments "`momentnames'"
        ereturn matrix wct_igmm_diagnostics=`asinfo'
        ereturn matrix wct_igmm_history=`ashistory'
    }
    if `levelct' ereturn local wct_normalization "all modeled level dates free; no additional common intercept or baseline slope"
    else if "`explicit'"!="" ereturn local wct_normalization "first modeled level loading set to zero; dated differences instrument themselves"
    if `levelct' & !`asmode' & !`linearig' {
        ereturn local wct_algorithm "`savedstage'"
        ereturn scalar wct_realized_stages=`steps'
    }
    if `haslevel' {
        local family=cond(`allbb',"AB_BB","AB_LEVEL")
        if `asmode' local family "`family'_AS"
        local systemroute=cond("`explicit'"=="","projected","explicit")
        ereturn local wct_moment_family "`family'"
        ereturn local wct_route_kind "`systemroute'"
        ereturn local wct_update "`systemroute'"
        ereturn local wct_route "`ctspec' system moments"
        ereturn local wct_engine "Mata mixed difference and level GMM"
        ereturn local wct_inference_scope "`systemroute' `correction' panel contributions"
        ereturn local wct_algorithm "`savedstage'"
        ereturn local wct_level_moments "`levelnames'"
        ereturn local wct_moments "`finalnames'"
        if !`asmode' & !`linearig' ereturn scalar wct_realized_stages=`steps'
        ereturn scalar wct_m_ab=`m'
        ereturn scalar wct_m_level=`mlevel'
        local nct : word count `nuisancenames'
        ereturn scalar wct_m_ct=`nct'
        local total : word count `finalnames'
        ereturn scalar wct_m_nl=`total'-`m'-`mlevel'-`nct'
        ereturn scalar wct_m=`total'
    }
    ereturn local vce "robust"
    ereturn local vcetype "Robust"
    if `cluster_requested' {
        ereturn local vce "cluster"
        ereturn local clustvar "`id'"
        ereturn scalar N_clust=`panels'
    }
    _xtwct_header xtdpdgmm
    ereturn local wct_xtdpdgmm `"`r(header)'"'
    _xtwct_header reghdfe
    ereturn local wct_reghdfe `"`r(header)'"'
end
