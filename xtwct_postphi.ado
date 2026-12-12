*! Structural influence rows for a signature-checked projected fit
program define xtwct_postphi
    version 18.0
    local ct "`e(wct_ct_spec)'"
    if "`ct'"=="" & strpos(lower("`e(wct_route)'"),"explicit")==0 local ct "wct"
    if "`ct'"!="wct" error 498
    tempname phi V saved Pi
    matrix `V'=e(V)
    mata: st_local("storedrows",strofreal(rows(st_matrix("e(wct_structural_if)"))))
    if `storedrows'>0 {
        mata: xtwct_pd.phi=st_matrix("e(wct_structural_if)")
    }
    else {
        * Older stored fits and panels exceeding Stata's matrix row limit.
        * Reconstruct only the reduced estimating path on the original dictionary.
        local ids "`e(wct_ids)'"
        local panel "`e(ivar)'"
        local date "`e(tvar)'"
        local spec `"`e(wct_replay)'"'
        local sig "`e(wct_signature)'"
        local phash=e(wct_pi_checksum)
        local dict "`e(wct_dictionary)'"
        local correction "`e(wct_correction)'"
        local score "xtwct_last.phi"
        if "`e(wct_moment_family)'"=="AB_AS" | e(wct_m_level)>0 & e(wct_m_level)<. {
            local score "xtwas_last.phi"
            if "`correction'"=="w" local score "xtwas_last.phi_w_generated"
            if "`correction'"=="robust" local score "xtwas_last.phi_robust"
            if "`correction'"=="uncorrected" local score "xtwas_last.phi_conventional"
        }
        else if "`e(wct_algorithm)'"=="igmm" local score "xtwli_last.phi"
        matrix `Pi'=e(wct_projection)
        estimates store `saved'
        preserve
        capture noisily {
            tempvar keep row
            quietly generate byte `keep'=0
            mata: st_store(.,"`keep'",xtwct_members(st_data(.,"`panel'"),strtoreal(tokens(st_local("ids")))))
            quietly keep if `keep'
            quietly xtset `panel' `date'
            quietly generate long `row'=_n
            quietly xtdpdgmmwct_core _reconstruct `spec' _obs(`row') ///
                _postpi(`Pi') _postsig(`sig') _postdict(`dict') _posthash(`phash')
            mata: xtwct_pd.phi=`score'
        }
        local rc=_rc
        restore
        quietly estimates restore `saved'
        quietly estimates drop `saved'
        if `rc' exit `rc'
    }
    mata: assert(rows(xtwct_pd.phi)==xtwct_pd.n & cols(xtwct_pd.phi)==xtwct_pd.p)
    mata: assert(mreldif(cross(xtwct_pd.phi,xtwct_pd.phi)/xtwct_pd.n^2,st_matrix("`V'"))<1e-8)
end
