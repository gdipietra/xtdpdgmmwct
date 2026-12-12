*! xtdpdgmmwct design reconstruction using stored dated projections
program define xtwct_postdata
    version 18.0
    if "`e(cmd)'"!="xtdpdgmmwct" error 301
    capture mata: assert(findexternal("xtwct_postloadings()")!=NULL)
    if _rc {
        quietly findfile xtwct_postdata.mata
        quietly do "`r(fn)'"
    }
    tempname saved Pi
    matrix `Pi'=e(wct_projection)
    local ids "`e(wct_ids)'"
    local panel "`e(ivar)'"
    local date "`e(tvar)'"
    local spec `"`e(wct_replay)'"'
    local sig "`e(wct_signature)'"
    local phash=e(wct_pi_checksum)
    local dict "`e(wct_dictionary)'"
    local legacy
    if "`e(wct_ct_spec)'"=="" & regexm("`e(wct_version)'","^0\.[1-4]\.") local legacy _legacyct
    estimates store `saved'
    preserve
    capture noisily {
        quietly xtdpdgmmwct _initialize
        tempvar keep row
        quietly generate byte `keep'=0
        mata: st_store(.,"`keep'",xtwct_members(st_data(.,"`panel'"),strtoreal(tokens(st_local("ids")))))
        quietly keep if `keep'
        quietly xtset `panel' `date'
        quietly generate long `row'=_n
        quietly xtdpdgmmwct_core _postdesign `spec' _obs(`row') ///
            _postpi(`Pi') _postsig(`sig') _postdict(`dict') _posthash(`phash') `legacy'
    }
    local rc=_rc
    restore
    quietly estimates restore `saved'
    quietly estimates drop `saved'
    if `rc' exit `rc'
end
