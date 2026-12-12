*! Map modeled dates and CT terms to the stored coefficient names
program define xtwct_ctmap, rclass
    version 18.0
    if "`e(cmd)'"!="xtdpdgmmwct" error 301
    syntax
    local terms "`e(wct_dictionary)'"
    local coefficients "`e(wct_ct_coefficients)'"
    local first=e(wct_support_firstdate)
    local start=e(wct_firstlevel)
    local stop=e(wct_lastdate)
    local d=e(wct_d)
    local hasb=("`coefficients'"!="")
    local p : word count `e(wct_structural)'
    local nct : word count `coefficients'
    local normalized=`hasb' & `nct'==e(wct_h)*`d'
    tempname map
    matrix `map'=J((`stop'-`start'+1)*`d',5,.)
    matrix colnames `map'=date wave term projection_row b_column
    display as text "CT terms by modeled date"
    display as text "  `e(tvar)'" _col(14) "Coefficient" _col(33) "Projection row" _col(54) "Term"
    local row=0
    local pos=0
    local projection_rows
    forvalues t=`start'/`stop' {
        local wave=`t'-`first'+1
        forvalues j=0/`=`d'-1' {
            local ++row
            local term "_cons"
            if `j' local term : word `j' of `terms'
            local key=cond(`j'==0,"wave`wave'_cons","wave`wave'_ct`j'")
            local projection_rows "`projection_rows' `key'"
            local name "partialled out"
            local column=.
            if `hasb' {
                if `normalized' & `t'==`start' {
                    local name "fixed at zero"
                    local column=0
                }
                else {
                    local ++pos
                    local name : word `pos' of `coefficients'
                    local column=`p'+`pos'
                }
            }
            matrix `map'[`row',1]=(`t',`wave',`j',(`wave'-1)*`d'+`j'+1,`column')
            display as result %10.0g `t' _col(14) "`name'" _col(33) "`key'" _col(54) "`term'"
        }
    }
    matrix rownames `map'=`projection_rows'
    if e(wct_k_condition)<. {
        display as text "Baseline rank " as result e(wct_rank) ///
            as text "    Condition number (unit-norm columns) " as result %10.4g e(wct_k_condition)
    }
    return matrix map=`map'
    return local terms "`terms'"
    return local coefficients "`coefficients'"
    return local projection_rows = strtrim("`projection_rows'")
    return scalar rank=e(wct_rank)
    return scalar condition=e(wct_k_condition)
end
