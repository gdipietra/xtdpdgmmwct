*! Select a union of CT terms in the order recorded at estimation.
program define xtwct_terms, rclass
    version 18.0
    if "`e(cmd)'"!="xtdpdgmmwct" error 301
    syntax [, TERMS(string asis)]
    local dictionary "`e(wct_dictionary)'"
    if strtrim("`dictionary'")=="" error 498
    local patterns
    // Parse selectors separately. Stata can reduce "i.g 3.g" to "3.g"
    // when treated as one estimation varlist, losing the requested union.
    while strtrim("`terms'")!="" {
        gettoken request terms : terms, bind
        _xtwct_term_patterns `request'
        local patterns "`patterns' `r(patterns)'"
    }
    local j=0
    foreach term of local dictionary {
        local ++j
        local parts : subinstr local term "#" " ", all
        local keep=("`patterns'"=="")
        local k=0
        foreach request of local patterns {
            local ++k
            local wants : subinstr local request "#" " ", all
            if wordcount("`wants'")!=wordcount("`parts'") continue
            local pool "`parts'"
            foreach want of local wants {
                // Stata canonicalizes a single numbered indicator as i3.group.
                if regexm("`want'","^i[0-9]+[.]") local want=substr("`want'",2,.)
                if regexm("`want'","^[0-9]+bn?[.]") local want=regexr("`want'","bn?[.]",".")
                local found=0
                local left
                foreach piece of local pool {
                    local atom "`piece'"
                    if regexm("`piece'","^[0-9]+bn?[.]") local atom=regexr("`piece'","bn?[.]",".")
                    local match=("`atom'"=="`want'" | "c.`atom'"=="`want'")
                    if substr("`want'",1,2)=="i." {
                        local match=regexm("`atom'","^[0-9]+[.]") & ///
                            substr("`atom'",strpos("`atom'",".")+1,.)==substr("`want'",3,.)
                    }
                    if !`found' & `match' local found=1
                    else local left "`left' `piece'"
                }
                if !`found' continue, break
                local pool "`left'"
            }
            if strtrim("`pool'")=="" {
                local hit`k' 1
                local keep=1
            }
        }
        if `keep' {
            local indices "`indices' `j'"
            local selected "`selected' `term'"
        }
    }
    local k=0
    foreach request of local patterns {
        local ++k
        if "`hit`k''"=="" {
            display as error "No estimated CT term matches `request'. See {cmd:estat ctmap}."
            exit 198
        }
    }
    return local indices = strtrim("`indices'")
    return local terms = strtrim("`selected'")
end

program define _xtwct_term_patterns, rclass
    version 18.0
    syntax varlist(fv)
    return local patterns "`varlist'"
end
