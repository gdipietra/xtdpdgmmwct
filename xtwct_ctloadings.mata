/* Dated CT loadings and sample-aligned predictions for xtdpdgmmwct. */
mata:
real scalar xtwctl_version() return(1)

// Each row is one modeled level date. The column order is (_cons, K).
real matrix xtwctl_path(struct xtwct_postdesign scalar a, string scalar method,
    real scalar level)
{
    real scalar steps,T
    real colvector b,gamma
    real matrix C,u,shift,W
    T=a.h+1
    b=st_matrix("e(b)")'
    if (method=="joint_explicit") {
        if (rows(b)!=a.p+(a.h+level)*a.d) _error(503)
        C=rowshape(b[a.p+1..rows(b)],a.h+level)
        if (!level) C=(J(1,a.d,0)\C)
        return(C)
    }
    C=rowshape(a.Pi*(1\-b),T)
    if (method=="dated_projection") return(C)

    // The matched affine nuisance equations identify a path relative to date 1.
    steps=st_numscalar("e(wct_steps)")
    if (steps==0) {
        gamma=vec(st_matrix("e(wct_gamma_recovered)"))
        if (rows(gamma)) {
            if (rows(gamma)!=a.h*a.d | hasmissing(gamma)) _error(503)
            return((J(1,a.d,0)\rowshape(gamma,a.h)))
        }
        // Earlier saved fits have the final weight but no serialized path.
        W=st_matrix("e(wct_W1)")
        u=xtwoi_oldmatched(a,b,W)
        C=qrsolve(a.K,rowshape(a.y-a.X*b,a.n)-u)'
    }
    else if (steps==2) {
        // Reuse the very same nuisance tilt as the recovered difference J.
        W=st_matrix("e(wct_W1)")
        u=xtwoi_match2(a,b,st_matrix("e(wct_b1)")',W,steps,0,shift)
        C=C-shift'
    }
    else if (steps!=1) _error(459)
    return(C:-C[1,])
}

void xtwctl_table(string scalar out, string scalar timeline,
    string scalar method, real scalar level, real scalar differences)
{
    external struct xtwct_postdesign scalar xtwct_pd
    real matrix C
    real colvector dt
    real scalar i
    string colvector labels,terms
    string matrix rs
    C=xtwctl_path(xtwct_pd,method,level)
    if (differences) C=C[2..rows(C),]-C[1..rows(C)-1,]
    if (hasmissing(C)) _error(459)
    dt=st_numscalar("e(wct_firstlevel)"):+differences:+(0::(rows(C)-1))
    labels="t":+subinstr(strtrim(strofreal(dt,"%21.0f")),"-","m")
    terms=("_cons"\tokens(st_global("e(wct_dictionary)"))')
    if (rows(terms)!=cols(C)) _error(503)
    // Preserve the complete original term string in r(dictionary) even when
    // a long interaction exceeds Stata's matrix stripe name limit.
    for(i=2;i<=rows(terms);i++) {
        if (strlen(terms[i])>32) terms[i]="ct_term_"+strofreal(i-1)
    }
    rs=(J(rows(C),1,""),labels)
    st_matrix(out,C)
    st_matrixrowstripe(out,rs)
    st_matrixcolstripe(out,(J(cols(C),1,""),terms))
    st_matrix(timeline,dt)
    st_matrixrowstripe(timeline,rs)
}

// Map predictions back by the saved panel and date keys. The caller may
// reorder data or select any if/in subset of the aligned panel histories.
void xtwctl_predict(string scalar target,string scalar mask,string scalar path)
{
    external struct xtwct_postdesign scalar xtwct_pd
    real colvector id,date,ix,v,requested
    real matrix C
    real scalar first,T,n
    n=xtwct_pd.n
    id=st_data(.,st_global("e(ivar)"))
    date=st_data(.,st_global("e(tvar)"))
    if (path=="") {
        first=st_numscalar("e(wct_support_firstdate)")
        T=st_numscalar("e(wct_support_waves)")
        // The first source is the dependent variable, including lag support.
        C=rowshape(st_matrix("e(wct_projection)")[,1],T)
    }
    else {
        first=st_numscalar("e(wct_firstlevel)")
        T=xtwct_pd.h+1
        C=st_matrix(path)
    }
    ix=selectindex(xtwct_members(id,xtwct_pd.ids'):&(date:>=first):&(date:<first+T))
    if (rows(ix)!=n*T) _error(459)
    ix=ix[order((id[ix],date[ix]),(1,2))]
    if (any(id[ix]:!=(xtwct_pd.ids#J(T,1,1))) |
        any(date[ix]:!=(J(n,1,1)#(first::(first+T-1))))) _error(459)
    v=vec(C*xtwct_pd.K')
    if (path=="") v=st_data(ix,tokens(st_global("e(wct_sources)"))[1])-v
    if (hasmissing(v)) _error(459)
    requested=selectindex(st_data(ix,mask))
    if (rows(requested)) st_store(ix[requested],target,v[requested])
}
end
