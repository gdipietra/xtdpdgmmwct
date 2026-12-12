/* Hansen diagnostics from saved estimates and aligned histories. The incoming
   statistic is the reported minimized objective. Outgoing scores are evaluated
   at exactly those coefficients, including the route's recovered CT loadings. */
mata:
string scalar xtwoi_version() return("1.1.0")

// Convert stacked levels to panel-by-date residuals. Gamma stacks the dated
// coefficient vectors. Normalized differences omit the first level loading.
real matrix xtwoi_u(struct xtwct_postdesign scalar a, real colvector b,
    real scalar projected, real colvector gamma, real scalar level)
{
    real matrix u,C
    if (projected) u=rowshape(a.yp-a.Xp*b,a.n)
    else u=rowshape(a.y-a.X*b,a.n)
    if (rows(gamma)) {
        C=rowshape(gamma,a.h+level)
        if (!level) C=(J(1,a.d,0)\C)
        u=u-a.K*C'
    }
    return(u)
}

// Linear structural scores, CT nuisance scores and terminal AS, in the
// public instrument ordering. "increments" is an invertible nuisance basis.
real matrix xtwoi_units(struct xtwct_postdesign scalar a,real matrix u,
    real scalar projected, string scalar ct,real scalar ascols)
{
    real scalar t,h
    real matrix g,du,Z,L,NV,AS
    real colvector ix,il,mult
    h=a.h
    du=u[,2..(h+1)]-u[,1..h]
    if(projected) {
        Z=a.Zp; L=a.Lp
    }
    else {
        Z=a.Z; L=a.L
    }
    g=J(a.n,cols(Z),0)
    for(t=1;t<=h;t++) {
        ix=(0::(a.n-1))*h:+t
        g=g+Z[ix,]:*du[,t]
    }
    if(cols(L)) {
        AS=J(a.n,cols(L),0)
        for(t=1;t<=h+1;t++) {
            il=(0::(a.n-1))*(h+1):+t
            AS=AS+L[il,]:*u[,t]
        }
        g=(g,AS)
    }
    if(ct!="") {
        if(ct=="level") NV=u
        else if(ct=="increments") NV=du
        else { // Differenced level dummy instruments after first-date normalization.
            NV=du
            if(h>1) NV[,1..h-1]=du[,1..h-1]-du[,2..h]
        }
        for(t=1;t<=cols(NV);t++) g=(g,a.K:*NV[,t])
    }
    if(ascols) {
        AS=du[,1..h-1]:*u[,h+1]
        if(ascols==1) AS=rowsum(AS)
        g=(g,AS)
    }
    return(g)
}

// Panels are the sampling units. Column scaling is an invertible change of
// score units; only one triangular solve is needed for the final criterion.
real rowvector xtwoi_stats(real matrix gi,real matrix G,real scalar fitJ,
    real scalar p,real scalar steps)
{
    real scalar n,q,df,Ju,Jr
    real rowvector out,scale,gs
    real matrix X,S,L,T
    real colvector v,sv
    n=rows(gi); q=cols(gi); df=q-p
    if(df<0) _error(503)
    out=(df,fitJ,.,.,.,.,.,0)
    if(steps!=1 & df>0) out[3]=chi2tail(df,fitJ)
    scale=sqrt(colsum(gi:^2):/n)
    if(n<q | any(scale:<=0) | hasmissing(scale)) return(out)
    X=gi:/scale
    S=quadcross(X,X)/n
    sv=svdsv(S)
    if(min(sv)<=1e-12*max(sv)) return(out)
    L=cholesky(S)
    if(hasmissing(L)) return(out)
    v=sqrt(n)*lusolve(L,mean(X)')
    Ju=quadcross(v,v)
    out[4]=Ju
    out[8]=1
    if(steps!=1 & df>0) out[5]=chi2tail(df,Ju)
    if(steps==1 & df>0 & cols(G)>0) {
        // Remove the moment tangent: valid under correct specification even
        // if the unadjusted first-step weight is inefficient.
        T=lusolve(L,G:/scale')
        gs=sqrt(colsum(T:^2))
        if(min(gs)<=0) return(out)
        T=T:/gs
        if(rank(T)<p) return(out)
        v=v-T*qrsolve(T,v)
        Jr=quadcross(v,v)
        out[6]=Jr
        out[7]=chi2tail(df,Jr)
    }
    return(out)
}

// For a one-step linear fit the Jacobian is constant. Reuse the score
// constructor on each regressor and dated CT column to get its exact mean.
real matrix xtwoi_jac(struct xtwct_postdesign scalar a,real scalar projected,
    string scalar ct,real scalar q)
{
    real scalar j,t,start
    real matrix X,G,u
    X=projected ? a.Xp : a.X
    G=J(q,0,.)
    for(j=1;j<=cols(X);j++)
        G=(G,mean(xtwoi_units(a,-rowshape(X[,j],a.n),projected,ct,0))')
    if(ct!="") {
        start=ct=="level" ? 1 : 2
        for(t=start;t<=a.h+1;t++) {
            for(j=1;j<=a.d;j++) {
                u=J(a.n,a.h+1,0)
                u[,t]=-a.K[,j]
                G=(G,mean(xtwoi_units(a,u,projected,ct,0))')
            }
        }
    }
    return(G)
}

// Recover the normalized finite-stage full residual from WCT projections.
// At the prior fit each dated nuisance score is k_i*du1_it. The incoming
// covariance cross block times the structural dual is the target mean
// nuisance score. The difference from its projected mean sets the dated
// residual adjustment. All solves use the d-dimensional dictionary only.
// The optional shift is the K coefficient added to each projected residual.
real matrix xtwoi_match2(struct xtwct_postdesign scalar a,real colvector b,
    real colvector b1,real matrix W,real scalar steps,real scalar level,
    | real matrix shift)
{
    real matrix u,up,du,dp,G1,SZ,coef
    real colvector zi,dual
    real scalar t
    u=xtwoi_u(a,b,1,J(0,1,.),0)
    if(args()==7) shift=J(a.d,a.h+1,0)
    if(steps==1) return(u)
    up=xtwoi_u(a,b1,1,J(0,1,.),0)
    dp=up[,2..(a.h+1)]-up[,1..a.h]
    du=u[,2..(a.h+1)]-u[,1..a.h]
    G1=xtwoi_units(a,up,1,"",0)
    dual=W*mean(xtwoi_units(a,u,1,"",0))'
    zi=G1*dual
    if(level) {
        coef=qrsolve(a.K,up:*zi-u)
        u=u+a.K*coef
        if(args()==7) shift=coef
        return(u)
    }
    coef=qrsolve(a.K,dp:*zi-du)
    du=du+a.K*coef
    for(t=1;t<=a.h;t++) {
        u[,t+1]=u[,t]+du[,t]
        if(args()==7) shift[,t+1]=shift[,t]+coef[,t]
    }
    return(u)
}

// Older saved matched IGMM results contain the final structural weight, but
// do not store the loadings. Solve just their fixed-point equations at fixed
// beta and W; corroborate the solution with a separately rebuilt weight.
real matrix xtwoi_oldmatched(struct xtwct_postdesign scalar a,real colvector b,real matrix W)
{
    real matrix base,u,du,dp,coef,gm,d,weight
    real colvector dual,tilt,sv
    real scalar j,t,gap
    base=xtwoi_u(a,b,1,J(0,1,.),0); u=base
    dp=base[,2..(a.h+1)]-base[,1..a.h]
    dual=W*mean(xtwoi_units(a,u,1,"",0))'
    for(j=1;j<=500;j++) {
        gm=xtwoi_units(a,u,1,"",0)
        tilt=gm*dual
        du=u[,2..(a.h+1)]-u[,1..a.h]
        gap=0
        for(t=1;t<=a.h;t++) {
            coef=qrsolve(a.K,du[,t]:*tilt-dp[,t])
            d=dp[,t]+a.K*coef
            gap=max((gap,max(abs(d-du[,t]))/(1+max(abs(du[,t])))))
            u[,t+1]=u[,t]+d
        }
        if(gap<1e-12) {
            gm=xtwoi_units(a,u,1,"",0)
            weight=quadcross(gm,gm)/a.n
            if(max(abs(weight*W-I(cols(W))))>1e-6) break
            return(u)
        }
    }
    errprintf("The stored matched IGMM weight could not be verified at recovered loadings. Re-estimate with the current wrapper.\n")
    _error(459)
}

void xtwoi_report(string scalar outname,real scalar recover)
{
    external struct xtwct_postdesign scalar xtwct_pd
    struct xtwct_postdesign scalar a
    string scalar ct,update,label,basis
    real scalar s,p,ascols,proj,matched,jval,ok,level,dim
    real matrix gi,G,u,table,W,up,prior,score,A,K
    real rowvector scale
    real colvector b,gamma,b1,sv,wt
    a=xtwct_pd
    b=st_matrix("e(b)")'; p=a.p
    s=st_numscalar("e(wct_steps)")
    ct=st_global("e(wct_ct_spec)")
    if(ct=="") {
        if(strpos(strlower(st_global("e(wct_route)")),"explicit")) ct="explicit_difference"
        else ct="wct"
    }
    proj=ct=="wct"
    ct=proj ? "" : (ct=="explicit_level" ? "level" : "difference")
    update=st_global("e(wct_update)")
    ascols=st_numscalar("e(wct_m_nl)")
    if(!length(ascols)) ascols=0
    if(ascols>=.) ascols=0
    matched=proj & update=="matched" & s==0 & !cols(a.L) & !ascols
    gamma=rows(b)>p ? b[(p+1)..rows(b)] : J(0,1,.)
    W=st_matrix("e(wct_W1)")
    u=xtwoi_u(a,b[1..p],proj,gamma,ct=="level")
    if(matched) {
        gamma=st_matrix("e(wct_gamma_recovered)")
        if(rows(gamma)*cols(gamma)==a.h*a.d)
            u=xtwoi_u(a,b,0,vec(gamma),0)
        else u=xtwoi_oldmatched(a,b,W)
        ct="increments"
    }
    gi=xtwoi_units(a,u,proj,ct,ascols)
    G=s==1 ? xtwoi_jac(a,proj,ct,cols(gi)) : J(0,0,.)
    jval=a.n*st_numscalar("e(f)")
    table=xtwoi_stats(gi,G,jval,rows(b)+matched*a.h*a.d,s)
    label=proj ? (matched ? "matched":"projected") : "explicit_"+ct
    st_local("jroute",label)
    if(recover & proj & !cols(a.L) & !ascols & (s>0 | matched)) {
        b1=st_matrix("e(wct_b1)")'
        for(level=matched;level<=1;level++) {
            basis=level ? "level" : "increments"
            dim=(a.h+level)*a.d
            // A reduced two-step can exist with no full-stage score metric.
            ok=(cols(a.Z)+dim<=a.n)
            if(ok & s==2) {
                up=xtwoi_u(a,b1,1,J(0,1,.),0)
                prior=xtwoi_units(a,up,1,basis,0)
                scale=sqrt(colsum(prior:^2)/a.n)
                ok=min(scale)>0 & !hasmissing(scale)
                if(ok) {
                    prior=prior:/scale
                    sv=svdsv(quadcross(prior,prior)/a.n)
                    ok=min(sv)>1e-12*max(sv)
                }
            }
            if(ok & matched) {
                // The structural score and dual depend only on differences,
                // which are known from the matched fit. At a fixed point the
                // full nuisance FOCs give K' diag(1-g_i'v) u_t = 0 at each date.
                score=xtwoi_units(a,u,1,"",0)
                wt=1:-score*(W*mean(score)')
                up=xtwoi_u(a,b,1,J(0,1,.),0)
                scale=sqrt(colsum(a.K:^2):/a.n)
                K=a.K:/scale
                A=quadcross(K,wt,K)/a.n
                sv=svdsv(A)
                ok=min(sv)>1e-12*max(sv)
                if(ok) {
                    up=up-K*lusolve(A,quadcross(K,wt,up)/a.n)
                    if(max(abs((up[,2..(a.h+1)]-up[,1..a.h])-
                              (u[,2..(a.h+1)]-u[,1..a.h])))>1e-7*(1+max(abs(u)))) ok=0
                }
            }
            else if(ok) up=xtwoi_match2(a,b,b1,W,s,level)
            if(ok) {
                gi=xtwoi_units(a,up,1,basis,0)
                G=s==1 ? xtwoi_jac(a,1,basis,cols(gi)) : J(0,0,.)
                table=table\xtwoi_stats(gi,G,jval,p+dim,s)
            }
            else table=table\(cols(a.Z)-p,(s==1 ? jval : .),.,.,.,.,.,0)
            label=label+(level ? " matched_level" : " matched_diff")
            st_local((level ? "jlevelrow" : "jrecrow"),strofreal(rows(table)))
        }
    }
    st_local("jrnames",label)
    st_matrix(outname,table)
}
end
