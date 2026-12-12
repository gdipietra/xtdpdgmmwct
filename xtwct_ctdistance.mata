/* One augmented CT moment system and one efficient weight for both minima.
   Terminal AS products are affine in all earlier loadings conditional on
   the structural parameters and the terminal loading. Profile those earlier
   loadings by QR at every trial point. Linear systems require only two QR
   projections. No fit of the explicit model or covariance correction is run. */
mata:
struct xtwct_dist_data {
    real scalar n, T, p, d, m, a, saturated, pooled
    real matrix design, F, G, curvature, weightroot
    real colvector y, g0, tested
}

real scalar xtwct_dist_version() return(3)

void xtwct_dist_error(string scalar message)
{
    errprintf("CT distance: %s\n",message)
    _error(459)
}

// C gives (design*C)'(design*C)=I. Scale columns before assessing rank.
real matrix xtwct_dist_qr(real matrix design, | real scalar trial)
{
    real matrix work, R
    real rowvector norms, tau
    real colvector sv
    if(args()<2) trial=0
    if (rows(design)<cols(design)) {
        if(trial) return(J(0,0,.))
        xtwct_dist_error("insufficient rows for the joint rank")
    }
    norms=sqrt(colsum(design:^2))
    if (min(norms)<=0 | hasmissing(norms)) {
        if(trial) return(J(0,0,.))
        xtwct_dist_error("zero or missing joint column")
    }
    work=design:/norms
    _hqrd(work,tau,R)
    sv=svdsv(R)
    if (min(sv)<=1e-10*max(sv)) {
        if(trial) return(J(0,0,.))
        xtwct_dist_error("rank-deficient or ill-conditioned joint system")
    }
    return((1:/norms'):*lusolve(R,I(cols(R))))
}

real matrix xtwct_dist_ls(real matrix X, real matrix Y, | real scalar trial)
{
    real matrix C
    if(args()<3) trial=0
    C=xtwct_dist_qr(X,trial)
    if(!rows(C)) return(J(0,cols(Y),.))
    return(C*quadcross(X*C,Y))
}

struct xtwct_dist_data scalar xtwct_dist_build(struct xtwct_postdesign scalar pd,
    real scalar saturated, real scalar nas, real scalar pooled)
{
    struct xtwct_dist_data scalar a
    real scalar i,t,j,s,n,T,d,p,k,h,fd,first
    real matrix CT, D, DX, XT, H
    real colvector ix,ix0,di,dy,yt
    n=pd.n; h=pd.h; T=h+1; p=pd.p; d=pd.d; fd=cols(pd.Z)
    a.n=n; a.T=T; a.p=p; a.d=d; a.a=nas; a.saturated=saturated; a.pooled=pooled
    a.tested=2::d
    first=2-saturated; k=(T-first+1)*d
    if(fd+cols(pd.L)+k+nas>n) xtwct_dist_error("more full moment coordinates than panels")
    CT=J(n*T,k,0); D=(J(h,1,0),I(h))-(I(h),J(h,1,0)); ix0=(0::(n-1))*T
    for(t=first;t<=T;t++) CT[ix0:+t,(t-first)*d+1..(t-first+1)*d]=pd.K
    a.design=(pd.X,CT); a.y=pd.y
    a.F=(J(n*T,fd,0),pd.L,CT)
    a.m=cols(a.F); s=p+k
    for(i=1;i<=n;i++) {
        ix=(i-1)*T:+(1::T); di=(i-1)*h:+(1::h)
        a.F[ix,1..fd]=D'*pd.Z[di,]
        if(!saturated) a.F[ix,fd+cols(pd.L)+1..a.m]=D'*(D*CT[ix,])
    }
    a.g0=(quadcross(a.F,a.y)/n\J(nas,1,0))
    a.G=(-quadcross(a.F,a.design)/n\J(nas,s,0))
    a.curvature=J(nas*s,s,0)
    if(nas) {
        XT=a.design[ix0:+T,]; yt=a.y[ix0:+T]
        for(t=2;t<T;t++) {
            j=pooled ? 1 : t-1
            ix=ix0:+t; dy=a.y[ix]-a.y[ix:-1]; DX=a.design[ix,]-a.design[ix:-1,]
            a.g0[a.m+j]=a.g0[a.m+j]+quadcross(yt,dy)/n
            a.G[a.m+j,]=a.G[a.m+j,]-(quadcross(yt,DX)+quadcross(dy,XT))/n
            H=quadcross(XT,DX)/n
            di=(j-1)*s:+(1::s)
            a.curvature[di,]=a.curvature[di,]+H+H'
        }
    }
    return(a)
}

real matrix xtwct_dist_scores(struct xtwct_dist_data scalar a, real colvector eta)
{
    real matrix gi
    real scalar i,t,j
    real colvector ix0,ix,u,ut
    u=a.y-a.design*eta
    gi=J(a.n,a.m+a.a,0)
    for(i=1;i<=a.n;i++) {
        ix=(i-1)*a.T:+(1::a.T)
        gi[i,1..a.m]=quadcross(u[ix],a.F[ix,])
    }
    if(a.a) {
        ix0=(0::(a.n-1))*a.T
        ut=u[ix0:+a.T]
        for(t=2;t<a.T;t++) {
            j=a.m+(a.pooled ? 1 : t-1)
            gi[,j]=gi[,j]+ut:*(u[ix0:+t]-u[ix0:+t-1])
        }
    }
    return(gi)
}

// Return moments and Jacobian already whitened by the same inverse score Gram.
void xtwct_dist_eval(struct xtwct_dist_data scalar a,real colvector b,
    real colvector g,real matrix G)
{
    real scalar j,k
    real colvector v,ix
    k=rows(b); g=a.g0+a.G*b; G=a.G
    for(j=1;j<=a.a;j++) {
        ix=(j-1)*k:+(1::k); v=a.curvature[ix,]*b
        g[a.m+j]=g[a.m+j]+quadcross(b,v)/2
        G[a.m+j,]=G[a.m+j,]+v'
    }
    g=a.weightroot'*g; G=a.weightroot'*G
}

// The raw level coefficient path allowed by a model is b=U*z+V*v.
// Intercepts and untested loadings remain unrestricted at every date.
// A tested column has one common loading in saturated levels and zero
// coefficients under the first-date normalization.
void xtwct_dist_basis(struct xtwct_dist_data scalar a,real scalar restricted,
    real matrix U,real matrix V)
{
    real scalar p,d,dates,t,k,early
    real colvector free, selected, dated
    real matrix eye, common
    p=a.p; d=a.d; dates=a.T-1+a.saturated; k=p+dates*d
    eye=I(k); U=eye[,1..p]
    if(!restricted) {
        if(a.a) {
            U=(U,eye[,k-d+1..k]); V=eye[,p+1..k-d]
        }
        else V=eye[,p+1..k]
        return
    }
    selected=a.tested
    free=J(d,1,1)
    free[selected]=J(rows(selected),1,0)
    free=selectindex(free)
    early=dates-(a.a>0)
    dated=(J(early,1,1)#free):+((0::(early-1))#J(rows(free),1,d))
    V=eye[,p:+dated]
    // Each free terminal coefficient enters both the AS residual and the
    // profiled Jacobian. A common level loading also enters that residual.
    if(a.a) U=(U,eye[,k-d:+free])
    if(a.saturated) {
        common=J(k,rows(selected),0)
        for(t=1;t<=dates;t++)
            common[p+(t-1)*d:+selected,]=I(rows(selected))
        if(a.a) U=(U,common)
        else V=(V,common)
    }
}

// At fixed z the moment vector is exactly affine in v, also with AS.
real scalar xtwct_dist_at(struct xtwct_dist_data scalar a,real matrix U,
    real matrix V,real colvector z,real colvector b,real colvector g,real matrix G)
{
    real colvector v
    b=U*z
    xtwct_dist_eval(a,b,g,G)
    v=xtwct_dist_ls(G*V,g,a.a>0)
    if(!rows(v)) return(.)
    b=b-V*v
    xtwct_dist_eval(a,b,g,G)
    return(quadcross(g,g))
}

real colvector xtwct_dist_solve(struct xtwct_dist_data scalar a,real scalar restricted,
    real colvector pilot,real scalar Jval,real scalar nouter)
{
    real matrix U,V,G,B,C,QV,Jz,H,Huv,Hv,Hred,Gnext
    real colvector z,b,g,grad,dir,next,bnext,gnext,ix,wg
    real scalar it,k,j,objective,trial,step,slope,score,found
    xtwct_dist_basis(a,restricted,U,V)
    nouter=cols(U)
    if(!a.a) {
        B=a.weightroot'*a.G; g=a.weightroot'*a.g0
        QV=B*V*xtwct_dist_qr(B*V)
        Jz=B*U-QV*quadcross(QV,B*U)
        z=-xtwct_dist_ls(Jz,g-QV*quadcross(QV,g))
        Jval=a.n*xtwct_dist_at(a,U,V,z,b,g,G)
        return(b)
    }
    z=xtwct_dist_ls(U,pilot)
    k=rows(pilot)
    for(it=1;it<=120;it++) {
        objective=xtwct_dist_at(a,U,V,z,b,g,G)
        if(missing(objective)) return(J(0,1,.))
        C=xtwct_dist_qr(G*V,1)
        if(!rows(C)) return(J(0,1,.))
        QV=G*V*C
        Jz=G*U-QV*quadcross(QV,G*U)
        C=xtwct_dist_qr(Jz,1)
        if(!rows(C)) return(J(0,1,.))
        H=quadcross(G,G); wg=a.weightroot*g
        for(j=1;j<=a.a;j++) {
            ix=(j-1)*k:+(1::k)
            H=H+wg[a.m+j]*a.curvature[ix,]
        }
        Huv=U'*H*V; Hv=V'*H*V
        Hred=C'*(U'*H*U-Huv*cholsolve(Hv,Huv'))*C
        grad=C'*quadcross(Jz,g)
        score=max(abs(grad))
        if(score<=1e-10) {
            if(hasmissing(cholesky((Hred+Hred')/2))) return(J(0,1,.))
            Jval=a.n*objective
            return(b)
        }
        dir=-cholsolve((Hred+Hred')/2,grad)
        if(hasmissing(dir)) dir=-grad
        slope=quadcross(dir,grad)
        if(slope>=0 | hasmissing(dir)) return(J(0,1,.))
        dir=C*dir; step=1; found=0
        for(j=1;j<=55;j++) {
            next=z+step*dir
            trial=xtwct_dist_at(a,U,V,next,bnext,gnext,Gnext)
            if(!missing(trial)) {
                if(trial<=objective+0.0002*step*slope |
                   (abs(trial-objective)<=16*epsilon(1)*(1+objective) &
                    max(abs(C'*quadcross(Gnext*U,gnext)))<0.9*score)) {
                    found=1
                    break
                }
            }
            step=step/2
        }
        if(!found) return(J(0,1,.))
        z=next
    }
    return(J(0,1,.))
}

// AS is nonlinear and two regular local minima can produce different distances.
// Compare the fitted start, a neutral start, and the linearly identified start.
real colvector xtwct_dist_best(struct xtwct_dist_data scalar a,real scalar restricted,
    real colvector pilot,real scalar Jval,real scalar nouter)
{
    real colvector candidate,b,linear,g,z
    real matrix U,V,B,starts,Jv,Ju,Qv,C
    real scalar j,test
    if(!a.a) return(xtwct_dist_solve(a,restricted,pilot,Jval,nouter))
    xtwct_dist_basis(a,restricted,U,V)
    B=a.weightroot[1..a.m,]'
    Ju=B*a.G[1..a.m,]*U; Jv=B*a.G[1..a.m,]*V; g=B*a.g0[1..a.m]
    starts=(pilot,J(rows(pilot),1,0))
    C=xtwct_dist_qr(Jv,1)
    if(rows(C)) {
        Qv=Jv*C
        z=-xtwct_dist_ls(Ju-Qv*quadcross(Qv,Ju),g-Qv*quadcross(Qv,g),1)
        if(rows(z)) {
            linear=U*z-V*C*quadcross(Qv,g+Ju*z)
            starts=(starts,linear)
        }
    }
    b=J(0,1,.); Jval=.
    for(j=1;j<=cols(starts);j++) {
        test=.
        candidate=xtwct_dist_solve(a,restricted,starts[,j],test,nouter)
        if(rows(candidate) & test<Jval) {
            b=candidate; Jval=test
        }
    }
    if(!rows(b)) xtwct_dist_error("no regular AS profile minimum at the tested starts")
    return(b)
}

// Dated fitted values for y-X*theta are recoverable without a GMM re-fit.
real colvector xtwct_dist_pilot(struct xtwct_postdesign scalar pd,
    real colvector theta,real scalar saturated)
{
    real colvector g
    g=pd.Pi*(1\-theta)
    if(!saturated)
        g=g[pd.d+1..rows(g)]-(J(pd.h,1,1)#g[1..pd.d])
    return(theta\g)
}

// The affine criterion is globally convex on the certified full-rank domain.
// Test a posted slope or full coefficient path in the orthonormal score
// directions. A failed trial reuses the same QR factors for the exact minimum.
real colvector xtwct_dist_affine_u(struct xtwct_dist_data scalar a,real colvector posted,
    real scalar Jval,real scalar reused,real scalar reusedload)
{
    real matrix G,Ju,Jv,Cu,Cv,Qu,Qv
    real colvector g,theta,resid,eta,gp
    g=a.weightroot'*a.g0; G=a.weightroot'*a.G
    Ju=G[,1..a.p]; Jv=G[,a.p+1..cols(G)]
    Cv=xtwct_dist_qr(Jv); Qv=Jv*Cv
    Ju=Ju-Qv*quadcross(Qv,Ju); Cu=xtwct_dist_qr(Ju); Qu=Ju*Cu
    reused=0; reusedload=0
    if(rows(posted)==cols(G)) {
        resid=g+G*posted
        if(max(abs((quadcross(Qu,resid)\quadcross(Qv,resid))))<=1e-11) {
            reused=reusedload=1
            Jval=a.n*quadcross(resid,resid)
            return(posted)
        }
    }
    theta=posted[1..a.p]
    gp=g-Qv*quadcross(Qv,g)
    if(max(abs(quadcross(Qu,gp+Ju*theta)))<=1e-11) reused=1
    else theta=-Cu*quadcross(Qu,gp)
    eta=(theta\-Cv*quadcross(Qv,g+G[,1..a.p]*theta))
    resid=g+G*eta; Jval=a.n*quadcross(resid,resid)
    return(eta)
}

// Earlier saved matched IGMM fits did not serialize the recovered loading.
// With the reported structural parameter held fixed, update only that affine
// nuisance block. Check the structural equation as well before accepting it.
real colvector xtwct_dist_matched(struct xtwct_dist_data scalar a,real colvector start)
{
    real colvector eta, previous, ix, g
    real matrix W,G
    real scalar it
    eta=start; ix=(a.p+1)::rows(eta)
    for(it=1;it<=500;it++) {
        previous=eta
        W=xtwct_dist_qr(xtwct_dist_scores(a,eta)/sqrt(a.n))'
        G=W*a.G; g=W*a.g0
        eta[ix]=-xtwct_dist_ls(G[,ix],g+G[,1..a.p]*eta[1..a.p])
        if(max(abs(eta-previous):/(1:+abs(previous)))<=1e-11) {
            W=xtwct_dist_qr(xtwct_dist_scores(a,eta)/sqrt(a.n))'
            G=W*a.G; g=W*(a.g0+a.G*eta)
            if(max(abs(quadcross(G*xtwct_dist_qr(G),g)))<=1e-8) return(eta)
        }
    }
    xtwct_dist_error("could not recover the saved matched fixed point")
    return(eta)
}

void xtwct_dist_run(string scalar summary,string scalar un,string scalar re,
    | real colvector indices)
{
    external struct xtwct_postdesign scalar xtwct_pd
    struct xtwct_dist_data scalar a
    real colvector pilot,b,gamma,bu,br,cu,posted,common
    real matrix W,gi
    real scalar saturated,pooled,nas,JU,JR,JU2,df,nu,nr,steps,delta,reused,reusedload
    string scalar spec,label,ctrequest
    spec=st_global("e(wct_ct_spec)"); steps=st_numscalar("e(wct_steps)")
    nas=st_numscalar("e(wct_m_nl)")
    if(!length(nas)) nas=0
    else if(missing(nas)) nas=0
    pooled=st_numscalar("e(wct_as_collapsed)")
    if(!length(pooled)) pooled=0
    else pooled=(pooled==1)
    saturated=(spec=="explicit_level" | (spec=="wct" & cols(xtwct_pd.L)>0))
    ctrequest=st_local("ct_request")
    if(ctrequest!="") saturated=(ctrequest=="level")
    a=xtwct_dist_build(xtwct_pd,saturated,nas,pooled)
    if(args()==4) a.tested=indices:+1
    b=st_matrix("e(b)")'
    if(steps==0) {
        if(rows(b)==cols(a.design)) {
            pilot=b; label="joint IGMM final coefficients"
        }
        else {
            gamma=vec(st_matrix("e(wct_gamma_recovered)"))
            if(st_global("e(wct_update)")=="matched" & !saturated) {
                if(rows(gamma)==(a.T-1)*a.d & !hasmissing(gamma)) pilot=(b\gamma)
                else pilot=xtwct_dist_matched(a,xtwct_dist_pilot(xtwct_pd,b,saturated))
                label="matched IGMM recovered final loadings"
            }
            else if(st_global("e(wct_update)")=="matched" & saturated &
                    rows(gamma)==(a.T-1)*a.d & !hasmissing(gamma)) {
                pilot=xtwct_dist_pilot(xtwct_pd,b[1..a.p],1)
                common=pilot[a.p+1..a.p+a.d]
                pilot=(b\common\gamma+(J(a.T-1,1,1)#common))
                label="matched IGMM dated contrasts and projected common loading"
            }
            else {
                pilot=xtwct_dist_pilot(xtwct_pd,b[1..a.p],saturated)
                label="IGMM structural fit and dated projection loadings"
            }
        }
    }
    else {
        pilot=xtwct_dist_pilot(xtwct_pd,st_matrix("e(wct_b1)")'[1..a.p],saturated)
        label="linear preliminary fit and recovered loadings"
        // For normalized CT combined with level instruments the first-stage
        // conditional loading need not be its projection. Profile it at the
        // stored first-stage slope using the actual joint unadjusted metric.
        if(!saturated & cols(xtwct_pd.L)>0) {
            W=xtwct_dist_qr(a.F/sqrt(a.n))'
            pilot[a.p+1..rows(pilot)]=-xtwct_dist_ls(W*a.G[1..a.m,a.p+1..rows(pilot)],
                W*(a.g0[1..a.m]+a.G[1..a.m,1..a.p]*pilot[1..a.p]))
            label="linear preliminary fit and profiled loading"
        }
    }
    gi=xtwct_dist_scores(a,pilot)
    a.weightroot=xtwct_dist_qr(gi/sqrt(a.n))
    reused=reusedload=0
    if(!a.a) {
        nu=a.p; posted=b
        if(steps==0 & st_global("e(wct_update)")=="matched") posted=pilot
        bu=xtwct_dist_affine_u(a,posted,JU,reused,reusedload)
    }
    else bu=xtwct_dist_best(a,0,pilot,JU,nu)
    br=xtwct_dist_best(a,1,bu,JR,nr)
    // The restricted solution is feasible in the unrestricted objective.
    // Check its branch as a second start if the observed ordering fails.
    if(JU>JR & a.a) {
        JU2=.
        cu=xtwct_dist_solve(a,0,br,JU2,nu)
        if(rows(cu) & JU2<JU) {
            bu=cu; JU=JU2
        }
    }
    delta=JR-JU; df=(a.T-1)*rows(a.tested)
    if(delta < -1e-8*(1+abs(JU)+abs(JR))) xtwct_dist_error("restricted criterion below unrestricted")
    st_matrix(summary,(max((0,delta)),df,JU,JR,a.m+a.a,nu,nr,reused,reusedload))
    st_matrix(un,bu'); st_matrix(re,br')
    st_local("ct_system",saturated ? "explicit level CT" : "normalized difference CT")
    st_local("weight_source",label)
}
end
