/* CT Wald. Parameter contrasts are changes from the first modeled level date.
   The matched route uses a fixed affine coordinate change and the same
   reduced tangent as estimation, including the nuisance rows of that tangent. */
mata:
string scalar xtwct_cw_version() return("1.2.0")

real matrix xtwct_cw_rows(real scalar n, real scalar t, real scalar dates)
{
    return((0::(n-1)):*dates:+t)
}

void xtwct_cw_post(real colvector b, real matrix V, string scalar bn,
                    string scalar vn, string scalar stat)
{
    real colvector x
    if (rows(b)!=rows(V) | cols(V)!=rows(b) | hasmissing(b) | hasmissing(V))
        xtwct_fail("incomplete CT loading contrasts or contrast covariance")
    x=xtwli_spd(V,b,"CT Wald contrast covariance")
    st_matrix(bn,b')
    st_matrix(vn,(V+V')/2)
    st_numscalar(stat,quadcross(b,x))
}

void xtwct_cw_explicit(real scalar p, real scalar d, real scalar h, real scalar level,
                     real colvector selected, string scalar bn, string scalar vn, string scalar stat)
{
    real matrix R
    real scalar j,s
    real colvector ix
    s=rows(selected)
    R=J(h*s,p+(h+level)*d,0)
    for (j=1;j<=h;j++) {
        ix=(j-1)*s:+(1::s)
        R[ix,(j-1+level)*d+p:+selected]=I(s)
        if (level) R[ix,p:+selected]=-I(s)
    }
    xtwct_cw_post(R*st_matrix("e(b)")',R*st_matrix("e(V)")*R',bn,vn,stat)
}

// Propagate the influence of both the dated projection and the structural
// estimator into a single panel row before taking outer products.
void xtwct_cw_projection(real matrix K, real matrix Pi, real colvector yp,
                         real matrix Xp, real matrix phi, real colvector selected,
                         string scalar bn, string scalar vn, string scalar stat)
{
    real scalar n,d,h,j,s
    real matrix KQi,px,ifc,change
    real colvector b,hc,t0,t,du,ix
    n=rows(K); d=cols(K); h=rows(yp)/n-1; b=st_matrix("e(b)")'
    KQi=xtwli_spd(quadcross(K,K)/n,K',"CT projection Gram")'
    s=rows(selected); KQi=KQi[,selected]
    if (rows(phi)!=n | cols(phi)!=rows(b)) xtwct_fail("structural influence dimensions")
    if (xtwli_gap(quadcross(phi,phi)/n^2,st_matrix("e(V)"))>1e-8)
        xtwct_fail("cached panel contributions disagree with posted covariance")
    t0=xtwct_cw_rows(n,1,h+1)
    hc=J(h*s,1,.); ifc=J(n,h*s,.)
    for (j=1;j<=h;j++) {
        t=xtwct_cw_rows(n,j+1,h+1)
        ix=(j-1)*s:+(1::s)
        change=Pi[j*d:+selected,]-Pi[selected,]
        px=change[,2..cols(Pi)]
        hc[ix]=change[,1]-px*b
        du=yp[t]-yp[t0]-(Xp[t,]-Xp[t0,])*b
        ifc[,ix]=du:*KQi-phi*px'
    }
    xtwct_cw_post(hc,quadcross(ifc,ifc)/n^2,bn,vn,stat)
}

// At fixed structural coefficients the first-order condition for lambda
// in orthogonal coordinates involves only the nuisance / structural cross
// moment and the inverse structural metric. The nuisance block is dated.
real colvector xtwct_cw_state(struct xtwli_data scalar a, struct xtwli_metric scalar w,
                               real colvector beta)
{
    real colvector state,g
    state=lusolve(a.xt,beta)\J(a.l,1,0)
    g=mean(xtwli_units(a,state))'
    state[(a.p+1)..a.s]=a.Qinv*(w.C*(w.W*g[1..a.m])-g[(a.m+1)..(a.m+a.l)])
    return(state)
}

void xtwct_cw_matched(real matrix K, real colvector y, real matrix X,
                      real colvector yp, real matrix Xp, real matrix Zp, real matrix Pi,
                      real scalar steps, string scalar corr, real colvector selected,
                      string scalar bn, string scalar vn, string scalar stat)
{
    struct xtwct_result scalar cache
    struct xtwli_data scalar a
    struct xtwli_result scalar old
    struct xtwli_metric scalar w
    real colvector fd,b1,b,state1,state,idx,ctrows,contrast,sumlevel
    real matrix gp,gi,mw,md,cw,cd,pw,pd,pcw,pcd,empty,phi,phib
    real matrix L,px,change,ifcur,iflevel,ifc,V
    real scalar n,p,d,h,t,radius,condition,s
    n=rows(K); p=cols(X); d=cols(K); h=rows(y)/n-1
    fd=selectindex(mod((1::rows(y)):-1,h+1):!=0)
    cache.N=n; cache.h=h; cache.p=p; cache.d=d; cache.m=cols(Zp); cache.K=K
    cache.Z=Zp; cache.X=Xp[fd,]-Xp[fd:-1,]; cache.Y=yp[fd]-yp[fd:-1]
    cache.Xraw=X[fd,]-X[fd:-1,]; cache.Yraw=y[fd]-y[fd:-1]
    a=xtwli_prepare(cache,"matched")
    w=xtwli_metricof(a,a.preS)
    b1=st_matrix("e(wct_b1)")'; b=st_matrix("e(b)")'
    state1=xtwct_cw_state(a,w,b1); gp=xtwli_units(a,state1)
    empty=J(0,0,.)
    if (steps!=0) {
        xtwli_inference(a,w,state1,gp,gp,state1,1,0,empty,empty,empty,empty,
                        pw,pd,pcw,pcd,radius,condition)
        if (steps==1) {
            state=state1
            phi=pw
        }
        else {
            w=xtwli_metricof(a,quadcross(gp,gp)/n)
            state=xtwct_cw_state(a,w,b)
            gi=xtwli_units(a,state)
            if (corr=="uncorrected")
                phi=xtwli_tangent(a,w,gp',J(a.s,n,0))'
            else {
                xtwli_inference(a,w,state,gi,gp,state1,0,0,pw,pd,pcw,pcd,
                                mw,md,cw,cd,radius,condition)
                phi=(corr=="w" ? mw : md)
            }
        }
    }
    else {
        state=st_matrix("e(wct_matched_state)")
        if (rows(state)==0) {
            // Old .ster files predate the persisted nuisance state. Only the
            // profiled reduced iterations are replayed in this compatibility branch.
            old=xtwli_compute(cache,"matched",corr,st_numscalar("e(wct_igmmiterate)"),
                             st_numscalar("e(wct_igmmeps)"),0)
            state=old.state
        }
        if (rows(state)!=a.s | cols(state)!=1) xtwct_fail("invalid saved nuisance state")
        gi=xtwli_units(a,state)
        w=xtwli_metricof(a,quadcross(gi,gi)/n)
        xtwli_inference(a,w,state,gi,gi,state,0,1,empty,empty,empty,empty,
                        mw,md,cw,cd,radius,condition)
        phi=(corr=="w" ? mw : md)
    }
    phib=phi[,1..p]*a.xt'
    if (xtwli_gap(b,a.xt*state[1..p])>1e-8 |
        xtwli_gap(quadcross(phib,phib)/n^2,st_matrix("e(V)"))>1e-8)
        xtwct_fail("matched nuisance recovery disagrees with stored structural fit")

    // Select the reported rows only after accounting for the complete
    // nuisance tangent. Whitening can mix tested and untested columns.
    L=xtwli_whitener(quadcross(K,K)/n,"dated baseline")
    s=rows(selected); L=L[selected,]
    sumlevel=J(s,1,0); iflevel=J(n,s,0)
    contrast=J(h*s,1,.); ifc=J(n,h*s,.)
    for (t=1;t<=h;t++) {
        ctrows=(t-1)*d:+selected
        change=Pi[ctrows:+d,]-Pi[ctrows,]
        idx=(p+(t-1)*d+1)::(p+t*d)
        px=change[,2..cols(Pi)]
        sumlevel=sumlevel+change[,1]-px*b-L*state[idx]
        // Coordinate change held fixed during linearization. The influence
        // of the CT projections is already in the system's nuisance rows.
        ifcur=-phib*px'-phi[,idx]*L'
        iflevel=iflevel+ifcur
        idx=(t-1)*s:+(1::s)
        contrast[idx]=sumlevel; ifc[,idx]=iflevel
    }
    V=quadcross(ifc,ifc)/n^2
    xtwct_cw_post(contrast,V,bn,vn,stat)
}
end
