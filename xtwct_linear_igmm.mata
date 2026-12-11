/* Linear iterated GMM on complete panels. Fitted weights use uncentered
   panel outer products. In matched coordinates the score is (a,n), with
   a = Zperp' e and n = K' e. Profiling uses only inv(Saa) and inv(E K'K).
   Full-rank screens certify that the explicit comparator exists.
   The input cache and affine 1/2-step routines are left intact. */
capture mata: assert(xtwli_version()=="1.0.0")
if !_rc exit
mata:
struct xtwli_data {
    real scalar n,h,m,p,d,l,s
    real matrix Z,X,K,Qinv,G,preS,zt,xt,base,der
    real colvector y
    string scalar route
}
struct xtwli_metric {
    real matrix W,C,NN
}
struct xtwli_result {
    real colvector b,b1,ids,obs
    real matrix W0,W,V,V_dc,V_w,phi,phi_dc,phi_w,phi_dc_conditional,phi_w_conditional
    real matrix history,info,state
}
string scalar xtwli_version() return("1.0.0")

real matrix xtwli_spd(real matrix M, real matrix rhs, string scalar label)
{
    real colvector d,sv
    real matrix S,x
    if(hasmissing(M) | min(diagonal(M))<=0) xtwct_fail(label+": invalid Gram")
    d=1:/sqrt(diagonal(M)); S=(d:*((M+M')/2)):*d'
    sv=svdsv(S)
    if(min(sv)<=1e-12*max(sv)) xtwct_fail(label+": ill-conditioned Gram")
    x=d:*cholsolve(S,d:*rhs)
    if(hasmissing(x)) xtwct_fail(label+": failed solve")
    return(x)
}

real matrix xtwli_whitener(real matrix S,string scalar label)
{
    real matrix L
    real colvector d,v
    if(min(diagonal(S))<=0) xtwct_fail(label+": zero column")
    d=1:/sqrt(diagonal(S)); S=(d:*((S+S')/2)):*d'
    v=svdsv(S)
    if(min(v)<=1e-13*max(v)) xtwct_fail(label+": rank loss")
    L=cholesky(S)
    if(hasmissing(L)) xtwct_fail(label+": Cholesky failed")
    return(d:*lusolve(L',I(rows(L))))
}

real scalar xtwli_gap(real matrix a, real matrix b)
{
    return(max(abs(a-b):/(1:+abs(b))))
}

struct xtwli_data scalar xtwli_prepare(struct xtwct_result scalar cache,string scalar route)
{
    struct xtwli_data scalar a
    real scalar i,j,n,h,m,p,l,q
    real matrix F,T,Z,X,K,Krow,fd,S0,Zi,Di,CT,Ki
    real colvector ix
    n=cache.N; h=cache.h; a.n=n; a.h=h; a.d=cols(cache.K)
    if(!anyof(("explicit","matched","projected"),route)) xtwct_fail("unknown IGMM weight update")
    a.route=route
    K=cache.K; K=K*xtwli_whitener(cross(K,K)/n,"dated baseline")
    a.K=K
    fd=2*I(h); T=I(h)
    for(j=1;j<h;j++) {
        fd[j,j+1]=fd[j+1,j]=-1; T[j+1,j]=-1
    }
    l=(route=="matched")*h*a.d
    if(route=="explicit") {
        CT=J(n*h,h*a.d,0)
        for(i=1;i<=n;i++) CT[((i-1)*h+1)::(i*h),]=T#cache.K[i,]
        a.y=cache.Yraw; X=(cache.Xraw,CT); Z=(cache.Zraw,CT)
    }
    else {
        a.y=cache.Y; X=cache.X; Z=cache.Z
    }
    m=cols(Z); p=cols(X); q=m+l
    if(q>n) xtwct_fail("linear IGMM score covariance requires at least as many panels as joint moments")
    S0=J(m,m,0)
    for(i=1;i<=n;i++) {
        ix=((i-1)*h+1)::(i*h); Zi=Z[ix,]; S0=S0+quadcross(Zi,fd*Zi)/n
    }
    a.zt=xtwli_whitener(S0,"linear initial instrument metric")
    a.xt=xtwli_whitener(quadcross(X,X)/(n*h),"linear structural design")
    Z=Z*a.zt; X=X*a.xt; a.Z=Z; a.X=X
    a.m=m; a.p=p; a.l=l; a.s=p+l
    a.base=J(n,q,0); a.der=J(n,q*a.s,0)
    a.preS=J(q,q,0); a.G=J(q,a.s,0)
    if(l) a.Qinv=I(h)#xtwli_spd(quadcross(K,K)/n,I(a.d),"dated Gram")
    for(i=1;i<=n;i++) {
        ix=((i-1)*h+1)::(i*h)
        F=Z[ix,]; Di=-X[ix,]
        if(l) {
            Ki=I(h)#K[i,]; F=(F,Ki); Di=(Di,Ki)
        }
        a.base[i,]=(F'*a.y[ix])'
        Di=F'*Di
        for(j=1;j<=a.s;j++) a.der[i,(j-1)*q+1..j*q]=Di[,j]'
        a.G=a.G+Di/n
        a.preS=a.preS+F'*fd*F/n
    }
    return(a)
}

real matrix xtwli_units(struct xtwli_data scalar a, real colvector state)
{
    real matrix out
    real scalar j,q
    q=a.m+a.l; out=a.base
    for(j=1;j<=a.s;j++) out=out+a.der[,(j-1)*q+1..j*q]*state[j]
    return(out)
}

struct xtwli_metric scalar xtwli_metricof(struct xtwli_data scalar a, real matrix S)
{
    struct xtwli_metric scalar w
    real colvector iz,ik,d,v
    iz=1::a.m
    w.W=xtwli_spd(S[iz,iz],I(a.m),"linear structural score metric")
    if(a.l) {
        ik=(a.m+1)::(a.m+a.l); w.C=S[ik,iz]; w.NN=S[ik,ik]
        // Existence check only: the full covariance is never inverted here.
        if(min(diagonal(S))<=0) xtwct_fail("singular full CT score metric")
        d=1:/sqrt(diagonal(S)); v=svdsv((d:*S):*d')
        if(min(v)<=1e-12*max(v)) xtwct_fail("full CT score metric is singular or ill-conditioned")
    }
    return(w)
}

// Solve the derivative of the frozen-weight equations. Columns in U and
// tilt are independent directions. U = dg - (dS)v, tilt = (dG)'v.
real matrix xtwli_tangent(struct xtwli_data scalar a,struct xtwli_metric scalar w,
    real matrix U,real matrix tilt)
{
    real matrix G,R,db,nu,dual,eta
    real colvector iz,ip,ik,il
    iz=1::a.m; ip=1::a.p; G=a.G[iz,ip]; R=U[iz,]
    if(a.l) {
        il=(a.p+1)::a.s; ik=(a.m+1)::(a.m+a.l)
        nu=-a.Qinv*tilt[il,]
        R=R-w.C'*nu
    }
    db=-xtwli_spd(G'*w.W*G,tilt[ip,]+G'*w.W*R,"linear structural bread")
    if(!a.l) return(db)
    dual=w.W*(R+G*db)
    eta=a.Qinv*(w.C*dual+w.NN*nu-U[ik,])
    return(db\eta)
}

// Ordinary projected route: -dS_projection * v for each panel law direction.
// Dated OLS also acts on instruments. The mean moment and mean G terms
// vanish under the common projection at every coefficient.
real matrix xtwli_projection(struct xtwli_data scalar a,real colvector bp,
    real matrix previous,real colvector v)
{
    real scalar t,j
    real matrix out,grad,KQ
    real colvector ix,ix0,u,z,gv
    out=J(a.n,a.m,0); ix0=(0::(a.n-1))*a.h; gv=previous*v
    KQ=a.K*xtwli_spd(cross(a.K,a.K)/a.n,I(a.d),"generated projection")
    for(t=1;t<=a.h;t++) {
        ix=ix0:+t; u=a.y[ix]-a.X[ix,]*bp
        for(j=1;j<=a.m;j++) {
            z=a.Z[ix,j]; if(!max(abs(z))) continue
            grad=v[j]*previous; grad[,j]=grad[,j]+gv
            out=out+z:*(KQ*quadcross(a.K,u:*grad)/a.n)+u:*(KQ*quadcross(a.K,z:*grad)/a.n)
        }
    }
    return(out)
}

// Fixed-coordinate full moments are invariant to the invertible sample
// change of variables defining Zperp and lambda, even under reweighting.
// Only the ordinary projected procedure needs an explicit OLS weight term.
void xtwli_inference(struct xtwli_data scalar a, struct xtwli_metric scalar w,
    real colvector b,real matrix gi,real matrix gp,real colvector bp,
    real scalar initial,real scalar fixed,real matrix pw,real matrix pd,
    real matrix pcw,real matrix pcd,
    real matrix outw,real matrix outd,real matrix outcw,real matrix outcd,
    real scalar radius,real scalar cond)
{
    real scalar j,q,i,t
    real rowvector gbar
    real colvector iz,ix,v,sv
    real matrix U,T,D,feed,Du,Wdirect,Ddirect,gen,sys,fd,Ki,Fi,dc0,wc0
    q=a.m+a.l; iz=1::a.m
    gbar=mean(gi); v=J(q,1,0); v[iz]=w.W*gbar[iz]'
    T=J(a.n,a.s,0); U=gi
    for(j=1;j<=a.s;j++) T[,j]=a.der[,(j-1)*q+1..j*q]*v
    if(initial) {
        fd=2*I(a.h)
        for(t=1;t<a.h;t++) fd[t,t+1]=fd[t+1,t]=-1
        for(i=1;i<=a.n;i++) {
            ix=((i-1)*a.h+1)::(i*a.h); Fi=a.Z[ix,]
            if(a.l) Fi=(Fi,I(a.h)#a.K[i,])
            U[i,]=U[i,]-(Fi'*fd*Fi*v)'
        }
    }
    else U=U-gp:*(gp*v)
    U=U:-mean(U); T=T:-mean(T)
    dc0=xtwli_tangent(a,w,U',T')
    wc0=xtwli_tangent(a,w,gp',J(a.s,a.n,0))
    gen=J(a.s,a.n,0)
    if(!initial & a.route=="projected") {
        gen=xtwli_tangent(a,w,xtwli_projection(a,bp,gp,v)',J(a.s,a.n,0))
    }
    if(initial) {
        outw=outcw=wc0'; outd=outcd=dc0'; radius=0; cond=1
        return
    }
    Du=J(q,a.s,0)
    for(j=1;j<=a.s;j++) {
        D=a.der[,(j-1)*q+1..j*q]
        Du[,j]=-(quadcross(D,gp*v)+quadcross(gp,D*v))/a.n
    }
    feed=xtwli_tangent(a,w,Du,J(a.s,a.s,0))
    if(fixed) {
        radius=max(abs(eigenvalues(feed))); sys=I(a.s)-feed; sv=svdsv(sys)
        if(min(sv)<=1e-12*max(sv) | radius>=1 | missing(radius))
            xtwct_fail("linear IGMM fixed point is non-attracting or its derivative is singular")
        cond=max(sv)/min(sv)
        outw=lusolve(sys,wc0+gen)'; outcw=lusolve(sys,wc0)'
        outd=lusolve(sys,dc0+gen)'; outcd=lusolve(sys,dc0)'
        if(hasmissing(outw) | hasmissing(outd)) xtwct_fail("linear IGMM implicit solve failed")
    }
    else {
        outw=(wc0+gen+feed*pw')'; outd=(dc0+gen+feed*pd')'
        outcw=(wc0+feed*pcw')'; outcd=(dc0+feed*pcd')'
        radius=.; cond=.
    }
    outd=outd:-mean(outd); outcd=outcd:-mean(outcd)
}

real scalar xtwli_residual(struct xtwli_data scalar a,struct xtwli_metric scalar w,real matrix gi)
{
    real colvector iz,ip,g,v,r
    iz=1::a.m; ip=1::a.p; g=mean(gi)'; v=w.W*g[iz]
    r=a.G[iz,ip]'*v
    if(a.l) r=(r\(g[(a.m+1)..rows(g)]-w.C*v))
    return(max(abs(r))/(1+max(abs(g))))
}

struct xtwli_result scalar xtwli_compute(struct xtwct_result scalar cache,
    string scalar route,string scalar correction,real scalar cap,real scalar tol,real scalar stages)
{
    struct xtwli_data scalar a
    struct xtwli_metric scalar w,wnew
    struct xtwli_result scalar r
    real matrix S,Sn,gi,gp,history,wout,dout,cwout,cdout,pw,pd,pcw,pcd,tx
    real colvector b,bp,g,v
    real scalar j,db,dw,foc,obj,rad,cond,finished,needif
    if(cap<2 | tol<=0 | tol>=1 | stages<0 | stages>cap) xtwct_fail("invalid linear IGMM stage/tolerances")
    if(!anyof(("w","dc"),correction)) xtwct_fail("linear IGMM requires wc or dc")
    a=xtwli_prepare(cache,route); S=a.preS; w=xtwli_metricof(a,S)
    r.W0=a.zt*w.W*a.zt'
    bp=J(a.s,1,0); gp=J(0,0,.); pw=pd=pcw=pcd=J(0,0,.)
    history=J(cap,5,.); finished=0; rad=cond=.
    for(j=1;j<=cap;j++) {
        b=xtwli_tangent(a,w,mean(a.base)',J(a.s,1,0))
        gi=xtwli_units(a,b)
        if(j==1) {
            gp=gi; r.b1=(a.xt*b[1..a.p])[1..cache.p]
        }
        db=xtwli_gap(b,bp); g=mean(gi)'; v=w.W*g[1..a.m]
        obj=g[1..a.m]'*v
        // A prescribed final stage only depends on its incoming covariance.
        if(stages!=j) {
            Sn=quadcross(gi,gi)/a.n; wnew=xtwli_metricof(a,Sn)
            dw=xtwli_gap(wnew.W,w.W)
            if(a.l) dw=max((dw,xtwli_gap(wnew.C,w.C),xtwli_gap(wnew.NN,w.NN)))
            foc=xtwli_residual(a,wnew,gi)
        }
        else {
            dw=.; foc=xtwli_residual(a,w,gi)
        }
        history[j,]=(j,obj,db,dw,foc)
        if(stages==j) finished=1
        if(stages==0 & j>=2 & db<=tol & dw<=tol & foc<=tol) {
            finished=1; w=wnew
        }
        if(stages | finished) {
            if(finished & stages==0) {
                gp=gi; bp=b
            }
            xtwli_inference(a,w,b,gi,gp,bp,j==1,(stages==0),pw,pd,pcw,pcd,
                wout,dout,cwout,cdout,rad,cond)
        }
        if(finished) break
        if(stages) {
            pw=wout; pd=dout; pcw=cwout; pcd=cdout
        }
        bp=b; gp=gi; w=wnew
    }
    if(!finished) xtwct_fail("linear IGMM iteration cap before joint coefficient, weight and rebuilt equations converged")
    g=mean(gi)'; obj=g[1..a.m]'*w.W*g[1..a.m]
    r.state=b; r.b=a.xt*b[1..a.p]
    r.phi_w=wout[,1..a.p]*a.xt'; r.phi_dc=dout[,1..a.p]*a.xt'
    r.phi_dc_conditional=cdout[,1..a.p]*a.xt'; r.phi_w_conditional=cwout[,1..a.p]*a.xt'
    r.V_w=quadcross(r.phi_w,r.phi_w)/a.n^2
    r.V_dc=quadcross(r.phi_dc,r.phi_dc)/a.n^2
    if(correction=="dc") {
        r.phi=r.phi_dc; r.V=r.V_dc
    }
    else {
        r.phi=r.phi_w; r.V=r.V_w
    }
    if(hasmissing(r.V) | min(diagonal(r.V))<=0) xtwct_fail("linear IGMM returned invalid covariance")
    r.W=a.zt*w.W*a.zt'; r.ids=cache.ids; r.obs=cache.obs
    r.history=history[1..j,]; r.info=(a.n,a.h,a.m,a.d,obj,j,foc,db,dw,rad,cond)
    return(r)
}

xtwli_last=xtwli_result()

// Recover normalized level loadings for reporting after a matched fit.
// Iteration uses the reconstructed residual even when these absolute
// coefficients are not requested. The retained raw minus projected FD
// histories supply the corresponding dated OLS fitted values.
real colvector xtwli_gamma(struct xtwct_result scalar c,struct xtwli_result scalar r)
{
    real matrix L
    real colvector ix,fit,coef,levels,level
    real scalar t,d,p
    d=c.d; p=c.p
    if(rows(r.state)!=p+c.h*d | rows(r.b)!=p)
        xtwct_fail("dated loading recovery requires the matched WCT joint state")
    L=xtwli_whitener(quadcross(c.K,c.K)/c.N,"dated baseline")
    fit=(c.Yraw-c.Y)-(c.Xraw-c.X)*r.b
    levels=J(c.h*d,1,.); level=J(d,1,0)
    for(t=1;t<=c.h;t++) {
        ix=(0::(c.N-1))*c.h:+t
        coef=L*(L'*quadcross(c.K,fit[ix])/c.N-r.state[p+(t-1)*d+1..p+t*d])
        level=level+coef
        levels[(t-1)*d+1..t*d]=level
    }
    return(levels)
}

void xtwli_from_cache(string scalar route,string scalar correction,real scalar cap,real scalar tol,
    string scalar bn,string scalar vn,string scalar b1n,string scalar w0n,string scalar wn,
    string scalar infon,string scalar histn)
{
    external struct xtwct_result scalar xtwct_last
    external struct xtwli_result scalar xtwli_last
    xtwli_last=xtwli_compute(xtwct_last,route,correction,cap,tol,0)
    st_matrix(bn,xtwli_last.b'); st_matrix(vn,xtwli_last.V)
    st_matrix(b1n,xtwli_last.b1'); st_matrix(w0n,xtwli_last.W0); st_matrix(wn,xtwli_last.W)
    st_matrix(infon,xtwli_last.info); st_matrix(histn,xtwli_last.history)
}
end
