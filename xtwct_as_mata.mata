/* FD AB, level instruments and terminal AS (dated or summed), common dated OLS.
   Each panel has h FD equations. The final FD date supplies no AS coordinate.
   This engine differentiates the projected estimator with respect to panel mass. */
capture mata: assert(xtwas_version()=="1.4.0")
if !_rc exit
capture mata: assert(anyof(("1.0.0","1.1.0","1.2.0","1.2.1","1.3.0"),xtwas_version()))
if !_rc {
    * Retire only the enumerated symbols in the previously loaded project module.
    capture mata: mata drop xtwas_last
    foreach symbol in check_stages mark_sample level_from_stata raw_from_stata from_stata post level_design ///
        fit_raw qr_basis fit driver influence feedback prelim projweight minimize stationarity ///
        bread units mean prepare general spd error version result eval data {
        capture mata: mata drop xtwas_`symbol'()
    }
}
mata:
struct xtwas_data {
    real scalar n,h,p,m,q
    real colvector y,g0
    real matrix X,Z,K,terminal,KQi,ab0,abD,G0,curvature,S0,W0,levelF,levelYX
}
struct xtwas_eval {
    real colvector g
    real matrix G,gi,D
}
struct xtwas_result {
    real scalar N,h,p,q,d,steps,objective,foc,stepchange,wchange,radius,condition
    real colvector b,b1,ids,obs
    real matrix phi,V,phi_robust,V_robust,W0,W,H,B,history
    real matrix phi_w_conditional,V_w_conditional,phi_w_generated,V_w_generated
    real matrix phi_dc_conditional,V_dc_conditional,phi_conventional,V_conventional
}
string scalar xtwas_version() return("1.4.0")

void xtwas_error(string scalar message)
{
    errprintf("AB+AS: %s\n",message)
    _error(3498)
}

// Solve SPD systems after normalizing their diagonal. Deficient systems fail.
real matrix xtwas_spd(real matrix A, real matrix rhs, string scalar name)
{
    real colvector d,sv
    real matrix C,answer
    if (rows(A)!=cols(A) | hasmissing(A) | min(diagonal(A))<=0)
        xtwas_error(name+": invalid diagonal")
    d=1:/sqrt(diagonal(A))
    C=(d:*((A+A')/2)):*d'
    if (rank(C)<rows(C)) xtwas_error(name+": deficient rank")
    sv=svdsv(C)
    if(min(sv)<=1e-12*max(sv)) xtwas_error(name+": ill-conditioned diagonal-normalized system")
    answer=d:*cholsolve(C,d:*rhs)
    if (hasmissing(answer)) xtwas_error(name+": positive-definite solve failed")
    return(answer)
}

// H-B generally has no symmetry. Refuse rank loss and check the actual solve.
real matrix xtwas_general(real matrix A, real matrix rhs)
{
    real matrix x
    if (hasmissing(A) | rank(A)<rows(A)) xtwas_error("singular fixed-point Jacobian")
    x=lusolve(A,rhs)
    if (hasmissing(x) | norm(A*x-rhs,1)>1e-10*(1+norm(A,1)*norm(x,1)+norm(rhs,1)))
        xtwas_error("unstable fixed-point solve")
    return(x)
}

struct xtwas_data scalar xtwas_prepare(real colvector y,real matrix X,real matrix Z,
    real matrix K,real matrix terminal, | real scalar collapsed, real matrix levelF,
    real matrix levelYX, real scalar useas)
{
    struct xtwas_data scalar a
    real scalar n,h,m,p,q,j,r,i,t
    real colvector ix,ix0,yt
    real matrix Xi,Zi,fd,xt,Gt,S,xtend,Adate
    if(args()<6) collapsed=0
    if(collapsed!=0 & collapsed!=1) xtwas_error("invalid AS collapse setting")
    if(args()<7) levelF=J(0,0,.)
    if(args()<9) useas=1
    n=rows(K); h=rows(y)/n; p=cols(X); m=rows(levelF) ? cols(levelF) : cols(Z)
    q=m+useas*(collapsed ? 1 : h-1)
    if (n<2 | h<2 | h!=floor(h) | m<p | p<1 |
        rows(X)!=rows(y) | rows(Z)!=rows(y) | rows(terminal)!=n | cols(terminal)!=1+p)
        xtwas_error("incompatible projected panel arrays")
    if (hasmissing(y) | hasmissing(X) | hasmissing(Z) | hasmissing(K) | hasmissing(terminal))
        xtwas_error("missing projected input or terminal support")
    a.n=n; a.h=h; a.p=p; a.m=m; a.q=q
    a.y=y; a.X=X; a.Z=Z; a.K=K; a.terminal=terminal; a.levelF=levelF
    if(rows(levelF)) {
        if(rows(levelF)!=n*(h+1) | rows(levelYX)!=rows(levelF) | cols(levelYX)!=p+1 |
            hasmissing(levelYX) | hasmissing(levelF)) xtwas_error("invalid level score arrays")
        a.levelYX=levelYX
    }
    if(cols(K)) a.KQi=K*xtwas_spd(cross(K,K)/n,I(cols(K)),"common projection Gram")
    // All arrays carry residuals from the same dated K projection.
    ix0=(0::(n-1)):*h
    for(t=1;cols(K) & t<=h+1;t++) {
        if(rows(levelF)) {
            ix=(0::(n-1)):*(h+1):+t
            Adate=(levelYX[ix,],levelF[ix,])
        }
        else if(t<=h) Adate=(y[ix0:+t],X[ix0:+t,],Z[ix0:+t,])
        else Adate=terminal
        if (max(abs(cross(K,Adate)):/
            (1:+sqrt(diagonal(cross(K,K)))*sqrt(colsum(Adate:^2))))>1e-8)
            xtwas_error("dated inputs fail common projection normal equations")
    }
    a.ab0=J(n,m,0); a.abD=J(n,p*m,0); a.S0=J(m,m,0)
    fd=2*I(h)
    for(t=1;t<h;t++) fd[t,t+1]=fd[t+1,t]=-1
    for(i=1;i<=n;i++) {
        if(rows(levelF)) {
            ix=((i-1)*(h+1)+1)::(i*(h+1)); Zi=levelF[ix,]
            a.ab0[i,]=cross(Zi,levelYX[ix,1])'
            Gt=-cross(Zi,levelYX[ix,2..p+1])
            a.S0=a.S0+cross(Zi,Zi)/n
        }
        else {
            ix=((i-1)*h+1)::(i*h); Zi=Z[ix,]; Xi=X[ix,]
            a.ab0[i,]=(Zi'*y[ix])'
            Gt=-Zi'*Xi
            a.S0=a.S0+Zi'*fd*Zi/n
        }
        for(r=1;r<=p;r++) a.abD[i,(r-1)*m+1..r*m]=Gt[,r]'
    }
    a.W0=xtwas_spd(a.S0,I(m),"AB preliminary FD covariance")
    a.g0=J(q,1,0); a.G0=J(q,p,0); a.curvature=J(q*p,p,0)
    a.g0[1..m]=mean(a.ab0)'
    for(r=1;r<=p;r++) a.G0[1..m,r]=mean(a.abD[,(r-1)*m+1..r*m])'
    yt=terminal[,1]; xtend=terminal[,2..p+1]
    for(t=1;useas & t<h;t++) {
        ix=ix0:+t; xt=X[ix,]; j=min((m+t,q))
        a.g0[j]=a.g0[j]+cross(yt,y[ix])/n
        a.G0[j,]=a.G0[j,]-(cross(yt,xt)+cross(y[ix],xtend))/n
        S=cross(xt,xtend)/n
        a.curvature[|(j-1)*p+1,1\j*p,p|]=a.curvature[|(j-1)*p+1,1\j*p,p|]+(S+S')
    }
    return(a)
}

// Mean quadratic moments and their Jacobian, evaluated without panel tensors.
struct xtwas_eval scalar xtwas_mean(struct xtwas_data scalar a,real colvector b)
{
    struct xtwas_eval scalar e
    real scalar j,p
    real colvector change
    p=a.p; e.g=a.g0+a.G0*b; e.G=a.G0
    for(j=a.m+1;j<=a.q;j++) {
        change=a.curvature[|(j-1)*p+1,1\j*p,p|]*b
        e.g[j]=e.g[j]+b'*change/2
        e.G[j,]=e.G[j,]+change'
    }
    return(e)
}

struct xtwas_eval scalar xtwas_units(struct xtwas_data scalar a,real colvector b)
{
    struct xtwas_eval scalar e
    real scalar r,t,m,q,j,k
    real colvector u,uT,ix,ix0
    real matrix XT
    m=a.m; q=a.q; e=xtwas_mean(a,b)
    e.gi=(a.ab0,J(a.n,q-m,0)); e.D=J(a.n,q*a.p,0)
    for(r=1;r<=a.p;r++) {
        e.D[,(r-1)*q+1..(r-1)*q+m]=a.abD[,(r-1)*m+1..r*m]
        e.gi[,1..m]=e.gi[,1..m]+a.abD[,(r-1)*m+1..r*m]*b[r]
    }
    if(q==m) return(e)
    ix0=(0::(a.n-1)):*a.h; u=a.y-a.X*b
    XT=a.terminal[,2..(a.p+1)]; uT=a.terminal[,1]-XT*b
    for(t=1;t<a.h;t++) {
        ix=ix0:+t; j=min((m+t,q)); e.gi[,j]=e.gi[,j]+uT:*u[ix]
        for(r=1;r<=a.p;r++) {
            k=(r-1)*q+j
            e.D[,k]=e.D[,k]-XT[,r]:*u[ix]-uT:*a.X[ix,r]
        }
    }
    return(e)
}

real matrix xtwas_bread(struct xtwas_data scalar a,struct xtwas_eval scalar e,
    real matrix W,real colvector v)
{
    real matrix H
    real scalar j,p
    p=a.p; H=e.G'*W*e.G
    for(j=a.m+1;j<=a.q;j++) H=H+v[j]*a.curvature[|(j-1)*p+1,1\j*p,p|]
    return((H+H')/2)
}

real scalar xtwas_stationarity(struct xtwas_eval scalar e,real matrix W)
{
    real colvector scale
    scale=sqrt(diagonal(e.G'*W*e.G))
    if(min(scale)<=0) xtwas_error("deficient structural gradient")
    return(max(abs(e.G'*W*e.g):/scale))
}

real colvector xtwas_minimize(struct xtwas_data scalar a,real matrix W,real colvector start,
    real scalar tol)
{
    struct xtwas_eval scalar e,candidate
    real colvector b,v,F,dir,next
    real matrix H
    real scalar it,li,alpha,Q,slope,crit,acceptable
    if(a.q==a.m) return(xtwas_spd(a.G0'*W*a.G0,-a.G0'*W*a.g0,"linear GMM bread"))
    b=start
    for(it=1;it<=100;it++) {
        e=xtwas_mean(a,b); v=W*e.g; F=e.G'*v
        H=xtwas_bread(a,e,W,v); crit=xtwas_stationarity(e,W)
        if(crit<=tol) {
            (void) xtwas_spd(H,I(a.p),"selected nonlinear minimum Hessian")
            return(b)
        }
        dir=-cholsolve(H,F)
        if(hasmissing(dir)) dir=-xtwas_spd(e.G'*W*e.G,F,"Gauss-Newton search metric")
        slope=F'*dir; Q=e.g'*v
        if(slope>=0) xtwas_error("no descent direction")
        alpha=1; acceptable=0
        for(li=1;li<=60;li++) {
            next=b+alpha*dir; candidate=xtwas_mean(a,next)
            if(candidate.g'*W*candidate.g<=Q+.0002*alpha*slope |
               (abs(candidate.g'*W*candidate.g-Q)<=8*epsilon(1)*(1+abs(Q)) &
                xtwas_stationarity(candidate,W)<.9*crit)) {
                acceptable=1
                break
            }
            alpha=alpha/2
        }
        if(!acceptable) xtwas_error(sprintf("line search failed on selected branch (scaled FOC %g, tolerance %g)",crit,tol))
        b=next
    }
    xtwas_error("nonlinear minimization reached its cap")
    return(b)
}

// Projection term in the updated score covariance. Each linear system moment
// is a sum of level products F_ijt * u_it. Differencing and lagging commute
// with the dated linear projections on the common balanced panel.
real matrix xtwas_level_projweight(struct xtwas_data scalar a,real colvector b,
    real matrix A,real colvector v,real matrix previous)
{
    real scalar t,j,T
    real colvector w,ix,ix0,fd0,L,R,uT,u,du
    real matrix weightedG,sensitivity,out
    T=a.h+1; ix0=(0::(a.n-1)):*T
    u=a.levelYX[,1]-a.levelYX[,2..a.p+1]*b
    w=previous*v; weightedG=previous*A'; out=J(a.n,a.p,0)
    for(t=1;t<=T;t++) {
        ix=ix0:+t; R=u[ix]
        for(j=1;j<=a.m;j++) {
            L=a.levelF[ix,j]
            if(max(abs(L))==0) continue
            sensitivity=w*A[,j]'+v[j]*weightedG
            out=out-L:*(a.KQi*cross(a.K,R:*sensitivity)/a.n)
            out=out-R:*(a.KQi*cross(a.K,L:*sensitivity)/a.n)
        }
    }
    if(a.m==a.q) return(out)
    uT=u[ix0:+T]; fd0=(0::(a.n-1)):*a.h; du=a.y-a.X*b
    for(t=1;t<a.h;t++) {
        j=min((a.m+t,a.q)); R=du[fd0:+t]
        sensitivity=w*A[,j]'+v[j]*weightedG
        out=out-uT:*(a.KQi*cross(a.K,R:*sensitivity)/a.n)
        out=out-R:*(a.KQi*cross(a.K,uT:*sensitivity)/a.n)
    }
    return(out)
}

// A common dated projection makes the mean moment, mean Jacobian and FD metric
// projection derivatives zero. Covariance terms below retain both product factors.
real matrix xtwas_projweight(struct xtwas_data scalar a,real colvector b,
    real matrix A,real colvector v,real matrix previous)
{
    real scalar t,j
    real colvector w,u,uT,ix0,ix,R,L
    real matrix weightedG,D,out
    out=J(a.n,a.p,0)
    if(!cols(a.K)) return(out)
    if(rows(a.levelF)) return(xtwas_level_projweight(a,b,A,v,previous))
    u=a.y-a.X*b
    uT=a.terminal[,1]-a.terminal[,2..(a.p+1)]*b
    w=previous*v; weightedG=previous*A'
    ix0=(0::(a.n-1)):*a.h
    for(t=1;t<=a.h;t++) {
        ix=ix0:+t; R=u[ix]
        for(j=1;j<=a.m+(t<a.h);j++) {
            if(j<=a.m) {
                L=a.Z[ix,j]
                if(max(abs(L))==0) continue
                D=w*A[,j]'+v[j]*weightedG
            }
            else {
                L=uT
                D=w*A[,min((a.m+t,a.q))]'+v[min((a.m+t,a.q))]*weightedG
            }
            out=out-L:*(a.KQi*cross(a.K,R:*D)/a.n)-R:*(a.KQi*cross(a.K,L:*D)/a.n)
        }
    }
    return(out)
}

real matrix xtwas_prelim(struct xtwas_data scalar a,real colvector b)
{
    real scalar n,m,p,i,t,r
    real matrix g,G,A,H,fd,D,Zi,out
    real colvector v,ix
    m=a.m; p=a.p; n=a.n; G=a.G0[1..m,]; g=a.ab0
    for(r=1;r<=p;r++) g=g+a.abD[,(r-1)*m+1..r*m]*b[r]
    A=G'*a.W0; H=A*G; v=a.W0*mean(g)'; out=g*A'
    for(r=1;r<=p;r++) out[,r]=out[,r]+a.abD[,(r-1)*m+1..r*m]*v
    fd=2*I(a.h)
    for(t=1;t<a.h;t++) fd[t,t+1]=fd[t+1,t]=-1
    for(i=1;i<=n;i++) {
        if(rows(a.levelF)) {
            ix=((i-1)*(a.h+1)+1)::(i*(a.h+1)); Zi=a.levelF[ix,]
            out[i,]=out[i,]-(A*(Zi'*(Zi*v)))'
        }
        else {
            ix=((i-1)*a.h+1)::(i*a.h); Zi=a.Z[ix,]
            out[i,]=out[i,]-(A*Zi'*fd*Zi*v)'
        }
    }
    return(-xtwas_spd(H,(out:-mean(out))',"AB preliminary bread")')
}

void xtwas_feedback(struct xtwas_data scalar a,struct xtwas_eval scalar previous,
    real matrix A,real colvector v,real matrix B)
{
    real scalar r,q
    real matrix Dr
    q=a.q; B=J(a.p,a.p,0)
    for(r=1;r<=a.p;r++) {
        Dr=previous.D[,(r-1)*q+1..r*q]
        B[,r]=A*(Dr'*(previous.gi*v)+previous.gi'*(Dr*v))/a.n
    }
}

void xtwas_influence(struct xtwas_data scalar a,struct xtwas_eval scalar e,
    struct xtwas_eval scalar previous,real colvector prevb,real matrix prevphi,
    real matrix prevdc,real matrix prevwc,real matrix prevwg,real scalar fixed,struct xtwas_result scalar f)
{
    real scalar r
    real matrix A,raw,add,R,projection,wscore
    real colvector v,sv
    A=e.G'*f.W; v=f.W*e.g
    f.H=xtwas_bread(a,e,f.W,v); xtwas_feedback(a,previous,A,v,f.B)
    raw=e.gi*A'-(previous.gi*A'):*(previous.gi*v)
    for(r=1;r<=a.p;r++) raw[,r]=raw[,r]+e.D[,(r-1)*a.q+1..r*a.q]*v
    projection=xtwas_projweight(a,prevb,A,v,previous.gi)
    raw=-(raw:-mean(raw))
    add=projection+raw
    add=add:-mean(add)
    // Native wc uses the weight-stage scores in its sandwich at step two.
    // Apply the same explicitly defined recursion at later finite stages.
    wscore=-previous.gi*A'
    if(fixed) {
        R=xtwas_spd(f.H,f.B,"fixed-point minimum Hessian")
        f.radius=max(abs(eigenvalues(R)))
        if(f.radius>=1) xtwas_error("non-attracting selected fixed point")
        sv=svdsv(f.H-f.B)
        f.condition=max(sv)/min(sv)
        if(f.condition>1e12) xtwas_error("ill-conditioned fixed-point Jacobian")
        f.phi=xtwas_general(f.H-f.B,add')'
        f.phi_dc_conditional=xtwas_general(f.H-f.B,raw')'
        f.phi_w_conditional=xtwas_general(f.H-f.B,wscore')'
        f.phi_w_generated=xtwas_general(f.H-f.B,(wscore+projection)')'
    }
    else {
        f.phi=xtwas_spd(f.H,(add+prevphi*f.B')',"finite-stage minimum Hessian")'
        f.phi_dc_conditional=xtwas_spd(f.H,(raw+prevdc*f.B')',"conditional dc Hessian")'
        f.phi_w_conditional=xtwas_spd(f.H,(wscore+prevwc*f.B')',"wc Hessian")'
        f.phi_w_generated=xtwas_spd(f.H,(wscore+projection+prevwg*f.B')',"generated wc Hessian")'
    }
    f.phi_robust=-e.gi*xtwas_spd(A*e.G,A,"first-order sandwich bread")'
    f.V_robust=cross(f.phi_robust,f.phi_robust)/(a.n^2)
    f.V=cross(f.phi,f.phi)/(a.n^2)
    f.V_dc_conditional=cross(f.phi_dc_conditional,f.phi_dc_conditional)/(a.n^2)
    f.V_w_conditional=cross(f.phi_w_conditional,f.phi_w_conditional)/(a.n^2)
    f.V_w_generated=cross(f.phi_w_generated,f.phi_w_generated)/(a.n^2)
}

// steps=2,... requests that fixed number of stages. steps=0 requests the
// smooth attracting fixed point with a fresh weight, FOC and derivative solve.
struct xtwas_result scalar xtwas_driver(real colvector y,real matrix X,real matrix Z,
    real matrix K,real matrix terminal,real scalar steps,real scalar maxiter,real scalar tol,
    | real scalar collapsed, real matrix instrument_back, real matrix levelF,
    real matrix levelYX, real scalar useas, real matrix parameter_back)
{
    struct xtwas_data scalar a
    struct xtwas_result scalar f
    struct xtwas_eval scalar previous,e,premean
    real colvector b,prevb
    real matrix G,A,W,Wnext,previousphi,prevdc,prevwc,prevwg
    real matrix moment_back,publicW,publicWnext
    real scalar stage,limit,reached,opttol
    if(steps!=floor(steps) | steps<0 | maxiter!=floor(maxiter) |
        maxiter<2 | tol<=0 | tol>=1 | hasmissing((steps,maxiter,tol)))
        xtwas_error("invalid stage or convergence options")
    limit=steps ? steps : maxiter
    if(args()<9) collapsed=0
    if(args()<11) a=xtwas_prepare(y,X,Z,K,terminal,collapsed)
    else a=xtwas_prepare(y,X,Z,K,terminal,collapsed,levelF,levelYX,useas)
    if(steps==1 & a.q>a.m) xtwas_error("terminal AS products require a second stage")
    f.N=a.n; f.h=a.h; f.p=a.p; f.q=a.q; f.d=cols(K)
    if(args()>=10) {
        moment_back=I(a.q)
        moment_back[|1,1\a.m,a.m|]=instrument_back
    }
    f.W0=a.W0; G=a.G0[1..a.m,]; A=G'*a.W0
    prevb=xtwas_spd(A*G,-A*a.g0[1..a.m],"AB preliminary bread")
    f.b1=prevb; previous=xtwas_units(a,prevb)
    f.history=(1,prevb',previous.g[1..a.m]'*a.W0*previous.g[1..a.m],.,.,.)
    prevwc=-previous.gi[,1..a.m]*xtwas_spd(A*G,A,"AB preliminary sandwich bread")'
    if(steps==1) {
        f.b=prevb; f.steps=1; f.W=f.W0; f.objective=f.history[1,a.p+2]
        f.foc=xtwas_stationarity(previous,f.W); f.phi_robust=prevwc
        f.V=f.V_robust=cross(prevwc,prevwc)/(a.n^2)
        return(f)
    }
    previousphi=xtwas_prelim(a,prevb)
    prevdc=previousphi
    prevwg=prevwc
    W=xtwas_spd(cross(previous.gi,previous.gi)/a.n,I(a.q),"joint stage covariance")
    if(steps==0 & a.q==a.m) f.history[1,a.p+3]=xtwas_stationarity(previous,W)
    opttol=min((tol/10,1e-11))
    for(stage=2;stage<=limit;stage++) {
        b=xtwas_minimize(a,W,prevb,opttol); e=xtwas_units(a,b)
        f.W=W; f.b=b; f.steps=stage; f.objective=e.g'*W*e.g
        f.foc=xtwas_stationarity(e,W); f.stepchange=max(abs(b-prevb):/(1:+abs(prevb)))
        if(args()==14) f.stepchange=max(abs(parameter_back*(b-prevb)):/(1:+abs(parameter_back*prevb)))
        f.wchange=.; reached=0
        if(steps==0 | stage<limit) {
            Wnext=xtwas_spd(cross(e.gi,e.gi)/a.n,I(a.q),"updated joint covariance")
            f.wchange=norm(Wnext-W,1)/(1+norm(W,1))
            if(args()>=10) {
                publicW=moment_back*W*moment_back'; publicWnext=moment_back*Wnext*moment_back'
                f.wchange=norm(publicWnext-publicW,1)/(1+norm(publicW,1))
            }
            if(steps==0) {
                if(a.m==a.q) f.foc=xtwas_stationarity(e,Wnext)
                reached=(f.stepchange<=tol & f.wchange<=tol & xtwas_stationarity(e,Wnext)<=tol)
            }
        }
        if(reached) {
            f.W=Wnext; f.objective=e.g'*f.W*e.g; f.foc=xtwas_stationarity(e,f.W)
        }
        f.history=(f.history\(stage,b',f.objective,f.foc,f.stepchange,f.wchange))
        if(steps) {
            xtwas_influence(a,e,previous,prevb,previousphi,prevdc,prevwc,prevwg,0,f)
            if(stage==2 & a.q==a.m) {
                A=e.G'*W
                f.phi_conventional=-previous.gi*xtwas_spd(A*e.G,A,"two-step conventional bread")'
                f.V_conventional=cross(f.phi_conventional,f.phi_conventional)/(a.n^2)
            }
            if(stage==limit) return(f)
            previousphi=f.phi
            prevdc=f.phi_dc_conditional
            prevwc=f.phi_w_conditional; prevwg=f.phi_w_generated
        }
        else if(reached) {
            xtwas_influence(a,e,e,b,previousphi,prevdc,prevwc,prevwg,1,f)
            return(f)
        }
        prevb=b; previous=e; W=Wnext
    }
    xtwas_error(sprintf("IGMM cap reached at %g stages (coefficient change %g, weight change %g, rebuilt FOC %g)",
        maxiter,f.stepchange,f.wchange,xtwas_stationarity(e,Wnext)))
    return(f)
}

struct xtwas_result scalar xtwas_fit(real colvector y,real matrix X,real matrix Z,
    real matrix K,real matrix terminal,real scalar steps,real scalar maxiter,real scalar tol, | real scalar collapsed)
{
    if(cols(K)<1) xtwas_error("projected route requires the common baseline dictionary")
    if(args()<9) collapsed=0
    return(xtwas_driver(y,X,Z,K,terminal,steps,maxiter,tol,collapsed))
}

// Invertible QR change of basis. Unit scaling keeps the rank check independent
// of column units. The FD metric is formed before applying this transformation.
real matrix xtwas_qr_basis(real matrix design)
{
    real matrix work,R
    real rowvector scale,tau
    real colvector sv
    scale=sqrt(colsum(design:^2))
    if(min(scale)<=0 | hasmissing(scale)) xtwas_error("rank loss in explicit design")
    work=design:/scale
    _hqrd(work,tau,R)
    sv=svdsv(R)
    // The singular-value ratio is the square root of the normalized FD Gram ratio.
    if(rows(R)!=cols(R) | min(sv)<=1e-6*max(sv)) xtwas_error("rank loss in explicit QR basis")
    return((1:/scale'):*lusolve(R,I(cols(R))))
}

// Explicit raw comparator. All dated nuisance regressors, their differences
// and their additional instruments must already be present in X, terminal, Z.
struct xtwas_result scalar xtwas_fit_raw(real colvector y,real matrix X,real matrix Z,
    real scalar n,real matrix terminal,real scalar steps,real scalar maxiter,real scalar tol, | real scalar collapsed)
{
    struct xtwas_result scalar f
    real scalar h,j,p,m
    real matrix fd,fdroot,work,C,M
    if(args()<9) collapsed=0
    h=rows(y)/n; p=cols(X); m=cols(Z)
    if(h!=floor(h) | h<2 | rows(X)!=rows(y) | rows(Z)!=rows(y) | m<p | rows(terminal)!=n | cols(terminal)!=p+1)
        xtwas_error("incompatible explicit panel arrays")
    fd=2*I(h)
    for(j=1;j<h;j++) fd[j,j+1]=fd[j+1,j]=-1
    fdroot=cholesky(fd)'; work=Z
    for(j=1;j<=n;j++) work[|(j-1)*h+1,1\j*h,m|]=fdroot*Z[|(j-1)*h+1,1\j*h,m|]
    C=xtwas_qr_basis(work/sqrt(n))
    f=xtwas_driver(y,X,Z*C,J(n,0,.),terminal,steps,maxiter,tol,collapsed,C)
    // Only linear instrument coordinates changed. All coefficient and IF
    // coordinates already match the caller. Restore the two reported weights.
    M=I(f.q); M[|1,1\m,m|]=C
    f.W0=C*f.W0*C'; f.W=M*f.W*M'
    return(f)
}

xtwas_last=xtwas_result()

void xtwas_post(struct xtwas_result scalar f,real colvector ids,string scalar eq,string scalar obs,
    string scalar bn,string scalar vn,string scalar b1n,string scalar w0n,string scalar wn,
    string scalar infon,string scalar historyn)
{
    external struct xtwas_result scalar xtwas_last
    f.ids=ids; f.obs=st_data(.,obs,eq)
    st_matrix(bn,f.b'); st_matrix(vn,f.V); st_matrix(b1n,f.b1')
    st_matrix(w0n,f.W0); st_matrix(wn,f.W); st_matrix(historyn,f.history)
    st_matrix(infon,(f.N,f.h,f.q,f.d,f.objective,f.steps,f.foc,f.stepchange,
        f.wchange,f.radius,f.condition))
    xtwas_last=f
}

// Express all linear moments on one level residual. Each panel contributes
// F=[D'Z_FD, Z_level, CT] to the native unadjusted Gram, including cross terms.
void xtwas_level_design(real matrix YX,real matrix Z,real matrix ct,real scalar n,
    real matrix F,real matrix C,real matrix P,real matrix delta,real matrix terminal,
    | real matrix levelZ,real scalar ctfd)
{
    real colvector ix,jx
    real matrix D
    real scalar h,T,p,m,i
    if(n<2 | n!=floor(n)) xtwas_error("incomplete level panels")
    h=rows(Z)/n; T=h+1; p=cols(YX)-1; m=cols(Z)
    if(args()<10) levelZ=J(rows(YX),0,.)
    if(args()<11) ctfd=0
    if(!anyof((0,1),ctfd) | (ctfd & !cols(ct))) xtwas_error("invalid CT instrument equation")
    if(h!=floor(h) | h<2 | rows(YX)!=n*T | rows(ct)!=n*T | rows(levelZ)!=n*T |
        p<=cols(ct) | hasmissing(YX) | hasmissing(Z) | hasmissing(ct) | hasmissing(levelZ))
        xtwas_error("incomplete level or lag support")
    D=(J(h,1,0),I(h))-(I(h),J(h,1,0))
    F=(J(n*T,m,0),levelZ,ct)
    if(cols(F)<p) xtwas_error("fewer preliminary linear instruments than coefficients")
    for(i=1;i<=n;i++) {
        ix=((i-1)*T+1)::(i*T); jx=((i-1)*h+1)::(i*h)
        if(m) F[ix,1..m]=D'*Z[jx,]
        // The first-date-normalized CT comparator instruments Delta u with
        // Delta K_ref, which gives the level representation D'D K_ref.
        if(ctfd) F[ix,m+cols(levelZ)+1..cols(F)]=D'*(D*ct[ix,])
    }
    C=xtwas_qr_basis(F/sqrt(n)); P=xtwas_qr_basis(YX[,2..p+1]/sqrt(n))
    YX[,2..p+1]=YX[,2..p+1]*P
    delta=J(n*h,p+1,.)
    for(i=1;i<=n;i++) {
        ix=((i-1)*T+1)::(i*T); jx=((i-1)*h+1)::(i*h)
        delta[jx,]=D*YX[ix,]
    }
    terminal=YX[(1::n):*T,]
}

void xtwas_level_from_stata(string scalar dep,string scalar xs,string scalar z,
    string scalar ct,string scalar id,string scalar levelmask,string scalar eq,
    string scalar first,string scalar obs,real scalar steps,real scalar maxiter,
    real scalar tol,real scalar useas,real scalar pooled,string scalar correction,
    string scalar bn,string scalar vn,string scalar b1n,string scalar w0n,
    string scalar wn,string scalar infon,string scalar historyn,
    | string scalar levelz,string scalar projectk,real scalar ctfd)
{
    struct xtwas_result scalar f
    real colvector ids,sv
    real matrix YX,Z,F,C,P,M,delta,terminal,coefInv,K,CT,BB
    real scalar n,p
    ids=st_data(.,id,first); n=rows(ids)
    if(args()<23) levelz=""
    if(args()<24) projectk=""
    if(args()<25) ctfd=0
    YX=st_data(.,tokens(dep+" "+xs+" "+ct),levelmask); p=cols(YX)-1
    Z=st_data(.,tokens(z),eq)
    BB=J(rows(YX),0,.); CT=J(rows(YX),0,.); K=J(n,0,.)
    if(strtrim(levelz)!="") BB=st_data(.,tokens(levelz),levelmask)
    if(strtrim(ct)!="") {
        if(strtrim(projectk)!="") xtwas_error("choose explicit or projected level CT")
        CT=st_data(.,tokens(ct),levelmask)
    }
    else {
        K=J(n,1,1)
        if(strtrim(projectk)!="") K=(K,st_data(.,tokens(projectk),first))
    }
    xtwas_level_design(YX,Z,CT,n,F,C,P,delta,terminal,BB,ctfd)
    f=xtwas_driver(delta[,1],delta[,2..p+1],Z,K,terminal,
        steps,maxiter,tol,pooled,C,F*C,YX,useas,P)
    M=I(f.q); M[|1,1\cols(F),cols(F)|]=C
    f.W0=C*f.W0*C'; f.W=M*f.W*M'
    f.b=P*f.b; f.b1=P*f.b1; f.history[,2..p+1]=f.history[,2..p+1]*P'
    f.phi_robust=f.phi_robust*P'; f.V_robust=cross(f.phi_robust,f.phi_robust)/(n^2)
    if(steps==1) {
        f.phi=f.phi_robust; f.V=f.V_robust
    }
    else {
        f.phi=f.phi*P'; f.V=cross(f.phi,f.phi)/(n^2)
        f.phi_w_generated=f.phi_w_generated*P'
        f.V_w_generated=cross(f.phi_w_generated,f.phi_w_generated)/(n^2)
        f.phi_dc_conditional=f.phi_dc_conditional*P'
        f.V_dc_conditional=cross(f.phi_dc_conditional,f.phi_dc_conditional)/(n^2)
        f.phi_w_conditional=f.phi_w_conditional*P'
        f.V_w_conditional=cross(f.phi_w_conditional,f.phi_w_conditional)/(n^2)
        coefInv=lusolve(P,I(p)); f.H=coefInv'*f.H*coefInv; f.B=coefInv'*f.B*coefInv
        if(steps==0) {
            sv=svdsv(f.H-f.B)
            f.condition=max(sv)/min(sv)
        }
        if(steps==2 & !useas) {
            f.phi_conventional=f.phi_conventional*P'
            f.V_conventional=cross(f.phi_conventional,f.phi_conventional)/(n^2)
        }
    }
    xtwas_post(f,ids,eq,obs,bn,vn,b1n,w0n,wn,infon,historyn)
    if(correction=="w") st_matrix(vn,f.V_w_generated)
    if(correction=="uncorrected") st_matrix(vn,f.V_conventional)
}

void xtwas_from_stata(string scalar dy,string scalar dx,string scalar z,
    string scalar terminalvars,string scalar k,string scalar id,string scalar eq,
    string scalar first,string scalar terminal,string scalar obs,real scalar steps,
    real scalar maxiter,real scalar tol,string scalar bn,string scalar vn,
    string scalar b1n,string scalar w0n,string scalar wn,string scalar infon,string scalar historyn, | real scalar collapsed)
{
    struct xtwas_result scalar f
    real matrix K
    real colvector ids
    ids=st_data(.,id,first); K=J(rows(ids),1,1)
    if(strtrim(k)!="") K=(K,st_data(.,tokens(k),first))
    if(args()<21) collapsed=0
    f=xtwas_fit(st_data(.,dy,eq),st_data(.,tokens(dx),eq),st_data(.,tokens(z),eq),
        K,st_data(.,tokens(terminalvars),terminal),steps,maxiter,tol,collapsed)
    xtwas_post(f,ids,eq,obs,bn,vn,b1n,w0n,wn,infon,historyn)
}

void xtwas_raw_from_stata(string scalar dy,string scalar dx,string scalar z,
    string scalar terminalvars,string scalar id,string scalar eq,string scalar first,
    string scalar terminal,string scalar obs,real scalar steps,real scalar maxiter,real scalar tol,
    string scalar bn,string scalar vn,string scalar b1n,string scalar w0n,string scalar wn,
    string scalar infon,string scalar historyn, | real scalar collapsed)
{
    struct xtwas_result scalar f
    real colvector ids
    ids=st_data(.,id,first)
    if(args()<20) collapsed=0
    f=xtwas_fit_raw(st_data(.,dy,eq),st_data(.,tokens(dx),eq),st_data(.,tokens(z),eq),
        rows(ids),st_data(.,tokens(terminalvars),terminal),steps,maxiter,tol,collapsed)
    xtwas_post(f,ids,eq,obs,bn,vn,b1n,w0n,wn,infon,historyn)
}

void xtwas_mark_sample(string scalar var)
{
    external struct xtwas_result scalar xtwas_last
    st_store(xtwas_last.obs,var,J(rows(xtwas_last.obs),1,1))
}

void xtwas_check_stages(string scalar bn,string scalar b1n)
{
    external struct xtwas_result scalar xtwas_last
    if(max(abs(st_matrix(bn)'-xtwas_last.b):/(1:+abs(xtwas_last.b)))>1e-8 |
       max(abs(st_matrix(b1n)'-xtwas_last.b1):/(1:+abs(xtwas_last.b1)))>1e-8)
        xtwas_error("stored and reconstructed stages differ")
}
end
