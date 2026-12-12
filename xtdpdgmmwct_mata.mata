/* Project-local WCT affine inference. Version 0.1.0, 24 November 2026.
   Note 23: fixed common H, dated K, complete panels, uncentered weights.
   No session clearing, file installation, or full-model fit on WCT path. */
mata:
struct xtwct_result {
    real scalar N,h,p,m,d,steps,objective
    real colvector ids,b,b1,obs
    real matrix Y,X,Z,Yraw,Xraw,Zraw,K,phi,V,W0,W1,phi_w,phi_dc
    real matrix level_raw,level_wct,projection
    string rowvector sources
    string scalar correction
}

string scalar xtwct_version() return("0.6.1")

void xtwct_fail(string scalar msg)
{
    errprintf("xtdpdgmmwct: %s\n",msg)
    _error(3498)
}

real matrix xtwct_inv(real matrix A, string scalar label)
{
    real matrix out
    A=(A+A')/2
    if (hasmissing(A) | rows(A)!=cols(A)) xtwct_fail(label+": invalid matrix")
    out=cholsolve(A,I(rows(A)))
    if (hasmissing(out)) xtwct_fail(label+": deficient rank")
    if (max(abs(A*out-I(rows(A))))>1e-7) xtwct_fail(label+": unstable solve")
    return((out+out')/2)
}

void xtwct_dictionary(string scalar variables, string scalar first,
    string scalar terms, string scalar condition)
{
    real matrix K, basis
    real scalar j, r
    real colvector sv
    string rowvector labels
    if(strtrim(variables)=="") K=J(sum(st_data(.,first)),1,1)
    else {
        K=st_data(.,tokens(variables),first)
        K=(J(rows(K),1,1),K)
    }
    if (hasmissing(K)) xtwct_fail("missing baseline covariate")
    if (rows(K)<=cols(K)) {
        errprintf("CT dictionary has %g columns including the intercept and %g panels.\n",cols(K),rows(K))
        xtwct_fail("the number of panels must exceed the dictionary dimension")
    }
    r=rank(K)
    if (r<cols(K)) {
        // Keep original order. Diagnose the first dependent columns only on failure.
        labels=tokens(terms)
        basis=K[,1]
        errprintf("CT dictionary rank %g of %g, including the intercept.\n",r,cols(K))
        for (j=2;j<=cols(K);j++) {
            if (min(K[,j])==max(K[,j]))
                errprintf("  %s is constant on the selected panels (value %g).\n",labels[j-1],K[1,j])
            else if (rank((basis,K[,j]))==cols(basis))
                errprintf("  %s is collinear with the intercept or earlier terms.\n",labels[j-1])
            else basis=(basis,K[,j])
        }
        xtwct_fail("revise cte() to identify every requested loading")
    }
    sv=svdsv(K:/sqrt(colsum(K:^2)))
    st_numscalar(condition,max(sv)/min(sv))
}

struct xtwct_result scalar xtwct_compute(
    real matrix Y, real matrix X, real matrix Z, real matrix K,
    real colvector ids, real scalar h, real scalar steps, string scalar correction)
{
    struct xtwct_result scalar f
    real scalar n,p,m,d,i,j,lo,hi,r
    real matrix H,Q,Qi,G,S0,Gs,S0s,q,g1,g2,Xi,Zi,Gi,Oi
    real matrix H1,H2,L1,L2,D,ds,m1,m2,I1,Ki,Bi,si,C,Ft
    real matrix ee,Bs,ss,nu,Ui,adjw,adjdc,R
    real colvector b1,b2,v1,v2,u
    real rowvector xscale,zscale
    n=rows(K); p=cols(X); m=cols(Z); d=cols(K)
    if(n<2 | h<1 | rows(Y)!=n*h | cols(Y)!=1 | rows(X)!=n*h | rows(Z)!=n*h)
        xtwct_fail("nonconformable panel arrays")
    if(m<p | hasmissing(Y) | hasmissing(X) | hasmissing(Z) | hasmissing(K))
        xtwct_fail("missing arrays or too few instruments")
    xscale=sqrt(colsum(X:^2)/(n*h)); zscale=sqrt(colsum(Z:^2)/(n*h))
    if(min(xscale)<=0 | min(zscale)<=0) xtwct_fail("zero regressor or instrument column")
    X=X:/xscale; Z=Z:/zscale
    H=2*I(h)
    for(j=1;j<h;j++) H[j,j+1]=H[j+1,j]=-1
    Q=cross(K,K)/n; Qi=xtwct_inv(Q,"baseline projection Gram")
    G=J(m,p,0); S0=J(m,m,0); q=J(n,m,0)
    Gs=J(n*m,p,0); S0s=J(n*m,m,0)
    for(i=1;i<=n;i++) {
        lo=(i-1)*h+1; hi=i*h
        Xi=X[|lo,1\hi,p|]; Zi=Z[|lo,1\hi,m|]
        Gi=-Zi'*Xi; Oi=Zi'*H*Zi
        Gs[|(i-1)*m+1,1\i*m,p|]=Gi
        S0s[|(i-1)*m+1,1\i*m,m|]=Oi
        q[i,]=(Zi'*Y[lo..hi])'
        G=G+Gi/n; S0=S0+Oi/n
    }
    f.W0=xtwct_inv(S0,"initial moment covariance")
    H1=G'*f.W0*G; Oi=xtwct_inv(H1,"first-step bread")
    L1=-cholsolve(H1,G'*f.W0)
    b1=L1*mean(q)'
    g1=J(n,m,.)
    for(i=1;i<=n;i++) g1[i,]=q[i,]+(Gs[|(i-1)*m+1,1\i*m,p|]*b1)'
    f.b1=b1; f.b=b1; f.W1=f.W0
    f.phi=g1*L1'; f.phi_w=f.phi_dc=J(0,p,.)
    if (steps==2) {
        f.W1=xtwct_inv(cross(g1,g1)/n,"preliminary-score covariance")
        H2=G'*f.W1*G; Oi=xtwct_inv(H2,"second-step bread")
        L2=-cholsolve(H2,G'*f.W1); R=-L2
        b2=L2*mean(q)'; f.b=b2
        g2=J(n,m,.)
        for(i=1;i<=n;i++) g2[i,]=q[i,]+(Gs[|(i-1)*m+1,1\i*m,p|]*b2)'
        v1=f.W0*mean(g1)'; v2=f.W1*mean(g2)'
        ds=J(m,p,0); m1=m2=J(n,p,.)
        for(i=1;i<=n;i++) {
            Gi=Gs[|(i-1)*m+1,1\i*m,p|]
            Oi=S0s[|(i-1)*m+1,1\i*m,m|]
            ds=ds+(Gi*(g1[i,]*v2)+g1[i,]'*(Gi'*v2)')/n
            m1[i,]=(G'*f.W0*g1[i,]'+Gi'*v1-G'*f.W0*Oi*v1)'
            m2[i,]=(G'*f.W1*g2[i,]'+Gi'*v2-G'*f.W1*g1[i,]'*(g1[i,]*v2))'
        }
        D=cholsolve(H2,G'*f.W1*ds)
        m1=m1:-mean(m1); m2=m2:-mean(m2)
        I1=-cholsolve(H1,m1')'
        f.phi_w=g1*L2'+(g1*L1')*D'
        f.phi_dc=-cholsolve(H2,m2')'+I1*D'
        // Dated nuisance coordinates: K_i = I_h # k_i'.
        C=J(h*d,m,0); Ft=J(m,h*d,0)
        Bs=J(n*m,h*d,0); ss=J(n,h*d,0)
        ee=Y-X*b1
        for(i=1;i<=n;i++) {
            lo=(i-1)*h+1; hi=i*h
            Ki=I(h)#K[i,]; Zi=Z[|lo,1\hi,m|]
            Bi=Zi'*Ki; si=Ki'*ee[lo..hi]
            Bs[|(i-1)*m+1,1\i*m,h*d|]=Bi; ss[i,]=si'
            C=C+si*g1[i,]/n
            Ft=Ft+((g1[i,]*v2)*Bi+g1[i,]'*(v2'*Bi))/n
        }
        // Block application of Q^{-1}; never form a full nuisance inverse.
        adjw=adjdc=J(n,p,0)
        for(i=1;i<=n;i++) {
            Bi=Bs[|(i-1)*m+1,1\i*m,h*d|]
            nu=J(h*d,1,0); Ui=J(h*d,m,0)
            for(j=1;j<=h;j++) {
                lo=(j-1)*d+1; hi=j*d
                nu[lo..hi]=Qi*ss[i,lo..hi]'
                Ui[|lo,1\hi,m|]=Qi*Bi[,lo..hi]'
            }
            adjw[i,]=(-R*Ft*nu)'
            adjdc[i,]=(-R*(Ui'*(C*v2)+C'*(Ui*v2)+Ft*nu))'
        }
        f.phi_w=f.phi_w+adjw
        f.phi_dc=f.phi_dc+adjdc
        f.phi_dc=f.phi_dc:-mean(f.phi_dc)
        if(correction=="w") f.phi=f.phi_w
        else if(correction=="dc") f.phi=f.phi_dc
        else f.phi=g1*L2' // native conventional uncorrected two-step
    }
    f.objective=0
    for(i=1;i<=n;i++) q[i,]=q[i,]+(Gs[|(i-1)*m+1,1\i*m,p|]*f.b)'
    f.objective=mean(q)*f.W1*mean(q)'
    f.b=f.b:/xscale'; f.b1=f.b1:/xscale'
    f.phi=f.phi:/xscale
    if(steps==2) {
        f.phi_w=f.phi_w:/xscale; f.phi_dc=f.phi_dc:/xscale
    }
    f.V=cross(f.phi,f.phi)/(n*n)
    f.W0=diag(1:/zscale)*f.W0*diag(1:/zscale)
    f.W1=diag(1:/zscale)*f.W1*diag(1:/zscale)
    f.N=n; f.h=h; f.p=p; f.m=m; f.d=d; f.steps=steps
    f.Y=Y; f.X=X:*xscale; f.Z=Z:*zscale; f.K=K; f.ids=ids; f.correction=correction
    if(hasmissing(f.V) | min(diagonal(f.V))<=0) xtwct_fail("invalid coefficient covariance")
    return(f)
}

xtwct_last=xtwct_result()

void xtwct_from_stata(string scalar y, string scalar x, string scalar z,
    string scalar yr, string scalar xr, string scalar zr,
    string scalar k, string scalar id, string scalar eq, string scalar first,
    string scalar obs, real scalar h, real scalar steps, string scalar correction,
    string scalar bn, string scalar vn, string scalar b1n, string scalar w0n,
    string scalar w1n, string scalar infon)
{
    external struct xtwct_result scalar xtwct_last
    real matrix K,X,Z,XR,ZR
    real colvector ids
    real rowvector nr,np
    ids=st_data(.,id,first)
    if(strtrim(k)=="") K=J(rows(ids),1,1)
    else {
        K=st_data(.,tokens(k),first); K=(J(rows(K),1,1),K)
    }
    X=st_data(.,tokens(x),eq); Z=st_data(.,tokens(z),eq)
    XR=st_data(.,tokens(xr),eq); ZR=st_data(.,tokens(zr),eq)
    nr=sqrt(colsum(XR:^2)); np=sqrt(colsum(X:^2))
    if(min(nr)<=0 | min(np:/(nr:+(nr:==0)))<=1e-12)
        xtwct_fail("structural column is zero or numerically absorbed by dated CT")
    nr=sqrt(colsum(ZR:^2)); np=sqrt(colsum(Z:^2))
    if(min(nr)<=0 | min(np:/(nr:+(nr:==0)))<=1e-12)
        xtwct_fail("instrument column is zero or numerically absorbed by dated CT")
    xtwct_last=xtwct_compute(st_data(.,y,eq),X,Z,K,ids,h,steps,correction)
    xtwct_last.Yraw=st_data(.,yr,eq)
    xtwct_last.Xraw=XR
    xtwct_last.Zraw=ZR
    xtwct_last.obs=st_data(.,obs,eq)
    st_matrix(bn,xtwct_last.b'); st_matrix(vn,xtwct_last.V)
    st_matrix(b1n,xtwct_last.b1'); st_matrix(w0n,xtwct_last.W0)
    st_matrix(w1n,xtwct_last.W1)
    st_matrix(infon,(xtwct_last.N,h,xtwct_last.m,xtwct_last.d,xtwct_last.objective))
}

void xtwct_mark_sample(string scalar variable)
{
    external struct xtwct_result scalar xtwct_last
    st_store(xtwct_last.obs,variable,J(rows(xtwct_last.obs),1,1))
}

void xtwct_cache_levels(string scalar rawvars,string scalar partvars,
    real scalar waves,string scalar projectionname)
{
    external struct xtwct_result scalar xtwct_last
    real matrix raw,part,P,K,V,B,residual
    real colvector index
    real scalar j,n,d,s
    n=xtwct_last.N; d=xtwct_last.d; K=xtwct_last.K
    raw=st_data(.,tokens(rawvars)); part=st_data(.,tokens(partvars)); s=cols(raw)
    if(rows(raw)!=n*waves | rows(part)!=rows(raw) | cols(part)!=s)
        xtwct_fail("nonconformable level projection cache")
    P=J(waves*d,s,.)
    for(j=1;j<=waves;j++) {
        index=(0::(n-1)):*waves:+j
        V=raw[index,]; B=cholsolve(cross(K,K),cross(K,V))
        residual=V-K*B
        if(hasmissing(B) | max(abs(residual-part[index,]):/(1:+abs(residual)))>1e-8)
            xtwct_fail("dated OLS/reghdfe projection mismatch")
        P[|(j-1)*d+1,1\j*d,s|]=B
    }
    xtwct_last.level_raw=raw; xtwct_last.level_wct=part
    xtwct_last.projection=P; xtwct_last.sources=tokens(rawvars)
    st_matrix(projectionname,P)
}

real colvector xtwct_members(real colvector ids, real rowvector wanted)
{
    real scalar i
    transmorphic scalar lookup
    real colvector out
    lookup=asarray_create("real",1)
    for(i=1;i<=cols(wanted);i++) asarray(lookup,wanted[i],1)
    out=J(rows(ids),1,0)
    for(i=1;i<=rows(ids);i++) out[i]=asarray_contains(lookup,ids[i])
    return(out)
}

void xtwct_check_stages(string scalar bname,string scalar b1name)
{
    external struct xtwct_result scalar xtwct_last
    real matrix b,b1
    b=st_matrix(bname); b1=st_matrix(b1name)
    if(max(abs(b[1,1..xtwct_last.p]'-xtwct_last.b):/(1:+abs(xtwct_last.b)))>1e-8 |
       max(abs(b1'-xtwct_last.b1):/(1:+abs(xtwct_last.b1)))>1e-8)
        xtwct_fail("stored stages do not match reconstructed specification")
}

void xtwct_check_native(string scalar bn,string scalar vn,string scalar br,string scalar vr,
    real scalar p,real scalar covariance)
{
    real matrix b,V,r,s
    b=st_matrix(bn); V=st_matrix(vn); r=st_matrix(br); s=st_matrix(vr)
    if(max(abs(b[1,1..p]-r):/(1:+abs(r)))>1e-8) xtwct_fail("native/reduced coefficient mismatch")
    if(covariance & max(abs(V[|1,1\p,p|]-s):/(1:+abs(s)))>1e-8)
        xtwct_fail("explicit/reconstructed covariance mismatch")
}

void xtwct_pair(real matrix PR,real matrix PU,real rowvector bR,real rowvector bU,
    string scalar vr,string scalar vu,string scalar cr,string scalar joint,
    string scalar delta,string scalar vd,string scalar stat)
{
    real matrix R,U,C,D,Di,S
    real colvector margin
    real rowvector difference
    real scalar n,scale
    n=rows(PR)
    if(n!=rows(PU) | cols(PR)!=cols(PU)) xtwct_fail("nonconformable paired contributions")
    R=cross(PR,PR)/(n*n); U=cross(PU,PU)/(n*n); C=cross(PR,PU)/(n*n)
    D=cross(PR-PU,PR-PU)/(n*n)
    margin=diagonal(R)+diagonal(U)
    if(min(margin)<=0 | min(diagonal(D):/margin)<=1e-12) xtwct_fail("degenerate paired contrast")
    S=diag(1:/sqrt(diagonal(D)))
    Di=S*xtwct_inv(S*D*S,"paired contrast covariance")*S
    difference=bR-bU
    st_matrix(vr,R); st_matrix(vu,U); st_matrix(cr,C)
    st_matrix(joint,(R,C\C',U)); st_matrix(delta,difference); st_matrix(vd,D)
    st_matrix(stat,difference*Di*difference')
}

void xtwct_matrix_csv(real matrix A, string scalar path, string rowvector names)
{
    real scalar fh,i
    fh=fopen(path,"w")
    fput(fh,invtokens(names,","))
    for(i=1;i<=rows(A);i++) fput(fh,invtokens(strofreal(A[i,],"%24.17g"),","))
    fclose(fh)
}

void xtwct_export(string scalar directory)
{
    external struct xtwct_result scalar xtwct_last
    real scalar i,j,n,h,p,m,d,fh,waves
    real matrix A
    string rowvector names
    n=xtwct_last.N; h=xtwct_last.h; p=xtwct_last.p; m=xtwct_last.m; d=xtwct_last.d
    A=(xtwct_last.ids#J(h,1,1),J(n,1,1)#(1::h),xtwct_last.Yraw,xtwct_last.Y)
    names=("id","t","y_raw","y_wct")
    for(j=1;j<=p;j++) {
        A=(A,xtwct_last.Xraw[,j],xtwct_last.X[,j])
        names=(names,"x"+strofreal(j)+"_raw","x"+strofreal(j)+"_wct")
    }
    for(j=1;j<=m;j++) {
        A=(A,xtwct_last.Zraw[,j],xtwct_last.Z[,j])
        names=(names,"z"+strofreal(j)+"_raw","z"+strofreal(j)+"_wct")
    }
    A=(A,xtwct_last.K#J(h,1,1))
    for(j=1;j<=d;j++) names=(names,"k"+strofreal(j))
    xtwct_matrix_csv(A,directory+"/arrays.csv",names)
    xtwct_matrix_csv((xtwct_last.b,xtwct_last.b1),directory+"/estimates.csv",("b","b1"))
    names=J(1,p,""); for(j=1;j<=p;j++) names[j]="x"+strofreal(j)
    xtwct_matrix_csv(xtwct_last.V,directory+"/covariance.csv",names)
    names=J(1,p,""); for(j=1;j<=p;j++) names[j]="phi"+strofreal(j)
    xtwct_matrix_csv((xtwct_last.ids,xtwct_last.phi),directory+"/contributions.csv",("id",names))
    names=J(1,m,""); for(j=1;j<=m;j++) names[j]="z"+strofreal(j)
    xtwct_matrix_csv(xtwct_last.W0,directory+"/weight0.csv",names)
    xtwct_matrix_csv(xtwct_last.W1,directory+"/weight1.csv",names)
    waves=rows(xtwct_last.level_raw)/n
    A=(xtwct_last.ids#J(waves,1,1),J(n,1,1)#(1::waves))
    names=("id","wave")
    for(j=1;j<=cols(xtwct_last.level_raw);j++) {
        A=(A,xtwct_last.level_raw[,j],xtwct_last.level_wct[,j])
        names=(names,xtwct_last.sources[j]+"_raw",xtwct_last.sources[j]+"_wct")
    }
    A=(A,xtwct_last.K#J(waves,1,1))
    for(j=1;j<=d;j++) names=(names,"k"+strofreal(j))
    xtwct_matrix_csv(A,directory+"/levels.csv",names)
    xtwct_matrix_csv(xtwct_last.projection,directory+"/projection.csv",xtwct_last.sources)
    fh=fopen(directory+"/metadata.json","w")
    fput(fh,"{"+char(34)+"steps"+char(34)+":"+strofreal(xtwct_last.steps)+","+char(34)+"vce"+char(34)+":"+char(34)+xtwct_last.correction+char(34)+","+char(34)+"support_waves"+char(34)+":"+strofreal(waves)+","+char(34)+"firsteq_wave"+char(34)+":"+strofreal(waves-h+1)+"}")
    fclose(fh)
}
end
