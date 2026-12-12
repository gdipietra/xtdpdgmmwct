/* Design for postestimation. No optimizer, weight updates or estimation commands. */
mata:
struct xtwct_postdesign {
    real scalar n,h,p,d
    real colvector ids,y,yp
    real matrix K,X,Xp,Z,Zp,L,Lp,phi,Pi
}
xtwct_pd=xtwct_postdesign()

// Columns follow (y,X) in the modeled level equations. Each source's
// d coefficients at t-lag occupy consecutive rows in the saved Pi.
real matrix xtwct_postloadings(real matrix saved, real rowvector sources,
    real rowvector lags, real scalar d, real scalar first, real scalar T)
{
    real scalar j,last,waves
    real matrix out
    waves=rows(saved)/d
    last=first+T-1
    if(waves!=floor(waves) | last!=waves | first<1 | cols(lags)!=cols(sources) |
       any(lags:<0) | any(lags:!=floor(lags)) | first<=max(lags) |
       any(sources:<1) | any(sources:>cols(saved))) _error(503)
    out=J(d*T,cols(sources),.)
    for(j=1;j<=cols(sources);j++)
        out[,j]=saved[(first-1-lags[j])*d+1..(last-lags[j])*d,sources[j]]
    if(hasmissing(out)) _error(459)
    return(out)
}

real matrix xtwct_postcols(string scalar names,string scalar mask)
{
    if (strtrim(names)=="") return(J(sum(st_data(.,mask)),0,.))
    return(st_data(.,tokens(names),mask))
}

void xtwct_postres_all(string scalar raw,string scalar targets,string scalar kvals,
    string scalar first,real scalar waves,string scalar piname,real scalar categorical)
{
    real matrix K,B,V,C,F
    real colvector ix,base,cell
    real scalar t,n,d
    n=sum(st_data(.,first)); K=(J(n,1,1),xtwct_postcols(kvals,first))
    B=st_matrix(piname); d=cols(K); base=(0::(n-1))*waves
    if(rows(B)!=waves*d | cols(B)!=cols(tokens(raw))) _error(503)
    if(categorical) cell=1:+K[,2..d]*(1::(d-1))
    for(t=1;t<=waves;t++) {
        ix=base:+t
        C=B[(t-1)*d+1..t*d,]
        if(categorical) {
            C[2..d,]=C[2..d,]:+C[1,]
            F=C[cell,]
        }
        else F=K*C
        V=st_data(ix,tokens(raw))-F
        if(hasmissing(V)) _error(459)
        st_store(ix,tokens(targets),V)
    }
}

// Archived fits predate the projection checksum. On replay their residuals
// must satisfy the dated normal equations on the original complete panels.
void xtwct_postverify(string scalar raw,string scalar residuals,string scalar kvals,
    string scalar first,real scalar waves)
{
    real matrix K,U,V
    real rowvector knorm
    real colvector base,ix
    real scalar t,n
    n=sum(st_data(.,first)); K=(J(n,1,1),xtwct_postcols(kvals,first))
    knorm=sqrt(colsum(K:^2)); base=(0::(n-1))*waves
    for(t=1;t<=waves;t++) {
        ix=base:+t; U=st_data(ix,tokens(residuals)); V=st_data(ix,tokens(raw))
        if(max(abs(cross(K,U)):/(1:+knorm'*sqrt(colsum(V:^2))))>1e-8) {
            errprintf("Stored projection coefficients fail the dated normal equations.\n")
            _error(459)
        }
    }
}

void xtwct_postcapture(string scalar id,string scalar first,string scalar lev,string scalar fd,
    string scalar kvals,string scalar y,string scalar x,string scalar yp,string scalar xp,
    string scalar z,string scalar zp,string scalar l,string scalar lp,real scalar h)
{
    external struct xtwct_postdesign scalar xtwct_pd
    struct xtwct_postdesign scalar a
    a.ids=st_data(.,id,first); a.n=rows(a.ids); a.h=h
    a.K=(J(a.n,1,1),xtwct_postcols(kvals,first)); a.d=cols(a.K)
    a.y=st_data(.,y,lev); a.X=xtwct_postcols(x,lev); a.p=cols(a.X)
    a.yp=st_data(.,yp,lev); a.Xp=xtwct_postcols(xp,lev)
    a.Z=xtwct_postcols(z,fd); a.Zp=xtwct_postcols(zp,fd)
    a.L=xtwct_postcols(l,lev); a.Lp=xtwct_postcols(lp,lev)
    if(rows(a.y)!=a.n*(h+1) | rows(a.Z)!=a.n*h | hasmissing(a.y) | hasmissing(a.X))
        _error(459)
    xtwct_pd=a
}
end
