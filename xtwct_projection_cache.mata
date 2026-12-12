/* Recover all dated projection coefficients on the expanded Stata dictionary. */
mata:
real scalar xtwctp_version() return(1)

void xtwctp_cache(string scalar rawvars, string scalar partvars,
    real scalar waves, string scalar out, real scalar cellcache, string scalar saved)
{
    external struct xtwct_result scalar xtwct_last
    real matrix K,raw,part,P,wide,B,V,U,fit,cells
    real colvector ix,cell,rep
    real rowvector colsj
    real scalar n,d,s,t,i
    K=xtwct_last.K; n=rows(K); d=cols(K)
    raw=st_data(.,tokens(rawvars)); part=st_data(.,tokens(partvars)); s=cols(raw)
    if (rows(raw)!=n*waves | rows(part)!=rows(raw) | cols(part)!=s)
        xtwct_fail("nonconformable dated projection histories")
    P=J(waves*d,s,.)
    if (saved!="") {
        P=st_matrix(saved)
        if (rows(P)!=waves*d | cols(P)!=s | hasmissing(P))
            xtwct_fail("saved projection coefficients do not match this dictionary")
    }
    else if (cellcache) {
        // Dummy columns are in the exact reference-category order of fvexpand.
        cell=1:+K[,2..d]*(1::(d-1))
        if (min(cell)<1 | max(cell)>d | max(rowsum(K[,2..d]))>1)
            xtwct_fail("categorical baseline columns do not form a partition")
        rep=J(d,1,.)
        for (i=1;i<=n;i++) rep[cell[i]]=i
        if (hasmissing(rep)) xtwct_fail("categorical projection has an empty category")
    }
    else {
        // The same K applies on every date in the balanced panel. Factor its
        // Gram matrix once for all source variables and dates.
        wide=J(n,waves*s,.)
        for (t=1;t<=waves;t++) {
            ix=(0::(n-1)):*waves:+t
            wide[,(t-1)*s:+(1..s)]=raw[ix,]
        }
        B=cholsolve(cross(K,K),cross(K,wide))
        if (hasmissing(B)) xtwct_fail("dated projection Gram is singular")
    }
    for (t=1;t<=waves;t++) {
        ix=(0::(n-1)):*waves:+t; colsj=(t-1)*s:+(1..s)
        V=raw[ix,]; U=part[ix,]
        if (saved!="") {
            fit=K*P[|(t-1)*d+1,1\t*d,s|]
            if (max(abs(cross(K,U)) :/
                (1:+sqrt(colsum(K:^2))'*sqrt(colsum(V:^2))))>1e-8)
                xtwct_fail("saved projection fails the dated normal equations")
        }
        else if (cellcache) {
            cells=V[rep,]-U[rep,]
            B=(cells[1,]\cells[2..d,]:-cells[1,])
            P[|(t-1)*d+1,1\t*d,s|]=B
            fit=cells[cell,]
        }
        else {
            P[|(t-1)*d+1,1\t*d,s|]=B[,colsj]
            fit=K*B[,colsj]
        }
        if (hasmissing(fit) | max(abs(V-fit-U):/(1:+abs(U)))>1e-8)
            xtwct_fail("cached coefficients disagree with reghdfe residuals")
    }
    xtwct_last.level_raw=raw; xtwct_last.level_wct=part
    xtwct_last.projection=P; xtwct_last.sources=tokens(rawvars)
    st_matrix(out,P)
}
end
