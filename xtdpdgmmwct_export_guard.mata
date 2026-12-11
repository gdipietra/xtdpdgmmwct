capture mata: mata drop xtwct_export()
mata:
real scalar xtwct_export_guard_version() return(1)
void xtwct_export(string scalar directory)
{
    external struct xtwct_result scalar xtwct_last
    real scalar i,j,n,h,p,m,d,fh,waves
    real matrix A
    string rowvector names
    if(xtwct_last.correction=="as_support" | xtwct_last.correction=="linear_igmm_support" | st_global("e(wct_moment_family)")=="AB_AS" | st_global("e(wct_algorithm)")=="igmm")
        xtwct_fail("use the estimator-specific IGMM or AS matrices for this fit")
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
