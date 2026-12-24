#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <math.h>
SEXP hinge_boot(SEXP xs, SEXP ord, SEXP ds, SEXP us, SEXP fs, SEXP zs,
                SEXP cs, SEXP ss) {
  const int n=Rf_length(xs), m=Rf_length(ds), B=Rf_nrows(us), p=Rf_ncols(zs);
  const int *idx=INTEGER(ord);
  const double *x=REAL(xs), *d=REAL(ds), *u=REAL(us), *f=REAL(fs);
  const double *z=REAL(zs), *c=REAL(cs), *s=REAL(ss);
  SEXP out=PROTECT(Rf_allocVector(REALSXP,B));
  double *ans=REAL(out);

  enum {T=128};
  double proj[12*T], sum[T], sumx[T], tmp[T];
  if(p>12 || Rf_ncols(us)!=n || Rf_nrows(zs)!=n || Rf_ncols(cs)!=m ||
     Rf_nrows(cs)!=p || Rf_length(fs)!=n || Rf_length(ss)!=m ||
     Rf_length(ord)!=n) Rf_error("Invalid dimensions");
  for(int i=0;i<n;i++) if(idx[i]<1 || idx[i]>n) Rf_error("Invalid sorting index");
  for(int a=0; a<B; a+=T) {
    int k=(B-a<T) ? B-a : T;
    for(int q=0;q<p*T;q++) proj[q]=0.;
    for(int b=0;b<k;b++) ans[a+b]=sum[b]=sumx[b]=0.;
    for(int i=0;i<n;i++){
      const double *v=u+B*i+a;
      for(int j=0;j<p;j++){
        double coeff=z[i+n*j];
        for(int b=0;b<k;b++) proj[T*j+b]+=v[b]*coeff;
      }
    }
    int l=0;
    for(int j=m-1;j>=0;j--){
      while(l<n && x[idx[l]-1]>d[j]){
        int i=idx[l++]-1;
        const double *v=u+B*i+a;
        if(f[i]!=0.) for(int b=0;b<k;b++){
          double val=f[i]*v[b];
          sum[b]+=val; sumx[b]+=val*x[i];
        }
      }
      for(int b=0;b<k;b++) tmp[b]=sumx[b]-d[j]*sum[b];
      for(int h=0;h<p;h++){
        double coeff=c[j*p+h];
        for(int b=0;b<k;b++) tmp[b]-=coeff*proj[h*T+b];
      }
      for(int b=0;b<k;b++){
        double val=fabs(tmp[b])*s[j];
        if(val>ans[a+b]) ans[a+b]=val;
      }
    }
  }
  UNPROTECT(1);
  return out;
}
