// Conditional path draw for stationary AR(1) network effects.  The entire
// realized log predictor is held fixed, so neither the count likelihood
// nor the mean correction enters the update.
#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>

using namespace Rcpp;

// [[Rcpp::export(name = ".agls_ar_refresh")]]
List agls_ar_refresh(NumericMatrix H, NumericVector beta, NumericVector h,
                     NumericMatrix f, double sigma, double omega,
                     NumericMatrix precision, NumericMatrix Ws,
                     Nullable<NumericVector> grid_tilt, double phi,
                     IntegerVector steps) {
  const int n=H.nrow(), k=H.ncol(), ng=Ws.ncol();
  if (!(n>0 && k>0 && beta.size()==n+1 && h.size()==n &&
        f.nrow()==n && f.ncol()==k && precision.nrow()==k &&
        precision.ncol()==k && Ws.nrow()==n && ng>0 && steps.size()==n &&
        sigma>0. && std::isfinite(sigma) && omega>=0. && omega<1. &&
        std::abs(phi)<1.)) stop("Invalid AR path refresh inputs");
  NumericVector lw(ng);
  if (grid_tilt.isNotNull()) {
    NumericVector tilt(grid_tilt);
    if (tilt.size()!=ng) stop("Incorrect number of AR grid tilt weights");
    std::copy(tilt.begin(),tilt.end(),lw.begin());
  }

  // Precision T for the stationary scalar process with possibly unequal
  // gaps, applied to both the common component and graph contrasts.
  std::vector<double> td(n), tl(n), ar(n), noise(n);
  td[0]=noise[0]=1.;
  for (int i=1;i<n;++i) {
    if (steps[i]<1) stop("Invalid AR time step");
    const double r=ar[i]=std::pow(phi,steps[i]);
    const double v=1.-r*r;
    noise[i]=std::sqrt(v);
    td[i-1]+=r*r/v;
    td[i]=1./v;
    tl[i]=-r/v;
  }

  // As in work-path.cpp, split off the precision-weighted mean using
  // q=K^-1 1 and s=1'q to avoid cancellation near omega=1.
  std::vector<double> q(k), center(n), fbar(n), x(n), e(n);
  double s=0.;
  for (int j=0;j<k;++j) {
    for (int l=0;l<k;++l) q[j]+=precision(l,j);
    s+=q[j];
  }
  const double a=sigma*std::sqrt(omega), b=sigma*std::sqrt(1.-omega);
  if (!(s>0. && std::isfinite(s) && b>0.)) stop("Invalid AR graph precision or scale");
  const double root=std::sqrt(s), sd=std::hypot(a,b/root);
  const double ca=a/sd, cb=(b/root)/sd;
  for (int j=0;j<k;++j) for (int i=0;i<n;++i) {
    center[i]+=(H(i,j)-H(i,0))*(q[j]/s);
    fbar[i]+=f(i,j)*(q[j]/s);
  }
  NumericMatrix F(n,k), CP(n,k);
  for (int i=0;i<n;++i) {
    x[i]=(H(i,0)+center[i])/sd;
    e[i]=ca*h[i]+cb*root*fbar[i];
    for (int j=0;j<k;++j) F(i,j)=((H(i,j)-H(i,0))-center[i])/b;
  }
  for (int j=0;j<k;++j) for (int l=0;l<k;++l) {
    const double w=precision(l,j);
    if (w!=0.) for (int i=0;i<n;++i) CP(i,j)+=w*F(i,l);
  }

  // Increment d = new path - old path after integrating beta_0. The
  // observation kernel has log density score'd - d'Jd/2. The two bands
  // of J are multipliers of the corresponding entries of T.
  std::vector<double> jd(n), jl(n), score(n), dz(n);
  for (int i=0;i<n;++i) {
    jd[i]=x[i]*x[i];
    if (i) jl[i]=x[i]*x[i-1];
    double r=td[i]*e[i];
    if (i) r+=tl[i]*e[i-1];
    if (i+1<n) r+=tl[i+1]*e[i+1];
    score[i]=x[i]*r;
    dz[i]=beta[i+1]-(i ? beta[i] : 0.);
  }
  for (int j=0;j<k;++j) for (int i=0;i<n;++i) {
    const double c=CP(i,j);
    jd[i]+=c*F(i,j);
    if (i) jl[i]+=c*F(i-1,j);
    double r=td[i]*(f(i,j)-fbar[i]);
    if (i) r+=tl[i]*(f(i-1,j)-fbar[i-1]);
    if (i+1<n) r+=tl[i+1]*(f(i+1,j)-fbar[i+1]);
    score[i]+=c*r;
  }
  for (int i=0;i<n;++i) {
    jd[i]*=td[i];
    jl[i]*=tl[i];
  }

  // Factor J + Q_W = L diag(D) L' by a linear pass. Store each factor
  // and mode until the discrete variance path is drawn. Work in shifted
  // coordinates even in the small-noise limit.
  NumericMatrix D(n,ng), L(n,ng), mode(n,ng);
  std::vector<double> inv(n);
  for (int g=0;g<ng;++g) {
    double val=0.;
    for (int i=0;i<n;++i) {
      if (!(Ws(i,g)>0. && std::isfinite(Ws(i,g)))) stop("Invalid AR path variance");
      inv[i]=1./(Ws(i,g)+(i==0));
    }
    for (int i=0;i<n;++i) {
      double p=jd[i]+inv[i], u=score[i]-dz[i]*inv[i];
      if (i+1<n) {
        p+=inv[i+1];
        u+=dz[i+1]*inv[i+1];
      }
      if (i) {
        const double off=jl[i]-inv[i];
        L(i,g)=off/D(i-1,g);
        p-=L(i,g)*off;
        u-=L(i,g)*mode(i-1,g);
      }
      if (!(p>0. && std::isfinite(p))) stop("Invalid AR path precision");
      D(i,g)=p;
      mode(i,g)=u;
      val+=std::log(p)-std::log(inv[i]);
    }
    for (int i=n-1;i>=0;--i) {
      mode(i,g)/=D(i,g);
      if (i+1<n) mode(i,g)-=L(i+1,g)*mode(i+1,g);
    }
    for (int i=0;i<n;++i) {
      const double d=mode(i,g), prev=i ? mode(i-1,g) : 0.;
      const double w=dz[i]+d-prev;
      val+=inv[i]*w*w+d*(jd[i]*d+2.*(jl[i]*prev-score[i]));
    }
    lw[g]-=.5*val;
    if (!std::isfinite(lw[g])) stop("Invalid AR path log weight");
  }
  int g=0;
  if (ng>1) {
    const double mx=*std::max_element(lw.begin(),lw.end());
    double total=0.;
    for (double v:lw) total+=std::exp(v-mx);
    double u=unif_rand()*total;
    while (g+1<ng && (u-=std::exp(lw[g]-mx))>0.) ++g;
  }

  NumericVector B(n+1), level(n);
  std::vector<double> delta(n);
  double z=0.;
  for (int i=n-1;i>=0;--i) {
    z=norm_rand()/std::sqrt(D(i,g))-(i+1<n ? L(i+1,g)*z : 0.);
    delta[i]=mode(i,g)+z;
    B[i+1]=beta[i+1]+delta[i];
  }
  const double w=Ws(0,g);
  B[0]=B[1]/(1.+w)+std::sqrt(w/(1.+w))*norm_rand();

  // The orthogonal completion has the same stationary AR law and is
  // independent of the identified weighted mean at *all* times.
  z=0.;
  for (int i=0;i<n;++i) {
    z=ar[i]*z+noise[i]*norm_rand();
    const double u=e[i]-x[i]*delta[i];
    level[i]=ca*u+cb*z;
    const double common=(cb*u-ca*z)/root;
    for (int j=0;j<k;++j)
      F(i,j)=(f(i,j)-fbar[i])+common-F(i,j)*delta[i];
  }
  return List::create(_["beta"]=B, _["h"]=level, _["f"]=F,
                      _["index"]=g+1, _["log_weights"]=lw);
}
