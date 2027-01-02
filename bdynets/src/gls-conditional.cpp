// Gaussian path integral at fixed uncorrected log intensity. O(n) after
// the n independent Gaussian observation rows have been projected.
// d and u include any auxiliary Gaussian observations on the path.
#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

namespace {
// Precision filter shared by the full smoother and the grid-only pass.
// V is optional when the caller needs only the conditional means.
double smooth_mean(int n, const double* d, const double* u, const double* W,
                   double* g, double* m, double* mean, double* V=nullptr, double* last=nullptr) {
  double p=1., r=0., logdet=0.;
  for(int t=0;t<n;++t) {
    if(!(d[t]>=0. && W[t]>0. && std::isfinite(W[t])))stop("Invalid smoothing precision");
    g[t]=1./(1.+W[t]*p);
    const double noise=W[t]*g[t];
    if(V) V[t]=noise;
    m[t]=r*noise;
    logdet-=std::log(g[t]);
    p=p*g[t]+d[t];
    r=r*g[t]+u[t];
  }
  logdet+=std::log(p);
  mean[n]=r/p;
  if(last) *last=1./p;
  for(int t=n-1;t>=0;--t) mean[t]=m[t]+g[t]*mean[t+1];
  return logdet;
}
} // namespace

// [[Rcpp::export(name = ".agls_collapsed_weights", rng = false)]]
NumericVector agls_collapsed_weights(NumericVector J, NumericVector u, NumericVector beta,
                                     NumericMatrix Ws) {
  const int n=Ws.nrow(), grids=Ws.ncol();
  if(!n || !grids || J.size()!=n || u.size()!=n || beta.size()!=n+1)
    stop("Invalid collapsed weight dimensions.");
  // Integrate over displacements from beta[1:n] to keep the score
  // stable at tiny RE variances. Marginalizing beta[0] adds one to W[0].
  std::vector<double> dz(n), V(n), score(n), g(n), m(n), delta(n+1);
  NumericVector lw(grids);
  dz[0]=beta[1];
  for(int t=1;t<n;t++) dz[t]=beta[t+1]-beta[t];
  for(int i=0;i<grids;i++) {
    const double* W=Ws.begin()+static_cast<R_xlen_t>(i)*n;
    double next=0.;
    for(int t=n-1;t>=0;--t) {
      V[t]=W[t]+(t==0 ? 1. : 0.);
      const double r=dz[t]/V[t];
      score[t]=u[t]-r+next;
      next=r;
    }
    const double logdet=smooth_mean(n,J.begin(),score.data(),W,g.data(),m.data(),delta.data());
    long double prior=0., obs=0.;
    delta[0]=0.;
    for(int t=0;t<n;t++) {
      const double a=delta[t+1];
      const double step=dz[t]+(a-delta[t]);
      prior+=step*step/V[t];
      obs+=a*(J[t]*a-2.*u[t]);
    }
    lw[i]=-.5*(static_cast<double>(prior)+static_cast<double>(obs)+logdet);
  }
  return lw;
}

// [[Rcpp::export(name = ".agls_smooth_moments")]]
List agls_smooth_moments(NumericVector d, NumericVector u, NumericVector W) {
  const int n=W.size();
  if(!n || d.size()!=n || u.size()!=n) stop("Invalid smoothing dimensions");
  NumericVector g(n), m(n), V(n), step2(n), mean(n+1), var(n+1);
  const double logdet=smooth_mean(n,d.begin(),u.begin(),W.begin(),g.begin(),m.begin(),mean.begin(),V.begin(),var.begin()+n);
  for(int t=n-1;t>=0;--t){
    var[t]=V[t]+g[t]*g[t]*var[t+1];
    double diff=mean[t+1]-mean[t], q=1.-g[t];
    step2[t]=diff*diff+V[t]+q*q*var[t+1];
  }
  return List::create(_["mean"]=mean,_["var"]=var,_["step2"]=step2,
    _["gain"]=g,_["noise"]=V,_["logdet"]=logdet);
}

// [[Rcpp::export(name = ".agls_sample_moments")]]
NumericVector agls_sample_moments(NumericVector mean, NumericVector g,
                                  NumericVector V, double last) {
  const int n=g.size();
  if(!n || mean.size()!=n+1 || V.size()!=n || !(last>0.))stop("Invalid draw dimensions");
  NumericVector x(n+1);
  x[n]=mean[n]+std::sqrt(last)*norm_rand();
  for(int t=n-1;t>=0;--t)
    x[t]=mean[t]+g[t]*(x[t+1]-mean[t+1])+std::sqrt(V[t])*norm_rand();
  return x;
}
