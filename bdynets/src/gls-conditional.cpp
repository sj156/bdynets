// Gaussian path integral at fixed uncorrected log intensity. O(n) after
// the n independent Gaussian observation rows have been projected.
// d and u include any auxiliary Gaussian observations on the path.
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// [[Rcpp::export(name = ".agls_smooth_moments")]]
List agls_smooth_moments(NumericVector d, NumericVector u, NumericVector W) {
  const int n=W.size();
  if(!n || d.size()!=n || u.size()!=n) stop("Invalid smoothing dimensions");
  NumericVector g(n), m(n), V(n), step2(n), mean(n+1), var(n+1);
  double p=1., r=0., logdet=0.;
  for(int t=0;t<n;++t) {
    if(!(d[t]>=0. && W[t]>0.))stop("Invalid smoothing precision");
    g[t]=1./(1.+W[t]*p);
    V[t]=W[t]*g[t];
    m[t]=r*V[t];
    logdet-=std::log(g[t]);
    p=p*g[t]+d[t];
    r=r*g[t]+u[t];
  }
  logdet+=std::log(p);
  mean[n]=r/p; var[n]=1./p;
  for(int t=n-1;t>=0;--t){
    mean[t]=m[t]+g[t]*mean[t+1];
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
