// Independent-in-time Gaussian log-rate effects with the lognormal mean correction.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;

namespace {
inline double sqr_re(double z) { return z * z; }

// Stepping out with a randomly split finite budget. The width may depend
// on the data and fixed conditioning variables, never on the old coordinate.
template <typename LogDensity>
double re_slice(double old, double width, LogDensity logp) {
  const double level = logp(old) - exp_rand();
  if (!std::isfinite(level) || !(width > 0.)) stop("Invalid RE-GLS slice start");
  double lo = old - width * unif_rand(), hi = lo + width;
  int l = static_cast<int>(32 * unif_rand()), r = 31 - l;
  while (l-- > 0 && logp(lo) > level) lo -= width;
  while (r-- > 0 && logp(hi) > level) hi += width;
  for (int i = 0; i < 200; ++i) {
    const double prop = lo + unif_rand() * (hi - lo);
    const double lp = logp(prop);
    if (std::isfinite(lp) && lp >= level) return prop;
    if (prop < old) lo = prop;
    else hi = prop;
  }
  stop("RE-GLS slice failed");
}

// Conditional density proportional to N(x | m,1/q) times
// exp(y * d*x - exp(offset + d*x)).
double re_cell(double x, double m, double q, double y, double d, double offset) {
  return re_slice(x, 3. / std::sqrt(q + y * d * d), [&](double z) {
    return -.5 * q * sqr_re(z-m) + y*d*z - std::exp(offset + d*z);
  });
}
} // namespace

// [[Rcpp::export]]
List graph_effects(NumericMatrix y, NumericMatrix fixed, NumericVector h,
                          NumericMatrix f, NumericMatrix precision,
                          double sigma, double omega, double sigma0, double volume) {
  const int n = y.nrow(), k = y.ncol();
  if (!(n>0 && k>0 && h.size()==n && f.nrow()==n && f.ncol()==k &&
        fixed.nrow()==n && fixed.ncol()==k && precision.nrow()==k && precision.ncol()==k &&
        sigma>0. && sigma0>0. && omega==0.))
    stop("Invalid RE-GLS update arguments");
  NumericVector H = clone(h);
  NumericMatrix G = clone(f);
  double a = sigma * std::sqrt(omega), b = sigma * std::sqrt(1.-omega);
  const double half = .5 * sigma * sigma;
  std::vector<double> graph_sum(k,0.), counts(n,0.), mu(n,0.), part(n,0.);
  double s = 0.;
  for (int j=0; j<k; ++j) {
    if (!(precision(j,j)>0.)) stop("Invalid RE-GLS precision");
    for (int i=0; i<k; ++i) graph_sum[j] += precision(i,j);
    s += graph_sum[j];
    for (int t=0; t<n; ++t) {
      counts[t] += y(t,j);
      mu[t] += std::exp(fixed(t,j) + b*G(t,j) - half);
    }
  }
  if (!(s>0.)) stop("Invalid RE-GLS precision sum");
  for (int t=0; t<n; ++t)
    H[t] = re_cell(H[t], 0., 1., counts[t], a, std::log(mu[t]));

  // Given the other sites, each time point has a scalar graph conditional.
  for (int pass=0; pass<2; ++pass) for (int i=0; i<k; ++i) {
    const int j = pass==0 ? i : k-i-1;
    const double q = precision(j,j);
    std::fill(part.begin(), part.end(), 0.);
    for (int l=0; l<k; ++l) if (l!=j && precision(l,j)!=0.) {
      const double w = -precision(l,j)/q;
      for (int t=0; t<n; ++t) part[t] += w * G(t,l);
    }
    for (int t=0; t<n; ++t)
      G(t,j) = re_cell(G(t,j), part[t], q, y(t,j), b, fixed(t,j) + a*H[t] - half);
  }


  // u = sigma*g - t/2, t=sigma^2. Centered at fixed u then noncentered at fixed g.
  // d sqrt(M expm1(t)) / d log sigma = M*t*exp(t)/sqrt(D).
  auto lp=[&](double x){
    const double t=std::exp(2*x);
    if(!(t>0. && std::isfinite(t))) return R_NegInf;
    const double logD=std::log(volume)+t+std::log(-std::expm1(-t));
    return 2*x + t - .5*logD - 3.5*(std::max(logD,0.)+std::log1p(std::exp(-std::abs(logD))));
  };
  // Write the quadratic in terms of the old standardized field plus a common shift.
  double sq=0.,lin=0.;
  for(int j=0;j<k;++j) for(int t=0;t<n;++t) lin+=graph_sum[j]*G(t,j);
  for(int j=0;j<k;++j) for(int l=0;l<k;++l) if(precision(j,l)!=0.){
    double dot=0.;
    for(int t=0;t<n;++t) dot+=G(t,j)*G(t,l);
    sq+=dot*precision(j,l);
  }
  double r=re_slice(std::log(b),3./std::sqrt(double(n)*k),[&](double x){
    const double t=std::exp(2*x), shift=.5*(t-b*b);
    if(!(t>0. && std::isfinite(t)))return R_NegInf;
    return lp(x)-n*k*x-.5*(b*b*sq+2.*b*shift*lin+shift*shift*n*s)/t;
  });
  const double bn=std::exp(r);
  for(int j=0;j<k;++j) for(int t=0;t<n;++t)
    G(t,j)=(b*G(t,j)+.5*(bn*bn-b*b))/bn;
  r=re_slice(r,.15,[&](double x){
    const double p=std::exp(x);
    double val=lp(x);
    for(int j=0;j<k;++j) for(int t=0;t<n;++t){
      const double v=p*G(t,j)-.5*p*p;
      val+=y(t,j)*v-std::exp(fixed(t,j)+v);
    }
    return val;
  });
  return List::create(_["h"]=H,_["f"]=G,_["sigma"]=std::exp(r),_["omega"]=0.);
}
