// Stationary shared AR(1) dynamics for the whole RE-GLS log-rate vector.
// The graph correlation K has precision Q.  In standardized coordinates
// u = a h 1 + b f, with independent h and f having covariances T and T x K.
// T_ij = phi^|time_i - time_j|.  All offsets include any NB log exposure.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
using namespace Rcpp;

namespace {
inline double sq(double x) { return x*x; }
inline double corr(double phi, int gap) {
  return gap == 1 ? phi : std::pow(phi, gap);
}

// Stepping out with a uniformly split finite expansion budget.
template<class Fun>
double slice_ar(double x, double width, Fun lp) {
  const double level = lp(x)-exp_rand();
  if (!std::isfinite(level) || !(width>0.))
    stop("Invalid AR(1) RE-GLS slice start");
  double lo = x - width*unif_rand(), hi = lo+width;
  int l = static_cast<int>(32*unif_rand()), r = 31-l;
  while (l-- > 0 && lp(lo)>level) lo-=width;
  while (r-- > 0 && lp(hi)>level) hi+=width;
  for (int i=0; i<200; ++i) {
    const double p = lo+(hi-lo)*unif_rand(), logp = lp(p);
    if (std::isfinite(logp) && logp>=level) return p;
    if (p<x) lo=p;
    else hi=p;
  }
  stop("AR(1) RE-GLS slice failed");
}

double cell_ar(double x, double m, double q, double y, double d, double off) {
  return slice_ar(x,3./std::sqrt(q+y*d*d),[&](double z) {
    return -.5*q*sq(z-m) + y*d*z - std::exp(off+d*z);
  });
}
} // namespace

// [[Rcpp::export]]
List ar_effects(NumericMatrix y, NumericMatrix fixed, NumericVector h,
                NumericMatrix f, NumericMatrix precision, double sigma,
                double omega, double volume, std::string prior, double phi,
                double phi_sd, bool learn, IntegerVector steps,
                bool common_shrinkage = false) {
  const int n=y.nrow(), k=y.ncol();
  const bool graph=(prior=="graph");
  if (graph && common_shrinkage) stop("A graph-only model has no common share");
  if (!(n>0 && k>0 && h.size()==n && f.nrow()==n && f.ncol()==k &&
        fixed.nrow()==n && fixed.ncol()==k && precision.nrow()==k &&
        precision.ncol()==k && sigma>0. && std::isfinite(sigma) &&
        (graph ? omega==0. : omega>0. && omega<1.) &&
        std::abs(phi)<1. && phi_sd>0. && std::isfinite(phi_sd) &&
        steps.size()==n && (prior=="default" ||
          ((graph || prior=="adaptive" || prior=="light") &&
           volume>0. && std::isfinite(volume)))))
    stop("Invalid AR(1) RE-GLS update arguments");
  for (int t=1; t<n; ++t)
    if (steps[t]<1) stop("Invalid AR(1) gap");
  NumericVector H=clone(h);
  NumericMatrix G=clone(f);
  double a=sigma*std::sqrt(omega), b=sigma*std::sqrt(1.-omega);
  const double half=.5*sq(sigma);

  // Tridiagonal time precision. At gap d the transition has slope r=phi^d
  // and variance 1-r^2. First marginal variance is one, also when n=1.
  std::vector<double> diag(n,0.), adj(n,0.);
  diag[0]=1.;
  for (int t=1; t<n; ++t) {
    const double r=corr(phi,steps[t]), q=1./(1.-r*r);
    diag[t]+=q;
    diag[t-1]+=q*r*r;
    adj[t]=r*q; // negative of the off-diagonal precision
  }
  std::vector<double> graph_sum(k,0.), counts(n,0.), mu(n,0.), part(n,0.);
  double s=0.;
  for (int j=0; j<k; ++j) {
    if (!(precision(j,j)>0.)) stop("Invalid RE-GLS precision");
    for (int i=0; i<k; ++i) graph_sum[j]+=precision(i,j);
    s+=graph_sum[j];
    for (int t=0; t<n; ++t) {
      counts[t]+=y(t,j);
      mu[t]+=std::exp(fixed(t,j)+b*G(t,j)-half);
    }
  }
  if (!(s>0. && std::isfinite(s))) stop("Invalid RE-GLS precision");
  if (!graph) for (int t=0; t<n; ++t) {
    double score=0.;
    if (t>0) score+=adj[t]*H[t-1];
    if (t+1<n) score+=adj[t+1]*H[t+1];
    H[t]=cell_ar(H[t],score/diag[t],diag[t],counts[t],a,std::log(mu[t]));
  }

  // Given the other sites, G[,j]-part is an AR process with marginal
  // precision Q_jj. Use updated neighbors when sweeping along time.
  for (int pass=0; pass<2; ++pass) for (int i=0; i<k; ++i) {
    const int j=(pass==0 ? i : k-1-i);
    const double q=precision(j,j);
    std::fill(part.begin(),part.end(),0.);
    for (int l=0; l<k; ++l) if (l!=j && precision(l,j)!=0.) {
      const double w=-precision(l,j)/q;
      for (int t=0; t<n; ++t) part[t]+=w*G(t,l);
    }
    for (int ii=0; ii<n; ++ii) {
      const int t=(pass==0 ? ii : n-1-ii);
      double score=0.;
      if (t>0) score+=adj[t]*(G(t-1,j)-part[t-1]);
      if (t+1<n) score+=adj[t+1]*(G(t+1,j)-part[t+1]);
      G(t,j)=cell_ar(G(t,j),part[t]+score/diag[t],q*diag[t],y(t,j),b,
                     fixed(t,j)+a*H[t]-half);
    }
  }

  // Hold the corrected effect fixed and integrate the h versus f split.
  // v is its Q-weighted mean; G now holds unscaled log-rate contrasts.
  // Conditional covariance of v is (a^2+b^2/s) T, of contrasts b^2 T
  // times the projected graph covariance.
  std::vector<double> v(n,0.);
  for (int j=0;j<k;++j) for (int t=0;t<n;++t)
    v[t]+=graph_sum[j]*G(t,j)/s;
  for (int j=0;j<k;++j) for (int t=0;t<n;++t)
    G(t,j)=b*(G(t,j)-v[t]);
  for (int t=0;t<n;++t) v[t]=a*H[t]+b*v[t]-half;

  // Store quadratic terms for the graph contrasts. The difference norm
  // form keeps the transition cost stable for persistent effects.
  std::vector<double> norm(n,0.), delta(n,0.);
  for (int j=0;j<k;++j) {
    std::fill(part.begin(),part.end(),0.);
    for (int l=0;l<k;++l) if (precision(j,l)!=0.) {
      const double q=precision(j,l);
      for (int t=0;t<n;++t) part[t]+=q*G(t,l);
    }
    norm[0]+=part[0]*G(0,j);
    for (int t=1;t<n;++t) {
      norm[t]+=part[t]*G(t,j);
      delta[t]+=(part[t]-part[t-1])*(G(t,j)-G(t-1,j));
    }
  }
  auto contrast=[&](int t,double r) {
    return (1.-r)*(norm[t]-r*norm[t-1])+r*delta[t];
  };

  // The shrinkage prior is Gaussian on the sampled coordinate z=atanh(phi).
  // After integrating the split, each transition has dimension k, not k+1.
  // The stationary initial density does not involve phi.
  if (learn) {
    const double var=a*a+b*b/s;
    auto log_phi=[&](double z) {
      const double p=std::tanh(z);
      if (!(std::abs(p)<1.)) return R_NegInf;
      double cost=sq(z/phi_sd);
      for (int t=1;t<n;++t) {
        const double r=corr(p,steps[t]);
        const double q=sq(v[t]+half-r*(v[t-1]+half))/var+contrast(t,r)/(b*b);
        cost+=k*std::log1p(-r*r)+q/(1.-r*r);
      }
      return -.5*cost;
    };
    const double width=std::min(3.*phi_sd,3./std::sqrt(1.+double(n-1)*k));
    phi=std::tanh(slice_ar(std::atanh(phi),width,log_phi));
  }

  // Whiten in time for the centered scale conditionals. The vector of
  // ones used by the lognormal correction must be whitened as well.
  double css=norm[0], vv=sq(v[0]), vc=v[0], cc=1.;
  for (int t=1;t<n;++t) {
    const double r=corr(phi,steps[t]), q=1./(1.-r*r), u=v[t]-r*v[t-1];
    css+=q*contrast(t,r);
    vv+=q*u*u;
    vc+=q*(1.-r)*u;
    cc+=q*sq(1.-r);
  }
  const double z975=1.959963984540054;
  auto lp=[&](double l,double r) {
    const double t=(graph ? 0. : std::exp(2*l))+std::exp(2*r);
    if (!(t>0. && std::isfinite(t))) return R_NegInf;
    // q = s*a^2 / (s*a^2 + b^2), s = 1'Q1. The old Jacobian
    // already includes the uniform omega density. Multiply by
    // Beta(q | 1/2,3) * dq/domega, dropping constants fixed by Q.
    // Use the log SDs directly rather than subtracting omega from 1.
    const double share = common_shrinkage ?
      -l + 4*r + 2*std::log(t) - 3.5*std::log(s*std::exp(2*l)+std::exp(2*r)) : 0.;
    if (prior=="default")
      return 2*(l+r)-1.5*std::log(t)-.5*t*sq(z975/std::log(2.))+share;
    // Jacobian from log scales to sqrt(D) and (when free) omega.
    const double logD=std::log(volume)+t+std::log(-std::expm1(-t));
    const double penalty=prior=="light" ? -.5*std::exp(logD)*sq(z975) :
      -3.5*(std::max(logD,0.)+std::log1p(std::exp(-std::abs(logD))));
    return (graph ? 2*r : 2*(l+r)-std::log(t))+t-.5*logD+penalty+share;
  };
  auto centered=[&](double l,double r) {
    const double a2=graph ? 0. : std::exp(2*l), b2=std::exp(2*r), var=a2+b2/s;
    const double shift=.5*(a2+b2);
    return lp(l,r)-double(n)*(k-1)*r-.5*css/b2-.5*n*std::log(var)
      -.5*(vv+shift*(2.*vc+shift*cc))/var;
  };
  double l=graph ? 0. : std::log(a), r=std::log(b);
  if (!graph) l=slice_ar(l,3./std::sqrt(n),[&](double x){return centered(x,r);});
  r=slice_ar(r,3./std::sqrt(double(n)*k),[&](double x){return centered(l,x);});
  a=graph ? 0. : std::exp(l);
  b=std::exp(r);
  const double var=a*a+b*b/s;

  // The conditional residual in this decomposition has temporal covariance T.
  // At omega zero the refreshed h is ancillary and f is determined by u.
  double w=0.;
  for (int t=0;t<n;++t) {
    const double p=t ? corr(phi,steps[t]) : 0.;
    w=p*w+std::sqrt(1.-p*p)*norm_rand();
    const double z=w/std::sqrt(s*var);
    const double m=(v[t]+.5*(a*a+b*b))/var;
    H[t]=a*m+b*z;
    part[t]=b*m/s-a*z;
  }
  for (int j=0;j<k;++j) for (int t=0;t<n;++t)
    G(t,j)=G(t,j)/b+part[t];

  // Noncentered scale moves leave standardized paths fixed.
  if (!graph) {
    std::fill(mu.begin(),mu.end(),0.);
    for (int j=0;j<k;++j) for (int t=0;t<n;++t)
      mu[t]+=std::exp(fixed(t,j)+b*G(t,j)-.5*b*b);
    l=slice_ar(l,.25,[&](double x) {
      const double p=std::exp(x);
      double val=lp(x,r);
      for (int t=0;t<n;++t) {
        const double e=p*H[t]-.5*p*p;
        val+=counts[t]*e-mu[t]*std::exp(e);
      }
      return val;
    });
    a=std::exp(l);
  }
  for (int t=0;t<n;++t) part[t]=a*H[t]-.5*a*a;
  r=slice_ar(r,.15,[&](double x) {
    const double p=std::exp(x);
    double val=lp(l,x);
    for (int j=0;j<k;++j) for (int t=0;t<n;++t) {
      const double e=p*G(t,j)-.5*p*p;
      val+=y(t,j)*e-std::exp(fixed(t,j)+part[t]+e);
    }
    return val;
  });
  b=std::exp(r);
  return List::create(_["h"]=H,_["f"]=G,_["sigma"]=std::hypot(a,b),
                      _["omega"]=a*a/(a*a+b*b),_["phi"]=phi);
}
