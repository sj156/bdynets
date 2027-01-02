// Common log level for projected, matched GLS. All paths start at the
// first training row. The grid can include a point mass on a static path.
#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>
using namespace Rcpp;

namespace {
using Vec = std::vector<double>;

// Prior times exp(sum(b_t x_t - d_t x_t^2/2)), normalized separately
// within each grid component. The recursions never invert a transition
// variance, including for a degenerate static component.
struct LevelGuide {
  Vec mean, var, b, d, center;
  double v0, w, logmass;
  LevelGuide(int n, double s, double delta, double initial)
    : mean(n),var(n),v0(initial*initial),w(s*s*((1.-delta)/delta)),logmass(0.) {
    if (!(delta>0. && delta<=1. && s>0. && initial>0. && v0>0. && std::isfinite(v0)
          && std::isfinite(w) && (w>0. || delta==1.)))
      stop("Invalid common level scale or discount.");
  }

  void filter() {
    logmass=0.;
    double m=0., v=v0;
    for (size_t t=0; t<mean.size(); ++t) {
      const double score=b[t]-m*d[t], post=v/(1.+v*d[t]);
      logmass+=m*(b[t]-.5*m*d[t])+.5*(post*score*score-std::log1p(v*d[t]));
      mean[t]=m+=post*score;
      var[t]=post;
      v=post+w;
      if (!(std::isfinite(logmass) && post>0. && std::isfinite(m)))
        stop("Nonfinite common level filter.");
    }
  }

  void smooth(double* z, bool sample) const {
    int i=static_cast<int>(mean.size())-1;
    z[i]=mean[i]+(sample?std::sqrt(var[i])*norm_rand():0.);
    while (--i>=0) {
      if (w==0.) z[i]=z[i+1];
      else {
        const double gain=var[i]/(var[i]+w);
        z[i]=mean[i]+gain*(z[i+1]-mean[i])+
          (sample?std::sqrt(gain*w)*norm_rand():0.);
      }
    }
  }

  NumericVector draw() const {
    NumericVector z(mean.size());
    smooth(z.begin(), true);
    return z;
  }

  // Deterministic damped Newton iterations starting at zero. They only
  // specify an independence proposal. Accuracy of the target is supplied
  // by the exact log likelihood difference below.
  void guide(const NumericVector& counts, const Vec& lograte, Vec& x, Vec& next) {
    // Reuse Newton workspaces across all grid points. Only the final
    // sampled path needs an R allocation. The Gaussian split skips these arrays.
    b.resize(mean.size());
    d.resize(mean.size());
    center.resize(mean.size());
    std::fill(x.begin(),x.end(),0.);
    for(int iter=0;iter<24;iter++){
      for(int t=0;t<counts.size();t++){
        center[t]=x[t];
        d[t]=std::exp(lograte[t]+x[t]);
        b[t]=counts[t]+(x[t]-1.)*d[t];
      }
      filter();
      // The Taylor constant varies across grid points. Retaining it
      // makes the proposal masses accurate near their respective modes.
      for(int t=0;t<counts.size();t++)
        logmass-=d[t]*(1.-x[t]+.5*x[t]*x[t]);
      smooth(next.data(), false);
      double err=0.;
      for(size_t t=0;t<x.size();t++) err=std::max(err,std::abs(next[t]-x[t]));
      if(err<1.e-9) break;
      const double damping=std::min(1.,2./err);
      for(size_t t=0;t<x.size();t++) x[t]+=damping*(next[t]-x[t]);
    }
  }

  double correction(const NumericVector& x) const {
    double r=0.;
    for(int t=0;t<x.size();t++){
      const double u=x[t]-center[t];
      r+=d[t]*(u+.5*u*u-std::expm1(u));
    }
    return r;
  }
  // Evaluate Gaussian predictive densities directly to avoid subtracting
  // a large common term when the common shock is nearly zero.
  void observe(const NumericVector& total,double noise){
    double m=0.,v=v0;
    for(int t=0;t<total.size();t++){
      const double e=total[t]-m, r=v+noise*noise;
      logmass-=.5*(std::log(r)+e*e/r);
      m+=(v/r)*e;
      mean[t]=m;
      var[t]=(v/r)*(noise*noise);
      v=var[t]+w;
    }
    if(!std::isfinite(logmass))stop("Invalid Gaussian level density.");
  }
};

// The split kernel saves the pure Gaussian log masses before this step.
int choose(std::vector<LevelGuide>& g, const Nullable<NumericVector>& log_prior) {
  if(log_prior.isNotNull()){
    const NumericVector lp(log_prior);
    if(lp.size()!=static_cast<R_xlen_t>(g.size()))
      stop("Common level log_prior must match the discount grid.");
    for(double w:lp) if(!std::isfinite(w)) stop("Common level log_prior must be finite.");
    const double shift=*std::max_element(lp.begin(),lp.end());
    for(size_t j=0;j<g.size();++j) g[j].logmass+=lp[j]-shift;
  }
  if (g.size()==1) return 0;
  double peak=R_NegInf,total=0.;
  for(const auto& a:g) peak=std::max(peak,a.logmass);
  for(const auto& a:g) total+=std::exp(a.logmass-peak);
  double u=unif_rand()*total;
  for(size_t j=0;j+1<g.size();j++){
    u-=std::exp(g[j].logmass-peak);
    if(u<0.)return j;
  }
  return g.size()-1;
}
} // namespace

// [[Rcpp::export(name = ".agls_levelBlock")]]
List agls_levelBlock(NumericVector counts, NumericMatrix base, NumericVector path,
                     int index, NumericVector grid, double scale,
                     Rcpp::Nullable<Rcpp::NumericVector> log_prior = R_NilValue,
                     double initial_sd = NA_REAL) {
  const int n=counts.size(),k=base.ncol();
  if(n<1 || base.nrow()!=n || k<1 || path.size()!=n || index<1 || index>grid.size())
    stop("Invalid common level dimensions or grid index.");
  Vec lograte(n), x(n), next(n);
  for(int t=0;t<n;t++){
    if(!(counts[t]>=0. && std::isfinite(counts[t]) && std::isfinite(path[t])) ||
        (grid[index-1]==1. && path[t]!=path[0])) stop("Invalid common level state.");
    double peak=R_NegInf,sum=0.;
    for(int j=0;j<k;j++) peak=std::max(peak,base(t,j));
    for(int j=0;j<k;j++) sum+=std::exp(base(t,j)-peak);
    lograte[t]=peak+std::log(sum);
    if(!std::isfinite(lograte[t])) stop("Invalid common level offset.");
  }
  std::vector<LevelGuide> guides;
  guides.reserve(grid.size());
  for(double delta:grid){
    guides.emplace_back(n,scale,delta,R_IsNA(initial_sd) ? scale : initial_sd);
    guides.back().guide(counts,lograte,x,next);
  }
  const int j=choose(guides,log_prior);
  const NumericVector candidate=guides[j].draw();
  // Grid proposal mass is proportional to the prior weight times the tilt
  // integral. Both priors cancel in the MH ratio, even across ranks.
  const double old=guides[index-1].correction(path);
  if(!std::isfinite(old)) stop("Invalid common level log likelihood.");
  const double ratio=guides[j].correction(candidate)-old;
  const bool accept=std::isfinite(ratio) && std::log(unif_rand())<ratio;
  return List::create(_["level"]=accept?candidate:path,_["index"]=accept?j+1:index,
                      _["acc"]=static_cast<int>(accept));
}

// Exact Gaussian disaggregation at fixed level + common network shock.
// [[Rcpp::export(name = ".agls_levelSplit")]]
List agls_levelSplit(NumericVector total, double noise, NumericVector grid, double scale,
                     Rcpp::Nullable<Rcpp::NumericVector> log_prior = R_NilValue,
                     double initial_sd = NA_REAL){
  const int n=total.size();
  const double prec=1./(noise*noise);
  if(n<1 || grid.size()<1 || !(noise>0. && std::isfinite(prec) && prec>0.))
    stop("Invalid common level disaggregation.");
  std::vector<LevelGuide> guides;
  guides.reserve(grid.size());
  NumericVector logmass(grid.size());
  for(double delta:grid){
    guides.emplace_back(n,scale,delta,R_IsNA(initial_sd) ? scale : initial_sd);
    LevelGuide& g=guides.back();
    g.observe(total,noise);
    logmass[guides.size()-1]=g.logmass;
  }
  int j=choose(guides,log_prior);
  return List::create(_["level"]=guides[j].draw(),_["index"]=j+1,
                      _["logmass"]=logmass);
}
