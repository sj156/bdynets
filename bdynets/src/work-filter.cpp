// Gaussian assumed-density filtering for the matched, expanded Poisson pair.
// A draw has one terminal beta and fixed parameters. Within the test panel
// only scalar beta persists. Every forecast precedes its own observation.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;

namespace {
struct Moments { double m, v; };

// For u ~ N(0,1), integrate independent Poisson(y_i | exp(a_i + h_i*u)).
// Center and scale the quadrature at the mode. Evaluate relative log density
// to avoid subtracting two enormous Poisson log likelihoods at high volume.
// k=1 is also the scalar tilted-moment calculation in expectation propagation.
Moments project(const double *a, const double *h, const double *y, int k,
                double *mu) {
  double b=0., prec=1., g=0.;
  for(int it=0;;++it){
    prec=1.; g=-b;
    double max_h=0.;
    for(int j=0;j<k;++j){
      const double u=h[j];
      mu[j]=std::exp(a[j]+u*b);
      g += u*(y[j]-mu[j]);
      prec += u*u*mu[j];
      max_h=std::max(max_h,std::abs(u));
    }
    if(!(std::isfinite(g) && std::isfinite(prec))) stop("Nonfinite Poisson projection.");
    if(std::abs(g)<=1e-10*std::sqrt(prec)) break;
    if(it>=128) stop("Poisson projection failed to locate the mode.");
    double d=g/prec;
    if(std::abs(d)*max_h>2.) d=std::copysign(2./max_h,d);
    // A one-site Newton update from above the root approaches monotonically.
    // Backtrack any candidate that lowers the log density.
    while(true){
      double delta=d*(g-.5*d);
      for(int j=0;j<k;++j){
        const double w=h[j]*d;
        delta-=mu[j]*(std::expm1(w)-w);
      }
      if(delta>=0. || std::abs(d)*std::sqrt(prec)<1e-10) break;
      d*=.5;
    }
    if(b+d==b) break;
    b+=d;
  }
  const double step=.5/std::sqrt(prec);
  double p=1., m=0., v=0.;
  for(int sign : {-1,1}){
    for(int l=1;;++l){
      const double u=sign*l*step;
      double lp=u*(g-.5*u);
      for(int j=0;j<k;++j){
        const double w=h[j]*u;
        lp-=mu[j]*(std::expm1(w)-w);
      }
      const double w=std::exp(lp);
      p+=w; m+=u*w; v+=u*u*w;
      if(lp < -40.) break;
      if(l>=1024) stop("Poisson projection tail not resolved.");
    }
  }
  m/=p; v=v/p-m*m;
  if(!(std::isfinite(m) && v>0. && v<1.+1e-8))
    stop("Invalid projected Gaussian moments.");
  return {b+m,std::min(v,1.)};
}

// The latent vector is standardized prior log rates plus standardized beta.
// Its covariance may be singular (e.g. omega=1); no inverse is needed.
// Only one triangle of V is stored. A site replaces a scalar marginal and
// leaves all Gaussian conditionals given that coordinate unchanged.
struct RowEP {
  int k,dim;
  std::vector<double> V, m, sd, tau, nu, gain;
  explicit RowEP(int n): k(n),dim(k+1),V(dim*dim),m(dim),sd(k),tau(k),nu(k),gain(dim) {}

  Moments update(const std::vector<double>& a, const std::vector<double>& h,
                 const std::vector<double>& y, const NumericMatrix& K,
                 double s2,double omega,int& used) {
    std::fill(m.begin(),m.end(),0.);
    std::fill(tau.begin(),tau.end(),0.);
    std::fill(nu.begin(),nu.end(),0.);
    for(int i=0;i<k;++i){
      sd[i]=std::sqrt(h[i]*h[i]+s2);
      for(int j=0;j<i;++j){
        const double cov=s2*(omega+(1.-omega)*K(i,j))+h[i]*h[j];
        V[i*dim+j]=cov/(sd[i]*sd[j]);
      }
      V[i*dim+i]=1.;
      V[k*dim+i]=h[i]/sd[i];
    }
    V[k*dim+k]=1.;
    // Remove the old site before every projection, including on a return
    // pass. Additional sweeps improve the approximation, never reuse counts
    // as if they were new observations.
    for(int sweep=0;sweep<48;++sweep){
      double change=0.;
      for(int jj=0;jj<k;++jj){
        const int i=sweep%2 ? k-1-jj : jj;
        const double v=V[i*dim+i], x=m[i];
        const double den=1.-v*tau[i];
        if(!(v>0. && den>0.)) stop("Invalid Poisson EP cavity variance.");
        const double cv=v/den, cm=x+cv*(tau[i]*x-nu[i]);
        const double offset=a[i]-.5*s2+sd[i]*cm, slope=sd[i]*std::sqrt(cv);
        double lambda;
        const Moments t=project(&offset,&slope,&y[i],1,&lambda);
        const double tm=cm+std::sqrt(cv)*t.m, tv=cv*t.v;
        const double dm=tm-x, dv=tv-v;
        const double eps=std::max(std::abs(dm)/std::sqrt(v),std::abs(dv)/v);
        change=std::max(change,eps);
        if(eps<1.e-10) continue;
        tau[i]=1./tv-1./cv;
        nu[i]=tm/tv-cm/cv;
        for(int j=0;j<dim;++j){
          gain[j]=(j<i ? V[i*dim+j] : V[j*dim+i])/v;
          m[j]+=gain[j]*dm;
        }
        for(int j=0;j<dim;++j){
          const double w=dv*gain[j];
          double* row=V.data()+j*dim;
          for(int l=0;l<=j;++l) row[l]+=w*gain[l];
        }
      }
      used=sweep+1;
      if(change<1e-7 || k==1) return {m[k],V[k*dim+k]};
    }
    stop("Poisson expectation propagation did not converge.");
  }
};
} // namespace

// [[Rcpp::export(name = ".agls_filterMatched")]]
List agls_filterMatched(NumericMatrix off, NumericMatrix Y, NumericMatrix K,
                        NumericMatrix noise, NumericVector level_noise, NumericMatrix H,
                        double beta0, NumericVector W, NumericVector beta_noise,
                        double sigma, double omega) {
  const int n=Y.nrow(),k=Y.ncol();
  if(!(n>0 && k>0 && sigma>=0 && std::isfinite(sigma) &&
       omega>=0 && omega<=1 && std::isfinite(beta0)) ||
     off.nrow()!=n || off.ncol()!=k || H.nrow()!=n || H.ncol()!=k ||
     K.nrow()!=k || K.ncol()!=k || noise.nrow()!=n || noise.ncol()!=k ||
     level_noise.size()!=n || W.size()!=n || beta_noise.size()!=n)
    stop("Invalid Poisson filtering inputs.");
  NumericMatrix mean(n,k), rate(n,k), draw(n,k);
  NumericVector prior_m(n), prior_v(n);
  IntegerVector sweeps(n);
  std::vector<double> a(k), h(k), y(k), mu(k);
  RowEP ep(sigma>0 ? k : 0);
  const double s2=sigma*sigma, q=sigma*std::sqrt(omega), s=sigma*std::sqrt(1.-omega);
  double m=beta0,C=0.;
  for(int i=0;i<n;++i){
    if(!(W[i]>0. && std::isfinite(W[i]))) stop("Invalid lag-factor innovation variance.");
    if(i%32==0) checkUserInterrupt();
    const double R=C+W[i], root=std::sqrt(R);
    prior_m[i]=m; prior_v[i]=R;
    bool observed=false;
    double total=0.;
    for(int j=0;j<k;++j){
      a[j]=off(i,j)+H(i,j)*m;
      h[j]=H(i,j)*root;
      observed=observed || h[j]!=0.;
      // Fresh lognormal multiplier has expectation one. beta_noise draws
      // from the whole forecast law, including uncertainty before time i.
      mean(i,j)=std::exp(a[j]+.5*h[j]*h[j]);
      rate(i,j)=std::exp(a[j]+h[j]*beta_noise[i]-.5*s2+q*level_noise[i]+s*noise(i,j));
      if(!(std::isfinite(mean(i,j)) && std::isfinite(rate(i,j))))
        stop("Invalid Poisson forecast rate.");
      draw(i,j)=R::rpois(rate(i,j));
      total+=mean(i,j);
    }
    if(i==n-1) break;
    if(!observed){ C=R; continue; }
    for(int j=0;j<k;++j){
      y[j]=Y(i,j);
      if(!(y[j]>=0. && std::isfinite(y[j]))) stop("Invalid Poisson observation.");
      total+=y[j];
    }
    // Numerically degenerate RE case: at zero variance use the full row
    // scalar tilt. The threshold scales with the total Poisson information.
    int used=0;
    const Moments t=s2*(1.+total)<1.e-12 ?
      project(a.data(),h.data(),y.data(),k,mu.data()) :
      ep.update(a,h,y,K,s2,omega,used);
    sweeps[i]=used;
    m+=root*t.m; C=R*t.v;
    if(!(std::isfinite(m) && C>0. && std::isfinite(C)))
      stop("Invalid filtered lag-factor moments.");
  }
  return List::create(_["rate"]=rate,_["mean"]=mean,_["draw"]=draw,
                      _["prior_m"]=prior_m,_["prior_v"]=prior_v,_["sweeps"]=sweeps);
}
