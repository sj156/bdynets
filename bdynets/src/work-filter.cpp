// Gaussian assumed-density filtering for the matched, expanded Poisson or NB pair.
// A draw has one terminal beta and fixed parameters. Within the test panel
// beta persists together with any AR network effects. Every forecast
// precedes its own observation.
#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#include <Rcpp.h>
#include <R_ext/Lapack.h>
#ifndef FCONE
#define FCONE
#endif
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;

namespace {
struct Moments { double m, v; };

// NB2 centered softplus increment. p=mu/(size+mu). Using the smaller
// of p and 1-p avoids cancellation when the rate dwarfs the size.
inline double residual(double mu,double y,double size,double w) {
  if (!std::isfinite(size)) return mu*(std::expm1(w)-w);
  double p;
  if(mu>size){ p=size/(size+mu); w=-w; }
  else p=mu/(size+mu);
  if(p==0.) return 0.;
  double u;
  if(std::abs(w)<1e-4){
    const double v=p*(1.-p);
    u=v*w*w*(.5+w*((1.-2.*p)/6.+w*(1.-6.*v)/24.));
  } else if(w>40.) {
    const double t=std::log(p)+w;
    u=std::max(0.,t)+std::log((1.-p)*std::exp(-std::max(0.,t))+std::exp(std::min(0.,t)))-p*w;
  } else u=std::log1p(p*std::expm1(w))-p*w;
  return (y+size)*u;
}

// Integrate independent conditionally Poisson or NB responses given u ~ N(0,1).
// Center and scale the quadrature at the mode. Evaluate relative log density
// to avoid subtracting two enormous Poisson log likelihoods at high volume.
// k=1 is also the scalar tilted-moment calculation in expectation propagation.
Moments project(const double *a, const double *h, const double *y, int k,
                double *mu,double size) {
  double b=0., prec=1., g=0.;
  for(int it=0;;++it){
    prec=1.; g=-b;
    double max_h=0.;
    for(int j=0;j<k;++j){
      const double u=h[j];
      mu[j]=std::exp(a[j]+u*b);
      if(std::isfinite(size)){
        const double q=size/(size+mu[j]), p=mu[j]/(size+mu[j]);
        g += u*q*(y[j]-mu[j]);
        prec += u*u*((size+y[j])*p)*q;
      } else {
        g += u*(y[j]-mu[j]);
        prec += u*u*mu[j];
      }
      max_h=std::max(max_h,std::abs(u));
    }
    if(!(std::isfinite(g) && std::isfinite(prec))) stop("Nonfinite count projection.");
    if(std::abs(g)<=1e-10*std::sqrt(prec)) break;
    if(it>=128) stop("count projection failed to locate the mode.");
    double d=g/prec;
    if(std::abs(d)*max_h>2.) d=std::copysign(2./max_h,d);
    // A one-site Newton update from above the root approaches monotonically.
    // Backtrack any candidate that lowers the log density.
    while(true){
      double delta=d*(g-.5*d);
      for(int j=0;j<k;++j){
        const double w=h[j]*d;
        delta-=residual(mu[j],y[j],size,w);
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
        lp-=residual(mu[j],y[j],size,w);
      }
      const double w=std::exp(lp);
      p+=w; m+=u*w; v+=u*u*w;
      if(lp < -40.) break;
      if(l>=1024) stop("count projection tail not resolved.");
    }
  }
  m/=p; v=v/p-m*m;
  if(!(std::isfinite(m) && v>0. && v<1.+1e-8))
    stop("Invalid projected Gaussian moments.");
  return {b+m,std::min(v,1.)};
}

// The latent vector contains standardized prior log rates and state coordinates.
// Its covariance may be singular (e.g. omega=1); no inverse is needed.
// Only one triangle of V is stored. A site replaces a scalar marginal and
// leaves all Gaussian conditionals given that coordinate unchanged.
struct RowEP {
  int k,dim;
  std::vector<double> V, m, sd, tau, nu, gain;
  static constexpr int batch=8;
  std::vector<double> G, W;
  explicit RowEP(int n, int states=1): k(n),dim(k+states),V(dim*dim),m(dim),sd(k),tau(k),nu(k),gain(dim) {}

  Moments update(const std::vector<double>& a, const std::vector<double>& h,
                 const std::vector<double>& y, const NumericMatrix& K,
                 double s2,double omega,int& used,double size) {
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
    if(k>=32) {
      G.resize(batch*dim);
      W.resize(batch*dim);
      return assimilate<true>(a,y,s2,used,size);
    }
    return assimilate(a,y,s2,used,size);
  }

  // AR and level filters supply the joint prior correlation explicitly.
  template<bool batched=false>
  Moments assimilate(const std::vector<double>& a,const std::vector<double>& y,
                     double s2,int& used,double size) {
    // Delay only the stores to V, never the site updates. Reconstruct the
    // current column in order from the pending rank-one changes. Commit
    // those changes in the same order in one traversal of the triangle.
    int pending=0;
    auto value = [&](int a,int b){
      double val=V[a*dim+b];
      if constexpr(batched){
        for(int r=0;r<pending;++r) val+=W[r*dim+a]*G[r*dim+b];
      }
      return val;
    };
    auto flush = [&](){
      if(!pending) return;
      for(int j=0;j<dim;++j){
        double* row=V.data()+j*dim;
        if(pending==batch){
          for(int l=0;l<=j;++l){
            double val=row[l];
            for(int r=0;r<batch;++r) val+=W[r*dim+j]*G[r*dim+l];
            row[l]=val;
          }
        } else {
          for(int r=0;r<pending;++r){
            const double w=W[r*dim+j];
            for(int l=0;l<=j;++l) row[l]+=w*G[r*dim+l];
          }
        }
      }
      pending=0;
    };
    // Remove the old site before every projection, including on a return
    // pass. Additional sweeps improve the approximation, never reuse counts
    // as if they were new observations.
    for(int sweep=0;sweep<48;++sweep){
      double change=0.;
      for(int jj=0;jj<k;++jj){
        const int i=sweep%2 ? k-1-jj : jj;
        const double v=value(i,i), x=m[i];
        const double den=1.-v*tau[i];
        if(!(v>0. && den>0.)) stop("Invalid count EP cavity variance.");
        const double cv=v/den, cm=x+cv*(tau[i]*x-nu[i]);
        const double offset=a[i]-.5*s2+sd[i]*cm, slope=sd[i]*std::sqrt(cv);
        double lambda;
        const Moments t=project(&offset,&slope,&y[i],1,&lambda,size);
        const double tm=cm+std::sqrt(cv)*t.m, tv=cv*t.v;
        const double dm=tm-x, dv=tv-v;
        const double eps=std::max(std::abs(dm)/std::sqrt(v),std::abs(dv)/v);
        change=std::max(change,eps);
        if(eps<1.e-10) continue;
        tau[i]=1./tv-1./cv;
        nu[i]=tm/tv-cm/cv;
        for(int j=0;j<dim;++j){
          gain[j]=(j<i ? value(i,j) : value(j,i))/v;
          m[j]+=gain[j]*dm;
        }
        if constexpr(batched){
          for(int j=0;j<dim;++j){
            G[pending*dim+j]=gain[j];
            W[pending*dim+j]=dv*gain[j];
          }
          if(++pending==batch) flush();
        } else for(int j=0;j<dim;++j){
          const double w=dv*gain[j];
          double* row=V.data()+j*dim;
          for(int l=0;l<=j;++l) row[l]+=w*gain[l];
        }
      }
      if constexpr(batched) flush();
      used=sweep+1;
      if(change<1e-7 || k==1) return {m[k],V[k*dim+k]};
    }
    stop("count expectation propagation did not converge.");
  }
};
} // namespace

// [[Rcpp::export(name = ".agls_filterMatchedImpl")]]
List agls_filterMatched(NumericMatrix off, NumericMatrix Y, NumericMatrix K,
                        NumericMatrix noise, NumericVector level_noise, NumericMatrix H,
                        double beta0, NumericVector W, NumericVector beta_noise,
                        double sigma, double omega, double size) {
  const int n=Y.nrow(),k=Y.ncol();
  if(!(n>0 && k>0 && size>0. && sigma>=0 && std::isfinite(sigma) &&
       omega>=0 && omega<=1 && std::isfinite(beta0)) ||
     off.nrow()!=n || off.ncol()!=k || H.nrow()!=n || H.ncol()!=k ||
     K.nrow()!=k || K.ncol()!=k || noise.nrow()!=n || noise.ncol()!=k ||
     level_noise.size()!=n || W.size()!=n || beta_noise.size()!=n)
    stop("Invalid count filtering inputs.");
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
        stop("Invalid count forecast rate.");
      draw(i,j)=std::isfinite(size) ? ::Rf_rnbinom_mu(size,rate(i,j)) : R::rpois(rate(i,j));
      total+=mean(i,j);
    }
    if(i==n-1) break;
    if(!observed){ C=R; continue; }
    for(int j=0;j<k;++j){
      y[j]=Y(i,j);
      if(!(y[j]>=0. && std::isfinite(y[j]))) stop("Invalid count observation.");
      total+=y[j];
    }
    // Numerically degenerate RE case: at zero variance use the full row
    // scalar tilt. The threshold scales with the total Poisson information.
    int used=0;
    const Moments t=s2*(1.+total)<1.e-12 ?
      project(a.data(),h.data(),y.data(),k,mu.data(),size) :
      ep.update(a,h,y,K,s2,omega,used,size);
    sweeps[i]=used;
    m+=root*t.m; C=R*t.v;
    if(!(std::isfinite(m) && C>0. && std::isfinite(C)))
      stop("Invalid filtered lag-factor moments.");
  }
  return List::create(_["rate"]=rate,_["mean"]=mean,_["draw"]=draw,
                      _["prior_m"]=prior_m,_["prior_v"]=prior_v,_["sweeps"]=sweeps);
}

// Carry the joint moments of z = H * beta + u and beta across rows. At
// fixed H this is an invertible change of coordinates. For r = phi^gap,
// z_new = r*z + (H_new - r*H)*beta + H_new*eta + epsilon, where eta is
// the beta innovation and epsilon has covariance (1-r^2)*Sigma.
// [[Rcpp::export(name = ".agls_filterMatchedAR")]]
List agls_filterMatchedAR(NumericMatrix off, NumericMatrix Y, NumericMatrix K,
                          NumericMatrix noise, NumericMatrix H, double beta0,
                          NumericVector W, NumericVector beta_noise, double sigma,
                          double omega, double size, double phi, NumericVector last,
                          IntegerVector steps) {
  const int n=Y.nrow(), k=Y.ncol(), d=k+1;
  if(!(n>0 && k>0 && size>0. && sigma>=0. && std::isfinite(sigma) &&
       omega>=0. && omega<=1. && std::abs(phi)<1. && std::isfinite(beta0)) ||
     off.nrow()!=n || off.ncol()!=k || H.nrow()!=n || H.ncol()!=k ||
     K.nrow()!=k || K.ncol()!=k || noise.nrow()!=n || noise.ncol()!=k ||
     W.size()!=n || beta_noise.size()!=n || last.size()!=k || steps.size()!=n)
    stop("Invalid AR count filtering inputs.");
  for(int t=0;t<n;++t)
    if(steps[t]<1 || !(W[t]>0. && std::isfinite(W[t]))) stop("Invalid AR gap or variance.");
  NumericMatrix location(n,k), variance(n,k);
  const double s2=sigma*sigma;
  if(s2==0.){
    List ans=agls_filterMatched(off,Y,K,noise,NumericVector(n),H,beta0,W,beta_noise,0.,omega,size);
    NumericVector m=ans["prior_m"], v=ans["prior_v"];
    for(int t=0;t<n;++t) for(int j=0;j<k;++j){
      location(t,j)=off(t,j)+H(t,j)*m[t];
      variance(t,j)=H(t,j)*H(t,j)*v[t];
    }
    ans["location"]=location; ans["variance"]=variance;
    return ans;
  }
  NumericMatrix mean(n,k), rate(n,k), draw(n,k);
  NumericVector prior_m(n), prior_v(n);
  IntegerVector sweeps(n);
  RowEP ep(k);
  std::vector<double> z(last.begin(),last.end()), a(k), y(k), diff(k), cross(k,0.);
  std::vector<double> V(k*k,0.), root(k*k,0.);
  double b=beta0, C=0.;
  for(int t=0;t<n;++t){
    if(t%32==0) checkUserInterrupt();
    const double r=std::pow(phi,steps[t]), rr=r*r, R=C+W[t], sd=std::sqrt(R);
    prior_m[t]=b; prior_v[t]=R;
    std::fill(ep.m.begin(),ep.m.end(),0.);
    std::fill(ep.tau.begin(),ep.tau.end(),0.);
    std::fill(ep.nu.begin(),ep.nu.end(),0.);
    ep.V[k*d+k]=1.;
    for(int i=0;i<k;++i){
      diff[i]=H(t,i)-(t ? r*H(t-1,i) : 0.);
      z[i]=r*z[i]+diff[i]*b;
      a[i]=off(t,i)+z[i];
      location(t,i)=a[i]-.5*s2;
      // Use a single Gaussian draw from the full joint log-rate prior,
      // preserving both filtered uncertainty and cross-route correlations.
      for(int j=0;j<=i;++j){
        const double cov=rr*V[i*k+j]+r*(diff[i]*cross[j]+diff[j]*cross[i])+
          diff[i]*diff[j]*C+H(t,i)*H(t,j)*W[t]+(1.-rr)*s2*(omega+(1.-omega)*K(i,j));
        if(j==i){
          if(!(cov>0. && std::isfinite(cov))) stop("Invalid AR predictive variance.");
          variance(t,i)=cov;
          ep.sd[i]=std::sqrt(cov);
          ep.V[i*d+i]=1.;
        } else ep.V[i*d+j]=cov;
      }
      ep.V[k*d+i]=(r*cross[i]+diff[i]*C+H(t,i)*W[t])/(sd*ep.sd[i]);
      double innovation=0.;
      for(int j=0;j<=i;++j){
        if(j<i) ep.V[i*d+j]/=ep.sd[i]*ep.sd[j];
        double v=ep.V[i*d+j];
        for(int l=0;l<j;++l) v-=root[i*k+l]*root[j*k+l];
        // Allow semidefinite priors at the common-only limit.
        if(j==i){
          if(v < -1.e-9) stop("Invalid AR predictive correlation.");
          root[i*k+j]=std::sqrt(std::max(0.,v));
        } else root[i*k+j]=root[j*k+j]>1.e-12 ? v/root[j*k+j] : 0.;
        innovation+=root[i*k+j]*noise(t,j);
      }
      mean(t,i)=std::exp(location(t,i)+.5*variance(t,i));
      rate(t,i)=std::exp(location(t,i)+ep.sd[i]*innovation);
      if(!(std::isfinite(mean(t,i)) && std::isfinite(rate(t,i))))
        stop("Invalid AR count forecast rate.");
      draw(t,i)=std::isfinite(size) ? ::Rf_rnbinom_mu(size,rate(t,i)) : R::rpois(rate(t,i));
    }
    if(t==n-1) break;
    for(int i=0;i<k;++i){
      y[i]=Y(t,i);
      if(!(y[i]>=0. && std::isfinite(y[i]))) stop("Invalid count observation.");
    }
    int used=0;
    const Moments post=ep.assimilate(a,y,s2,used,size);
    sweeps[t]=used;
    b+=sd*post.m; C=R*post.v;
    if(!(std::isfinite(b) && C>0. && std::isfinite(C)))
      stop("Invalid AR filtered lag-factor moments.");
    for(int i=0;i<k;++i){
      z[i]+=ep.sd[i]*ep.m[i];
      cross[i]=sd*ep.sd[i]*ep.V[k*d+i];
      for(int j=0;j<=i;++j) V[i*k+j]=ep.sd[i]*ep.sd[j]*ep.V[i*d+j];
    }
  }
  return List::create(_["rate"]=rate,_["mean"]=mean,_["draw"]=draw,
                      _["prior_m"]=prior_m,_["prior_v"]=prior_v,_["sweeps"]=sweeps,
                      _["location"]=location,_["variance"]=variance);
}

namespace {
// Whiten each two-state prior. The observation loadings u and v act on
// independent standard normals, even when level and lag are correlated.
struct JointMoments { double a,b,aa,ab,bb; };

// Normal-weight Gauss-Hermite rule from the probabilists' Hermite
// recurrence. Absorb the inverse normal kernel into each log weight to
// integrate a log density centered and scaled at its mode.
struct NormalRule {
  int n;
  std::vector<double> x, lw;
  explicit NormalRule(int order): n(order), x(n,0.), lw(n) {
    std::vector<double> e(n-1), z(n*n), work(2*n);
    for(int i=1;i<n;++i) e[i-1]=std::sqrt(double(i));
    int info=0;
    F77_CALL(dstev)("V",&n,x.data(),e.data(),z.data(),&n,work.data(),&info FCONE);
    if(info) stop("Could not construct normal quadrature.");
    for(int i=0;i<n;++i) lw[i]=2.*std::log(std::abs(z[i*n]))+.5*x[i]*x[i];
  }
};

JointMoments project_joint(const std::vector<double>& a,const std::vector<double>& u,
                           const std::vector<double>& v,const std::vector<double>& y,
                           std::vector<double>& mu,double size) {
  const int k=a.size();
  double z1=0.,z2=0.,g1,g2,i11,i12,i22;
  // Relative log density at a displacement d from the current point.
  // Using the centered residual keeps high-volume likelihoods stable.
  auto change=[&](double d1,double d2){
    double lp=d1*(g1-.5*d1)+d2*(g2-.5*d2);
    for(int j=0;j<k;++j)
      lp-=residual(mu[j],y[j],size,u[j]*d1+v[j]*d2);
    return lp;
  };
  for(int it=0; ;++it){
    if(it>=128) stop("Joint count projection failed to locate the mode.");
    double q11=1.,q12=0.,q22=1.;
    g1=-z1; g2=-z2;
    for(int j=0;j<k;++j) {
      mu[j]=std::exp(a[j]+u[j]*z1+v[j]*z2);
      double g=y[j]-mu[j], h=mu[j];
      if(std::isfinite(size)){
        const double q=size/(size+mu[j]);
        g*=q; h=(size+y[j])*(mu[j]/(size+mu[j]))*q;
      }
      g1+=u[j]*g; g2+=v[j]*g;
      q11+=u[j]*u[j]*h; q12+=u[j]*v[j]*h; q22+=v[j]*v[j]*h;
    }
    // Q = U' U and i = U^{-1}, so i i' is the inverse local precision.
    i11=1./std::sqrt(q11);
    i22=1./std::sqrt(q22-(q12*i11)*(q12*i11));
    i12=-q12*i11*i11*i22;
    const double h1=i11*g1,h2=i12*g1+i22*g2;
    const double d1=i11*h1+i12*h2,d2=i22*h2;
    const double norm=h1*h1+h2*h2;
    if(!std::isfinite(norm)) stop("Nonfinite joint count projection.");
    if(norm<1e-20) break;
    double step=1.;
    for(int j=0;j<k;++j) {
      const double w=std::abs(u[j]*d1+v[j]*d2);
      if(w*step>2.) step=2./w;
    }
    while(change(d1*step,d2*step)<0. && norm*step*step>1e-20) step*=.5;
    if(z1+step*d1==z1 && z2+step*d2==z2) break;
    z1+=step*d1; z2+=step*d2;
  }
  auto integrate=[&](const NormalRule& rule){
    double sw=0.,m1=0.,m2=0.,r11=0.,r12=0.,r22=0.;
    for(int i=0;i<rule.n;++i) for(int j=0;j<rule.n;++j){
      const double d1=i11*rule.x[i]+i12*rule.x[j],d2=i22*rule.x[j];
      const double w=std::exp(rule.lw[i]+rule.lw[j]+change(d1,d2));
      sw+=w; m1+=w*d1; m2+=w*d2;
      r11+=w*d1*d1; r12+=w*d1*d2; r22+=w*d2*d2;
    }
    if(!(sw>0. && std::isfinite(sw))) stop("Invalid joint count weights.");
    m1/=sw; m2/=sw;
    return JointMoments{z1+m1,z2+m2,r11/sw-m1*m1,r12/sw-m1*m2,r22/sw-m2*m2};
  };
  auto diff=[](JointMoments l,JointMoments r){
    return std::max({std::abs(l.a-r.a),std::abs(l.b-r.b),std::abs(l.aa-r.aa),
                     std::abs(l.ab-r.ab),std::abs(l.bb-r.bb)});
  };
  // Reuse the small immutable rules across all times and posterior draws.
  static const NormalRule r9(9),r15(15),r25(25),r41(41),r65(65);
  JointMoments old=integrate(r9);
  for(const NormalRule* rule : {&r15,&r25,&r41,&r65}){
    const JointMoments next=integrate(*rule);
    if(diff(old,next)<(rule==&r65 ? 1e-5 : 1e-8)) return next;
    old=next;
  }
  stop("Joint count quadrature did not converge.");
}

JointMoments project_joint_re(RowEP& ep, const NumericMatrix& K,
                              const std::vector<double>& a,const std::vector<double>& u,
                              const std::vector<double>& v,const std::vector<double>& y,
                              double s2,double omega,double size,int& used) {
  const int k=ep.k,d=ep.dim;
  std::fill(ep.m.begin(),ep.m.end(),0.);
  std::fill(ep.tau.begin(),ep.tau.end(),0.);
  std::fill(ep.nu.begin(),ep.nu.end(),0.);
  for(int i=0;i<k;++i){
    ep.sd[i]=std::sqrt(u[i]*u[i]+v[i]*v[i]+s2);
    for(int j=0;j<i;++j){
      const double cov=u[i]*u[j]+v[i]*v[j]+s2*(omega+(1.-omega)*K(j,i));
      ep.V[i*d+j]=cov/(ep.sd[i]*ep.sd[j]);
    }
    ep.V[i*d+i]=1.;
    ep.V[k*d+i]=u[i]/ep.sd[i];
    ep.V[(k+1)*d+i]=v[i]/ep.sd[i];
  }
  ep.V[k*d+k]=ep.V[(k+1)*d+k+1]=1.;
  ep.V[(k+1)*d+k]=0.;
  if(k>=32){
    ep.G.resize(RowEP::batch*d);
    ep.W.resize(RowEP::batch*d);
    ep.assimilate<true>(a,y,s2,used,size);
  } else ep.assimilate(a,y,s2,used,size);
  return {ep.m[k],ep.m[k+1],ep.V[k*d+k],ep.V[(k+1)*d+k],ep.V[(k+1)*d+k+1]};
}
} // namespace

// Conditional on one training draw, both terminal states are known. The
// time-independent network multiplier has unit mean and contributes only
// to the log-rate variance and simulations. Its conditional likelihood
// still enters the EP update of both persistent states.
// [[Rcpp::export(name = ".agls_filterMatchedLevel")]]
List agls_filterMatchedLevel(NumericMatrix off, NumericMatrix Y, NumericMatrix K,
                             NumericMatrix noise, NumericVector level_noise, NumericMatrix H,
                             double beta0, NumericVector W, NumericVector beta_noise,
                             double sigma, double omega, double size,
                             double alpha0, double Wa, NumericVector alpha_noise) {
  const int n=Y.nrow(),k=Y.ncol();
  if(!(n>0 && k>0 && size>0. && sigma>=0. && std::isfinite(sigma) &&
       omega>=0. && omega<=1. && std::isfinite(beta0) && std::isfinite(alpha0) &&
       Wa>0. && std::isfinite(Wa)) || off.nrow()!=n || off.ncol()!=k ||
       H.nrow()!=n || H.ncol()!=k || K.nrow()!=k || K.ncol()!=k ||
       noise.nrow()!=n || noise.ncol()!=k || level_noise.size()!=n || W.size()!=n ||
       beta_noise.size()!=n || alpha_noise.size()!=n)
    stop("Invalid joint count filtering inputs.");
  NumericMatrix mean(n,k), rate(n,k), draw(n,k), location(n,k), variance(n,k);
  IntegerVector sweeps(n);
  std::vector<double> a(k),u(k),v(k),y(k),mu(k);
  RowEP ep(sigma>0. ? k : 0,2);
  const double s2=sigma*sigma,q=sigma*std::sqrt(omega),s=sigma*std::sqrt(1.-omega);
  double ma=alpha0,mb=beta0,aa=0.,ab=0.,bb=0.;
  for(int t=0;t<n;++t){
    if(t%32==0) checkUserInterrupt();
    if(!(W[t]>0. && std::isfinite(W[t]))) stop("Invalid lag-factor innovation variance.");
    // Factor R=C+diag(Wa,W[t])=L L'. The rate loadings are (1,H)L.
    const double la=std::sqrt(aa+Wa),lab=ab/la,lb=std::sqrt(bb+W[t]-lab*lab);
    if(!(lb>0. && std::isfinite(lb))) stop("Invalid joint prior covariance.");
    double total=0.;
    for(int j=0;j<k;++j){
      a[j]=off(t,j)+ma+H(t,j)*mb;
      u[j]=la+H(t,j)*lab;
      v[j]=H(t,j)*lb;
      const double state_var=u[j]*u[j]+v[j]*v[j];
      location(t,j)=a[j]-.5*s2;
      variance(t,j)=state_var+s2;
      mean(t,j)=std::exp(a[j]+.5*state_var);
      rate(t,j)=std::exp(location(t,j)+u[j]*alpha_noise[t]+v[j]*beta_noise[t]+
                         q*level_noise[t]+s*noise(t,j));
      if(!(std::isfinite(mean(t,j)) && std::isfinite(rate(t,j))))
        stop("Invalid joint count forecast rate.");
      draw(t,j)=std::isfinite(size) ? ::Rf_rnbinom_mu(size,rate(t,j)) : R::rpois(rate(t,j));
      total+=mean(t,j);
    }
    if(t==n-1) break;
    for(int j=0;j<k;++j){
      y[j]=Y(t,j);
      if(!(y[j]>=0. && std::isfinite(y[j]))) stop("Invalid count observation.");
      total+=y[j];
    }
    int used=0;
    const JointMoments post=s2*(1.+total)<1.e-12 ?
      project_joint(a,u,v,y,mu,size) :
      project_joint_re(ep,K,a,u,v,y,s2,omega,size,used);
    sweeps[t]=used;
    // Transform the whitened posterior moments back by m + L z.
    ma+=la*post.a;
    mb+=lab*post.a+lb*post.b;
    aa=la*la*post.aa;
    ab=la*(lab*post.aa+lb*post.ab);
    bb=lab*lab*post.aa+2.*lab*lb*post.ab+lb*lb*post.bb;
    if(!(std::isfinite(ma) && std::isfinite(mb) && std::isfinite(aa) &&
         std::isfinite(bb) && aa>0. && bb>0. && aa*bb>=ab*ab))
      stop("Invalid joint filtered moments.");
  }
  return List::create(_["rate"]=rate,_["mean"]=mean,_["draw"]=draw,
                      _["location"]=location,_["variance"]=variance,_["sweeps"]=sweeps);
}
