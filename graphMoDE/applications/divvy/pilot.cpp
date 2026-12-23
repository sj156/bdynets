// Conditional-Gaussian implementation of the V5-E-A observation and evolution laws.
// Kinetics of the Markov chain differ from the urban study. See README.
#include <Rcpp.h>
#include <array>
#include <vector>
#include "include/trigamma.h"
using namespace Rcpp;
using std::vector;
using mcmc_kernels::trigamma_with_slope;
using mcmc_kernels::inverse_trigamma;
namespace {
constexpr int L=17, K=10, H=24;
constexpr double vxi=.01, l2pi=1.83787706640934548, twopi=6.283185307179586;
using Vec=std::array<double,L>;
using Mat=std::array<Vec,L>;
using Series=vector<double>;
inline double norm(){return R::rnorm(0,1);}
inline double uni(){return R::runif(0,1);}
inline double dot(const Vec &x,const Vec &y,int n){double v=0;for(int i=0;i<n;i++)v+=x[i]*y[i];return v;}
inline void chol(const Mat &S,Mat &lo,int p){
  for(int i=0;i<p;i++)for(int j=0;j<=i;j++){
    double s=S[i][j]-dot(lo[i],lo[j],j);
    if(i==j){if(!(s>0)) stop("Cholesky failure");lo[i][j]=sqrt(s);}
    else lo[i][j]=s/lo[j][j];
  }
}
inline void initial(Mat &C,int p){C={};for(int j=0;j<p;j++)C[j][j]=j?.5:1.;}
inline void design(Vec &f,const Series &x,int t,int p){
  f[0]=1;
  for(int j=1;j<p;j++)f[j]=x[t+H-j];
  for(int j=0;j<3;j++){
    double a=twopi*(j+1)*(t%24)/24.;
    f[p+2*j]=cos(a); f[p+2*j+1]=sin(a);
  }
}
// W_t uses C_{t-1}. The observed total S_t only enters C_t.
inline void guide(Mat &C,Mat &W,const Vec &f,int p,double d,double count){
  Vec b;
  for(int i=0;i<p;i++)b[i]=dot(C[i],f,p);
  double v0=dot(f,b,p);
  double e=(1-d)*(-std::expm1(-.6931471805599453094*inverse_trigamma(v0)));
  double delta=1-e, v=v0/delta;
  double gain=(count>0 ? (trigamma_with_slope(inverse_trigamma(v)+count).value/v-1)/v0 : 0.);
  for(int i=0;i<p;i++)for(int j=0;j<=i;j++){
    W[i][j]=W[j][i]=C[i][j]*(e/delta);
    C[i][j]=C[j][i]=(C[i][j]+gain*b[i]*b[j])/delta;
  }
}
struct Context {
  int p,q,T,n;
  Series s,x;
  double d;
  Context(const Series &s_,int n_,int k_,double d_) :
    p(k_+1),q(p+6),T(s_.size()-H),n(n_),s(s_),x(s_.size(),0.),d(d_){
    if(n)for(int j=0;j<T+H;j++)x[j]=std::log1p(s[j]/n);
  }
};
// Innovations representation and a Durbin-Koopman simulation smoother.
// Optional pseudo-observation noise is used solely to construct an ellipse.
struct Filter {
  int p,q,T;
  vector<Vec> F,G;
  vector<Mat> lower;
  Series R,V,innov;
  double ll, m0;
  Mat C;
  Vec last;
  Filter(const Context &cx,const Series &y,double m0_,bool save=false,
         const Series *extra=nullptr):p(cx.p),q(cx.q),T(cx.T),F(save?T:0),G(save?T:0),
    lower(save?T:0),R(save?T:0),V(save?T:0),innov(save?T:0),ll(0),m0(m0_),last{}{
    Mat P={}, W;
    initial(C,p); P=C;
    last[0]=m0;
    for(int i=p;i<q;i++)P[i][i]=.04;
    for(int t=0;t<T;t++){
      Vec f={},b;
      design(f,cx.x,t,p);
      guide(C,W,f,p,cx.d,cx.s[t+H]);
      for(int i=0;i<p;i++)for(int j=0;j<p;j++)P[i][j]+=W[i][j];
      for(int i=0;i<q;i++)b[i]=dot(P[i],f,q);
      double r=vxi+(extra?(*extra)[t]:0),v=r+dot(f,b,q);
      double err=y[t]-dot(last,f,q);
      if(!(v>0))stop("Nonpositive innovation variance");
      ll-=.5*(l2pi+std::log(v)+err*err/v);
      if(save){F[t]=f;R[t]=r;V[t]=v;innov[t]=err;chol(W,lower[t],p);}
      for(int i=0;i<q;i++){
        const double g=b[i]/v;
        last[i]+=g*err;
        if(save)G[t][i]=g;
        for(int j=0;j<=i;j++)P[i][j]=P[j][i]=P[i][j]-g*b[j];
      }
    }
    if(!std::isfinite(ll))stop("Bad marginal log density");
  }
  // observation residual E[epsilon_t | observations] for supplied innovations
  void residual(Series &e) const {
    Vec r={};
    for(int t=T-1;t>=0;t--){
      double u=e[t]/V[t]-dot(G[t],r,q);
      e[t]=R[t]*u;
      for(int i=0;i<q;i++)r[i]+=F[t][i]*u;
    }
  }
  // Draw latent signals and terminal state, conditional on y. When
  // R>vxi, draw a=signal+xi conditional on y=a+extra noise instead.
  Vec draw(const Series &y,Series &out,bool pseudo=false) const {
    Vec x={},m={},z;
    x[0]=m0+norm();
    for(int i=1;i<q;i++)x[i]=(i<p?sqrt(.5):.2)*norm();
    Series eps(T),e(T);
    for(int t=0;t<T;t++){
      for(int i=0;i<p;i++)z[i]=norm();
      for(int i=0;i<p;i++)x[i]+=dot(lower[t][i],z,i+1);
      eps[t]=sqrt(R[t])*norm();
      e[t]=y[t]-dot(x,F[t],q)-eps[t]-dot(m,F[t],q);
      for(int j=0;j<q;j++)m[j]+=G[t][j]*e[t];
    }
    residual(e);out.resize(T);
    for(int t=0;t<T;t++){
      double er=eps[t]+e[t];
      out[t]=y[t]-er;
      if(pseudo)out[t]+=vxi/R[t]*er+sqrt(vxi*(1-vxi/R[t]))*norm();
    }
    for(int i=0;i<q;i++)x[i]+=m[i];
    return x;
  }
};
double obs(const Context &cx,const Series &a){
  double v=0;
  if(cx.n)for(int t=0;t<cx.T;t++)v+=cx.s[H+t]*a[t]-cx.n*exp(a[t]);
  return v;
}
double drawD(){return pow(pow(.8,19)+uni()*(pow(.999,19)-pow(.8,19)),1./19);}
// Exact elliptical slice step on a with Gaussian reference p(a)*q(y|a).
// The Poisson/q correction cancels the deliberately approximate working data.
void ellipse(const Context &cx,Series &a,double m0,int repeats){
  int T=cx.T;
  Series extra(T),y(T),res,mu(T),b(T),v(T);
  for(int t=0;t<T;t++){
    double s=cx.s[t+H];
    extra[t]=1/(s+.35);
    y[t]=log((s+.35)/cx.n)-.35*extra[t];
  }
  Filter f(cx,y,m0,true,&extra);
  res=f.innov;f.residual(res);
  for(int t=0;t<T;t++)mu[t]=y[t]-extra[t]/f.R[t]*res[t];
  auto logratio=[&](const Series &x){
    double r=obs(cx,x);
    for(int t=0;t<T;t++)r+=.5*(x[t]-y[t])*(x[t]-y[t])/extra[t];
    return r;
  };
  for(int j=0;j<repeats;j++){
    f.draw(y,v,true);
    double threshold=logratio(a)+log(uni());
    double phi=uni()*twopi,lo=phi-twopi,hi=phi;
    for(int it=0;;it++){
      double c=cos(phi),s=sin(phi);
      for(int t=0;t<T;t++)b[t]=mu[t]+c*(a[t]-mu[t])+s*(v[t]-mu[t]);
      if(logratio(b)>=threshold){a.swap(b);break;}
      if(it>1000)stop("Ellipse failed");
      if(phi<0)lo=phi;else hi=phi;
      phi=lo+uni()*(hi-lo);
    }
  }
}
void refresh(const Context &cx,Series &a,double m0){
  const int T=cx.T;
  Series m(T);
  Filter f(cx,a,m0,true);
  f.draw(a,m);
  for(int t=0;t<T;t++){
    double s=cx.s[H+t],b=m[t];
    for(int j=0;j<12;j++){
      double r=cx.n*exp(b);
      double dx=(m[t]+vxi*(s-r)-b)/(1+vxi*r);b+=dx;
      if(fabs(dx)<1e-10)break;
    }
    double r=cx.n*exp(b);
    for(int j=0;;j++){
      double cand=m[t]+vxi*(s-r)+.1*norm(),u=cand-b;
      if(log(uni())<=-r*(expm1(u)-u)){a[t]=cand;break;}
      if(j>10000)stop("Tangent rejection failed");
    }
  }
}
// Sample empty experts from the integrated prior. Their only active
// dynamic coordinate in the design is the intercept.
void empty_draw(const Context &cx,Series &a,double m0){
  double b=m0+norm(),c=1;Vec g={},f;
  for(int j=0;j<6;j++)g[j+cx.p]=.2*norm();
  for(int t=0;t<cx.T;t++){
    double e=(1-cx.d)*(-expm1(-.6931471805599453094*inverse_trigamma(c)));
    c/=1-e; b+=sqrt(e*c)*norm();
    design(f,cx.x,t,cx.p);a[t]=b+dot(g,f,cx.q)+.1*norm();
  }
}
}
// [[Rcpp::export]]
List gp_check(NumericVector s,int n,int k,double d,NumericVector a,double m0,int draws){
  Series y=as<Series>(a),m;
  if(k<1||k>10||s.size()!=H+a.size())stop("Invalid check dimensions");
  Context cx(as<Series>(s),n,k,d);
  Filter f(cx,y,m0,true);
  NumericMatrix states(draws,cx.q),signals(draws,cx.T),C(cx.p,cx.p);
  for(int j=0;j<cx.p;j++)for(int i=0;i<cx.p;i++)C(i,j)=f.C[i][j];
  for(int b=0;b<draws;b++){
    auto x=f.draw(y,m);
    for(int j=0;j<cx.q;j++)states(b,j)=x[j];
    for(int t=0;t<cx.T;t++)signals(b,t)=m[t];
  }
  return List::create(_["ll"]=f.ll,_["C"]=C,_["samples"]=states,_["signals"]=signals);
}
// [[Rcpp::export]]
List one_sweep(NumericMatrix Y,IntegerVector z_,NumericMatrix a_,NumericVector d_,
               NumericMatrix log_gate,double m0,int pairs=10,int ellipses=3){
  int N=Y.nrow(),T=Y.ncol()-H;
  if(T<=0||a_.ncol()!=K||a_.nrow()!=T||z_.size()!=N||d_.size()!=K||
     log_gate.nrow()!=N||log_gate.ncol()!=K)stop("Invalid training arrays");
  IntegerVector z=clone(z_);
  NumericVector d=clone(d_);
  NumericMatrix a_new(T,K);
  int n[K]={},order[K];
  double ll[K],pen[K]={};
  Series a[K],s[K];
  for(int k=0;k<K;k++){
    s[k].assign(H+T,0.);
    a[k]=Series(a_.begin()+k*T,a_.begin()+(k+1)*T);
    order[k]=k+1;
    for(double v:a[k])pen[k]+=exp(v);
  }
  for(int i=0;i<N;i++){
    int k=z[i]-1;
    if(k<0||k>=K)stop("Invalid group");
    n[k]++;
    for(int t=0;t<H+T;t++)s[k][t]+=Y(i,t);
  }
  auto density=[&](int k,int lag,double disc){
    Context cx(s[k],n[k],lag,disc);
    return Filter(cx,a[k],m0).ll;
  };
  for(int k=0;k<K;k++)ll[k]=density(k,k+1,d[k]);
  int proposed=0,accepted=0,moved=0,offered=0;
  // Probability proportional to gate times emission, including self.
  // At fixed a and gate the reverse denominator is identical. Rebuild
  // both group designs, W sequences and likelihoods before accepting.
  for(int i=0;i<N;i++){
    int old=z[i]-1;
    double logits[K],mx=R_NegInf;
    for(int k=0;k<K;k++){
      double u=log_gate(i,k)-pen[k];
      for(int t=0;t<T;t++)u+=Y(i,t+H)*a[k][t];
      logits[k]=u;mx=std::max(mx,u);
    }
    double total=0;
    for(int k=0;k<K;k++){total+=exp(logits[k]-mx); logits[k]=total;}
    double r=uni()*total;
    int to=0;while(to<K-1 && logits[to]<=r)to++;
    if(to==old)continue;
    proposed++;
    auto move=[&](int left,int right){
      n[left]--;n[right]++;
      for(int t=0;t<T+H;t++){s[left][t]-=Y(i,t);s[right][t]+=Y(i,t);}
    };
    move(old,to);
    double l=density(old,old+1,d[old]),h=density(to,to+1,d[to]);
    if(log(uni())<l+h-ll[old]-ll[to]){
      z[i]=to+1;ll[old]=l;ll[to]=h;accepted++;
    }else move(to,old);
  }
  // Orders travel by an involution. Label fields (or global weights),
  // counts, discounts and entire log-intensity vectors move together.
  for(int j=0;j<pairs;j++){
    int k=int(uni()*K),b=int(uni()*(K-1));if(b>=k)b++;
    if(!n[k]&&!n[b])continue;
    offered++;
    double lk=density(k,b+1,d[k]),lb=density(b,k+1,d[b]);
    if(log(uni())<lk+lb-ll[k]-ll[b]){
      for(int i=0;i<N;i++){if(z[i]==k+1)z[i]=b+1;else if(z[i]==b+1)z[i]=k+1;}
      std::swap(n[k],n[b]);a[k].swap(a[b]);s[k].swap(s[b]);
      double tmp=d[k];d[k]=d[b];d[b]=tmp;
      std::swap(order[k],order[b]);ll[b]=lk;ll[k]=lb;moved++;
    }
  }
  int discount_moves=0,occupied=0;
  double lik=0;
  for(int k=0;k<K;k++){
    if(!n[k]){
      d[k]=drawD();Context cx(s[k],0,k+1,d[k]);empty_draw(cx,a[k],m0);
    }else{
      occupied++;
      // Local logit random walk with Jacobian, then joint path update.
      double old=d[k],cand=1/(1+exp(-log(old/(1-old))-.15*norm()));
      if(cand>.8&&cand<.999){
        double lp=density(k,k+1,cand);
        double h=lp-ll[k]+19*log(cand/old)+log((1-cand)/(1-old));
        if(log(uni())<h){d[k]=cand;discount_moves++;}
      }
      Context cx(s[k],n[k],k+1,d[k]);
      if(ellipses>0)ellipse(cx,a[k],m0,ellipses);
      refresh(cx,a[k],m0);
      lik+=obs(cx,a[k]);
    }
    for(int t=0;t<T;t++)a_new(t,k)=a[k][t];
  }
  return List::create(_["z"]=z,_["a"]=a_new,_["d"]=d,
    _["perm"]=IntegerVector(order,order+K),_["stats"]=NumericVector::create(
    _["logLik"]=lik,_["groups"]=occupied,_["site_proposals"]=proposed,
    _["site_moves"]=accepted,_["order_proposals"]=offered,
    _["order_moves"]=moved,_["discount_moves"]=discount_moves));
}
