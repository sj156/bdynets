// Conditional multinomial filter. The next slot is always predicted before
// that slot's counts enter any transition. Graph coordinates are unprojected
// because a common additive shift cancels in every softmax.
#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <vector>

using namespace Rcpp;

namespace {
template <class F> double split_slice(double x, double w, F fn) {
  const double target = fn(x) + std::log(unif_rand());
  if (!std::isfinite(target) || !(w > 0 && std::isfinite(w))) stop("Invalid allocation state.");
  double lo = x - w * unif_rand(), hi = lo + w;
  // Both conditional log densities are concave.
  for (int i=0; fn(lo)>target; ++i) {
    if (i>10000) stop("Allocation lower bracket failed.");
    lo -= w;
  }
  for (int i=0; fn(hi)>target; ++i) {
    if (i>10000) stop("Allocation upper bracket failed.");
    hi += w;
  }
  for (int i=0; i<200; ++i) {
    double u=R::runif(lo,hi);
    if (fn(u)>=target) return u;
    if (u<x) lo=u; else hi=u;
  }
  stop("Allocation slice failed.");
}
}

// [[Rcpp::export(name = ".agls_rollingSplit")]]
List agls_rollingSplit(NumericMatrix off, NumericMatrix y, NumericMatrix precision,
                       NumericMatrix eps, NumericVector initial, NumericVector amp,
                       double rho, NumericMatrix H, double beta0, NumericVector W,
                       NumericVector beta_noise, NumericVector demand, double size) {
  const int n=y.nrow(), k=y.ncol();
  if (n<1 || k<1 || off.nrow()!=n || off.ncol()!=k || H.nrow()!=n || H.ncol()!=k ||
      precision.nrow()!=k || precision.ncol()!=k || eps.nrow()!=n || eps.ncol()!=k ||
      initial.size()!=k || amp.size()!=k || W.size()!=n || beta_noise.size()!=n ||
      demand.size()!=n || !(size>0 && std::isfinite(size)) || !(std::abs(rho)<1))
    stop("Invalid allocation filter inputs.");
  NumericMatrix z(n,k), rate(n,k), sim(n,k), mean(n,k);
  NumericVector beta(n), total(n);
  const double v=1-rho*rho;
  auto state = [&](int t,int j){return t<0 ? initial[j] : z(t,j);};
  auto factor = [&](int t){return t<0 ? beta0 : beta[t];};
  std::vector<double> base(k), eta(k);
  std::vector<std::vector<int>> nb(k);
  for (int j=0;j<k;++j) {
    if (!(precision(j,j)>0)) stop("Invalid precision.");
    for(int s=0;s<k;++s) if(j!=s && precision(j,s)!=0) nb[j].push_back(s);
  }
  auto logsum = [&](const std::vector<double>& x) {
    const double top=*std::max_element(x.begin(),x.end());
    double a=0;
    for (double e:x) a+=std::exp(e-top);
    return top+std::log(a);
  };
  for (int i=0;i<n;++i) {
    if (!(W[i]>0 && demand[i]>0 && std::isfinite(demand[i]))) stop("Invalid forecast scale.");
    if (i>0) {
      const int last=i-1;
      beta[last]=factor(last-1);
      for(int j=0;j<k;++j) {
        z(last,j)=rho*state(last-1,j);
        total[last]+=y(last,j);
      }
      for(int l=0;l<7;++l) for(int t=std::max(0,i-4);t<i;++t) {
        const double left=1/W[t], right=t<last?1/W[t+1]:0, prec=left+right;
        const double center=(left*factor(t-1)+(t<last?right*beta[t+1]:0))/prec;
        double by=0, curvature=prec;
        for(int j=0;j<k;++j) {
          base[j]=off(t,j)+amp[j]*z(t,j);
          by+=y(t,j)*H(t,j);
          curvature+=y(t,j)*H(t,j)*H(t,j);
        }
        auto ll = [&](double x) {
          for(int j=0;j<k;++j) eta[j]=base[j]+x*H(t,j);
          return by*x-total[t]*logsum(eta)-.5*prec*(x-center)*(x-center);
        };
        beta[t]=split_slice(beta[t],3/std::sqrt(curvature),ll);
        // Gamma augmentation of the softmax denominator for the joint
        // coordinate sweep. Zero total gives the Gaussian prior alone.
        const double d=t==last ? 1 : 1+rho*rho;
        for(int j=0;j<k;++j) {
          eta[j]=base[j]+beta[t]*H(t,j);
          base[j]=rho*(state(t-1,j)+(t==last?0:z(t+1,j)))/d;
        }
        const double logu=total[t]>0 ? std::log(R::rgamma(total[t],1.))-logsum(eta) : 0;
        for(int a=0;a<k;++a) {
          int j=l%2 ? a : k-1-a;
          double m=base[j];
          for(int s:nb[j]) m-=precision(j,s)*(z(t,s)-base[s])/precision(j,j);
          const double q=precision(j,j)*d/v, w=amp[j], c=off(t,j)+beta[t]*H(t,j)+logu;
          auto cond = [&](double x){
            return -.5*q*(x-m)*(x-m)+y(t,j)*w*x-(total[t]>0?std::exp(c+w*x):0.);
          };
          z(t,j)=split_slice(z(t,j),3/std::sqrt(q+y(t,j)*w*w),cond);
        }
      }
    }
    // Two antithetic innovations reduce Monte Carlo noise for E[p].
    // Use only the first for the actual joint predictive draw.
    const double shared=R::rgamma(size,1/size);
    for(int sign:{1,-1}) {
      for(int j=0;j<k;++j) {
        const double b=factor(i-1)+sign*std::sqrt(W[i])*beta_noise[i];
        eta[j]=off(i,j)+H(i,j)*b+amp[j]*(rho*state(i-1,j)+sign*std::sqrt(v)*eps(i,j));
      }
      const double norm=logsum(eta);
      for(int j=0;j<k;++j) {
        double m=demand[i]*std::exp(eta[j]-norm);
        if (!std::isfinite(m)) stop("Nonfinite allocation mean.");
        mean(i,j)+=.5*m;
        if(sign>0) {
          rate(i,j)=m;
          sim(i,j)=R::rpois(m*shared);
        }
      }
    }
  }
  return List::create(_["rate"]=rate,_["mean"]=mean,_["draw"]=sim);
}

// Deterministic discount reference based only on observable contrasts.
// W[t] is predictable. Assimilate the current conditional multinomial
// likelihood by a scalar Laplace step for the NEXT reference state.
// [[Rcpp::export(name = ".agls_splitReference", rng = false)]]
List agls_splitReference(NumericMatrix y, NumericMatrix H, NumericMatrix off,
                         double discount, NumericVector state) {
  const int n=y.nrow(), k=y.ncol();
  if (k<1 || H.ncol()!=k || off.ncol()!=k || H.nrow()!=n || off.nrow()!=n ||
      state.size()!=2 || !(state[1]>0) || !(discount>0 && discount<1))
    stop("Invalid multinomial reference input.");
  NumericVector W(n);
  double m=state[0], C=state[1];
  std::vector<double> h(k), a(k), e(k);
  for(int t=0;t<n;++t) {
    const double R=C/discount;
    W[t]=C*(1/discount-1);
    double N=0, hy=0, lo=0, hi=0;
    for(int j=0;j<k;++j) {
      h[j]=H(t,j)-H(t,0);
      a[j]=off(t,j)-off(t,0);
      lo=std::min(lo,h[j]); hi=std::max(hi,h[j]);
      N+=y(t,j);
      hy+=h[j]*y(t,j);
    }
    if (N==0 || lo==hi) { C=R; continue; }
    double left=m+R*(hy-N*hi), right=m+R*(hy-N*lo), b=m;
    for(int it=0;it<120;++it) {
      double top=0, sum=0, v=0, mean=0;
      for(int j=0;j<k;++j) {
        e[j]=a[j]+b*h[j];
        top=std::max(top,e[j]);
      }
      for(int j=0;j<k;++j) {
        e[j]=std::exp(e[j]-top);
        sum+=e[j]; mean+=h[j]*e[j];
      }
      mean/=sum;
      for(int j=0;j<k;++j) v+=e[j]*(h[j]-mean)*(h[j]-mean);
      const double score=(b-m)/R+N*mean-hy;
      const double prec=1/R+N*v/sum;
      if (!std::isfinite(score) || !(prec>0 && std::isfinite(prec)))
        stop("Invalid allocation curvature.");
      if (std::abs(score)<=1e-11*(1+std::abs(hy)+std::abs(N*mean)) ||
          right-left<=1e-12*(1+std::abs(b))) {
        m=b; C=1/prec; break;
      }
      if(it==119) stop("Multinomial reference did not converge.");
      if(score>0) right=b; else left=b;
      double trial=b-score/prec;
      b=(trial>left && trial<right)?trial:.5*(left+right);
    }
  }
  return List::create(_["W"]=W,_["m"]=m,_["C"]=C);
}
