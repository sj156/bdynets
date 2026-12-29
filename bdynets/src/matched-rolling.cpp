// Rolling one-step forecast for the matched, mean-preserving GLS pair.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;

namespace {
// Full stepping out. All scalar log targets below are concave.
template <class F> double matched_slice(double cur, double width, F ll) {
  const double target = ll(cur) - R::rexp(1.);
  if (!std::isfinite(target) || !(width > 0 && std::isfinite(width)))
    stop("Invalid matched rolling slice.");
  double lo = cur - width * unif_rand(), hi = lo + width;
  for (int i = 0; ll(lo) > target; ++i) {
    if (i > 10000) stop("Failed lower rolling bracket.");
    lo -= width;
  }
  for (int i = 0; ll(hi) > target; ++i) {
    if (i > 10000) stop("Failed upper rolling bracket.");
    hi += width;
  }
  for (int i = 0; i < 200; ++i) {
    const double x = R::runif(lo,hi);
    if (ll(x) >= target) return x;
    if (x < cur) lo = x; else hi = x;
  }
  stop("Unresolved matched rolling slice.");
}
}

// The graph precision acts on f ~ N(0,K). Each row of noise has law
// N(0,K) and each level_noise entry has law N(0,1). Both are fresh.
// [[Rcpp::export(name = ".agls_rollingMatched")]]
List agls_rollingMatched(NumericMatrix off, NumericMatrix Y, NumericMatrix precision,
                         NumericMatrix noise, NumericVector level_noise, NumericMatrix H,
                         double beta0, NumericVector W, NumericVector beta_noise,
                         double sigma, double omega, double size) {
  const int n = Y.nrow(), k = Y.ncol();
  if (!(n > 0 && k > 0 && size > 0 && sigma >= 0 && std::isfinite(sigma) &&
        omega >= 0 && omega <= 1 && std::isfinite(beta0)) ||
      off.nrow()!=n || off.ncol()!=k || H.nrow()!=n || H.ncol()!=k ||
      precision.nrow()!=k || precision.ncol()!=k || noise.nrow()!=n || noise.ncol()!=k ||
      level_noise.size()!=n || W.size()!=n || beta_noise.size()!=n)
    stop("Invalid matched rolling inputs.");
  const bool poisson = std::isinf(size);
  const double log_size = std::log(size);
  auto penalty = [&](double y, double eta) {
    if (poisson) return std::exp(eta);
    const double z = eta - log_size;
    return (size+y)*(std::max(z,0.) + std::log1p(std::exp(-std::abs(z))));
  };
  const double a = std::sqrt(omega), b = std::sqrt(1.-omega);
  const double q = sigma*a, s = sigma*b, shift = -.5*sigma*sigma;
  std::vector<std::vector<int>> nb(k);
  std::vector<double> rowsum(k), base(k), weight(k);
  double move_prec = b*b;
  for (int j=0; j<k; ++j) {
    if (!(precision(j,j)>0)) stop("Invalid graph precision.");
    for (int l=0; l<k; ++l) {
      rowsum[j] += precision(j,l);
      if (j!=l && precision(j,l)!=0.) nb[j].push_back(l);
    }
    move_prec += a*a*rowsum[j];
  }
  NumericVector beta(n), h(n), total(n), by(n), info(n);
  NumericMatrix f(n,k), mean(n,k), rate(n,k), draw(n,k);
  auto factor = [&](int t) {return t<0 ? beta0 : beta[t];};
  for (int i=0; i<n; ++i) {
    if (!(W[i]>0 && std::isfinite(W[i]))) stop("Invalid factor variance.");
    // Assimilate i-1 only after issuing its forecast. The most recent
    // four factors move conditional on the factor just left of the window.
    if (i>0) {
      const int last = i-1;
      beta[last] = factor(last-1);
      for (int j=0;j<k;++j) {
        const double y=Y(last,j), w=poisson ? y : y/(1.+y/size);
        total[last]+=y;
        by[last]+=y*H(last,j);
        info[last]+=w*H(last,j)*H(last,j);
      }
      for (int sweep=0; sweep<7; ++sweep) for(int t=std::max(0,i-4); t<i; ++t) {
        const double left=1./W[t], right=t==last ? 0. : 1./W[t+1], p=left+right;
        const double m=(left*factor(t-1)+(t==last ? 0. : right*beta[t+1]))/p;
        double sumw=0.;
        for (int j=0;j<k;++j) {
          base[j]=off(t,j)+shift+q*h[t]+s*f(t,j);
          weight[j]=poisson ? Y(t,j) : Y(t,j)/(1.+Y(t,j)/size);
          sumw+=weight[j];
        }
        auto beta_ll = [&](double x) {
          double ll=by[t]*x-.5*p*(x-m)*(x-m);
          for (int j=0;j<k;++j) ll-=penalty(Y(t,j),base[j]+H(t,j)*x);
          return ll;
        };
        beta[t]=matched_slice(beta[t],3./std::sqrt(p+info[t]),beta_ll);
        if (sigma==0) continue;
        for (int j=0;j<k;++j) base[j]=off(t,j)+shift+H(t,j)*beta[t];
        if (q>0) {
          auto level_ll = [&](double x) {
            double ll=total[t]*q*x-.5*x*x;
            for (int j=0;j<k;++j) ll-=penalty(Y(t,j),base[j]+q*x+s*f(t,j));
            return ll;
          };
          h[t]=matched_slice(h[t],3./std::sqrt(1.+q*q*sumw),level_ll);
        }
        if (s>0) for(int jj=0;jj<k;++jj) {
          const int j=sweep%2 ? jj : k-jj-1;
          const double jp=precision(j,j), constant=base[j]+q*h[t];
          double center=0.;
          for(int l:nb[j]) center-=precision(j,l)*f(t,l)/jp;
          auto field_ll = [&](double x) {
            return -.5*jp*(x-center)*(x-center)+Y(t,j)*s*x-penalty(Y(t,j),constant+s*x);
          };
          f(t,j)=matched_slice(f(t,j),3./std::sqrt(jp+weight[j]*s*s),field_ll);
        }
        // Exact Gaussian refresh along h -> h + b*d, f -> f - a*d*1.
        // This preserves q*h + s*f and avoids confounding of common levels.
        if (q>0 && s>0) {
          double score=-b*h[t];
          for(int j=0;j<k;++j) score+=a*rowsum[j]*f(t,j);
          double d=R::rnorm(score/move_prec,1./std::sqrt(move_prec));
          h[t]+=b*d;
          for(int j=0;j<k;++j) f(t,j)-=a*d;
        }
      }
    }
    // Integrating the fresh random effects exactly cancels the shift.
    // Integrating the independent lag-factor innovation leaves H^2 W/2.
    for (int j=0;j<k;++j) {
      const double c=off(i,j)+H(i,j)*factor(i-1);
      const double v=H(i,j)*std::sqrt(W[i]);
      mean(i,j)=std::exp(c+.5*v*v);
      rate(i,j)=std::exp(c+v*beta_noise[i]+shift+q*level_noise[i]+s*noise(i,j));
      if (!std::isfinite(mean(i,j)) || !std::isfinite(rate(i,j))) stop("Invalid matched rate.");
      draw(i,j)=poisson ? R::rpois(rate(i,j)) : ::Rf_rnbinom_mu(size,rate(i,j));
    }
  }
  return List::create(_["rate"]=rate, _["mean"]=mean, _["draw"]=draw);
}
