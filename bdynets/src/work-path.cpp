// Matched Poisson RE-GLS. An exact change of coordinates conditional on
// z_t = H_t beta_t + a h_t 1 + b f_t. Holding z fixed removes the count
// likelihood and the reference variances W do not depend on beta, h or f.
// This is a training move, distinct from the approximate forecast filter.
#include <Rcpp.h>
#include <cmath>
#include <vector>

using namespace Rcpp;

// [[Rcpp::export(name = ".agls_path_refresh")]]
List agls_path_refresh(NumericMatrix H, NumericVector beta, NumericVector h,
                       NumericMatrix f, double sigma, double omega,
                       NumericMatrix precision, NumericVector W) {
  const int n = H.nrow(), k = H.ncol();
  if (!(n > 0 && k > 0 && beta.size() == n+1 && h.size() == n &&
      f.nrow() == n && f.ncol() == k && W.size() == n &&
      precision.nrow() == k && precision.ncol() == k &&
      sigma > 0. && std::isfinite(sigma) && omega >= 0. && omega < 1.))
    stop("Invalid RE path refresh inputs");
  const double a = sigma * std::sqrt(omega), b = sigma * std::sqrt(1. - omega);

  // With Q=K^-1, q=Q1, s=1'Q1 and xbar=q'x/s, the scalar error
  // a h + b fbar has variance v=a^2+b^2/s and is independent of the
  // contrast b(f-1 fbar). This avoids cancellation in a rank-one inverse.
  std::vector<double> q(k), Hbar(n), fbar(n), score(n), info(n);
  double s = 0.;
  for (int j=0; j<k; ++j) {
    for (int l=0; l<k; ++l) q[j] += precision(l,j);
    s += q[j];
  }
  if (!(s>0. && std::isfinite(s) && b>0.)) stop("Invalid graph precision or RE scale");
  const double root = std::sqrt(s), sd = std::hypot(a,b/root);
  const double ca = a/sd, cb = (b/root)/sd;
  NumericMatrix F(n,k);
  for (int j=0; j<k; ++j) {
    const double w = q[j]/s;
    for (int t=0; t<n; ++t) {
      // Center relative to the first site to preserve constant loadings
      // even when b is very small relative to a.
      Hbar[t] += w*(H(t,j)-H(t,0));
      fbar[t] += w*f(t,j);
    }
  }
  // Use F temporarily for H contrasts divided by b. The conditional
  // quadratic is expressed in increments delta = beta_new - beta_old.
  for (int j=0; j<k; ++j) for (int t=0; t<n; ++t)
    F(t,j) = ((H(t,j)-H(t,0))-Hbar[t])/b;
  for (int j=0; j<k; ++j) for (int l=0; l<k; ++l) {
    const double w = precision(l,j);
    if (w == 0.) continue;
    for (int t=0; t<n; ++t) {
      const double c = F(t,j)*w;
      info[t] += c*F(t,l);
      score[t] += c*(f(t,l)-fbar[t]);
    }
  }

  // Scalar Gaussian messages. delta_0 ~ N(-beta_0,1);
  // delta_{t+1}|delta_t ~ N(delta_t - diff(beta)_t, W_t).
  std::vector<double> gain(n), intercept(n), noise(n);
  double p = 1., r = -beta[0];
  for (int t=0; t<n; ++t) {
    if (!(W[t]>0. && std::isfinite(W[t]))) stop("Invalid RE path variance");
    Hbar[t] += H(t,0);
    const double x = Hbar[t]/sd;
    const double e = ca*h[t] + cb*root*fbar[t];
    const double step = beta[t+1]-beta[t];
    gain[t] = 1./(1.+W[t]*p);
    noise[t] = std::sqrt(W[t]*gain[t]);
    intercept[t] = (W[t]*r+step)*gain[t];
    r = (r-p*step)*gain[t] + score[t] + x*e;
    p = p*gain[t] + info[t] + x*x;
    if (!(std::isfinite(r) && p>0. && std::isfinite(p)))
      stop("Invalid RE path conditional");
  }
  NumericVector B(n+1), level(n);
  double delta = r/p + norm_rand()/std::sqrt(p);
  for (int t=n-1; t>=0; --t) {
    B[t+1] = beta[t+1] + delta;
    // Orthogonal Gaussian completion at fixed corrected common component.
    const double u = ca*h[t] + cb*root*fbar[t] - (Hbar[t]/sd)*delta;
    const double g = norm_rand();
    level[t] = ca*u + cb*g;
    const double common = (cb*u-ca*g)/root;
    for (int j=0; j<k; ++j)
      F(t,j) = (f(t,j)-fbar[t]) + common - F(t,j)*delta;
    delta = intercept[t] + gain[t]*delta + noise[t]*norm_rand();
  }
  B[0] = beta[0] + delta;
  return List::create(_["beta"]=B, _["h"]=level, _["f"]=F);
}
