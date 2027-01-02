// Adaptive GLS. Scalar lag-factor discount posterior and joint factor and common AR paths.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {
using Vec = std::vector<double>;
inline double sqrw(double x) { return x * x; }
void rwcheck(NumericMatrix Y, NumericMatrix base, NumericMatrix H, NumericVector beta) {
  const int n = Y.nrow(), k = Y.ncol();
  if (n < 1 || k < 1 || base.nrow() != n || base.ncol() != k || H.nrow() != n ||
      H.ncol() != k || beta.size() != n + 1)
    stop("rw: dimensions");
  for (double z : beta)
    if (!std::isfinite(z))
      stop("rw: nonfinite initial state");
}
// Integrate the tridiagonal Gaussian approximation by eliminating from beta0
// to beta_n. Each row stores the conditional mean intercept, next-state gain
// and precision for the backward draw. det(Qprior)=prod(1/W).
struct RWGaussian {
  Vec h, g, d;
  double logmass;
  RWGaussian(int m) : h(m), g(m), d(m), logmass(0.) {}
  bool build(const Vec &D, const Vec &b, const double *W) {
    const int n = D.size() - 1;
    double prec = 1., linear = 0.;
    logmass = 0.;
    for (int i = 0; i <= n; i++) {
      // prec and linear describe the left message including observation i.
      d[i] = prec + (i == n ? 0. : 1. / W[i]);
      h[i] = linear / d[i];
      logmass += linear * h[i];
      if (i < n) {
        g[i] = 1. / (1. + prec * W[i]);
        logmass -= std::log1p(prec * W[i]);
        prec = D[i + 1] + prec * g[i];
        linear = b[i + 1] + linear * g[i];
      } else
        logmass -= std::log(prec);
    }
    logmass *= .5;
    return std::isfinite(logmass);
  }
  NumericVector draw() const {
    int n = d.size() - 1;
    NumericVector x(n + 1);
    for (int i = n; i >= 0; i--)
      x[i] = h[i] + (i < n ? g[i] * x[i + 1] : 0.) + norm_rand() / std::sqrt(d[i]);
    return x;
  }
  double logpdf(NumericVector x) const {
    double a = 0.;
    int n = d.size() - 1;
    for (int i = n; i >= 0; i--)
      a += std::log(d[i]) - d[i] * sqrw(x[i] - h[i] - (i < n ? g[i] * x[i + 1] : 0.));
    return .5 * a;
  }
};
struct RWGuide {
  std::vector<RWGaussian> paths;
  double logZ, logtarget;
  double score(int j, const Vec &prior) const {
    return prior.empty() ? paths[j].logmass : paths[j].logmass + prior[j];
  }
  bool build(NumericMatrix Y, NumericMatrix base, NumericMatrix H, NumericMatrix Ws,
             NumericVector x, int index, const Vec &prior) {
    const int n = Y.nrow(), k = Y.ncol(), m = Ws.ncol();
    Vec D(n + 1), b(n + 1);
    logtarget = -.5 * x[0] * x[0];
    for (int t = 0; t < n; t++) {
      const double W = Ws(t, index), u = x[t + 1];
      logtarget -= .5 * (std::log(W) + sqrw(u - x[t]) / W);
      for (int j = 0; j < k; j++) {
        double a = H(t, j), z = base(t, j) + a * u, mu = std::exp(z);
        logtarget += Y(t, j) * a * u - mu;
        D[t + 1] += a * a * mu;
        b[t + 1] += a * (Y(t, j) - mu);
      }
      b[t + 1] += D[t + 1] * u;
    }
    if (!std::isfinite(logtarget))
      return false;
    paths.reserve(m);
    double peak = R_NegInf;
    for (int j = 0; j < m; j++) {
      paths.emplace_back(n + 1);
      if (!paths.back().build(D, b, Ws.begin() + n * j))
        return false;
      peak = std::max(peak, score(j, prior));
    }
    double s = 0.;
    for (int j = 0; j < m; j++)
      s += std::exp(score(j, prior) - peak);
    logZ = peak + std::log(s);
    return std::isfinite(logZ);
  }
  int discrete(const Vec &prior) const {
    double u = unif_rand();
    for (int j = 0; j < int(paths.size()) - 1; j++) {
      u -= std::exp(score(j, prior) - logZ);
      if (u <= 0.)
        return j;
    }
    return paths.size() - 1;
  }
  // The same index-specific prior weight multiplies the target and
  // proposal. Cancel it analytically, retaining the weighted normalizer.
  double logq_without_prior(NumericVector x, int index) const {
    const auto &p = paths[index];
    return p.logmass - logZ + p.logpdf(x);
  }
};
} // namespace
// Optional log prior masses, uniform by default. All W values are fixed
// conditional on the current regression parameters and observed history.
// [[Rcpp::export(name = ".agls_rwMove")]]
List agls_rwMove(NumericMatrix Y, NumericMatrix base, NumericMatrix H, NumericMatrix Ws,
                 NumericVector beta, int index,
                 Rcpp::Nullable<Rcpp::NumericVector> log_prior = R_NilValue) {
  rwcheck(Y, base, H, beta);
  if (Ws.nrow() != Y.nrow() || index < 1 || index > Ws.ncol())
    stop("rwMove: variance grid or index");
  for (double w : Ws)
    if (!std::isfinite(w) || w <= 0.)
      stop("rwMove: invalid W");
  auto ret = [](NumericVector x, int j, int acc) {
    return List::create(_["beta"] = x, _["index"] = j, _["acc"] = acc);
  };
  Vec prior;
  if (log_prior.isNotNull()) {
    const NumericVector lp(log_prior);
    if (lp.size() != Ws.ncol()) stop("rwMove: log_prior must match the discount grid.");
    for (double w : lp) if (!std::isfinite(w)) stop("rwMove: log_prior must be finite.");
    const double shift = *std::max_element(lp.begin(),lp.end());
    for (double w : lp) prior.push_back(w-shift);
  }
  RWGuide f, r;
  if (!f.build(Y, base, H, Ws, beta, index - 1, prior))
    return ret(beta, index, 0);
  const int j = f.discrete(prior);
  NumericVector prop = f.paths[j].draw();
  if (!r.build(Y, base, H, Ws, prop, j, prior))
    return ret(beta, index, 0);
  const double lr = (r.logtarget - f.logtarget) +
    (r.logq_without_prior(beta, index - 1) - f.logq_without_prior(prop, j));
  if (std::isfinite(lr) && std::log(unif_rand()) < lr)
    return ret(prop, j + 1, 1);
  return ret(beta, index, 0);
}

// Exact conditional Gaussian draw for beta0 followed by one elliptical
// slice per observation, centered at the random-walk bridge conditional mean.
// [[Rcpp::export(name = ".agls_rwSlice")]]
NumericVector agls_rwSlice(NumericMatrix Y, NumericMatrix base, NumericMatrix H,
                           NumericVector W, NumericVector beta) {
  rwcheck(Y, base, H, beta);
  int n = Y.nrow(), k = Y.ncol();
  if (W.size() != n)
    stop("rwSlice: W length");
  for (double w : W)
    if (!(w > 0.) || !std::isfinite(w))
      stop("rwSlice: invalid W");
  NumericVector x = clone(beta);
  x[0] = R::rnorm(x[1] / (1. + W[0]), std::sqrt(W[0] / (1. + W[0])));
  const double two_pi = 6.28318530717958647693;
  for (int t = 0; t < n; t++) {
    const double left = 1. / W[t], right = t + 1 < n ? 1. / W[t + 1] : 0.;
    const double center = (left * x[t] + (t + 1 < n ? right * x[t + 2] : 0.)) / (left + right);
    const double nu = norm_rand() / std::sqrt(left + right), u = x[t + 1] - center;
    double slope = 0.;
    for (int j = 0; j < k; j++)
      slope += Y(t, j) * H(t, j);
    auto ll = [&](double z) {
      double a = slope * z;
      for (int j = 0; j < k; j++)
        a -= std::exp(base(t, j) + H(t, j) * z);
      return a;
    };
    const double level = ll(x[t + 1]) + std::log(unif_rand());
    if (!std::isfinite(level))
      stop("rwSlice: initial log likelihood is nonfinite");
    double angle = two_pi * unif_rand(), lo = angle - two_pi, hi = angle;
    for (int i = 0;; i++) {
      if (i >= 300)
        stop("rwSlice: unresolved bracket");
      const double z = center + u * std::cos(angle) + nu * std::sin(angle);
      if (ll(z) >= level) {
        x[t + 1] = z;
        break;
      }
      if (angle < 0.)
        lo = angle;
      else
        hi = angle;
      angle = R::runif(lo, hi);
    }
  }
  return x;
}

namespace {

// Interleave x=(beta1,h1,...,beta_n,h_n). Marginalizing beta0 gives
// beta1 variance 1+W[0]. The local precision is block tridiagonal, with
// two subdiagonals since the two Gaussian processes have separate priors.
struct JointGuide {
  int m;
  Vec diag, sub1, sub2, grad;
  double logpi = 0., logdet = 0.;
  explicit JointGuide(int n) : m(2 * n), diag(m), sub1(m), sub2(m), grad(m) {}
  bool build(const NumericMatrix &y, const NumericMatrix &base, const NumericMatrix &H,
             const NumericVector &W, double phi, double q, const Vec &x) {
    double ih = 1. / (q * q);
    for (int t = 0; t < m / 2; t++) {
      int b = 2 * t, h = b + 1;
      double ib = 1. / (t == 0 ? 1. + W[t] : W[t]);
      double db = x[b] - (t ? x[b - 2] : 0.), dh = x[h] - (t ? phi * x[h - 2] : 0.);
      logpi -= .5 * (db * db * ib + dh * dh * ih);
      diag[b] += ib;
      diag[h] += ih;
      grad[b] -= ib * db;
      grad[h] -= ih * dh;
      if (t) {
        diag[b - 2] += ib;
        diag[h - 2] += phi * phi * ih;
        sub2[b] = -ib;
        sub2[h] = -phi * ih;
        grad[b - 2] += ib * db;
        grad[h - 2] += phi * ih * dh;
      }
      for (int j = 0; j < y.ncol(); j++) {
        double load = H(t, j), s = x[h] + load * x[b], mu = std::exp(base(t, j) + s);
        logpi += y(t, j) * s - mu;
        grad[b] += load * (y(t, j) - mu);
        grad[h] += y(t, j) - mu;
        diag[b] += load * load * mu;
        sub1[h] += load * mu;
        diag[h] += mu;
      }
    }
    if (!std::isfinite(logpi))
      return false;
    // Overwrite the three bands with L, A=L L', and grad with L^{-1} grad.
    for (int i = 0; i < m; i++) {
      if (i >= 2) {
        sub2[i] /= diag[i - 2];
        sub1[i] -= sub2[i] * sub1[i - 1];
        grad[i] -= sub2[i] * grad[i - 2];
      }
      if (i) {
        sub1[i] /= diag[i - 1];
        grad[i] -= sub1[i] * grad[i - 1];
      }
      diag[i] = std::sqrt(diag[i] - sub1[i] * sub1[i] - sub2[i] * sub2[i]);
      grad[i] /= diag[i];
      logdet += std::log(diag[i]);
      if (!(diag[i] > 0.) || !std::isfinite(grad[i]))
        return false;
    }
    return std::isfinite(logdet);
  }
  // Draw increments d ~ N(a A^{-1} grad, step^2 A^{-1}), and return
  // the proposal log density up to constants independent of x.
  double draw(Vec &d, double step, double a) const {
    double out = logdet;
    for (int i = m - 1; i >= 0; --i) {
      double e = norm_rand(), r = a * grad[i] + step * e;
      out -= .5 * e * e;
      if (i + 1 < m)
        r -= sub1[i + 1] * d[i + 1];
      if (i + 2 < m)
        r -= sub2[i + 2] * d[i + 2];
      d[i] = r / diag[i];
    }
    return out;
  }
  double reverse(const Vec &d, double step, double a) const {
    double out = logdet;
    for (int i = 0; i < m; i++) {
      double r = -diag[i] * d[i] - a * grad[i];
      if (i + 1 < m)
        r -= sub1[i + 1] * d[i + 1];
      if (i + 2 < m)
        r -= sub2[i + 2] * d[i + 2];
      out -= .5 * r * r / (step * step);
    }
    return out;
  }
};
} // namespace

// [[Rcpp::export(name = ".agls_coupledMove")]]
List agls_coupledMove(NumericMatrix Y, NumericMatrix base, NumericMatrix H, NumericVector W,
                      NumericVector beta, NumericVector h, double phi, double q,
                      double step = 1.) {
  const int n = Y.nrow(), k = Y.ncol();
  if (n < 1 || k < 1 || base.nrow() != n || base.ncol() != k || H.nrow() != n ||
      H.ncol() != k || W.size() != n || beta.size() != n + 1 || h.size() != n || !(q > 0.) ||
      !std::isfinite(q) || !std::isfinite(phi) || !(step > 0. && step <= 1.))
    stop("Invalid coupled path dimensions or controls");
  Vec x(2 * n), d(2 * n), p(2 * n);
  for (int i = 0; i < n; i++) {
    if (!(W[i] > 0.) || !std::isfinite(W[i]))
      stop("Invalid path innovation variance");
    x[2 * i] = beta[i + 1];
    x[2 * i + 1] = h[i];
  }
  JointGuide f(n), r(n);
  if (!f.build(Y, base, H, W, phi, q, x))
    stop("Invalid current coupled path");
  const double a = step * step / (1. + std::sqrt(1. - step * step));
  const double lf = f.draw(d, step, a);
  for (int i = 0; i < 2 * n; i++)
    p[i] = x[i] + d[i];
  double lr = R_NegInf;
  if (r.build(Y, base, H, W, phi, q, p))
    lr = (r.logpi - f.logpi) + (r.reverse(d, step, a) - lf);
  int acc = std::isfinite(lr) && std::log(unif_rand()) < lr;
  if (acc)
    x.swap(p);
  NumericVector b(n + 1), level(n);
  for (int i = 0; i < n; i++) {
    b[i + 1] = x[2 * i];
    level[i] = x[2 * i + 1];
  }
  // Refresh the collapsed initial state on both rejection and acceptance.
  b[0] = R::rnorm(b[1] / (1. + W[0]), std::sqrt(W[0] / (1. + W[0])));
  return List::create(_["beta"] = b, _["h"] = level, _["acc"] = acc, _["log_ratio"] = lr);
}

// Update one common level at a time using all receivers' count likelihoods.
static inline double sp(double x) {
  return x > 0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x));
}
// [[Rcpp::export(name = ".agls_levelUpdate")]]
NumericVector agls_levelUpdate(NumericVector level, NumericMatrix rate, NumericMatrix Y,
                               NumericVector q, double r, int sweeps, double phi) {
  int n = Y.nrow(), k = Y.ncol();
  if (n < 1 || k < 1 || level.size() != n || rate.nrow() != n || rate.ncol() != k ||
      q.size() != n || !(r > 0.) || !std::isfinite(phi) || sweeps < 1)
    stop("invalid common path inputs");
  for (double sd : q)
    if (!(sd > 0. && std::isfinite(sd)))
      stop("invalid path SD");
  NumericVector a = clone(level), off(k), coef(k);
  const bool pois = std::isinf(r);
  const double z = pois ? 0. : std::log(r);
  for (int s = 0; s < sweeps; s++)
    for (int ii = 0; ii < n; ii++) {
      int t = s % 2 ? n - 1 - ii : ii;
      double w1 = 1. / (q[t] * q[t]), w2 = t < n - 1 ? 1. / (q[t + 1] * q[t + 1]) : 0.;
      double pr = w1 + phi * phi * w2, count = 0., ft = 0.;
      double m = phi * (w1 * (t ? a[t - 1] : 0.) + w2 * (t < n - 1 ? a[t + 1] : 0.)) / pr;
      for (int i = 0; i < k; i++) {
        double y = Y(t, i);
        off[i] = rate(t, i) - z;
        coef[i] = r + y;
        count += y;
        ft += pois ? y : y / (1. + y / r);
      }
      auto ll = [&](double h) {
        double v = count * h - .5 * pr * (h - m) * (h - m);
        for (int i = 0; i < k; i++)
          v -= pois ? std::exp(off[i] + h) : coef[i] * sp(off[i] + h);
        return v;
      };
      double lev = ll(a[t]) + std::log(unif_rand()), w = 3. / std::sqrt(pr + ft);
      double l = a[t] - w * unif_rand(), u = l + w;
      if (!R_finite(lev))
        stop("nonfinite level conditional");
      while (ll(l) > lev)
        l -= w;
      while (ll(u) > lev)
        u += w;
      for (int j = 0;; j++) {
        if (j > 200)
          stop("failed level update");
        double b = R::runif(l, u);
        if (ll(b) >= lev) {
          a[t] = b;
          break;
        }
        if (b < a[t])
          l = b;
        else
          u = b;
      }
    }
  return a;
}

// Keep the order of R's sum(log(W) + diff(beta)^2 / W), without
// allocating three length-T vectors for every discount correction.
// [[Rcpp::export(name = ".agls_log_W", rng = false)]]
double agls_log_W(NumericVector beta, NumericVector W) {
  if (beta.size()!=W.size()+1) stop("Inconsistent factor path");
  long double total=0.;
  for (R_xlen_t t=0; t<W.size(); ++t) {
    const double step=beta[t+1]-beta[t];
    const double v=std::log(W[t])+(step*step)/W[t];
    total+=v;
  }
  return -.5*static_cast<double>(total);
}
