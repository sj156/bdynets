// Adaptive GLS. Centered graph field and temporal persistence.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {
// Slice at one site and time. The bracket width depends on conditioned
// parameters and the observation only. For NB, off already excludes log r.
double projected_cell(double old, double mu, double prec, double off, double y, double r,
                      double loading) {
  const bool pois = std::isinf(r);
  auto ll = [&](double x) {
    const double z = off + loading * x;
    const double penalty =
        pois ? std::exp(z) : (r + y) * (std::max(z, 0.) + std::log1p(std::exp(-std::abs(z))));
    return -.5 * prec * (x - mu) * (x - mu) + y * loading * x - penalty;
  };
  const double lev = ll(old) + std::log(unif_rand());
  const double width = 3. / std::sqrt(prec + loading * loading * y / (1. + y / r));
  if (!std::isfinite(lev) || !(width > 0.))
    stop("invalid projected field density");
  double lo = old - width * unif_rand(), hi = lo + width;
  while (ll(lo) > lev)
    lo -= width;
  while (ll(hi) > lev)
    hi += width;
  for (int it = 0; it < 200; it++) {
    const double draw = R::runif(lo, hi);
    if (ll(draw) >= lev)
      return draw;
    if (draw < old)
      lo = draw;
    else
      hi = draw;
  }
  stop("projected field slice failed");
}
} // namespace

// Hold a = h - rowMeans(A*f) fixed. Thus off=m+a stays fixed and the
// likelihood is local, but a change delta in f(t,j) adds A(t,j)*delta/k to h[t].
// The common level starts at zero and the graph field starts in stationarity.
// [[Rcpp::export(name = ".agls_projectedSweep")]]
NumericMatrix agls_projectedSweep(NumericMatrix F, NumericMatrix Y, NumericMatrix off,
                                  NumericMatrix Q, double r, double s, double rho,
                                  IntegerVector order, NumericVector h, double phi,
                                  NumericVector qt, NumericMatrix A) {
  const int n = F.nrow(), k = F.ncol();
  if (A.nrow() != n || A.ncol() != k || n < 1 || k < 1 || Y.nrow() != n || Y.ncol() != k ||
      off.nrow() != n || off.ncol() != k || Q.nrow() != k || Q.ncol() != k || h.size() != n ||
      qt.size() != n || !(r > 0. && s > 0. && std::abs(rho) < 1. && std::isfinite(phi)))
    stop("invalid projected field inputs");
  NumericMatrix f = clone(F);
  NumericVector level = clone(h), a(n), weight(n + 1);
  for (int t = 0; t < n; t++) {
    if (!(qt[t] > 0. && std::isfinite(qt[t])))
      stop("invalid innovation SD");
    weight[t] = 1. / (qt[t] * qt[t]);
  }
  const double z = std::isinf(r) ? 0. : std::log(r), ik = 1. / k;
  for (int jj : order) {
    if (jj < 1 || jj > k)
      stop("invalid receiver");
    int j = jj - 1;
    if (!(Q(j, j) > 0.))
      stop("invalid projected field index or precision");
    std::fill(a.begin(), a.end(), 0.);
    for (int b = 0; b < k; b++)
      if (b != j && Q(b, j) != 0.) {
        const double coef = -Q(b, j) / Q(j, j);
        for (int t = 0; t < n; t++)
          a[t] += coef * f(t, b);
      }
    const double ip = Q(j, j) / (s * s * (n == 1 ? 1. : 1. - rho * rho));
    for (int t = 0; t < n; t++) {
      const double d = (t == 0 || t == n - 1) ? 1. : 1. + rho * rho;
      const double neighbors =
          (t ? f(t - 1, j) - a[t - 1] : 0.) + (t + 1 < n ? f(t + 1, j) - a[t + 1] : 0.);
      const double iv = ip * d, mu = a[t] + rho * neighbors / d;
      const double pr = weight[t] + phi * phi * weight[t + 1];
      const double rhs = phi * ((t ? weight[t] * level[t - 1] : 0.) +
                                (t + 1 < n ? weight[t + 1] * level[t + 1] : 0.));
      const double old = f(t, j), da = ik * A(t, j), prec = iv + pr * da * da;
      const double mean = (iv * mu + da * (rhs - pr * (level[t] - old * da))) / prec;
      f(t, j) = projected_cell(old, mean, prec, off(t, j) - z, Y(t, j), r, A(t, j));
      level[t] += (f(t, j) - old) * da;
    }
  }
  return f;
}

// Change rho at fixed standardized w innovations and fixed h.
// off = m + h - mean(w). The Jacobian cancels the AR normalizers.
// [[Rcpp::export(name = ".agls_arTransport")]]
List agls_arTransport(NumericMatrix F, NumericMatrix offset, NumericMatrix Y, double r,
                      double rho, double step, NumericMatrix A) {
  int n = F.nrow(), k = F.ncol();
  if (n < 1 || k < 1 || offset.nrow() != n || offset.ncol() != k || Y.nrow() != n ||
      Y.ncol() != k || A.nrow() != n || A.ncol() != k ||
      !(r > 0. && std::abs(rho) < .98 && step > 0. && std::isfinite(step)))
    stop("invalid AR transport inputs");
  double a = rho + R::rnorm(0, step);
  auto stay = [&]() { return List::create(_["f"] = F, _["rho"] = rho, _["move"] = 0); };
  if (std::abs(a) >= .98)
    return stay();
  NumericMatrix G(n, k);
  NumericVector delta(n);
  double ratio = std::sqrt((1 - a * a) / (1 - rho * rho)), v = 0;
  for (int i = 0; i < k; i++) {
    G(0, i) = F(0, i);
    for (int t = 1; t < n; t++) {
      G(t, i) = a * G(t - 1, i) + ratio * (F(t, i) - rho * F(t - 1, i));
      delta[t] += A(t, i) * (G(t, i) - F(t, i)) / k;
    }
  }
  for (int i = 0; i < k; i++)
    for (int t = 1; t < n; t++) {
      double d = A(t, i) * (G(t, i) - F(t, i)) - delta[t],
             mu = std::exp(offset(t, i) + A(t, i) * F(t, i));
      v += Y(t, i) * d - (std::isinf(r)
                              ? mu * std::expm1(d)
                              : (r + Y(t, i)) * std::log1p(mu / (r + mu) * std::expm1(d)));
    }
  if (!std::isfinite(v) || std::log(unif_rand()) >= v)
    return stay();
  return List::create(_["f"] = G, _["rho"] = a, _["move"] = 1);
}

// Terms in AR residual quadratic form, under graph precision.
// [[Rcpp::export(name = ".agls_forms")]]
NumericVector agls_forms(NumericMatrix f, NumericMatrix Q) {
  int n = f.nrow(), k = f.ncol();
  if (n < 1 || k < 1 || Q.nrow() != k || Q.ncol() != k)
    stop("invalid graph dimensions");
  double x0 = 0, x = 0, y = 0, z = 0;
  for (int j = 0; j < k; j++)
    for (int i = 0; i < k; i++)
      if (Q(i, j) != 0) {
        double q = Q(i, j);
        x0 += f(0, j) * q * f(0, i);
        for (int t = 1; t < n; t++) {
          x += f(t, j) * q * f(t, i);
          y += f(t, j) * q * f(t - 1, i);
          z += f(t - 1, j) * q * f(t - 1, i);
        }
      }
  return NumericVector::create(x0, x, y, z);
}
