// Adaptive GLS. Rolling one-step prediction with Poisson or negative binomial observations.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

using namespace Rcpp;

namespace {
template <class Fn> double level_slice(double cur, double width, Fn ll) {
  double ell = ll(cur) + std::log(unif_rand());
  if (!std::isfinite(ell) || !(width > 0. && std::isfinite(width)))
    stop("nonfinite slice");
  double lo = cur - width * unif_rand(), hi = lo + width;
  while (ll(lo) > ell)
    lo -= width;
  while (ll(hi) > ell)
    hi += width;
  for (int j = 0; j < 200; j++) {
    double x = R::runif(lo, hi);
    if (ll(x) >= ell)
      return x;
    if (x < cur)
      lo = x;
    else
      hi = x;
  }
  stop("unresolved conditional slice");
  return cur;
}
} // namespace

// A = D_t on each row is a signed loading, which can be zero.
// Q is the graph precision on the raw standardized z, not on A*z.
// row i of the forecast is issued before including observation i.
// [[Rcpp::export(name = ".agls_rollingLevel")]]
List agls_rollingLevel(NumericMatrix off, NumericMatrix Y, IntegerVector cut, NumericMatrix Q,
                       NumericMatrix noise, NumericVector initial, NumericMatrix A, double rho,
                       int sweeps, int window, double h0, NumericVector q,
                       NumericVector level_noise, double phi, NumericMatrix projected_var,
                       NumericMatrix H, double beta0, NumericVector W,
                       NumericVector beta_noise, double size) {
  if (!(size > 0.))
    stop("invalid observation size");
  const bool poisson = std::isinf(size);
  const double log_size = std::log(size);
  // Each conditional below keeps y * eta's varying part explicitly.
  // For the negative binomial, subtract (y + size) * log(1 + mu / size).
  auto penalty = [&](int t, int j, double eta) {
    if (poisson)
      return std::exp(eta);
    const double z = eta - log_size;
    return (size + Y(t, j)) * (std::max(0., z) + std::log1p(std::exp(-std::abs(z))));
  };
  int k = Y.ncol(), n = Y.nrow();
  const double v = 1 - rho * rho;
  if (off.nrow() != n || off.ncol() != k || cut.size() != n || noise.nrow() != n ||
      noise.ncol() != k || initial.size() != k || A.nrow() != n || A.ncol() != k ||
      Q.nrow() != k || Q.ncol() != k || level_noise.size() != n || H.nrow() != n ||
      H.ncol() != k || W.size() != n || beta_noise.size() != n || !std::isfinite(beta0) ||
      q.size() != n || projected_var.nrow() != n || projected_var.ncol() != k ||
      !std::isfinite(h0) ||
      !(n > 0 && k > 0 && v > 0 && sweeps > 0 && window > 0 && phi > -1 && phi <= 1))
    stop("invalid rolling inputs");
  NumericVector ph(n), pb(n), beta(n);
  for (int t = 0; t < n; t++) {
    if (!(std::isfinite(q[t]) && q[t] > 0))
      stop("common SD must be positive");
    if (!(std::isfinite(W[t]) && W[t] > 0 && std::isfinite(beta_noise[t])))
      stop("invalid factor noise");
    ph[t] = 1. / (q[t] * q[t]);
    pb[t] = 1. / W[t];
  }
  NumericMatrix z(n, k), mu(n, k), sim(n, k), mean(n, k), location(n, k);
  NumericVector h(n), avg(n), total(n);
  std::vector<std::vector<int>> nb(k);
  for (int j = 0; j < k; j++) {
    if (!(Q(j, j) > 0))
      stop("invalid precision");
    for (int b = 0; b < k; b++)
      if (j != b && Q(j, b) != 0)
        nb[j].push_back(b);
  }
  // A shift along u in the null space of P D_t refreshes an auxiliary
  // Gaussian coordinate. Scale u so its largest absolute value is 1.
  // If any A_j is zero, the corresponding basis vector is itself null.
  NumericMatrix u(n, k), Qu(n, k);
  NumericVector uQu(n), shiftmean(n);
  for (int t = 0; t < n; t++) {
    int pivot = 0;
    for (int j = 0; j < k; j++) {
      if (!std::isfinite(H(t, j)) || !std::isfinite(off(t, j)) || !std::isfinite(A(t, j)) ||
          !std::isfinite(projected_var(t, j)) || projected_var(t, j) < 0)
        stop("invalid loading or variance");
      if (std::abs(A(t, j)) < std::abs(A(t, pivot)))
        pivot = j;
    }
    const double small = std::abs(A(t, pivot));
    shiftmean[t] = small;
    for (int j = 0; j < k; j++)
      u(t, j) = small > 0 ? small / A(t, j) : double(j == pivot);
    for (int j = 0; j < k; j++) {
      double c = Q(j, j) * u(t, j);
      for (int b : nb[j])
        c += Q(j, b) * u(t, b);
      Qu(t, j) = c;
      uQu[t] += u(t, j) * c;
    }
    if (!(uQu[t] > 0))
      stop("invalid null direction");
  }
  std::vector<double> cond(k);
  int last = 0;
  auto get = [&](int t, int j) { return t < 0 ? initial[j] : z(t, j); };
  auto level = [&](int t) { return t < 0 ? h0 : h[t]; };
  auto factor = [&](int t) { return t < 0 ? beta0 : beta[t]; };
  auto baseline = [&](int t, int j) { return off(t, j) + H(t, j) * beta[t]; };
  for (int i = 0; i < n; i++) {
    if (cut[i] != i)
      stop("one-step predictions only");
    while (last < cut[i]) {
      beta[last] = factor(last - 1);
      h[last] = phi * level(last - 1);
      for (int j = 0; j < k; j++) {
        z(last, j) = rho * get(last - 1, j);
        avg[last] += A(last, j) * z(last, j) / k;
        total[last] += Y(last, j);
      }
      for (int l = 0; l < sweeps; l++)
        for (int t = std::max(0, last + 1 - window); t <= last; t++) {
          // Gaussian random-walk bridge plus the same count observations.
          // W[t] is fixed given earlier observations and the regression parameters.
          // Never condition on a state beyond the latest available response.
          const double left = pb[t], right = t == last ? 0. : pb[t + 1];
          const double bp = left + right;
          const double bm =
              (left * factor(t - 1) + (t == last ? 0. : right * beta[t + 1])) / bp;
          double by = 0., curvature = bp;
          for (int j = 0; j < k; j++) {
            by += H(t, j) * Y(t, j);
            curvature += H(t, j) * H(t, j) * Y(t, j);
          }
          auto factor_ll = [&](double x) {
            double a = by * x - .5 * bp * (x - bm) * (x - bm);
            for (int j = 0; j < k; j++)
              a -= penalty(t, j, off(t, j) + H(t, j) * x + h[t] + A(t, j) * z(t, j) - avg[t]);
            return a;
          };
          beta[t] = level_slice(beta[t], 3. / std::sqrt(curvature), factor_ll);
          double d = t == last ? 1. : 1 + rho * rho;
          // These bridge means depend only on adjacent times. Recompute
          // once per time sweep, while using live z(t, s) for every neighbor.
          for (int j = 0; j < k; j++)
            cond[j] = rho * (get(t - 1, j) + (t == last ? 0 : z(t + 1, j))) / d;
          double pt = ph[t], next = t == last ? 0. : ph[t + 1];
          const double prec = pt + phi * phi * next;
          double center =
              phi * (pt * level(t - 1) + (t == last ? 0. : next * h[t + 1])) / prec;
          auto ll = [&](double x) {
            double a = total[t] * x - .5 * prec * (x - center) * (x - center);
            for (int j = 0; j < k; j++)
              a -= penalty(t, j, x + baseline(t, j) + A(t, j) * z(t, j) - avg[t]);
            return a;
          };
          h[t] = level_slice(h[t], 3 / std::sqrt(prec + total[t]), ll);
          // Revisit h_t at fixed subsequent innovations for small q_{t+1}.
          if (phi * phi * next > pt) {
            const double innovation = h[t] - phi * level(t - 1);
            double p = pt;
            for (int s = last; s >= t; s--)
              p += std::pow(phi, 2 * (s - t)) * total[s];
            auto log_change = [&](double b) {
              double a = -.5 * pt * (innovation + b) * (innovation + b), delta = b;
              for (int s = t; s <= last; s++, delta *= phi) {
                a += total[s] * delta;
                for (int j = 0; j < k; j++)
                  a -= penalty(s, j,
                               baseline(s, j) + A(s, j) * z(s, j) - avg[s] + h[s] + delta);
              }
              return a;
            };
            double delta = level_slice(0., 3 / std::sqrt(p), log_change);
            for (int s = t; s <= last; s++, delta *= phi)
              h[s] += delta;
            center = phi * (pt * level(t - 1) + next * h[t + 1]) / prec;
          }
          // At fixed a=h-mean(A*z), changing z_j by delta also changes h
          // by A_j delta/k. Fold the two Gaussian conditionals into a scalar.
          const double a = h[t] - avg[t];
          for (int b = 0; b < k; b++) {
            int j = l % 2 ? b : k - b - 1;
            double c = cond[j];
            for (int s : nb[j])
              c -= Q(j, s) * (z(t, s) - cond[s]) / Q(j, j);
            double w = A(t, j), s = w / k, old = z(t, j), pw = Q(j, j) * d / v;
            double p = pw + prec * s * s;
            double m = old + (pw * (c - old) + prec * s * (center - h[t])) / p;
            auto density = [&](double x) {
              return -.5 * p * (x - m) * (x - m) + Y(t, j) * w * x -
                     penalty(t, j, baseline(t, j) + a + w * x);
            };
            z(t, j) = level_slice(old, 3 / std::sqrt(p + Y(t, j) * w * w), density);
            avg[t] += (z(t, j) - old) * s;
            h[t] = a + avg[t];
          }
          // At fixed h the null move changes no projected likelihood term.
          double score = 0;
          for (int j = 0; j < k; j++)
            score += Qu(t, j) * (z(t, j) - cond[j]);
          double delta = R::rnorm(-score / uQu[t], std::sqrt(v / (uQu[t] * d)));
          avg[t] += delta * shiftmean[t];
          for (int j = 0; j < k; j++)
            z(t, j) += delta * u(t, j);
        }
      last++;
    }
    // Always apply the target-date loading to the propagated raw state.
    double center = 0, noise_center = 0;
    for (int j = 0; j < k; j++) {
      center += A(i, j) * get(last - 1, j) / k;
      noise_center += A(i, j) * noise(i, j) / k;
    }
    for (int j = 0; j < k; j++) {
      // One factor innovation and one common innovation per forecast time.
      const double loading = H(i, j);
      double b = off(i, j) + loading * factor(last - 1) + phi * level(last - 1) +
                 rho * (A(i, j) * get(last - 1, j) - center);
      location(i, j) = b;
      mean(i, j) = std::exp(
          b + .5 * (q[i] * q[i] + projected_var(i, j) * v + loading * loading * W[i]));
      mu(i, j) = std::exp(b + std::sqrt(v) * (A(i, j) * noise(i, j) - noise_center) +
                          q[i] * level_noise[i] + loading * std::sqrt(W[i]) * beta_noise[i]);
      if (!std::isfinite(mu(i, j)) || !std::isfinite(mean(i, j)))
        stop("invalid predicted intensity");
      sim(i, j) = poisson ? R::rpois(mu(i, j)) : ::Rf_rnbinom_mu(size, mu(i, j));
    }
  }
  return List::create(_["rate"] = mu, _["draw"] = sim, _["mean"] = mean,
                      _["location"] = location);
}
