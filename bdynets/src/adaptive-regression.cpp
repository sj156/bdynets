// Adaptive GLS. Reversible receiver blocks and pairwise global-local shrinkage proposals.
#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

using namespace Rcpp;

// A state-dependent Gaussian proposal for a full regression block.
// Work in prior-standardized coordinates, use the exact count target for MH.
namespace {
struct Metric {
  int p, n;
  std::vector<double> L, drift;
  double logdet, logpi;
  // Factor the stacked [I; sqrt(W) X diag(sd)] by adding one row
  // at a time with Givens rotations. This preserves the unit prior
  // curvature when forming X'WX would lose it to cancellation.
  // L stores the transpose of the upper triangular QR factor.
  void qr_metric(NumericMatrix x, const double *sd, const std::vector<double> &weight) {
    std::fill(L.begin(), L.end(), 0.);
    for (int j = 0; j < p; ++j) L[j * p + j] = 1.;
    std::vector<double> row(p);
    for (int t = 0; t < n; ++t) {
      const double scale = std::sqrt(weight[t]);
      for (int j = 0; j < p; ++j) row[j] = scale * x(t, j) * sd[j];
      for (int j = 0; j < p; ++j) {
        double &d = L[j * p + j];
        const double h = std::hypot(d, row[j]);
        const double cs = d / h, sn = row[j] / h;
        d = h;
        for (int l = j + 1; l < p; ++l) {
          const double old = L[l * p + j];
          L[l * p + j] = cs * old + sn * row[l];
          row[l] = cs * row[l] - sn * old;
        }
      }
    }
    for (int j = 0; j < p; ++j) {
      for (int l = 0; l < j; ++l) drift[j] -= L[j * p + l] * drift[l];
      drift[j] /= L[j * p + j];
      logdet += std::log(L[j * p + j]);
    }
  }

  Metric(NumericMatrix x, const double *y, const double *offset, const double *sd,
         const double *b, double r)
      : p(x.ncol()), n(x.nrow()), L(p * p), drift(p), logdet(0.), logpi(0.) {
    std::vector<double> a(p), weight(n);
    for (int j = 0; j < p; j++) {
      L[j * p + j] = 1.;
      drift[j] = -b[j] / sd[j];
      logpi -= .5 * drift[j] * drift[j];
    }
    const double *xx = x.begin();
    for (int t = 0; t < n; t++) {
      double eta = offset[t];
      for (int j = 0; j < p; j++) {
        double z = xx[t + static_cast<size_t>(n)*j];
        eta += z * b[j];
        a[j] = z * sd[j];
      }
      double u, w;
      if (std::isinf(r)) {
        w = std::exp(eta);
        u = y[t] - w;
        logpi += y[t] * eta - w;
      } else {
        double e = eta - std::log(r), se = std::exp(-std::abs(e)),
               f = e >= 0 ? 1. / (1. + se) : se / (1. + se);
        u = y[t] - (y[t] + r) * f;
        w = (r + y[t]) * se / ((1. + se) * (1. + se));
        logpi += y[t] * eta - (r + y[t]) * (std::max(0., e) + std::log1p(se));
      }
      // An overflowing trial rate has zero representable target density.
      // Reject it without attempting to construct its reverse metric.
      if (!std::isfinite(logpi)) return;
      weight[t] = w;
      for (int j = 0; j < p; j++) {
        drift[j] += a[j] * u;
        double v = a[j] * w;
        // Independent contiguous elements of the lower triangle.
        double * __restrict row = L.data() + j*p;
        for (int l = 0; l <= j; ++l) row[l] += v * a[l];
      }
    }
    // Choose the same deterministic factorization in both directions.
    // Use QR before the unit diagonal is rounded out of a large Gram matrix.
    for (int j = 0; j < p; ++j) {
      if (L[j * p + j] > 1.e10) {
        qr_metric(x, sd, weight);
        return;
      }
    }
    // Factor the negative Hessian as LL' and put L^{-1}g in drift.
    for (int j = 0; j < p; j++) {
      for (int l = 0; l <= j; l++) {
        double v = L[j * p + l];
        for (int i = 0; i < l; i++)
          v -= L[j * p + i] * L[l * p + i];
        if (l < j) {
          L[j * p + l] = v / L[l * p + l];
          drift[j] -= L[j * p + l] * drift[l];
        } else {
          if (!(v > 0))
            stop("non-positive proposal precision");
          L[j * p + j] = std::sqrt(v);
          logdet += .5 * std::log(v);
          drift[j] /= L[j * p + j];
        }
      }
    }
  }
};
} // namespace

// [[Rcpp::export(name = ".agls_regMoves")]]
List agls_regMoves(List X, NumericMatrix Y, NumericMatrix offset, NumericVector sd,
                   NumericVector B, double r, double step) {
  int n = Y.nrow(), k = Y.ncol(), base = 0, accepted = 0;
  if (n < 1 || k < 1 || X.size() != k || Y.nrow() != offset.nrow() || offset.ncol() != k ||
      sd.size() != B.size() || !(step > 0 && step <= 1 && r > 0))
    stop("bad block");
  for (double scale : sd)
    if (!(scale > 0. && std::isfinite(scale)))
      stop("invalid prior scale");
  NumericVector b = clone(B);
  double size = 1. - std::sqrt(1. - step * step);
  for (int i = 0; i < k; i++) {
    NumericMatrix x = X[i];
    int p = x.ncol();
    if (p < 1 || x.nrow() != n || base + p > B.size())
      stop("bad pack");
    Metric m(x, &Y[n * i], &offset[n * i], &sd[base], &B[base], r);
    if (!std::isfinite(m.logpi) || !std::isfinite(m.logdet))
      stop("nonfinite current regression state");
    std::vector<double> delta(p), proposal(p);
    double forward = m.logdet;
    for (int j = p - 1; j >= 0; j--) {
      double e = norm_rand(), v = size * m.drift[j] + step * e;
      forward -= .5 * e * e;
      for (int l = j + 1; l < p; l++)
        v -= m.L[l * p + j] * delta[l];
      delta[j] = v / m.L[j * p + j];
      proposal[j] = B[base + j] + sd[base + j] * delta[j];
    }
    Metric u(x, &Y[n * i], &offset[n * i], &sd[base], proposal.data(), r);
    if (!std::isfinite(u.logpi) || !std::isfinite(u.logdet)) {
      base += p;
      continue;
    }
    double reverse = u.logdet;
    for (int j = 0; j < p; j++) {
      double z = -size * u.drift[j];
      for (int l = j; l < p; l++)
        z -= u.L[l * p + j] * delta[l];
      reverse -= .5 * z * z / (step * step);
    }
    double ratio = u.logpi - m.logpi + reverse - forward;
    if (R_finite(ratio) && std::log(unif_rand()) < ratio) {
      for (int j = 0; j < p; j++)
        b[base + j] = proposal[j];
      accepted++;
    }
    base += p;
  }
  if (base != B.size())
    stop("unused coefficients");
  return List::create(_["b"] = b, _["acc"] = accepted / double(k));
}

// A single half-Cauchy scale per ordered predictor group.
// Conditional Poisson proposals updated jointly with the local scales.
// Rows of each design are dates, columns are packed by receiving site.

namespace {
using V = std::vector<double>;
constexpr double pi2 = 1.57079632679489661923;
constexpr int bins = 25;
inline double sq(double x) { return x * x; }
inline bool accept(double x) { return std::isfinite(x) && std::log(unif_rand()) < x; }
struct Group {
  int i = -1;
  std::vector<int> idx;
  double weight;
  double lprior(const V &b, double sd) const {
    double s = 0;
    for (int j : idx)
      s += sq(b[j] / sd);
    return -.5 * s - double(idx.size()) * std::log(sd);
  }
};
// The slab argument controls only the proposal grid. The target has an
// unrestricted half-Cauchy local scale, shared by the two coefficients.
struct Grid {
  std::array<double, bins + 1> raw{}, var{};
  explicit Grid(double slab) {
    for (int i = 1; i < bins; i++)
      raw[i] = slab * std::exp2(3. - .85 * (i - 1));
    var[0] = sq(slab);
    for (int i = 1; i < bins - 1; i++)
      var[i] = sq(std::sqrt(raw[i] * raw[i + 1]));
  }
};
// M=I+s^2 F. Factor LL'=M and compute L^{-1} s t. The angle
// guide clips only proposal weights. Its exact normalized density is
// used both ways, with the actual continuous s in the Gaussian part.
struct Guide {
  int p;
  V F, T, L, v, z;
  std::array<double, bins> w{};
  std::array<double, bins + 1> cut{};
  double logdet;
  // Non-owning views are valid until the next receiver update.
  const double *x0 = nullptr, *x1 = nullptr, *weight = nullptr;
  int rows = 0;
  explicit Guide(int k) : p(k), F(p * p), T(p), L(p * p), v(p), z(p) {}
  // Extremely large trial rates or local scales can destroy the +I
  // term in the 2-by-2 Gram matrix. Factor the stacked design instead.
  // This guide is evaluated identically for forward and reverse moves.
  double pair_qr(double s) {
    double d0 = 1., d1 = 1., off = 0.;
    for (int t = 0; t < rows; ++t) {
      double scale = s * std::sqrt(weight[t]);
      double a = scale * x0[t], b = scale * x1[t];
      double h = std::hypot(d0, a), cs = d0 / h, sn = a / h;
      d1 = std::hypot(d1, cs * b - sn * off);
      off = cs * off + sn * b;
      d0 = h;
    }
    L[0] = d0;
    L[2] = off;
    L[3] = d1;
    v[0] = s * T[0] / d0;
    v[1] = (s * T[1] - off * v[0]) / d1;
    logdet = std::log(d0) + std::log(d1);
    return .5 * (sq(v[0]) + sq(v[1])) - logdet;
  }
  double factor(double s) {
    if (s * s * std::max(F[0], F[3]) > 1.e10) return pair_qr(s);
    // Groups always contain two coefficients. Preserve operation order
    // and the QR fallback above, without a generic Cholesky loop per bin.
    if (p == 2) {
      const double s2 = s*s;
      const double d0 = 1. + s2*F[0];
      L[0] = std::sqrt(d0);
      L[2] = (s2*F[2]) / L[0];
      double d1 = 1. + s2*F[3];
      d1 -= L[2]*L[2];
      if (!(d1 > 0.) || !std::isfinite(d1)) stop("invalid group curvature");
      L[3] = std::sqrt(d1);
      v[0] = s*T[0] / L[0];
      v[1] = s*T[1];
      v[1] -= L[2]*v[0];
      v[1] /= L[3];
      logdet = std::log(L[0]) + std::log(L[3]);
      return .5 * (sq(v[0]) + sq(v[1])) - logdet;
    }
    logdet = 0.;
    double e = 0.;
    for (int i = 0; i < p; i++) {
      v[i] = s * T[i];
      for (int j = 0; j <= i; j++) {
        double a = (i == j) + s * s * F[i * p + j];
        for (int k = 0; k < j; k++)
          a -= L[i * p + k] * L[j * p + k];
        if (!std::isfinite(a))
          stop("nonfinite guide");
        if (i != j) {
          L[i * p + j] = a / L[j * p + j];
          v[i] -= L[i * p + j] * v[j];
        } else {
          if (!(a > 0))
            stop("invalid group curvature");
          L[i * p + i] = std::sqrt(a);
          logdet += std::log(L[i * p + i]);
          v[i] /= L[i * p + i];
          e += sq(v[i]);
        }
      }
    }
    return .5 * e - logdet;
  }
  void weights(const Grid &grid, double limit) {
    for (int i = 0; i < bins; i++) {
      double value = factor(std::sqrt(grid.var[i]));
      w[i] = std::exp(std::max(-10., std::min(limit, value)));
    }
  }
  // The forward and reverse guides use the same cut points. Only their
  // curvature weights change when the two coefficients move.
  void breaks(double a, const Grid &grid) {
    for (int j = 1; j < bins; j++)
      cut[j] = std::atan2(a, grid.raw[j]);
    cut[bins] = pi2;
  }
  // If inverse, map the input quantile into a local multiplier.
  double angle(double &lambda, double &prob, bool inverse) const {
    std::array<double, bins + 1> mass{};
    for (int j = 0; j < bins; j++) {
      mass[j + 1] = mass[j] + (cut[j + 1] - cut[j]) * w[j];
    }
    int j;
    if (inverse) {
      double r = prob * mass[bins];
      j = std::min(bins - 1,
                   int(std::upper_bound(mass.begin(), mass.end(), r) - mass.begin()) - 1);
      lambda = 1. / std::tan(cut[j] + (r - mass[j]) / w[j]);
    } else {
      double theta = std::atan2(1., lambda);
      j = std::min(bins - 1,
                   int(std::upper_bound(cut.begin(), cut.end(), theta) - cut.begin()) - 1);
      prob = (mass[j] + (theta - cut[j]) * w[j]) / mass[bins];
    }
    if (!(prob >= 0. && prob <= 1. && lambda > 0 && std::isfinite(lambda)))
      stop("invalid group angle");
    return std::log(w[j] / mass[bins]);
  }
  // Forward z=L' b/s-v. Inverse b=s(L')^{-1}(v+z).
  double normal(const Group &g, V &b, double s, bool inverse) {
    factor(s);
    double out = logdet - p * std::log(s);
    for (int i = p - 1; i >= 0; i--) {
      double t = 0.;
      for (int j = i + 1; j < p; j++)
        t += L[j * p + i] * b[g.idx[j]] / s;
      if (inverse)
        b[g.idx[i]] = s * (v[i] + z[i] - t) / L[i * p + i];
      else
        z[i] = L[i * p + i] * b[g.idx[i]] / s + t - v[i];
      out -= .5 * sq(z[i]);
    }
    return out;
  }
};
struct Data {
  int n, k, m;
  // Hold the shared lag design by reference. Copying the complete design
  // once per receiver would require 2 * n * k^2 additional doubles.
  std::vector<NumericMatrix> design;
  std::vector<const double *> x;
  V eta, mu, y, base, trial, trial_mu;
  std::vector<Group> groups;
  std::vector<std::vector<int>> by_target;
  Data(List X, NumericMatrix Y, NumericMatrix B, IntegerVector membership, NumericVector g,
       int count, int skip)
      : n(Y.nrow()), k(Y.ncol()), m(membership.size()), x(m), eta(Y.size()), mu(Y.size()),
        y(Y.begin(), Y.end()), base(B.begin(), B.end()), trial(n), trial_mu(n), groups(count),
        by_target(k) {
    if (n < 1 || k < 1 || m < 1 || count < 1 || X.size() != k || B.nrow() != n ||
        B.ncol() != k || g.size() != count)
      stop("inconsistent shapes");
    int j = 0;
    for (int i = 0; i < k; i++) {
      NumericMatrix A = X[i];
      if (A.nrow() != n || skip < 0 || skip >= A.ncol() || j + A.ncol() - skip > m)
        stop("wrong group design");
      design.push_back(A);
      for (int l = skip; l < A.ncol(); l++, j++) {
        x[j] = &A(0, l);
        if (membership[j] < 1 || membership[j] > count)
          stop("wrong group id");
        int e = membership[j] - 1;
        Group &gr = groups[e];
        if (gr.i != -1 && gr.i != i)
          stop("group crosses receivers");
        gr.i = i;
        gr.weight = g[e];
        gr.idx.push_back(j);
      }
    }
    if (j != m)
      stop("coefficient count mismatch");
    // Each physical lag term has two coefficients. The number of lag
    // terms and the set of admissible sources can differ by receiver.
    for (int g = 0; g < count; ++g) {
      if (groups[g].i < 0 || groups[g].idx.size() != 2)
        stop("invalid static/loading pair");
      by_target[groups[g].i].push_back(g);
    }
  }
  void reset(const V &b) {
    eta = base;
    for (auto &gr : groups)
      for (int j : gr.idx)
        for (int t = 0; t < n; t++)
          eta[gr.i * n + t] += x[j][t] * b[j];
    for (int t = 0; t < n * k; t++) {
      mu[t] = std::exp(eta[t]);
    }
  }
  void quadratic(Guide &q, const Group &gr, const V &b, bool proposed = false) const {
    // Each checked group holds exactly a static coefficient and a loading.
    // Keep the lower triangle and both scores in registers. Reuse the trial
    // intensities from the log ratio for reverse curvature and acceptance.
    const double *x0 = x[gr.idx[0]], *x1 = x[gr.idx[1]];
    const double *wt = proposed ? trial_mu.data() : mu.data() + gr.i * n;
    const double *response = y.data() + gr.i * n;
    q.x0 = x0;
    q.x1 = x1;
    q.weight = wt;
    q.rows = n;
    double t0 = 0., t1 = 0., f00 = 0., f10 = 0., f11 = 0.;
    for (int t = 0; t < n; t++) {
      const double u = response[t] - wt[t];
      t0 += x0[t] * u;
      t1 += x1[t] * u;
      f00 += x0[t] * wt[t] * x0[t];
      f10 += x1[t] * wt[t] * x0[t];
      f11 += x1[t] * wt[t] * x1[t];
    }
    q.F[0] = f00;
    q.F[2] = f10;
    q.F[3] = f11;
    q.T[0] = t0;
    q.T[1] = t1;
    for (int i = 0; i < q.p; i++)
      for (int j = 0; j < q.p; j++)
        q.T[i] += q.F[std::max(i, j) * q.p + std::min(i, j)] * b[gr.idx[j]];
  }
  double change(const Group &gr, const V &b, const V &prop) {
    double out = 0.;
    const int j0 = gr.idx[0], j1 = gr.idx[1];
    const double *x0 = x[j0], *x1 = x[j1];
    const double d0 = prop[j0] - b[j0], d1 = prop[j1] - b[j1];
    for (int t = 0; t < n; t++) {
      int h = gr.i * n + t;
      double delta = 0.;
      delta += x0[t] * d0;
      delta += x1[t] * d1;
      trial[t] = eta[h] + delta;
      trial_mu[t] = std::exp(trial[t]);
      out += y[h] * delta + mu[h] - trial_mu[t];
    }
    return out;
  }
  void commit(const Group &gr) {
    for (int t = 0; t < n; t++) {
      int h = gr.i * n + t;
      eta[h] = trial[t];
      mu[h] = trial_mu[t];
    }
  }
};
} // namespace

// A single Poisson MH transition per pair at fixed global weights.
// Random order independently within target makes each complete target sweep
// reversible. The R driver applies the omitted path density per block.
// [[Rcpp::export(name = ".agls_pairMove")]]
List agls_pairMove(List X, NumericMatrix Y, NumericMatrix base, IntegerVector membership,
                   NumericVector graph, double slab, List state, int skip = 0) {
  V b = as<V>(state["b"]), a = as<V>(state["lambda"]);
  int m = b.size(), G = a.size();
  if (m != membership.size() || G < 1 || m != 2. * G ||
      graph.size() != G || !(slab > 0. && std::isfinite(slab)))
    stop("bad pairs");
  for (int g = 0; g < G; ++g)
    if (!(graph[g] > 0. && a[g] > 0. && std::isfinite(graph[g]) && std::isfinite(a[g])))
      stop("invalid pair SD");
  Grid grid(slab);
  Data d(X, Y, base, membership, graph, G, skip);
  V bp(b);
  Guide q(2);
  d.reset(b);
  int local = 0;
  int k = Y.ncol();
  for (int i = 0; i < k; i++) {
    const int count = d.by_target[i].size();
    if (count == 0) continue;
    IntegerVector order = Rcpp::sample(count, count, false);
    for (int v = 0; v < count; v++) {
      int e = d.by_target[i][order[v] - 1];
      const Group &gr = d.groups[e];
      double raw = gr.weight;
      q.breaks(raw, grid);
      // Propose one angle and all coefficients. Recompute the reverse
      // Gaussian and angle guide at the proposed position.

      d.quadratic(q, gr, b);
      double angle = a[e], rank = unif_rand(), propq = 0., oldq = 0.;

      q.weights(grid, 22.);
      propq = q.angle(angle, rank, true);
      double sd = raw * angle, oldsd = raw * a[e];
      for (double &u : q.z)
        u = norm_rand();
      propq += q.normal(gr, bp, sd, true);
      double change = d.change(gr, b, bp);
      if (!std::isfinite(change))
        continue;
      d.quadratic(q, gr, bp, true);

      q.weights(grid, 22.);
      oldq = q.angle(a[e], rank, false);
      oldq += q.normal(gr, b, oldsd, false);
      if (accept(change + oldq - propq + gr.lprior(bp, sd) - gr.lprior(b, oldsd))) {
        for (int j : gr.idx)
          b[j] = bp[j];
        a[e] = angle;
        d.commit(gr);
        ++local;
      }
    }
  }
  return List::create(_["b"] = b, _["lambda"] = a, _["acc"] = double(local) / G);
}

// Build one design per target. Both pair sweeps can read the trailing
// columns of the joint regression matrix directly; no second design.
// [[Rcpp::export(name = ".agls_packed_design", rng = false)]]
List agls_packed_design(NumericMatrix X, List cols, NumericMatrix Q,
                         NumericVector scale, bool joint) {
  const int n = X.nrow(), k = cols.size(), p = joint ? Q.ncol() : 0;
  if (k < 1 || n < 1 || Q.nrow() != n || scale.size()!=n) stop("bad layout");
  List blocks(k);
  for (int i = 0; i < k; ++i) {
    IntegerVector ix = cols[i];
    const int m = ix.size();
    NumericMatrix Z = no_init_matrix(n, 1 + p + 2*m);
    std::fill_n(Z.begin(), n, 1.);
    if (p) std::copy_n(Q.begin(), p*n, Z.begin()+n);
    for (int j = 0; j < m; ++j) {
      if (ix[j]<1 || ix[j]>X.ncol()) stop("bad lag index");
      const double *src = X.begin() + static_cast<size_t>(ix[j]-1)*n;
      double *dst = Z.begin() + static_cast<size_t>(1+p+j)*n;
      std::copy_n(src,n,dst);
      double *dyn = dst + m*n;
      for (int t=0; t<n; ++t) dyn[t] = src[t]*scale[t];
    }
    blocks[i]=Z;
  }
  return blocks;
}
