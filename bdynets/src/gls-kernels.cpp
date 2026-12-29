// GLS adapters for the shared, model-independent bdynets C++ header.
// [[Rcpp::plugins(cpp17)]]
#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#include <Rcpp.h>
#include <R_ext/Lapack.h>
#ifndef FCONE
#define FCONE
#endif
#include <algorithm>
#include <numeric>
#include "../inst/include/bdynets/scalar_state_space.h"
#include "../inst/include/bdynets/linalg.h"

namespace {
mcmc_kernels::MatrixView view(const Rcpp::NumericMatrix& x) {
    return {x.begin(), x.nrow(), x.ncol()};
}
mcmc_kernels::MatrixView factor_view(const Rcpp::NumericVector& H, int nt, int k) {
    if (!H.hasAttribute("dim"))
        Rcpp::stop("H must be a time-by-series-by-one numeric array.");
    const Rcpp::IntegerVector hd = H.attr("dim");
    if (hd.size() != 3 || hd[0] != nt || hd[1] != k || hd[2] != 1)
        Rcpp::stop("H must be a time-by-series-by-one numeric array.");
    return {H.begin(),nt,k};
}
}

// Preserve GLS 0.5.1's safeguarded Newton C reference implementation.
extern "C" SEXP gls_reference_path(SEXP Y, SEXP H, SEXP offset, SEXP discount,
                                   SEXP state, SEXP keep_mean);

// [[Rcpp::export(name = ".gls_reference", rng = false)]]
SEXP gls_reference_path_native(SEXP Y, SEXP H, SEXP offset, SEXP discount,
                               SEXP state, SEXP keep_mean) {
    return gls_reference_path(Y,H,offset,discount,state,keep_mean);
}

// [[Rcpp::export(name = ".gls_ffbs")]]
Rcpp::NumericMatrix gls_ffbs_rank1_cpp(Rcpp::NumericMatrix response,
    Rcpp::NumericVector H, Rcpp::NumericMatrix omega,
    Rcpp::Nullable<Rcpp::NumericVector> W = R_NilValue) {
    const int nt=response.nrow(), k=response.ncol();
    // GLS requires strictly positive PG precisions and finite observations.
    // The shared Gaussian kernel also permits zero-precision missing values.
    if (omega.nrow()!=nt || omega.ncol()!=k)
        Rcpp::stop("omega must have the same dimensions as response.");
    for (R_xlen_t j=0;j<response.size();++j)
        if (!std::isfinite(response[j]) || !std::isfinite(omega[j]) || omega[j]<=0)
            Rcpp::stop("response must be finite; omega must be finite and positive.");
    std::vector<double> q;
    if (W.isNull()) q.assign(nt,1);
    else q=Rcpp::as<std::vector<double>>(Rcpp::NumericVector(W));
    const auto out = mcmc_kernels::ffbs_scalar(view(response),
        factor_view(H,nt,k), view(omega), q, std::vector<double>(nt,1),
        0, 1, 1e-10, 10, [](){ return R::rnorm(0,1); },
        [](){ Rcpp::checkUserInterrupt(); });
    Rcpp::NumericMatrix draw(nt,1);
    std::copy(out.state.begin(),out.state.end(),draw.begin());
    draw.attr("initial")=Rcpp::NumericVector::create(out.initial);
    return draw;
}

// [[Rcpp::export(name = ".gls_multiply", rng = false)]]
Rcpp::NumericMatrix gls_pair_product_cpp(const Rcpp::NumericMatrix& X,
    const Rcpp::IntegerVector& source, const Rcpp::IntegerVector& target,
    const Rcpp::NumericVector& value, int k) {
    const int nt = X.nrow();
    const R_xlen_t count = source.size();
    if (k < 1 || X.ncol() < 1 || target.size() != count || value.size() != count)
        Rcpp::stop("Pair coefficients must match the sources, targets, and columns of X.");

    bool ordered = true;
    for (R_xlen_t i = 0; i < count; ++i) {
        if (i && (target[i] < target[i-1] ||
            (target[i] == target[i-1] && source[i] < source[i-1]))) ordered = false;
        if (source[i] < 1 || source[i] > X.ncol() || target[i] < 1 || target[i] > k)
            Rcpp::stop("Pair source and target indices must be within the predictor and response dimensions.");
    }
    // Match the dense coefficient matrix's source order and combine repeated
    // entries before multiplication. Stable sorting preserves their sum order.
    // Matched multi-lag designs are already ordered. Never reorder them
    // on every predictor refresh. Keep the stable fallback for general inputs.
    std::vector<R_xlen_t> order;
    if (!ordered) {
        order.resize(count);
        std::iota(order.begin(), order.end(), R_xlen_t{0});
        std::stable_sort(order.begin(), order.end(), [&](R_xlen_t a, R_xlen_t b) {
            if (target[a] != target[b]) return target[a] < target[b];
            return source[a] < source[b];
        });
    }
    auto index = [&](R_xlen_t i) {return ordered ? i : order[i];};
    Rcpp::NumericMatrix product(nt, k);
    for (R_xlen_t i = 0; i < count;) {
        const R_xlen_t row = index(i++);
        const int from = source[row] - 1;
        const int to = target[row] - 1;
        double coefficient = value[row];
        while (i < count && source[index(i)] - 1 == from && target[index(i)] - 1 == to)
            coefficient += value[index(i++)];
        const double* input = X.begin() + static_cast<R_xlen_t>(nt) * from;
        double* output = product.begin() + static_cast<R_xlen_t>(nt) * to;
        for (int t = 0; t < nt; ++t) output[t] += input[t] * coefficient;
        if (i % 512 == 0) Rcpp::checkUserInterrupt();
    }
    return product;
}

// Warm-started nonnegative coordinate descent for the joint DSS path.
// [[Rcpp::export(name = ".gls_nnlasso")]]
Rcpp::NumericMatrix gls_nnlasso_path_cpp(Rcpp::NumericMatrix gram,
        Rcpp::NumericVector linear, Rcpp::NumericVector penalties,
        double tolerance, int max_iterations, bool relative) {
    const int p = linear.size();
    if (gram.nrow() != p || gram.ncol() != p)
        Rcpp::stop("Gram matrix dimensions must match the linear term.");
    Rcpp::NumericVector d(p);
    Rcpp::NumericMatrix path(p, penalties.size());
    for (int l = 0; l < penalties.size(); ++l) {
        for (int iter = 0; iter < max_iterations; ++iter) {
            double change = 0, scale = 1;
            for (int j = 0; j < p; ++j) {
                const double old = d[j];
                long double dot = 0;
                for (int i = 0; i < p; ++i)
                    dot += gram(j, i) * d[i];
                const double partial = static_cast<double>(dot) - gram(j, j) * old;
                d[j] = std::max(0.0, (linear[j] - partial - penalties[l] / 2)
                                      / std::max(gram(j, j), 1e-12));
                change = std::max(change, std::abs(d[j] - old));
                if (relative) scale = std::max(scale, 1 + std::abs(old));
            }
            if (change < tolerance * scale) break;
        }
        std::copy(d.begin(), d.end(), path.begin() + l * p);
    }
    return path;
}

// Independent partial sums let the compiler vectorize within one thread.
// [[Rcpp::export(name = ".gram", rng = false)]]
Rcpp::NumericMatrix gls_serial_gram_cpp(Rcpp::NumericMatrix design) {
    const int n = design.nrow(), p = design.ncol();
    Rcpp::NumericMatrix gram = Rcpp::no_init(p, p);
    if (n) mcmc_kernels::gram(design.begin(), n, p, gram.begin());
    else std::fill(gram.begin(), gram.end(), 0.0);
    return gram;
}

// Rebuild the Gram matrix on jitter retries, since
// DPOTRF overwrites its input even when the factorization fails.
// [[Rcpp::export(name = ".gls_solve")]]
Rcpp::NumericMatrix gls_weighted_solve_cpp(const Rcpp::NumericMatrix& Z,
    const Rcpp::NumericVector& weights, const Rcpp::NumericVector& prior,
    const Rcpp::NumericVector& rhs) {
    const int n = Z.nrow(), p = Z.ncol();
    if (n < 1 || p < 1 || weights.size() != n || prior.size() != p || rhs.size() != p)
        Rcpp::stop("Incompatible weighted solve dimensions.");
    std::vector<double> root(n);
    for (int i = 0; i < n; ++i) root[i] = std::sqrt(weights[i]);
    Rcpp::NumericMatrix weighted = Rcpp::no_init(n,p);
    for (R_xlen_t j = 0; j < p; ++j)
        for (int i = 0; i < n; ++i)
            weighted[j*n+i] = Z[j*n+i] * root[i];
    Rcpp::NumericMatrix factor;
    int info = 0;
    double jitter = 1e-10;
    for (int attempt = 0; attempt < 10; ++attempt, jitter *= 10) {
#ifdef BDYNETS_BENCHMARK_DSYRK
        // Benchmark only. DPOTRF reads just the upper triangle.
        factor = Rcpp::no_init(p, p);
        const double alpha = 1, beta = 0;
        F77_CALL(dsyrk)("U", "T", &p, &n, &alpha, weighted.begin(), &n,
                        &beta, factor.begin(), &p FCONE FCONE);
#else
        factor = gls_serial_gram_cpp(weighted);
#endif
        for (int j = 0; j < p; ++j)
            factor(j,j) = (factor(j,j) + prior[j]) + jitter;
        F77_CALL(dpotrf)("U", &p, factor.begin(), &p, &info FCONE);
        if (!info) break;
    }
    if (info) Rcpp::stop("Cholesky factorization failed.");
    Rcpp::NumericMatrix result(p,2);
    std::copy(rhs.begin(), rhs.end(), result.begin());
    for (int j = 0; j < p; ++j) result(j,1) = R::rnorm(0,1);
    const int one = 1;
    const double scale = 1;
    auto solve = [&](const char* trans, double* b) {
        F77_CALL(dtrsm)("L","U",trans,"N",&p,&one,&scale,factor.begin(),&p,b,&p
                         FCONE FCONE FCONE FCONE);
    };
    solve("T",result.begin());
    solve("N",result.begin());
    solve("N",result.begin()+p);
    return result;
}

// Keep the separate rounding of products in the R state recursions, even
// on CPUs where the compiler would fuse a multiply and add by default.
namespace {
inline double rounded_product(double a, double b) {
    volatile double product = a * b;
    return product;
}
}

// The PG projection is common across discounts. Traverse each candidate
// path in column order and retain the filtering moments for backward draws.
// [[Rcpp::export(name = ".gls_filter", rng = false)]]
Rcpp::List gls_discount_filter_cpp(const Rcpp::NumericVector& h,
    const Rcpp::NumericVector& z, const Rcpp::NumericMatrix& W) {
    const int nt = W.nrow(), ng = W.ncol();
    if (nt < 1 || ng < 1 || h.size() != nt || z.size() != nt)
        Rcpp::stop("Incompatible discount filter dimensions.");
    Rcpp::NumericMatrix mean = Rcpp::no_init(nt, ng);
    Rcpp::NumericMatrix variance = Rcpp::no_init(nt, ng);
    Rcpp::NumericVector likelihood(ng);
    for (int j = 0; j < ng; ++j) {
        double m = 0, C = 1, ll = 0;
        for (int t = 0; t < nt; ++t) {
            const double predicted = C + W(t,j);
            const double information = rounded_product(h[t] * h[t], predicted);
            const double innovation = z[t] - rounded_product(h[t], m);
            ll -= rounded_product(0.5, std::log1p(information) +
                                  innovation * innovation / (1 + information));
            C = predicted / (1 + information);
            m += rounded_product(C * h[t], innovation);
            mean(t,j) = m;
            variance(t,j) = C;
        }
        likelihood[j] = ll;
    }
    return Rcpp::List::create(Rcpp::_["log_likelihood"] = likelihood,
        Rcpp::_["mean"] = mean, Rcpp::_["variance"] = variance);
}

// [[Rcpp::export(name = ".gls_backward", rng = false)]]
Rcpp::NumericVector gls_discount_backward_cpp(const Rcpp::NumericVector& mean,
    const Rcpp::NumericVector& gain, const Rcpp::NumericVector& sd,
    const Rcpp::NumericVector& noise, double last) {
    const R_xlen_t nt = gain.size();
    if (nt < 1 || mean.size() != nt+1 || sd.size() != nt || noise.size() != nt+1)
        Rcpp::stop("Incompatible backward sampling dimensions.");
    Rcpp::NumericVector state(nt+1);
    state[nt] = last;
    for (R_xlen_t t = nt; t-- > 0;)
        state[t] = mean[t] + rounded_product(gain[t], state[t+1] - mean[t]) +
                   rounded_product(sd[t], noise[t]);
    return state;
}
