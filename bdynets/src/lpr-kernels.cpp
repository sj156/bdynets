// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include <R_ext/Random.h>
#include <numeric>
#include "../inst/include/bdynets/network.h"
#include "../inst/include/bdynets/likelihood.h"

namespace {
using namespace Rcpp;
using Vec = std::vector<double>;

// Match sample.int(n) without replacement, including the last draw.
// The endpoint permutation is generated only after the position updates.
void permutation(std::vector<int>& order) {
    const int n = order.size();
    std::vector<int> pool(n);
    std::iota(pool.begin(), pool.end(), 0);
    for (int i = 0; i < n; ++i) {
        const int j = static_cast<int>(R_unif_index(n-i));
        order[i] = pool[j];
        pool[j] = pool[n-i-1];
    }
}

double prior_cost(double old, double delta, double sd) {
    const double proposed = old + delta;
    return (proposed*proposed - old*old)/(2*sd*sd);
}
}

// R owns adaptation, retention and checkpoints. Reconstruct the cache at
// each sweep boundary so that splitting a chain never changes rounding.
// [[Rcpp::export(name = ".lpr_sweep")]]
Rcpp::List lpr_sweep(const Rcpp::List& state, const Rcpp::IntegerMatrix& edges,
    const Rcpp::NumericVector& y, const Rcpp::NumericVector& offset, bool poisson,
    const Rcpp::NumericVector& steps, double radius, double sd_b, double sd_mu) {
    using namespace Rcpp;
    NumericMatrix raw = clone(as<NumericMatrix>(state["raw"]));
    NumericVector b = clone(as<NumericVector>(state["b"]));
    double mu = as<double>(state["mu"]);
    const int n = raw.nrow(), d = raw.ncol(), m = edges.nrow();
    if (n < 2 || d < 1 || m < 1 || edges.ncol()!=2 || b.size()!=n ||
        y.size()!=m || offset.size()!=m || steps.size()!=3)
        stop("Invalid LPR sweep dimensions.");
    Vec z(raw.size()), eta(m), candidate(m), delta(d), projection(n);
    std::vector<int> from(m), to(m), order(n);
    NumericVector accepted(3);
    const double inv_n = 1.0/n;
    for (int h = 0; h < d; ++h) {
        const R_xlen_t col = R_xlen_t(h)*n;
        const double mean = std::accumulate(raw.begin()+col,raw.begin()+col+n,0.0L)/n;
        for (int i = 0; i < n; ++i) z[col+i] = raw[col+i]-mean;
    }
    const double bmean = std::accumulate(b.begin(),b.end(),0.0L)/n;
    auto term = [&](int e, double predictor) {
        const double x = predictor + offset[e];
        return poisson ? mcmc_kernels::poisson_term(y[e], x) :
                         mcmc_kernels::bernoulli_term(y[e], x);
    };
    long double ll = 0;
    for (int e = 0; e < m; ++e) {
        if (edges(e,0)<1 || edges(e,0)>n || edges(e,1)<1 || edges(e,1)>n ||
            edges(e,0)==edges(e,1)) stop("Invalid LPR edge.");
        const int i = from[e] = edges(e,0)-1;
        const int j = to[e] = edges(e,1)-1;
        eta[e] = mu + (b[i]-bmean) + (b[j]-bmean) +
                 mcmc_kernels::edge_inner(z.data(),n,d,i,j);
        ll += term(e,eta[e]);
    }
    if (!std::isfinite(ll)) stop("Nonfinite initial LPR likelihood.");
    // Centering changes every observed edge. Write the proposed predictor
    // and its score together, swapping buffers only on acceptance.
    auto accept = [&](auto change, double cost) {
        long double proposed = 0;
        for (int e = 0; e < m; ++e) {
            candidate[e] = eta[e] + change(from[e],to[e]);
            proposed += term(e,candidate[e]);
        }
        if (std::log(R::runif(0,1)) >= proposed - ll - cost) return false;
        if (!std::isfinite(proposed) || !std::isfinite(cost))
            stop("Nonfinite LPR proposal.");
        eta.swap(candidate);
        ll = proposed;
        return true;
    };
    permutation(order);
    for (int k : order) {
        double norm2 = 0, proposed2 = 0;
        for (int h = 0; h < d; ++h) {
            delta[h] = R::rnorm(0,steps[0]);
            norm2 += delta[h]*delta[h];
            const double x = raw(k,h)+delta[h];
            proposed2 += x*x;
        }
        if (proposed2 > radius*radius) continue;
        std::fill(projection.begin(),projection.end(),0);
        for (int h = 0; h < d; ++h)
            for (int i = 0; i < n; ++i) projection[i] += z[R_xlen_t(h)*n+i]*delta[h];
        if (accept([&](int i, int j) {
            return mcmc_kernels::edge_change((i==k)-inv_n,(j==k)-inv_n,
                                            projection[i],projection[j],norm2);
        },0)) {
            for (int h = 0; h < d; ++h) {
                raw(k,h) += delta[h];
                for (int i = 0; i < n; ++i)
                    z[R_xlen_t(h)*n+i] += ((i==k)-inv_n)*delta[h];
            }
            ++accepted[0];
        }
    }
    permutation(order);
    for (int k : order) {
        const double step = R::rnorm(0,steps[1]);
        if (accept([&](int i, int j) {return step*((i==k)+(j==k)-2*inv_n);},
                   prior_cost(b[k],step,sd_b))) {
            b[k] += step;
            ++accepted[1];
        }
    }
    const double step = R::rnorm(0,steps[2]);
    if (accept([&](int,int) {return step;},prior_cost(mu,step,sd_mu))) {
        mu += step;
        ++accepted[2];
    }
    return List::create(_["state"]=List::create(_["raw"]=raw,_["b"]=b,_["mu"]=mu),
                        _["accepted"]=accepted,_["eta"]=wrap(eta),_["ll"]=double(ll));
}
