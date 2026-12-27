// SPDX-License-Identifier: MIT
// Count models with a scalar state. Column-major views and caller-owned RNGs.
#ifndef MCMC_KERNELS_COUNT_KERNELS_H
#define MCMC_KERNELS_COUNT_KERNELS_H

#include "scalar_state_space.h"

namespace mcmc_kernels {

// For integer counts, tail[j-1] counts observations strictly above j.
// Omit only terms constant in size. Cache the histogram for fixed y.
inline double nb_size_log_kernel(const double* y, const double* mu, std::size_t n,
                                 const double* tail, std::size_t bins, double size) {
    if (!n || !y || !mu || (bins && !tail) || !(size > 0) || !std::isfinite(size))
        throw std::invalid_argument("Invalid NB size or panel.");
    long double value = 0;
    for (std::size_t j=0; j<bins; ++j)
        value += tail[j]*std::log1p((j+1)/size);
    for (std::size_t i=0; i<n; ++i) {
        if (!(mu[i]>0) || !std::isfinite(mu[i]))
            throw std::invalid_argument("NB means must be positive and finite.");
        value -= (size+y[i])*std::log1p(mu[i]/size);
    }
    return static_cast<double>(value);
}

struct NewtonSettings {
    double limit, tolerance;
    int iterations;
};

// Discounted scalar Poisson path with a bounded predictor and backtracking.
// The state before t determines W[t]. The data at t only affect later W.
inline ReferencePath poisson_newton_path(MatrixView y, MatrixView h, MatrixView offset,
        double discount, double mean, double variance, NewtonSettings settings,
        const std::function<void()>& interrupt = {}) {
    detail::validate_view(y,"counts");
    detail::validate_same_shape(y,h,"loadings");
    detail::validate_same_shape(y,offset,"offset");
    if (!(discount>0 && discount<1 && variance>0 && settings.limit>0 &&
          settings.tolerance>0 && settings.iterations>0) || !std::isfinite(mean) ||
        !std::isfinite(variance) || !std::isfinite(settings.limit) ||
        !std::isfinite(settings.tolerance))
        throw std::invalid_argument("Invalid reference state or Newton controls.");
    ReferencePath path;
    path.W.resize(y.rows);
    path.filtered_mean.resize(y.rows);
    path.filtered_variance.resize(y.rows);
    for (int t=0; t<y.rows; ++t) {
        if ((t&255)==0 && interrupt) interrupt();
        path.W[t]=(1/discount-1)*variance;
        const double precision=1/(variance/discount);
        double b=mean;
        for (int iter=0; ; ++iter) {
            long double gradient=0, curvature=0, loss=0;
            for (int j=0; j<y.cols; ++j) {
                double x=h(t,j), eta=offset(t,j)+x*b;
                if (!std::isfinite(eta) || eta>settings.limit || !std::isfinite(y(t,j)))
                    throw std::runtime_error("Reference-filter linear predictor exceeded its numerical limit.");
                double mu=std::exp(std::max(eta,-settings.limit));
                gradient += x*(mu-y(t,j));
                curvature += (x*x)*mu;
                loss += mu-y(t,j)*eta;
            }
            double g=precision*(b-mean)+static_cast<double>(gradient);
            double H=precision+static_cast<double>(curvature);
            if (!std::isfinite(g) || !std::isfinite(H) || !(H>0))
                throw std::runtime_error("Invalid reference-filter curvature or gradient.");
            if (iter==settings.iterations || std::abs(g/H)<settings.tolerance) {
                if (iter==settings.iterations && std::abs(g)>1e-5)
                    throw std::runtime_error("Reference-filter Newton iteration did not converge.");
                variance=1/H;
                mean=b;
                break;
            }
            const auto penalty = [&](double v) { return .5*precision*((v-mean)*(v-mean)); };
            const double old=penalty(b)+static_cast<double>(loss);
            for (double step=1; ; step*=.5) {
                if (step < 0x1p-20)
                    throw std::runtime_error("Reference-filter Newton line search failed.");
                const double v=b-step*(g/H);
                long double trial=0;
                for (int j=0; j<y.cols; ++j) {
                    const double eta=offset(t,j)+h(t,j)*v;
                    if (eta>settings.limit) { trial=std::numeric_limits<double>::infinity(); break; }
                    trial += std::exp(std::max(eta,-settings.limit))-y(t,j)*eta;
                }
                const double candidate=penalty(v)+static_cast<double>(trial);
                if (std::isfinite(candidate) && candidate<=old+1e-10) { b=v; break; }
            }
        }
        path.filtered_mean[t]=mean;
        path.filtered_variance[t]=variance;
    }
    path.m=mean;
    path.C=variance;
    return path;
}

// Issue each intensity before drawing PG auxiliaries for that observation.
// pg(shape, tilt, out) supplies one positive precision per series. The
// working shape can be shared by a draw or vary with the observation history.
template<class Normal, class PG>
void rolling_pg_scalar(MatrixView y, MatrixView h, MatrixView offset,
        const std::vector<double>& shape, const std::vector<double>& W,
        double beta, double lower, double upper, double innovation_jitter,
        double precision_jitter, Normal normal, PG pg, double* output,
        const std::function<void()>& interrupt = {}) {
    detail::validate_view(y,"counts");
    detail::validate_same_shape(y,h,"loadings");
    detail::validate_same_shape(y,offset,"offset");
    if (!output || W.size()!=static_cast<std::size_t>(y.rows) ||
        (shape.size()!=1 && shape.size()!=W.size()) || !std::isfinite(beta) ||
        !(lower<upper && innovation_jitter>=0 && precision_jitter>=0))
        throw std::invalid_argument("Invalid scalar prediction inputs.");
    std::vector<double> a(y.cols), z(y.cols), omega(y.cols);
    for (int t=0; t<y.rows; ++t) {
        if ((t&255)==0 && interrupt) interrupt();
        const double r=shape.size()==1 ? shape[0] : shape[t];
        if (!std::isfinite(r) || !(r>0) || !std::isfinite(W[t]) || !(W[t]>0))
            throw std::invalid_argument("Expected positive finite size and innovation variance.");
        const double sd=std::sqrt(W[t]+innovation_jitter);
        const double issued=beta+sd*normal(), log_r=std::log(r);
        for (int j=0; j<y.cols; ++j) {
            const double eta=offset(t,j)+h(t,j)*issued;
            if (!std::isfinite(eta) || !std::isfinite(y(t,j)) || y(t,j)<0)
                throw std::runtime_error("Non-finite predictor or invalid count.");
            output[t+static_cast<std::size_t>(y.rows)*j]=std::exp(std::clamp(eta,lower,upper));
            a[j]=r+y(t,j);
            z[j]=eta-log_r;
        }
        pg(a,z,omega);
        if (omega.size()!=a.size()) throw std::runtime_error("Invalid PG draw length.");
        long double prec=0, rhs=0;
        for (int j=0; j<y.cols; ++j) {
            if (!std::isfinite(omega[j]) || omega[j]<0)
                throw std::runtime_error("Invalid PG draw.");
            const double w=std::max(omega[j],1e-10);
            const double ys=log_r+(y(t,j)-r)/(2*w);
            prec += h(t,j)*(h(t,j)*w);
            rhs += h(t,j)*(w*(ys-offset(t,j)));
        }
        const double inv=innovation_jitter==0 ? 1/W[t] : (1/sd)*(1/sd);
        const double prior=innovation_jitter==0 ? beta/W[t] : inv*beta;
        const double chol=detail::scalar_chol(inv+static_cast<double>(prec),precision_jitter,10);
        beta=((prior+static_cast<double>(rhs))/chol)/chol+normal()/chol;
    }
}

enum class ProjectionWeight { uniform, intensity, fisher };

// One target, arbitrary number of draws, time points and predictors.
// X and Q are time-major, all parameter matrices have one row per draw.
// Use every predictor in the weight, including those fixed in a projection.
inline void projection_gram(MatrixView X, MatrixView B, MatrixView L, MatrixView beta,
        MatrixView Q, MatrixView gamma, const std::vector<double>& alpha,
        const std::vector<double>& sizes, ProjectionWeight mode, double lower,
        double upper, double scale, double* G, const std::function<void()>& interrupt = {}) {
    detail::validate_view(X,"predictors");
    detail::validate_view(B,"coefficients");
    detail::validate_same_shape(B,L,"loadings");
    detail::validate_view(beta,"states");
    if (!G || X.cols!=B.cols || beta.rows!=B.rows || beta.cols!=X.rows ||
        Q.rows!=X.rows || Q.cols<0 || gamma.rows!=B.rows || gamma.cols!=Q.cols ||
        (Q.cols && (!Q.data || !gamma.data)) || alpha.size()!=static_cast<std::size_t>(B.rows) ||
        (!sizes.empty() && sizes.size()!=alpha.size()) ||
        !(lower<upper && scale>0 && std::isfinite(scale)))
        throw std::invalid_argument("Invalid projection inputs.");
    const std::size_t p=X.cols;
    std::fill_n(G,p*p,0.);
    std::vector<double> u(p);
    for (int s=0; s<B.rows; ++s) {
        if (interrupt) interrupt();
        if (!sizes.empty() && (!(sizes[s]>0) || !std::isfinite(sizes[s])))
            throw std::invalid_argument("Expected one positive finite size per draw.");
        for (int t=0; t<X.rows; ++t) {
            double eta=alpha[s];
            for (int j=0; j<Q.cols; ++j) eta+=Q(t,j)*gamma(s,j);
            const double b=beta(s,t);
            for (int j=0; j<X.cols; ++j) {
                u[j]=X(t,j)*(B(s,j)+L(s,j)*b);
                eta+=u[j];
            }
            if (!std::isfinite(eta)) throw std::runtime_error("Non-finite projection predictor.");
            double w=1;
            if (mode!=ProjectionWeight::uniform) {
                const double mu=std::exp(std::clamp(eta,lower,upper));
                w=mode==ProjectionWeight::fisher && !sizes.empty() ? mu/(1+mu/sizes[s]) : mu;
                w/=scale;
            }
            for (std::size_t j=0; j<p; ++j) {
                const double v=w*u[j];
                double* col=G+j*p;
                for (std::size_t i=0; i<=j; ++i) col[i]+=u[i]*v;
            }
        }
    }
    for (std::size_t j=0; j<p; ++j)
        for (std::size_t i=0; i<j; ++i) G[j+i*p]=G[i+j*p];
}

} // namespace mcmc_kernels
#endif
