// Fixed-design transition density for the authorized complete-score MH.
// Designs are supplied and never recomputed from candidate memberships.
// Covariance recursion is adapted from the existing urban scorer; no guide mean
// is needed because only covariance and observed sums determine W for fixed F.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace {
struct Trigamma {
    double value;
    double slope;
};

// Positive-argument recurrence followed by the Euler-Maclaurin expansion.
// At x >= 12 the first omitted term is below double-precision roundoff.
Trigamma trigamma_with_slope(double x) {
    double value = 0, slope = 0;
    while (x < 12) {
        double inv = 1 / x;
        value += inv * inv;
        slope -= 2 * inv * inv * inv;
        ++x;
    }
    const double u = 1 / x, z = u * u;
    const double coefficients[] = {1./6, -1./30, 1./42, -1./30,
                                   5./66, -691./2730, 7./6};
    double series = 0, deriv = 0;
    for (int j = 6; j >= 0; --j) {
        series = series * z + coefficients[j];
        deriv = deriv * z + (2*j + 3) * coefficients[j];
    }
    return {value + u + .5*z + u*z*series,
            slope - z*(1 + u + z*deriv)};
}

double inverse_trigamma(double v) {
    if (!(v > 0) || !std::isfinite(v)) throw std::runtime_error("Invalid predictor variance");
    double lo = std::max(1/v, 1/std::sqrt(v)), hi = 1/v + 1/std::sqrt(v);
    double x = std::min(hi,std::max(lo,1/v + .5));
    for (int j = 0; j < 40; ++j) {
        const auto at = trigamma_with_slope(x);
        const double residual = at.value - v;
        if (std::abs(residual) <= 5e-14*v) return x;
        if (residual > 0) lo = x; else hi = x;
        const double next = x - residual / at.slope;
        x = next > lo && next < hi ? next : (lo + hi)/2;
    }
    throw std::runtime_error("Inverse trigamma did not converge");
}

template<int P>
double score(const double *totals, int times, int n,
             const double *path, const double *design, double d, double c) {
    std::array<double,P*P> covariance{}, lower{};
    std::array<double,P> f{}, cf{}, innovation{};
    for (int j=0;j<P;++j) covariance[j*P+j] = j == 0 ? 1 : .5;
    double answer=0;
    for (int t=0;t<times;++t) {
        for (int j=0;j<P;++j) f[j]=design[j*times+t];
        double variance=0, logdet=0, quad=0;
        for (int i=0;i<P;++i) {
            cf[i]=0;
            for (int j=0;j<P;++j) cf[i]+=covariance[i*P+j]*f[j];
            variance+=f[i]*cf[i];
            double e=path[i*(times+1)+t+1]-path[i*(times+1)+t];
            for (int j=0;j<=i;++j) {
                double x=covariance[i*P+j];
                for (int k=0;k<j;++k) x-=lower[i*P+k]*lower[j*P+k];
                if (i==j) {
                    if (!(x>0)) throw std::runtime_error("Candidate covariance is not positive definite");
                    lower[i*P+i]=std::sqrt(x);
                    logdet+=std::log(x);
                } else {
                    lower[i*P+j]=x/lower[j*P+j];
                    e-=lower[i*P+j]*innovation[j];
                }
            }
            innovation[i]=e/lower[i*P+i];
            quad+=innovation[i]*innovation[i];
        }
        const double info=inverse_trigamma(variance);
        const double complement=(1-d)*(-std::expm1(-c*info));
        const double delta=1-complement;
        const double scale=complement/delta;
        if (!(scale>0 && delta>0 && delta<1)) throw std::runtime_error("Invalid innovation scale");
        const double count=totals[t];
        if (!(count>=0) || !std::isfinite(count) || (n==0 && count!=0))
            throw std::runtime_error("Invalid candidate count or empty group");
        answer -= .5*(logdet + P*std::log(scale) + quad/scale);
        const double v=variance/delta;
        const double vp=count>0 ? trigamma_with_slope(inverse_trigamma(v)+count).value : v;
        const double gain=(vp/v-1)/variance;
        for (int i=0;i<P;++i) for(int j=0;j<=i;++j) {
            double x=(covariance[i*P+j] + (cf[i]*gain)*cf[j])/delta;
            covariance[i*P+j]=covariance[j*P+i]=x;
        }
    }
    if (!std::isfinite(answer)) throw std::runtime_error("Invalid candidate log score");
    return answer;
}
}

extern "C" SEXP urban_fullscore_transition(SEXP sums, SEXP size, SEXP theta, SEXP design, SEXP discount, SEXP adjustment) {
    const int times=Rf_nrows(theta)-1, p=Rf_ncols(theta), n=Rf_asInteger(size);
    if (TYPEOF(sums)!=REALSXP || TYPEOF(theta)!=REALSXP || p<2 || p>11 ||
        times<1 || Rf_length(sums)!=times || n<0 || TYPEOF(design)!=REALSXP ||
        Rf_nrows(design)!=times || Rf_ncols(design)!=p) Rf_error("Invalid urban candidate dimensions");
    using Fn=double(*)(const double*,int,int,const double*,const double*,double,double);
    static const Fn evaluate[]={score<2>,score<3>,score<4>,score<5>,score<6>,
                                score<7>,score<8>,score<9>,score<10>,score<11>};
    try {
        return Rf_ScalarReal(evaluate[p-2](REAL(sums),times,n,REAL(theta),REAL(design),
                                           Rf_asReal(discount),Rf_asReal(adjustment)));
    } catch (const std::exception &e) {
        Rf_error("%s",e.what());
    }
    return R_NilValue;
}
