// Optional block factorization of the same Laplace map as the sparse R
// reference. One (T+1)-by-p path, no sampling and no global cache.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
using Mat = Eigen::MatrixXd;
using Vec = Eigen::VectorXd;
using Blocks = std::vector<Mat>;
using Vectors = std::vector<Vec>;


Mat upper(const Mat& precision) {
    Eigen::LLT<Mat> factor(precision);
    if (factor.info() != Eigen::Success) Rcpp::stop("Nonpositive path block.");
    return factor.matrixU();
}

// R is upper block bidiagonal. Its diagonal blocks are upper triangular.
Vectors solve_upper(const Blocks& R, const Blocks& U, Vectors rhs) {
    for (int t = static_cast<int>(U.size()); t >= 0; --t) {
        if (t < static_cast<int>(U.size())) rhs[t] -= U[t] * rhs[t+1];
        R[t].triangularView<Eigen::Upper>().solveInPlace(rhs[t]);
    }
    return rhs;
}

Rcpp::NumericVector pack(const Blocks& a, int p) {
    Rcpp::NumericVector out(static_cast<R_xlen_t>(p)*p*a.size());
    out.attr("dim") = Rcpp::IntegerVector::create(p,p,static_cast<int>(a.size()));
    for (size_t j=0; j<a.size(); ++j)
        std::copy(a[j].data(), a[j].data()+p*p, out.begin()+j*p*p);
    return out;
}
}

// [[Rcpp::export(rng=false)]]
Rcpp::List urban_transport_block(const Eigen::MatrixXd& F, const Eigen::VectorXd& S,
        int N, const Eigen::VectorXd& m0, const Eigen::MatrixXd& C0,
        Rcpp::NumericVector W, const Eigen::VectorXd& values, bool encode) {
    const int T=F.rows(), p=F.cols();
    Rcpp::IntegerVector dims = W.attr("dim");
    if (T<1 || p<2 || p>11 || N<0 || S.size()!=T || m0.size()!=p ||
        C0.rows()!=p || C0.cols()!=p || dims.size()!=3 || dims[0]!=p ||
        dims[1]!=p || dims[2]!=T || values.size()!=(T+1)*p ||
        !F.allFinite() || !S.allFinite() || !values.allFinite())
        Rcpp::stop("Invalid urban path dimensions or values.");
    // P[0] is the initial precision. Off-diagonal blocks of Q_g are -P[t].
    Blocks P(T+1), R(T+1), U(T);
    Vectors m(T+1,m0), gradient(T+1), z(T+1), f(T);
    Vec rate(T);
    double log_g=0, log_L=0, decrement=0;
    for (int t=0; t<=T; ++t) {
        Mat covariance = C0;
        if (t) {
            covariance = Eigen::Map<const Mat>(W.begin()+(t-1)*p*p,p,p);
            f[t-1] = F.row(t-1).transpose();
        }
        Mat root=upper(covariance);
        Mat inv=root.triangularView<Eigen::Upper>().solve(Mat::Identity(p,p));
        P[t]=inv*inv.transpose();
        log_g -= root.diagonal().array().log().sum();
    }
    int it=0;
    for (;; ++it) {
        for (auto& v: gradient) v.setZero(p);
        for (int t=0; t<=T; ++t) {
            Vec q = P[t]*(m[t]-(t ? m[t-1] : m0));
            gradient[t] -= q;
            if (t) {
                gradient[t-1] += q;
                rate[t-1] = N ? N*std::exp(f[t-1].dot(m[t])) : 0.;
                if (!std::isfinite(rate[t-1])) Rcpp::stop("Invalid working rate.");
                gradient[t] += (S[t-1]-rate[t-1])*f[t-1];
            }
        }
        decrement=0;
        for (int t=0; t<=T; ++t) {
            Mat block = P[t];
            if (t<T) block += P[t+1];
            if (t) {
                block.noalias() += rate[t-1]*f[t-1]*f[t-1].transpose();
                block.noalias() -= U[t-1].transpose()*U[t-1];
            }
            R[t] = upper(block);
            if (t<T) U[t] = R[t].transpose().triangularView<Eigen::Lower>().solve(-P[t+1]);
            z[t] = gradient[t];
            if (t) z[t].noalias() -= U[t-1].transpose()*z[t-1];
            R[t].transpose().triangularView<Eigen::Lower>().solveInPlace(z[t]);
            decrement += z[t].squaredNorm();
        }
        if (decrement<=1e-14) break;
        if (it==30 || !std::isfinite(decrement)) Rcpp::stop("Transport Newton iteration limit.");
        Vectors step=solve_upper(R,U,z);
        double linear=0, quad=0;
        Vec de(T);
        for (int t=0; t<=T; ++t) {
            Vec dx=step[t];
            if (t) {
                dx -= step[t-1];
                de[t-1]=f[t-1].dot(step[t]);
            }
            Vec v=P[t]*dx;
            linear += v.dot(m[t]-(t ? m[t-1] : m0));
            quad += v.dot(dx);
        }
        for (int j=0; ; ++j) {
            double h=std::ldexp(1.,-j);
            double gain = -h*(linear+.5*h*quad);
            for (int t=0; t<T; ++t)
                gain += S[t]*h*de[t]-rate[t]*std::expm1(h*de[t]);
            if (std::isfinite(gain) && gain >= 1e-4*h*decrement) {
                for (int t=0; t<=T; ++t) m[t] += h*step[t];
                break;
            }
            if (j==30) Rcpp::stop("Transport Newton line search failed.");
        }
    }
    Vectors v(T+1);
    Vec mu((T+1)*p), u(values);
    Mat theta(T+1,p);
    for (int t=0; t<=T; ++t) {
        log_L -= R[t].diagonal().array().log().sum();
        mu.segment(t*p,p)=m[t];
        v[t]=values.segment(t*p,p);
        if (encode) v[t]-=m[t];
    }
    if (!encode) v=solve_upper(R,U,v);
    for (int t=0; t<=T; ++t) {
        if (encode) {
            u.segment(t*p,p)=R[t]*v[t];
            if (t<T) u.segment(t*p,p).noalias() += U[t]*v[t+1];
            theta.row(t)=values.segment(t*p,p).transpose();
        } else theta.row(t)=(m[t]+v[t]).transpose();
        Vec e=theta.row(t).transpose();
        if (t) e-=theta.row(t-1).transpose();
        else e-=m0;
        log_g -= .5*e.dot(P[t]*e);
    }
    using Rcpp::Named;
    return Rcpp::List::create(Named("theta")=theta,Named("u")=u,Named("log_g")=log_g,
        Named("map")=Rcpp::List::create(Named("mu")=mu, Named("log_det_L")=log_L,
            Named("iterations")=it,Named("decrement")=std::sqrt(decrement),
            Named("diagonal")=pack(R,p), Named("super")=pack(U,p)));
}
