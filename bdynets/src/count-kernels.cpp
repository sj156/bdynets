// R adapters for the reusable count kernels. The model chooses the reference
// recursion, prior, RNG, clipping limits and regularization convention.
#include <Rcpp.h>
#include "../inst/include/bdynets/count_kernels.h"

namespace {
using mcmc_kernels::MatrixView;
MatrixView matrix_view(const Rcpp::NumericMatrix& x) {
    return {x.begin(), x.nrow(), x.ncol()};
}
MatrixView scalar_design(const Rcpp::NumericVector& x) {
    if (!x.hasAttribute("dim")) Rcpp::stop("Expected a rank-one design.");
    Rcpp::IntegerVector dim=x.attr("dim");
    if (dim.size()!=2 && !(dim.size()==3 && dim[2]==1))
        Rcpp::stop("Expected a rank-one design.");
    return {x.begin(),dim[0],dim[1]};
}
}

// [[Rcpp::export(name = ".count_nb_kernel", rng = false)]]
double count_nb_kernel(Rcpp::NumericVector y, Rcpp::NumericVector mu,
                       Rcpp::NumericVector tail, double size) {
    if (y.size()!=mu.size()) Rcpp::stop("Mismatched count and mean lengths.");
    return mcmc_kernels::nb_size_log_kernel(y.begin(),mu.begin(),y.size(),
                                            tail.begin(),tail.size(),size);
}

// [[Rcpp::export(name = ".count_newton_path", rng = false)]]
Rcpp::List count_newton_path(Rcpp::NumericMatrix y, Rcpp::NumericVector H,
        Rcpp::NumericMatrix offset, double discount, double m, double C,
        double limit, double tolerance, int iterations) {
    auto p=mcmc_kernels::poisson_newton_path(matrix_view(y),scalar_design(H),
        matrix_view(offset),discount,m,C,{limit,tolerance,iterations},
        [](){Rcpp::checkUserInterrupt();});
    return Rcpp::List::create(Rcpp::_["W"]=p.W,Rcpp::_["mean"]=p.filtered_mean,
                              Rcpp::_["variance"]=p.filtered_variance);
}

// BayesLogit manages R's RNG inside every call. Commit each adjacent normal
// draw separately, without an outer RNGScope, preserving the R stream.
// [[Rcpp::export(name = ".count_roll", rng = false)]]
Rcpp::NumericMatrix count_roll(Rcpp::NumericMatrix y, Rcpp::NumericVector H,
        Rcpp::NumericMatrix offset, std::vector<double> shape, std::vector<double> W,
        double beta, double lower, double upper, double innovation_jitter,
        Rcpp::Function rpg) {
    Rcpp::NumericMatrix output(y.nrow(),y.ncol());
    auto normal=[](){
        GetRNGstate();
        const double x=R::rnorm(0,1);
        PutRNGstate();
        return x;
    };
    auto pg=[&](const std::vector<double>& a, const std::vector<double>& z,
                std::vector<double>& omega) {
        Rcpp::NumericVector draws=rpg(y.ncol(),a,z);
        if (draws.size()!=y.ncol()) Rcpp::stop("Invalid PG draw length.");
        std::copy(draws.begin(),draws.end(),omega.begin());
    };
    mcmc_kernels::rolling_pg_scalar(matrix_view(y),scalar_design(H),matrix_view(offset),
        shape,W,beta,lower,upper,innovation_jitter,1e-10,normal,pg,output.begin(),
        [](){Rcpp::checkUserInterrupt();});
    return output;
}

// [[Rcpp::export(name = ".count_projection_gram", rng = false)]]
Rcpp::NumericMatrix count_projection_gram(Rcpp::NumericMatrix X, Rcpp::NumericMatrix B,
        Rcpp::NumericMatrix L, Rcpp::NumericMatrix beta, Rcpp::NumericMatrix Q,
        Rcpp::NumericMatrix gamma, std::vector<double> alpha, std::vector<double> sizes,
        std::string weight, double lower, double upper, double scale) {
    using mcmc_kernels::ProjectionWeight;
    ProjectionWeight mode;
    if (weight=="fisher") mode=ProjectionWeight::fisher;
    else if (weight=="intensity") mode=ProjectionWeight::intensity;
    else if (weight=="uniform" || weight=="equal") mode=ProjectionWeight::uniform;
    else Rcpp::stop("Unknown projection weight.");
    Rcpp::NumericMatrix G(X.ncol(),X.ncol());
    mcmc_kernels::projection_gram(matrix_view(X),matrix_view(B),matrix_view(L),
        matrix_view(beta),matrix_view(Q),matrix_view(gamma),alpha,sizes,mode,lower,upper,
        scale,G.begin(),[](){Rcpp::checkUserInterrupt();});
    return G;
}
