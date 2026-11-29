// Build with the glmnet 5.2 glmnetpp headers and RcppEigen's Eigen headers.
// Inputs: rows of counts separated by whitespace (no header), from panel.rds.
// This executable only accelerates the official CRAN segment fit and DP.
#include <Eigen/Core>
#include <glmnetpp_bits/elnet_driver/poisson.hpp>
#include <glmnetpp_bits/elnet_point/internal/gaussian_naive.hpp>
#include <glmnetpp_bits/elnet_point/poisson_naive.hpp>
#include <glmnetpp_bits/elnet_point/internal/poisson_naive.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::VectorXi;

// Defaults in glmnet 5.2 src/internal.cpp. No trace or early stopping for
// the single user-supplied lambda, as in glmnet:::fishnet_exp.
struct Params {
    static constexpr double sml=1e-5, eps=1e-6, big=9.9e35, rsqmax=.999,
        pmin=1e-9, exmx=250, bnorm_thr=1e-10, epsnr=1e-6;
    static constexpr int mnlam=5, itrace=0, bnorm_mxit=100, mxitnr=25;
};

double segment_cost(const MatrixXd& counts, const MatrixXd& lags,
                    int start, int end, double lambda) {
    // One-based inclusive endpoints, first response is skipped within segment.
    const int n=end-start, m=counts.cols();
    const MatrixXd x=lags.middleRows(start-1,n);
    const MatrixXd y=counts.middleRows(start,n);
    const double scale=std::exp(.5), lam=lambda*std::sqrt(n+1);
    const VectorXd w=VectorXd::Ones(n), vp=VectorXd::Ones(m);
    const VectorXi jd=VectorXi::Zero(1);
    const VectorXd ulam=VectorXd::Constant(1,lam);
    MatrixXd bounds(2,m);
    bounds.row(0).setConstant(-Params::big);
    bounds.row(1).setConstant(Params::big);
    const VectorXd sd=((x.array().square().colwise().mean()
                       - x.colwise().mean().array().square()).max(0.).sqrt()).transpose();
    // KKT for the standardized no-intercept null model. A conservative
    // margin routes borderline cases through the official glmnet solver.
    const MatrixXd gradient=(x.transpose()*(y.array()/scale-1.0).matrix())/n;
    double loss=0;
    for(int target=0;target<m;++target) {
        bool use_solver=false;
        for(int j=0;j<m;++j) {
            if(sd(j)>0 && std::abs(gradient(j,target))>=lam*sd(j)*(1.-1e-11)) {
                use_solver=true; break;
            }
        }
        VectorXd eta=VectorXd::Constant(n,.5);
        if(use_solver) {
            MatrixXd xx=x, cl=bounds, ca=MatrixXd::Zero(m,1);
            VectorXd yy=y.col(target)/scale, offset=VectorXd::Zero(n);
            VectorXi ia=VectorXi::Zero(m), nin=VectorXi::Zero(1);
            VectorXd a0=VectorXd::Zero(1), dev=VectorXd::Zero(1), alm=VectorXd::Zero(1);
            int lmu=0, nlp=0, err=0; double nulldev=0;
            glmnetpp::ElnetDriver<glmnetpp::util::glm_type::poisson> driver;
            driver.fit(1.,xx,yy,offset,w,jd,vp,cl,m+1,m,1,1.,ulam,1e-7,true,
                       false,100000,lmu,a0,ca,ia,nin,nulldev,dev,alm,nlp,err,
                       [](int){},Params{});
            if(err!=0 || lmu!=1) throw std::runtime_error("glmnet Poisson fit failed");
            for(int k=0;k<nin(0);++k) eta.noalias()+=ca(k,0)*x.col(ia(k)-1);
        }
        loss+=(eta.array().exp()-y.col(target).array()*eta.array()).abs().sum();
    }
    return loss/m;
}

int main(int argc,char** argv) {
    if(argc!=8) {std::cerr<<"counts.txt work.csv M T train delta delta2\n"; return 2;}
    const int m=std::stoi(argv[3]),total=std::stoi(argv[4]),train=std::stoi(argv[5]);
    const int delta=std::stoi(argv[6]),delta2=std::stoi(argv[7]);
    MatrixXd y(total,m);
    std::ifstream in(argv[1]);
    for(int i=0;i<total;++i) for(int j=0;j<m;++j)
        if(!(in>>y(i,j))) throw std::runtime_error("incomplete count matrix");
    const MatrixXd x=y.array().min(6);
    const double gamma=.1, lambda=.03, inf=std::numeric_limits<double>::infinity();
    std::vector<double> best(total+1,inf);
    std::vector<int> pred(total+1,-1);
    best[0]=-gamma;
    std::ofstream out(argv[2]);
    out<<std::setprecision(17)<<"start,end,cost,predecessor,objective\n";
    auto begin=std::chrono::steady_clock::now();
    size_t segments=0;
    for(int e=1;e<=total;++e) {
        // Unreachable tails cannot be ancestors of either requested endpoint.
        if(e>total-(delta+2) && e!=train && e!=total) continue;
        for(int s=1;s<=e;++s) {
            if(!std::isfinite(best[s-1]) || e-s<=delta || e-s>=delta2) continue;
            double cost=segment_cost(y,x,s,e,lambda);
            ++segments;
            if(best[s-1]+gamma+cost<best[e]) {
                pred[e]=s-1; best[e]=best[s-1]+gamma+cost;
            }
            out<<s<<','<<e<<','<<cost<<','<<pred[e]<<','<<best[e]<<'\n';
        }
        if(e%25==0 || e==total) {
            out.flush();
            std::cerr<<"end="<<e<<" segments="<<segments<<" elapsed="
                <<std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count()<<"\n";
        }
    }
}
