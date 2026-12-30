#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <exception>
#include <stdexcept>
#include <thread>
#include <vector>
using namespace Rcpp;

namespace {
// The calling thread takes the first partition. Only raw pointers and
// standard C++ functions are used by the workers. Each partition writes to
// its own output cells. All workers join before any R call or next stage.
template<typename F>
void partition(int tasks,int cores,F work) {
  Rcpp::checkUserInterrupt();
  const int count=std::min(tasks,cores);
  if(count<1) Rcpp::stop("No work or invalid thread count");
  std::vector<std::thread> pool;
  std::vector<std::exception_ptr> errors(count);
  const auto run = [&](int rank) {
    try {work(rank*tasks/count,(rank+1)*tasks/count);}
    catch(...) {errors[rank]=std::current_exception();}
  };
  try {
    for(int rank=1;rank<count;++rank)pool.emplace_back(run,rank);
    run(0);
  } catch(...) {
    for(auto& t:pool)t.join();
    throw;
  }
  for(auto& t:pool)t.join();
  for(const auto& e:errors)if(e)std::rethrow_exception(e);
  Rcpp::checkUserInterrupt();
}

// Both grids extend to ten standard deviations. The coarser grid is every
// second node on the finer grid. The common low-variance grid is reused.
struct Grid {
  int lim;
  double step;
  std::vector<double> density;
  explicit Grid(double sd) :
    lim(2*std::ceil(10*std::max(1.,sd)/.12)), step(10./lim), density(2*lim+1) {
    for(int l=-lim;l<=lim;++l) {
      const double z=l*step;
      density[l+lim]=step*0.39894228040143268*std::exp(-0.5*z*z);
    }
  }
};
inline double upper_tail(double x,double mean,double sd) {
  if(sd==0.)return mean>x?1.:0.;
  return 0.5*std::erfc((x-mean)/(std::sqrt(2.)*sd));
}
}

// Mutate only dedicated summary arrays. No posterior sample is held beyond
// this call. Observations and dimensions are checked in score_chunk().
// [[Rcpp::export]]
void add_probabilities(NumericVector a, NumericVector v, IntegerVector valid,
                       IntegerVector chain, int ncell, NumericMatrix fine,
                       NumericMatrix coarse, NumericMatrix means,
                       NumericVector maxima, NumericMatrix tail, int cores) {
  const int n=valid.size(), m=chain.size(), K=fine.ncol();
  const double split=std::log(K/2.);
  const double *location=a.begin(), *variance=v.begin();
  const int *cell=valid.begin(), *group=chain.begin();
  double *f=fine.begin(), *c=coarse.begin(), *mu=means.begin(),
         *peak=maxima.begin(), *cap=tail.begin();
  const Grid base(1.);
  partition(n,cores,[&](int first,int last) {
    std::vector<double> mass(K), check(K);
    for(int i=first;i<last;++i){
      std::fill(mass.begin(),mass.end(),0.);
      std::fill(check.begin(),check.end(),0.);
      for(int j=0;j<m;++j){
        const int idx=cell[i]-1+ncell*j;
        const double loc=location[idx], var=variance[idx], sd=std::sqrt(var);
        const double u=std::exp(loc+var/2);
        if(!std::isfinite(u))throw std::runtime_error("Nonfinite posterior forecast mean");
        mu[i+n*(group[j]-1)]+=u;
        peak[i]=std::max(peak[i],u);
        cap[i]+=upper_tail(split,loc,sd);
        cap[i+n]+=u*upper_tail(split,loc+var,sd);
        const auto integrate = [&](const Grid& g) {
          for(int l=-g.lim;l<=g.lim;++l){
            const double eta=loc+sd*(l*g.step);
            if(eta>std::log(600.))break;
            const double r=std::exp(eta);
            double p=g.density[l+g.lim]*std::exp(-r);
            const bool even=(l%2==0);
            mass[0]+=p;
            if(even)check[0]+=2*p;
            for(int k=1;k<K;++k){
              p*=r/k;
              mass[k]+=p;
              if(even)check[k]+=2*p;
              if(k>r && p<1e-21)break;
            }
          }
        };
        if(sd<=1.)integrate(base);
        else integrate(Grid(sd));
      }
      for(int k=0;k<K;++k){
        f[i+n*k]+=mass[k];
        c[i+n*k]+=check[k];
      }
    }
  });
}

// Per draw keep scalar subtotals only. Each site contributes to the same
// shuffle destination for every forecast month. Global permutations span
// all chains and are independent across sites and repeats.
// [[Rcpp::export]]
void add_group_totals(NumericVector y, LogicalMatrix ok, LogicalVector high,
                      IntegerVector source, IntegerVector destination,
                      NumericVector totals, int D, int repeats, int cores) {
  const int n=ok.nrow(), sites=ok.ncol(), m=source.size();
  const int *at=source.begin(), *dest=destination.begin(),
            *above=high.begin(), *valid=ok.begin();
  const double *values=y.begin();
  double *out=totals.begin();
  partition(repeats+1,cores,[&](int first,int last) {
    for(int r=first;r<last;++r) {
      for(int s=0;s<sites;++s) {
        const int start=(above[s]?r:r+repeats+1)*D;
        for(int i=0;i<m;++i) {
          const int slot = r==0 ? at[i] : dest[((r-1)*sites+s)*m+i];
          const int src=n*(i*sites+s), dst=n*(start+slot-1);
          for(int t=0;t<n;++t)if(valid[t+n*s])out[dst+t]+=values[src+t];
        }
      }
    }
  });
}
