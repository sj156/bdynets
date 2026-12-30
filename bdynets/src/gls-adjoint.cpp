// Backward sensitivities for the Poisson discount reference.
// The precision P_t solves P_t = d P_{t-1} + sum H^2 exp(o+H m_t).
// The same P_t is the derivative of the scalar equation defining m_t.
#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// [[Rcpp::export(name = ".agls_ref_score")]]
List agls_ref_score(NumericMatrix y, NumericMatrix H, NumericMatrix offset,
                    NumericVector step2, double discount, NumericVector W,
                    NumericVector m, double C) {
  int n=y.nrow(), k=y.ncol();
  if(!n || !k || offset.nrow()!=n || offset.ncol()!=k || H.nrow()!=n ||
     H.ncol()!=k || step2.size()!=n || W.size()!=n || m.size()!=n ||
     !(discount>0. && discount<1. && C>0.)) stop("Invalid reference dimensions");
  NumericMatrix go(n,k), gh(n,k);
  double A=0., B=0., inv=1./discount-1., P=1./C;
  for(int t=n-1;t>=0;--t) {
    const double P0=inv/W[t], u=m[t], prev=t?m[t-1]:0.;
    for(int j=0;j<k;++j){
      const double h=H(t,j), rate=std::exp(offset(t,j)+h*u);
      go(t,j)=rate;
      A+=B*h*h*h*rate;
    }
    double factor=A/P;
    for(int j=0;j<k;++j){
      const double h=H(t,j), rate=go(t,j);
      go(t,j)=rate*h*(B*h-factor);
      gh(t,j)=u*go(t,j)+2.*h*rate*B-factor*(rate-y(t,j));
    }

    A=discount*P0*factor;
    B=discount*(B-factor*(u-prev)) + .5*(1.-step2[t]/W[t])/P0;
    P=P0;
  }
  return List::create(_["off"]=go,_["H"]=gh);
}
