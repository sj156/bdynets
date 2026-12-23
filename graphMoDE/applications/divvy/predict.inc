// Append to pilot.cpp via compile-prediction.R for a single translation unit.
// Adaptive Gauss-Hermite rule integrating Poisson(n exp(a)) against
// a Gaussian predictive distribution: mode/curvature centre the quadrature.
namespace {
struct Moments {double mean,var,logmass;};
Moments tilted(double m,double v,double s,int n,const NumericMatrix &gh) {
  double b=std::min(m+v*s, log((s+1/v)/n));
  for(int i=0;i<50;i++){
    double r=n*exp(b),step=(m-b+v*(s-r))/(1+v*r);
    b+=step;
    if(fabs(step)<1e-11)break;
    if(i==49)stop("Mode iteration failed");
  }
  double r=n*exp(b), sd=sqrt(v/(1+r*v));
  double norm0=0,sum=0,sum2=0;
  for(int j=0;j<gh.nrow();j++){
    double u=gh(j,0)*sd;
    double w=gh(j,1)*exp(-r*(expm1(u)-u-.5*u*u));
    norm0+=w;sum+=w*u;sum2+=w*u*u;
  }
  double mu=sum/norm0;
  double lp=log(norm0*sd/sqrt(v))+s*(b+log(double(n)))-r-.5*(b-m)*(b-m)/v-lgamma(1+s);
  return {b+mu,sum2/norm0-mu*mu,lp};
}
}
// [[Rcpp::export]]
NumericVector check_tilt(double m,double v,double s,int n,NumericMatrix gh){
  auto r=tilted(m,v,s,n,gh);
  return NumericVector::create(r.mean,r.var,r.logmass);
}
// [[Rcpp::export]]
List future_rates(NumericMatrix Y,int T,IntegerVector z,NumericVector d,NumericMatrix A,
                  double m0,NumericMatrix gh){
  int N=Y.nrow(),steps=Y.ncol()-H-T;
  if(steps<1||T<1||z.size()!=N||d.size()!=K||A.nrow()!=T||A.ncol()!=K||
     gh.ncol()!=2)stop("Invalid dimensions");
  NumericMatrix pred(N,steps),lps(N,steps),eta(K,steps),variance(K,steps);
  for(int j=0;j<K;j++){
    Series s(Y.ncol(),0.);
    std::vector<int> members;
    for(int i=0;i<N;i++){
      if(z[i]!=j+1)continue;
      members.push_back(i);
      for(int t=0;t<Y.ncol();t++)s[t]+=Y(i,t);
    }
    int n=members.size();if(!n)continue;
    Context cx(s,n,j+1,d[j]);
    Mat C={},W,P={};
    initial(C,cx.p);P=C;Vec state={};state[0]=m0;
    for(int b=cx.p;b<cx.q;b++)P[b][b]=.04;
    for(int t=0;t<cx.T;t++){
      Vec f={},qf={};
      design(f,cx.x,t,cx.p);
      // W_t ignores the current total, which updates C_t for t+1 only.
      guide(C,W,f,cx.p,cx.d,s[H+t]);
      for(int i=0;i<cx.p;i++)for(int b=0;b<cx.p;b++)P[i][b]+=W[i][b];
      for(int i=0;i<cx.q;i++)qf[i]=dot(P[i],f,cx.q);
      double mu=dot(state,f,cx.q),v=vxi+dot(qf,f,cx.q);
      if(!(v>0&&std::isfinite(v)))stop("Invalid predictive variance");
      double obsmean,obsvar;
      if(t<T){obsmean=A(t,j);obsvar=0;}
      else {
        int h=t-T;
        eta(j,h)=mu;variance(j,h)=v;
        double value=exp(mu+.5*v);
        for(int i:members){
          pred(i,h)=value;
          lps(i,h)=tilted(mu,v,Y(i,H+t),1,gh).logmass;
        }
        // Assimilate only AFTER prediction, via class-total likelihood.
        Moments r=tilted(mu,v,s[H+t],n,gh);obsmean=r.mean;obsvar=r.var;
      }
      for(int i=0;i<cx.q;i++){
        double ki=qf[i]/v;
        state[i]+=ki*(obsmean-mu);
        for(int b=0;b<=i;b++)P[i][b]=P[b][i]=P[i][b]+ki*(obsvar/v-1)*qf[b];
      }
    }
  }
  return List::create(_["pred"]=pred,_["logp"]=lps,_["mu"]=eta,_["v"]=variance);
}
// Discrete mixture quantiles. Recurrence for Poisson probabilities on the
// normal quadrature nodes. The adaptive rule above is retained for log scores.
 // [[Rcpp::export]]
NumericMatrix cdf_grid(NumericMatrix mu,NumericMatrix v,NumericMatrix gh,int max_y){
  int G=mu.size();
  NumericMatrix ans(G,max_y+1);
  for(int i=0;i<G;i++){
    double sd=sqrt(v[i]);
    for(int j=0;j<gh.nrow();j++){
      double lambda=exp(mu[i]+sd*gh(j,0));
      if(lambda>700)continue; // negligible mass up to y=180
      double p=exp(-lambda)*gh(j,1);
      ans(i,0)+=p;
      for(int y=1;y<=max_y;y++){
        p*=lambda/y;
        ans(i,y)+=p;
        if(p<1e-18 && y>lambda)break;
      }
    }
    for(int y=1;y<=max_y;y++)ans(i,y)+=ans(i,y-1);
  }
  return ans;
}
