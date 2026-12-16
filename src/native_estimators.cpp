#include <Rcpp.h>
#include <algorithm>
#include <numeric>
#include <vector>
using namespace Rcpp;
// [[Rcpp::export]]
double ccg_cox_cpp(NumericVector time, LogicalVector event, NumericVector lp, NumericVector weight) {
  int n=time.size(); std::vector<int> order(n); std::iota(order.begin(),order.end(),0);
  std::sort(order.begin(),order.end(),[&](int a,int b){return time[a]>time[b];});
  double centre=std::accumulate(lp.begin(),lp.end(),0.0)/n;
  std::vector<double> x(n),w(n),t(n),dw(n,0); double swx=0;
  for(int j=0;j<n;j++){int i=order[j];x[j]=lp[i]-centre;w[j]=weight[i];t[j]=time[i];if(event[i])swx+=w[j]*x[j];}
  for(int j=0;j<n;){int k=j;double d=0;while(k<n&&t[k]==t[j]){if(event[order[k]])d+=w[k];k++;}dw[k-1]=d;j=k;}
  auto objective=[&](double b, double &score, double &info){
    double s0=0,s1=0,s2=0,ll=b*swx;score=swx;info=0;
    for(int j=0;j<n;j++){
      double e=w[j]*std::exp(std::max(-700.0,std::min(700.0,b*x[j])));
      s0+=e;s1+=e*x[j];s2+=e*x[j]*x[j];
      if(dw[j]>0){ll-=dw[j]*std::log(s0);score-=dw[j]*s1/s0;info+=dw[j]*(s2/s0-(s1/s0)*(s1/s0));}
    }return ll;
  };
  double b=1;
  for(int iter=0;iter<30;iter++){
    double u,I;double ll=objective(b,u,I);if(!std::isfinite(I)||I<=1e-10)return NA_REAL;
    double step=u/I;if(std::abs(step)<1e-8)return b+step;
    step=std::max(-3.0,std::min(3.0,step));double bn=b+step;
    for(int j=0;j<20;j++){double u1,I1;if(objective(bn,u1,I1)>=ll-1e-8)break;step/=2;bn=b+step;}
    b=bn;if(std::abs(b)>30)return NA_REAL;
  }return NA_REAL;
}
// [[Rcpp::export]]
double ccg_auc_cpp(NumericVector lp, LogicalVector event, NumericVector weight) {
  int n=lp.size();std::vector<int> order(n);std::iota(order.begin(),order.end(),0);
  std::sort(order.begin(),order.end(),[&](int a,int b){return lp[a]<lp[b];});
  double ctotal=0,ntotal=0,below=0,numerator=0;
  for(int j=0;j<n;){int k=j;double c=0,z=0;
    while(k<n&&lp[order[k]]==lp[order[j]]){int i=order[k];if(event[i])c+=weight[i];else z+=weight[i];k++;}
    numerator+=c*(below+.5*z);below+=z;ctotal+=c;ntotal+=z;j=k;
  }return numerator/(ctotal*ntotal);
}
// [[Rcpp::export]]
List ccg_draw_cpp(List strata, IntegerVector code, IntegerVector mh, LogicalVector event,
                  double fraction, bool bernoulli) {
  int n=event.size(),H=strata.size();std::vector<unsigned char> sub(n,0),sel(n,0);
  IntegerVector D(H),N0(H),d(H),n0(H);int dtot=0;
  for(int i=0;i<n;i++){if(event[i]){D[code[i]-1]++;dtot++;}else N0[code[i]-1]++;}
  for(int h=0;h<H;h++){
    IntegerVector ix=strata[h];std::vector<int> pool(ix.begin(),ix.end());int nh=pool.size();
    for(int j=0;j<mh[h];j++){int k=j+int(R::runif(0,1)*(nh-j));std::swap(pool[j],pool[k]);sub[pool[j]-1]=sel[pool[j]-1]=1;}
    std::vector<int> rest;for(int i:pool)if(event[i-1]&&!sub[i-1])rest.push_back(i-1);
    if(bernoulli){for(int i:rest)if(R::runif(0,1)<fraction)sel[i]=1;}
    else {int nr=rest.size(),keep=int(R::fround(fraction*nr,0));
      for(int j=0;j<keep;j++){int k=j+int(R::runif(0,1)*(nr-j));std::swap(rest[j],rest[k]);sel[rest[j]]=1;}}
  }
  std::vector<int> ii;for(int i=0;i<n;i++)if(sel[i]){ii.push_back(i+1);int h=code[i]-1;if(event[i])d[h]++;else n0[h]++;}
  bool usable=dtot>=2;int nd=0;for(int h=0;h<H;h++){nd+=d[h];if(d[h]<std::min(2,D[h])||n0[h]<std::min(2,N0[h]))usable=false;}
  usable=usable&&nd>=2;NumericVector weight(ii.size());
  for(unsigned j=0;j<ii.size();j++){int i=ii[j]-1,h=code[i]-1;weight[j]=event[i]?double(D[h])/std::max(1,d[h]):double(N0[h])/std::max(1,n0[h]);}
  return List::create(_["sel"]=wrap(ii),_["w"]=weight,_["dh"]=d,_["n0h"]=n0,_["mh"]=mh,
    _["n_measured"]=ii.size(),_["usable"]=usable);
}
