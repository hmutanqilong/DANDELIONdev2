#include <Rcpp.h>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

// Positive root of c*x^2 + b*x = t, using a stable expression.
double root_pos(double t, double b, double c) {
  if (t <= 0) return 0;
  if (c == 0) return b == 0 ? R_PosInf : t / b;
  return 2 * t / (b + std::sqrt(b*b + 4*c*t));
}
double triangle_area(double t, double a, double b, double c) {
  double hi = std::min(1.0, root_pos(t, a, c));
  if (b == 0) return hi*hi/2;
  double lo = std::min(1.0, root_pos(t, a+b, c));
  double area = lo*lo/2;
  if (hi > lo)
    area += (hi-lo) * (t-a*(hi+lo)/2-c*(hi*hi+hi*lo+lo*lo)/3) / b;
  return area;
}
// [[Rcpp::export]]
NumericVector mdact_f00(NumericVector ts, double a, double b, double c) {
  NumericVector out(ts.size());
  for (int k=0; k<ts.size(); ++k) {
    double t=ts[k];
    if (t <= 0) out[k]=0;
    else if (t >= a+b+c) out[k]=1;
    else out[k]=triangle_area(t,a,b,c)+triangle_area(t,b,a,c);
  }
  return out;
}
// Average, over the empirical fixed-side P distribution, the probability
// a*U+b*V+c*max(U,V)^2 <= t, with U uniform and V fixed.
// Sorted values and prefix moments evaluate the linear region exactly;
// only the quadratic-root region requires a sum.
// [[Rcpp::export]]
NumericVector mdact_marginal(NumericVector ts, NumericVector input, double a, double b, double c) {
  std::vector<double> sorted=as<std::vector<double>>(input);
  std::sort(sorted.begin(),sorted.end());
  std::vector<double> v, count;
  for (double value : sorted) {
    if (v.empty() || value != v.back()) { v.push_back(value); count.push_back(1); }
    else count.back() += 1;
  }
  int m=v.size();
  std::vector<double> n(m+1,0), s1(m+1,0), s2(m+1,0);
  for(int i=0;i<m;++i) {
    n[i+1]=n[i]+count[i]; s1[i+1]=s1[i]+count[i]*v[i];
    s2[i+1]=s2[i]+count[i]*v[i]*v[i];
  }
  NumericVector out(ts.size());
  for(int k=0;k<ts.size();++k) {
    double t=ts[k];
    if(t<0) {out[k]=0; continue;}
    if(t>=a+b+c) {out[k]=1; continue;}
    if(c==0 && a==0) {
      int end=std::upper_bound(v.begin(),v.end(),t/b)-v.begin();
      out[k]=n[end]/sorted.size(); continue;
    }
    double diagonal=root_pos(t,a+b,c);
    int split=std::upper_bound(v.begin(),v.end(),diagonal)-v.begin();
    double total=0;
    for(int i=0;i<split;++i)
      total += count[i]*std::min(1.0,root_pos(t-b*v[i],a,c));
    if(a>0) {
      double last=root_pos(t,b,c);
      int end=std::upper_bound(v.begin(),v.end(),last)-v.begin();
      total += (t*(n[end]-n[split])-b*(s1[end]-s1[split])-c*(s2[end]-s2[split]))/a;
    }
    out[k]=std::max(0.0,std::min(1.0,total/sorted.size()));
  }
  return out;
}
