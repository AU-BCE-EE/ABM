#include <Rcpp.h>
#include "ctm.h"

using namespace Rcpp;

// Cardinal temperature model, vectorized over microbial groups
// Only first element of tt is used
// [[Rcpp::export(rng = false)]]
NumericVector CTM_cpp(NumericVector tt, NumericVector top, NumericVector tmin,
                      NumericVector tmax, NumericVector yopt,
                      NumericVector T_tail = NumericVector::create(R_NegInf),
                      NumericVector tail_Q10 = NumericVector::create(3.0)) {
  int n = top.size();
  NumericVector y(n);

  for (int i = 0; i < n; i++) {
    y[i] = ctm_tail(tt[0], top[i], tmin[i], tmax[i], yopt[i],
                    T_tail[i % T_tail.size()], tail_Q10[i % tail_Q10.size()]);
  }

  return y;
}
