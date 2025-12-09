#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix gibbsC(int N, int thin) {
  NumericMatrix mat(N, 2);
  double x = 0.5;
  double y1 = 125.0;
  double y2 = 18.0;
  double y3 = 20.0;
  double y4 = 34.0;
  double shape2 = y2 + y3 + 1.0;
  for(int i = 0; i < N; i++) {
    for(int j = 0; j < thin; j++) {
      double p_binom = x / (2.0 + x);
      double z = R::rbinom(y1, p_binom);
      double shape1 = z + y4 + 1.0;
      x = R::rbeta(shape1, shape2);
    }
    mat(i, 0) = x;
    mat(i, 1) = x;
  }
  return mat;
}