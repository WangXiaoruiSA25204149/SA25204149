#include <Rcpp.h>
using namespace Rcpp;

double soft_threshold(double z, double lambda) {
  if (z > lambda) return z - lambda;
  if (z < -lambda) return z + lambda;
  return 0.0;
}

// [[Rcpp::export]]
NumericVector lassoC(NumericMatrix X, NumericVector y, double lambda, double tol = 1e-4, int max_iter = 1000) {
  int n = X.nrow();
  int p = X.ncol();
  NumericVector beta(p, 0.0);
  
  // Pre-calculate squared norms of columns of X
  NumericVector col_sq_norms(p);
  for (int j = 0; j < p; ++j) {
    double norm_sq = 0.0;
    for (int i = 0; i < n; ++i) {
      norm_sq += X(i, j) * X(i, j);
    }
    col_sq_norms[j] = norm_sq;
  }
  
  for (int iter = 0; iter < max_iter; ++iter) {
    double max_diff = 0.0;
    for (int j = 0; j < p; ++j) {
      if (col_sq_norms[j] == 0) continue; // Skip zero-variance predictors
      
      double beta_old = beta[j];
      
      // Calculate partial residual
      NumericVector r_partial = y - (X * beta);
      for(int i = 0; i < n; ++i) r_partial[i] += X(i,j) * beta_old;
      
      // Calculate z_j
      double z = 0.0;
      for(int i=0; i<n; ++i) z += X(i,j) * r_partial[i];
      
      // Update beta_j
      beta[j] = soft_threshold(z / col_sq_norms[j], lambda / col_sq_norms[j]);
      
      double diff_abs = std::abs(beta[j] - beta_old);
      if (diff_abs > max_diff) max_diff = diff_abs;
    }
    if (max_diff < tol) break;
  }
  return beta;
}