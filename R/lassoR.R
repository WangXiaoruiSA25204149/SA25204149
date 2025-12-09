#' @title Coordinate Descent for Lasso (Pure R)
#' @description Fits a Lasso regression model using coordinate descent in pure R.
#' @param X A numeric matrix of predictors.
#' @param y A numeric vector of response variable.
#' @param lambda A regularization parameter.
#' @param tol Convergence tolerance.
#' @param max_iter Maximum number of iterations.
#' @return A numeric vector of estimated coefficients.
#' @export
lassoR <- function(X, y, lambda, tol = 1e-4, max_iter = 1000) {
  n <- nrow(X)
  p <- ncol(X)
  beta <- rep(0, p)
  
  # Pre-calculate squared norms of columns of X
  col_sq_norms <- colSums(X^2)
  
  for (iter in 1:max_iter) {
    beta_old_vec <- beta
    
    for (j in 1:p) {
      if (col_sq_norms[j] == 0) next
      
      # Calculate partial residual
      r_partial <- y - X %*% beta + X[, j] * beta[j]
      
      z <- sum(X[, j] * r_partial)
      
      # Update beta_j
      beta[j] <- sign(z) * max(0, abs(z) - col_sq_norms[j] * lambda) / col_sq_norms[j]
    }
    
    if (max(abs(beta - beta_old_vec)) < tol) break
  }
  return(beta)
}