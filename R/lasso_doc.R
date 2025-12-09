#' @title Coordinate Descent for Lasso (Rcpp)
#' @name lassoC
#' @description Fits a Lasso regression model using coordinate descent with Rcpp acceleration.
#' @param X A numeric matrix of predictors (standardized).
#' @param y A numeric vector of response variable (centered).
#' @param lambda A regularization parameter.
#' @param tol Convergence tolerance.
#' @param max_iter Maximum number of iterations.
#' @return A numeric vector of estimated coefficients.
#' @useDynLib SA25204149
#' @export
NULL