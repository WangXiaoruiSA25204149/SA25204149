#' @title A Gibbs sampler using Rcpp
#' @name gibbsC
#' @description Implement the Gibbs sampler for the genetic linkage model.
#' @param N Number of iterations
#' @param thin Thinning interval
#' @return A numeric matrix containing the samples of theta and z
#' @examples
#' \dontrun{
#' rnC <- gibbsC(100,10)
#' par(mfrow=c(2,1));
#' plot(rnC[,1],type='l')
#' plot(rnC[,2],type='l')
#' }
#' @export
NULL