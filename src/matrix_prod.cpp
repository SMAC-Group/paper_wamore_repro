#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]
arma::mat arma_matrix_prod(const arma::mat& A, const arma::mat& B) {

  // Perform the matrix multiplication
  arma::mat result = A * B;
  return result;
}