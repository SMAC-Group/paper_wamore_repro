#include <numeric>
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;

// Function to calculate mean of all diagonals of a matrix
// [[Rcpp::export]]
arma::vec mean_all_upper_diagonals(arma::mat matrix) {
  
  // Ensure that the input is a square matrix
  if (matrix.n_rows != matrix.n_cols) {
    throw std::invalid_argument("Input must be a square matrix");
  }
  
  // Get the size of the matrix
  int size = matrix.n_rows;
  
  // Vector to store mean values for each diagonal
  arma::vec diagonal_means(size, arma::fill::zeros);
  
  // Iterate over each diagonal
  for (int i = 0; i < size; ++i) {
    arma::vec diagonal_1 = diagvec(matrix, i);
    double diagonal_mean = arma::mean(diagonal_1);
    diagonal_means(i) = diagonal_mean;
  }
  
  return diagonal_means;
}
