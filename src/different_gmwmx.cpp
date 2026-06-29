#include <numeric>
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;

// Compute the power law autocovariance vector
// @param theta A \code{vector} of length 2 specifying the parameters of the powerlaw process
// @param n A \code{scalar} specifying the length of the signal
// [[Rcpp::export]]
arma::vec powerlaw_autocovariance(const arma::vec theta, const int n) {
  double sigma2 = theta(0);
  double d = theta(1);
  arma::vec autocov_vec (n);
  autocov_vec(0) = ::tgamma(1.0-2.0*d) / pow(::tgamma(1.0-d), 2)*sigma2;
  for (int i=1; i < n; ++i) {
    autocov_vec(i) = (d+i-1.0)*autocov_vec(i-1)/(i-d);
  }
  return(autocov_vec);
}

// [[Rcpp::export]]
arma::vec compute_power_of_a_base(int x, int J) {
  arma::vec power = arma::regspace(0, J);
  arma::vec out(power.n_elem);
  for (size_t i = 0; i < power.n_elem; ++i) {
    out(i) = std::pow(x, power(i));
  }
  return out;
}

// [[Rcpp::export]]
arma::vec autocovariance_to_wv(const arma::vec& acf, const arma::vec& tau) {
  // Compute max scale
  double J = std::log10(tau(tau.n_elem - 1)) / std::log10(2.0);
  
  // Index first element of acf
  double var_process = acf(0);
  arma::vec autocorr = acf.subvec(1, acf.n_elem - 1) / var_process;
  arma::vec ms = compute_power_of_a_base(2, J);
  
  // Initialize vector for theoretical wavelet variance
  arma::vec theo_wv(J);
  
  for (int j = 1; j <= J; ++j) {
    double m = ms(j - 1);
    double inter = m * (1 - autocorr(m - 1));
    
    if (m > 1) {
      for (int i = 1; i <= m - 1; ++i) {
        inter += i * (2 * autocorr(m - i - 1) - autocorr(i - 1) - autocorr(2 * m - i - 1));
      }
    }
    
    theo_wv(j - 1) = inter / (m * m) * var_process / 2.0;
  }
  
  return theo_wv;
}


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




// Function to calculate mean of all diagonals of a matrix
// [[Rcpp::export]]
arma::vec sum_all_upper_diagonals(arma::mat matrix) {
  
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
    double diagonal_mean = arma::accu(diagonal_1);
    diagonal_means(i) = diagonal_mean;
  }
  
  return diagonal_means;
}


/*** R
# wv_powerlaw = autocovariance_to_wv(powerlaw_autocovariance(theta = c(5, .2), n = 1000), tau = 2^(1:8))
# plot(wv_powerlaw, log="xy")
*/
