#include <numeric>
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace std;
using namespace arma;
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/special_functions/bessel.hpp>


// [[Rcpp::export]]
double t_gamma_cpp(double x){
  double res = tgamma(x);
  return(res);
}


// [[Rcpp::export]]
double bessel_K_cpp(double a, double b){
  double res = boost::math::cyl_bessel_k(a, b);
  return(res);
}


// [[Rcpp::export]]
// Define the Matérn function
double matern_function_cpp(double x, double alpha) {
  double term0 = alpha-0.5;
  double term1 = std::pow(2, term0);
  double term2 = std::pow( std::abs(x), term0);
  double term3 = 2/tgamma(term0)/term1*term2* boost::math::cyl_bessel_k(std::abs(term0) , std::abs(x) ); 
  // return 2 / tgamma(alpha - 0.5) / std::pow(2, alpha - 0.5) * std::pow(std::abs(x), alpha - 0.5) *  boost::math::cyl_bessel_k(std::abs(alpha - 0.5) , std::abs(x) );
  // return(term1);
  return(term3);
  }




// Define the autocovariance function
// [[Rcpp::export]]
vec matern_autocovariance_cpp(const vec& theta, int n) {
  double sigma2 = theta[0];
  double lambda = theta[1];
  double alpha = theta[2];
  
  vec acf(n);
  acf(0) = sigma2;
  
  for (int i = 1; i < n; ++i) {
    acf(i) = sigma2 * matern_function_cpp(lambda * i, alpha);
  }
  
  return acf;
}










// Define the Matérn function
arma::vec matern_function_cpp_2(const arma::vec& x, double alpha) {
  double term0 = alpha - 0.5;
  double term1 = std::pow(2, term0);
  arma::vec term2 = arma::pow(arma::abs(x), term0);
  
  // Compute the Bessel function values
  arma::vec bessel_vals(x.n_elem);
  for (arma::uword i = 0; i < x.n_elem; ++i) {
    bessel_vals(i) = boost::math::cyl_bessel_k(std::abs(term0), std::abs(x(i)));
  }
  
  arma::vec term3 = 2 / tgamma(term0) / term1 * term2 % bessel_vals;
  
  return term3;
}

// Define the autocovariance function
// [[Rcpp::export]]
arma::vec matern_autocovariance_cpp_2(const arma::vec& theta, int n) {
  double sigma2 = theta[0];
  double lambda = theta[1];
  double alpha = theta[2];
  
  arma::vec acf(n);
  acf(0) = sigma2;
  
  // Generate the sequence 1:(n-1) and multiply by lambda
  arma::vec x = arma::regspace(1, n-1) * lambda;
  
  // Compute the Matérn function for all elements in x
  arma::vec matern_values = matern_function_cpp_2(x, alpha);
  
  // Assign the values to acf
  acf.subvec(1, n-1) = sigma2 * matern_values;
  
  return acf;
}








// Define the Matérn function
arma::vec matern_function_cpp_3(const arma::vec& x, double alpha) {
  double term0 = alpha - 0.5;
  double term1 = std::pow(2, term0);
  double gamma_term = 2 / boost::math::tgamma(term0) / term1;
  
  arma::vec abs_x = arma::abs(x);
  arma::vec term2 = arma::pow(abs_x, term0);
  
  // Compute the Bessel function values
  arma::vec bessel_vals = arma::vec(x.n_elem);
  for (arma::uword i = 0; i < x.n_elem; ++i) {
    bessel_vals(i) = boost::math::cyl_bessel_k(std::abs(term0), abs_x(i));
  }
  
  arma::vec term3 = gamma_term * term2 % bessel_vals;
  
  return term3;
}

// Define the autocovariance function
// [[Rcpp::export]]
arma::vec matern_autocovariance_cpp_3(const arma::vec& theta, int n) {
  double sigma2 = theta[0];
  double lambda = theta[1];
  double alpha = theta[2];
  
  arma::vec acf(n);
  acf(0) = sigma2;
  
  // Generate the sequence 1:(n-1) and multiply by lambda
  arma::vec x = arma::regspace(1, n-1) * lambda;
  
  // Compute the Matérn function for all elements in x
  arma::vec matern_values = matern_function_cpp_3(x, alpha);
  
  // Assign the values to acf
  acf.subvec(1, n-1) = sigma2 * matern_values;
  
  return acf;
}

/*** R
Ma <- function(x, alpha){
  2/gamma(alpha-1/2)/2^(alpha-1/2)*abs(x)^(alpha-1/2)*besselK(abs(x), abs(alpha-1/2))
}

matern_autocovariance = function(theta, n) {
  sigma2 = theta[1]
  lambda = theta[2]
  alpha = theta[3]
  
  acf = c(sigma2, sigma2*Ma(lambda* (1:(n-1)), alpha = alpha))
}

lambda = .1
alpha=1.1

theta = c(25, #sigma_2_matern = 
        .1, #    lambda_matern =
        1.1 #   alpha_matern = 
        )

vec_1 = matern_autocovariance(theta = theta, n=n)
vec_2 = matern_autocovariance_cpp(theta = theta, n = n)
vec_3 = matern_autocovariance_cpp_2(theta = theta, n = n)
vec_4 = matern_autocovariance_cpp_3(theta = theta, n = n)

all.equal(vec_1, as.vector(vec_2))
all.equal(vec_1, as.vector(vec_3))
all.equal(vec_1, as.vector(vec_4))
n = 10000

microbenchmark::microbenchmark(vec_1 = matern_autocovariance(theta = theta, n=n),
                               vec_2 = matern_autocovariance_cpp(theta = theta, n = n),
                               vec_3 = matern_autocovariance_cpp_2(theta = theta, n = n),
                               vec_4 = matern_autocovariance_cpp_3(theta = theta, n = n))
*/
