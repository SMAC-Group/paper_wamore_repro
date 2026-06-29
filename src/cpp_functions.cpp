#include <numeric>
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;



// Compute Sigma matrix given an acf vector
// 
// @param acf A \code{vector} specifying the autocovariance vector.
// [[Rcpp::export]]
arma::mat acf_to_sigma(const arma::vec &acf){
  // Initialize matrix
  arma::mat Sigma = arma::toeplitz(acf);
  return(Sigma);
  
}



//  Subset range of a vector
// 
Rcpp::NumericVector subset_range(Rcpp::NumericVector x,
                                 int start = 1, int end = 100) {
  
  // Use the Range function to create a positional index sequence
  return x[Rcpp::Range(start, end)];
}


//  Vectorized exponentiation
// 
NumericVector compute_power_of_a_base(int x, int J){
  IntegerVector power = seq(0, J);
  NumericVector out (power.length());
  for (int i=0; i < power.length(); ++i) {
    out(i) = pow(x, power(i));
  }
  return(out);
}



// Compute the theoretical WV given the autocovariance vector 
// 
// @param acf A \code{vector} specifying the autocovariance vector
// @param tau A \code{vector} of Wavelet Variance scales
// [[Rcpp::export]]
NumericVector autocovariance_to_wv(const NumericVector acf, const NumericVector tau) {
  // compute max scale
  NumericVector J = log10(tail(tau, 1))/log10(2);
  // Index first element of acf
  double var_process = acf(0);
  NumericVector autocorr = subset_range(acf, 1, acf.length()-1) / var_process ;
  NumericVector ms = compute_power_of_a_base(2, J(0)-1);
  //  Initialize vector for theoretical wavelet variance
  NumericVector theo_wv (J(0));
  
  for (int j=1; j < J(0)+1; ++j) {
    double m = ms(j-1);
    double inter = m * (1- autocorr(m-1));
    if(m>1){
      for (int i=1; i <= m-1; ++i) {
        inter = inter + i*(2*autocorr[m - i-1] - autocorr[i-1] - autocorr[2*m-i-1]);
      }
    }
    theo_wv[j-1] = inter / pow(m, 2) * var_process / 2 ;
  }
  return(theo_wv);
}




// Compute the power law autocovariance vector
// @param theta A \code{vector} of length 2 specifying the parameters of the powerlaw process
// @param n A \code{scalar} specifying the length of the signal
// [[Rcpp::export]]
NumericVector powerlaw_autocovariance(const NumericVector theta, const int n) {
  double sigma2 = theta(0);
  double d = theta(1);
  NumericVector acf (n);
  acf(0) = ::tgamma(1.0-2.0*d) / pow(::tgamma(1.0-d), 2)*sigma2;
  for (int i=1; i < n; ++i) {
    acf(i) = (d+i-1.0)*acf(i-1)/(i-d);
  }
  return(acf);
}



// Compute the power law autocovariance vector version 2 (exactly as in simts implementation)
// @param theta A \code{vector} of length 2 specifying the parameters of the powerlaw process
// @param n A \code{scalar} specifying the length of the signal
// [[Rcpp::export]]
arma::vec powerlaw_autocovariance_2(const unsigned int N, const double sigma2 = 1, const double d = 0.9){
  // Obtaining namespace of longmemo package
  Rcpp::Environment pkg = Rcpp::Environment::namespace_env("longmemo");
  
  // calling gamma()
  Rcpp::Function f2("gamma");   
  
  //  generate acf
  Rcpp::NumericVector acf (N);
  Rcpp::NumericVector res1 =  f2(1.0-2.0*d);
  Rcpp::NumericVector res2 = f2(1.0-d);
  Rcpp::NumericVector res3 = pow(res2, 2);
  Rcpp::NumericVector res4 = res1 / res3 * sigma2;
  
  // assign value to first element of acf vector
  acf(0) = res4(0);
  
  // fill acf vector
  for(unsigned int i=1; i <= N-1; i++ ){
    acf(i) = (d+i - 1.0) * acf(i-1) / (i-d);
  }
  
  //  return
  return(acf);

}









//' Ma function.
 //' 
 //' @param x A \code{double}.
 //' @param alpha A \code{double}.
 //' @backref src/gen_process.cpp
 //' @backref src/gen_process.h
 //' @keywords internal
 //' @export
 // [[Rcpp::export]]
 double Ma_cpp(const double x, const double alpha){
   // calling gamma() from base R 
   Rcpp::Function f1("gamma"); 
   Rcpp::Function f2("besselK"); 
   double val_1 = alpha - 0.5;
   Rcpp::NumericVector val_2 = f1(val_1);
   double val_3 = 2 / val_2(0);
   double val_4 = pow(2, val_1 );
   double val_5 = val_3 / val_4; // res 1
   double val_6 = pow(fabs(x), val_1); // res 2
   Rcpp::NumericVector val_7 = f2(fabs(x), fabs(val_1));
   double val_8 = val_5 * val_6 * val_7(0);
   return val_8;
   
 }


//' Ma vectorized function.
 //' 
 //' @param x A \code{NumericVector}.
 //' @backref src/gen_process.cpp
 //' @backref src/gen_process.h
 //' @keywords internal
 //' @export
 // [[Rcpp::export]]
 Rcpp::NumericVector Ma_cpp_vec(const Rcpp::NumericVector x, double alpha){
   double length_vec = x.length();
   Rcpp::NumericVector transformed_x (length_vec);
   // transform each element with Ma_cpp functions
   for(unsigned int i=0; i <= length_vec-1; i++ ){
     double val_i = x(i);
     transformed_x(i) = Ma_cpp(val_i, alpha);
   }
   return transformed_x ;
 }


//' Generate a Matern Process given \eqn{\sigma^2}, \eqn{\lambda} and \eqn{\alpha}.
 //' 
 //' Simulates a Matern Process given \eqn{\sigma^2}, \eqn{\lambda} and \eqn{\alpha}.
 //' @param N An \code{integer} for signal length.
 //' @param sigma2 A \code{double}.
 //' @param lambda A \code{double}.
 //' @param alpha A \code{double}.
 //' @return mtp A \code{vec} containing the Matern Process.
 //' @backref src/gen_process.cpp
 //' @backref src/gen_process.h
 //' @keywords internal
 //' @export
 // [[Rcpp::export]]
 arma::vec matern_autocovariance(const unsigned int N, const double sigma2 = 1, const double lambda = 0.35, double alpha = 0.9){
   // Obtaining namespace of longmemo package
   Rcpp::Environment pkg = Rcpp::Environment::namespace_env("longmemo");
   
   // Picking up functions from longmemo package
   Rcpp::Function f1 = pkg["simGauss"];
   
   //  create acf vector
   Rcpp::NumericVector acf (N);
   
   //  define first element as sigma2
   acf(0) = sigma2;
   
   // define all other elements of acf vector
   for(unsigned int i=1; i <= N-1; i++ ){
     double lambda_i = lambda*i;
     double acf_value_i = Ma_cpp(lambda_i, alpha);
     double acf_value_i_2 = acf_value_i * sigma2;
     acf(i) = acf_value_i_2;
   }
   
   // simGauss on autocovariance vector
   return(acf);
     
}






// [[Rcpp::depends(RcppArmadillo)]]

// Function to generate Gaussian time series with specific autocovariance vector using Rcpp and Armadillo
// [[Rcpp::export]]
arma::vec generate_gaussian_time_series_cpp(const NumericVector& autocovariance_vector) {
  int T = autocovariance_vector.size() - 1;
  arma::vec gamma = as<arma::vec>(autocovariance_vector);
  
  // Construct covariance matrix based on autocovariance vector
  arma::mat cov_matrix = toeplitz(gamma);
  
  // Cholesky decomposition of covariance matrix
  arma::mat L = chol(cov_matrix);
  
  // Generate independent standard normal random variables
  arma::vec z = arma::randn(T + 1);
  
  // Generate correlated Gaussian vector
  arma::vec x = L * z;
  
  return x;
}






// Function to generate vector of autocovariance of omega process
// [[Rcpp::export]]
arma::vec create_vec_theo_autocov_omega_cpp(double p1, double p2, int n) {
  double pstar = p2 / (p1 + p2);
  int hmax = n + 1;
  
  // Initialize Armadillo vectors
  arma::vec v(hmax, arma::fill::zeros);
  arma::vec q(hmax, arma::fill::zeros);
  
  q(0) = 1.0;
  v(0) = 0.0;
  
  // Compute vectors v and q
  for (int h = 0; h < n; ++h) {
    v(h + 1) = p2 * q(h) + (1 - p2) * v(h);
    q(h + 1) = (1 - p1) * q(h) + p1 * v(h);
  }
  
  // Compute autocovariance vector
  arma::vec autocov_vec = pstar * q - pstar * pstar;
  
  // Update variance (autocov k = 0)
  autocov_vec(0) = (p2 / (p1 + p2)) - std::pow((p2 / (p1 + p2)), 2);
  
  return autocov_vec;
}


// [[Rcpp::export]]
arma::vec estimate_p1_p2_mle_cpp(arma::vec omega) {
  int n = omega.n_elem;
  
  double n1 = sum(omega.subvec(1, n-1) % (1 - omega.subvec(0, n-2)));
  double n2 = sum((1 - omega.subvec(1, n-1)) % (1 - omega.subvec(0, n-2)));
  double n3 = sum(omega.subvec(1, n-1) % omega.subvec(0, n-2));
  double n4 = sum((1 - omega.subvec(1, n-1)) % omega.subvec(0, n-2));
  
  double p1_hat = n4 / (n3 + n4);
  double p2_hat = n1 / (n1 + n2);
  arma::vec result(2);
  result(0) = p1_hat;
  result(1) = p2_hat;
  return result;
}

// Function to generate a Toeplitz matrix from a vector
// [[Rcpp::export]]
arma::mat fast_toeplitz_matrix_from_vector_cpp(const arma::vec& v) {
  return arma::toeplitz(v);
}


// [[Rcpp::export]]
arma::vec compute_beta_std_cpp(const arma::mat& X, const arma::mat& Sigma_mat) {
  arma::mat Xt = X.t();
  arma::mat A = arma::inv(Xt * X) * Xt;
  arma::mat Sigma_beta_hat = A * Sigma_mat * A.t();
  arma::vec std_beta = sqrt(arma::diagvec(Sigma_beta_hat));
  return std_beta;
}
