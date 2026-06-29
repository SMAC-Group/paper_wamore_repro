#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;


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


//  generate a power law noise with parameter kappa, by default -1, which corresponds to a pink/flicker noise.
// [[Rcpp::export]]
arma::vec gen_powerlaw(int N, double sigma, double kappa=-1) {
  
  
  // // Set seed for reproducibility
  // arma::arma_rng::set_seed(0);
  
  // Flicker noise parameters
  double h_prev = 1.0;
  arma::vec h = arma::zeros<arma::vec>(2 * N);
  h(0) = 1.0;  // Eq. (25)
  
  // Generate h values
  for (int i = 1; i < N; ++i) {
    h(i) = (i - kappa / 2 - 1) / static_cast<double>(i) * h_prev;  // Eq. (25)
    h_prev = h(i);
  }
  
  // Generate v values
  arma::vec v = arma::zeros<arma::vec>(2 * N);
  v.subvec(0, N - 1) = arma::randn<arma::vec>(N) * sigma;
  
  // Compute w values
  arma::cx_vec fft_v = arma::fft(v);
  arma::cx_vec fft_h = arma::fft(h);
  arma::cx_vec w1 = arma::ifft(fft_v % fft_h);
  
  // Extract real part of w
  arma::vec w2 = arma::real(arma::vectorise(w1));
  
  // Extract the first N elements of w
  arma::vec y = w2.subvec(0, N - 1);
  
  return y;
}



//  generate a flicker noise
// [[Rcpp::export]]
arma::vec gen_flicker(int N, double sigma) {
  double kappa=-1;
  
  // // Set seed for reproducibility
  // arma::arma_rng::set_seed(0);
  
  // Flicker noise parameters
  double h_prev = 1.0;
  arma::vec h = arma::zeros<arma::vec>(2 * N);
  h(0) = 1.0;  // Eq. (25)
  
  // Generate h values
  for (int i = 1; i < N; ++i) {
    h(i) = (i - kappa / 2 - 1) / static_cast<double>(i) * h_prev;  // Eq. (25)
    h_prev = h(i);
  }
  
  // Generate v values
  arma::vec v = arma::zeros<arma::vec>(2 * N);
  v.subvec(0, N - 1) = arma::randn<arma::vec>(N) * sigma;
  
  // Compute w values
  arma::cx_vec fft_v = arma::fft(v);
  arma::cx_vec fft_h = arma::fft(h);
  arma::cx_vec w1 = arma::ifft(fft_v % fft_h);
  
  // Extract real part of w
  arma::vec w2 = arma::real(arma::vectorise(w1));
  
  // Extract the first N elements of w
  arma::vec y = w2.subvec(0, N - 1);
  
  return y;
}

// function to compute cov mat of flicker
// [[Rcpp::export]]
arma::mat create_var_cov_flicker(double sigma_pl,  int N) {
  double kappa = -1;
  arma::mat U(N, N, arma::fill::eye); 
  
  arma::vec h(N);
  double h_prev = 1.0;
  
  for (int i = 1; i < N; ++i) {
    h(i) = (i - kappa / 2 - 1) / static_cast<double>(i) * h_prev; // Eq. (25)
    for (int j = 0; j < N - i; ++j) {
      U(j, j + i) = h(i);
    }
    h_prev = h(i);
  }
  
  U *= sigma_pl; // scale noise
  
  return trans(U) * U; // Eq. (26)
}


// [[Rcpp::export]]
arma::mat create_U_flicker(int N) {
  double kappa = -1;
  arma::mat U(N, N, arma::fill::eye); 
  
  arma::vec h(N);
  double h_prev = 1.0;
  
  for (int i = 1; i < N; ++i) {
    h(i) = (i - kappa / 2 - 1) / static_cast<double>(i) * h_prev; // Eq. (25)
    for (int j = 0; j < N - i; ++j) {
      U(j, j + i) = h(i);
    }
    h_prev = h(i);
  }
  
  // U *= sigma_pl; // scale noise
  
  // return trans(U) * U; // Eq. (26)
  return(U);
}




// Function to calculate mean of all diagonals of a matrix
// [[Rcpp::export]]
arma::vec mean_all_diagonals(arma::mat matrix) {
  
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
    arma::vec diagonal_2 = diagvec(matrix, -i);
    arma::vec diagonal = join_cols(diagonal_1, diagonal_2);
    double diagonal_mean = arma::mean(diagonal);
    diagonal_means(i) = diagonal_mean;
  }
  
  return diagonal_means;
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






// [[Rcpp::export]]
arma::vec compute_h_cpp(double kappa, int N) {
  arma::vec vec_h(N);
  double h_prev = 1.0;
  double val_1 = kappa/2.0 + 1.0;
  for (int i = 1; i < N; ++i) {
    double h = (i - val_1) / i * h_prev;  // Eq. (25)
    vec_h(i) = h;
    h_prev = h;
  }
  vec_h(0) = 1.0;
  return vec_h;
}


// [[Rcpp::export]]
arma::vec return_cumsum_product_of_shifted_vector_cpp(const arma::vec& vec_x, int shift) {
  int n = vec_x.n_elem;
  arma::vec vec_y = vec_x;
  arma::vec vec_x_tail = vec_x.tail(n - shift);
  arma::vec vec_y_head = vec_y.head(n - shift);
  arma::vec result = arma::cumsum(vec_x_tail % vec_y_head);
  return result;
}



// Function to compute vec_mean_autocov_per_diag
// [[Rcpp::export]]
arma::vec vec_mean_autocov_per_diag_cpp( double kappa, int N) {
  arma::vec vec_h = compute_h_cpp(kappa, N);
  int n = vec_h.n_elem;
  
  arma::vec vec_mean_autocov_half(n);
  vec_mean_autocov_half(0) = arma::mean(arma::cumsum(vec_h % vec_h));
  
  for (int i = 1; i < n; ++i) {
    vec_mean_autocov_half(i) = arma::mean(return_cumsum_product_of_shifted_vector_cpp(vec_h, i));
  }
  return vec_mean_autocov_half;
}

// [[Rcpp::export]]
arma::vec vec_mean_autocov_per_diag_2_cpp(double kappa, int N) {
  arma::vec vec_h = compute_h_cpp(kappa, N);
  int n = vec_h.n_elem;
  
  // Initialize variables
  arma::vec vec_average_autocov2(n, arma::fill::zeros);
  // vec_average_autocov2[0] = val_sum / n;
  
  // pass through diagonals
  for (int k = 0; k < n ; ++k) {
    double val_sum = 0.0;
    // Compute val_sum
    for (int i = 0; i < n - k; ++i) {
      int alpha_i = (n - i - k);
      double term = vec_h[i] * vec_h[i + k];
      val_sum += alpha_i * term;
    }
    // Assign the result to vec_average_autocov2[k+1]
    vec_average_autocov2[k] = val_sum / (n - k);
  }
  return(vec_average_autocov2);
}




// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::mat var_cov_powerlaw_cpp(double sigma2, double kappa, int n) {
  arma::vec vec_h = compute_h_cpp(kappa, n);
  arma::mat sigma_mat(n, n, arma::fill::zeros);
  arma::vec vec_diag_k(n);
  
  //  for each sub diagonal up to the upper right corner
  for (int k = 0; k < n; ++k) {
    // re initialize sum
    double val = 0.0;
    
    // pass throught sum of product of h_{i} and h_{i+k}
    for (int i = 0; i < (n - k); ++i) {
      val += vec_h(i) * vec_h(i + k);
      vec_diag_k(i) = val;
    }
    
    // Assign values to the upper diagonal
    sigma_mat.diag(k) = vec_diag_k.head(n - k);
  }
  
  // multiply by sigma2
  sigma_mat = sigma_mat * sigma2;
  
  
  // Create symmetric matrix from upper triangular matrix
  arma::mat symmetric_matrix = arma::symmatu(sigma_mat);
  
  // // Create symmetric matrix
  // arma::mat symmetric_matrix = sigma_mat + sigma_mat.t();
  // // divide per two the value on the main diagonal are they are summed up two times in the previous operation
  // symmetric_matrix.diag() *= 0.5;
  
  return symmetric_matrix;
}



// // [[Rcpp::export]]
// arma::vec powersOf2(int max_j) {
//   arma::vec tau(max_j);
//   for (int i = 0; i < max_j; ++i) {
//     tau(i) = pow(2, i + 1);
//   }
//   return tau;
// }


// Compute power of 2 from 1 to max j, example for max_j = 6, return the vector 2  4  8 16 32 64
NumericVector powersOf2(int max_j) {
  NumericVector tau(max_j);
  for (int i = 0; i < max_j; ++i) {
    tau[i] = pow(2, i + 1);
  }
  return tau;
}


// Compute maximum scale to compute for wv variance computation
// 
// [[Rcpp::export]]
int compute_max_scale(int n){
  int max_j = floor(log2(n)) - 1;
  return(max_j);
}


// Compute wavelet variance of a powerlaw noise
// 
// 
// [[Rcpp::export]]
arma::vec wv_powerlaw(double sigma2, double kappa, int n) {
  int max_j = floor(log2(n)) - 1;
  arma::vec mean_autocov = vec_mean_autocov_per_diag_2_cpp(kappa, n);
  arma::vec wv_theo_powerlaw = sigma2 * autocovariance_to_wv( wrap(mean_autocov),  powersOf2(max_j) );
  return(wv_theo_powerlaw);
}
// wv_theo =sigma_pl^2 * autocovariance_to_wv(vec_mean_autocov_per_diag_2_cpp(-1, n), tau = 2^(1:max_j))


/*** R
n = 500
mat1 = create_var_cov_flicker(sigma_pl = 2, N = n)
mat2 = var_cov_powerlaw_cpp(sigma2=2^2, kappa = -1, n=n)
all.equal(mat1, mat2)
# res_mb = microbenchmark::microbenchmark(mat1 = create_var_cov_flicker(sigma_pl = 2, N = n),
#                                mat2 = var_cov_powerlaw_cpp(sigma2=2^2, kappa = -1, n=n),
#                                times = 50,
#                                unit = "s")
# 
# summary(res_mb)[,"mean"][1]/summary(res_mb)[,"mean"][2]


# powersOf2(max_j = 7)
sigma2 = 4

# Pink/flicker noise
kappa=-1
n = 5000
y = gen_powerlaw(N = n, sigma = sqrt(sigma2), kappa = kappa)
plot(y, type="l")
wv_hat = wv::wvar(y)
plot(wv_hat)
wv_theo = wv_powerlaw(sigma2 = sigma2, kappa = kappa, n = n)
lines(x = 2^(1:compute_max_scale(n)),y =wv_theo )

#WN
kappa=0
y = gen_powerlaw(N = n, sigma = sqrt(sigma2), kappa = kappa)
plot(y, type="l")
wv_hat = wv::wvar(y)
plot(wv_hat)
wv_theo = wv_powerlaw(sigma2 = sigma2, kappa = kappa, n = n)
lines(x = 2^(1:compute_max_scale(n)),y =wv_theo )


#RW
kappa=-2
y = gen_powerlaw(N = n, sigma = sqrt(sigma2), kappa = kappa)
plot(y, type="l")
wv_hat = wv::wvar(y)
plot(wv_hat)
wv_theo = wv_powerlaw(sigma2 = sigma2, kappa = kappa, n = n)
lines(x = 2^(1:compute_max_scale(n)),y =wv_theo )


# microbenchmark::microbenchmark(wv_powerlaw(sigma2 = 2, kappa = -1, n = 50000), times = 10, unit="s")
*/
