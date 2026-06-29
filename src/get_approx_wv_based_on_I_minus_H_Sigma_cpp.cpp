#include <numeric>
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;



// [[Rcpp::export]]
arma::vec linear_interp_cpp(const arma::uvec& x, const arma::vec& y, const arma::vec& xout) {
  int n = xout.n_elem;
  arma::vec yout(n);
  
  for (int i = 0; i < n; ++i) {
    double xi = xout[i];
    if (xi <= x[0]) {
      yout[i] = y[0];
    } else if (xi >= x[x.n_elem - 1]) {
      yout[i] = y[y.n_elem - 1];
    } else {
      for (unsigned j = 1; j < x.n_elem; ++j) {
        if (xi < x[j]) {
          double t = (xi - x[j-1]) / (x[j] - x[j-1]);
          yout[i] = y[j-1] + t * (y[j] - y[j-1]);
          break;
        }
      }
    }
  }
  
  return yout;
}



// [[Rcpp::export]]
arma::vec compute_power_of_a_base_from_1(int x, int J) {
  arma::vec power = arma::regspace(1, J);
  arma::vec out(power.n_elem);
  for (size_t i = 0; i < power.n_elem; ++i) {
    out(i) = std::pow(x, power(i));
  }
  return out;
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




// [[Rcpp::export]]
arma::vec autocovariance_to_wv_last_three_scales(const arma::vec& acf, const arma::vec& tau) {
  // Compute max scale
  double J = std::log10(tau(tau.n_elem - 1)) / std::log10(2.0);
  
  // Index first element of acf
  double var_process = acf(0);
  arma::vec autocorr = acf.subvec(1, acf.n_elem - 1) / var_process;
  arma::vec ms = compute_power_of_a_base(2, J);
  
  // Initialize vector for theoretical wavelet variance
  arma::vec theo_wv(J);
  
  for (int j = J-2; j <= J; ++j) {
    double m = ms(j - 1);
    double inter = m * (1 - autocorr(m - 1));
    
    if (m > 1) {
      for (int i = 1; i <= m - 1; ++i) {
        inter += i * (2 * autocorr(m - i - 1) - autocorr(i - 1) - autocorr(2 * m - i - 1));
      }
    }
    
    theo_wv(j - 1) = inter / (m * m) * var_process / 2.0;
  }
  
  return theo_wv.subvec(J-3, J-1);
}




// 
// [[Rcpp::export]]
arma::mat get_approx_wv_based_on_I_minus_H_Sigma_cpp(const arma::vec& vec_autocov, const arma::mat& D, const arma::mat& Sigma) {
  int n = vec_autocov.n_elem;
  int max_J = std::floor(std::log2(n)) - 1;
  arma::vec tau_vec = compute_power_of_a_base_from_1(2, max_J);
  int num_points = max_J + 1;
  // Create a sequence from 1 to n with length `num_points`
  arma::vec seq = arma::linspace<arma::vec>(1, n, num_points);
  arma::uvec indices = arma::conv_to<arma::uvec>::from(arma::round(seq));
  // return(indices);
  
  // create vector where we compute the value of mean autocov of D Sigma for the indices
  arma::vec vec_mean_autocov_I_minus_H_points_to_compute(indices.n_elem, fill::zeros);

    for (arma::uword i = 0; i < indices.n_elem; ++i) {
      int indice_i = indices(i);
      if (indice_i == 1) {
        vec_mean_autocov_I_minus_H_points_to_compute(i) = arma::accu(D % Sigma) / n;
      } else if (indice_i == n) {
        vec_mean_autocov_I_minus_H_points_to_compute(i) = arma::accu(D.row(0) % Sigma.row(n - 1));
      } else {
        vec_mean_autocov_I_minus_H_points_to_compute(i) = arma::accu( D.submat(0, 0, n - indice_i , n - 1) % Sigma.submat(indice_i-1, 0, n - 1, n - 1)) / (n-indice_i+1);

      }
    }
    
    arma::vec errors = vec_mean_autocov_I_minus_H_points_to_compute - vec_autocov.elem(indices-1);
    
    //  Perform linear interpolation of the error over the entire range
    arma::vec xout =arma::regspace<arma::vec>(1, 1, n);
    arma::vec interpolated_errors =  linear_interp_cpp(indices, errors, xout );
    
    arma::vec vec_autocov_approx = vec_autocov + interpolated_errors;
    arma::vec wv_approx = autocovariance_to_wv(vec_autocov_approx, tau_vec);
    arma::vec wv_on_autocov = autocovariance_to_wv(vec_autocov, tau_vec);
    
    // get last index
    int last_index = tau_vec.n_elem;
    wv_on_autocov.subvec(last_index - 3 , last_index - 1) = wv_approx.subvec(last_index-3, last_index - 1);
  
    //   return wv_on_autocov;
    return(wv_on_autocov);
}

// [[Rcpp::export]]
double get_mean_autocov_D_Sigma_diagonal_i(const arma::mat& D, const arma::vec& sigma, int diag_i) {
  int n = sigma.n_elem;
  double trace_sum = 0.0;
  
  if (diag_i == 1) {
    // Diagonal elements
    for (int i = 0; i < n; ++i) {
      trace_sum += D(i, i) * sigma(0);
    }
    
    // Off-diagonal elements
    for (int i = 0; i < (n - 1); ++i) {
      for (int j = (i + 1); j < n; ++j) {
        trace_sum += 2 * D(i, j) * sigma(std::abs(j - i));
      }
    }
    return trace_sum / n;
  } else {
    int l = diag_i - 1;
    double sum_l = 0.0;
    for (int i = 0; i < (n - l); ++i) {
      for (int k = 0; k < n; ++k) {
        sum_l += D(i, k) * sigma(std::abs(k - (i + l)));
      }
    }
    return sum_l / (n - (diag_i - 1));
  }
}

// [[Rcpp::export]]
double get_mean_autocov_D_Sigma_diagonal_i2(const arma::mat& D, const arma::vec& sigma, int diag_i) {
  int n = sigma.n_elem;
  double trace_sum = 0.0;
  
  if (diag_i == 1) {
    // Diagonal elements
    for (int i = 0; i < n; ++i) {
      trace_sum += D(i, i) * sigma(0);
    }
    
    // Off-diagonal elements
    for (int i = 0; i < n; ++i) {
      for (int j = i + 1; j < n; ++j) {
        trace_sum += 2 * D(i, j) * sigma(j - i);
      }
    }
    return trace_sum / n;
  } else {
    int l = diag_i - 1;
    double sum_l = 0.0;
    for (int i = 0; i < n - l; ++i) {
      for (int k = 0; k < n; ++k) {
        sum_l += D(i, k) * sigma(std::abs(k - (i + l)));
      }
    }
    return sum_l / (n - l);
  }
}





// 
// [[Rcpp::export]]
arma::mat get_approx_wv_based_on_I_minus_H_Sigma_cpp_2(const arma::vec& vec_autocov, const arma::mat& D) {
  int n = vec_autocov.n_elem;
  int max_J = std::floor(std::log2(n)) - 1;
  arma::vec tau_vec = compute_power_of_a_base_from_1(2, max_J);
  int num_points = max_J +1 ;// max_J + 1 
  // Create a sequence from 1 to n with length `num_points`
  arma::vec seq = arma::linspace<arma::vec>(1, n, num_points);
  arma::uvec indices = arma::conv_to<arma::uvec>::from(arma::round(seq));

  // create vector where we compute the value of mean autocov of D Sigma for the indices
  arma::vec vec_mean_autocov_I_minus_H_points_to_compute(indices.n_elem, fill::zeros);
  for (arma::uword i = 0; i < indices.n_elem; ++i) {
    int indice_i = indices(i);
    vec_mean_autocov_I_minus_H_points_to_compute(i) =  get_mean_autocov_D_Sigma_diagonal_i2(D, vec_autocov, indice_i);
  }
  // compute errors at these indices
  arma::vec errors = vec_mean_autocov_I_minus_H_points_to_compute - vec_autocov.elem(indices-1);
  
  //  Perform linear interpolation of the error over the entire range
  arma::vec xout = arma::regspace<arma::vec>(1, 1, n);
  arma::vec interpolated_errors =  linear_interp_cpp(indices, errors, xout);
  // correct
  arma::vec vec_autocov_approx = vec_autocov + interpolated_errors;
  arma::vec wv_approx_last_three_scales = autocovariance_to_wv_last_three_scales(vec_autocov_approx, tau_vec);
  arma::vec wv_on_autocov = autocovariance_to_wv(vec_autocov, tau_vec.subvec(0, max_J-4));
  
  // get last index
  // int last_index = tau_vec.n_elem;
  // 
  // //  change the last three scales
  // wv_on_autocov.subvec(last_index - 3 , last_index - 1) = wv_approx.subvec(last_index-3, last_index - 1);
  // 
  //   return wv_on_autocov;
  return(arma::join_vert(wv_on_autocov, wv_approx_last_three_scales));
  // return(wv_on_autocov);
}









/*** R
# n = 1000
# X = gmwmx::create_A_matrix(t_nogap = 1:n, n_seasonal = 2, jumps = NULL)
# H = X%*% solve(t(X)%*% X)%*% t(X)
# D = diag(n)- H
# max_J = floor(log2(n))-1
# tau_vec = 2^(1:max_J)
# sigma2_plp = 20
# d= .3
# vec_autocov = powerlaw_autocovariance(theta = c(sigma2_plp, d), n = n)
# Sigma = toeplitz(as.vector(vec_autocov))
# D_Sigma = D%*% Sigma
# mean_autocov_D_Sigma = mean_all_upper_diagonals(D_Sigma)
# # get_mean_autocov_D_Sigma_diagonal_i(D = D, sigma = Sigma[1, ], diag_i = 50)
# # mean_autocov_D_Sigma[50]
# D_Sigma_D = D_Sigma %*%D
# mean_autocov_D_Sigma_D = mean_all_upper_diagonals(D_Sigma_D)
# wv_Sigma = autocovariance_to_wv(acf = vec_autocov, tau = tau_vec)
# wv_D_Sigma = autocovariance_to_wv(acf = mean_autocov_D_Sigma, tau = tau_vec)
# wv_D_Sigma_D = autocovariance_to_wv(acf = mean_autocov_D_Sigma_D, tau = tau_vec)
# wv_theo_approx = get_approx_wv_based_on_I_minus_H_Sigma_cpp_2(vec_autocov = vec_autocov, D = D)
# plot(x = tau_vec, y = wv_D_Sigma_D, log="xy", type="l")
# lines(x = tau_vec, y = wv_D_Sigma, col="orange")
# lines(x = tau_vec, y = wv_theo_approx, col="red")
# lines(x = tau_vec, y = wv_Sigma, col="green")
# 
# 
# microbenchmark::microbenchmark(get_mean_autocov_D_Sigma_diagonal_i(D = D, sigma = vec_autocov, diag_i = 126),
#                                get_mean_autocov_D_Sigma_diagonal_i2(D = D, sigma = vec_autocov, diag_i = 126))
# 
# microbenchmark::microbenchmark(autocovariance_to_wv(acf = vec_autocov, tau_vec),
#                                autocovariance_to_wv_last_three_scales(acf = vec_autocov, tau_vec))
# 
# test = get_approx_wv_based_on_I_minus_H_Sigma(vec_autocov = vec_autocov, X = X, D = D, Sigma = Sigma)
# as.vector(test)
# DSigma = D%*% Sigma
# vec_mean_D_Sigma = mean_all_upper_diagonals(DSigma)
# 
# 
# max_J = floor(log2(n))-1
# tau_vec = 2^(1:max_J)
# # scaling_n_to_compute = 10
# # num_points = n/scaling_n_to_compute
# num_points = floor(log2(n))
# # num_points = 10
# # Indices of equally spaced points
# indices <- round(seq(1, n, length.out = num_points))
# # indices = c(1, n)
# vec_mean_autocov_I_minus_H_points_to_compute = vector(length = length(indices), mode = "numeric")
# # compute mean autocov of D * Sigma for just a few indices
# for(i in seq(length(indices))){
#   
#   # get index of mean autocov to compute
#   indice_i = indices[i]
# 
#   if(indice_i == 1){
#     vec_mean_autocov_I_minus_H_points_to_compute[i] = sum(D* Sigma) / n
#   }else if(indice_i == n){
#     vec_mean_autocov_I_minus_H_points_to_compute[i] = sum(D[1,] * Sigma[n,]) 
#     # vec_mean_per_diag_on_D_Sigma[n]
#   }else{
#     submat1 = D[(1:(n-indice_i+1)), ]
#     submat2 = Sigma[(indice_i:n), ]
#     # dim(submat1)
#     # dim(submat2)
#     vec_mean_autocov_I_minus_H_points_to_compute[i] =  sum(submat1 * submat2) / (n - indice_i+1)
#   }
# }
# # all.equal(vec_mean_per_diag_on_D_Sigma[indices], vec_mean_autocov_I_minus_H_points_to_compute)
# 
# errors <-  vec_mean_autocov_I_minus_H_points_to_compute - vec_autocov[indices] 
# 
# # Perform linear interpolation of the error over the entire range
# interpolated_errors<- linear_interp_cpp(x = indices, y=errors, xout = 1:n)
# 
# 
# # verify
# # all.equal(test, interpolated_errors)
# # Apply the correction to the approximate vector
# vec_autocov_approx <- vec_autocov + interpolated_errors
# 
# # compute wv on this vector of autocovariance
# wv_approx = autocovariance_to_wv(vec_autocov_approx, tau =tau_vec )
# wv_on_autocov = autocovariance_to_wv(vec_autocov, tau=tau_vec)
# # replace the last two scales with the aprox
# last_index = length(tau_vec)
# wv_on_autocov[(last_index-1):last_index] = wv_approx[(last_index-1):last_index]
# wv_on_autocov
# test
# compute_power_of_a_base_from_1(2, 5)
# timesTwo(42)
*/
