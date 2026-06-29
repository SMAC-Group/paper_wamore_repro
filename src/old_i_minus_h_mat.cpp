#include <numeric>
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;



// [[Rcpp::export]]
arma::mat compute_D_Sigma_D(arma::mat D, arma::mat Sigma){
  int n = D.n_cols;
  
  // create matrix
  arma::mat res = arma::zeros<arma::mat>(n, n);
  
  // Fill the diagonal elements
  for (int i = 0; i < n; ++i) {
    double val=0;
    for(int j = 0; j < n; ++j){
      for(int k = 0; k < n; ++k){
        val += D(i, j) * D(i, k) * Sigma(j,k);
      }
    }
    res(i, i) = val; 
  }
  
  // Fill the off-diagonal elements
  for (int i = 0; i < n; ++i) {
    for (int j = i; j < n; ++j) {
        double val=0;
        for(int k = 0; k < n; ++k){
          for(int l = 0; l < n; ++l){
            val += D(i, k) * D(j, l) * Sigma(k,l);
          }
        }
        res(i, j) = res(j,i) = val; // You can change the values being assigned here
      // }
    }
  }
  
  
  return(res);


}



// [[Rcpp::export]]
arma::mat compute_D_Sigma_D_2(const arma::mat& D, const arma::mat& Sigma) {
  int n = D.n_cols;
  
  // Create the result matrix
  arma::mat res = arma::zeros<arma::mat>(n, n);
  
  // Fill the diagonal and off-diagonal elements
  for (int i = 0; i < n; ++i) {
    for (int j = i; j < n; ++j) {
      double val = 0;
      for (int k = 0; k < n; ++k) {
        for (int l = 0; l < n; ++l) {
          val += D(i, k) * D(j, l) * Sigma(k, l);
        }
      }
      res(i, j) = val;
      if (i != j) {
        res(j, i) = val;  // Exploit symmetry
      }
    }
  }
  
  return res;
}

// [[Rcpp::export]]
arma::mat compute_D_Sigma_D_3(const arma::mat& D, const arma::mat& Sigma) {
  // Compute the intermediate product D * Sigma
  arma::mat D_Sigma = D * Sigma;
  
  // Compute the final product (D * Sigma) * D^T
  arma::mat result = D_Sigma * D;
  return(result);
}



// // [[Rcpp::export]]
// arma::vec get_mean_per_diag_I_minus_H_Sigma_cpp(const arma::mat& mat_I_minus_H, const arma::mat& mat_Sigma) {
//   // Get n
//   int n = mat_I_minus_H.n_rows;
//   
//   // Create vector to store the mean autocovariance per diagonal
//   arma::vec vec_mean_autocov_per_diag(n, arma::fill::zeros);
//   
//   for (int i = 0; i < n; ++i) {
//     // Create shift matrix
//     arma::mat shift_mat = arma::zeros<arma::mat>(n, n);
//     shift_mat.diag(-i) = arma::ones<arma::vec>(n - i);
//     
//     // Intermediate matrix multiplication
//     arma::mat mat_inter = shift_mat * mat_I_minus_H;
//     
//     // Compute mean autocovariance for the current diagonal
//     vec_mean_autocov_per_diag(i) = arma::accu(mat_inter % mat_Sigma) / (n - i);
//   }
//   
//   return vec_mean_autocov_per_diag;
// }




// [[Rcpp::export]]
arma::vec get_mean_per_diag_I_minus_H_Sigma_cpp(const arma::mat& mat_I_minus_H, const arma::mat& mat_Sigma) {
  // Get n
  int n = mat_I_minus_H.n_rows;
  
  // Create vector
  arma::vec vec_mean_autocov_per_diag(n, arma::fill::zeros);
  
  for (int i = 0; i < n; ++i) {
    // Compute the sum and mean for the current diagonal
    // vec_mean_autocov_per_diag(i) = arma::accu(% ) / (n-i);
    arma::mat sub_I_minus_H =  mat_I_minus_H.submat(0, 0, n - i - 1, n - 1) ;
    arma::mat sub_Sigma = mat_Sigma.submat(i, 0, n - 1, n - 1);
    vec_mean_autocov_per_diag(i) = arma::accu(sub_I_minus_H % sub_Sigma) / (n - i);
  }
  
  return vec_mean_autocov_per_diag;
}

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::export]]
arma::vec get_mean_per_diag_I_minus_H_Sigma_cpp_2(const arma::mat& mat_I_minus_H, const arma::mat& mat_Sigma) {
  // Get n
  int n = mat_I_minus_H.n_rows;
  
  // Create vector
  arma::vec vec_mean_autocov_per_diag(n, arma::fill::zeros);
  
  for (int i = 0; i < n; ++i) {
    // Compute the sum and mean for the current diagonal
    double sum_val = 0.0;
    int count = n - i;
    
    for (int j = 0; j < count; ++j) {
      for (int k = 0; k < n; ++k) {
        sum_val += mat_I_minus_H(j, k) * mat_Sigma(i + j, k);
      }
    }
    
    vec_mean_autocov_per_diag(i) = sum_val / count;
  }
  
  return vec_mean_autocov_per_diag;
}




// [[Rcpp::export]]
arma::vec get_mean_per_diag_I_minus_H_Sigma_cpp_3(const arma::mat& mat_I_minus_H, const arma::mat& mat_Sigma) {
  // Get n
  int n = mat_I_minus_H.n_rows;
  
  // Create vector
  arma::vec vec_mean_autocov_per_diag(n, arma::fill::zeros);
  
  for (int i = 0; i < n; ++i) {
    // Compute the sum and mean for the current diagonal
    vec_mean_autocov_per_diag(i) = arma::accu( mat_I_minus_H.submat(0, 0, n - i - 1, n - 1) % mat_Sigma.submat(i, 0, n - 1, n - 1)) / (n-i);
  }
  return vec_mean_autocov_per_diag;
}




// [[Rcpp::export]]
arma::vec get_mean_per_diag_I_minus_H_Sigma_cpp_4(const arma::mat& mat_I_minus_H, const arma::mat& mat_Sigma) {
  // Get n
  int n = mat_I_minus_H.n_rows;
  
  // get max J
  int max_j = std::floor(log2(n))-1;
  
  // get max mean autocov to get
  int max_index_mean_autocov_to_compute = 2 * std::pow(2, max_j - 1) - 1;
  
  // Create vector
  arma::vec vec_mean_autocov_per_diag((max_index_mean_autocov_to_compute + 1), arma::fill::zeros);
  
  for (int i = 0; i <= max_index_mean_autocov_to_compute; ++i) {
    // Compute the sum and mean for the current diagonal
    vec_mean_autocov_per_diag(i) = arma::accu( mat_I_minus_H.submat(0, 0, n - i - 1, n - 1) % mat_Sigma.submat(i, 0, n - 1, n - 1)) / (n-i);
  }
  return vec_mean_autocov_per_diag;
}





/*** R



n = 1000
set.seed(123)
A <- matrix(rnorm(n * n), nrow = n, ncol = n)
D <- (A + t(A)) / 2
B <- matrix(rnorm(n * n), nrow = n, ncol = n)
Sigma <- (B + t(B)) / 2
# get_mean_per_diag_I_minus_H_Sigma_cpp_3(mat_I_minus_H = D, mat_Sigma = Sigma)
# 
# all.equal(get_mean_per_diag_I_minus_H_Sigma_cpp(mat_I_minus_H = D, mat_Sigma = Sigma),
#           mean_all_upper_diagonals(D%*%Sigma))
# 
# all.equal(get_mean_per_diag_I_minus_H_Sigma_cpp(mat_I_minus_H = D, mat_Sigma = Sigma),
#           get_mean_per_diag_I_minus_H_Sigma_cpp_2(mat_I_minus_H = D, mat_Sigma = Sigma))
# 
# all.equal(get_mean_per_diag_I_minus_H_Sigma_cpp(mat_I_minus_H = D, mat_Sigma = Sigma),
#           get_mean_per_diag_I_minus_H_Sigma_cpp_3(mat_I_minus_H = D, mat_Sigma = Sigma))
# 
# 
# 
# microbenchmark::microbenchmark(mean_all_upper_diagonals(D%*%Sigma),
#                                get_mean_per_diag_I_minus_H_Sigma_cpp(mat_I_minus_H = D, mat_Sigma = Sigma),
#                                get_mean_per_diag_I_minus_H_Sigma_cpp_2(mat_I_minus_H = D, mat_Sigma = Sigma),
#                                get_mean_per_diag_I_minus_H_Sigma_cpp_3(mat_I_minus_H = D, mat_Sigma = Sigma),
#                                get_mean_per_diag_I_minus_H_Sigma_cpp_4(mat_I_minus_H = D, mat_Sigma = Sigma),
#                                times = 10)
# 
# max_j = floor(log2(n))-1
# tau_vec = 2^(1:max_j)
# all.equal(autocovariance_to_wv(get_mean_per_diag_I_minus_H_Sigma_cpp_3(mat_I_minus_H = D, mat_Sigma = Sigma), tau = tau_vec),
#           autocovariance_to_wv(get_mean_per_diag_I_minus_H_Sigma_cpp_4(mat_I_minus_H = D, mat_Sigma = Sigma), tau = tau_vec))
# 

microbenchmark::microbenchmark(mean_all_upper_diagonals(D%*%Sigma),
                               get_mean_per_diag_I_minus_H_Sigma_cpp_4(mat_I_minus_H = D, mat_Sigma = Sigma), times = 10)

# mat_IH = matrix(1:(n^2), ncol=n)
# mat_S = matrix(1:(n^2), ncol=n)
# mat_prod = mat_IH %*% mat_S
# mat_prod
# vec_mean_diag = mean_all_diagonals(mat_prod)
# vec_mean_diag
# shift_mat = matrix(0, ncol=n, nrow=n)
# mgcv::sdiag(shift_mat, k = -1) = 1
# shift_mat
# shift_mat %*% mat_IH
# test = shift_mat %*% mat_IH  * mat_S
# sum(test) / 4
# sum(mat_IH * mat_S) / n
# 
# get_mean_per_diag_I_minus_H_Sigma_cpp(mat_I_minus_H = mat_IH, mat_Sigma = mat_S)
# get_mean_per_diag_I_minus_H_Sigma(mat_I_minus_H = mat_IH, mat_Sigma = mat_S)
# 


# 
# test1 = D%*%Sigma %*% D
# 
# test2 = compute_D_Sigma_D(D, Sigma = Sigma)
# test3 = compute_D_Sigma_D_2(D, Sigma)
# test4 = compute_D_Sigma_D_3(D, Sigma)
# all.equal(test1, test2)
# all.equal(test1, test3)
# all.equal(test1, test4)
# 
# library(microbenchmark)
# 
# microbenchmark(D%*%Sigma %*% D,
#                compute_D_Sigma_D(D, Sigma = Sigma),compute_D_Sigma_D_2(D, Sigma),compute_D_Sigma_D_3(D, Sigma), times = 10)






*/