#include <numeric>
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;




// Function to calculate mean of all diagonals of a matrix
// [[Rcpp::export]]
arma::vec sum_all_upper_diagonals(const arma::mat& matrix) {
  
  // Ensure that the input is a square matrix
  if (matrix.n_rows != matrix.n_cols) {
    throw std::invalid_argument("Input must be a square matrix");
  }
  
  // Get the size of the matrix
  int size = matrix.n_rows;
  
  // Vector to store mean values for each diagonal
  arma::vec diagonal_sums(size, arma::fill::zeros);
  
  // Iterate over each diagonal
  for (int i = 0; i < size; ++i) {
    arma::vec diagonal_i = diagvec(matrix, i);
    double diagonal_sum = arma::accu(diagonal_i);
    diagonal_sums(i) = diagonal_sum;
  }
  
  return diagonal_sums;
}



// [[Rcpp::export]]
Rcpp::List pre_compute_quantities_on_D_cpp(const arma::mat& D) {
  // Extract dimensions
  arma::uword n = D.n_rows;
  
  // Initialize matrices
  arma::mat mat_D_q_term_1(n, n, arma::fill::zeros);
  arma::mat mat_D_q_term_2(n, n, arma::fill::zeros);
  
  for (arma::uword j = 1; j < n; ++j) {
    // Extract diagonal from D
    arma::vec diag_j = D.diag(j);
    // arma::vec cumsum_diag_j = arma::cumsum(diag_j);
    arma::vec rev_cumsum = arma::reverse(arma::cumsum(diag_j));
    
    // Save on mat q term 1
    mat_D_q_term_1(arma::span(0, n-j-1), j-1) = rev_cumsum;
    
    // Save on mat q term 2
    mat_D_q_term_2.diag(-j) = rev_cumsum;
    // mat_D_q_term_2(arma::span(j, n-1), n-j-1) = rev_cumsum;
  }
  
  // Add the first diagonal on mat_D_q_term_2
  mat_D_q_term_2.diag() = arma::reverse(arma::cumsum(D.diag()));
  
  // Compute the vector required for term 3
  arma::vec sum_on_sub_diag_of_D = sum_all_upper_diagonals(D);
  
  // Return the two matrices and the vector
  return Rcpp::List::create(
    Rcpp::Named("mat_D_q_term_1") = mat_D_q_term_1,
    Rcpp::Named("mat_D_q_term_2") = mat_D_q_term_2,
    Rcpp::Named("sum_on_sub_diag_of_D") = sum_on_sub_diag_of_D
  );
}



// [[Rcpp::export]]
arma::vec compute_all_mean_diag_fast_cpp(const arma::mat& mat_D_q_term_1, 
                                     const arma::mat& mat_D_q_term_2, 
                                     const arma::vec& sum_on_sub_diag_of_D, 
                                     const arma::vec& vec_autocov) {
  arma::uword n = vec_autocov.n_elem;
  arma::vec vec_mean_per_diag(n, arma::fill::zeros);
  
  for (arma::uword l = 0; l < n; ++l) {
    arma::uword m = n - l;
    if (m == 1) {
      double term_2 = 0.0;
      for (arma::uword j = 0; j <= l; ++j) {
        term_2 += mat_D_q_term_2(l, j) * vec_autocov(j);
      }
      vec_mean_per_diag(l) = term_2 / static_cast<double>(n - l);
    } else {
      double term_1 = 0.0;
      for (arma::uword j = 1; j < m; ++j) {
        term_1 += vec_autocov(l + j) * mat_D_q_term_1(l, j - 1);
      }
      
      double term_2 = 0.0;
      for (arma::uword j = 0; j <= l; ++j) {
        term_2 += mat_D_q_term_2(l, j) * vec_autocov(j);
      }
      
      double term_3 = 0.0;
      for (arma::uword j = 1; j < m; ++j) {
        term_3 += vec_autocov(j) * sum_on_sub_diag_of_D(l + j);
      }
      
      vec_mean_per_diag(l) = (term_1 + term_2 + term_3) / static_cast<double>(n - l);
    }
  }
  
  return vec_mean_per_diag;
}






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
arma::vec round_vec_cpp(arma::vec vec){
  return(arma::round(vec));
}

// [[Rcpp::export]]
arma::vec compute_all_mean_diag_fast_w_linear_interp_cpp(const arma::mat& mat_D_q_term_1, 
                                                     const arma::mat& mat_D_q_term_2, 
                                                     const arma::vec& sum_on_sub_diag_of_D, 
                                                     const arma::vec& vec_autocov,
                                                     std::string approx_type="3") {
  
  int n = vec_autocov.n_elem;
  int num_points = 0;
  
  if(approx_type == "1"){
    num_points = std::floor(std::log2(n));
  }else if(approx_type == "2"){
    num_points = std::floor(std::log2(n)) * 2;
  }else if(approx_type == "3"){
    num_points = std::floor(std::log2(n)) * 3;
  }else if(approx_type == "all"){
    num_points = n; 
  } else {
    Rcpp::stop("Invalid approx_type argument. Must be '1', '2', '3', or 'all'.");
  }
  
  // Create a sequence from 1 to n with length `num_points`
  arma::vec seq = arma::round(arma::linspace(1, n, num_points))-1;
  arma::uvec indices_l_values = arma::conv_to<arma::uvec>::from(seq);

  arma::vec vec_values_at_indices(indices_l_values.n_elem, arma::fill::zeros);
  // 
  for (arma::uword l_index = 0; l_index < indices_l_values.n_elem; ++l_index) {
    int l = indices_l_values[l_index];
    int m = n - l;
    if (m == 1) {
      double term_2 = 0.0;
      for (int j = 0; j <= l; ++j) {
        term_2 += mat_D_q_term_2(l, j) * vec_autocov[std::abs(-j)];
      }
      vec_values_at_indices[l_index] = term_2 / (n - l);
    } else {
      double term_1 = 0.0;
      for (int j = 1; j < m; ++j) {
        term_1 += vec_autocov[std::abs(-l - j)] * mat_D_q_term_1(l, j-1);
      }
      double term_2 = 0.0;
      for (int j = 0; j <= l; ++j) {
        term_2 += mat_D_q_term_2(l, j) * vec_autocov[std::abs(-j)];
      }
      double term_3 = 0.0;
      for (int j = 1; j < m; ++j) {
        term_3 += vec_autocov[std::abs(j)] * sum_on_sub_diag_of_D[j + l];
      }
      vec_values_at_indices[l_index] = (term_1 + term_2 + term_3) / (n - l);
    }
  }
  // 
  arma::vec errors = vec_values_at_indices - vec_autocov.elem(indices_l_values);

  //  Perform linear interpolation of the error over the entire range
  arma::vec xout =arma::regspace<arma::vec>(1, 1, n);
  arma::vec interpolated_errors =  linear_interp_cpp(indices_l_values+1, errors, xout );
  // correct vector
  arma::vec vec_autocov_approx = vec_autocov + interpolated_errors;
  // output 
  return vec_autocov_approx;
}






// [[Rcpp::export]]
Rcpp::List pre_compute_quantities_on_D_only_required_cpp(const arma::mat& D, std::string approx_type="3") {
  // extract dimensions
  int n = D.n_rows;
  
  // compute number of points
  int num_points = 0;
  
  if(approx_type == "1"){
    num_points = std::floor(std::log2(n));
  }else if(approx_type == "2"){
    num_points = std::floor(std::log2(n)) * 2;
  }else if(approx_type == "3"){
    num_points = std::floor(std::log2(n)) * 3;
  }else if(approx_type == "all"){
    num_points = n; 
  } else {
    Rcpp::stop("Invalid approx_type argument. Must be '1', '2', '3', or 'all'.");
  }

  // Create a sequence from 1 to n with length `num_points`
  arma::vec seq = arma::round(arma::linspace(1, n, num_points))-1;
  arma::uvec indices_l_values = arma::conv_to<arma::uvec>::from(seq);  
  
  // Initialize matrices
  arma::mat mat_D_q_term_1_new = arma::zeros(num_points, n);
  arma::mat mat_D_q_term_2_new = arma::zeros(num_points, n);
  
  // Fill matrices
  for (int j = 0; j < n; ++j) {
    arma::vec diag_j = D.diag(j);
    for (size_t l_index = 0; l_index < indices_l_values.n_elem; ++l_index) {
      int l_value = indices_l_values[l_index];
      if (l_value >= j) {
        mat_D_q_term_2_new(l_index, l_value - j) = arma::sum(diag_j.subvec(0, n - l_value - 1));
      }
      if (l_value < diag_j.n_elem && (j > 0)) {
        mat_D_q_term_1_new(l_index, j-1) = arma::sum(diag_j.subvec(0, diag_j.n_elem - l_value - 1));
      }
    }
  }
  
  // Compute the vector required for term 3
  arma::vec sum_on_sub_diag_of_D = sum_all_upper_diagonals(D);
  
  // Return the two matrices and the vector
  return Rcpp::List::create(
    Rcpp::Named("mat_D_q_term_1") = mat_D_q_term_1_new,
    Rcpp::Named("mat_D_q_term_2") = mat_D_q_term_2_new,
    Rcpp::Named("sum_on_sub_diag_of_D") = sum_on_sub_diag_of_D
  );
}


// [[Rcpp::export]]
Rcpp::List pre_compute_quantities_on_D_only_required_smarter_cpp(const arma::mat& D, std::string approx_type="3") {
  // Extract dimensions
  int n = D.n_rows;
  
  // Compute number of points
  int num_points = 0;
  
  if (approx_type == "1") {
    num_points = std::floor(std::log2(n));
  } else if (approx_type == "2") {
    num_points = std::floor(std::log2(n)) * 2;
  } else if (approx_type == "3") {
    num_points = std::floor(std::log2(n)) * 3;
  } else if (approx_type == "all") {
    num_points = n; 
  } else {
    Rcpp::stop("Invalid approx_type argument. Must be '1', '2', '3', or 'all'.");
  }
  
  // Create a sequence from 1 to n with length `num_points`
  arma::vec seq = arma::round(arma::linspace(1, n, num_points)) - 1;
  arma::uvec indices_l_values = arma::conv_to<arma::uvec>::from(seq);  
  
  // Initialize matrices
  arma::mat mat_D_q_term_1_new = arma::zeros(num_points, n);
  arma::mat mat_D_q_term_2_new = arma::zeros(num_points, n);
  
  // Fill matrices
  for (int j = 0; j < n; ++j) {
    arma::vec diag_j = D.diag(j);
    arma::vec cumsum_diag_j = arma::cumsum(diag_j); // Compute cumulative sum of diag_j
    
    for (size_t l_index = 0; l_index < indices_l_values.n_elem; ++l_index) {
      int l_value = indices_l_values[l_index];
      
      if (l_value >= j) {
        mat_D_q_term_2_new(l_index, l_value - j) = cumsum_diag_j(n - l_value - 1);
      }
      
      if (l_value < diag_j.n_elem && (j > 0)) {
        mat_D_q_term_1_new(l_index, j-1) = cumsum_diag_j(diag_j.n_elem - l_value - 1);
      }
    }
  }
  
  // Compute the vector required for term 3
  arma::vec sum_on_sub_diag_of_D = sum_all_upper_diagonals(D);
  
  // Return the two matrices and the vector
  return Rcpp::List::create(
    Rcpp::Named("mat_D_q_term_1") = mat_D_q_term_1_new,
    Rcpp::Named("mat_D_q_term_2") = mat_D_q_term_2_new,
    Rcpp::Named("sum_on_sub_diag_of_D") = sum_on_sub_diag_of_D
  );
}




// [[Rcpp::export]]
arma::vec compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(const arma::mat& mat_D_q_term_1, 
                                                         const arma::mat& mat_D_q_term_2, 
                                                         const arma::vec& sum_on_sub_diag_of_D, 
                                                         const arma::vec& vec_autocov,
                                                         std::string approx_type="3") {
  
  int n = vec_autocov.n_elem;
  int num_points = 0;
  
  if(approx_type == "1"){
    num_points = std::floor(std::log2(n));
  }else if(approx_type == "2"){
    num_points = std::floor(std::log2(n)) * 2;
  }else if(approx_type == "3"){
    num_points = std::floor(std::log2(n)) * 3;
  }else if(approx_type == "all"){
    num_points = n; 
  } else {
    Rcpp::stop("Invalid approx_type argument. Must be '1', '2', '3', or 'all'.");
  }
  
  // Create a sequence from 1 to n with length `num_points`
  arma::vec seq = arma::round(arma::linspace(1, n, num_points))-1;
  arma::uvec indices_l_values = arma::conv_to<arma::uvec>::from(seq);
  
  arma::vec vec_values_at_indices(indices_l_values.n_elem, arma::fill::zeros);
  // 
  for (arma::uword l_index = 0; l_index < indices_l_values.n_elem; ++l_index) {
    int l = indices_l_values[l_index];
    int m = n - l;
    if (m == 1) {
      double term_2 = 0.0;
      for (int j = 0; j <= l; ++j) {
        term_2 += mat_D_q_term_2(l_index, j) * vec_autocov[std::abs(-j)];
      }
      vec_values_at_indices[l_index] = term_2 / (n - l);
    } else {
      double term_1 = 0.0;
      for (int j = 1; j < m; ++j) {
        term_1 += vec_autocov[std::abs(-l - j)] * mat_D_q_term_1(l_index, j-1);
      }
      double term_2 = 0.0;
      for (int j = 0; j <= l; ++j) {
        term_2 += mat_D_q_term_2(l_index, j) * vec_autocov[std::abs(-j)];
      }
      double term_3 = 0.0;
      for (int j = 1; j < m; ++j) {
        term_3 += vec_autocov[std::abs(j)] * sum_on_sub_diag_of_D[j + l];
      }
      vec_values_at_indices[l_index] = (term_1 + term_2 + term_3) / (n - l);
    }
  }
  // 
  arma::vec errors = vec_values_at_indices - vec_autocov.elem(indices_l_values);
  
  //  Perform linear interpolation of the error over the entire range
  arma::vec xout =arma::regspace<arma::vec>(1, 1, n);
  arma::vec interpolated_errors =  linear_interp_cpp(indices_l_values+1, errors, xout );
  // correct vector
  arma::vec vec_autocov_approx = vec_autocov + interpolated_errors;
  // output 
  return vec_autocov_approx;
}




/*** R
# Rcpp::sourceCpp("src/powerlaw_autocovariance.cpp")
# n = 500
# max_J = floor(log2(n))-1
# tau_vec = 2^(1:max_J)
# X = gmwmx::create_A_matrix(t_nogap = 1:n, n_seasonal = 2, jumps = NULL)
# H = X%*% solve(t(X)%*% X)%*% t(X)
# D = diag(n)- H
# vec_autocov = powerlaw_autocovariance(theta = c(5, .2), n=n)
# # 
# 
# 
# 
# 
# pre_compute_quantities_on_D = function(D){
#   # extract dimensions
#   n = dim(D)[1]
#   
#   # for term 1 and term 2, compute and create matrix in the same time
#   mat_D_q_term_1 = matrix(0, ncol=n, nrow = n)
#   mat_D_q_term_2 = matrix(0, ncol=n , nrow=n)
#   
#   
#   for(j in 1:(n-1)){
#     # j=1
#     # extract diag from D
#     diag_j = mgcv::sdiag(D, k = j)
#     cumsum_diag_j = cumsum(diag_j)
#     rev_cumsum = rev(cumsum_diag_j)
#     # save on mat q term 1
#     mat_D_q_term_1[1:(n-j),j] = rev_cumsum
#     # save on mat Q term 2
#     mgcv::sdiag(mat_D_q_term_2, k = -j) = rev_cumsum
#   }
#   # just add the first diag on mat_D_q_term_2_2
#   mgcv::sdiag(mat_D_q_term_2, k = 0) =  rev(cumsum(diag(D)))
#   
#   # compute the vector required for term 3
#   sum_on_sub_diag_of_D = sum_all_upper_diagonals(D)
#   
#   # return the two matrices and the vector
#   list_ret = list("mat_D_q_term_1"= mat_D_q_term_1,
#                   "mat_D_q_term_2"= mat_D_q_term_2,
#                   "sum_on_sub_diag_of_D"= sum_on_sub_diag_of_D  )
#   return(list_ret)
# }
# 
# all_quantities_D = pre_compute_quantities_on_D(D)
# mat_D_q_term_1_sub = all_quantities_D$mat_D_q_term_1[indices_l_values+1,]
# mat_D_q_term_2_sub = all_quantities_D$mat_D_q_term_2[indices_l_values+1,]
# 
# # all.equal(mat_D_q_term_1_new,mat_D_q_term_1_sub)
# # all.equal(mat_D_q_term_2_new, mat_D_q_term_2_sub)
# 
# pre_compute_quantities_on_D_only_required = function(D){
#   # extract dimensions
#   n = dim(D)[1]
# 
#   # compute number of points
#   num_points = floor( log2(n))*3
#   indices_l_values <- round_vec_cpp(seq(1, n, length.out = num_points))-1
# 
#   # for term 1 and term 2, compute and create matrix in the same time
#   mat_D_q_term_1_new = matrix(0, ncol=n, nrow = num_points)
#   mat_D_q_term_2_new = matrix(0, ncol=n , nrow=num_points)
# 
#   for(j in 0:(n-1)){
#     # j=0
#     # extract diag from D
#     diag_j = mgcv::sdiag(D, k = j) # this is a vector
#     # iterate over the l value for which we want to compute
#     for(l_index in 1:(length(indices_l_values))){
#       # l_index=1
#       l_value = indices_l_values[l_index] # this is a vector of indices
#       if(l_value >= j){
#         mat_D_q_term_2_new[l_index, l_value-j + 1] = sum(diag_j[1:(n-l_value)])
#       }
#       if(l_value < length(diag_j) && (j>0)){
#         mat_D_q_term_1_new[l_index,j] = sum(diag_j[1:(length(diag_j)-l_value)])
#       }
#     }
# 
#   }
#   # all.equal(mat_D_q_term_1_new,mat_D_q_term_1_sub)
#   # all.equal(mat_D_q_term_2_new, mat_D_q_term_2_sub)
# 
#   # compute the vector required for term 3
#   sum_on_sub_diag_of_D = sum_all_upper_diagonals(D)
# 
#   # return the two matrices and the vector
#   list_ret = list("mat_D_q_term_1"= mat_D_q_term_1_new,
#                   "mat_D_q_term_2"= mat_D_q_term_2_new,
#                   "sum_on_sub_diag_of_D"= sum_on_sub_diag_of_D  )
#   return(list_ret)
# }
# 
# 
# 
# res_r = pre_compute_quantities_on_D_only_required(D)
# res_cpp = pre_compute_quantities_on_D_only_required_cpp(D)
# all.equal(res_r, res_cpp)
# 
# 
# 
# all_quantities_D = pre_compute_quantities_on_D(D)
# vec_autocov_approx_1 = compute_all_mean_diag_fast_w_linear_interp_cpp(mat_D_q_term_1 = all_quantities_D$mat_D_q_term_1,
#                                                                     mat_D_q_term_2 = all_quantities_D$mat_D_q_term_2, 
#                                                                     sum_on_sub_diag_of_D = all_quantities_D$sum_on_sub_diag_of_D, 
#                                                                     vec_autocov = vec_autocov,approx_type = "3")
# 
# 
# all_quantities_D_sub = pre_compute_quantities_on_D_only_required_cpp(D, approx_type ="3")
# vec_autocov_approx_2 = compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(mat_D_q_term_1 = all_quantities_D_sub$mat_D_q_term_1,
#                                                                       mat_D_q_term_2 = all_quantities_D_sub$mat_D_q_term_2, 
#                                                                       sum_on_sub_diag_of_D = all_quantities_D_sub$sum_on_sub_diag_of_D, 
#                                                                       vec_autocov = vec_autocov,
#                                                                       approx_type = "3")
# 
# 
# all.equal(vec_autocov_approx_1, vec_autocov_approx_2)
# 

# 
# # compare timing
# microbenchmark::microbenchmark(pre_compute_quantities_on_D_cpp(D),
#                                pre_compute_quantities_on_D_only_required_cpp(D), times = 10)
# 


*/



/*** R

# n=100
# X = gmwmx::create_A_matrix(t_nogap = 1:n, jumps = NULL, n_seasonal = 2)
# D = diag(n)- X %*% solve(t(X ) %*% X) %*% t(X)
# # microbenchmark::microbenchmark(res2 = pre_compute_quantities_on_D_cpp(D), times = 10, unit = "s")
# pre_compute_quantities_on_D = function(D){
#   # extract dimensions
#   n = dim(D)[1]
# 
#   # for term 1 and term 2, compute and create matrix in the same time
#   mat_D_q_term_1 = matrix(0, ncol=n, nrow = n)
#   mat_D_q_term_2 = matrix(0, ncol=n , nrow=n)
# 
# 
#   for(j in 1:(n-1)){
#     # j=1
#     # extract diag from D
#     diag_j = mgcv::sdiag(D, k = j)
#     cumsum_diag_j = cumsum(diag_j)
#     rev_cumsum = rev(cumsum_diag_j)
#     # save on mat q term 1
#     mat_D_q_term_1[1:(n-j),j] = rev_cumsum
#     # save on mat Q term 2
#     mgcv::sdiag(mat_D_q_term_2, k = -j) = rev_cumsum
#   }
#   # just add the first diag on mat_D_q_term_2_2
#   mgcv::sdiag(mat_D_q_term_2, k = 0) =  rev(cumsum(diag(D)))
# 
#   # compute the vector required for term 3
#   sum_on_sub_diag_of_D = sum_all_upper_diagonals(D)
# 
#   # return the two matrices and the vector
#   list_ret = list("mat_D_q_term_1"= mat_D_q_term_1,
#                   "mat_D_q_term_2"= mat_D_q_term_2,
#                   "sum_on_sub_diag_of_D"= sum_on_sub_diag_of_D  )
#   return(list_ret)
# }
# 
# res1 = pre_compute_quantities_on_D(D)
# res2 = pre_compute_quantities_on_D_cpp(D)
# 
# # check mat 1
# mat_test_1 = res1$mat_D_q_term_1
# mat_test_2 = res2$mat_D_q_term_1
# all.equal(mat_test_1, mat_test_2)
# 
# # check mat 2
# mat_test_3 = res1$mat_D_q_term_2
# mat_test_4 = res2$mat_D_q_term_2
# all.equal(mat_test_3, mat_test_4)
# 
# # check vector
# all.equal(res1$sum_on_sub_diag_of_D, res2$sum_on_sub_diag_of_D)
# 
# microbenchmark::microbenchmark(res1 = pre_compute_quantities_on_D(D),
#                                res2 = pre_compute_quantities_on_D_cpp(D))
# 
# 
# 
# 
# 
# compute_all_mean_diag_fast = function(mat_D_q_term_1, mat_D_q_term_2, sum_on_sub_diag_of_D, vec_autocov){
#   n = length(vec_autocov)
#   vec_mean_per_diag = vector(mode = "numeric", length = n)
#   for(l in 0:(n-1)){
#     # l = n-1
#     m = n-l
#     if(m == 1){
#       term_2 = 0
#       for(j in 0:l){
#         term_2 = term_2 + mat_D_q_term_2[l+1, j+1] * vec_autocov[abs(-j)+1]
#       }
#       vec_mean_per_diag[l+1] = term_2 / (n-l)
#     }else{
#       term_1 = 0
#       for(j in 1:(m-1)){
#         term_1 = term_1 + vec_autocov[abs(-l-j)+1] * mat_D_q_term_1[l+1, j]
#       }
#       term_2 = 0
#       for(j in 0:l){
#         term_2 = term_2 + mat_D_q_term_2[l+1, j+1] * vec_autocov[abs(-j)+1]
#       }
#       term_3 = 0
#       for(j in 1:(m-1)){
#         term_3 = term_3 + vec_autocov[abs(j)+1]* sum_on_sub_diag_of_D[j +l+1] 
#       }
#       vec_mean_per_diag[l+1] = (term_1 + term_2 + term_3) / (n-l)
#     }
#     
#   }
#   return(vec_mean_per_diag)
# }
# 
# quantities_D = pre_compute_quantities_on_D_cpp(D)
# vec_autocov=powerlaw_autocovariance(theta = c(3, .2), n = n)
# 
# res1 = compute_all_mean_diag_fast(mat_D_q_term_1 = quantities_D$mat_D_q_term_1, mat_D_q_term_2 = quantities_D$mat_D_q_term_2, sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D, vec_autocov =vec_autocov )
# res2 = compute_all_mean_diag_fast_cpp(mat_D_q_term_1 = quantities_D$mat_D_q_term_1, mat_D_q_term_2 = quantities_D$mat_D_q_term_2, sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D, vec_autocov =vec_autocov )
# 
# all.equal(as.vector(res1), as.vector(res2))
# microbenchmark::microbenchmark(res1 = compute_all_mean_diag_fast(mat_D_q_term_1 = quantities_D$mat_D_q_term_1, mat_D_q_term_2 = quantities_D$mat_D_q_term_2, sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D, vec_autocov =vec_autocov ),
#                                res2 = compute_all_mean_diag_fast_cpp(mat_D_q_term_1 = quantities_D$mat_D_q_term_1, mat_D_q_term_2 = quantities_D$mat_D_q_term_2, sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D, vec_autocov =vec_autocov )
# )


*/
