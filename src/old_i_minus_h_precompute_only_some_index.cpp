#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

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
Rcpp::List pre_compute_quantities_on_D_only_required_cpp(const arma::mat& D) {
  // extract dimensions
  int n = D.n_rows;
  
  // compute number of points
  int num_points = std::floor(std::log2(n)) * 3;
  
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



/*** R

n = 500
max_J = floor(log2(n))-1
tau_vec = 2^(1:max_J)
X = gmwmx::create_A_matrix(t_nogap = 1:n, n_seasonal = 2, jumps = NULL)
H = X%*% solve(t(X)%*% X)%*% t(X)
D = diag(n)- H
vec_autocov = powerlaw_autocovariance(theta = c(5, .2), n=n)


pre_compute_quantities_on_D_only_required = function(D){
  # extract dimensions
  n = dim(D)[1]
  
  # compute number of points
  num_points = floor( log2(n))*3
  indices_l_values <- round_vec_cpp(seq(1, n, length.out = num_points))-1
  
  # for term 1 and term 2, compute and create matrix in the same time
  mat_D_q_term_1_new = matrix(0, ncol=n, nrow = num_points)
  mat_D_q_term_2_new = matrix(0, ncol=n , nrow=num_points)
  
  for(j in 0:(n-1)){
    # j=0
    # extract diag from D
    diag_j = mgcv::sdiag(D, k = j) # this is a vector
    # FILL UP MATRIX d Q TERM 2
    for(l_index in 1:(length(indices_l_values))){
      # l_index=1
      l_value = indices_l_values[l_index] # this is a vector of indices
      if(l_value >= j){
        mat_D_q_term_2_new[l_index, l_value-j + 1] = sum(diag_j[1:(n-l_value)])  
      }
      if(l_value < length(diag_j) && (j>0)){
        mat_D_q_term_1_new[l_index,j] = sum(diag_j[1:(length(diag_j)-l_value)])
      }
    }
    
  }
  # all.equal(mat_D_q_term_1_new,mat_D_q_term_1_sub)
  # all.equal(mat_D_q_term_2_new, mat_D_q_term_2_sub)
  
  # compute the vector required for term 3
  sum_on_sub_diag_of_D = sum_all_upper_diagonals(D)
  
  # return the two matrices and the vector
  list_ret = list("mat_D_q_term_1"= mat_D_q_term_1_new,
                  "mat_D_q_term_2"= mat_D_q_term_2_new,
                  "sum_on_sub_diag_of_D"= sum_on_sub_diag_of_D  )
  return(list_ret)
}


res_r = pre_compute_quantities_on_D_only_required(D)
res_cpp = pre_compute_quantities_on_D_only_required_cpp(D)


dim(res_r$mat_D_q_term_1)
dim( res_cpp$mat_D_q_term_1)
test1 = res_r$mat_D_q_term_1
test2 = res_cpp$mat_D_q_term_1
all.equal(res_r$mat_D_q_term_1, res_cpp$mat_D_q_term_1)


test3 = res_r$mat_D_q_term_2
test4 = res_cpp$mat_D_q_term_2
all.equal(test3, test4)

  
  
# compare timing

  
  
*/
