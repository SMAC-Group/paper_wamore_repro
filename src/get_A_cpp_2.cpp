#include <numeric>
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;

// [[Rcpp::export]]
arma::mat get_A_cpp(int n, int L, int M, arma::vec h) {
  
  arma::mat my_A(n, n, arma::fill::zeros);
  arma::vec h_inv = arma::reverse(h);
  // iterate over the length of the filter
  for (int l = 0; l < L; l++) {
    arma::mat W_l(n, n, arma::fill::zeros);
    int count = 0;
    for (int k = L-l-1; k < n-l; k++) {
      W_l.submat(count, k, count+L-1, k) = h_inv;
      count = count + 1;
    }
    my_A = my_A + h(l)/M * W_l;
  }
  
  return my_A;
}



// [[Rcpp::export]]
arma::vec rep_cpp(double a, int b) {
  arma::vec result(b, arma::fill::ones);
  result *= a;
  return result;
}

// [[Rcpp::export]]
arma::vec rep_cpp_2(double a, int b) {
  arma::vec result(b);
  for (int i = 0; i < b; ++i) {
    result[i] = a;
  }
  return result;
}


// [[Rcpp::export]]
arma::mat fill_diagonal_matrix_rcpp(int n, int L, int l, arma::vec h_inv) {
  // arma::vec v = arma::linspace(L-l, n-l, );
  int ncol_mat_1 = (n-l) - (L-l) +1;
  arma::mat W_l_sub_diagonal(n, ncol_mat_1, arma::fill::zeros);
  for (int i = 1; i <  h_inv.n_elem+1; i++) {
    W_l_sub_diagonal.diag(-i+1) = rep_cpp_2(h_inv(i-1), ncol_mat_1 );
  }
  return(W_l_sub_diagonal);
}


// [[Rcpp::export]]
arma::mat get_A_cpp_2(int n, int L, int M, arma::vec h) {
  arma::mat my_A(n, n, arma::fill::zeros);
  arma::vec h_inv = arma::reverse(h);
  for (int l = 0; l < L; l++) {
    arma::mat W_l = fill_diagonal_matrix_rcpp(n, L, l, h_inv);
    if (l == 0) {
      W_l = arma::join_horiz(arma::zeros<arma::mat>(n, L-l-1), W_l);
    } else {
      W_l = arma::join_horiz(arma::zeros<arma::mat>(n, L-l-1), W_l, arma::zeros<arma::mat>(n, n-(n-l)));
    }
    my_A = my_A + h(l)/M * W_l;
  }
  return my_A;
}




// [[Rcpp::plugins(openmp)]]
// [[Rcpp::export]]
Rcpp::List get_all_A_matrices_cpp_parallel(const int J, const int n, int num_thread) {
  Rcpp::List list_A_matrices(J);
  
  arma::mat A;
#pragma omp parallel for private(A) num_threads(num_thread)
  for (int j = 1; j <= J; j++) {
    int L_j = pow(2, j);
    int M_j = n - L_j + 1;
    
    arma::vec h = arma::join_cols(
      arma::vec(pow(2, j-1), arma::fill::ones) * -1.0,
      arma::vec(pow(2, j-1), arma::fill::ones)
    ) / (2.0 * pow(2, j-1));
    
    A = get_A_cpp(n, L_j, M_j, h);
    
#pragma omp critical
{
  list_A_matrices[j-1] = A;
}
  }
  
  return list_A_matrices;
}




// // [[Rcpp::export]]
// arma::mat compute_var_wv_cpp(Rcpp::List list_all_A_matrices, arma::mat Sigma){
//   int J = list_all_A_matrices.length();
//   arma::mat var_wv(J, J, arma::fill::zeros);
//   for (int i = 0; i < J; i++) {
//     for (int j = 0; j < J; i++) {
//       arma::mat mat_i = list_all_A_matrices[i] ;
//       arma::mat mat_j = list_all_A_matrices[j] ;
//       arma::mat mat_to_get_trace =mat_i * Sigma * mat_j *Sigma;
//       var_wv(i,j) = mat_to_get_trace(0,0) ;
//     }
//   }
//   return(var_wv);
// }

// [[Rcpp::export]]
arma::mat compute_var_wv_cpp(const Rcpp::List& list_A_matrices, const arma::mat& Sigma) {
  
  const int J = list_A_matrices.size();
  arma::mat var_wv_hat(J, J);
  
  for(int i = 0; i < J; i++) {
    for(int j = 0; j < J; j++) {
      arma::mat mat_to_get_trace = Rcpp::as<arma::mat>(list_A_matrices[i]) * Sigma * Rcpp::as<arma::mat>(list_A_matrices[j]) * Sigma;
      var_wv_hat(i,j) = 2 * arma::trace(mat_to_get_trace);
    }
  }
  
  return(var_wv_hat);
}








/*** R

n = 100
j = 3
L = 2^j
M = n-L+1
h = c(rep(-1, 2^(j-1)),rep(1, 2^(j-1)))/(2^(j))
h_inv = rev(h)
l=1
fill_diagonal_matrix = function(n, L ,l, h_inv){
  ncol_mat_1 = length((L-l):(n-l))
  # ncol_mat_1
  # n -(L-l)
  W_l_sub_diagonal = matrix(0, ncol=ncol_mat_1, nrow=n)
  l_h_inv = length(h_inv)
  for(i in seq(l_h_inv)){
    mgcv::sdiag(W_l_sub_diagonal, k = -i+1) = rep(h_inv[i], ncol_mat_1)
  }
  return(W_l_sub_diagonal)
}


n = 100
j = 3
L = 2^j
M = n-L+1
h = c(rep(-1, 2^(j-1)),rep(1, 2^(j-1)))/(2^(j))
h_inv = rev(h)
l=1
res1 = fill_diagonal_matrix(n,L,l, h_inv = h_inv)
res2 = fill_diagonal_matrix_rcpp(n,L,l, h_inv = h_inv)
all.equal(res1, res2)



get_A = function(n, L, M, h){ # h=(h_0 ... h_{L-1})
  #n is the smaple size
  # L is the number of wv scale
  # M is the number of wv coefficient
  # h are the weights





  h_inv = h[length(h):1]
  my_A = matrix(0,n,n)

  for (l in 0:(L-1)) {
    W_l = matrix(0,n,n)
    count = 1
    for (k in (L-l):(n-l) ) {
      W_l[count:(count+L-1), k] = h_inv
      count = count + 1
    }

    my_A = my_A + h[(l+1)]/M * W_l

  }

  return(my_A)
}



n = 1000
j = 5
L = 2^j
M = n-L+1
h = c(rep(-1, 2^(j-1)),rep(1, 2^(j-1)))/(2^(j))
A = get_A(n, L, M, h)
A2 = get_A_cpp(n, L, M, h)
A3 = get_A_cpp_2(n, L, M, h)
all.equal(A, A2)
all.equal(A, A3)
# microbenchmark::microbenchmark(
#                                 # A = get_A(n, L, M, h),
#                                A2 = get_A_cpp(n, L, M, h),
#                                A3 = get_A_cpp_2(n, L, M, h))




*/