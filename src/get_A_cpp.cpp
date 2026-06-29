#include <numeric>
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;



// arma::mat fill_matrix_cpp(int n, int l, int L, arma::vec h){
//   arma::vec h_inv = arma::reverse(h);
//   arma::mat W_l(n, n, arma::fill::zeros);
//   int count = 0;
//   for (int k = L-l-1; k < n-l; k++) {
//     W_l.submat(count, k, count+L-1, k) = h_inv;
//     count = count + 1;
//   }
//   return W_l;
// }


// arma::mat get_A_cpp(int n, int L, int M, arma::vec h) {
//   
//   arma::mat my_A(n, n, arma::fill::zeros);
//   
//   for (int l = 0; l < L; l++) {
//     arma::mat W_l = fill_matrix_cpp(n=n, l =l, L = L, h=h);
//     my_A = my_A + h(l)/M * W_l;
//   }
//   
//   return my_A;
// }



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
arma::mat get_A_cpp_6(int n, int L, int M, arma::vec h) {
  
  arma::mat my_A(n, n, arma::fill::zeros);
  arma::vec h_inv = arma::reverse(h);
  int len_h_inv = h_inv.n_elem;
  // iterate over the length of the filter
  for (int l = 0; l < L; l++) {
    arma::mat W_l(n, n, arma::fill::zeros);
    int count = 0;
    for (int k = L-l-1; k < n-l; k++) {
      arma::vec vec_to_stack(n, arma::fill::zeros);
      vec_to_stack.subvec(count, count+len_h_inv-1) = h_inv;
      W_l.col(k) = vec_to_stack;
      // W_l.submat(count, k, count+L-1, k) = h_inv;
      count = count + 1;
    }
    my_A = my_A + h(l)/M * W_l;
  }
  
  return my_A;
}



// [[Rcpp::export]]
arma::sp_mat get_A_sparse_cpp(int n, int L, int M, arma::vec h) {
  
  arma::sp_mat my_A(n, n);
  arma::vec h_inv = arma::reverse(h);
  // iterate over the length of the filter
  for (int l = 0; l < L; l++) {
    arma::sp_mat W_l(n, n);
    int count = 0;
    for (int k = L-l-1; k < n-l; k++) {
      W_l.submat(count, k, count+L-1, k) = h_inv;
      count = count + 1;
    }
    my_A = my_A + h(l)/M * W_l;
  }
  
  return my_A;
}





// [[Rcpp::plugins(openmp)]]
// [[Rcpp::export]]
arma::mat get_A_cpp_2(int n, int L, int M, arma::vec h, int num_thread) {
  
  arma::mat my_A(n, n, arma::fill::zeros);
  arma::vec h_inv = arma::reverse(h);
  
#pragma omp parallel for shared(my_A) num_threads(num_thread)
  for (int l = 0; l < L; l++) {
    arma::mat W_l(n, n, arma::fill::zeros);
    int count = 0;
    for (int k = L-l-1; k < n-l; k++) {
      W_l.submat(count, k, count+L-1, k) = h_inv;
      count = count + 1;
    }
    
#pragma omp critical
{
  my_A += h(l)/M * W_l;
}
  }
  return my_A;
}


// [[Rcpp::plugins(openmp)]]
// [[Rcpp::export]]
arma::mat get_A_cpp_3(int n, int L, int M, arma::vec h, int num_thread) {
  
  arma::mat my_A(n, n, arma::fill::zeros);
  arma::vec h_inv = arma::reverse(h);
  
#pragma omp parallel for shared(my_A) num_threads(num_thread)
  for (int l = 0; l < L; l++) {
    arma::mat W_l(n, n, arma::fill::zeros);
    int count = 0;
    // for (int k = L-l-1; k < n-l; k++) {
    //   W_l.submat(count, k, count+L-1, k) = h_inv;
    //   count = count + 1;
    // }
    for (int k = L-l-1; k < n-l; k++) {
      for (int i = count; i < count+L; i++) {
        W_l(i, k) = h_inv(i - count);
      }
      count += 1;
    }
    
#pragma omp critical
{
  my_A += h(l)/M * W_l;
}
  }
  return my_A;
}


// [[Rcpp::export]]
arma::mat get_A_cpp_4(int n, int L, int M, arma::vec h) {
  
  arma::mat my_A(n, n, arma::fill::zeros);
  arma::vec h_inv = arma::reverse(h);
  for (int l = 0; l < L; l++) {
    arma::mat W_l(n, n, arma::fill::zeros);
    int count = 0;
    for (int k = L-l-1; k < n-l; k++) {
      for (int i = count; i < count+L; i++) {
        W_l(i, k) = h_inv(i - count);
      }
      count += 1;
    }
    my_A = my_A + h(l)/M * W_l;
  }
  
  return my_A;
}


// [[Rcpp::plugins(openmp)]]
// [[Rcpp::export]]
arma::mat get_A_cpp_5(int n, int L, int M, arma::vec h, int num_thread) {
  
  arma::mat my_A(n, n, arma::fill::zeros);
  arma::vec h_inv = arma::reverse(h);
  
#pragma omp parallel for shared(my_A) num_threads(num_thread)
  for (int l = 0; l < L; l++) {
    arma::mat W_l(n, n, arma::fill::zeros);
    int count = 0; // initialize count to 0
    for (int k = L-l-1; k < n-l; k++) {
      for (int i = count; i < count+L; i++) {
        W_l(i, k) = h_inv(i - count);
      }
      count += 1;
    }
    
#pragma omp critical
{
  my_A += h(l)/M * W_l;
}
  }
  return my_A;
}


// [[Rcpp::export]]
Rcpp::List get_all_A_matrices_cpp(const int J, const int n) {
  Rcpp::List list_A_matrices = Rcpp::List::create();
  
  for (int j = 1; j <= J; j++) {
    int L_j = pow(2, j);
    int M_j = n - L_j + 1;
    
    arma::vec h = arma::join_cols(
      arma::vec(pow(2, j-1), arma::fill::ones) * -1.0,
      arma::vec(pow(2, j-1), arma::fill::ones)
    ) / (2.0 * pow(2, j-1));
    
    arma::mat A = get_A_cpp(n, L_j, M_j, h);
    
    list_A_matrices.push_back(A);
  }
  
  return list_A_matrices;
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



















/*** R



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



n = 100
j = 6
L_j = 2^j
M_j = n-L_j+1
h = c(rep(-1, 2^(j-1)),rep(1, 2^(j-1)))/(2^(j))

phi = 0.3
sigma2 = 2
library(simts)
set.seed(1)
X = gen_ar1(N=n, phi = phi, sigma2 = sigma2)


A = get_A(n = n, L = L_j, M = M_j, h = h)
A_cpp = get_A_cpp(n = n, L = L_j, M = M_j, h = h)
A_cpp_2 = get_A_cpp_2(n = n, L = L_j, M = M_j, h = h, num_thread = 8)
A_cpp_3 = get_A_cpp_3(n = n, L = L_j, M = M_j, h = h, num_thread = 8)
A_cpp_4 = get_A_cpp_4(n = n, L = L_j, M = M_j, h = h)
A_cpp_5 = get_A_cpp_5(n = n, L = L_j, M = M_j, h = h, num_thread = 8)
A_cpp_6 = get_A_cpp_6(n = n, L = L_j, M = M_j, h = h)
# A_cpp_7 = get_A_sparse_cpp(n = n, L = L_j, M = M_j, h = h)
all.equal(A, A_cpp)
all.equal(A, A_cpp_2)
all.equal(A, A_cpp_3)
all.equal(A, A_cpp_4)
all.equal(A, A_cpp_5)
all.equal(A, A_cpp_6)
# all.equal(A, as.matrix(A_cpp_7))
# microbenchmark::microbenchmark(A = get_A(n = n, L = L_j, M = M_j, h = h),
#                                A_cpp = get_A_cpp(n = n, L = L_j, M = M_j, h = h),
#                                A_cpp_2 = get_A_cpp_2(n = n, L = L_j, M = M_j, h = h, num_thread = 8),
#                                A_cpp_3 = get_A_cpp_3(n = n, L = L_j, M = M_j, h = h, num_thread = 8),
#                                A_cpp_4 = get_A_cpp_4(n = n, L = L_j, M = M_j, h = h),
#                                A_cpp_5 = get_A_cpp_5(n = n, L = L_j, M = M_j, h = h, num_thread = 8),
#                                A_cpp_6 = get_A_cpp_6(n = n, L = L_j, M = M_j, h = h),
#                                A_cpp_7 = get_A_sparse_cpp(n = n, L = L_j, M = M_j, h = h),
#                                times = 100)



get_all_A_matrices = function(J,n){
  list_A_matrices = list()
  for(j in seq(J)){
    L_j = 2^j
    M_j = n-L_j+1
    h = c(rep(-1, 2^(j-1)),rep(1, 2^(j-1)))/(2^(j))
    A = get_A_cpp(n = n, L = L_j, M = M_j, h = h)
    list_A_matrices[[j]] = A
  }
  return(list_A_matrices)
}

test1 = get_all_A_matrices(J =5, n =100)
test2 = get_all_A_matrices_cpp(J =5, n =100)
test3 = get_all_A_matrices_cpp_parallel(J =5, n =100, num_thread = 8)



all.equal(test1, test2)
all.equal(test2, test3)



microbenchmark::microbenchmark(test1 = get_all_A_matrices(J =5, n =100),
                               test2 = get_all_A_matrices_cpp(J =5, n =100),
                               test3 = get_all_A_matrices_cpp_parallel(J =5, n =100, num_thread = 8),
                               times = 100)



*/