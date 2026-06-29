#include <numeric>
//[[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;
//[[Rcpp::depends(RcppClock)]]
#include <RcppClock.h>
#include <thread>


//[[Rcpp::export]]
void sleepy(){
  Rcpp::Clock clock;

  clock.tick("both_naps");

  clock.tick("short_nap");
  std::this_thread::sleep_for(std::chrono::milliseconds(10));
  clock.tock("short_nap");

  clock.tick("long_nap");
  std::this_thread::sleep_for(std::chrono::milliseconds(100));
  clock.tock("long_nap");
  clock.tock("both_naps");

  // send the times to the R global environment variable, named "naptimes"
  clock.stop("naptimes");
}

// // function that compute all the autocovariance of the wavelet coefficent from the autocovariance vector of the signal
// // [[Rcpp::export]]
// Rcpp::List compute_all_cov_wv_recursive_2_cpp(int n, const arma::vec autocov_vec) {
//   int max_j = floor(log2(n)) - 1;
// 
//   if (autocov_vec.n_elem < n + sum_of_powers_of_2(1, max_j - 1) + 2) {
//     stop("autocov vec is not large enough, it should be at least of length " + std::to_string(n + sum_of_powers_of_2(1, max_j - 1) + 2));
//   }
//   // max h to compute for scale 1
//   int max_h_to_compute_scale_1 = n + sum_of_powers_of_2(1, max_j - 1);
//   // create list
//   Rcpp::List lst_cov_wv_2(max_j);
//     
//   for (int j = 1; j <= max_j; ++j) {
//       int L_j = pow(2, j);
//       int M_j = n - L_j + 1;
//       int M_j1 = n - pow(2, (j + 1)) + 1;
//       if(j == 1){
//         int max_h_to_compute = max_h_to_compute_scale_1;
//         arma::vec cov_W_vec(max_h_to_compute + 1, arma::fill::zeros);
//         for (int t = 0; t <= max_h_to_compute; ++t) {
//           cov_W_vec(t) = get_cov_W_scale_1_from_autocov_cpp(t,autocov_vec);
//         }
//         lst_cov_wv_2[j-1] = cov_W_vec;
//       }else if(j > 1){
//         int max_h_to_compute = max_h_to_compute_scale_1 - sum_of_powers_of_2(1, (j-1));
//         int L_j_previous_scale =  pow(2, (j-1));
//         arma::vec cov_W_vec(max_h_to_compute + 1, arma::fill::zeros);
//         for (int t = 0; t <= max_h_to_compute; ++t) {
//           arma::vec tmp = lst_cov_wv_2[j-2];
//           double val1 = 1.5*tmp(t) ;
//           double val4 = 0.25 * tmp(abs(t+L_j_previous_scale));
//           double val5 = 0.25 * tmp(abs(t-L_j_previous_scale));
//           cov_W_vec[t] =  val1 + tmp(abs(t+L_j_previous_scale/2)) + tmp(abs(t-L_j_previous_scale/2)) + val4 + val5;
//         }
//         lst_cov_wv_2[j-1] = cov_W_vec;
//       }
//     }
//     // subset to keep only the autocovariance of the wavelet coefficient from 0 to n
//     for (int j = 1; j <= max_j; ++j) {
//       int L_j = std::pow(2, j);
//       int M_j = n - L_j + 1;
//       arma::vec temp = lst_cov_wv_2[j-1];
//       lst_cov_wv_2[j-1] = temp.subvec(0, n);
//     }
//     return lst_cov_wv_2;
// }
// 





// // compute the variance of the wavelet variance at scale j from the list of autocovariance of the wavalet coefficients
// // [[Rcpp::export]]
// double get_var_wvar_j1_w_lst_autocov_W_cpp(double j, double n, Rcpp::List lst_autocov_W){
//   
//   double part_k = 0;
//   double part_l = 0;
//   double L_j = pow(2, j);
//   double M_j = n - L_j + 1;
//   double M_j1 = n - pow(2, j + 1) + 1; // this is M_{j+1}
//   
//   if (M_j1 <= (1 + L_j)) {
//     stop("This function requires M_{j+1} > 1+L_j");
//   }
//   
//   if (j == 0) {
//     stop("This function only works for j>=1, i.e., can only find var of wv for at least scale 2");
//   }
//   
//   double a = 0.25;
//   double b = 0.5;
//   double c = 1;
//   
//   IntegerVector zone1 = seq(1, L_j / 2);
//   IntegerVector zone2 = seq(1 + L_j / 2, L_j);
//   IntegerVector zone3 = seq(1 + L_j, M_j1);
//   IntegerVector zone4 = seq(M_j1 + 1, M_j1 + L_j / 2);
//   IntegerVector zone5 = seq(M_j1 + L_j / 2 + 1, M_j1 + L_j);
//   
//   //  create list
//   List zone_list(5);
//   
//   zone_list[0] = zone1;
//   zone_list[1] = zone2;
//   zone_list[2] = zone3;
//   zone_list[3] = zone4;
//   zone_list[4] = zone5;
//   
//   
//   arma::vec autcov_W_scale_j = lst_autocov_W[j-1];
//   
//   double out = 0;
//   // int t = 1;
//   // double part_k = a * autcov_W_scale_j(std::abs(t)) +
//   //   b * autcov_W_scale_j(std::abs(t + L_j / 2)) +
//   //   a * autcov_W_scale_j(std::abs(t + L_j) );
//   
//   // double part_l = a * autcov_W_scale_j(std::abs(-t)) +
//   //   b * autcov_W_scale_j(std::abs(-t + L_j / 2)) +
//   //   a * autcov_W_scale_j(std::abs(-t + L_j));
//   
//   for (int index_l = 1; index_l <= 5; ++index_l) {
//     for (int index_k = 1; index_k <= 5; ++index_k) {
//       IntegerVector zone_l = zone_list[index_l-1];
//       IntegerVector zone_k = zone_list[index_k-1];
//       double dim_l = max(zone_l) - min(zone_l) + 1;
//       double dim_k = max(zone_k) - min(zone_k) + 1;
//       double diff1 = min(zone_k) - min(zone_l);
//       double diff2 = max(zone_k) - max(zone_l);
//       double diff_min = std::min(diff1, diff2);
//       double diff_max = std::max(diff1, diff2);
//       double t_max = max(zone_k) - min(zone_l);
//       double t_min = min(zone_k) - max(zone_l);
//       
//       for (int t = t_min; t <= t_max; ++t) {
//         if (index_k == 1) {
//           part_k = a * autcov_W_scale_j(std::abs(t)) +
//             b * autcov_W_scale_j(std::abs(t + L_j / 2)) +
//             a * autcov_W_scale_j(std::abs(t + L_j) );
//         } else if (index_k == 2) {
//           part_k = (a + c) * autcov_W_scale_j[abs(t)] +
//             2 * b * autcov_W_scale_j[std::abs(t + L_j / 2) ] +
//             b * autcov_W_scale_j[std::abs(t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(t + L_j) ];
//         } else if (index_k == 3) {
//           part_k = (2 * a + c) * autcov_W_scale_j[std::abs(t) ] +
//             2 * b * autcov_W_scale_j[std::abs(t + L_j / 2) ] +
//             2 * b * autcov_W_scale_j[std::abs(t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(t + L_j) ] +
//             a * autcov_W_scale_j[std::abs(t - L_j) ];
//         } else if (index_k == 4) {
//           part_k = (a + c) * autcov_W_scale_j[std::abs(t)] +
//             b * autcov_W_scale_j[std::abs(t + L_j / 2) ] +
//             2 * b * autcov_W_scale_j[std::abs(t - L_j / 2)] +
//             a * autcov_W_scale_j[std::abs(t - L_j) ];
//         } else if (index_k == 5) {
//           part_k = a * autcov_W_scale_j[std::abs(t) ] +
//             b * autcov_W_scale_j[std::abs(t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(t - L_j) ];
//         }
//         
//         if (index_l == 1) {
//           part_l = a * autcov_W_scale_j(std::abs(-t)) +
//             b * autcov_W_scale_j(std::abs(-t + L_j / 2)) +
//             a * autcov_W_scale_j(std::abs(-t + L_j));
//         } else if (index_l == 2) {
//           part_l = (a + c) * autcov_W_scale_j[std::abs(-t) ] +
//             2 * b * autcov_W_scale_j[std::abs(-t + L_j / 2) ] +
//             b * autcov_W_scale_j[std::abs(-t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(-t + L_j) ];
//         } else if (index_l == 3) {
//           part_l = (2 * a + c) * autcov_W_scale_j[std::abs(-t) ] +
//             2 * b * autcov_W_scale_j[std::abs(-t + L_j / 2) ] +
//             2 * b * autcov_W_scale_j[std::abs(-t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(-t + L_j)] +
//             a * autcov_W_scale_j[std::abs(-t - L_j) ];
//         } else if (index_l == 4) {
//           part_l = (a + c) * autcov_W_scale_j[std::abs(-t) ] +
//             b * autcov_W_scale_j[std::abs(-t + L_j / 2) ] +
//             2 * b * autcov_W_scale_j[std::abs(-t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(-t - L_j) ];
//         } else if (index_l == 5) {
//           part_l = a * autcov_W_scale_j[std::abs(-t) ] +
//             b * autcov_W_scale_j[std::abs(-t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(-t - L_j) ];
//         }
//         
//         out += (std::min(dim_k, dim_l) * ((t >= diff_min) && (t <= diff_max)) +
//           (std::min(dim_k, dim_l) - std::abs(t - diff_max)) * (t > diff_max) +
//           (std::min(dim_k, dim_l) - std::abs(t - diff_min)) * (t < diff_min)) * part_k * part_l;
//       }
//     }
//   }
//   return(2 * out / (std::pow(M_j1, 2)));
// 
// }
// 



// // function that returns the variance of the wavelet variance
// //[[Rcpp::export]]
// arma::vec get_var_wvar_cpp(double n, arma::vec autocov_vec){
// 
//   //  compute list of autocov of wavelet coefficents
//   Rcpp::List lst_autocov_W = compute_all_cov_wv_recursive_2_cpp(n, autocov_vec);
//   //  create armadillo vector of length
//   int max_j = std::floor(std::log2(n)) - 1;
//   arma::vec var_wv(max_j);
//   double out = 0;
//   for(int i = 1; i <= max_j; i++){
//     if(i == 1){
//       var_wv(i-1) = get_var_wvar_j_equal_1_cpp(n = n, autocov_vec = autocov_vec);
//     }else if(i > 1){
//       var_wv(i-1) = get_var_wvar_j1_w_lst_autocov_W_cpp(i-1, n, lst_autocov_W);
//     }
//   }
//   return(var_wv);
// }

// // function that prints number from 1 to 5
// // [[Rcpp::export]]
// void printNumbersFrom1To5() {
//   for (int i = 1; i <= 5; ++i) {
//     // Print the value of 'i'
//     Rcpp::Rcout << "i = " << i << std::endl;
//   }
// }







// // function that computes the variance of the wavelet variance at scale 1 from the vector of autocovariance of the signal
// // [[Rcpp::export]]
// double get_var_wvar_j_equal_1_cpp(double n, arma::vec autocov_vec){
//   int j = 1;
//   int L_j = pow(2, j);
//   int M_j = n - L_j + 1;
//   double h = 1/(4*(n-1));
//   
//   arma::vec Sigma_row = autocov_vec.subvec(0, n-1);
//   
//   double S1 = 0;
//   
//   for (int i = -n + 3; i <= n - 3; i++) {
//     double absi = std::abs(i);
//     double absi1 = std::abs(i+1);
//     S1 += (n - 2 - absi) * (4 * std::pow(Sigma_row(absi), 2) +
//       2 * std::pow(Sigma_row(absi1), 2) +
//       Sigma_row(absi1) * (2 * Sigma_row(std::abs(i-1)) - 8 * Sigma_row(absi)));
//   }
//   S1 = h * h * S1; // equation (12) of stef's note
//   
//   double S2 = 0;
//   for (int i = 2; i < (n - 1); ++i) {
//     double absi_minus_1 = std::abs(i-1);
//     
//     S2 += (Sigma_row(absi_minus_1) - Sigma_row(std::abs(i-2))) *
//       (2 * Sigma_row(absi_minus_1) - Sigma_row(std::abs(i)) - Sigma_row(std::abs(i-2)));
//   }
//   
//   double S2_prime = std::pow(h, 2) * S2;
//   
//   double out = 2 * S1 + 8 * S2_prime + 4 * std::pow(h, 2) * (std::pow((Sigma_row(0) - Sigma_row(1)), 2) + std::pow((Sigma_row(n-1) - Sigma_row(n-2)), 2));
//   
//   return out;
// }






// // compute the variance of the wavelet variance at scale j from the matrix of autocovariance of the wavalet coefficients
// // [[Rcpp::export]]
// double get_var_wvar_j1_w_mat_autocov_W_cpp(double j, double n, arma::mat mat_autocov_W){
//   
//   double part_k = 0;
//   double part_l = 0;
//   double L_j = pow(2, j);
//   double M_j = n - L_j + 1;
//   double M_j1 = n - pow(2, j + 1) + 1; // this is M_{j+1}
//   
//   if (M_j1 <= (1 + L_j)) {
//     stop("This function requires M_{j+1} > 1+L_j");
//   }
//   
//   if (j == 0) {
//     stop("This function only works for j>=1, i.e., can only find var of wv for at least scale 2");
//   }
//   
//   const double a = 0.25;
//   const double b = 0.5;
//   const double c = 1;
//   
//   IntegerVector zone1 = seq(1, L_j / 2);
//   IntegerVector zone2 = seq(1 + L_j / 2, L_j);
//   IntegerVector zone3 = seq(1 + L_j, M_j1);
//   IntegerVector zone4 = seq(M_j1 + 1, M_j1 + L_j / 2);
//   IntegerVector zone5 = seq(M_j1 + L_j / 2 + 1, M_j1 + L_j);
//   
//   //  create list
//   List zone_list(5);
//   
//   zone_list[0] = zone1;
//   zone_list[1] = zone2;
//   zone_list[2] = zone3;
//   zone_list[3] = zone4;
//   zone_list[4] = zone5;
//   
//   
//   arma::vec autcov_W_scale_j = mat_autocov_W.col(j-1);
//   
//   double out = 0;
// 
//   
//   for (int index_l = 1; index_l <= 5; ++index_l) {
//     for (int index_k = 1; index_k <= 5; ++index_k) {
//       IntegerVector zone_l = zone_list[index_l-1];
//       IntegerVector zone_k = zone_list[index_k-1];
//       double dim_l = max(zone_l) - min(zone_l) + 1;
//       double dim_k = max(zone_k) - min(zone_k) + 1;
//       double diff1 = min(zone_k) - min(zone_l);
//       double diff2 = max(zone_k) - max(zone_l);
//       double diff_min = std::min(diff1, diff2);
//       double diff_max = std::max(diff1, diff2);
//       double t_max = max(zone_k) - min(zone_l);
//       double t_min = min(zone_k) - max(zone_l);
//       
//       for (int t = t_min; t <= t_max; ++t) {
//         if (index_k == 1) {
//           part_k = a * autcov_W_scale_j(std::abs(t)) +
//             b * autcov_W_scale_j(std::abs(t + L_j / 2)) +
//             a * autcov_W_scale_j(std::abs(t + L_j) );
//         } else if (index_k == 2) {
//           part_k = (a + c) * autcov_W_scale_j[abs(t)] +
//             2 * b * autcov_W_scale_j[std::abs(t + L_j / 2) ] +
//             b * autcov_W_scale_j[std::abs(t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(t + L_j) ];
//         } else if (index_k == 3) {
//           part_k = (2 * a + c) * autcov_W_scale_j[std::abs(t) ] +
//             2 * b * autcov_W_scale_j[std::abs(t + L_j / 2) ] +
//             2 * b * autcov_W_scale_j[std::abs(t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(t + L_j) ] +
//             a * autcov_W_scale_j[std::abs(t - L_j) ];
//         } else if (index_k == 4) {
//           part_k = (a + c) * autcov_W_scale_j[std::abs(t)] +
//             b * autcov_W_scale_j[std::abs(t + L_j / 2) ] +
//             2 * b * autcov_W_scale_j[std::abs(t - L_j / 2)] +
//             a * autcov_W_scale_j[std::abs(t - L_j) ];
//         } else if (index_k == 5) {
//           part_k = a * autcov_W_scale_j[std::abs(t) ] +
//             b * autcov_W_scale_j[std::abs(t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(t - L_j) ];
//         }
//         
//         if (index_l == 1) {
//           part_l = a * autcov_W_scale_j(std::abs(-t)) +
//             b * autcov_W_scale_j(std::abs(-t + L_j / 2)) +
//             a * autcov_W_scale_j(std::abs(-t + L_j));
//         } else if (index_l == 2) {
//           part_l = (a + c) * autcov_W_scale_j[std::abs(-t) ] +
//             2 * b * autcov_W_scale_j[std::abs(-t + L_j / 2) ] +
//             b * autcov_W_scale_j[std::abs(-t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(-t + L_j) ];
//         } else if (index_l == 3) {
//           part_l = (2 * a + c) * autcov_W_scale_j[std::abs(-t) ] +
//             2 * b * autcov_W_scale_j[std::abs(-t + L_j / 2) ] +
//             2 * b * autcov_W_scale_j[std::abs(-t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(-t + L_j)] +
//             a * autcov_W_scale_j[std::abs(-t - L_j) ];
//         } else if (index_l == 4) {
//           part_l = (a + c) * autcov_W_scale_j[std::abs(-t) ] +
//             b * autcov_W_scale_j[std::abs(-t + L_j / 2) ] +
//             2 * b * autcov_W_scale_j[std::abs(-t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(-t - L_j) ];
//         } else if (index_l == 5) {
//           part_l = a * autcov_W_scale_j[std::abs(-t) ] +
//             b * autcov_W_scale_j[std::abs(-t - L_j / 2) ] +
//             a * autcov_W_scale_j[std::abs(-t - L_j) ];
//         }
//         
//         out += (std::min(dim_k, dim_l) * ((t >= diff_min) && (t <= diff_max)) +
//           (std::min(dim_k, dim_l) - std::abs(t - diff_max)) * (t > diff_max) +
//           (std::min(dim_k, dim_l) - std::abs(t - diff_min)) * (t < diff_min)) * part_k * part_l;
//       }
//     }
//   }
//   return(2 * out / (std::pow(M_j1, 2)));
//   
// }


// 
// // [[Rcpp::export]]
// //  function to compute the theoretical variance covariance matrix of the wavelet variance
// arma::mat get_theo_cov_matrix_wvar_cpp(int n, arma::vec autocov_vec, int num_off_diagonal = -1, int lag_treshold = -1){
//   
//   int max_j = std::floor(std::log2(n)) - 1;
//   
//   if (num_off_diagonal == -1) {
//     num_off_diagonal = max_j; // Set it to max_j by default
//   }
//   
//   if (autocov_vec.n_elem < n + sum_of_powers_of_2(1, max_j - 1) + 2) {
//     stop("autocov vec is not large enough, it should be at least of length " + std::to_string(n + sum_of_powers_of_2(1, max_j - 1) + 2));
//   }
//   // create variance covariance matrixtkt  
//   arma::mat cov_mat_wvar(max_j, max_j);
//   
//   // Rcpp::Clock clock;
//   
//   // clock.tick("compute_all_autocov_W");
//   
//   //  compute the list of autocovariance of the wavelet coefficients
//   arma::mat mat_autocov_W = compute_all_cov_wv_recursive_2_cpp_with_mat(n, autocov_vec, lag_treshold);
//   // clock.tock("compute_all_autocov_W");
//   
//   // clock.tick("compute_var_wvar");
//   //  create armadillo vector of length max j
//   arma::vec var_wv(max_j);
//   // compute for j = 1
//   var_wv(0) = get_var_wvar_j_equal_1_cpp(n = n, autocov_vec = autocov_vec);
//   //  compute the vector of variance of wavelet variance for scale 2 to max j
//   for(int i = 2; i <= max_j; i++){
//     var_wv(i-1) = get_var_wvar_j1_w_mat_autocov_W_cpp(i-1, n, mat_autocov_W);
//   }
//   // clock.tock("compute_var_wvar");
//   
//   //  assign variance of wavelet variance as diagonal of the matrix
//   cov_mat_wvar.diag() = var_wv;
//   
//   // clock.tick("compute_cov_wvar");
//   // Calculate off-diagonal elements of the covariance matrix
//   for (int j = 0; j < max_j - 1; ++j) {
//     for (int k = j + 1; k < std::min(j + num_off_diagonal + 1, max_j); ++k) {
//       // clock.tick("get_cov_wvar"+std::to_string(j+1)+"_"+std::to_string(k+1));
//       cov_mat_wvar(j, k) = cov_mat_wvar(k, j) = get_cov_wvar_cpp(j + 1, k - j, n, mat_autocov_W );
//       // clock.tock("get_cov_wvar"+std::to_string(j+1)+"_"+std::to_string(k+1));
//     }
//   }
//   // clock.tock("compute_cov_wvar");
//   // clock.stop("time_var_wvar");
//   return cov_mat_wvar;
// }

// // [[Rcpp::export]]
// double get_var_wvar_j_from_autcov_W_j(int j, int n, arma::vec autocov_W){
//   double L_j = std::pow(2, j);
//   double M_j = n - L_j + 1;
//   for(int i = -M_j+1; i < j; i++){
//     L_j += std::pow(2, i);
//   }
// }




// int j = 1;
// int L_j = 2;
// double out = 0;
// if(lag_treshold != -1 && lag_treshold<0){
//   Rcpp::stop("lag treshold must be positive");
// }
// // # if no specified lag treshold
// if(lag_treshold == -1){
//   double tmp = 2 * autocov_vec(std::abs(h)) - autocov_vec(std::abs(h + 1)) - autocov_vec(std::abs(h - 1));
//   out = 1 / std::pow(2, 2 * j) * (L_j / 2) * tmp;
// }else{
//   int k = lag_treshold;
//   int m_max = std::min(L_j / 2 - 1, -h + k + L_j / 2);
//   int m_min = std::max(-L_j / 2 + 1, -h - k - L_j / 2);
//   
//   for (int m = m_min; m <= m_max; ++m) {
//     double a = autocov_vec(std::abs(h + m)) * (h + m <= k && h + m >= -k);
//     double b = autocov_vec(std::abs(h + m + L_j / 2)) * (h + m + L_j / 2 <= k && h + m + L_j / 2 >= -k);
//     double c = autocov_vec(std::abs(h + m - L_j / 2)) * (h + m - L_j / 2 <= k && h + m - L_j / 2 >= -k);
//     double tmp = 2 * a - b - c;
//     out += 1 / (std::pow(2.0, 2.0) * L_j / 2 - std::abs(m)) * tmp;
//   }
// }
// return out;

// function that compute the autocovariance of the Wavelet coefficient at scale 1 from the autocovariance vector of the signal
// // [[Rcpp::export]]
// double get_cov_W_scale_1_from_autocov_cpp(int h, const arma::vec autocov_vec) {
//   int j = 1;
//   int L_j = 2;
// 
//   double tmp = 2 * autocov_vec(std::abs(h)) - autocov_vec(std::abs(h + 1)) - autocov_vec(std::abs(h - 1));
//   double out = 1 / std::pow(2, 2 * j) * (L_j / 2) * tmp;
//   return out;
// }




// 
// 
// // [[Rcpp::export]]
// //  function to compute the theoretical variance covariance matrix of the wavelet variance
// arma::mat get_theo_cov_matrix_wvar_cpp(int n, arma::vec autocov_vec, int num_off_diagonal = -1, int lag_treshold = -1){
//   // compute max J 
//   int max_j = std::floor(std::log2(n)) - 1;
//   // check number of diagonal parameters
//   if (num_off_diagonal == -1) {
//     num_off_diagonal = max_j; // Set it to max_j by default
//   }
//   // check length of autocov vector
//   if (autocov_vec.n_elem < n + sum_of_powers_of_2(1, max_j - 1) + 2) {
//     stop("autocov vec is not large enough, it should be at least of length " + std::to_string(n + sum_of_powers_of_2(1, max_j - 1) + 2));
//   }
// 
//   //  compute the matrix of autocovariance of the wavelet coefficients
//   arma::mat mat_autocov_W = compute_all_cov_wv_recursive_2_cpp_with_mat(n, autocov_vec, lag_treshold);
// 
//   //  create armadillo vector of length max j
//   arma::vec var_wv(max_j);
//   
//   // compute variance of wavelet variance for all scales
//   for(int i = 1; i <= max_j; i++){
//     var_wv(i-1)  = get_var_wvar_j_from_autcov_W_j_cpp(i, n, mat_autocov_W.col(i-1));
//   }
//   
//   // create variance covariance matrix
//   arma::mat cov_mat_wvar(max_j, max_j);
//   
//   //  assign variance of wavelet variance as diagonal of the matrix
//   cov_mat_wvar.diag() = var_wv;
//   
//   // Calculate off-diagonal elements of the covariance matrix
//   for (int j = 0; j < max_j - 1; ++j) {
//     for (int k = j + 1; k < std::min(j + num_off_diagonal + 1, max_j); ++k) {
//       cov_mat_wvar(j, k) = cov_mat_wvar(k, j) = get_cov_wvar_cpp(j + 1, k - j, n, mat_autocov_W );
//     }
//   }
// 
//   return cov_mat_wvar;
// }
// 
// 





//  function that returns the sum of power of 2 from from to to
// [[Rcpp::export]]
int sum_of_powers_of_2(int from, int to) {
  int sum = 0;
  for (int i = from; i <= to; ++i) {
    sum += pow(2, i);
  }
  return sum;
}

// return power of 2
int pow2(int x) {
  return pow(x, 2);
}



// function that compute the autocovariance of the Wavelet coefficient at scale 1 from the autocovariance vector of the signal, up to a given lag
// [[Rcpp::export]]
double get_cov_W_scale_1_from_autocov_cpp_with_treshold(int h, const arma::vec autocov_vec, int lag_treshold=-1) {
  
  // h is the lag at which we want to compute the covariance of wavelet coefficient
  // autocov_vec is a vector of the autocivariance of x from lag 0 to lag
  // lag_treshold is an optimal parameter that allows to ignore the 
  
  int j = 1;
  int L_j = 2;
  double out = 0;
  if(lag_treshold != -1 && lag_treshold <= 0){
    Rcpp::stop("lag_treshold should be a positive value greater than 0.");
 // only compute out if lag is greater than h, else return out = 0
  }else if(lag_treshold == -1 || lag_treshold >= h+1){
    double tmp = 2 * autocov_vec(std::abs(h)) - autocov_vec(std::abs(h + 1)) - autocov_vec(std::abs(h - 1));
    out = 1 / std::pow(2, 2 * j) * (L_j / 2) * tmp;
  }
  return(out);
}



// return a matrix with the autocovariance of the wavelet coefficient from 0 to n by column for each scale j, from the autocovariance vector of the signal
// [[Rcpp::export]]
arma::mat compute_all_cov_wv_recursive_2_cpp_with_mat(int n, const arma::vec autocov_vec, int lag_treshold = -1) {
  int max_j = floor(log2(n)) - 1;
  double sum_power_2_max_j_minus_1 = sum_of_powers_of_2(1, max_j - 1);

  if (autocov_vec.n_elem < n + sum_power_2_max_j_minus_1 + 2) {
    stop("autocov vec is not large enough, it should be at least of length " + std::to_string(n + sum_power_2_max_j_minus_1 + 2));
  }
  // max h to compute for scale 1
  int max_h_to_compute_scale_1 = n + sum_power_2_max_j_minus_1;
  // create arma mat, save by column the autocovariance of the wavelet coefficient from 0 to n for each scale j
  arma::mat mat_cov_W(n+1, max_j, arma::fill::zeros);
  int j = 1;
  int L_j = pow(2, j);
  int M_j = n - L_j + 1;
  int M_j1 = n - pow(2, (j + 1)) + 1;
  arma::vec cov_W_vec_lag(max_h_to_compute_scale_1 + 1, arma::fill::zeros);
  for (int t = 0; t <= max_h_to_compute_scale_1; ++t) {
    cov_W_vec_lag(t) = get_cov_W_scale_1_from_autocov_cpp_with_treshold(t,autocov_vec, lag_treshold);
  }
  // assign to first column of mat_cov_W
  mat_cov_W.col(0) = cov_W_vec_lag.subvec(0, n);
  // compute for all other scales
  for (int j = 2; j <= max_j; ++j) {
    int L_j = pow(2, j);
    int M_j = n - L_j + 1;
    int M_j1 = n - pow(2, (j + 1)) + 1;
    int max_h_to_compute = max_h_to_compute_scale_1 - sum_of_powers_of_2(1, (j-1));
    int L_j_previous_scale =  pow(2, (j-1));
    // save cov_W at previous scale
    arma::vec tmp = cov_W_vec_lag;
      for (int t = 0; t <= max_h_to_compute; ++t) {
        cov_W_vec_lag[t] =  1.5*tmp(t) + tmp(abs(t+L_j_previous_scale/2)) + tmp(abs(t-L_j_previous_scale/2)) + 0.25 * tmp(abs(t+L_j_previous_scale)) + 0.25 * tmp(abs(t-L_j_previous_scale));
      }
    // save in matrix
    mat_cov_W.col(j-1) = cov_W_vec_lag.subvec(0, n);
    }
  return mat_cov_W;
}

// function that computes the autocovariance of the wavelet coefficients at scale j = 1 only. 
// Return a vector of length n + sum_power_2_max_j_minus_1
// [[Rcpp::export]]
arma::vec compute_autocov_W_j_equal_1_from_autocov_X(const arma::vec autocov_vec, int n, int lag_treshold = -1) {
  int max_j = floor(log2(n)) - 1;
  double sum_power_2_max_j_minus_1 = sum_of_powers_of_2(1, max_j - 1);
  
  if (autocov_vec.n_elem < n + sum_power_2_max_j_minus_1 + 2) {
    stop("autocov vec is not large enough, it should be at least of length " + std::to_string(n + sum_power_2_max_j_minus_1 + 2));
  }
  // max h to compute for scale 1
  int max_h_to_compute_scale_1 = n + sum_power_2_max_j_minus_1;
  // create arma mat, save by column the autocovariance of the wavelet coefficient from 0 to n for each scale j
  arma::mat mat_cov_W(n+1, max_j, arma::fill::zeros);
  int j = 1;
  int L_j = pow(2, j);
  int M_j = n - L_j + 1;
  int M_j1 = n - pow(2, (j + 1)) + 1;
  arma::vec cov_W_vec_lag(max_h_to_compute_scale_1 + 1, arma::fill::zeros);
  for (int t = 0; t <= max_h_to_compute_scale_1; ++t) {
    cov_W_vec_lag(t) = get_cov_W_scale_1_from_autocov_cpp_with_treshold(t,autocov_vec, lag_treshold);
  }
  return(cov_W_vec_lag);
  
}


// [[Rcpp::export]]
arma::mat compute_all_cov_W_recursive_from_j_2(int n, arma::vec autocov_W_j_equal_1) {
  int max_j = floor(log2(n)) - 1;
  double sum_power_2_max_j_minus_1 = sum_of_powers_of_2(1, max_j - 1);
  // max h to compute for scale 1
  int max_h_to_compute_scale_1 = n + sum_power_2_max_j_minus_1;
  if (autocov_W_j_equal_1.n_elem < max_h_to_compute_scale_1) {
    stop("autocov vector of the wavelet coefficient is not large enough, it should be at least of length " + std::to_string(max_h_to_compute_scale_1));
  }
  // create arma mat, save by column the autocovariance of the wavelet coefficient from 0 to n for each scale j
  arma::mat mat_cov_W(n+1, max_j, arma::fill::zeros);
  // assign to first column of mat_cov_W
  mat_cov_W.col(0) = autocov_W_j_equal_1.subvec(0, n);
  //  save autocov of W at scale 1 in temporary vector that we upadte at each scale
  arma::vec cov_W_vec_lag = autocov_W_j_equal_1;
  // compute for all other scales
  for (int j = 2; j <= max_j; ++j) {
    int L_j = pow(2, j);
    int M_j = n - L_j + 1;
    int M_j1 = n - pow(2, (j + 1)) + 1;
    int max_h_to_compute = max_h_to_compute_scale_1 - sum_of_powers_of_2(1, (j-1));
    int L_j_previous_scale =  pow(2, (j-1));
    // save cov_W at previous scale
    arma::vec tmp = cov_W_vec_lag;
    for (int t = 0; t <= max_h_to_compute; ++t) {
      cov_W_vec_lag[t] =  1.5*tmp(t) + tmp(abs(t+L_j_previous_scale/2)) + tmp(abs(t-L_j_previous_scale/2)) + 0.25 * tmp(abs(t+L_j_previous_scale)) + 0.25 * tmp(abs(t-L_j_previous_scale));
    }
    // save in matrix
    mat_cov_W.col(j-1) = cov_W_vec_lag.subvec(0, n);
  }
  
  return mat_cov_W;
}



// [[Rcpp::export]]
double get_cov_wvar_cpp(int j, int k, int n, arma::mat mat_autocov_W){
  int J = std::floor(std::log2(n)) - 1;
  if (j + k > J) {
    stop("This function requires j+k <= J, i.e., not exceed the maximum scale of wavelet!");
  }
  
  // define constants
  double pow2j = std::pow(2, j);
  double pow2k = std::pow(2, k);
  double pow2jk = std::pow(2, j + k);
  double M_j = n - pow2j + 1;
  double M_jk = n - pow2jk + 1;
  double pow2jk_minus_1 = std::pow(2, j + k - 1);
  double pow2j_minus_1 = std::pow(2, j - 1);

  int index_max = std::max(M_jk - 1 + (pow2k - 2) * pow2j_minus_1 + pow2jk_minus_1,
                           M_jk - 1 + pow2jk_minus_1 - pow2j_minus_1);
  int index_min = std::min(-M_j + 1, -M_j + 1 + pow2jk_minus_1 - pow2j_minus_1);
  
  // Extract the vector of autocov of the wavelet coefficients from the Rcpp list
  arma::vec cov_W_vec = mat_autocov_W.col(j-1);
  
  double out = 0;
  for (int t = -M_j + 1; t <= M_jk - 1; ++t) {
    double C_lm = 0;
    for (int p = 0; p <= pow2k - 2; ++p) {
      C_lm += (p + 1) / pow2k * cov_W_vec(std::abs(t + p * pow2j_minus_1)) 
      + (pow2k - 1 - p) / pow2k * cov_W_vec(std::abs(t + p * pow2j_minus_1 + pow2jk_minus_1));
    }
    C_lm += cov_W_vec(std::abs(t + pow2jk_minus_1 - pow2j_minus_1));
    
    double tmp = M_jk * (t <= 0 && t >= (pow2j - pow2jk))
      + (M_jk - std::abs(t)) * (t > 0) + (M_jk - std::abs(t - pow2j + pow2jk)) * (t < pow2j - pow2jk);
    out += tmp * C_lm * C_lm;
  }
  return 2.0 / (M_j * M_jk) * out;
}


// Function that computes the variance of the wavelet variance at scale j from the autocovariance of the wavelet coefficients at scale j
// [[Rcpp::export]]
double get_var_wvar_j_from_autcov_W_j_cpp(int j, int n, arma::vec autocov_W) {
  int L_j = pow(2, j);
  int M_j = n - L_j + 1;
  double out = 0;
  
  for (int i = -(M_j - 1); i < M_j; ++i) {
    out += (M_j - std::abs(i)) * pow(autocov_W[std::abs(i)], 2);
  }
  
  return 2.0 / pow(M_j, 2) * out;
}

// [[Rcpp::export]]
//  function to compute the theoretical variance covariance matrix of the wavelet variance based on either the autocovariance or the process X or the autcovariance of the wavelet coefficent at scale 1
arma::mat get_theo_cov_matrix_wvar_cpp(int n, Rcpp::Nullable<arma::vec> autocov_vec_X = R_NilValue, Rcpp::Nullable<arma::vec> autocov_vec_W = R_NilValue, int num_off_diagonal = -1, int lag_treshold = -1){

  // compute max J 
  int max_j = std::floor(std::log2(n)) - 1;
  
  // check number of diagonal parameters, if equal to -1, set to max j
  if (num_off_diagonal == -1) {
    num_off_diagonal = max_j; // Set it to max_j by default
  }
  //  make sure that either autocov_vec_X or autocov_vec_W is provided
  if (autocov_vec_X.isNull() && autocov_vec_W.isNull()) {
    Rcpp::stop("Provide either the vector of autocovariance of X or the vector of autocovariance of the Wavelet coefficient at scale j=1.");
  }
  // Throw an error if both autocov_vec_X and autocov_vec_W are provided
  if (autocov_vec_X.isNotNull() && autocov_vec_W.isNotNull()) {
    Rcpp::stop("Error, both vector are provided. Provide either the vector of autocovariance of X or the vector of autocovariance of the Wavelet coefficient at scale j=1.");
  }
  //  create arma mat of n+ 1 by max j to save the vector of autocovariance of W per scale j
  arma::mat mat_autocov_W(n+1, max_j, arma::fill::zeros);
  
  // check length of autocovariance vector of X and use it directly if not null to compute the autocvariance of the Wavelet coefficents
  if(autocov_vec_X.isNotNull()){
    arma::vec autocov_vec_X2 = Rcpp::as<arma::vec>(autocov_vec_X);
    if (autocov_vec_X2.n_elem < n + sum_of_powers_of_2(1, max_j - 1) + 1) {
      stop("autocov vec is not large enough, it should be at least of length " + std::to_string(n + sum_of_powers_of_2(1, max_j - 1) + 1));
    }
    mat_autocov_W = compute_all_cov_wv_recursive_2_cpp_with_mat(n, autocov_vec_X2, lag_treshold);
  }
  //  Use autocovariance of the Wavelet coeffient if not null
  if(autocov_vec_W.isNotNull()){
    arma::vec autocov_vec_W2 = Rcpp::as<arma::vec>(autocov_vec_W);
    // check length of autocovariance vector of W
    if (autocov_vec_W2.n_elem < n + sum_of_powers_of_2(1, max_j - 1) + 1) {
      stop("autocov vec of the Wavelet coefficient is not large enough, it should be at least of length " + std::to_string(n + sum_of_powers_of_2(1, max_j - 1)+ 1));
    }
    //  compute autocovariance of W 
    mat_autocov_W = compute_all_cov_W_recursive_from_j_2(n,  autocov_vec_W2);
  }
  //  create armadillo vector of length max j
  arma::vec var_wv(max_j);

  // compute variance of wavelet variance for all scales based on the autocov of the wavelet coefficient at scale j
  for(int i = 1; i <= max_j; i++){
    var_wv(i-1)  = get_var_wvar_j_from_autcov_W_j_cpp(i, n, mat_autocov_W.col(i-1));
  }

  // create variance covariance matrix
  arma::mat cov_mat_wvar(max_j, max_j);

  //  assign variance of wavelet variance as diagonal of the matrix
  cov_mat_wvar.diag() = var_wv;

  // Calculate off-diagonal elements of the covariance matrix
  for (int j = 0; j < max_j - 1; ++j) {
    for (int k = j + 1; k < std::min(j + num_off_diagonal + 1, max_j); ++k) {
      cov_mat_wvar(j, k) = cov_mat_wvar(k, j) = get_cov_wvar_cpp(j + 1, k - j, n, mat_autocov_W );
    }
  }
  
  return cov_mat_wvar;
}



/*** R

# sigma_2_rw = 1
# n=1000
# max_j = floor(log2(n))-1
# min_autocov_W = n + sum(2^(1:(max_j-1))) +1
# vec_autocov_W_j_1 = rep(0, min_autocov_W)
# vec_autocov_W_j_1[1] = 1/4*sigma_2_rw
# test = get_theo_cov_matrix_wvar_cpp(n = n, autocov_vec_W = vec_autocov_W_j_1)

# source("R/theo_covariance_WV_using_wavelet_coef.R")
# theta = c(0.8,2)
# n = 1000
# max_j = floor(log2(n))-1
# min_autocov_X = n + sum(2^(1:(max_j-1))) + 2
# min_autocov_X
# autocov_vec = rep(0, min_autocov_X+1)
# for(i in 0:min_autocov_X){
#   autocov_vec[i+1] = get_cov_X(i, theta)
# }
# res2 = get_theo_cov_matrix_wvar_cpp(autocov_vec_X = autocov_vec, n = n)
# autocov_W_scale_1 = compute_autocov_W_j_equal_1_from_autocov_X(n = n, autocov_vec = autocov_vec)
# res3 = get_theo_cov_matrix_wvar_cpp(autocov_vec_W = autocov_W_scale_1 , n = n)
# all.equal(res2, res3)
# res_4 = get_theo_cov_matrix_wvar(n = n, theta = theta)
# all.equal(res2, res_4)
# microbenchmark::microbenchmark(
#   res2 = get_theo_cov_matrix_wvar_cpp(autocov_vec = autocov_vec, n = n),
#   res3 = get_theo_cov_matrix_wvar_cpp_2(autocov_vec_W = autocov_W_scale_1, n = n),
#   get_theo_cov_matrix_wvar(n = n, theta = theta), times = 5
# )
# res3 = get_theo_cov_matrix_wvar_cpp_2(autocov_vec_X = autocov_vec,autocov_vec_W = res1, n = n)
# res2 = compute_all_cov_W_recursive_from_j_2(n = n, autocov_W_j_equal_1 = res1)
# res3 = compute_all_cov_wv_recursive_2_cpp_with_mat(n, autocov_vec)
# all.equal(res2, res3)


# r(res2, res3)es1 = get_theo_cov_matrix_wvar_cpp(n = n, autocov_vec = autocov_vec)
# res2 = get_theo_cov_matrix_wvar(n = n, theta = theta)
# all.equal(res1, res2)

# verify

# length(res1)
# res2 = compute_all_cov_wv_recursive_2_cpp_with_mat(n, autocov_vec)
# res1[1:1001] - res2[,1]

# compute_all_cov_W_recursive_from_j_2(n = n,autocov_W_j_equal_1 = res1)
# get var wavelet variance at j= 1 from the autocovariance of X
# get_var_wvar_j_equal_1_cpp(n = n, autocov_vec = autocov_vec)
# # compute the autocov of the wavelet coefficients
# mat_autocov_W = compute_all_cov_wv_recursive_2_cpp_with_mat(n, autocov_vec)
# # get var wavelet variance at j= 1 from the autocovariance of the wavelet coefficients
# # get_var_wvar_j_from_autcov_W_j = function(j, n , autocov_W){
# #   L_j = 2^j
# #   M_j = n - L_j + 1
# #   out = 0 
# #   for(i in (-M_j+1):(M_j-1)){
# #     out = out + (M_j - abs(i))*autocov_W[abs(i)+1]^2
# #   }
# #   return(2/(M_j^2) * out)
# # }
# 
# 
# # compute the other variance of the wavelet variance for the other scales
# # get_var_wvar_j_from_autcov_W_j(j = 1, n = n, autocov_W = mat_autocov_W[,1])
# get_var_wvar_j_from_autcov_W_j_cpp(autocov_W = mat_autocov_W[,1], j = 1, n=n)
# vec_var_1 = rep(0, max_j)
# vec_var_1[1] = get_var_wvar_j_from_autcov_W_j_cpp(j = 1, n = n, autocov_W = mat_autocov_W[,1])
# for(i in 2:max_j){
#   vec_var_1[i] = get_var_wvar_j_from_autcov_W_j_cpp(j = i, n = n, autocov_W = mat_autocov_W[,i])
# }
# vec_var_1
# 
# vec_var_2 = rep(0, max_j)
# vec_var_2[1] = get_var_wvar_j_equal_1_cpp(n = n, autocov_vec = autocov_vec)
# for(i in 2:max_j){
#   vec_var_2[i] = get_var_wvar_j1_w_mat_autocov_W_cpp(i-1, n, mat_autocov_W);
# }
# vec_var_2
# all.equal(vec_var_1, vec_var_2)
# 
# # compute variance
# res1 = get_theo_cov_matrix_wvar_cpp(n = n, autocov_vec = autocov_vec)
# res2 = get_theo_cov_matrix_wvar_cpp_2(n = n, autocov_vec = autocov_vec)
# all.equal(res1, res2)
# 
# microbenchmark::microbenchmark(
#   get_theo_cov_matrix_wvar_cpp(n = n, autocov_vec = autocov_vec),
#   get_theo_cov_matrix_wvar_cpp_2(n = n, autocov_vec = autocov_vec)
#   
# )
# 
# get_cov_W_scale_1_from_autocov_cpp_with_treshold(h = 1000, autocov_vec = autocov_vec, lag_treshold = 1001)



# microbenchmark::microbenchmark(
#   # get_cov_W_scale_1_from_autocov_cpp_with_treshold(h = 1000, autocov_vec = autocov_vec),
#   # get_cov_W_scale_1_from_autocov_cpp_with_treshold(h = 1500, autocov_vec = autocov_vec, lag_treshold = 100), times = 1000
#   
#   # compute_all_cov_wv_recursive_2_cpp_with_mat(n = n, autocov_vec = autocov_vec),
#   # compute_all_cov_wv_recursive_2_cpp_with_mat(n = n, autocov_vec = autocov_vec, lag_treshold = 1000)
#   
#   get_theo_cov_matrix_wvar_cpp(n = n, autocov_vec = autocov_vec),
#   get_theo_cov_matrix_wvar_cpp(n = n, autocov_vec = autocov_vec, lag_treshold = 400)
# )



# source("R/theo_covariance_WV_using_wavelet_coef.R")
# theta = c(0.8,2)
# n = 500
# max_j = floor(log2(n))-1
# min_autocov_X = n + sum(2^(1:(max_j-1))) + 2
# autocov_vec = rep(0, min_autocov_X+1)
# for(i in 0:min_autocov_X){
#   autocov_vec[i+1] = get_cov_X(i, theta)
# }
# library(tictoc)
# test1 = get_theo_cov_matrix_wvar_cpp(n = n, autocov_vec = autocov_vec)
# test2 = get_theo_cov_matrix_wvar(n = n,theta = theta)
# all.equal(test1, test2)
# #
# plot(time_var_wvar)
# 
# benchmark = microbenchmark::microbenchmark(
#   get_theo_cov_matrix_wvar_cpp(n = n, autocov_vec = autocov_vec),
#   get_theo_cov_matrix_wvar(n = n,theta = theta), times = 5, unit = "s"
#   )
# # # benchmark
# summary(benchmark)[,"mean"][2]/summary(benchmark)[,"mean"][1]


# 
# library(plot.matrix)
# plot(test1)






# source("R/theo_covariance_WV_using_wavelet_coef.R")
# get_cov_X = function(h, theta){ # autocovariance function of AR1 X
#   phi = theta[1]
#   sigma2 = theta[2]
#   out = phi^(abs(h)) * sigma2/(1-phi^2)
#   return(out)
# }

#  compute autocovariance of the wavelet coefficient
# get_cov_W_scale_1_from_autocov = function(h, autocov_vec){ # this is f_j(h), covariance matrix of wavelet coef vector
#   # autocov vec is the vector of autocovariance of X starting at h = 0
#   j = 1
#   L_j = 2
#   # id1 = which(names(autocov_vec)==(abs(h)))
#   # id2 = which(names(autocov_vec)==(abs(h+1)))
#   # id3 = which(names(autocov_vec)==(abs(h-1)))
#   id1 = abs(h)+1
#   id2 = abs(h+1)+1
#   id3 = abs(h-1)+1
# 
#   tmp = 2*autocov_vec[id1] - autocov_vec[id2] - autocov_vec[id3]
#   out = 1/2^(2*j) * (L_j/2) * tmp
#   return(out)
# }
# 
# # get_cov_W_scale_1_from_autocov(h=10, autocov_vec=autocov_vec)
# # get_cov_W_scale_1_from_autocov_cpp(h=10, autocov_vec=autocov_vec)
# 
# compute_all_cov_wv_recursive_2 = function(n, autocov_vec){
#   
#   max_j = floor(log2(n))-1
#   
#   # make sure the autocov vec is large enough
#   if(length(autocov_vec) < n + sum(2^(1:(max_j-1))) + 2){
#     stop(paste("autocov vec is not large enough, it should be at least of length", n + sum(2^(1:(max_j-1))) + 2))
#   }
#   
#   max_h_to_compute_scale_1 = n + sum(2^(1:(max_j-1)))
#   lst_cov_wv_2 = list()
#   for(j in 1:max_j){
#     L_j = 2^j
#     M_j = n-L_j+1
#     M_j1 = n-2^(j+1)+1  # this is M_{j+1}
#     if(j == 1){
#       max_h_to_compute = max_h_to_compute_scale_1
#       cov_W_vec = rep(NA, max_h_to_compute+1) 
#       for (t in 0:max_h_to_compute) {
#         cov_W_vec[t+1] = get_cov_W_scale_1_from_autocov(h = t, autocov_vec = autocov_vec)
#       }
#       names(cov_W_vec) = 0:max_h_to_compute
#       lst_cov_wv_2[[1]] = cov_W_vec
#     }else if(j > 1){
#       max_h_to_compute = max_h_to_compute_scale_1 -  sum(2^(1:(j-1))) 
#       L_j_previous_scale =  2^(j-1)
#       cov_W_vec = rep(NA, max_h_to_compute+1) 
#       for (t in 0:max_h_to_compute) {
#         # find the terms required
#         id1 = which(names(lst_cov_wv_2[[j-1]])==t)
#         id2 = which(names(lst_cov_wv_2[[j-1]])== (abs(t+ L_j_previous_scale/2)))
#         id3 = which(names(lst_cov_wv_2[[j-1]])== (abs(t- L_j_previous_scale/2)))
#         id4 = which(names(lst_cov_wv_2[[j-1]])== (abs(t + L_j_previous_scale)))
#         id5 = which(names(lst_cov_wv_2[[j-1]])== (abs(t - L_j_previous_scale)))
#         res = 3/2 * lst_cov_wv_2[[j-1]][id1] + lst_cov_wv_2[[j-1]][id2] + lst_cov_wv_2[[j-1]][id3] +
#           1/4 * lst_cov_wv_2[[j-1]][id4] + 1/4 * lst_cov_wv_2[[j-1]][id5]
#         
#         # res =  1.5*lst_cov_wv_2[[j-1]][id1]  + lst_cov_wv_2[[j-1]][id2]  + lst_cov_wv_2[[j-1]][id3]  + lst_cov_wv_2[[j-1]][id4] + lst_cov_wv_2[[j-1]][id5]
#         cov_W_vec[t+1] = res
#       } 
#       names(cov_W_vec) = 0:max_h_to_compute
#       lst_cov_wv_2[[j]] = cov_W_vec
#     }
#   }
#   # remove extra terms
#   for(j in seq(length(lst_cov_wv_2))){
#     L_j = 2^j
#     M_j = n-L_j+1
#     lst_cov_wv_2[[j]] = unname(lst_cov_wv_2[[j]][1:(M_j-1+L_j/2+1)])
#   }
#   return(lst_cov_wv_2)
# }
# 
# # test1 = compute_all_cov_wv_recursive_2(n, autocov_vec)
# # test2 = compute_all_cov_wv_recursive_2_cpp(n, autocov_vec)
# # all.equal(test1 , test2)
# 
# get_var_wvar_j_equal_1 = function(n, theta){
#   
#   # n = 1000
#   # theta = c(0.8, 2)
#   
#   
#   j = 1
#   L_j = 2^j
#   M_j = n-L_j+1
#   h = 1/(4*(n-1))
#   
#   phi = theta[1]
#   sigma2 = theta[2]
#   
#   Sigma = matrix(NA, n,n)
#   for (l in 1:n) {
#     Sigma[1,l] = get_cov_X(h=l-1, theta=theta)
#   }
# 
#   S1 = 0
#   i = -n + 3
#   term1 = Sigma[1, abs(i)+1]^2
#   term2 = 2*Sigma[1, abs(i+1)+1]^2
#   for (i in (-n+3):(n-3)){
#     S1 = S1 + (n - 2 - abs(i))*(4*Sigma[1, abs(i)+1]^2 + 2*Sigma[1, abs(i+1)+1]^2
#                                 + Sigma[1, abs(i+1)+1]*(2*Sigma[1, abs(i-1)+1] - 8*Sigma[1, abs(i)+1]))
#   }
#   S1 = h^2*S1 # equation (12) of stef's note
#   
#   
#   S2 = 0
#   for (i in 2:(n-1)){
#     S2 = S2 + (Sigma[1, abs(i-1)+1] - Sigma[1, abs(i-2)+1])*(2*Sigma[1, abs(i-1)+1] - Sigma[1, abs(i)+1] - Sigma[1, abs(i-2)+1])
#   }
#   S2_prime = h^2*S2 # equation (21) of stef's note
#   
#   out = 2*S1 + 8*S2_prime + 4*h^2*((Sigma[1, 1] - Sigma[1, 2])^2 + (Sigma[1, n] - Sigma[1, n-1])^2)
#   return(out)
#   # return(S2_prime)
# }
# 
# # test3 = get_var_wvar_j_equal_1(n = 1000, theta = theta)
# # test4 = get_var_wvar_j_equal_1_cpp(n= 1000, autocov_vec = autocov_vec)
# 
# # all.equal(test3, test4)
# 
# get_var_wvar_j1_w_lst_autocov_W = function(j, n, lst_autocov_W){ 
#   
#   # # # 
#   # j=2
#   # n =1000
#   # lst_autocov_W = res4
#   
#   L_j = 2^j
#   M_j = n-L_j+1
#   M_j1 = n-2^(j+1)+1  # this is M_{j+1}
#   
#   if(M_j1 <= (1+L_j)){
#     return("This function requires M_{j+1} > 1+L_j")
#   }
#   if(j == 0){
#     return("This function only works for j>=1, i.e., can only find var of wv for at least scale 2")
#   }
#   
#   # a = 0.25 / M_j1 
#   # b = 0.5 / M_j1 
#   # c = 1 / M_j1
#   a = 0.25 
#   b = 0.5 
#   c = 1 
#   
#   zone1 = 1:(L_j/2)
#   zone2 = (1+L_j/2):L_j
#   zone3 = (1+L_j):M_j1
#   zone4 = (M_j1+1):(M_j1+L_j/2)
#   zone5 = (M_j1+L_j/2+1):(M_j1+L_j)
#   zone_list = list(zone1, zone2, zone3, zone4, zone5)
#   
#   # save all the autocov of wavelet coef needed in the computation,
#   # i.e., f_j(t) with t from 1-M_j-L_j/2 to M_j-1+L_j/2
#   # NOTE: THIS STEP CAN STILL BE IMPROVED BY SAVING AUTOCOV OF X IN ADVANCE, AND COMPUTE COV OF W AT J BASED ON A RECURSIVE FORM AT SCALE J-1!
#   cov_W_vec = rep(NA, (M_j-1+L_j/2)*2+1)
#   for (t in (1-M_j-L_j/2):(M_j-1+L_j/2)) {
#     cov_W_vec[t+M_j+L_j/2] = get_cov_W(t, j, theta)
#   }
#   # names(cov_W_vec) = (1-M_j-L_j/2):(M_j-1+L_j/2)
#   
#   #  extract vector of autocov of the wv at scale j
#   autcov_W_scale_j = lst_autocov_W[[j]]
#   length(autcov_W_scale_j)
#   
#   out = 0
#   
#   # t = 1
#   # part_k = a*autcov_W_scale_j[abs(t)+1] +
#   #   b*autcov_W_scale_j[abs(t+L_j/2)+1] +
#   #   a*autcov_W_scale_j[abs(t+L_j)+1]
#   
#   
#   for (index_l in 1:5) {
# 
#     for (index_k in 1:5) {
# 
#       # index_l = 1
#       # index_k = 1
# 
#       zone_l = zone_list[[index_l]]
#       zone_k = zone_list[[index_k]]
# 
#       dim_k = max(zone_k) - min(zone_k) + 1
#       dim_l = max(zone_l) - min(zone_l) + 1
#       diff1 = min(zone_k) - min(zone_l)
#       diff2 = max(zone_k) - max(zone_l)
#       diff_min = min(diff1, diff2)
#       diff_max = max(diff1, diff2)
#       t_max = max(zone_k) - min(zone_l)
#       t_min = min(zone_k) - max(zone_l)
# 
#       for (t in t_min:t_max) {
# 
#         if(index_k == 1){
#           # part_k = a*get_cov_W(t, j, theta) +
#           #   b*get_cov_W(t+L_j/2, j, theta) +
#           #   a*get_cov_W(t+L_j, j, theta)
# 
#           # t1 = t+M_j+L_j/2
#           # part_k = a*cov_W_vec[abs(t1)] +
#           #   b*cov_W_vec[abs(t1+L_j/2)] +
#           #   a*cov_W_vec[abs(t1+L_j)]
# 
#           part_k = a*autcov_W_scale_j[abs(t)+1] +
#             b*autcov_W_scale_j[abs(t+L_j/2)+1] +
#             a*autcov_W_scale_j[abs(t+L_j)+1]
#    
#         }
#         if(index_k == 2){
#           # part_k = (a+c)*get_cov_W(t, j, theta) +
#           #   2*b*get_cov_W(t+L_j/2, j, theta) +
#           #   b*get_cov_W(t-L_j/2, j, theta) +
#           #   a*get_cov_W(t+L_j, j, theta)
# 
#           # t1 = t+M_j+L_j/2
#           # part_k = (a+c)*cov_W_vec[abs(t1)] +
#           #   2*b*cov_W_vec[abs(t1+L_j/2)] +
#           #   b*cov_W_vec[abs(t1-L_j/2)] +
#           #   a*cov_W_vec[abs(t1+L_j)]
# 
#           part_k = (a+c)*autcov_W_scale_j[abs(t)+1] +
#             2*b*autcov_W_scale_j[abs(t+L_j/2)+1] +
#             b*autcov_W_scale_j[abs(t-L_j/2)+1] +
#             a*autcov_W_scale_j[abs(t+L_j)+1]
# 
# 
#         }
#         if(index_k == 3){
#           # part_k = (2*a+c)*get_cov_W(t, j, theta) +
#           #   2*b*get_cov_W(t+L_j/2, j, theta) +
#           #   2*b*get_cov_W(t-L_j/2, j, theta) +
#           #   a*get_cov_W(t+L_j, j, theta) +
#           #   a*get_cov_W(t-L_j, j, theta)
# 
#           # t1 = t+M_j+L_j/2
#           # part_k = (2*a+c)*cov_W_vec[abs(t1)] +
#           #   2*b*cov_W_vec[abs(t1+L_j/2)] +
#           #   2*b*cov_W_vec[abs(t1-L_j/2)] +
#           #   a*cov_W_vec[abs(t1+L_j)] +
#           #   a*cov_W_vec[abs(t1-L_j)]
# 
#           part_k = (2*a+c)*autcov_W_scale_j[abs(t)+1] +
#             2*b*autcov_W_scale_j[abs(t+L_j/2)+1] +
#             2*b*autcov_W_scale_j[abs(t-L_j/2)+1] +
#             a*autcov_W_scale_j[abs(t+L_j)+1] +
#             a*autcov_W_scale_j[abs(t-L_j)+1]
# 
#         }
#         if(index_k == 4){
#           # part_k = (a+c)*get_cov_W(t, j, theta) +
#           #   b*get_cov_W(t+L_j/2, j, theta) +
#           #   2*b*get_cov_W(t-L_j/2, j, theta) +
#           #   a*get_cov_W(t-L_j, j, theta)
# 
#           # t1 = t+M_j+L_j/2
#           # part_k = (a+c)*cov_W_vec[abs(t1)] +
#           #   b*cov_W_vec[abs(t1+L_j/2)] +
#           #   2*b*cov_W_vec[abs(t1-L_j/2)] +
#           #   a*cov_W_vec[abs(t1-L_j)]
#           #
#           part_k = (a+c)*autcov_W_scale_j[abs(t)+1] +
#             b*autcov_W_scale_j[abs(t+L_j/2)+1] +
#             2*b*autcov_W_scale_j[abs(t-L_j/2)+1] +
#             a*autcov_W_scale_j[abs(t-L_j)+1]
# 
#         }
#         if(index_k == 5){
#           # part_k = a*get_cov_W(t, j, theta) +
#           #   b*get_cov_W(t-L_j/2, j, theta) +
#           #   a*get_cov_W(t-L_j, j, theta)
# 
#           # t1 = t+M_j+L_j/2
#           # part_k = a*cov_W_vec[abs(t1)] +
#           #   b*cov_W_vec[abs(t1-L_j/2)] +
#           #   a*cov_W_vec[abs(t1-L_j)]
# 
#           #
#           part_k = a*autcov_W_scale_j[abs(t)+1] +
#             b*autcov_W_scale_j[abs(t-L_j/2)+1] +
#             a*autcov_W_scale_j[abs(t-L_j)+1]
#         }
# 
# 
#         if(index_l == 1){
#           # part_l = a*get_cov_W(-t, j, theta) +
#           #   b*get_cov_W(-t+L_j/2, j, theta) +
#           #   a*get_cov_W(-t+L_j, j, theta)
# 
#           # t1 = -t+M_j+L_j/2
#           # part_l = a*cov_W_vec[abs(t1)] +
#           #   b*cov_W_vec[abs(t1+L_j/2)] +
#           #   a*cov_W_vec[abs(t1+L_j)]
# 
# 
#           part_l = a*autcov_W_scale_j[abs(-t)+1] +
#             b*autcov_W_scale_j[abs(-t+L_j/2)+1] +
#             a*autcov_W_scale_j[abs(-t+L_j)+1]
#         }
#         if(index_l == 2){
#           # part_l = (a+c)*get_cov_W(-t, j, theta) +
#           #   2*b*get_cov_W(-t+L_j/2, j, theta) +
#           #   b*get_cov_W(-t-L_j/2, j, theta) +
#           #   a*get_cov_W(-t+L_j, j, theta)
# 
#           # t1 = -t+M_j+L_j/2
#           # part_l = (a+c)*cov_W_vec[abs(t1)] +
#           #   2*b*cov_W_vec[abs(t1+L_j/2)] +
#           #   b*cov_W_vec[abs(t1-L_j/2)] +
#           #   a*cov_W_vec[abs(t1+L_j)]
# 
# 
#           part_l = (a+c)*autcov_W_scale_j[abs(-t)+1] +
#             2*b*autcov_W_scale_j[abs(-t+L_j/2)+1] +
#             b*autcov_W_scale_j[abs(-t-L_j/2)+1] +
#             a*autcov_W_scale_j[abs(-t+L_j)+1]
#         }
#         if(index_l == 3){
#           # part_l = (2*a+c)*get_cov_W(-t, j, theta) +
#           #   2*b*get_cov_W(-t+L_j/2, j, theta) +
#           #   2*b*get_cov_W(-t-L_j/2, j, theta) +
#           #   a*get_cov_W(-t+L_j, j, theta) +
#           #   a*get_cov_W(-t-L_j, j, theta)
# 
#           # t1 = -t+M_j+L_j/2
#           # part_l = (2*a+c)*cov_W_vec[abs(t1)] +
#           #   2*b*cov_W_vec[abs(t1+L_j/2)] +
#           #   2*b*cov_W_vec[abs(t1-L_j/2)] +
#           #   a*cov_W_vec[abs(t1+L_j)] +
#           #   a*cov_W_vec[abs(t1-L_j)]
# 
#           part_l = (2*a+c)*autcov_W_scale_j[abs(-t)+1] +
#             2*b*autcov_W_scale_j[abs(-t+L_j/2)+1] +
#             2*b*autcov_W_scale_j[abs(-t-L_j/2)+1] +
#             a*autcov_W_scale_j[abs(-t+L_j)+1] +
#             a*autcov_W_scale_j[abs(-t-L_j)+1]
# 
#         }
#         if(index_l == 4){
#           # part_l = (a+c)*get_cov_W(-t, j, theta) +
#           #   b*get_cov_W(-t+L_j/2, j, theta) +
#           #   2*b*get_cov_W(-t-L_j/2, j, theta) +
#           #   a*get_cov_W(-t-L_j, j, theta)
# 
#           # t1 = -t+M_j+L_j/2
#           # part_l = (a+c)*cov_W_vec[abs(t1)] +
#           #   b*cov_W_vec[abs(t1+L_j/2)] +
#           #   2*b*cov_W_vec[abs(t1-L_j/2)] +
#           #   a*cov_W_vec[abs(t1-L_j)]
#           #
#           part_l = (a+c)*autcov_W_scale_j[abs(-t)+1] +
#             b*autcov_W_scale_j[abs(-t+L_j/2)+1] +
#             2*b*autcov_W_scale_j[abs(-t-L_j/2)+1] +
#             a*autcov_W_scale_j[abs(-t-L_j)+1]
# 
#         }
#         if(index_l == 5){
#           # part_l = a*get_cov_W(-t, j, theta) +
#           #   b*get_cov_W(-t-L_j/2, j, theta) +
#           #   a*get_cov_W(-t-L_j, j, theta)
# 
#           # t1 = -t+M_j+L_j/2
#           # part_l = a*cov_W_vec[abs(t1)] +
#           #   b*cov_W_vec[abs(t1-L_j/2)] +
#           #   a*cov_W_vec[abs(t1-L_j)]
# 
#           part_l = a*autcov_W_scale_j[abs(-t)+1] +
#             b*autcov_W_scale_j[abs(-t-L_j/2)+1] +
#             a*autcov_W_scale_j[abs(-t-L_j)+1]
# 
#         }
#         
#         # out = out + part_k + part_l
# 
#         out = out + (min(dim_k, dim_l)*(t>=diff_min & t<=diff_max) +
#                        (min(dim_k, dim_l) - abs(t-diff_max))*(t>diff_max) +
#                        (min(dim_k, dim_l) - abs(t-diff_min))*(t<diff_min)) * part_k * part_l
#       }
# 
#     }
#   }
#   # up to now, "out" equal to sum_l sum_k C_kl C_lk
#   # return(part_k)
#   return(2*out/(M_j1^2))
#   # return(out)
#   
#   # should return 2*out if a = 0.25/M_j1, b = 0.5/M_j1, c = 1/M_j1
# }
# 
# 
# # lst_autocov_W = compute_all_cov_wv_recursive_2_cpp(n = n, autocov_vec = autocov_vec)
# # get_var_wvar_j1_w_lst_autocov_W(j=2, n=1000, lst_autocov_W = lst_autocov_W)  
# # get_var_wvar_j1_w_lst_autocov_W_cpp(j=2, n=1000, lst_autocov_W = lst_autocov_W)
#   
#   
# get_var_wvar = function(j, n, theta){
#   if(j==1){
#     out = get_var_wvar_j_equal_1(n = n, theta = theta)
#   }
#   if(j>1){
#     out = get_var_wvar_j1(j = j-1, n = n, theta = theta)
#   }
#   return(out)
# }
# 
# # # test the variance of wavelet variance
# # test1 = vector(mode = "numeric", length= 8)
# # for(i in seq(8)){
# #   test1[i] = get_var_wvar(j = i, n = 1000, theta = theta)
# # }
# # test2 = get_var_wvar_cpp(n = 1000, autocov_vec = autocov_vec)
# # all.equal(test1, as.vector(test2))
# # microbenchmark::microbenchmark(
# #   for(i in seq(8)){
# #     test1[i] = get_var_wvar(j = i, n = 1000, theta = theta)
# #   },
# #   get_var_wvar_cpp(n = 1000, autocov_vec = autocov_vec), times = 10)
# 
# get_cov_wvar = function(j, k, n, theta){
#   # This function computes covariance of \hat{nu}_{j}^2 and \hat{nu}_{j+k}^2
#   
#   J = floor(log(n,2))-1
#   if(j+k > J){
#     return("This function requires j+k <= J, i.e., not exceed the maximum scale of wavelet!")
#   }
#   
#   M_j = n-2^j+1
#   M_jk = n-2^(j+k)+1
#   
#   index_max = max(M_jk-1 + (2^k-2)*2^(j-1) + 2^(j+k-1), 
#                   M_jk-1 + 2^(j+k-1) - 2^(j-1))
#   index_min = min(-M_j+1, -M_j+1+2^(j+k-1)-2^(j-1))
#   
#   # save all the autocov of wavelet coef needed in the computation,
#   # i.e., f_j(t) with t from index_min to index_max
#   cov_W_vec = rep(NA, index_max - index_min + 1)
#   for (i in index_min:index_max) {
#     cov_W_vec[i-index_min+1] = get_cov_W(h = i, j = j, theta = theta) 
#   }
#   
#   
#   out = 0
#   for (t in (-M_j+1) : (M_jk-1)) {
#     C_lm = 0
#     for (p in 0:(2^k-2)) {
#       C_lm = C_lm + (p+1)/(2^k) * cov_W_vec[t+p*2^(j-1)-index_min+1] + (2^k-1-p)/(2^k) * cov_W_vec[t+p*2^(j-1)+2^(j+k-1)-index_min+1]
#     }
#     C_lm = C_lm + cov_W_vec[t+2^(j+k-1)-2^(j-1)-index_min+1]
#     
#     tmp = M_jk*(t<=0 & t>=(2^j-2^(j+k))) + (M_jk-abs(t))*(t>0) + (M_jk-abs(t-2^j+2^(j+k)))*(t<2^j-2^(j+k))
#     out = out + tmp * C_lm^2
#   }
#   
#   # at this point, "out" corresponds to (sum_l sum_m C_lm^2)
#   
#   return(2/(M_j*M_jk) * out)
# }
# 
# 
# # get_cov_wvar(j = 5, k = 3, n = 1000, theta = theta)
# # get_cov_wvar_cpp(j=5, k=3, n=1000,  lst_autocov_W=lst_autocov_W)
# 
# get_theo_cov_matrix_wvar = function(n, theta){
#   J = floor(log(n,2))-1
#   cov_mat_wvar = matrix(NA, J, J)
#   
#   for (j in 1:J) {
#     cov_mat_wvar[j,j] = get_var_wvar(j = j, n = n, theta = theta)
#   }
#   
#   for (j in 1:(J-1)) {
#     for (k in (j+1):J) {
#       cov_mat_wvar[j,k] = cov_mat_wvar[k,j] = get_cov_wvar(j = j, k = k-j, n = n, theta = theta)
#     }
#   }
#   
#   return(cov_mat_wvar)
# }






# test1 = get_theo_cov_matrix_wvar_cpp(n = n, autocov_vec = autocov_vec)
# test2 = get_theo_cov_matrix_wvar(n = n, theta = theta)
# 
# all.equal(test1, test2)
# 
# microbenchmark::microbenchmark(get_theo_cov_matrix_wvar_cpp(n = n, autocov_vec = autocov_vec),
#                                get_theo_cov_matrix_wvar(n = n, theta = theta),
#                                unit = "s", times = 2)


# ASYMPTOTICS
# sqrt(n) (\hat{\nu} - nu_0) -> N(0, sigma^2)
# var(sqrt(n) \hat{\nu}) ->sigma^2
# v = var(\hat{\nu})
# sigma^2 appox v*n
# v1 = var(\hat{\nu})
# v2 = var(\hat{\nu})
# n1 and n2
# n1 << n2
# sigma^2 appox v1*n1
# sigma^2 appox v2*n2
# v2 appox v1*n1/n2
#   

# 
# //[[Rcpp::depends(RcppClock)]]
# // #include <RcppClock.h>

  
*/
