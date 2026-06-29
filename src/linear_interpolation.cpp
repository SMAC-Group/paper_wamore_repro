#include <numeric>
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;


// [[Rcpp::export]]
arma::vec linear_interp_cpp(const arma::vec& x, const arma::vec& y, const arma::vec& xout) {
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







/*** R

# Test the function
# x <- c(1, 2, 3, 4, 5)
# y <- c(2, 3, 5, 7, 11)
# xout <- seq(1, 5, by = 0.1)
# 
# # Perform linear interpolation
# yout <- linear_interp_cpp(x, y, xout)
# yout_w_stats_approx = approx(x = x, y = y, xout = xout)$y
# all.equal(as.vector(yout), yout_w_stats_approx)
# microbenchmark::microbenchmark(linear_interp_cpp(x, y, xout), 
#                                approx(x = x, y = y, xout = xout))
# timesTwo(42)
*/
