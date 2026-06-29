#include <numeric>
// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <iostream>
using namespace Rcpp;


// [[Rcpp::export]]
arma::vec test(arma::mat m){
  arma::vec v = m.row(0).t();
  return(v);
}



// [[Rcpp::export]]
int main() {
  int p = 10; 
  
  for (int i = 1; i <= p; ++i) {
    if (i == 5) {
      continue; 
    }
    std::cout << i << std::endl; 
  }
  
  return 0;
}

/*** R
mymat = matrix(1:4, ncol=2)
test(mymat)
main()
*/