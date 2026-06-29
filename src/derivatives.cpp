//[[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
using namespace Rcpp;

// [[Rcpp::export]]
arma::mat deriv_ar1(double phi, double sigma2, const arma::vec& tau){
  unsigned int ntau = tau.n_elem;
  arma::mat D(ntau,2);
  
  //double phi_n = pow(phi, 0.5); // phi^(1/2)
  
  arma::vec phi_tau(ntau);
  arma::vec phi_tau_1ov2(ntau);
  arma::vec tausq = arma::square(tau);
  
  for(unsigned int i = 0; i<ntau; i++){
    phi_tau(i) = pow(phi, tau(i)); // phi^(tau)
    phi_tau_1ov2(i) = pow(phi, tau(i)/2.0); // phi^(tau/2)
  }
  
  // partial derivative with respect to phi
  D.col(0) = (2.0*sigma2)/(pow(phi - 1.0, 4.0)*pow(phi + 1.0, 2.0)*tausq) // common term (8v^2)/[(p-1)^4(p+1)^2*tau^2]
    % (-3.0 + tau - 2.0 * phi_tau_1ov2 % ( - 2.0 - tau + phi*(-4 +(-6 + tau)*phi))
         + phi_tau % (-1.0 - tau + phi* (-2.0 + (-3.0 + tau)*phi))  
         - phi * (6.0 - tau + phi * (9.0 + tau + tau * phi))
    );
  
  // partial derivative with respect to sigma2
  D.col(1) = (phi*(-8.0*phi_tau_1ov2+2.0*phi_tau+phi*tau+6.0)-tau)/(pow(phi-1.0,3.0)*(phi + 1.0)*tausq);
  
  return D;
}


// [[Rcpp::export]]
arma::mat deriv_wn(const arma::vec& tau){
  unsigned int ntau = tau.n_elem;
  arma::mat D(ntau, 1);
  D.col(0) = 1.0/tau;
  return D;
}
/*** R
deriv_ar1(1,2,2)
*/
