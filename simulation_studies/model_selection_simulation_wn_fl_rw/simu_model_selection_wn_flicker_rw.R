# clean envir
rm(list=ls())

# pkg
library(Rcpp)
library(RcppArmadillo)
library(simts)
library(wv)
library(gmwmx)
library(unix)

# set memory because of big matrices
rlimit_as(4.5e10)

# Rcpp functions
# on cluster
sourceCpp("model_selection_wn_fl_rw/src/flicker_2.cpp") # flicker functions
sourceCpp("model_selection_wn_fl_rw/src/matrix_sigma_rw.cpp") # get matrix sigma RW
sourceCpp("model_selection_wn_fl_rw/src/fcts_for_missing.cpp") # Fct for generating omega and estimating vartheta
sourceCpp("model_selection_wn_fl_rw/src/i_minus_h_precompute.cpp") # precompute quantities on I-H to compute later 
sourceCpp("model_selection_wn_fl_rw/src/get_cov_wv_non_stationary.cpp") # variance of wv of non stationary process
sourceCpp("model_selection_wn_fl_rw/src/matrix_prod.cpp") # faster matrix product with armadillo
sourceCpp("model_selection_wn_fl_rw/src/get_cov_wv_recursive_cpp.cpp") # for sum power of 2

# # # local
# sourceCpp("src/flicker_2.cpp") # flicker functions
# sourceCpp("src/matrix_sigma_rw.cpp") # get matrix sigma RW
# sourceCpp("src/fcts_for_missing.cpp") # Fct for generating omega and estimating vartheta
# sourceCpp("src/i_minus_h_precompute.cpp") # precompute quantities on I-H to compute later
# sourceCpp("src/get_cov_wv_non_stationary.cpp") # variance of wv of non stationary process
# sourceCpp("src/matrix_prod.cpp") # faster matrix product with armadillo
# sourceCpp("src/get_cov_wv_recursive_cpp.cpp")

# test for covariance matrix of RW, here we use the vector of average autocovariance
# n=1000
# test_mat = get_sigma_mat_rw(n = n, gamma2 = 1)
# mean_diagonal_test_mat = mean_all_upper_diagonals(test_mat)
# get_mean_diagonal_rw = function(n, sigma_2_rw){
#   vec_mean_autocovariance = vector(mode = "numeric", length = n)
#   for(i in seq(n)){
#     k = i-1
#     vec_mean_autocovariance[i] = 1/(n-k) * (n-k)*(n-k+1)/2 * sigma_2_rw
#   }
#   return(vec_mean_autocovariance)
# }

# use this instead
# get_mean_diagonal_super_diagonals_cov_mat_rw_cpp(n=10, sigma_2_rw = 2)

# mean_diagonal_test_mat_2 = get_mean_diagonal_rw(n = n, sigma_2_rw = 1)
# all.equal(as.vector(mean_diagonal_test_mat), mean_diagonal_test_mat_2)
# microbenchmark::microbenchmark(get_mean_diagonal_rw(n = n, sigma_2_rw = 1))


# # define function to generate omega
generate_omega <- function(n, p1, p2, seed = NULL) {
  # create vector
  c1 <- 1000
  vec_omega <- vector(mode = "numeric", length = n + c1)
  vec_omega[1] <- 1
  if (!is.null(seed)) {
    set.seed(seed)
  }
  for (i in 2:(n + c1)) {
    # generate
    if (vec_omega[i - 1] == 1) {
      vec_omega[i] <- rbinom(n = 1, size = 1, prob = (1 - p1))
    } else if (vec_omega[i - 1] == 0) {
      vec_omega[i] <- rbinom(n = 1, size = 1, prob = p2)
    }
  }
  return(tail(vec_omega, n = n))
}

# define missingness
# generate omega
# missing_mechanism <- as.numeric(Sys.getenv("missing_mechanism"))


# for dev
missing_mechanism <- 1

if (missing_mechanism == 0) {
  p1 <- 0
  p2 <- .45
  pstar <- p2 / (p1 + p2)
} else if (missing_mechanism == 1) {
  p1 <- .05
  p2 <- .45
  pstar <- p2 / (p1 + p2)
} else if (missing_mechanism == 2) {
  p1 <- .05
  p2 <- .2
  pstar <- p2 / (p1 + p2)
} else if (missing_mechanism == 3) {
  p1 <- .05
  p2 <- .1166667
  pstar <- p2 / (p1 + p2)
} else if (missing_mechanism == 4) {
  p1 <- .1
  p2 <- .15
  pstar <- p2 / (p1 + p2)
} else if (missing_mechanism == 5) {
  p1 <- .1
  p2 <- .1
  pstar <- p2 / (p1 + p2)
}
pstar

# define sample size
# n <- as.numeric(Sys.getenv("n"))

n <- 20 * 365




# for dev
# n = 10 * 365


# compute max J
max_J <- floor(log2(n)) - 1
max_J_2 =  floor(log2(n)) - 2

tau_vec <- 2^(1:max_J)
tau_vec_2 = 2^(1:max_J_2)

#----------- define beta parameters
bias <- -12
trend <- 0.0083
sin_annual <- -4.07
cos_annual <- 0.106
sin_semi_annual <- 1.37
cos_semi_annual <- -0.29
beta <- c(
  bias,
  trend,
  sin_annual,
  cos_annual,
  sin_semi_annual,
  cos_semi_annual
)

# stochastic parameters
sigma_2_wn <- 50
sigma_2_fl <- 15


sigma_2_rw = as.numeric(Sys.getenv("sigma_2_rw"))


# for dev
# sigma_2_rw=0.01




# seq(0.00, .04, length.out = 11) for 20 years
# seq(0.00, .02, length.out = 11)

# plot_wv_wn_flicker_rw <- function(theta, n) {
#   
#   # theta is sigma2 wn  sigma2 flicker sigma2 rw
#   max_j <- floor(log2(n)) - 1
#   scales <- 2^(1:max_j)
#   autocov_wn <- vector(mode = "numeric", length = n)
#   autocov_wn[1] <- theta[1]
#   vec_mean_autocov_flicker <- vec_mean_autocov_powerlaw(-1, n) * theta[2]
#   wv_flicker <- autocovariance_to_wv(vec_mean_autocov_flicker, scales)
#   wv_wn <- autocovariance_to_wv(autocov_wn, scales)
#   wv_rw = rw_to_wv(gamma2 = theta[3], tau = scales)
#   wv_theo <- wv_wn + wv_flicker + wv_rw
#   plot(scales, wv_theo, log = "xy", type = "l", xaxt = "n", col = "darkorange")
#   axis(1, at = scales, labels = scales)
#   lines(scales, wv_flicker, col = "red")
#   lines(scales, wv_wn, col = "blue")
#   lines(scales, wv_rw, col = "green")
#   return(list("wv_theo"=wv_theo,
#               "wv_rw" = wv_rw,
#               "wv_flicker"=wv_flicker,
#               "wv_wn" = wv_wn))
# }

# define gamma
gamma= c(sigma_2_wn, sigma_2_fl, sigma_2_rw)

# theo_wv_epsilon = plot_wv_wn_flicker_rw(theta = gamma, n = n)

# define gamma init for optimization
if(sigma_2_rw==0){
  gamma_init =  c(log(sigma_2_wn), log(sigma_2_fl), log(.0001))
  
}else{
  gamma_init =  c(log(sigma_2_wn), log(sigma_2_fl), log(sigma_2_rw))
  
}


# create X matrix
X <- gmwmx::create_A_matrix(t_nogap = 1:n, n_seasonal = 2, jumps = NULL)

# get id
id_slurm <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))

# for dev
# id_slurm <- 1

# generate omega
set.seed(123 + id_slurm)
vec_omega <- generate_omega(n, p1 = p1, p2 = p2, seed = 123 + id_slurm)
# mean(vec_omega)

# generate residuals
set.seed(123 + id_slurm)
eps <- rnorm(
  n = n,
  mean = 0,
  sd = sqrt(sigma_2_wn)
) + gen_flicker(N = n, sigma = sqrt(sigma_2_fl)) + 
  cumsum(rnorm(n = n, mean = 0, sd = sqrt(sigma_2_rw)))




# plot(wvar(eps))
# # add theoretical
# lines(x=2^(1:max_J), y= theo_wv_epsilon[[1]])

# generate signal (full observed)
yy <- X %*% beta + eps

# introduce missing observations
y <- vec_omega * yy

# identify observed data points
id_observed <- which(y != 0)

# obtain X_sub, the design matrix of the observed data
X_sub <- X[id_observed, ]

# obtain y_sub, the vector of y only observed
y_sub <- y[id_observed]


# # define function for optimization for wn and flicker and rw
objective_function_wn_flicker_rw_w_missing <- function(theta, wv_obj, wv_variance_emp, tau_scales , n, quantities_D, approx_type, vec_autocov_omega, pstar_hat, no_missing=T, omega = NULL) {
  theta_t <- vector(mode = "numeric", length = 3)
  theta_t[1] <- exp(theta[1]) # sigma2 wn
  theta_t[2] <- exp(theta[2]) # sigma2 fl
  theta_t[3] = exp(theta[3])
  
  # theta_t=exp(res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1$par)
  
  
  # theta_t = gamma
  
  vec_mean_autocov <- vec_mean_autocov_powerlaw(-1, n) *  theta_t[2] # get mean of autocov for the flicker noise
  vec_mean_autocov[1] <- vec_mean_autocov[1] +   theta_t[1] # add variance of white noie to vec mean autocov
  vec_mean_autocov = vec_mean_autocov +   get_mean_diagonal_super_diagonals_cov_mat_rw_cpp(n =n, sigma_2_rw = theta_t[3])
  
  # approx with linear interpolation on errors
  vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
    mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
    mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
    sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
    vec_autocov = vec_mean_autocov, approx_type = approx_type
  )
  if(!no_missing){
    vec_mean_per_diag_w_missing = vec_mean_autocov_eps_hat * ( vec_autocov_omega + pstar_hat^2)
    theo_wv <- autocovariance_to_wv(vec_mean_per_diag_w_missing, tau = tau_scales)
    
  }else{
    theo_wv <- autocovariance_to_wv(vec_mean_autocov_eps_hat, tau = tau_scales )
    
  }
  nu_hat <- wv_variance_emp
  if (is.null(omega)) {
    omega <- diag(1 / (wv_obj$ci_low - wv_obj$ci_high)^2)
    
    # rescale appropriately
    n_scales_considered = length(tau_scales)
    omega = omega[1:n_scales_considered, 1:n_scales_considered]
  }
  
  difference <- nu_hat - theo_wv
  objective <- t(difference) %*% omega %*% difference
  return(objective)
}

# define function for optimization for wn and flicker
objective_function_wn_flicker_w_missing <- function(theta, wv_obj,wv_variance_emp, tau_scales , n, quantities_D, approx_type, vec_autocov_omega, pstar_hat, no_missing=T, omega = NULL) {
  theta_t <- vector(mode = "numeric", length = 2)
  theta_t[1] <- exp(theta[1]) # sigma2 wn
  theta_t[2] <- exp(theta[2]) # sigma2 fl
  
  # theta_t = gamma[1:2]
  
  
  vec_mean_autocov <- vec_mean_autocov_powerlaw(-1, n) *  theta_t[2] # get mean of autocov for the flicker noise
  vec_mean_autocov[1] <- vec_mean_autocov[1] +   theta_t[1] # add variance of white noie to vec mean autocov
  
  # approx with linear interpolation on errors
  vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
    mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
    mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
    sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
    vec_autocov = vec_mean_autocov, approx_type = approx_type
  )
  if(!no_missing){
    vec_mean_per_diag_w_missing = vec_mean_autocov_eps_hat * ( vec_autocov_omega + pstar_hat^2)
    theo_wv <- autocovariance_to_wv(vec_mean_per_diag_w_missing, tau = tau_scales)
    
  }else{
    theo_wv <- autocovariance_to_wv(vec_mean_autocov_eps_hat, tau =tau_scales)
    
  }
  nu_hat <- wv_variance_emp
  if (is.null(omega)) {
    omega <- diag(1 / (wv_obj$ci_low - wv_obj$ci_high)^2)
    # rescale appropriately
    n_scales_considered = length(tau_scales)
    omega = omega[1:n_scales_considered, 1:n_scales_considered]
    
  }
  
  difference <- nu_hat - theo_wv
  objective <- t(difference) %*% omega %*% difference
  return(objective)
}


# estimate model WN, FL and RW


# Start time GMWMX
# start_time_gmwmx = Sys.time()

# estimate beta hat only on the observed data
beta_hat <- .lm.fit(y = y_sub, x = X_sub)$coefficients

# obtain residuals
eps_hat_sub <- y_sub - X_sub %*% beta_hat

# fill in residuals vector (filled is with zero at the NA position)
eps_hat_filled <- vector(mode = "numeric", length = n)
eps_hat_filled[id_observed] <- eps_hat_sub

# obtain empirical wv variance on the "filled" vector
wv_emp_eps_hat_filled <- wv::wvar(eps_hat_filled)

# # compare with theoretical wv of eps hat \odot omega and the theoretical wv of the resiudla
# plot(wv_emp_eps_hat_filled)
# lines(x=2^(1:max_J), y= theo_wv_epsilon[[1]], col="red")
# 
# # compute theo wv for \hat{eps}\odot omega
# true_autocov_omega = create_vec_theo_autocov_omega_cpp(p1 = p1, p2 = p2, n)
# true_var_cov_omega = toeplitz(as.vector(true_autocov_omega))
# 
# # build the covariance matrix for the whole residuals process
# true_var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = sigma_2_rw)
# true_var_cov_mat_wn = sigma_2_wn * diag(n)
# true_var_cov_mat_flicker = var_cov_powerlaw_cpp(sigma2 = sigma_2_fl, kappa = -1, n = n)
# true_var_cov_mat_epsilon = true_var_cov_mat_rw+true_var_cov_mat_wn+true_var_cov_mat_flicker
# 
# # get var cov mat of epsilon hat approximated
# H <- X %*% solve(t(X) %*% X) %*% t(X)
# D <- diag(n) - H
# var_cov_mat_eps_hat = D%*%true_var_cov_mat_epsilon
# 
# # take average over all diagonals
# mean_autocov_eps_hat = mean_all_upper_diagonals(var_cov_mat_eps_hat)
# 
# # get var cov missingness
# vec_mean_autocov_eps_hat_odot_omega = mean_autocov_eps_hat * ( true_autocov_omega + pstar^2)
# 
# # get var cov mat of epilon hat times the process of missingness
# wv_eps_hat_w_missing = autocovariance_to_wv(vec_mean_autocov_eps_hat_odot_omega, tau = 2^(1:max_J))
# lines(x=2^(1:max_J), y= wv_eps_hat_w_missing, col="orange")
# 
# # check with the approximation used in the objective function
# true_vec_mean_autocov <- vec_mean_autocov_per_diag_2_cpp(-1, n) *  sigma_2_fl # get mean of autocov for the flicker noise
# true_vec_mean_autocov[1] <- true_vec_mean_autocov[1] +   sigma_2_wn # add variance of white noie to vec mean autocov
# true_vec_mean_autocov = true_vec_mean_autocov +   get_mean_diagonal_rw(n =n, sigma_2_rw = sigma_2_rw)
# quantities_D <- pre_compute_quantities_on_D_only_required_smarter_cpp(D, approx_type = "3")
# 
# # approx with linear interpolation on errors
# true_vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
#   mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
#   mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
#   sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
#   vec_autocov = true_vec_mean_autocov, approx_type = "3"
# )
# vec_mean_per_diag_w_missing = true_vec_mean_autocov_eps_hat * ( true_autocov_omega + pstar^2)
# true_theo_wv_eps_hat_w_omega <- autocovariance_to_wv(vec_mean_per_diag_w_missing, tau = 2^(1:max_J))
# lines(x=2^(1:max_J), y= true_theo_wv_eps_hat_w_omega, col="darkgreen")

# estimate parameters of the Markov process using the MLE
p_hat <- estimate_p1_p2_mle_cpp(vec_omega)
pstar_hat <- p_hat[2] / (p_hat[1] + p_hat[2])

# # get vec autocovariance theo omega
vec_autocov_omega <- create_vec_theo_autocov_omega_cpp(p1 = p_hat[1], p2 = p_hat[2], n)

# compute D
H <- X %*% solve(t(X) %*% X) %*% t(X)
D <- diag(n) - H

# precompute quantitiy on D
quantities_D <- pre_compute_quantities_on_D_only_required_smarter_cpp(D, approx_type = "3")

# define missingness case
if (missing_mechanism == 0) {
  no_missing <- T
} else {
  no_missing <- F
}

# fit gmwm on this empirical wv conidering model wn  + fl + rw
res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1 <- optim(
  par = gamma_init,
  fn = objective_function_wn_flicker_rw_w_missing,
  wv_obj = wv_emp_eps_hat_filled,
  wv_variance_emp= wv_emp_eps_hat_filled$variance, 
  tau_scales = wv_emp_eps_hat_filled$scales,
  n = n,
  quantities_D = quantities_D,
  approx_type = "3",
  vec_autocov_omega = vec_autocov_omega,
  pstar_hat = pstar_hat,
  no_missing = no_missing
)

# res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1$value

# estimated parameters
gamma_hat_gmwmx_3_first_gmwmx_wn_fl_rw_J_1 <- c(
  exp(res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1$par[1]),
  exp(res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1$par[2]),
  exp(res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1$par[3])
)

# # show fit of optim
# plot(wv_emp_eps_hat_filled)
# vec_mean_autocov <- vec_mean_autocov_powerlaw(-1, n) *  gamma_hat_gmwmx_3_first_gmwmx_wn_fl_rw_J_1[2] # get mean of autocov for the flicker noise
# vec_mean_autocov[1] <- vec_mean_autocov[1] +   gamma_hat_gmwmx_3_first_gmwmx_wn_fl_rw_J_1[1] # add variance of white noie to vec mean autocov
# vec_mean_autocov = vec_mean_autocov +   get_mean_diagonal_super_diagonals_cov_mat_rw_cpp(n =n, sigma_2_rw = gamma_hat_gmwmx_3_first_gmwmx_wn_fl_rw_J_1[3])
# 
# # approx with linear interpolation on errors
# vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
#   mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
#   mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
#   sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
#   vec_autocov = vec_mean_autocov, approx_type = "3"
# )
# vec_mean_per_diag_w_missing = vec_mean_autocov_eps_hat * ( vec_autocov_omega + pstar_hat^2)
# theo_wv <- autocovariance_to_wv(vec_mean_per_diag_w_missing, tau = wv_emp_eps_hat_filled$scales)
# lines(tau_vec, theo_wv, col ="red")


# build the covariance matrix for the whole residuals process
var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = gamma_hat_gmwmx_3_first_gmwmx_wn_fl_rw_J_1[3])
var_cov_mat_wn = gamma_hat_gmwmx_3_first_gmwmx_wn_fl_rw_J_1[1] * diag(n)
var_cov_mat_flicker = var_cov_powerlaw_cpp(sigma2 = gamma_hat_gmwmx_3_first_gmwmx_wn_fl_rw_J_1[2], kappa = -1, n = n)
var_cov_mat_epsilon = var_cov_mat_rw+var_cov_mat_wn+var_cov_mat_flicker

# # get var cov mat of epsilon hat approximated
# var_cov_mat_eps_hat = arma_matrix_prod(D,var_cov_mat_epsilon ) #D%*%var_cov_mat_epsilon
var_cov_mat_eps_hat = var_cov_mat_epsilon

# # get var cov missingness process
var_cov_omega = fast_toeplitz_matrix_from_vector_cpp(as.vector(vec_autocov_omega))

# # get var cov mat of epilon hat times the process of missingness
var_cov_eps_hat_w_missing = var_cov_mat_eps_hat * ( var_cov_omega + pstar_hat^2)

# 
# # check with wv
# plot(wv_emp_eps_hat_filled)
# vec_mean_autocov_eps_hat_w_missing = mean_all_upper_diagonals(var_cov_eps_hat_w_missing)
# # length(vec_mean_autocov_eps_hat_w_missing)
# wv_eps_hat = autocovariance_to_wv(acf = vec_mean_autocov_eps_hat_w_missing, tau = 2^max_J)
# lines(x = 2^(1:max_J), y= wv_eps_hat)

start_time_compute_var_cov_wv_method_full = Sys.time()

# get variance covariance of wv based on this matrix
var_cov_nu_hat = compute_cov_wv_cpp_approx_faster(Sigma_X = var_cov_eps_hat_w_missing)




# get inverse
inv_var_cov_nu_hat =  Matrix::solve(var_cov_nu_hat)

end_time_compute_var_cov_wv_method_full = Sys.time()

# get time difference
time_compute_var_cov_wv_method_full = difftime(end_time_compute_var_cov_wv_method_full, start_time_compute_var_cov_wv_method_full, units = "s")

# re-estimate gamma with optimal omega
# fit gmwm on this empirical wv
res_gmwmx_3_second_gmwmx_wn_fl_rw_scales_J_1 <- optim(
  par = res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1$par,
  fn = objective_function_wn_flicker_rw_w_missing,
  wv_obj = wv_emp_eps_hat_filled,
  wv_variance_emp= wv_emp_eps_hat_filled$variance, 
  tau_scales = wv_emp_eps_hat_filled$scales,
  n = n,
  quantities_D = quantities_D,
  approx_type = "3",
  vec_autocov_omega = vec_autocov_omega,
  omega = inv_var_cov_nu_hat,
  pstar_hat = pstar_hat,
  no_missing = no_missing
)


# obtain second estimate of gamma hat
# gamma_hat_gmwmx_second_gmwmx_wn_fl_rw_scales_J_1 <- c(
#   exp(res_gmwmx_3_second_gmwmx_wn_fl_rw_scales_J_1$par[1]),
#   exp(res_gmwmx_3_second_gmwmx_wn_fl_rw_scales_J_1$par[2]),
#   exp(res_gmwmx_3_second_gmwmx_wn_fl_rw_scales_J_1$par[3])
# )

# compute criterion with all scales
c_hat_wn_fl_rw_J_1 = res_gmwmx_3_second_gmwmx_wn_fl_rw_scales_J_1$value + 2 * 3

# estimate only the model wn + flicker
res_gmwmx_3_second_gmwmx_wn_fl_scales_J_1 <- optim(
  par = res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1$par[1:2],
  fn = objective_function_wn_flicker_w_missing,
  wv_obj = wv_emp_eps_hat_filled,
  wv_variance_emp= wv_emp_eps_hat_filled$variance, 
  tau_scales = wv_emp_eps_hat_filled$scales,
  n = n,
  quantities_D = quantities_D,
  approx_type = "3",
  vec_autocov_omega = vec_autocov_omega,
  omega = inv_var_cov_nu_hat,
  pstar_hat = pstar_hat,
  no_missing = no_missing
)

# extract the gamma hat
# gamma_hat_gmwmx_second_gmwmx_wn_fl_scales_J_1 = exp(res_gmwmx_3_second_gmwmx_wn_fl_scales_J_1$par)


# # # show fit of optim
# plot(wv_emp_eps_hat_filled)
# vec_mean_autocov <- vec_mean_autocov_powerlaw(-1, n) *  gamma_hat_gmwmx_3_first_gmwmx_wn_fl_rw_J_1[2] # get mean of autocov for the flicker noise
# vec_mean_autocov[1] <- vec_mean_autocov[1] +   gamma_hat_gmwmx_3_first_gmwmx_wn_fl_rw_J_1[1] # add variance of white noie to vec mean autocov
# 
# # approx with linear interpolation on errors
# vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
#   mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
#   mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
#   sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
#   vec_autocov = vec_mean_autocov, approx_type = "3"
# )
# vec_mean_per_diag_w_missing = vec_mean_autocov_eps_hat * ( vec_autocov_omega + pstar_hat^2)
# theo_wv <- autocovariance_to_wv(vec_mean_per_diag_w_missing, tau = wv_emp_eps_hat_filled$scales)
# lines(tau_vec, theo_wv, col ="red")


# save c hat wn fl j1
c_hat_wn_fl_J_1 = res_gmwmx_3_second_gmwmx_wn_fl_scales_J_1$value + 2*2

# save if 
c_hat_wn_fl_rw_smaller_than_c_hat_wn_fl_whole_matrix_J_1 = c_hat_wn_fl_rw_J_1<c_hat_wn_fl_J_1



# # perform Hansen J-test goodnes of fit
# alpha=.05
# dof_wn_fl_rw = max_J - 3
# critical_value_hansen_j_test_wn_fl_rw = qchisq(p = 1-alpha, df = dof_wn_fl_rw)

# test that WN FL RW is the valid model
# J_stat_greater_than_critical_value = res_gmwmx_3_second_gmwmx_wn_fl_rw$value >critical_value_hansen_j_test_wn_fl_rw



# end_time_gmwmx = Sys.time()
# time_gmwmx <-   difftime(end_time_gmwmx, start_time_gmwmx, units = "secs")







# -----------------------------------------------------------------
# -NOW we compute do the whole estimation and model selection procedure with one less scales with the variance of the WV 
# computed still with the variance of the wv computed on the whole matrix of the variance of epsilon hat



inv_var_cov_nu_hat_J_2 = inv_var_cov_nu_hat[1:max_J_2, 1:max_J_2]

# fit gmwm on this empirical wv
res_gmwmx_3_second_gmwmx_wn_fl_rw_scales_J_2 <- optim(
  par = res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1$par,
  fn = objective_function_wn_flicker_rw_w_missing,
  wv_obj = wv_emp_eps_hat_filled,
  wv_variance_emp= wv_emp_eps_hat_filled$variance[1:max_J_2], 
  tau_scales = wv_emp_eps_hat_filled$scales[1:max_J_2],
  n = n,
  quantities_D = quantities_D,
  approx_type = "3",
  vec_autocov_omega = vec_autocov_omega,
  omega = inv_var_cov_nu_hat_J_2,
  pstar_hat = pstar_hat,
  no_missing = no_missing
)

# compute criterion for wn flicker rw with J_2
c_hat_wn_fl_rw_J_2 = res_gmwmx_3_second_gmwmx_wn_fl_rw_scales_J_2$value + 2 * 3

# estimate only the model wn + flicker
res_gmwmx_3_second_gmwmx_wn_fl_scales_J_2 <- optim(
  par = res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1$par[1:2],
  fn = objective_function_wn_flicker_w_missing,
  wv_obj = wv_emp_eps_hat_filled,
  wv_variance_emp= wv_emp_eps_hat_filled$variance[1:max_J_2], 
  tau_scales = wv_emp_eps_hat_filled$scales[1:max_J_2],
  n = n,
  quantities_D = quantities_D,
  approx_type = "3",
  vec_autocov_omega = vec_autocov_omega,
  omega = inv_var_cov_nu_hat_J_2,
  pstar_hat = pstar_hat,
  no_missing = no_missing
)

# save c hat 
c_hat_wn_fl_J_2 = res_gmwmx_3_second_gmwmx_wn_fl_scales_J_2$value + 2*2

# save if 
c_hat_wn_fl_rw_smaller_than_c_hat_wn_fl_whole_matrix_J_2 = c_hat_wn_fl_rw_J_2<c_hat_wn_fl_J_2





# ------------------------------------- NOW we compute the variance of the wavelet variance 
# using the formula ssuming stationarity on the vector of avecage autocovariance
# ofr the epsilon hat times omega vecotr  with all scales

# minimum n required for computing var of wv
min_n_to_get_var_wv <- length(vec_omega) + sum_of_powers_of_2(1, max_J - 1) + 2

vec_mean_autocov <- vec_mean_autocov_powerlaw(-1, length(vec_omega)) * gamma_hat_gmwmx_3_first_gmwmx_wn_fl_rw_J_1[2]
vec_mean_autocov[1] <- vec_mean_autocov[1] + gamma_hat_gmwmx_3_first_gmwmx_wn_fl_rw_J_1[1]
vec_mean_autocov = vec_mean_autocov + get_mean_diagonal_super_diagonals_cov_mat_rw_cpp(n = n, sigma_2_rw = gamma_hat_gmwmx_3_first_gmwmx_wn_fl_rw_J_1[3])

# get mean autocov of (I-H)Sigma
vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
  mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
  mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
  sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
  vec_autocov = vec_mean_autocov,
  approx_type = "3"
)

# get autocov of process times markov process
autocov_wn_fl_rw_times_omega <- vec_mean_autocov_eps_hat * (vec_autocov_omega + pstar_hat^2)

# lines(x=tau_vec, autocovariance_to_wv(acf = autocov_wn_fl_rw_times_omega, tau=tau_vec), col ="orange", lwd=5)# fill in zero after this entry to compute autocovariance of wavelet coefficients of all scales

# format for function to compute it (to modify)
# autocov of wavelet coef will be wrong for some entries but the one used will be correct
autocov_wn_fl_times_omega_w_zeroes <- vector(mode = "numeric", length = min_n_to_get_var_wv)
autocov_wn_fl_times_omega_w_zeroes[1:(length(vec_omega))] <- autocov_wn_fl_rw_times_omega

# get variance of wv based on this process

start_time_compute_var_cov_wv_stationary_approx = Sys.time()

Sigma_wv <- get_theo_cov_matrix_wvar_cpp(n = n, autocov_vec_X = autocov_wn_fl_times_omega_w_zeroes)
inv_var_cov_nu_hat_stationary_approx <- Matrix::solve(Sigma_wv)
end_time_compute_var_cov_wv_stationary_approx = Sys.time()

# compute time
time_compute_var_cov_wv_stationary_approx = difftime(end_time_compute_var_cov_wv_stationary_approx, start_time_compute_var_cov_wv_stationary_approx, units = "s")
# norm(x = (inv_var_cov_nu_hat-inv_var_cov_nu_hat_stationarity_approx ))

# res estimate using this matrix of weighting and compute criteria
res_gmwmx_3_second_gmwmx_wn_fl_rw_stationary_approx_scales_J_1 <- optim(
  par = res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1$par,
  fn = objective_function_wn_flicker_rw_w_missing,
  wv_obj = wv_emp_eps_hat_filled,
  wv_variance_emp= wv_emp_eps_hat_filled$variance, 
  tau_scales = wv_emp_eps_hat_filled$scales,
  n = n,
  quantities_D = quantities_D,
  approx_type = "3",
  vec_autocov_omega = vec_autocov_omega,
  omega = inv_var_cov_nu_hat_stationary_approx,
  pstar_hat = pstar_hat,
  no_missing = no_missing
)


# compute criterion with all scales
c_hat_wn_fl_rw_stationary_approx_J_1 = res_gmwmx_3_second_gmwmx_wn_fl_rw_stationary_approx_scales_J_1$value + 2 * 3

# estimate only the model wn + flicker
res_gmwmx_3_second_gmwmx_wn_fl_stationary_approx_scales_J_1 <- optim(
  par = res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1$par[1:2],
  fn = objective_function_wn_flicker_w_missing,
  wv_obj = wv_emp_eps_hat_filled,
  wv_variance_emp= wv_emp_eps_hat_filled$variance, 
  tau_scales = wv_emp_eps_hat_filled$scales,
  n = n,
  quantities_D = quantities_D,
  approx_type = "3",
  vec_autocov_omega = vec_autocov_omega,
  omega = inv_var_cov_nu_hat_stationary_approx,
  pstar_hat = pstar_hat,
  no_missing = no_missing
)

# extract the gamma hat
# gamma_hat_gmwmx_second_gmwmx_wn_fl_scales_J_1 = exp(res_gmwmx_3_second_gmwmx_wn_fl_scales_J_1$par)

# save c hat wn fl j1 stationary approx
c_hat_wn_fl_stationary_approx_J_1 = res_gmwmx_3_second_gmwmx_wn_fl_stationary_approx_scales_J_1$value + 2*2

# save if 
c_hat_wn_fl_rw_smaller_than_c_hat_wn_fl_stationary_approx_J_1 = c_hat_wn_fl_rw_stationary_approx_J_1<c_hat_wn_fl_stationary_approx_J_1






# ------------------------------------- NOW we use the vector of average autocovariance with 1 scales less




inv_var_cov_nu_hat_stationary_approx_J_2 = inv_var_cov_nu_hat_stationary_approx[1:max_J_2, 1:max_J_2]


# res estimate using this matrix of weighting and compute criteria
res_gmwmx_3_second_gmwmx_wn_fl_rw_stationary_approx_scales_J_2 <- optim(
  par = res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1$par,
  fn = objective_function_wn_flicker_rw_w_missing,
  wv_obj = wv_emp_eps_hat_filled,
  wv_variance_emp= wv_emp_eps_hat_filled$variance[1:max_J_2], 
  tau_scales = wv_emp_eps_hat_filled$scales[1:max_J_2],
  n = n,
  quantities_D = quantities_D,
  approx_type = "3",
  vec_autocov_omega = vec_autocov_omega,
  omega = inv_var_cov_nu_hat_stationary_approx_J_2,
  pstar_hat = pstar_hat,
  no_missing = no_missing
)


# compute criterion with all scales
c_hat_wn_fl_rw_stationary_approx_J_2 = res_gmwmx_3_second_gmwmx_wn_fl_rw_stationary_approx_scales_J_2$value + 2 * 3

# estimate only the model wn + flicker
res_gmwmx_3_second_gmwmx_wn_fl_stationary_approx_scales_J_2 <- optim(
  par = res_gmwmx_3_first_gmwmx_wn_fl_rw_scales_J_1$par[1:2],
  fn = objective_function_wn_flicker_w_missing,
  wv_obj = wv_emp_eps_hat_filled,
  wv_variance_emp= wv_emp_eps_hat_filled$variance[1:max_J_2], 
  tau_scales = wv_emp_eps_hat_filled$scales[1:max_J_2],
  n = n,
  quantities_D = quantities_D,
  approx_type = "3",
  vec_autocov_omega = vec_autocov_omega,
  omega = inv_var_cov_nu_hat_stationary_approx_J_2,
  pstar_hat = pstar_hat,
  no_missing = no_missing
)

# extract the gamma hat
# gamma_hat_gmwmx_second_gmwmx_wn_fl_scales_J_1 = exp(res_gmwmx_3_second_gmwmx_wn_fl_scales_J_1$par)

# save c hat wn fl j1 stationary approx
c_hat_wn_fl_stationary_approx_J_2 = res_gmwmx_3_second_gmwmx_wn_fl_stationary_approx_scales_J_2$value + 2*2

# save if 
c_hat_wn_fl_rw_smaller_than_c_hat_wn_fl_stationary_approx_J_2 = c_hat_wn_fl_rw_stationary_approx_J_2<c_hat_wn_fl_stationary_approx_J_2





# ---------------------------------------------------------------------------------- MLE




# # estimate with MLE in Hector model WN and  FL (no random walk)
# 
# # create temporary folders which change for each simu
# working_folder <- paste0("~/tmp/RtmpTsQ1Cj/bSDjS97oEuxnNRIB", "_",  sigma_2_rw, "_" , id_slurm)
# 
# print(working_folder)
# 
# # #  create working folder
# dir.create(working_folder,
#            showWarnings = F,
#            recursive = T
# )
# 
# # copy mom and control file
# 
# create.gnssts <- function(t,
#                           y,
#                           jumps = NULL,
#                           sampling_period = 1,
#                           vec_tanh_mid_point,
#                           vec_tanh_length) {
#   # t =   data[1,1]:(tail(data[,1],1))
#   # y = yy
#   # sampling_period = 1
#   
#   
#   # TODO: add further consistency checks
#   
#   if (length(t) != length(y)) {
#     stop("t and y must have the same lenght")
#   }
#   
#   x <- list()
#   
#   x$t <- as.numeric(t)
#   x$y <- as.numeric(y)
#   
#   valid_jumps <- which(jumps > t[1] & jumps < tail(t, 1))
#   
#   if (any(valid_jumps == FALSE)) {
#     warning("some jumps are outside the provided time range, ignored")
#   }
#   
#   x$jumps <- jumps[valid_jumps]
#   x$sampling_period <- sampling_period
#   
#   # if no jumps, specify jumps to NULL
#   if (length(x$jumps) == 0) {
#     x$jumps <- NULL
#   }
#   
#   
#   x$vec_tanh_mid_point <- vec_tanh_mid_point
#   x$vec_tanh_length <- vec_tanh_length
#   
#   # set class
#   class(x) <- "gnssts"
#   
#   invisible(x)
# }
# 
# 
# write.gnssts <- function(x, filename, format = "mom") {
#   # x = gnssts_obj
#   # filename = "test.mom"
#   # format="mom"
#   
#   if (!("gnssts" %in% class(x))) {
#     stop("x must be a gnssts object")
#   }
#   
#   if (format == "mom") {
#     if (substr(filename, nchar(filename) - 3, nchar(filename)) != ".mom") {
#       stop("filename must end with '.mom'")
#     }
#     
#     headers <- c(sprintf("# sampling period %.6f", x$sampling_period))
#     if (!is.null(x$jumps[1])) {
#       for (i in seq_along(x$jumps)) {
#         headers[i + 1] <- sprintf("# offset %.6f", x$jumps[i])
#       }
#     }
#     if (!is.null(x$vec_tanh_mid_point)) {
#       for (i in seq_along(x$vec_tanh_mid_point)) {
#         headers[i + length(jumps) + 1] <- paste0(
#           sprintf("# tanh %.6f", x$vec_tanh_mid_point[i]),
#           sprintf(" %4f", x$vec_tanh_length[i])
#         )
#       }
#     }
#     
#     
#     
#     con <- file(filename, "w")
#     writeLines(headers, con)
#     
#     write.table(
#       cbind(
#         x$t,
#         x$y
#       ),
#       file = con,
#       row.names = FALSE,
#       col.names = FALSE,
#       append = TRUE
#     )
#     
#     close(con)
#   } else {
#     stop(sprintf("format '%s' not supported", format))
#   }
# }
# 
# 
# 
# t_full= 1:n
# t_observed = t_full[id_observed]
# 
# # length(y_sub)
# # length(t_observed)
# gnssts_obj <- gmwmx::create.gnssts(
#   t = t_observed,
#   y = y_sub,
#   jumps = NULL
# )
# 
# # define filename for mom file of data generated
# file_name_data <- paste0("simu_i_data", "_",sigma_2_rw,"_",   id_slurm , ".mom")
# print(file_name_data)
# 
# # write it
# write.gnssts(gnssts_obj, format = "mom", filename = file_name_data)
# 
# # copy mom file to temporary directory
# system(paste0("cp ", file_name_data, " ", working_folder, "/simu_i_data.mom"))
# 
# # copy control file in temporary directory
# system(paste0("cp  model_selection_wn_fl_rw/ctl_file_simu_i_wn_fl.ctl ", working_folder))
# 
# # on local machine copy control file in temporary directory
# # system(paste0("cp  R/model_selection_simulation_wn_fl_rw/ctl_file_simu_i_wn_fl.ctl ", working_folder))
# 
# cmd <- sprintf(
#   "cd %s ; %s '%s'",
#   working_folder,
#   "~/hector/bin/estimatetrend",
#   "ctl_file_simu_i_wn_fl.ctl"
# )
# 
# 
# # on local machine
# # cmd = sprintf("cd %s ; %s '%s'", working_folder, "estimatetrend", "ctl_file_simu_i_wn_fl.ctl")
# 
# # time
# start_time_hector_wn_fl <- Sys.time()
# timing <- system.time({
#   out <- system(cmd, intern = TRUE)
# })
# # time
# end_time_hector_wn_fl <- Sys.time()
# 
# json <- rjson::fromJSON(file = paste(working_folder, "estimatetrend.json",
#                                      sep =
#                                        "/"
# ))
# 
# time_hector_wn_fl <-
#   difftime(end_time_hector_wn_fl, start_time_hector_wn_fl, units = "secs")
# 
# # extract AIC and BIC
# AIC_mle_wn_fl = json$AIC
# BIC_mle_wn_fl = json$BIC
# 
# # estimate with MLE in Hector model WN FL RW
# 
# # copy mom file to temporary directory
# system(paste0("mv ", file_name_data, " ", working_folder, "/simu_i_data.mom"))
# 
# # copy control file in temporary directory
# system(paste0("cp  model_selection_wn_fl_rw/ctl_file_simu_i_wn_fl_rw.ctl ", working_folder))
# 
# # on local machine copy control file in temporary directory
# # system(paste0("cp  R/model_selection_simulation_wn_fl_rw/ctl_file_simu_i_wn_fl_rw.ctl ", working_folder))
# 
# cmd <- sprintf(
#   "cd %s ; %s '%s'",
#   working_folder,
#   "~/hector/bin/estimatetrend",
#   "ctl_file_simu_i_wn_fl_rw.ctl"
# )
# 
# 
# # on local machine
# # cmd = sprintf("cd %s ; %s '%s'", working_folder, "estimatetrend", "ctl_file_simu_i_wn_fl_rw.ctl")
# 
# # time
# start_time_hector_wn_fl_rw <- Sys.time()
# timing <- system.time({
#   out <- system(cmd, intern = TRUE)
# })
# 
# # time
# end_time_hector_wn_fl_rw <- Sys.time()
# 
# json <- rjson::fromJSON(file = paste(working_folder, "estimatetrend.json",
#                                      sep =
#                                        "/"
# ))
# 
# 
# time_hector_wn_fl_rw <-
#   difftime(end_time_hector_wn_fl_rw, start_time_hector_wn_fl_rw, units = "secs")
# 
# # extract AIC and BIC
# AIC_mle_wn_fl_rw = json$AIC
# BIC_mle_wn_fl_rw = json$BIC
# 
# 
# # save if AIC of wn_fl_rw is smaller than AIC of wn_fl
# aic_wn_fl_rw_smaller_than_aic_wn_fl = AIC_mle_wn_fl_rw < AIC_mle_wn_fl






# ------------------------------------------------------ SAVE simu data


# define df
df_to_save <- data.frame(matrix(NA, ncol = 22))
colnames(df_to_save) <- c(
  "id_slurm",
  "n",
  "sigma_2_wn",
  "sigma_2_fl",
  "sigma_2_rw",
  "p_1", "p_2",
  "beta_trend",
  
  "c_hat_wn_fl_whole_mat_J_1",
  "c_hat_wn_fl_rw_whole_mat_J_1", 
  "c_hat_wn_fl_rw_whole_mat_J_1_smaller_than_c_hat_wn_fl_whole_mat_J_1",
  
  "c_hat_wn_fl_whole_mat_J_2",
  "c_hat_wn_fl_rw_whole_mat_J_2", 
  "c_hat_wn_fl_rw_whole_mat_J_2_smaller_than_c_hat_wn_fl_whole_mat_J_2",
  
  "c_hat_wn_fl_rw_stationary_approx_J_1",
  "c_hat_wn_fl_stationary_approx_J_1",
  "c_hat_wn_fl_rw_stationary_approx_J_1_smaller_than_c_hat_wn_fl_stationary_approx_J_1",
  
  "c_hat_wn_fl_rw_stationary_approx_J_2",
  "c_hat_wn_fl_stationary_approx_J_2",
  "c_hat_wn_fl_rw_stationary_approx_J_2_smaller_than_c_hat_wn_fl_stationary_approx_J_2",
  
  "time_compute_var_wv_whole_mat",
  "time_compute_var_wv_stationary_approx"
  
  
  

  
)

# fill df
df_to_save[1, "id_slurm"] <- id_slurm
df_to_save[1, "n"] <- n
df_to_save[1, "sigma_2_wn"] <- sigma_2_wn
df_to_save[1, "sigma_2_fl"] <-  sigma_2_fl
df_to_save[1, "sigma_2_rw"] <-  sigma_2_rw
df_to_save[1, "p_1"] <- p1
df_to_save[1, "p_2"] <- p2
df_to_save[1, "beta_trend"] <- beta[2]

df_to_save[1, "c_hat_wn_fl_rw_whole_mat_J_1"]  = c_hat_wn_fl_rw_J_1
df_to_save[1, "c_hat_wn_fl_whole_mat_J_1"] = c_hat_wn_fl_J_1
df_to_save[1, "c_hat_wn_fl_rw_whole_mat_J_1_smaller_than_c_hat_wn_fl_whole_mat_J_1"]  = c_hat_wn_fl_rw_smaller_than_c_hat_wn_fl_whole_matrix_J_1

df_to_save[1, "c_hat_wn_fl_rw_whole_mat_J_2"] = c_hat_wn_fl_rw_J_2
df_to_save[1, "c_hat_wn_fl_whole_mat_J_2"]  = c_hat_wn_fl_J_2
df_to_save[1, "c_hat_wn_fl_rw_whole_mat_J_2_smaller_than_c_hat_wn_fl_whole_mat_J_2"] = c_hat_wn_fl_rw_smaller_than_c_hat_wn_fl_whole_matrix_J_2

df_to_save[1, "c_hat_wn_fl_rw_stationary_approx_J_1"]  = c_hat_wn_fl_rw_stationary_approx_J_1
df_to_save[1, "c_hat_wn_fl_stationary_approx_J_1"]  = c_hat_wn_fl_stationary_approx_J_1
df_to_save[1, "c_hat_wn_fl_rw_stationary_approx_J_1_smaller_than_c_hat_wn_fl_stationary_approx_J_1"] = c_hat_wn_fl_rw_smaller_than_c_hat_wn_fl_stationary_approx_J_1

df_to_save[1, "c_hat_wn_fl_rw_stationary_approx_J_2"] = c_hat_wn_fl_rw_stationary_approx_J_2
df_to_save[1, "c_hat_wn_fl_stationary_approx_J_2"] = c_hat_wn_fl_stationary_approx_J_2
df_to_save[1, "c_hat_wn_fl_rw_stationary_approx_J_2_smaller_than_c_hat_wn_fl_stationary_approx_J_2"] = c_hat_wn_fl_rw_smaller_than_c_hat_wn_fl_stationary_approx_J_2

df_to_save[1, "time_compute_var_wv_whole_mat"]  = time_compute_var_cov_wv_method_full
df_to_save[1, "time_compute_var_wv_stationary_approx"] = time_compute_var_cov_wv_stationary_approx




















# -------------------------------------- data saving for mle

# n, id_slurm, , sigma_2_fl, sigma_2_wn, p1, p2,
# c_hat_wn_fl, c_hat_wn_fl_rw, c_hat_wn_fl_rw_smaller_than_c_hat_wn_fl,
# AIC_mle_wn_fl, AIC_mle_wn_fl_rw, aic_wn_fl_rw_smaller_than_aic_wn_fl,
# BIC_mle_wn_fl, BIC_mle_wn_fl_rw,
# time_hector_wn_fl, time_hector_wn_fl_rw, time_gmwmx



# save vector 
# vec_to_save = c(n, id_slurm, sigma_2_rw, sigma_2_fl, sigma_2_wn, p1, p2,
#                 c_hat_wn_fl, c_hat_wn_fl_rw, c_hat_wn_fl_rw_smaller_than_c_hat_wn_fl,
#                 AIC_mle_wn_fl, AIC_mle_wn_fl_rw, aic_wn_fl_rw_smaller_than_aic_wn_fl,
#                 BIC_mle_wn_fl, BIC_mle_wn_fl_rw,
#                 time_hector_wn_fl, time_hector_wn_fl_rw, time_gmwmx
#                 #,
#                 #res_gmwmx_3_second_gmwmx_wn_fl_rw$value, critical_value_hansen_j_test_wn_fl_rw, J_stat_greater_than_critical_value
#    
#                 )

# names(vec_to_save) = c("n", "id_slurm", "sigma_2_rw", "sigma_2_fl", "sigma_2_wn", "p1", "p2",
#                        "c_hat_wn_fl", "c_hat_wn_fl_rw", "c_hat_wn_fl_rw_smaller_than_c_hat_wn_fl",
#                        "AIC_mle_wn_fl", "AIC_mle_wn_fl_rw", "aic_wn_fl_rw_smaller_than_aic_wn_fl",
#                        "BIC_mle_wn_fl", "BIC_mle_wn_fl_rw",
#                        "time_hector_wn_fl", "time_hector_wn_fl_rw", "time_gmwmx"
#                        #,
#                        #"J_test_stat_wn_fl_rw", "critical_value_hansen_j_test_wn_fl_rw", "J_stat_greater_than_critical_value")
# )















# -------------------------------------- save file


# define file name
name_file <- paste0("model_selection_wn_fl_rw/data_temp/", "df_results_","sigma_2_rw_", sigma_2_rw, "_n_", n,"_id_", id_slurm, ".rda")

# print file name
print(name_file)

# save 
save(df_to_save, file = name_file)

# clean envir
rm(list=ls())
