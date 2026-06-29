# clean ws
rm(list=ls())

# pkgs
library(Rcpp)
library(RcppArmadillo)
library(wv)
library(simts)
library(unix)

# increase R max RAM
unix::rlimit_as(5.5e+10) # its in bytess

# # # source cpp
# sourceCpp("src/autocovariance_to_wv.cpp")
# sourceCpp("src/i_minus_h_precompute.cpp")
# sourceCpp("src/fast_toeplitz.cpp")
# sourceCpp("src/get_cov_wv_non_stationary.cpp")
# sourceCpp("src/matrix_sigma_rw.cpp")
# sourceCpp("src/fcts_for_missing.cpp")

# on cluster
sourceCpp("new_simu_gmwmx_wn_matern_rw_w_missing/src/autocovariance_to_wv.cpp")
sourceCpp("new_simu_gmwmx_wn_matern_rw_w_missing/src/i_minus_h_precompute.cpp")
sourceCpp("new_simu_gmwmx_wn_matern_rw_w_missing/src/fast_toeplitz.cpp")
sourceCpp("new_simu_gmwmx_wn_matern_rw_w_missing/src/get_cov_wv_non_stationary.cpp")
sourceCpp("new_simu_gmwmx_wn_matern_rw_w_missing/src/matrix_sigma_rw.cpp")
sourceCpp("new_simu_gmwmx_wn_matern_rw_w_missing/src/fcts_for_missing.cpp")



# # define fucntion to generate X matrix
# create_X_matrix <- function(all_mjd_index,
#                             jumps,
#                             n_seasonal,
#                             vec_earthquakes_index_mjd,
#                             vec_earthquakes_relaxation_time) {
#   # x = download_station_ngl("CHML")
#   # # create all jumps by combining jumps due to equipment change and jumps due to earthquakes
#   # jumps = c(x$df_equipment_software_changes$modified_julian_date,
#   #           x$df_earthquakes$modified_julian_date )
#   #
#   # # if multiple jumps  to prevent not invertible matrix
#   # jumps = unique(jumps)
#   # vec_earthquakes_index_mjd = c(x$df_earthquakes$modified_julian_date)
#   # # if multiple earthquakes  to prevent not invertible matrix
#   # vec_earthquakes_index_mjd = unique(vec_earthquakes_index_mjd)
#   # vec_earthquakes_relaxation_time = NULL
#   #
#   # all_mjd_index = seq(head(x$df_position$modified_julian_day, 1), tail(x$df_position$modified_julian_day, 1))
#   
#   
#   
#   # ensure that vec_earthquakes_relaxation_time is the same length as vec_earthquakes_index_mjd if not NULL
#   if (!is.null(vec_earthquakes_relaxation_time)) {
#     if (length(vec_earthquakes_index_mjd) != length(vec_earthquakes_relaxation_time)) {
#       stop("Vector of relaxation time not of same length as vector of MJD index of earthquakes")
#     }
#   }
#   
#   
#   # set to default 365.25 days if no earthquakes relaxation time provided
#   if (is.null(vec_earthquakes_relaxation_time)) {
#     vec_earthquakes_relaxation_time <- rep(364.25, length(vec_earthquakes_index_mjd))
#   }
#   
#   
#   # create empty matrix number of columns bias+trend+2*nbr sinusoidal + nbr jumps + number earthquakes
#   X <- matrix(0, nrow = length(all_mjd_index), ncol = 2 + 2 * n_seasonal +
#                 length(jumps) + length(vec_earthquakes_index_mjd))
#   
#   # add bias, intercept
#   X[, 1] <- 1
#   
#   # add component for trend and scale with respect to middle of time axis
#   reference_time <- 0.5 * (all_mjd_index[1] + tail(all_mjd_index, 1))
#   X[, 2] <- all_mjd_index - reference_time
#   
#   # add seasonal
#   if (n_seasonal > 0) {
#     for (i in 1:n_seasonal) {
#       omega_i <- (i / 365.25) * 2 * pi
#       X[, 2 + (i - 1) * 2 + 1] <- sin((all_mjd_index) * omega_i)
#       X[, 2 + (i - 1) * 2 + 2] <- cos((all_mjd_index) * omega_i)
#     }
#   }
#   
#   # add offsets
#   if (!is.null(jumps)) {
#     for (i in 1:length(jumps)) {
#       it <- min(which(all_mjd_index > jumps[i] - 1e-06))
#       X[, 2 + 2 * n_seasonal + i] <- c(rep(0, it - 1), rep(
#         1,
#         length(all_mjd_index) - it + 1
#       ))
#     }
#   }
#   
#   # exponential decay function for post seismic relaxation
#   if (!is.null(vec_earthquakes_index_mjd)) {
#     for (i in seq_along(vec_earthquakes_index_mjd)) {
#       tau_i <- vec_earthquakes_relaxation_time[i]
#       earthquake_mjd_i <- vec_earthquakes_index_mjd[i]
#       # create vector
#       decay_values <- ifelse(all_mjd_index >= earthquake_mjd_i,
#                              1 - exp(-(all_mjd_index - earthquake_mjd_i) / tau_i),
#                              0
#       )
#       
#       # create column in matrix
#       X[, 2 + 2 * n_seasonal + length(jumps) + i] <- decay_values
#     }
#   }
#   
#   # # Slow slip events (tanh)
#   # if(!is.null(vec_tanh_mid_point)){
#   #   for(i in seq_along(vec_tanh_mid_point)){
#   #     # i = 1
#   #     t_k = vec_tanh_mid_point[i]
#   #     T_k = vec_tanh_length[i]
#   #     X[, 2 + 2 * n_seasonal + length(jumps) + i] = 0.5 * (tanh((t_nogap - t_k)/T_k) -1)
#   #   }
#   # }
#   rownames(X) <- all_mjd_index
#   return(X)
# }



Ma <- function(x, alpha){
  2/gamma(alpha-1/2)/2^(alpha-1/2)*abs(x)^(alpha-1/2)*besselK(abs(x), abs(alpha-1/2))
}

matern_autocovariance = function(theta, n) {
  sigma2 = theta[1]
  lambda = theta[2]
  alpha = theta[3]
  
  acf = c(sigma2, sigma2*Ma(lambda* (1:(n-1)), alpha = alpha))
  return(acf)
}


trans_alpha_matern <- function(x) {
  exp(x) + 1/2
}

inv_trans_alpha_matern <- function(x) log(x - 1/2)


# little simu to verify
# 
# plot_wv_wn_matern_rw <- function(sigma_2_wn, sigma_2_matern,lambda_matern, alpha_matern, sigma_2_rw, n) {
#   # n = 365 * 10
#   # theta = c(5, 25, .1 ,1.1)
#   # theta is sigma2 wn  sigma2 powerlaw, kappa pl
#   max_j <- floor(log2(n)) - 1
#   scales <- 2^(1:max_j)
#   autocov_wn <- vector(mode = "numeric", length = n)
#   autocov_wn[1] <- sigma_2_wn
#   vec_mean_autocov_matern = matern_autocovariance(theta = c(sigma_2_matern, lambda_matern , alpha_matern ), n = n)
#   vec_mean_autocov_rw = get_mean_diagonal_super_diagonals_cov_mat_rw_cpp(n = n, sigma_2_rw = sigma_2_rw)
#   vec_mean_autocov = vec_mean_autocov_rw + vec_mean_autocov_matern
#   vec_mean_autocov[1] <- vec_mean_autocov[1] + sigma_2_wn
#   wv_theo  <- autocovariance_to_wv(vec_mean_autocov, scales)
#   # find limid
#   ylim= c(min(c(wv_theo)), max(c(wv_theo)))
#   plot(scales, wv_theo, log = "xy", type = "l", xaxt = "n",ylim=ylim, col = "darkorange")
#   axis(1, at = scales, labels = scales)
#   # lines(scales, wv_powerlaw, col = "red")
#   # lines(scales, wv_wn, col = "blue")
#   return(wv_theo)
# }
# #
# #
# # # # compute theoretical WV
# # # # check theo wv for test
# wv_theo = plot_wv_wn_matern_rw(sigma_2_wn = sigma_2_wn,sigma_2_matern = sigma_2_matern, lambda_matern = lambda_matern, alpha_matern = alpha_matern, sigma_2_rw = sigma_2_rw ,n=n)
# # # 
# # # little simu to verify
# B=1000
# J=floor(log2(n))-1
# mat_wv_eps = matrix(nrow = B, ncol=J)
# for(b in seq(B)){
#   mod_wn_mat_rw = WN(sigma2 = sigma_2_wn) + MAT(sigma2 = sigma_2_matern, lambda = lambda_matern, alpha = alpha_matern) + RW(gamma2 = sigma_2_rw)
#   set.seed(12345 + b)
#   eps = gen_gts(n = n, model = mod_wn_mat_rw)
#   mat_wv_eps[b, ] = wvar(eps)$variance
# }
# # # 
# for(i in seq_along(wv_theo)){
#   boxplot(mat_wv_eps[,i])
#   abline(h=wv_theo[i])
#   mtext(paste0("WV", " ", "scale", " ", i))
# }












objective_function_gmwmx_wn_matern_rw <- function(theta, wv_obj, n, tau_vec,quantities_D, approx_type,  vec_autocov_omega, pstar_hat, no_missing = T, omega = NULL) {
  # theta is sigma2 wn, sigma2 matern lambda matern, alpha matern,  
  theta_t = vector(mode = "numeric", length = 5)
  theta_t[1] = exp(theta[1])
  theta_t[2] = exp(theta[2])
  theta_t[3] = exp(theta[3])
  theta_t[4] = trans_alpha_matern(theta[4])
  theta_t[5] = exp(theta[5])
  
  vec_mean_autocov_matern = matern_autocovariance(theta = c(theta_t[2], theta_t[3], theta_t[4] ), n = n)
  vec_mean_autocov_rw = get_mean_diagonal_super_diagonals_cov_mat_rw_cpp(n = n, sigma_2_rw = theta_t[5])
  vec_mean_autocov = vec_mean_autocov_rw + vec_mean_autocov_matern
  vec_mean_autocov[1] <- vec_mean_autocov[1] + theta_t[1]
  
  # # # construct average vector of autocovariance
  # autocov_matern = matern_autocovariance(theta = theta_t[2:4], n = n)
  # autocov_wn_matern = autocov_matern
  # autocov_wn_matern[1] = autocov_wn_matern[1] + theta_t[1]
  
  vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
    mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
    mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
    sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
    vec_autocov = vec_mean_autocov,
    approx_type = "3"
  )
  
  if (!no_missing) {
    vec_mean_per_diag_w_missing <- vec_mean_autocov_eps_hat * (vec_autocov_omega + pstar_hat^2)
    theo_wv <- autocovariance_to_wv(vec_mean_per_diag_w_missing, tau = wv_obj$scales)
  } else {
    theo_wv <- autocovariance_to_wv(vec_mean_autocov_eps_hat, tau = wv_obj$scales)
  }
  
  # 
  # 
  # # treat missing data
  # vec_mean_per_diag_w_missing <- vec_mean_autocov_eps_hat * (vec_autocov_omega + pstar_hat^2)
  # theo_wv <- autocovariance_to_wv(vec_mean_per_diag_w_missing, tau = wv_obj$scales)
  # 
  # theo_wv = autocovariance_to_wv(acf = vec_mean_autocov_eps_hat, tau =  wv_eps$scales)
  
  
  # get empirical wavelet variance
  nu_hat <- wv_obj$variance
  
  # define readily avaiable omega
  if(is.null(omega)){
    omega <- diag(1 / (wv_obj$ci_low - wv_obj$ci_high)^2)
  }
  
  # compute difference
  difference <- nu_hat - theo_wv
  objective <- t(difference) %*% omega %*% difference
  return(objective)
}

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



#-------------------------------------------------- START

missing_mechanism <- as.numeric(Sys.getenv("missing_mechanism"))

# for dev
# missing_mechanism = .95

if(missing_mechanism == 1){
  # 0% missing
  p1 <- 0
  p2 <- .45
  pstar <- p2 / (p1 + p2)
  pstar
}else if(missing_mechanism == .95){
  # 5% missing
  p1 = .05
  p2 = .95
  pstar <- p2 / (p1 + p2)
  pstar
}else if(missing_mechanism == .9){
  # 10 % missing
  p1 <- .05
  p2 <- .45
  pstar <- p2 / (p1 + p2)
  pstar
}else if(missing_mechanism == .85){
  # 15% missing
  p1 = .06
  p2 <- .34
  pstar <- p2 / (p1 + p2)
  pstar
}else if(missing_mechanism == .80){
  # 20 % missing
  p1 <- .05
  p2 <- .2
  pstar <- p2 / (p1 + p2)
  pstar
}else if(missing_mechanism == .75){
  # 25% missing
  p1 = .06
  p2 <- .18
  pstar <- p2 / (p1 + p2)
  pstar
}else if(missing_mechanism == .7){
  # 30% missing
  p1 <- .06
  p2 <- .14
  pstar <- p2 / (p1 + p2)
  pstar
  
}else if(missing_mechanism == .65){
  # 35 % missing
  p1 <- .07
  p2 <- .13
  pstar <- p2 / (p1 + p2)
  pstar
  
}else if(missing_mechanism == .6){
  
  # 40% missing
  p1 <- .1
  p2 <- .15
  pstar <- p2 / (p1 + p2)
  pstar
  
}else if(missing_mechanism == .55){
  
  # 45% missing
  p1 <- .09
  p2 <- .11
  pstar <- p2 / (p1 + p2)
  pstar
  
}else if(missing_mechanism == .5){
  # 50% missing
  p1 <- .1
  p2 <- .1
  pstar <- p2 / (p1 + p2)
  pstar
  
}


n <- as.numeric(Sys.getenv("n"))

# for dev
# n = 10 * 365

# for dev local
max_J <- floor(log2(n)) - 1
tau_vec <- 2^(1:max_J)



# define betas, functionnal parameters
bias <- 0.5 
trend <- 0.00004
sin_annual <- 0.0003
cos_annual <- 0.0008
sin_semi_annual <- 0.00002
cos_semi_annual <- -0.0005
beta <- c(
  bias,
  trend,
  sin_annual,
  cos_annual,
  sin_semi_annual,
  cos_semi_annual
)


# create X matrix
X <- gmwmx::create_A_matrix(t_nogap = 1:n, n_seasonal = 2, jumps = NULL)

sigma_2_wn = 1.6e-06
sigma_2_matern = 2e-05
sigma_2_rw = 1.8e-08
lambda_matern = 0.4
alpha_matern = 1
  
# theta is sigma2 wn, sigma2 matern lambda matern, alpha matern,  
gamma= c(sigma_2_wn, sigma_2_matern, lambda_matern, alpha_matern, sigma_2_rw)
gamma_init = c(log(sigma_2_wn), log(sigma_2_matern), log(lambda_matern), inv_trans_alpha_matern(alpha_matern), log(sigma_2_rw))





# generate residuals from model

mod_wn_mat_rw = WN(sigma2 = gamma[1]) + MAT(sigma2 = gamma[2], lambda = gamma[3], alpha = gamma[4]) + RW(gamma2 = gamma[5])

# get seet
id_slurm <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))

# for dev
# id_slurm = 1






#######################



# create a big matrix that will store for each setting the starting seed
nbr_of_simu_per_setting = 1000
missing_prop_settings = rev(seq(from=.6, to= 1, by =.05))
sample_size_settings = seq(from = 10, to = 30, by=5)
total_nuber_of_settings = length(missing_prop_settings) * length(sample_size_settings)
mat_first_seed = matrix(seq(1, by=nbr_of_simu_per_setting, length.out = total_nuber_of_settings),
                        nrow = length(sample_size_settings),ncol=length(missing_prop_settings), byrow = T)
colnames(mat_first_seed) = missing_prop_settings
rownames(mat_first_seed) = sample_size_settings

# get first slurm id
id_col = which(missing_prop_settings == missing_mechanism)
id_row = which(sample_size_settings == (n/365))
first_seed = mat_first_seed[id_row, id_col]


# fix seed
seed = first_seed + (id_slurm -1)
seed




set.seed(seed = seed)
eps = gen_gts(n = n, model = mod_wn_mat_rw)
# wv_eps = wvar(eps)
# plot(wv_eps)

# create variance covariance of beta hat theoretical

# # construct sigma matrix at the true model (oracle)
# var_cov_eps_wn = gamma[1] *diag(n)
# var_cov_eps_rw = get_sigma_mat_rw(n = n, gamma2 = gamma[2])
# var_cov_eps_oracle = var_cov_eps_wn+var_cov_eps_rw
# # var_cov_eps = var_cov_eps_wn

# var_cov_beta_hat_oracle = XtX_inv %*% t(X) %*%  var_cov_eps_oracle %*% X %*% XtX_inv

# precompute D to solve problem regarding bias in estimated last scale when considering eps hat instead of eps
XtX_inv = solve(t(X)%*%X)
H <- X %*% XtX_inv %*% t(X)
D <- diag(n) - H

# pre-compute quantities on D=(I-H), with H = X(X^TX)^{-1}X^T to later use in optimization function
quantities_D <- pre_compute_quantities_on_D_only_required_smarter_cpp(D, approx_type = "3")


# ----------- generate data
yy = X%*% beta + eps

# generate omega
set.seed(seed )
vec_omega <- generate_omega(n, p1 = p1, p2 = p2, seed = seed)

# introduce missing observation
y <- vec_omega * yy

# get the ones observed
id_observed <- which(y != 0)

# obtain X_sub, the design matrix of the observed data
X_sub <- X[id_observed, ]

# obtain y_sub, the vector of y only observed
y_sub <- y[id_observed]

# define missingness case
if (missing_mechanism == 1) {
  no_missing <- T
} else {
  no_missing <- F
}

# -------------------------------------------------- GMWMX

start_time_gmwmx = Sys.time()

# get beta hat
beta_hat = solve(t(X_sub) %*% X_sub) %*% t(X_sub) %*% y_sub

# compute eps hat
eps_hat_sub = y_sub - X_sub %*%beta_hat

# fill in residuals vector (filled is with zero at the NA position)
eps_hat_filled <- vector(mode = "numeric", length = n)
eps_hat_filled[id_observed] <- eps_hat_sub

# obtain empirical wv variance on the "filled" vector
wv_emp_eps_hat_filled <- wv::wvar(eps_hat_filled)
# plot(wv_emp_eps_hat_filled)

# estimate parameters of the Markov process using the MLE
p_hat <- estimate_p1_p2_mle_cpp(vec_omega)
pstar_hat <- p_hat[2] / (p_hat[1] + p_hat[2])

# # get vec autocovariance theo omega
vec_autocov_omega <- create_vec_theo_autocov_omega_cpp(p1 = p_hat[1], p2 = p_hat[2], n)

# compute empirical wv
# wv_emp = wvar(eps_hat)
# plot(wv_emp)

# estimate gamma hat
res_gmwmx_1 = optim(par = gamma_init,
                    fn = objective_function_gmwmx_wn_matern_rw,
                  wv_obj = wv_emp_eps_hat_filled,
                  n = n, tau_vec = wv_emp$scales, no_missing=no_missing,
                  vec_autocov_omega = vec_autocov_omega, quantities_D=quantities_D,
                  pstar_hat = pstar_hat,
                  control = list(maxit = 2000))
gamma_hat = c(exp(res_gmwmx_1$par[1:3]), trans_alpha_matern(res_gmwmx_1$par[4]), exp(res_gmwmx_1$par[5]))


# # compute vector of autocovariance at estimated parameters
# vec_autocov_matern = matern_autocovariance(theta = c(gamma_hat[2], gamma_hat[3], gamma_hat[4]), n = n)
# vec_autocov_wn = vector(mode = "numeric", length = n)
# vec_autocov_wn[1] = gamma_hat[1]
# vec_autocov_wn_matern = vec_autocov_matern + vec_autocov_wn
# var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = gamma_hat[5])
# var_cov_mat_epsilon = var_cov_mat_rw +  fast_toeplitz_matrix_from_vector_cpp(as.vector(vec_autocov_wn_matern))
# Sigma_wv <- compute_cov_wv_cpp_approx_faster(Sigma_X = var_cov_mat_epsilon)
# inv_var_cov_nu_hat <- Matrix::solve(Sigma_wv)

# re-estimate gamma with this optimal matrix
# res_gmwmx_2 = optim(par = res_gmwmx_1$par,
#                     fn = objective_function_gmwmx_wn_matern_rw, 
#                     wv_obj = wv_emp_eps_hat_filled, 
#                     n = n, 
#                     tau_vec = wv_emp$scales,  quantities_D=quantities_D,
#                     omega = inv_var_cov_nu_hat, no_missing = no_missing,
#                     vec_autocov_omega = vec_autocov_omega, pstar_hat = pstar_hat,
#                     control = list(maxit = 2000))

# res_gmwmx_2
# gamma_hat_2 = c(exp(res_gmwmx_2$par[1:3]), trans_alpha_matern(res_gmwmx_2$par[4]), exp(res_gmwmx_2$par[5]))
# gamma_hat_2 = gamma_hat





# construct variance covairance epsilon
vec_autocov_matern = matern_autocovariance(theta = c(gamma_hat[2],
                                                       gamma_hat[3], gamma_hat[4]),
                                             n = n)
vec_autocov_wn = vector(mode = "numeric", length = n)
vec_autocov_wn[1] = gamma_hat[1]
vec_autocov_wn_matern = vec_autocov_matern + vec_autocov_wn
var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = gamma_hat[5])
var_cov_mat_epsilon_wn_matern_rw = var_cov_mat_rw +  fast_toeplitz_matrix_from_vector_cpp(as.vector(vec_autocov_wn_matern))

# compute variance covariance of beta hat (formula of Haotian)
if (no_missing) {
  Sigma_omega <- matrix(0, ncol = n, nrow = n)
  pstar_hat <- 1
} else {
  Sigma_omega <- toeplitz(as.vector(vec_autocov_omega))
}

# XtX_inv <- Matrix::solve(t(X) %*% X)
Sigma_beta_hat <- pstar_hat^(-2) * XtX_inv %*% t(X) %*% ((Sigma_omega + pstar_hat^2) * var_cov_mat_epsilon_wn_matern_rw) %*% X %*% XtX_inv
std_beta_hat_gmwmx <- sqrt(diag(Sigma_beta_hat))

end_time_gmwmx = Sys.time()

time_gmwmx = difftime(end_time_gmwmx, start_time_gmwmx, units = "secs")


# 
# 
# # ---------------------------- Hector
#
# # create temporary folders which change for each simu
working_folder <- paste0("~/tmp/simu_wn_matern_rw_coverage_w_missing/ABCDEFG", "_" ,n, "_", missing_mechanism, "_", id_slurm)
#
print(working_folder)
#
# # create working folder
dir.create(working_folder,
           showWarnings = F,
           recursive = T
)

# write .mom file
headers <- c(sprintf("# sampling period %.6f", 1))
# if (!is.null(jumps)) {
#   for (i in seq_along(jumps)) {
#     headers[i + 1] <- sprintf("# offset %.6f", jumps[i])
#   }
# }

# if (!is.null(vec_earthquakes_index_mjd)) {
#   for (i in seq_along(vec_earthquakes_index_mjd)) {
#     headers[i + length(jumps) + 1] <- paste0(
#       sprintf("# exp %.6f", vec_earthquakes_index_mjd[i]),
#       sprintf(" %4f", 365.25)
#     )
#   }
# }

# define filename for mom file of data generated
file_name_data <- paste0("simu_coverage_wn_matern_rw_w_missing","_" ,n, "_", missing_mechanism, "_", id_slurm, ".mom")
print(file_name_data)

# verify
# length(as.numeric(rownames(X_sub)))
# length(y_sub)

# set rownames of Xsub


#
con <- file(file_name_data, "w")
writeLines(headers, con)
write.table(
  cbind(
    as.numeric(id_observed),
    as.numeric(y_sub)
  ),
  file = con,
  row.names = FALSE,
  col.names = FALSE,
  append = TRUE
)
close(con)
#
# # # copy mom file to temporary directory
system(paste0("cp ", file_name_data, " ", working_folder, "/data_file.mom"))
#
# # # copy control file in temporary directory
system(paste0("cp  new_simu_gmwmx_wn_matern_rw_w_missing/ctl_file_data_wn_matern_rw.ctl ", working_folder))
#
# # on local machine copy control file in temporary directory
# system(paste0("cp  R/case_study_extended/ctl_file_data_wn_matern_rw.ctl ", working_folder))
# #
cmd <- sprintf(
  "cd %s ; %s '%s'",
  working_folder,
  "~/hector/bin/estimatetrend",
  "ctl_file_data_wn_matern_rw.ctl"
)
# #
# #
# # on local machine
# cmd = sprintf("cd %s ; %s '%s'", working_folder, "estimatetrend", "ctl_file_data_wn_matern_rw.ctl")
# #
# # # time
start_time_hector_wn_matern_rw <- Sys.time()
out_wn_matern_rw <- system(cmd, intern = TRUE)
# time
end_time_hector_wn_matern_rw <- Sys.time()
cat(paste0("Completed MLE wn + matern + rw", "\n"))
#
json_wn_matern_rw <- rjson::fromJSON(file = paste(working_folder, "estimatetrend.json",
                                                  sep =
                                                    "/"
))
#
#
time_hector_wn_matern_rw <-difftime(end_time_hector_wn_matern_rw, start_time_hector_wn_matern_rw, units = "secs")
#


find_one_output <- function(out, pattern) {
  ret <- NA
  for (i in seq_along(out)) {
    ret <- stringi::stri_match_first(out[i], regex = pattern)
    if (!is.na(ret[1, 1])) {
      break
    }
  }
  ret
}

bias_raw <- find_one_output(
  out_wn_matern_rw,
  "bias\\s+:\\s+([+-]?\\d+\\.\\d+) \\+/- ([+-]?\\d+\\.\\d+)"
)

# extract all estimated param from hector
bias_mle <- as.numeric(bias_raw[1, 2:3])
beta_hat_hector <- c(
  bias_mle[1],
  json_wn_matern_rw[["trend"]] / 365.25,
  json_wn_matern_rw[["Sa_sin"]],
  json_wn_matern_rw[["Sa_cos"]],
  json_wn_matern_rw[["Ssa_sin"]],
  json_wn_matern_rw[["Ssa_cos"]]
)


std_beta_hat_hector <- c(
  bias_mle[2],
  json_wn_matern_rw[["trend_sigma"]] / 365.25, # hector gives the trend in unit/year
  json_wn_matern_rw[["Sa_sin_sigma"]],
  json_wn_matern_rw[["Sa_cos_sigma"]],
  json_wn_matern_rw[["Ssa_sin_sigma"]], # if not enabled they are just null
  json_wn_matern_rw[["Ssa_cos_sigma"]]
)

gamma_hat_hector <- c(
  json_wn_matern_rw$driving_noise^2 * json_wn_matern_rw$NoiseModel$White$fraction,
  json_wn_matern_rw$driving_noise^2 * json_wn_matern_rw$NoiseModel$Matern$fraction,
  json_wn_matern_rw$NoiseModel$Matern$lambda,
  2*json_wn_matern_rw$NoiseModel$Matern$d,
  json_wn_matern_rw$driving_noise^2 * json_wn_matern_rw$NoiseModel$RandomWalkGGM$fraction
)



# save parameters
# create matrix to save all parameters
vec_names = c( "n",
               "seed",
               "id_slurm", 
               "missing_mechanism", 
               "pstar",
               "bias",
               "trend",
               "sin_annual",
               "cos_annual",
               "sin_semi_annual",
               "cos_semi_annual",
               "sigma_2_wn",
               "sigma_2_matern",
               "lambda_matern",
               "alpha_matern",
               "sigma_2_rw",
               "bias_gmwmx",
               "trend_gmwmx",
               "sin_annual_gmwmx",
               "cos_annual_gmwmx",
               "sin_semi_annual_gmwmx",
               "cos_semi_annual_gmwmx",
               
               "std_bias_gmwmx",
               "std_trend_gmwmx",
               "std_sin_annual_gmwmx",
               "std_cos_annual_gmwmx",
               "std_sin_semi_annual_gmwmx",
               "std_cos_semi_annual_gmwmx",
               
               "sigma_2_wn_gmwmx",
               "sigma_2_matern_gmwmx",
               "lambda_matern_gmwmx",
               "alpha_matern_gmwmx",
               "sigma_2_rw_gmwmx",
               
               "bias_mle",
               "trend_mle",
               "sin_annual_mle",
               "cos_annual_mle",
               "sin_semi_annual_mle",
               "cos_semi_annual_mle",

               "std_bias_mle",
               "std_trend_mle",
               "std_sin_annual_mle",
               "std_cos_annual_mle",
               "std_sin_semi_annual_mle",
               "std_cos_semi_annual_mle",

             "sigma_2_wn_mle",
             "sigma_2_matern_mle",
             "lambda_matern_mle",
             "alpha_matern_mle",
             "sigma_2_rw_mle",
               
               "time_gmwmx",
               "time_mle"
)

mat_result = matrix(0, nrow = 1, ncol = length(vec_names))
colnames(mat_result) =vec_names

# fill up mat results
mat_result[1, "n"] = n
mat_result[1, "seed"] = seed
mat_result[1, "id_slurm"] = id_slurm
mat_result[1, "missing_mechanism"] = missing_mechanism
mat_result[1, "pstar"] = pstar
mat_result[1, "bias"] = beta[1]
mat_result[1, "trend"] = beta[2]
mat_result[1, "sin_annual"] = beta[3]
mat_result[1, "cos_annual"] = beta[4]
mat_result[1, "sin_semi_annual"] = beta[5]
mat_result[1, "cos_semi_annual"] = beta[6]
mat_result[1, "sigma_2_wn"] = sigma_2_wn
mat_result[1, "sigma_2_matern"] = sigma_2_matern
mat_result[1, "lambda_matern"] = lambda_matern
mat_result[1, "alpha_matern"] = alpha_matern
mat_result[1, "sigma_2_rw"] = sigma_2_rw

mat_result[1, "bias_gmwmx"] = beta_hat[1]
mat_result[1, "trend_gmwmx"] = beta_hat[2]
mat_result[1, "sin_annual_gmwmx"] = beta_hat[3]
mat_result[1, "cos_annual_gmwmx"] = beta_hat[4]
mat_result[1, "sin_semi_annual_gmwmx"] = beta_hat[5]
mat_result[1, "cos_semi_annual_gmwmx"] = beta_hat[6]

mat_result[1, "std_bias_gmwmx"] = std_beta_hat_gmwmx[1]
mat_result[1, "std_trend_gmwmx"] = std_beta_hat_gmwmx[2]
mat_result[1, "std_sin_annual_gmwmx"] = std_beta_hat_gmwmx[3]
mat_result[1, "std_cos_annual_gmwmx"] = std_beta_hat_gmwmx[4]
mat_result[1, "std_sin_semi_annual_gmwmx"] = std_beta_hat_gmwmx[5]
mat_result[1, "std_cos_semi_annual_gmwmx"] = std_beta_hat_gmwmx[6]


mat_result[1, "sigma_2_wn_gmwmx"] = gamma_hat[1]
mat_result[1, "sigma_2_matern_gmwmx"] = gamma_hat[2]
mat_result[1, "lambda_matern_gmwmx"] = gamma_hat[3]
mat_result[1, "alpha_matern_gmwmx"] = gamma_hat[4]
mat_result[1, "sigma_2_rw_gmwmx"] = gamma_hat[5]

mat_result[1, "bias_mle"] =beta_hat_hector[1]
mat_result[1, "trend_mle"] =beta_hat_hector[2]
mat_result[1, "sin_annual_mle"] =beta_hat_hector[3]
mat_result[1, "cos_annual_mle"] =beta_hat_hector[4]
mat_result[1, "sin_semi_annual_mle"] =beta_hat_hector[5]
mat_result[1, "cos_semi_annual_mle"] =beta_hat_hector[6]
# 
mat_result[1, "std_bias_mle"] = std_beta_hat_hector[1]
mat_result[1, "std_trend_mle"] = std_beta_hat_hector[2]
mat_result[1, "std_sin_annual_mle"] = std_beta_hat_hector[3]
mat_result[1, "std_cos_annual_mle"] = std_beta_hat_hector[4]
mat_result[1, "std_sin_semi_annual_mle"] = std_beta_hat_hector[5]
mat_result[1, "std_cos_semi_annual_mle"] = std_beta_hat_hector[6]
# 
mat_result[1, "sigma_2_wn_mle"] = gamma_hat_hector[1]
mat_result[1, "sigma_2_matern_mle"] = gamma_hat_hector[2]
mat_result[1, "lambda_matern_mle"] = gamma_hat_hector[3]
mat_result[1, "alpha_matern_mle"] = gamma_hat_hector[4]
mat_result[1, "sigma_2_rw_mle"] = gamma_hat_hector[5]
mat_result[1, "time_gmwmx"] = time_gmwmx
mat_result[1, "time_mle"] = time_hector_wn_matern_rw



# create file to save
filename_to_save <- paste0("new_simu_gmwmx_wn_matern_rw_w_missing/data_temp/vec_simu_i", "_", missing_mechanism, "_", n, "_", id_slurm, ".rda")
print(filename_to_save)
save(mat_result, file = filename_to_save)

# # remove generate .mom file
system(paste0("rm ", file_name_data))

# clean environement
rm(list = ls())





