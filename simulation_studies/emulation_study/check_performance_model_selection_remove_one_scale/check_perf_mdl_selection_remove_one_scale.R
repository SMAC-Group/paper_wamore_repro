# clean ws
rm(list = ls())

# pkg
library(Rcpp)
library(RcppArmadillo)
library(wv)
library(simts)
library(unix)

# increase R max RAM
unix::rlimit_as(4.5e+10) # its in bytess

# source cpp
# sourceCpp("src/autocovariance_to_wv.cpp")
# sourceCpp("src/get_cov_wv_recursive_cpp.cpp")
# sourceCpp("src/i_minus_h_precompute.cpp")
# sourceCpp("src/fast_toeplitz.cpp")
# sourceCpp("src/get_cov_wv_non_stationary.cpp")
# sourceCpp("src/matrix_sigma_rw.cpp")
# sourceCpp("src/fcts_for_missing.cpp")
#
# # on cluster
sourceCpp("simu_wn_matern_rw_w_missing_w_mdl_selection/src/autocovariance_to_wv.cpp")
sourceCpp("simu_wn_matern_rw_w_missing_w_mdl_selection/src/get_cov_wv_recursive_cpp.cpp")
sourceCpp("simu_wn_matern_rw_w_missing_w_mdl_selection/src/i_minus_h_precompute.cpp")
sourceCpp("simu_wn_matern_rw_w_missing_w_mdl_selection/src/fast_toeplitz.cpp")
sourceCpp("simu_wn_matern_rw_w_missing_w_mdl_selection/src/get_cov_wv_non_stationary.cpp")
sourceCpp("simu_wn_matern_rw_w_missing_w_mdl_selection/src/matrix_sigma_rw.cpp")
sourceCpp("simu_wn_matern_rw_w_missing_w_mdl_selection/src/fcts_for_missing.cpp")

# define fucntion to generate X matrix
create_X_matrix <- function(all_mjd_index,
                            jumps,
                            n_seasonal,
                            vec_earthquakes_index_mjd,
                            vec_earthquakes_relaxation_time) {
  # x = download_station_ngl("CHML")
  # # create all jumps by combining jumps due to equipment change and jumps due to earthquakes
  # jumps = c(x$df_equipment_software_changes$modified_julian_date,
  #           x$df_earthquakes$modified_julian_date )
  #
  # # if multiple jumps  to prevent not invertible matrix
  # jumps = unique(jumps)
  # vec_earthquakes_index_mjd = c(x$df_earthquakes$modified_julian_date)
  # # if multiple earthquakes  to prevent not invertible matrix
  # vec_earthquakes_index_mjd = unique(vec_earthquakes_index_mjd)
  # vec_earthquakes_relaxation_time = NULL
  #
  # all_mjd_index = seq(head(x$df_position$modified_julian_day, 1), tail(x$df_position$modified_julian_day, 1))
  
  
  
  # ensure that vec_earthquakes_relaxation_time is the same length as vec_earthquakes_index_mjd if not NULL
  if (!is.null(vec_earthquakes_relaxation_time)) {
    if (length(vec_earthquakes_index_mjd) != length(vec_earthquakes_relaxation_time)) {
      stop("Vector of relaxation time not of same length as vector of MJD index of earthquakes")
    }
  }
  
  
  # set to default 365.25 days if no earthquakes relaxation time provided
  if (is.null(vec_earthquakes_relaxation_time)) {
    vec_earthquakes_relaxation_time <- rep(364.25, length(vec_earthquakes_index_mjd))
  }
  
  
  # create empty matrix number of columns bias+trend+2*nbr sinusoidal + nbr jumps + number earthquakes
  X <- matrix(0, nrow = length(all_mjd_index), ncol = 2 + 2 * n_seasonal +
                length(jumps) + length(vec_earthquakes_index_mjd))
  
  # add bias, intercept
  X[, 1] <- 1
  
  # add component for trend and scale with respect to middle of time axis
  reference_time <- 0.5 * (all_mjd_index[1] + tail(all_mjd_index, 1))
  X[, 2] <- all_mjd_index - reference_time
  
  # add seasonal
  if (n_seasonal > 0) {
    for (i in 1:n_seasonal) {
      omega_i <- (i / 365.25) * 2 * pi
      X[, 2 + (i - 1) * 2 + 1] <- sin((all_mjd_index) * omega_i)
      X[, 2 + (i - 1) * 2 + 2] <- cos((all_mjd_index) * omega_i)
    }
  }
  
  # add offsets
  if (!is.null(jumps)) {
    for (i in 1:length(jumps)) {
      it <- min(which(all_mjd_index > jumps[i] - 1e-06))
      X[, 2 + 2 * n_seasonal + i] <- c(rep(0, it - 1), rep(
        1,
        length(all_mjd_index) - it + 1
      ))
    }
  }
  
  # exponential decay function for post seismic relaxation
  if (!is.null(vec_earthquakes_index_mjd)) {
    for (i in seq_along(vec_earthquakes_index_mjd)) {
      tau_i <- vec_earthquakes_relaxation_time[i]
      earthquake_mjd_i <- vec_earthquakes_index_mjd[i]
      # create vector
      decay_values <- ifelse(all_mjd_index >= earthquake_mjd_i,
                             1 - exp(-(all_mjd_index - earthquake_mjd_i) / tau_i),
                             0
      )
      
      # create column in matrix
      X[, 2 + 2 * n_seasonal + length(jumps) + i] <- decay_values
    }
  }
  
  # # Slow slip events (tanh)
  # if(!is.null(vec_tanh_mid_point)){
  #   for(i in seq_along(vec_tanh_mid_point)){
  #     # i = 1
  #     t_k = vec_tanh_mid_point[i]
  #     T_k = vec_tanh_length[i]
  #     X[, 2 + 2 * n_seasonal + length(jumps) + i] = 0.5 * (tanh((t_nogap - t_k)/T_k) -1)
  #   }
  # }
  rownames(X) <- all_mjd_index
  return(X)
}



Ma <- function(x, alpha) {
  2 / gamma(alpha - 1 / 2) / 2^(alpha - 1 / 2) * abs(x)^(alpha - 1 / 2) * besselK(abs(x), abs(alpha - 1 / 2))
}

matern_autocovariance <- function(theta, n) {
  sigma2 <- theta[1]
  lambda <- theta[2]
  alpha <- theta[3]
  
  acf <- c(sigma2, sigma2 * Ma(lambda * (1:(n - 1)), alpha = alpha))
  return(acf)
}


trans_alpha_matern <- function(x) {
  exp(x) + 1 / 2
}

inv_trans_alpha_matern <- function(x) log(x - 1 / 2)


objective_function_gmwmx_wn_matern_rw <- function(theta, wv_obj, n, tau_vec, omega = NULL, vec_autocov_omega, pstar_hat) {
  theta_t <- vector(mode = "numeric", length = 5)
  theta_t[1] <- exp(theta[1])
  theta_t[2] <- exp(theta[2])
  theta_t[3] <- exp(theta[3])
  theta_t[4] <- trans_alpha_matern(theta[4])
  theta_t[5] <- exp(theta[5])
  
  vec_mean_autocov_matern <- matern_autocovariance(theta = c(theta_t[2], theta_t[3], theta_t[4]), n = n)
  vec_mean_autocov_rw <- get_mean_diagonal_super_diagonals_cov_mat_rw_cpp(n = n, sigma_2_rw = theta_t[5])
  vec_mean_autocov <- vec_mean_autocov_rw + vec_mean_autocov_matern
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
  
  # treat missing data
  vec_mean_per_diag_w_missing <- vec_mean_autocov_eps_hat * (vec_autocov_omega + pstar_hat^2)
  theo_wv <- autocovariance_to_wv(vec_mean_per_diag_w_missing, tau = wv_obj$scales)
  
  # theo_wv = autocovariance_to_wv(acf = vec_mean_autocov_eps_hat, tau =  wv_eps$scales)
  
  
  # get empirical wavelet variance
  nu_hat <- wv_obj$variance
  
  # define readily avaiable omega
  if (is.null(omega)) {
    omega <- diag(1 / (wv_obj$ci_low - wv_obj$ci_high)^2)
  }
  
  # compute difference
  difference <- nu_hat - theo_wv
  objective <- t(difference) %*% omega %*% difference
  return(objective)
}





objective_function_gmwmx_wn_matern <- function(theta, wv_obj, n, tau_vec, vec_autocov_omega, pstar_hat, omega = NULL) {
  theta_t <- vector(mode = "numeric", length = 4)
  theta_t[1] <- exp(theta[1])
  theta_t[2] <- exp(theta[2])
  theta_t[3] <- exp(theta[3])
  theta_t[4] <- trans_alpha_matern(theta[4])
  
  # # construct average vector of autocovariance
  autocov_matern <- matern_autocovariance(theta = theta_t[2:4], n = n)
  autocov_wn_matern <- autocov_matern
  autocov_wn_matern[1] <- autocov_wn_matern[1] + theta_t[1]
  
  vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
    mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
    mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
    sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
    vec_autocov = autocov_wn_matern,
    approx_type = "3"
  )
  
  # treat missing data
  vec_mean_per_diag_w_missing <- vec_mean_autocov_eps_hat * (vec_autocov_omega + pstar_hat^2)
  theo_wv <- autocovariance_to_wv(vec_mean_per_diag_w_missing, tau = wv_obj$scales)
  
  # theo_wv = autocovariance_to_wv(acf = vec_mean_autocov_eps_hat, tau =  wv_eps$scales)
  
  
  # get empirical wavelet variance
  nu_hat <- wv_obj$variance
  
  # define readily avaiable omega
  if (is.null(omega)) {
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

start_date <- 52342
end_date_signal <- 59030
end_date <- round(end_date_signal+ 10*364.25)
jumps <- c(53825, 54809)

beta <- c(
  0.122107749365659, -4.14055640388733e-05, 0.000717095794570403,
  0.000543728038203357, 0.00014077154867364, -0.000225498978829867,
  -0.0241211669109861, -0.000796577392735782
)
gamma <- c(
  1.88841360384944e-06, 2.88628892979156e-06, 0.0803603149644843,
  1.25690607460492, 5.5e-9
)
vartheta <- c(0.0425603217158177, 0.352777777777778)


# create full matrix X
seq_date <- seq(start_date, end_date)
n <- length(seq_date)
X <- create_X_matrix(
  all_mjd_index = seq_date, jumps = jumps, n_seasonal = 2,
  vec_earthquakes_relaxation_time = NULL, vec_earthquakes_index_mjd = NULL
)


# generate residuals from model
mod_wn_mat_rw <- WN(sigma2 = gamma[1]) + MAT(sigma2 = gamma[2], lambda = gamma[3], alpha = gamma[4]) + RW(gamma2 = gamma[5])

# get seet
id_slurm <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))

# for dev
# id_slurm = 1

set.seed(12345 + id_slurm)
eps <- gen_gts(n = n, model = mod_wn_mat_rw)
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
XtX_inv <- solve(t(X) %*% X)
H <- X %*% XtX_inv %*% t(X)
D <- diag(n) - H

# pre-compute quantities on D=(I-H), with H = X(X^TX)^{-1}X^T to later use in optimization function
quantities_D <- pre_compute_quantities_on_D_only_required_smarter_cpp(D, approx_type = "3")

# ----------- generate data
yy <- X %*% beta + eps

# generate omega
set.seed(12345 + id_slurm)
vec_omega <- generate_omega(n, p1 = vartheta[1], p2 = vartheta[2], seed = 123 + id_slurm)

# introduce missing observation
y <- vec_omega * yy

# get the ones observed
id_observed <- which(y != 0)

# obtain X_sub, the design matrix of the observed data
X_sub <- X[id_observed, ]

# obtain y_sub, the vector of y only observed
y_sub <- y[id_observed]

# -------------------------------------------------- GMWMX

start_time_gmwmx <- Sys.time()

# get beta hat
beta_hat <- solve(t(X_sub) %*% X_sub) %*% t(X_sub) %*% y_sub

# compute eps hat
eps_hat_sub <- y_sub - X_sub %*% beta_hat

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



# --------------------------------------------------- Estimate wn matern

init_param <- c(log(gamma[1:3]), inv_trans_alpha_matern(gamma[4]))
res_optim_wn_matern <- optim(
  par = init_param, fn = objective_function_gmwmx_wn_matern,
  wv_obj = wv_emp_eps_hat_filled,
  n = n, tau_vec = wv_emp_eps_hat_filled$scales,
  vec_autocov_omega = vec_autocov_omega, pstar_hat = pstar_hat
)
gamma_hat_wn_matern <- c(
  exp(res_optim_wn_matern$par[1:3]),
  trans_alpha_matern(res_optim_wn_matern$par[4])
)

# --------------------------------------------------- Estimate wn matern rw

# estimate gamma hat
init_param <- c(log(gamma[1:3]), inv_trans_alpha_matern(gamma[4]), log(gamma[5]))
res_optim_wn_matern_rw <- optim(
  par = init_param, fn = objective_function_gmwmx_wn_matern_rw,
  wv_obj = wv_emp_eps_hat_filled, n = n,
  tau_vec = wv_emp_eps_hat_filled$scales,
  vec_autocov_omega = vec_autocov_omega, pstar_hat = pstar_hat
)

gamma_hat_wn_matern_rw <- c(
  exp(res_optim_wn_matern_rw$par[1:3]),
  trans_alpha_matern(res_optim_wn_matern_rw$par[4]),
  exp(res_optim_wn_matern_rw$par[5])
)


# ----------------------------------------------- find which model has lower value

id_low_bias <- which.min(c(res_optim_wn_matern$value, res_optim_wn_matern_rw$value))

# ------------------------------------------- construct sigma matrix based on the low bias model identified


if (id_low_bias == 1) {
  # construct variance covariance of wn matern
  # compute vector of autocovaraince at estimated parameters
  vec_autocov_matern_hat <- matern_autocovariance(theta = c(gamma_hat_wn_matern[2], gamma_hat_wn_matern[3], gamma_hat_wn_matern[4]), n = n)
  vec_autocov_wn_hat <- vector(mode = "numeric", length = n)
  vec_autocov_wn_hat[1] <- gamma_hat_wn_matern[1]
  hat_vec_autocov_epsilon <- vec_autocov_matern_hat + vec_autocov_wn_hat
  
  # get optimal sigma
  # minimum n required for computing var of wv
  max_J <- log2(tail(wv_emp_eps_hat_filled$scales, 1))
  min_n_to_get_var_wv <- n + sum_of_powers_of_2(1, max_J - 1) + 2
  
  # here we take account of the fact that we compute the wavelet variance on the estimated residuals and not on the residuals
  hat_vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
    mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
    mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
    sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
    vec_autocov = hat_vec_autocov_epsilon,
    approx_type = "3"
  )
  
  hat_autocov_eps_hat <- vector(mode = "numeric", length = min_n_to_get_var_wv)
  hat_autocov_eps_hat[1:n] <- hat_vec_mean_autocov_eps_hat
  
  # get variance of wv based on this process
  Sigma_wv <- get_theo_cov_matrix_wvar_cpp(n = n, autocov_vec_X = hat_autocov_eps_hat)
  inv_var_cov_nu_hat <- Matrix::solve(Sigma_wv)
} else {
  # construct variance covariance of wn matern rw
  # compute vector of autocovariance at estimated parameters
  vec_autocov_matern <- matern_autocovariance(theta = c(gamma_hat_wn_matern_rw[2], gamma_hat_wn_matern_rw[3], gamma_hat_wn_matern_rw[4]), n = n)
  vec_autocov_wn <- vector(mode = "numeric", length = n)
  vec_autocov_wn[1] <- gamma_hat_wn_matern_rw[1]
  vec_autocov_wn_matern <- vec_autocov_matern + vec_autocov_wn
  var_cov_mat_rw <- get_sigma_mat_rw(n = n, gamma2 = gamma_hat_wn_matern_rw[5])
  var_cov_mat_epsilon <- var_cov_mat_rw + fast_toeplitz_matrix_from_vector_cpp(as.vector(vec_autocov_wn_matern))
  Sigma_wv <- compute_cov_wv_cpp_approx_faster(Sigma_X = var_cov_mat_epsilon)
  inv_var_cov_nu_hat <- Matrix::solve(Sigma_wv)
}







# ------------------------------------------------------- Re estimate wn matern with low bias weighting matrix

res_optim_wn_matern_2 <- optim(
  par = res_optim_wn_matern$par, fn = objective_function_gmwmx_wn_matern,
  wv_obj = wv_emp_eps_hat_filled, n = n, tau_vec = wv_emp_eps_hat_filled$scales,
  vec_autocov_omega = vec_autocov_omega, pstar_hat = pstar_hat,
  omega = inv_var_cov_nu_hat
)
gamma_hat_wn_matern_2 <- c(
  exp(res_optim_wn_matern_2$par[1:3]),
  trans_alpha_matern(res_optim_wn_matern_2$par[4])
)


# -------------------------------------------------------- Re estimate wn matern rw with low bias weighting matrix


res_optim_wn_matern_rw_2 <- optim(
  par = res_optim_wn_matern_rw$par, fn = objective_function_gmwmx_wn_matern_rw,
  wv_obj = wv_emp_eps_hat_filled, n = n, tau_vec = wv_emp_eps_hat_filled$scales,
  vec_autocov_omega = vec_autocov_omega, pstar_hat = pstar_hat,
  omega = inv_var_cov_nu_hat
)
gamma_hat_wn_matern_rw_2 <- c(
  exp(res_optim_wn_matern_rw_2$par[1:3]),
  trans_alpha_matern(res_optim_wn_matern_rw_2$par[4]),
  exp(res_optim_wn_matern_rw_2$par[5])
)



# ------------------------------------------ compute criterion

criterion_values <- c(
  res_optim_wn_matern_2$value + 2 * length(gamma_hat_wn_matern_2),
  res_optim_wn_matern_rw_2$value + 2 * length(gamma_hat_wn_matern_rw_2)
)



# ------------------------------------------ select model

selected_model_gmwmx_criterion <- which.min(criterion_values)

# ------------------------------------------- construct variance covariance beta hat based on selected model gmwmx criterion

if (selected_model_gmwmx_criterion == 1) {
  # construct variance covariance of beta hat at wn + matern
  
  
  # construct variance covairance epsilon
  vec_autocov_matern_hat_2 <- matern_autocovariance(
    theta = c(
      gamma_hat_wn_matern_2[2],
      gamma_hat_wn_matern_2[3],
      gamma_hat_wn_matern_2[4]
    ),
    n = n
  )
  vec_autocov_wn_hat_2 <- vector(mode = "numeric", length = n)
  vec_autocov_wn_hat_2[1] <- gamma_hat_wn_matern_2[1]
  hat_vec_autocov_epsilon_2 <- vec_autocov_matern_hat_2 + vec_autocov_wn_hat_2
  
  # matrix of variance covariance of epsilon at estimated gamma parameters second optimization
  var_cov_mat_epsilon <- fast_toeplitz_matrix_from_vector_cpp(hat_vec_autocov_epsilon_2)
  
  # construct variance covariance of omega
  Sigma_omega <- fast_toeplitz_matrix_from_vector_cpp(as.vector(vec_autocov_omega))
  
  # construct variance covariance of beta hat
  var_cov_beta_hat <- pstar_hat^(-2) * XtX_inv %*% t(X) %*% ((Sigma_omega + pstar_hat^2) * var_cov_mat_epsilon) %*% X %*% XtX_inv
} else {
  # construct variance covariance of beta hat at wn + matern + rw
  vec_autocov_matern_2 <- matern_autocovariance(
    theta = c(
      gamma_hat_wn_matern_rw_2[2],
      gamma_hat_wn_matern_rw_2[3],
      gamma_hat_wn_matern_rw_2[4]
    ),
    n = n
  )
  vec_autocov_wn_2 <- vector(mode = "numeric", length = n)
  vec_autocov_wn_2[1] <- gamma_hat_wn_matern_rw_2[1]
  vec_autocov_wn_matern_2 <- vec_autocov_matern_2 + vec_autocov_wn_2
  var_cov_mat_rw_2 <- get_sigma_mat_rw(n = n, gamma2 = gamma_hat_wn_matern_rw_2[5])
  var_cov_mat_epsilon_wn_matern_rw_2 <- var_cov_mat_rw_2 + fast_toeplitz_matrix_from_vector_cpp(as.vector(vec_autocov_wn_matern_2))
  
  # beta hat at estimated parameters
  # var_cov_beta_hat = XtX_inv %*% t(X) %*%  var_cov_mat_epsilon  %*% X %*% XtX_inv
  Sigma_omega <- fast_toeplitz_matrix_from_vector_cpp(as.vector(vec_autocov_omega))
  var_cov_beta_hat <- pstar_hat^(-2) * XtX_inv %*% t(X) %*% ((Sigma_omega + pstar_hat^2) * var_cov_mat_epsilon_wn_matern_rw_2) %*% X %*% XtX_inv
}


end_time_gmwmx <- Sys.time()

time_gmwmx <- difftime(end_time_gmwmx, start_time_gmwmx, units = "secs")


# check if beta is inside
# get empirical coverage on trend at estimated parameters
alpha <- .05
z_val <- qnorm(1 - alpha / 2)
left_ci <- beta_hat[2] - z_val * sqrt(diag(var_cov_beta_hat)[2])
right_ci <- beta_hat[2] + z_val * sqrt(diag(var_cov_beta_hat)[2])
trend_inside_ci_gmwmx <- dplyr::between(x = beta[2], left = left_ci, right = right_ci)

# ---------------------------- Hector

# create temporary folders which change for each simu
working_folder <- paste0("~/tmp/simu_wn_matern_rw_coverage_w_missing_w_mdl_selection/ABCD", "_", id_slurm)

print(working_folder)

# create working folder
dir.create(working_folder,
           showWarnings = F,
           recursive = T
)

# write .mom file
headers <- c(sprintf("# sampling period %.6f", 1))
if (!is.null(jumps)) {
  for (i in seq_along(jumps)) {
    headers[i + 1] <- sprintf("# offset %.6f", jumps[i])
  }
}

# if (!is.null(vec_earthquakes_index_mjd)) {
#   for (i in seq_along(vec_earthquakes_index_mjd)) {
#     headers[i + length(jumps) + 1] <- paste0(
#       sprintf("# exp %.6f", vec_earthquakes_index_mjd[i]),
#       sprintf(" %4f", 365.25)
#     )
#   }
# }

# define filename for mom file of data generated
file_name_data <- paste0("simu_coverage_wn_matern_rw_w_missing_w_mdl_selection", id_slurm, ".mom")
print(file_name_data)

# verify
# length(as.numeric(rownames(X_sub)))
# length(y_sub)

con <- file(file_name_data, "w")
writeLines(headers, con)
write.table(
  cbind(
    as.numeric(rownames(X_sub)),
    as.numeric(y_sub)
  ),
  file = con,
  row.names = FALSE,
  col.names = FALSE,
  append = TRUE
)
close(con)

# # copy mom file to temporary directory
system(paste0("cp ", file_name_data, " ", working_folder, "/data_file.mom"))





# ----------------------------------- estimate wn matern with MLE

# # copy control file in temporary directory
system(paste0("cp  simu_wn_matern_rw_w_missing_w_mdl_selection/ctl_file_data_wn_matern.ctl ", working_folder))


cmd <- sprintf(
  "cd %s ; %s '%s'",
  working_folder,
  "~/hector/bin/estimatetrend",
  "ctl_file_data_wn_matern.ctl"
)

start_time_hector_wn_matern <- Sys.time()
out_wn_matern <- system(cmd, intern = TRUE)
# time
end_time_hector_wn_matern <- Sys.time()
cat(paste0("Completed MLE wn + matern", "\n"))

json_wn_matern <- rjson::fromJSON(file = paste(working_folder, "estimatetrend.json",
                                               sep =
                                                 "/"
))


time_hector_wn_matern <-difftime(end_time_hector_wn_matern, start_time_hector_wn_matern, units = "secs")

# # extract AIC and BIC
AIC_mle_wn_matern = json_wn_matern$AIC


#------------------------------------- estimate wn matern rw with mle


# # copy control file in temporary directory
system(paste0("cp  simu_wn_matern_rw_w_missing_w_mdl_selection/ctl_file_data_wn_matern_rw.ctl ", working_folder))

# on local machine copy control file in temporary directory
# system(paste0("cp  R/case_study_extended/ctl_file_data_wn_matern_rw.ctl ", working_folder))
#
cmd <- sprintf(
  "cd %s ; %s '%s'",
  working_folder,
  "~/hector/bin/estimatetrend",
  "ctl_file_data_wn_matern_rw.ctl"
)
#
#
# on local machine
# cmd = sprintf("cd %s ; %s '%s'", working_folder, "estimatetrend", "ctl_file_data_wn_matern_rw.ctl")
#
# # time
start_time_hector_wn_matern_rw <- Sys.time()
out_wn_matern_rw <- system(cmd, intern = TRUE)
# time
end_time_hector_wn_matern_rw <- Sys.time()
cat(paste0("Completed MLE wn + matern + rw", "\n"))

json_wn_matern_rw <- rjson::fromJSON(file = paste(working_folder, "estimatetrend.json",
                                                  sep =
                                                    "/"
))


time_hector_wn_matern_rw <- difftime(end_time_hector_wn_matern_rw, start_time_hector_wn_matern_rw, units = "secs")



# # extract AIC and BIC
AIC_mle_wn_matern_rw = json_wn_matern_rw$AIC


# ------------------ find min aic


vec_aic_values = c(AIC_mle_wn_matern, AIC_mle_wn_matern_rw)

selected_model_aic = which.min(vec_aic_values)

if(selected_model_aic == 1){
  beta_hat_trend_at_selected_model_aic = json_wn_matern[["trend"]] / 365.25
  std_beta_hat_trend_at_selected_model_aic = json_wn_matern[["trend_sigma"]] / 365.25
}else{
  beta_hat_trend_at_selected_model_aic = json_wn_matern_rw[["trend"]] / 365.25
  std_beta_hat_trend_at_selected_model_aic = json_wn_matern_rw[["trend_sigma"]] / 365.25
}



# beta_hat_trend_mle <- json_wn_matern_rw[["trend"]] / 365.25
# std_beta_hat_trend_mle <- json_wn_matern_rw[["trend_sigma"]] / 365.25


# check if is inside
left_ci_mle <- beta_hat_trend_at_selected_model_aic - z_val * std_beta_hat_trend_at_selected_model_aic
right_ci_mle <- beta_hat_trend_at_selected_model_aic + z_val * std_beta_hat_trend_at_selected_model_aic
trend_inside_ci_mle <- dplyr::between(x = beta[2], left = left_ci_mle, right = right_ci_mle)

# define df
df_to_save <- data.frame(matrix(NA, ncol = 41))
colnames(df_to_save) <- c(
  "id_slurm",
  "beta_trend",
  "sigma_2_wn",
  "sigma_2_matern",
  "lambda", "alpha", 
  "sigma_2_rw",
  "n",
  
  "p_1", "p_2",
  "p_1_hat", "p_2_hat",
  
  
  "beta_hat_trend_gmwmx_at_selected_model_gmwmx",
  "std_beta_hat_trend_gmwmx_at_selected_model_gmwmx",
  "trend_inside_ci_gmwmx",
  "time_gmwmx",
  "low_bias_model_gmwmx",
  "selected_model_gmwmx",
  
  "beta_hat_trend_mle_at_selected_model_aic",
  "std_beta_hat_trend_mle_at_selected_model_aic",
  "trend_inside_ci_mle",
  "time_mle",
  "selected_model_aic",
  
  
  
  "mdl_wn_matern_sigma_2_wn_gmwmx",
  "mdl_wn_matern_sigma_2_matern_gmwmx",
  "mdl_wn_matern_lambda_matern_gmwmx",
  "mdl_wn_matern_alpha_matern_gmwmx",
  
  
  "mdl_wn_matern_rw_sigma_2_wn_gmwmx",
  "mdl_wn_matern_rw_sigma_2_matern_gmwmx",
  "mdl_wn_matern_rw_lambda_matern_gmwmx",
  "mdl_wn_matern_rw_alpha_matern_gmwmx",
  "mdl_wn_matern_rw_sigma_2_rw_gmwmx",
  
  
  
  "mdl_wn_matern_sigma_2_wn_mle",
  "mdl_wn_matern_sigma_2_matern_mle",
  "mdl_wn_matern_lambda_matern_mle",
  "mdl_wn_matern_alpha_matern_mle",
  
  
  "mdl_wn_matern_rw_sigma_2_wn_mle",
  "mdl_wn_matern_rw_sigma_2_matern_mle",
  "mdl_wn_matern_rw_lambda_matern_mle",
  "mdl_wn_matern_rw_alpha_matern_mle",
  "mdl_wn_matern_rw_sigma_2_rw_mle"
  
  
)

# fill df
df_to_save[1, "id_slurm"] <- id_slurm
df_to_save[1, "beta_trend"] <- beta[2]
df_to_save[1, "sigma_2_wn"] <- gamma[1]
df_to_save[1, "sigma_2_matern"] <- gamma[2]
df_to_save[1, "lambda"] <- gamma[3]
df_to_save[1, "alpha"] <- gamma[4]
df_to_save[1, "sigma_2_rw"] <- gamma[5]

df_to_save[1, "p_1"] <- vartheta[1]
df_to_save[1, "p_2"] <- vartheta[2]
df_to_save[1, "p_1_hat"] <- p_hat[1]
df_to_save[1, "p_2_hat"] <- p_hat[2]

df_to_save[1, "n"] <- n

df_to_save[1, "beta_hat_trend_gmwmx_at_selected_model_gmwmx"] <- beta_hat[2]
df_to_save[1, "std_beta_hat_trend_gmwmx_at_selected_model_gmwmx"] <- sqrt(diag(var_cov_beta_hat)[2])
df_to_save[1, "trend_inside_ci_gmwmx"] <- trend_inside_ci_gmwmx
df_to_save[1, "time_gmwmx"] <- time_gmwmx
df_to_save[1, "low_bias_model_gmwmx"] <- id_low_bias
df_to_save[1, "selected_model_gmwmx"] <- selected_model_gmwmx_criterion

df_to_save[1, "beta_hat_trend_mle_at_selected_model_aic"] <- beta_hat_trend_at_selected_model_aic
df_to_save[1, "std_beta_hat_trend_mle_at_selected_model_aic"] <- std_beta_hat_trend_at_selected_model_aic
df_to_save[1, "trend_inside_ci_mle"] <- trend_inside_ci_mle
df_to_save[1, "time_mle"] <- time_hector_wn_matern + time_hector_wn_matern_rw
df_to_save[1, "selected_model_aic"] <- selected_model_aic

df_to_save[1, "mdl_wn_matern_sigma_2_wn_gmwmx"] <- gamma_hat_wn_matern_2[1]
df_to_save[1, "mdl_wn_matern_sigma_2_matern_gmwmx"] <- gamma_hat_wn_matern_2[2]
df_to_save[1, "mdl_wn_matern_lambda_matern_gmwmx"] <- gamma_hat_wn_matern_2[3]
df_to_save[1, "mdl_wn_matern_alpha_matern_gmwmx"] <- gamma_hat_wn_matern_2[4]

df_to_save[1, "mdl_wn_matern_rw_sigma_2_wn_gmwmx"] <- gamma_hat_wn_matern_rw_2[1]
df_to_save[1, "mdl_wn_matern_rw_sigma_2_matern_gmwmx"] <- gamma_hat_wn_matern_rw_2[2]
df_to_save[1, "mdl_wn_matern_rw_lambda_matern_gmwmx"] <- gamma_hat_wn_matern_rw_2[3]
df_to_save[1, "mdl_wn_matern_rw_alpha_matern_gmwmx"] <- gamma_hat_wn_matern_rw_2[4]
df_to_save[1, "mdl_wn_matern_rw_sigma_2_rw_gmwmx"] <- gamma_hat_wn_matern_rw_2[5]

df_to_save[1, "mdl_wn_matern_sigma_2_wn_mle"] <- json_wn_matern$driving_noise^2 * json_wn_matern$NoiseModel$White$fraction
df_to_save[1, "mdl_wn_matern_sigma_2_matern_mle"] <-json_wn_matern$driving_noise^2 * json_wn_matern$NoiseModel$Matern$fraction
df_to_save[1, "mdl_wn_matern_lambda_matern_mle"] <- json_wn_matern$NoiseModel$Matern$lambda
df_to_save[1, "mdl_wn_matern_alpha_matern_mle"] <- 2 * json_wn_matern$NoiseModel$Matern$d

df_to_save[1, "mdl_wn_matern_rw_sigma_2_wn_mle"] <- json_wn_matern_rw$driving_noise^2 * json_wn_matern_rw$NoiseModel$White$fraction
df_to_save[1, "mdl_wn_matern_rw_sigma_2_matern_mle"] <- json_wn_matern_rw$driving_noise^2 * json_wn_matern_rw$NoiseModel$Matern$fraction
df_to_save[1, "mdl_wn_matern_rw_lambda_matern_mle"] <-json_wn_matern_rw$NoiseModel$Matern$lambda
df_to_save[1, "mdl_wn_matern_rw_alpha_matern_mle"] <- 2 * json_wn_matern_rw$NoiseModel$Matern$d
df_to_save[1, "mdl_wn_matern_rw_sigma_2_rw_mle"] <- json_wn_matern_rw$driving_noise^2 * json_wn_matern_rw$NoiseModel$RandomWalkGGM$fraction




# ------------------------------ Save


name_file <- paste0("simu_wn_matern_rw_w_missing_w_mdl_selection/data_temp/", "df_to_save_", id_slurm, ".rda")
print(name_file)
save(df_to_save, file = name_file)



# remove generate .mom file
system(paste0("rm ", file_name_data))

# clean everything to not have problem with .RData
rm(list = ls())
