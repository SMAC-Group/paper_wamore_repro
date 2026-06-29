# ----------------------------
# Load all large stations, fit set of considered model, select an unbiased model, compute criterion for all model, select model, return selected model
# ----------------------------

# clean
rm(list=ls())

# pkg
library(gmwmx2)
library(dplyr)
library(Rcpp)
library(RcppArmadillo)
library(unix)
library(httr2)

# increase R max RAM
unix::rlimit_as(4e+10) # its in bytess
# 
# # # load cpp files local computer to run analyze on local computer
# sourceCpp("src/autocovariance_to_wv.cpp")
# sourceCpp("src/flicker_2.cpp")
# sourceCpp("src/powerlaw_autocovariance.cpp")
# sourceCpp("src/get_cov_wv_recursive_cpp.cpp")
# sourceCpp("src/get_cov_wv_non_stationary.cpp")
# sourceCpp("src/fcts_for_missing.cpp") # estimate parameters of missing process
# sourceCpp("src/i_minus_h_precompute.cpp") # take in account epsilon hat over epsilon
# sourceCpp("src/matrix_sigma_rw.cpp") # random walk covariance matrix
# 
# 
# on cluster
sourceCpp("new_case_study_feb_26/src/autocovariance_to_wv.cpp")
sourceCpp("new_case_study_feb_26/src/flicker_2.cpp")
sourceCpp("new_case_study_feb_26/src/powerlaw_autocovariance.cpp")
sourceCpp("new_case_study_feb_26/src/get_cov_wv_recursive_cpp.cpp")
sourceCpp("new_case_study_feb_26/src/get_cov_wv_non_stationary.cpp")
sourceCpp("new_case_study_feb_26/src/fcts_for_missing.cpp") # estimate parameters of missing process
sourceCpp("new_case_study_feb_26/src/i_minus_h_precompute.cpp") # take in account epsilon hat over epsilon
sourceCpp("new_case_study_feb_26/src/matrix_sigma_rw.cpp") # random walk covariance matrix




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
    vec_earthquakes_relaxation_time <- rep(365.25, length(vec_earthquakes_index_mjd))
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



# initial values functions 
find_initial_values_wn_pl <- function(signal, wv_emp) {
  # n=5000
  
  # sigma2_wn = 10
  # sigma2_pl = 5
  # kappa=-.7
  # vec_autocov_pl = powerlaw_autocovariance(kappa = kappa, sigma2 = sigma2_pl, n = n)
  # plot(vec_autocov_pl)
  # signal = simGauss(autocov = vec_autocov_pl)  +rnorm(n = n, sd =sqrt(sigma2_wn) )
  # wv_emp = wvar(signal)
  # plot(wv_emp)
  # signal = eps_hat_sub
  # wv_emp = wv_emp_eps_hat_filled
  
  # estimate wn variance based on first scale
  sigma2_wn_start <- 2 * wv_emp$variance[1]
  
  # Compute power spectrum
  spectrum <- abs(fft(signal))^2
  n <- length(signal)
  freq <- (1:(n / 2)) / n
  
  # Log-transform frequency and spectrum for analysis
  log_freq <- log(freq)
  log_spectrum <- log(spectrum[1:(n / 2)])
  
  # plot(log_freq, log_spectrum)
  
  # Use only the first third of the spectrum estimate to obtain rought estimate of kappa
  end_index <- floor(length(log_freq) * 1 / 3) + 1 # Starting point for the last third
  log_freq_first_third <- log_freq[1:end_index]
  log_spectrum_first_third <- log_spectrum[1:end_index]
  
  # Estimate kappa using linear regression on the last third of the data
  fit <- lm(log_spectrum_first_third ~ log_freq_first_third)
  kappa_start <- coef(fit)[2]
  
  # get sigma2 start
  wv_after_removing_wn <- wv_emp$variance - wv::wn_to_wv(sigma2 = sigma2_wn_start, tau = wv_emp$scales)
  n <- tail(wv_emp$scales, 1)
  unit_wv_pl <- autocovariance_to_wv(acf = powerlaw_autocovariance(kappa = kappa_start, sigma2 = 1, n = n), tau = wv_emp$scales)
  sigma2_powerlaw_start <- tail(wv_after_removing_wn, 1) / tail(unit_wv_pl, 1)
  
  # check for kappa if not greater than -1
  if (kappa_start <= -1) {
    kappa_start <- -0.5
  }
  
  return(unname(c(abs(sigma2_wn_start), kappa_start, abs(sigma2_powerlaw_start))))
}


find_initial_values_wn_pl_rw <- function(signal, wv_emp) {
  gamma_init_wn_pl = find_initial_values_wn_pl(signal, wv_emp) 
  sigma2_rw_init = gamma_init_wn_pl[1]/10
  return(c(gamma_init_wn_pl, sigma2_rw_init))
}




find_initial_values_wn_fl <- function(wv_emp) {
  sigma2_wn_start <- 2 * wv_emp$variance[1]
  wv_after_removing_wn <- wv_emp$variance - wv::wn_to_wv(sigma2 = sigma2_wn_start, tau = wv_emp$scales)
  n <- tail(wv_emp$scales, 1)
  mean_autocov_flicker <- vec_mean_autocov_powerlaw(kappa = -1, n)
  unit_wv_flicker <- autocovariance_to_wv(acf = mean_autocov_flicker, tau = wv_emp$scales)
  sigma2_flicker_start <- tail(wv_after_removing_wn, 1) / tail(unit_wv_flicker, 1)
  return(abs(c(sigma2_wn_start, sigma2_flicker_start)))
}


find_initial_values_wn_fl_rw <- function(wv_emp) {
  gamma_init_wn_fl = find_initial_values_wn_fl(wv_emp) 
  sigma2_rw_init = gamma_init_wn_fl[1]/10
  return(c(gamma_init_wn_fl, sigma2_rw_init))
}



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


find_initial_values_wn_matern <- function(signal , wv_emp) {
  
  # generate from a white noise and matern
  # sigma2_wn = 2
  # sigma2_mat = .1
  # alpha_mat = 2
  # lambda_mat = 1
  
  # n =1000
  # autocov_mat = matern_autocovariance(theta = c(sigma2_mat, lambda_mat, alpha_mat), n = n)
  # y = longmemo::simGauss(autocov = autocov_mat) + rnorm(n = n, sd = sqrt(sigma2_wn)) 
  # plot(y)
  # signal=y
  # wv_emp = wv::wvar(y)
  
  sigma2_wn_start <- 2 * wv_emp$variance[1]
  sigma2_mat_start = sigma2_wn_start/5
  acf_vals <- acf(signal, plot = FALSE)$acf[-1]
  threshold <- 0.05
  k <- which(acf_vals < threshold)[1]
  if (is.na(k)) {
    lambda_matern_start <- 1 / length(signal) # Fallback
  } else {
    lambda_matern_start <- 1 / k
  }
  alpha_matern_start = 1
  return(abs(c(sigma2_wn_start,sigma2_mat_start, lambda_matern_start, alpha_matern_start)))
}




find_initial_values_wn_matern_rw <- function(signal , wv_emp) {
  gamma_init_wn_matern = find_initial_values_wn_matern(signal, wv_emp) 
  sigma2_rw_init = gamma_init_wn_matern[1]/10
  return(c(gamma_init_wn_matern, sigma2_rw_init))
}


#  transformation functions

# for stationary powerlaw kappa needs to be greater than -1
trans_kappa_pl <- function(x) {
  exp(x) - 1
}

inv_trans_kappa_pl <- function(x) log(x + 1)


# for matern process, alpha should be greater than 1/2
trans_alpha_matern <- function(x) {
  exp(x) + 1/2
}

inv_trans_alpha_matern <- function(x) log(x - 1/2)

# trans_alpha_matern(inv_trans_alpha_matern(.9))



transform_parameters_in_their_space = function(model, theta){
  if (model == "wn + fl") {
    theta_t <- vector(mode = "numeric", length = 2)
    theta_t[1] <- exp(theta[1]) # sigma2 wn
    theta_t[2] <- exp(theta[2]) # sigma2 fl
  }else if(model=="wn + pl"){
    theta_t <- vector(mode = "numeric", length = 3)
    theta_t[1] <- exp(theta[1]) # sigma2 wn
    theta_t[2] <- trans_kappa_pl(theta[2]) # kappa pl spectral index larger than -1
    theta_t[3] <- exp(theta[3]) # sigma2 pl
  }else if(model == "wn + matern"){
    
    theta_t <- vector(mode = "numeric", length = 4)
    theta_t[1] <- exp(theta[1]) # sigma2 wn
    theta_t[2] <- exp(theta[2]) # sigma2 matern
    theta_t[3] <- exp(theta[3]) # lambda matern
    theta_t[4] <- trans_alpha_matern(theta[4]) # alpha larger than 1/2
  }else if(model == "wn + fl + rw"){
    theta_t <- vector(mode = "numeric", length = 3)
    theta_t[1] <- exp(theta[1]) # sigma2 wn
    theta_t[2] <- exp(theta[2]) # sigma2 fl
    theta_t[3] <- exp(theta[3]) # sigma2 RW
  }else if(model == "wn + pl + rw"){
    theta_t <- vector(mode = "numeric", length = 4)
    theta_t[1] <- exp(theta[1]) # sigma2 wn
    theta_t[2] <- trans_kappa_pl(theta[2]) # kappa pl spectral index larger than -1
    theta_t[3] <- exp(theta[3]) # sigma2 pl
    theta_t[4] <- exp(theta[4]) # sigma2 RW
  }else if(model == "wn + matern + rw"){
    theta_t <- vector(mode = "numeric", length = 5)
    theta_t[1] <- exp(theta[1]) # sigma2 wn
    theta_t[2] <- exp(theta[2]) # sigma2 matern
    theta_t[3] <- exp(theta[3]) # lambda matern
    theta_t[4] <- trans_alpha_matern(theta[4]) # alpha larger than 1/2
    theta_t[5] <- exp(theta[5]) # sigma2 RW
  }else{
    stop("Unsuported model provided")
  }
  return(theta_t)
  
}


transform_from_parameter_space_to_real = function(theta_t, model){
  if (model == "wn + fl") {
    theta <- vector(mode = "numeric", length = 2)
    theta[1] <- log(theta_t[1]) # sigma2 wn
    theta[2] <- log(theta_t[2]) # sigma2 fl
  }else if(model=="wn + pl"){
    theta <- vector(mode = "numeric", length = 3)
    theta[1] <- log(theta_t[1]) # sigma2 wn
    theta[2] <- inv_trans_kappa_pl(theta_t[2]) # kappa pl spectral index larger than -1 See Bos 
    theta[3] <- log(theta_t[3]) # sigma2 pl
  }else if(model == "wn + matern"){
    theta <- vector(mode = "numeric", length = 4)
    theta[1] <- log(theta_t[1]) # sigma2 wn
    theta[2] <- log(theta_t[2]) # sigma2 matern
    theta[3] <- log(theta_t[3]) # lambda matern
    theta[4] <- inv_trans_alpha_matern(theta_t[4]) # alpha larger than 1/2 See Lilly
  }else if(model == "wn + fl + rw"){
    theta <- vector(mode = "numeric", length = 3)
    theta[1] <- log(theta_t[1]) # sigma2 wn
    theta[2] <- log(theta_t[2]) # sigma2 fl
    theta[3] <- log(theta_t[3]) # sigma2 RW
  }else if(model == "wn + pl + rw"){
    theta <- vector(mode = "numeric", length = 4)
    theta[1] <- log(theta_t[1]) # sigma2 wn
    theta[2] <- inv_trans_kappa_pl(theta_t[2]) # kappa pl spectral index larger than -1
    theta[3] <- log(theta_t[3]) # sigma2 pl
    theta[4] <- log(theta_t[4]) # sigma2 RW
  }else if(model == "wn + matern + rw"){
    theta <- vector(mode = "numeric", length = 5)
    theta[1] <- log(theta_t[1]) # sigma2 wn
    theta[2] <- log(theta_t[2]) # sigma2 matern
    theta[3] <- log(theta_t[3]) # lambda matern
    theta[4] <- inv_trans_alpha_matern(theta_t[4]) # alpha larger than 1/2
    theta[5] <- log(theta_t[5]) # sigma2 RW
  }else{
    stop("Unsuported model provided")
  }
  return(theta)
  
}



get_vector_of_average_autocovariance = function(model, theta_t, n){
  
  
  if(model == "wn + fl"){
    vec_mean_autocov <- vec_mean_autocov_powerlaw(kappa = -1, n) * theta_t[2]
    vec_mean_autocov[1] <- vec_mean_autocov[1] + theta_t[1]
  }else if(model == "wn + pl"){
    vec_mean_autocov <- powerlaw_autocovariance(kappa = theta_t[2], sigma2 = theta_t[3], n = n)
    vec_mean_autocov[1] <- vec_mean_autocov[1] + theta_t[1]
  }else if(model == "wn + matern"){
    vec_mean_autocov = matern_autocovariance(theta = c(theta_t[2], theta_t[3], theta_t[4] ), n = n)
    vec_mean_autocov[1] <- vec_mean_autocov[1] + theta_t[1]
  }else if(model == "wn + fl + rw"){
    vec_mean_autocov_fl <- vec_mean_autocov_powerlaw(kappa = -1, n) * theta_t[2]
    vec_mean_autocov_rw = get_mean_diagonal_super_diagonals_cov_mat_rw_cpp(n = n, sigma_2_rw = theta_t[3])
    vec_mean_autocov = vec_mean_autocov_fl + vec_mean_autocov_rw
    vec_mean_autocov[1] <- vec_mean_autocov[1] + theta_t[1]
    
  }else if(model == "wn + pl + rw"){
    vec_mean_autocov_pl <- powerlaw_autocovariance(kappa = theta_t[2], sigma2 = theta_t[3], n = n)
    vec_mean_autocov_rw = get_mean_diagonal_super_diagonals_cov_mat_rw_cpp(n = n, sigma_2_rw = theta_t[4])
    vec_mean_autocov = vec_mean_autocov_rw + vec_mean_autocov_pl
    vec_mean_autocov[1] <- vec_mean_autocov[1] + theta_t[1]
    
  }else if(model == "wn + matern + rw"){
    vec_mean_autocov_matern = matern_autocovariance(theta = c(theta_t[2], theta_t[3], theta_t[4] ), n = n)
    vec_mean_autocov_rw = get_mean_diagonal_super_diagonals_cov_mat_rw_cpp(n = n, sigma_2_rw = theta_t[5])
    vec_mean_autocov = vec_mean_autocov_rw + vec_mean_autocov_matern
    vec_mean_autocov[1] <- vec_mean_autocov[1] + theta_t[1]
    
  }
  return(vec_mean_autocov)
}



objective_function_w_missing <- function(theta, wv_obj, n, quantities_D, approx_type, vec_autocov_omega, pstar_hat, no_missing = T, omega = NULL, stochastic_model) {
  
  # transform parameters depending on the stochastic model considered
  theta_t = transform_parameters_in_their_space(model = stochastic_model, theta = theta )
  
  # compute vector of average of the the entries of the diagonal and super diagonals of the variance covariance matrix of epsilon, the reisudals
  vec_mean_autocov = get_vector_of_average_autocovariance(model = stochastic_model, theta_t = theta_t, n = n)
  
  
  # if (stochastic_model == "wn + fl") {
  #   theta_t <- vector(mode = "numeric", length = 2)
  #   theta_t[1] <- exp(theta[1]) # sigma2 wn
  #   theta_t[2] <- exp(theta[2]) # sigma2 fl
  #   
  #   vec_mean_autocov <- vec_mean_autocov_powerlaw(kappa = -1, n) * theta_t[2]
  #   vec_mean_autocov[1] <- vec_mean_autocov[1] + theta_t[1]
  # } else if (stochastic_model == "wn + pl") {
  #   theta_t <- vector(mode = "numeric", length = 3)
  #   theta_t[1] <- exp(theta[1]) # sigma2 wn
  #   theta_t[2] <- trans_kappa_pl(theta[2]) # sigma2 wn
  #   theta_t[3] <- exp(theta[3]) # sigma2 pl
  #   
  #   vec_mean_autocov <- powerlaw_autocovariance(kappa = theta_t[2], sigma2 = theta_t[3], n = n)
  #   vec_mean_autocov[1] <- vec_mean_autocov[1] + theta_t[1]
  # }
  
  # approx with linear interpolation on errors
  vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
    mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
    mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
    sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
    vec_autocov = vec_mean_autocov, 
    approx_type = approx_type
  )
  # model missingness
  if (!no_missing) {
    vec_mean_per_diag_w_missing <- vec_mean_autocov_eps_hat * (vec_autocov_omega + pstar_hat^2)
    theo_wv <- autocovariance_to_wv(vec_mean_per_diag_w_missing, tau = wv_obj$scales)
  } else {
    theo_wv <- autocovariance_to_wv(vec_mean_autocov_eps_hat, tau = wv_obj$scales)
  }
  # get empirical wavelet variance
  nu_hat <- wv_obj$variance
  if (is.null(omega)) {
    omega <- diag(1 / (wv_obj$ci_low - wv_obj$ci_high)^2)
  }
  
  difference <- nu_hat - theo_wv
  objective <- t(difference) %*% omega %*% difference
  return(objective)
}

# check implied th wv
get_implied_theo_wv = function(model, theta, quantities_D, no_missing, n, approx_type="3", wv_obj ){
  
  # model = "wn + fl"
  # theta = fit_1_gmwmx_wn_fl$par
  # quantities_D = quantities_D
  # no_missing = no_missing
  
  
  # transform parameters depending on the stochastic model considered
  theta_t = transform_parameters_in_their_space(model = model, theta = theta )
  
  # compute vector of average of the the entries of the diagonal and super diagonals of the variance covariance matrix of epsilon, the reisudals
  vec_mean_autocov = get_vector_of_average_autocovariance(model = model, theta_t = theta_t, n = n)
  
  # approx with linear interpolation on errors
  vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
    mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
    mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
    sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
    vec_autocov = vec_mean_autocov, 
    approx_type = approx_type
  )
  # model missingness
  if (!no_missing) {
    vec_mean_per_diag_w_missing <- vec_mean_autocov_eps_hat * (vec_autocov_omega + pstar_hat^2)
    theo_wv <- autocovariance_to_wv(vec_mean_per_diag_w_missing, tau = wv_obj$scales)
  } else {
    theo_wv <- autocovariance_to_wv(vec_mean_autocov_eps_hat, tau = wv_obj$scales)
  }
  return(theo_wv)
}





# ---------------------------------- Select stations to estimate





# load selected stations from previous analysis
load("new_case_study_feb_26/df_station_to_analyze.rda")

# on local computer load file
# load("R/new_case_study_feb_26/get_info_station/data/df_station_to_analyze.rda")


dim(df_station_to_analyze)

# get id
id_slurm <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))

# for dev
# id_slurm =10

# ---- Define column names ----
cols_df_to_save <- c(
  "id_slurm","station_name","component",
  "n_without_missing_value","n_with_missing_value",
  "selected_model",
  "beta_hat_trend","std_beta_hat_trend",
  
  "low_bias_model","value_at_low_bias_model",
  
  "mdl_wn_fl_sigma_2_wn","mdl_wn_fl_sigma_2_fl",
  
  "mdl_wn_pl_sigma_2_wn","mdl_wn_pl_kappa_pl","mdl_wn_pl_sigma_2_pl",
  
  "mdl_wn_matern_sigma_2_wn","mdl_wn_matern_sigma_2_matern",
  "mdl_wn_matern_lambda_matern","mdl_wn_matern_alpha_matern",
  
  "mdl_wn_fl_rw_sigma_2_wn","mdl_wn_fl_rw_sigma_2_fl","mdl_wn_fl_rw_sigma_2_rw",
  
  "mdl_wn_pl_rw_sigma_2_wn","mdl_wn_pl_rw_kappa_pl","mdl_wn_pl_rw_sigma_2_pl",
  "mdl_wn_pl_rw_sigma_2_rw",
  
  "mdl_wn_matern_rw_sigma_2_wn","mdl_wn_matern_rw_sigma_2_matern",
  "mdl_wn_matern_rw_lambda_matern","mdl_wn_matern_rw_alpha_matern",
  "mdl_wn_matern_rw_sigma_2_rw",
  
  "time_quantities_D",
  "time_beta_hat",
  "time_compute_empirical_wv",
  "time_missingness_model",
  "time_fit_1_wn_fl",
  "time_fit_1_wn_pl",
  "time_fit_1_wn_matern",
  "time_fit_1_wn_fl_rw",
  "time_fit_1_wn_pl_rw",
  "time_fit_1_wn_matern_rw",
  "time_compute_var_cov_low_bias_model",
  "time_construct_var_cov_wv_given_low_bias_model",
  "time_fit_2_wn_fl",
  "time_fit_2_wn_pl",
  "time_fit_2_wn_matern",
  "time_fit_2_wn_fl_rw",
  "time_fit_2_wn_pl_rw",
  "time_fit_2_wn_matern_rw",
  "time_construct_var_cov_residuals_selected_model",
  "time_var_cov_beta_hat",
  "approx_type_var_cov_wv_given_low_bias_model",
  
  "time_gmwmx"
)

# ---- Create dataframe ----
df_to_save <- data.frame(
  matrix(NA, nrow = 3, ncol = length(cols_df_to_save))
)

colnames(df_to_save) <- cols_df_to_save

# check uniqueness
length(unique(colnames(df_to_save))) == dim(df_to_save)[2]

# get station name
station_name = df_station_to_analyze[id_slurm, "station_name"]
station_name


# define my own downlaod function there is a check i need to remove in gmwmx2 that is wrong for now ,some station od not appears in list

my_download_station_ngl = function(station_name, verbose = FALSE, reference_frame = "IGS20"){
  
    #----------------------
    # station_name = "AC71";verbose = FALSE; reference_frame = "IGS20"
    
    # ------------------------------------------------------------------------------- Load position time series
    file_name <- tempfile()
    
    # check that the reference frame is either IGS14 or IGS20
    if (!(reference_frame %in% c("IGS14", "IGS20"))) {
      stop("Reference frame should be either 'IGS14' or 'IGS20'")
    }
    
    # create address of tenv3 file based on reference frame
    if(reference_frame == "IGS14"){
      address <- paste0("https://geodesy.unr.edu/gps_timeseries/IGS14/tenv3/IGS14/", station_name, ".tenv3")
    } else if(reference_frame == "IGS20"){
      address <- paste0("https://geodesy.unr.edu/gps_timeseries/IGS20/tenv3/IGS20/", station_name, ".tenv3")
    }
    

    # Create request
    req <- request(address) %>% req_timeout(60)
    
    # Conditionally enable verbosity
    if (verbose) {
      req <- req %>% req_verbose()
    }
    
    
    df_position <- tryCatch({
      
      
      # Perform request
      resp <- req_perform(req)
      
      ### check status of request
      resp <- resp_check_status(resp)
      
      # Write the content to a file
      writeBin(resp_body_raw(resp), file_name)
      
      
      # Read the downloaded file into a data table
      df_position <- data.table::fread(file_name, header = TRUE)
      
      
      # rewrite colnames
      colnames(df_position) <- c(
        "station_name",
        "date",
        "decimal_year",
        "modified_julian_day",
        "gps_week",
        "day_of_gps_week",
        "longitude_reference_meridian",
        "eastings_integer_portion",
        "eastings_fractional_portion",
        "northings_integer_portion",
        "northings_fractional_portion",
        "vertical_integer_portion",
        "vertical_fractional_portion",
        "antenna_height",
        "east_sigma",
        "north_sigma",
        "vertical_sigma",
        "east_north_correlation",
        "east_vertical_correlation",
        "north_vertical_correlation",
        "nominal_station_latitude",
        "nominal_station_longitude",
        "nominal_station_height"
      )
      
      df_position
      
      
      
    }, error = function(e) {
      
      ### fail gracefully with informative message
      warning(
        paste0(
          "Could not download station ", station_name," from ", address, ". ",
          "Reason: ", conditionMessage(e),
          ". Returning an empty table."
        ),
        call. = FALSE
      )
      
      ### return empty table if can not reach NGL server
      data.table::data.table(
        station_name                 = character(),
        date                         = character(),
        decimal_year                 = numeric(),
        modified_julian_day          = integer(),
        gps_week                     = integer(),
        day_of_gps_week              = integer(),
        longitude_reference_meridian = numeric(),
        eastings_integer_portion     = integer(),
        eastings_fractional_portion  = numeric(),
        northings_integer_portion    = integer(),
        northings_fractional_portion = numeric(),
        vertical_integer_portion     = integer(),
        vertical_fractional_portion  = numeric(),
        antenna_height               = numeric(),
        east_sigma                   = numeric(),
        north_sigma                  = numeric(),
        vertical_sigma               = numeric(),
        east_north_correlation       = numeric(),
        east_vertical_correlation    = numeric(),
        north_vertical_correlation   = numeric(),
        nominal_station_latitude     = numeric(),
        nominal_station_longitude    = numeric(),
        nominal_station_height       = numeric()
      )
      
    })
    
    
    # load steps from file steps and extract all steps associated with the station
    # see README for step file: https://geodesy.unr.edu/NGLStationPages/steps_readme.txt
    # ------------------------------------------------------------------------------- Load steps file
    
    file_name <- tempfile()
    address <- "https://geodesy.unr.edu/NGLStationPages/steps.txt"
    
    # Create request
    req <- request(address) %>% req_timeout(60)
    
    # Conditionally enable verbosity
    if (verbose) {
      req <- req %>% req_verbose()
    }
    
    # load step file
    dt <- tryCatch({
      
      
      # Perform request
      resp <- req_perform(req)
      
      ### check status of request
      resp <- resp_check_status(resp)
      
      # Write the content to a file
      writeBin(resp_body_raw(resp), file_name)
      
      # Read the downloaded file into a data table
      dt <- data.table::fread(file_name, header = FALSE, fill = 7)
      
      # Set column names
      colnames(dt) <- c("station_name", "date_YYMMDD", "step_type_code", "type_equipment_change", "V5", "V6", "V7")
      
      dt
      
      
      
    }, error = function(e) {
      
      ### fail gracefully with informative message
      warning(
        paste0(
          "Could not download steps file from ", address, ". ",
          "Reason: ", conditionMessage(e),
          ". Returning an empty table."
        ),
        call. = FALSE
      )
      
      ### return empty table if can not reach NGL server
      data.table::data.table(
        station_name          = character(),
        date_YYMMDD           = character(),
        step_type_code        = integer(),
        type_equipment_change = character(),
        V5                    = numeric(),
        V6                    = numeric(),
        V7                    = character()
      )
      
    })
    
    
    # Filter earthquakes from equipment/software changes
    df_equipment_software_changes <- dt %>%
      dplyr::filter(.data$step_type_code == 1 | .data$step_type_code == 3) %>%
      dplyr::select(station_name, date_YYMMDD, step_type_code, type_equipment_change)
    
    df_earthquakes <- dt %>% dplyr::filter(.data$step_type_code == 2)
    colnames(df_earthquakes) <- c(
      "station_name", "date_YYMMDD", "step_type_code",
      "treshold_distance_km", "distance_station_to_epicenter_km",
      "event_magnitude", "usgs_event_id"
    )
    
    # subset
    df_equipment_software_changes_sub <- df_equipment_software_changes %>% dplyr::filter(.data$station_name == !!station_name)
    df_earthquakes_sub <- df_earthquakes %>% dplyr::filter(.data$station_name == !!station_name)
    
    # convert to MJD
    df_equipment_software_changes_sub$modified_julian_date <- gmwmx2:::convert_to_mjd_2(df_equipment_software_changes_sub$date_YYMMDD)
    
    # convert to MJD
    df_earthquakes_sub$modified_julian_date <- gmwmx2:::convert_to_mjd_2(df_earthquakes_sub$date_YYMMDD)
    
    ret <- list(
      "df_position" = df_position,
      "df_equipment_software_changes" = df_equipment_software_changes_sub,
      "df_earthquakes" = df_earthquakes_sub
    )
    class(ret) <- "gnss_ts_ngl"
    
    return(ret)
}





station_data = my_download_station_ngl(station_name = station_name)


# optional plot
# plot(station_data$df_position$modified_julian_day, station_data$df_position$northings_fractional_portion, type="l")
# plot(station_data$df_position$modified_julian_day, station_data$df_position$eastings_fractional_portion, type="l")
# plot(station_data$df_position$modified_julian_day, station_data$df_position$vertical_fractional_portion, type="l")


# ------------------------------------ WAMORE estimation with model selection

# create design matrix 
# create full index
all_mjd_index <- seq(head(station_data$df_position$modified_julian_day, 1), tail(station_data$df_position$modified_julian_day, 1), by = 1)

# create all jumps by combining jumps due to equipment change and jumps due to earthquakes
jumps <- c(
  station_data$df_equipment_software_changes$modified_julian_date,
  station_data$df_earthquakes$modified_julian_date
)

# if multiple jumps  to prevent not invertible matrix
jumps <- sort(unique(jumps))

# this function is because if you have two jumps that are very close to each other, you can have numerical issues with the design matrix and not invertible matrix, so we filter out jumps that are too close to each other
filter_values_too_close <- function(vec, delta = 5) {
  if(length(vec)==0 || length(vec) == 1){
    return(vec)
  }else {
    result <- vec[1]
    
    # Loop through the rest of the vector
    for (i in 2:length(vec)) {
      # Check if the difference between the current value and the last kept value is greater than delta
      if (abs(vec[i] - tail(result, 1)) >= delta) {
        result <- c(result, vec[i])  # Keep the current value
      }
    }
    return(result)
    
  }
}

# remove too close jumps 
jumps = filter_values_too_close(jumps)


# remove jumps that are specified outside of range of data
jumps_inside_range = dplyr::between(jumps, left = head(station_data$df_position$modified_julian_day, 1), 
                                    right= tail(station_data$df_position$modified_julian_day, 1))

# select only jumps inside range
jumps = jumps[jumps_inside_range]
jumps

vec_earthquakes_index_mjd <- c(station_data$df_earthquakes$modified_julian_date)

# if multiple earthquakes to prevent not invertible matrix
vec_earthquakes_index_mjd <- sort(unique(vec_earthquakes_index_mjd))


vec_earthquakes_index_mjd = filter_values_too_close(vec_earthquakes_index_mjd)

# filter earthquakes that would be outside
earthquake_inside_range = dplyr::between(vec_earthquakes_index_mjd, left = head(station_data$df_position$modified_julian_day, 1), 
                                         right= tail(station_data$df_position$modified_julian_day, 1))

# select only jumps inside range
vec_earthquakes_index_mjd = vec_earthquakes_index_mjd[earthquake_inside_range]
vec_earthquakes_index_mjd

if (length(jumps) == 0) {
  jumps <- NULL
}

if(length(vec_earthquakes_index_mjd) == 0){
  vec_earthquakes_index_mjd <- NULL
}

# create design matrix
X <- create_X_matrix(
  all_mjd_index = all_mjd_index,
  jumps = jumps,
  n_seasonal = 2,
  vec_earthquakes_index_mjd = vec_earthquakes_index_mjd,
  vec_earthquakes_relaxation_time = NULL
)


# obtain X_sub
id_X_sub <- which(rownames(X) %in% station_data$df_position$modified_julian_day)
X_sub <- X[id_X_sub, ]


# compute (X^TX)^{-1} with QR decomposition for numerical stability
start_time_quantities_D <- Sys.time()
XtX <- t(X) %*% X
qr_decomp <- qr(X)  
R <- qr.R(qr_decomp)  
R_inv <- Matrix::solve(R)  
inv_XtX <- R_inv %*% t(R_inv)

# compute hat matrix
H <- X %*% inv_XtX %*% t(X)
D <- diag(length(all_mjd_index)) - H

# pre-compute quantities on D=(I-H), with H = X(X^TX)^{-1}X^T to later use in optimization function
quantities_D <- pre_compute_quantities_on_D_only_required_smarter_cpp(D, approx_type = "3")
end_time_quantities_D <- Sys.time()
time_quantities_D <- as.numeric(difftime(end_time_quantities_D, start_time_quantities_D, units = "secs"))

# do analysis for each component
for(component_id in seq(3)){
  
  # component_id=1
  
  component = c("N", "E", "V")[component_id]
  
  
  # -------------------------- GMWMX
  
  # Record start time
  start_time_gmwmx <- Sys.time()
  
  # Extract Y given specified component
  if (component == "N") {
    y <- station_data$df_position$northings_fractional_portion
  } else if (component == "E") {
    y <-  station_data$df_position$eastings_fractional_portion
  } else if (component == "V") {
    y <-  station_data$df_position$vertical_fractional_portion
  }
  
  # obtain beta hat
  start_time_beta_hat <- Sys.time()
  beta_hat <- .lm.fit(y = y, x = X_sub)$coefficients
  end_time_beta_hat <- Sys.time()
  time_beta_hat <- as.numeric(difftime(end_time_beta_hat, start_time_beta_hat, units = "secs"))
  
  # obtain residuals
  # # obtain observed residuals
  start_time_compute_empirical_wv <- Sys.time()
  eps_hat_sub <- y - X_sub %*% beta_hat
  
  # create vector that contains either estimated residual or 0 if data point is not observed
  eps_hat_filled <- vector(mode = "numeric", length = length(all_mjd_index))
  
  # fill in observed residuals when we observe data
  eps_hat_filled[id_X_sub] <- eps_hat_sub
  
  # compute empirical wv variance on the "filled" vector of residuals
  wv_emp_eps_hat_filled <- wv::wvar(eps_hat_filled)
  end_time_compute_empirical_wv <- Sys.time()
  time_compute_empirical_wv <- as.numeric(difftime(end_time_compute_empirical_wv, start_time_compute_empirical_wv, units = "secs"))
  
  # plot
  # plot(wv_emp_eps_hat_filled)
  
  start_time_missingness_model <- Sys.time()
  # define vector of observed index
  vec_omega <- as.numeric(all_mjd_index %in% station_data$df_position$modified_julian_day)
  
  # estimate parameter of Markov process missingness process using the MLE
  p_hat <- estimate_p1_p2_mle_cpp(vec_omega)
  
  # define pstar hat (expecation of missingness process)
  pstar_hat <- p_hat[2] / (p_hat[1] + p_hat[2])
  
  # get vec autocovariance theo omega
  vec_autocov_omega <- create_vec_theo_autocov_omega_cpp(p1 = p_hat[1], p2 = p_hat[2], length(all_mjd_index))
  end_time_missingness_model <- Sys.time()
  time_missingness_model <- as.numeric(difftime(end_time_missingness_model, start_time_missingness_model, units = "secs"))
  

  
  # define missingness case
  if (all(vec_omega == 1)) {
    no_missing <- TRUE
  } else {
    no_missing <- FALSE
  }
  
  # here we will fit models WN + PL, WN + FL, WN + MATERN, WN +PL + RW, WN + FL + RW, WN + MATERN + RW
  # we aim to find a low bias model to construct the omega matrix
  
  # --------------- fit WN + FL
  init_gamma_gmwmx_wn_fl = find_initial_values_wn_fl(wv_emp = wv_emp_eps_hat_filled)
  init_gamma_gmwmx_wn_fl_in_real = transform_from_parameter_space_to_real(theta_t = init_gamma_gmwmx_wn_fl, model = "wn + fl")
  start_time_fit_1_wn_fl <- Sys.time()
  fit_1_gmwmx_wn_fl = optim( par = init_gamma_gmwmx_wn_fl_in_real,
                             fn = objective_function_w_missing,
                             wv_obj = wv_emp_eps_hat_filled,
                             n = length(vec_omega),
                             quantities_D = quantities_D,
                             approx_type = "3",
                             vec_autocov_omega = vec_autocov_omega,
                             pstar_hat = pstar_hat,
                             no_missing = no_missing,
                             stochastic_model = "wn + fl")
  end_time_fit_1_wn_fl <- Sys.time()
  time_fit_1_wn_fl <- as.numeric(difftime(end_time_fit_1_wn_fl, start_time_fit_1_wn_fl, units = "secs"))
  
  # to remove after
  # theo_wv_wn_fl = get_implied_theo_wv(model = "wn + fl", theta = fit_1_gmwmx_wn_fl$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
  # plot(wv_emp_eps_hat_filled)
  # lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_fl)

  
  # --------- WN + PL
  init_gamma_gmwmx_wn_pl = find_initial_values_wn_pl(signal = eps_hat_filled, wv_emp =  wv_emp_eps_hat_filled)
  init_gamma_gmwmx_wn_pl_in_real = transform_from_parameter_space_to_real(theta_t = init_gamma_gmwmx_wn_pl, model = "wn + pl")
  start_time_fit_1_wn_pl <- Sys.time()
  fit_1_gmwmx_wn_pl = optim( par = init_gamma_gmwmx_wn_pl_in_real,
                             fn = objective_function_w_missing,
                             wv_obj = wv_emp_eps_hat_filled,
                             n = length(vec_omega),
                             quantities_D = quantities_D,
                             approx_type = "3",
                             vec_autocov_omega = vec_autocov_omega,
                             pstar_hat = pstar_hat,
                             no_missing = no_missing,
                             stochastic_model = "wn + pl")
  end_time_fit_1_wn_pl <- Sys.time()
  time_fit_1_wn_pl <- as.numeric(difftime(end_time_fit_1_wn_pl, start_time_fit_1_wn_pl, units = "secs"))
  # theo_wv_wn_pl = get_implied_theo_wv(model = "wn + pl", theta = fit_1_gmwmx_wn_pl$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
  # plot(wv_emp_eps_hat_filled)
  # lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_pl)

  # -------------------- wn + matern
  init_gamma_gmwmx_wn_matern = find_initial_values_wn_matern(signal = eps_hat_filled, wv_emp =  wv_emp_eps_hat_filled)
  init_gamma_gmwmx_wn_matern_in_real = transform_from_parameter_space_to_real(theta_t = init_gamma_gmwmx_wn_matern, model = "wn + matern")
  start_time_fit_1_wn_matern <- Sys.time()
  fit_1_gmwmx_wn_matern = optim( par = init_gamma_gmwmx_wn_matern_in_real,
                                 fn = objective_function_w_missing,
                                 wv_obj = wv_emp_eps_hat_filled,
                                 n = length(vec_omega),
                                 quantities_D = quantities_D,
                                 approx_type = "3",
                                 vec_autocov_omega = vec_autocov_omega,
                                 pstar_hat = pstar_hat,
                                 no_missing = no_missing,
                                 stochastic_model = "wn + matern")
  end_time_fit_1_wn_matern <- Sys.time()
  time_fit_1_wn_matern <- as.numeric(difftime(end_time_fit_1_wn_matern, start_time_fit_1_wn_matern, units = "secs"))
  # theo_wv_wn_matern = get_implied_theo_wv(model = "wn + matern", theta = fit_1_gmwmx_wn_matern$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
  # plot(wv_emp_eps_hat_filled)
  # lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_matern)

  
  # ---------------- fit wn + fl + rw
  
  init_gamma_gmwmx_wn_fl_rw = find_initial_values_wn_fl_rw(wv_emp = wv_emp_eps_hat_filled)
  init_gamma_gmwmx_wn_fl_rw_in_real = transform_from_parameter_space_to_real(theta_t = init_gamma_gmwmx_wn_fl_rw, model = "wn + fl + rw")
  start_time_fit_1_wn_fl_rw <- Sys.time()
  fit_1_gmwmx_wn_fl_rw = optim( par = init_gamma_gmwmx_wn_fl_rw_in_real,
                                fn = objective_function_w_missing,
                                wv_obj = wv_emp_eps_hat_filled,
                                n = length(vec_omega),
                                quantities_D = quantities_D,
                                approx_type = "3",
                                vec_autocov_omega = vec_autocov_omega,
                                pstar_hat = pstar_hat,
                                no_missing = no_missing,
                                stochastic_model = "wn + fl + rw")
  end_time_fit_1_wn_fl_rw <- Sys.time()
  time_fit_1_wn_fl_rw <- as.numeric(difftime(end_time_fit_1_wn_fl_rw, start_time_fit_1_wn_fl_rw, units = "secs"))
  
  # to remove after
  # theo_wv_wn_fl_rw = get_implied_theo_wv(model = "wn + fl + rw", theta = fit_1_gmwmx_wn_fl_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
  # plot(wv_emp_eps_hat_filled)
  # lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_fl_rw)
  # 
  # --------- WN + PL + RW
  init_gamma_gmwmx_wn_pl_rw = find_initial_values_wn_pl_rw(signal = eps_hat_filled, wv_emp =  wv_emp_eps_hat_filled)
  init_gamma_gmwmx_wn_pl_rw_in_real = transform_from_parameter_space_to_real(theta_t = init_gamma_gmwmx_wn_pl_rw, model = "wn + pl + rw")
  start_time_fit_1_wn_pl_rw <- Sys.time()
  fit_1_gmwmx_wn_pl_rw = optim( par = init_gamma_gmwmx_wn_pl_rw_in_real,
                                fn = objective_function_w_missing,
                                wv_obj = wv_emp_eps_hat_filled,
                                n = length(vec_omega),
                                quantities_D = quantities_D,
                                approx_type = "3",
                                vec_autocov_omega = vec_autocov_omega,
                                pstar_hat = pstar_hat,
                                no_missing = no_missing,
                                stochastic_model = "wn + pl + rw")
  end_time_fit_1_wn_pl_rw <- Sys.time()
  time_fit_1_wn_pl_rw <- as.numeric(difftime(end_time_fit_1_wn_pl_rw, start_time_fit_1_wn_pl_rw, units = "secs"))
  
  
  # transform_parameters_in_their_space(model = "wn + pl + rw", theta = fit_1_gmwmx_wn_pl_rw$par)
  # theo_wv_wn_pl_rw = get_implied_theo_wv(model = "wn + pl + rw", theta = fit_1_gmwmx_wn_pl_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
  # plot(wv_emp_eps_hat_filled)
  # lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_pl_rw)

  
  
  # --------- WN + MATERN + RW
  
  
  init_gamma_gmwmx_wn_matern_rw = find_initial_values_wn_matern_rw(signal = eps_hat_filled, wv_emp =  wv_emp_eps_hat_filled)
  init_gamma_gmwmx_wn_matern_rw_in_real = transform_from_parameter_space_to_real(theta_t = init_gamma_gmwmx_wn_matern_rw, model = "wn + matern + rw")
  start_time_fit_1_wn_matern_rw <- Sys.time()
  fit_1_gmwmx_wn_matern_rw = optim( par = init_gamma_gmwmx_wn_matern_rw_in_real,
                                    fn = objective_function_w_missing,
                                    wv_obj = wv_emp_eps_hat_filled,
                                    n = length(vec_omega),
                                    quantities_D = quantities_D,
                                    approx_type = "3",
                                    vec_autocov_omega = vec_autocov_omega,
                                    pstar_hat = pstar_hat,
                                    no_missing = no_missing,
                                    stochastic_model = "wn + matern + rw")
  end_time_fit_1_wn_matern_rw <- Sys.time()
  time_fit_1_wn_matern_rw <- as.numeric(difftime(end_time_fit_1_wn_matern_rw, start_time_fit_1_wn_matern_rw, units = "secs"))
  # theo_wv_wn_matern_rw = get_implied_theo_wv(model = "wn + matern + rw", theta = fit_1_gmwmx_wn_matern_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
  # plot(wv_emp_eps_hat_filled)
  # lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_matern_rw)
  # 
  
  # check which model have the lowest value to establish a low bias model to construct variance of the wavelet variance
  all_objective_function_values = c(fit_1_gmwmx_wn_fl$value,fit_1_gmwmx_wn_pl$value, fit_1_gmwmx_wn_matern$value,
                                    fit_1_gmwmx_wn_fl_rw$value, fit_1_gmwmx_wn_pl_rw$value, fit_1_gmwmx_wn_matern_rw$value)
  
  id_low_bias_model = which.min(all_objective_function_values)
  id_low_bias_model
  
  n = length(vec_omega)
  
  # compute the variance covariance matrix of the wavelet variance based on a low bias model
  start_time_compute_var_cov_low_bias_model <- Sys.time()
  if(id_low_bias_model == 1){
    # wn + fl
    theta_t = transform_parameters_in_their_space(model = "wn + fl", theta = fit_1_gmwmx_wn_fl$par)
    var_cov_mat_flicker = var_cov_powerlaw_cpp(sigma2 = theta_t[2], kappa = -1, n = n)
    var_cov_mat_wn = diag(nrow = n) * theta_t[1]
    var_cov_mat_epsilon = var_cov_mat_flicker + var_cov_mat_wn
    value_at_low_bias_model = fit_1_gmwmx_wn_fl$value
    # compute variance of empirical wavelet variance
  }else if(id_low_bias_model == 2){
    theta_t = transform_parameters_in_their_space(model = "wn + pl", theta = fit_1_gmwmx_wn_pl$par)
    vec_autocov_pl <- powerlaw_autocovariance(kappa = theta_t[2], sigma2 = theta_t[3], n = n)
    vec_autocov_wn = vector(mode = "numeric", length = n)
    vec_autocov_wn[1] = theta_t[1]
    vec_autocov_epsilon = vec_autocov_pl + vec_autocov_wn
    value_at_low_bias_model = fit_1_gmwmx_wn_pl$value
  }else if(id_low_bias_model == 3){
    # wn + matern
    theta_t = transform_parameters_in_their_space(model = "wn + matern", theta = fit_1_gmwmx_wn_matern$par)
    vec_autocov_matern = matern_autocovariance(theta = c(theta_t[2], theta_t[3], theta_t[4]), n = n)
    vec_autocov_wn = vector(mode = "numeric", length = n)
    vec_autocov_wn[1] = theta_t[1]
    vec_autocov_epsilon = vec_autocov_matern + vec_autocov_wn
    value_at_low_bias_model = fit_1_gmwmx_wn_matern$value
  }else if(id_low_bias_model == 4){
    # wn + fl + rw
    theta_t = transform_parameters_in_their_space(model = "wn + fl + rw", theta = fit_1_gmwmx_wn_fl_rw$par)
    var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = theta_t[3])
    var_cov_mat_wn = theta_t[1] * diag(n)
    var_cov_mat_flicker = var_cov_powerlaw_cpp(sigma2 = theta_t[2], kappa = -1, n = n)
    var_cov_mat_epsilon = var_cov_mat_rw+var_cov_mat_wn+var_cov_mat_flicker
    value_at_low_bias_model = fit_1_gmwmx_wn_fl_rw$value
    
    # compute variance of empirical wavelet variance
  }else if(id_low_bias_model == 5){
    # wn + pl + rw
    theta_t = transform_parameters_in_their_space(model = "wn + pl + rw", theta = fit_1_gmwmx_wn_pl_rw$par)
    vec_autocov_pl <- powerlaw_autocovariance(kappa = theta_t[2], sigma2 = theta_t[3], n = n)
    vec_autocov_wn = vector(mode = "numeric", length = n)
    vec_autocov_wn[1] = theta_t[1]
    vec_autocov_wn_pl = vec_autocov_pl + vec_autocov_wn
    var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = theta_t[4])
    var_cov_mat_epsilon = var_cov_mat_rw + toeplitz(as.vector(vec_autocov_wn_pl))
    value_at_low_bias_model = fit_1_gmwmx_wn_pl_rw$value
    
  }else if(id_low_bias_model == 6){
    theta_t = transform_parameters_in_their_space(model = "wn + matern + rw", theta = fit_1_gmwmx_wn_matern_rw$par)
    vec_autocov_matern = matern_autocovariance(theta = c(theta_t[2], theta_t[3], theta_t[4]), n = n)
    vec_autocov_wn = vector(mode = "numeric", length = n)
    vec_autocov_wn[1] = theta_t[1]
    vec_autocov_wn_matern = vec_autocov_matern + vec_autocov_wn
    var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = theta_t[5])
    var_cov_mat_epsilon = var_cov_mat_rw +  toeplitz(as.vector(vec_autocov_wn_matern))
    value_at_low_bias_model = fit_1_gmwmx_wn_matern_rw$value
  }
  end_time_compute_var_cov_low_bias_model <- Sys.time()
  time_compute_var_cov_low_bias_model <- as.numeric(difftime(end_time_compute_var_cov_low_bias_model, start_time_compute_var_cov_low_bias_model, units = "secs"))
  
  
  # define function to compute var of wv if non stationary 
  compute_sigma_wv_with_fallback <- function(Sigma_X, verbose = TRUE) {
    is_positive_definite <-function(M) {
      isTRUE(tryCatch({
        chol(0.5 * (M + t(M)))
        TRUE
      }, error = function(e) FALSE))
    }
    
    Sigma_wv_last <- NULL
    
    for (approx_type_i in c("1", "2")) {
      if (verbose) {
        message("Trying compute_cov_wv_cpp_approx_faster with approx_type = ", approx_type_i)
      }
      
      Sigma_wv_try <- tryCatch(
        compute_cov_wv_cpp_approx_faster(Sigma_X = Sigma_X, approx_type = approx_type_i),
        error = function(e) {
          if (verbose) {
            message("approx_type = ", approx_type_i, " failed with error: ", e$message)
          }
          NULL
        }
      )
      
      if (!is.null(Sigma_wv_try)) {
        Sigma_wv_last <- Sigma_wv_try
      }
      
      if (!is.null(Sigma_wv_try) && is_positive_definite(Sigma_wv_try)) {
        if (verbose) {
          message("Accepted approx_type = ", approx_type_i)
        }
        return(list(
          Sigma_wv = Sigma_wv_try,
          approx_type = approx_type_i
        ))
      }
      
      if (!is.null(Sigma_wv_try) && verbose) {
        message("approx_type = ", approx_type_i, " returned a matrix that is not positive definite")
      }
    }
    
    if (is.null(Sigma_wv_last)) {
      stop("Failed to compute Sigma_wv with approx_type 1 or 2")
    }
    
    if (verbose) {
      message("approx_type = 2 was not positive definite, applying Matrix::nearPD()")
    }
    
    Sigma_wv_near_pd <- as.matrix(Matrix::nearPD(0.5 * (Sigma_wv_last + t(Sigma_wv_last)))$mat)
    
    if (verbose) {
      message("Accepted approx_type = nearPD(2)")
    }
    
    return(list(
      Sigma_wv = Sigma_wv_near_pd,
      approx_type = "nearPD(2)"
    ))
  }
  
  #--------------------------- construct matrix of variance covariance of wavelet variance
  # this is if the model is stationary so we can compute variance of the wv based on the autocov of 
  start_time_construct_var_cov_wv_given_low_bias_model <- Sys.time()
  approx_type_var_cov_wv_given_low_bias_model <- NA_character_
  if(id_low_bias_model %in% c(2,3)){
    
    # minimum n required for computing var of wv
    max_J = log2(tail(wv_emp_eps_hat_filled$scales, 1))
    min_n_to_get_var_wv <- length(vec_omega) + sum_of_powers_of_2(1, max_J - 1) + 2
    
    # # here we take account of the fact that we compute the wavelet variance on the estimated residuals and not on the residuals
    # vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
    #   mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
    #   mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
    #   sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
    #   vec_autocov = vec_autocov_epsilon,
    #   approx_type = "3"
    # )
    # 
    if (!no_missing) {
      autocov_eps_times_omega <- vec_autocov_epsilon * (vec_autocov_omega + pstar_hat^2)
    } else {
      autocov_eps_times_omega <- vec_autocov_epsilon
    }
    # here we just pad with zero because of the implementation of get_theo_cov_matrix_wvar_cpp, should be fixed later, but correct
    autocov_eps_times_omega_w_zeroes <- vector(mode = "numeric", length = min_n_to_get_var_wv)
    autocov_eps_times_omega_w_zeroes[1:(length(vec_omega))] <- autocov_eps_times_omega
    
    # get variance of wv based on this process
    Sigma_wv <- get_theo_cov_matrix_wvar_cpp(n = length(vec_omega), autocov_vec_X = autocov_eps_times_omega_w_zeroes)
    inv_var_cov_nu_hat <- Matrix::solve(Sigma_wv)
    
    # 
    
  }else{
    # here this is for non stationary models, so we need to compute the variance of the wv based on the variance covariance matrix of the process and not just the autocovariance
    
    if(!no_missing){
      
      
      # get var cov missingness process
      var_cov_omega <- toeplitz(as.vector(vec_autocov_omega))
      
      # define variance covariance of residuals with missing
      var_cov_eps_hat_w_missing <- var_cov_mat_epsilon * (var_cov_omega + pstar_hat^2)
      
      # compute variance of wavelet variance computed on epsilon (negleting the fact that we compute the wv on the "estimated" residuals)
      sigma_wv_result <- compute_sigma_wv_with_fallback(Sigma_X = var_cov_eps_hat_w_missing)
      Sigma_wv <- sigma_wv_result$Sigma_wv
      approx_type_var_cov_wv_given_low_bias_model <- sigma_wv_result$approx_type
      inv_var_cov_nu_hat <- Matrix::solve(Sigma_wv)
    }else{
      # compute variance of wavelet variance computed on epsilon (negleting the fact that we compute the wv on the "estimated" residuals)
      sigma_wv_result <- compute_sigma_wv_with_fallback(Sigma_X = var_cov_mat_epsilon)
      Sigma_wv <- sigma_wv_result$Sigma_wv
      approx_type_var_cov_wv_given_low_bias_model <- sigma_wv_result$approx_type
      inv_var_cov_nu_hat <- Matrix::solve(Sigma_wv)
    }
    
  }
  end_time_construct_var_cov_wv_given_low_bias_model <- Sys.time()
  time_construct_var_cov_wv_given_low_bias_model <- as.numeric(difftime(end_time_construct_var_cov_wv_given_low_bias_model, start_time_construct_var_cov_wv_given_low_bias_model, units = "secs"))
  
  # garbage collector
  gc()
  
  # Now we re estimate all 6 models with this optimal weighting matrix and compute the criterion
  # --------------- fit WN + FL
  start_time_fit_2_wn_fl <- Sys.time()
  fit_2_gmwmx_wn_fl = optim( par = fit_1_gmwmx_wn_fl$par,
                             fn = objective_function_w_missing,
                             wv_obj = wv_emp_eps_hat_filled,
                             n = length(vec_omega),
                             quantities_D = quantities_D,
                             approx_type = "3",
                             vec_autocov_omega = vec_autocov_omega,
                             pstar_hat = pstar_hat,
                             no_missing = no_missing,
                             stochastic_model = "wn + fl", 
                             omega = inv_var_cov_nu_hat)
  end_time_fit_2_wn_fl <- Sys.time()
  time_fit_2_wn_fl <- as.numeric(difftime(end_time_fit_2_wn_fl, start_time_fit_2_wn_fl, units = "secs"))
  
  # to remove after
  # theo_wv_wn_fl = get_implied_theo_wv(model = "wn + fl", theta = fit_2_gmwmx_wn_fl$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
  # plot(wv_emp_eps_hat_filled)
  # lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_fl)
  # 
  
  # --------- WN + PL
  start_time_fit_2_wn_pl <- Sys.time()
  fit_2_gmwmx_wn_pl = optim( par = fit_1_gmwmx_wn_pl$par,
                             fn = objective_function_w_missing,
                             wv_obj = wv_emp_eps_hat_filled,
                             n = length(vec_omega),
                             quantities_D = quantities_D,
                             approx_type = "3",
                             vec_autocov_omega = vec_autocov_omega,
                             pstar_hat = pstar_hat,
                             no_missing = no_missing,
                             stochastic_model = "wn + pl",
                             omega = inv_var_cov_nu_hat)
  end_time_fit_2_wn_pl <- Sys.time()
  time_fit_2_wn_pl <- as.numeric(difftime(end_time_fit_2_wn_pl, start_time_fit_2_wn_pl, units = "secs"))
  # theo_wv_wn_pl = get_implied_theo_wv(model = "wn + pl", theta = fit_2_gmwmx_wn_pl$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
  # plot(wv_emp_eps_hat_filled)
  # lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_pl)
  # 
  # -------------------- wn + matern
  start_time_fit_2_wn_matern <- Sys.time()
  fit_2_gmwmx_wn_matern = optim( par = fit_1_gmwmx_wn_matern$par,
                                 fn = objective_function_w_missing,
                                 wv_obj = wv_emp_eps_hat_filled,
                                 n = length(vec_omega),
                                 quantities_D = quantities_D,
                                 approx_type = "3",
                                 vec_autocov_omega = vec_autocov_omega,
                                 pstar_hat = pstar_hat,
                                 no_missing = no_missing,
                                 stochastic_model = "wn + matern",
                                 omega = inv_var_cov_nu_hat)
  end_time_fit_2_wn_matern <- Sys.time()
  time_fit_2_wn_matern <- as.numeric(difftime(end_time_fit_2_wn_matern, start_time_fit_2_wn_matern, units = "secs"))
  # theo_wv_wn_matern = get_implied_theo_wv(model = "wn + matern", theta = fit_2_gmwmx_wn_matern$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
  # plot(wv_emp_eps_hat_filled)
  # lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_matern)
  # 
  
  # ---------------- fit wn + fl + rw
  
  start_time_fit_2_wn_fl_rw <- Sys.time()
  fit_2_gmwmx_wn_fl_rw = optim( par = fit_1_gmwmx_wn_fl_rw$par,
                                fn = objective_function_w_missing,
                                wv_obj = wv_emp_eps_hat_filled,
                                n = length(vec_omega),
                                quantities_D = quantities_D,
                                approx_type = "3",
                                vec_autocov_omega = vec_autocov_omega,
                                pstar_hat = pstar_hat,
                                no_missing = no_missing,
                                stochastic_model = "wn + fl + rw",
                                omega = inv_var_cov_nu_hat)
  end_time_fit_2_wn_fl_rw <- Sys.time()
  time_fit_2_wn_fl_rw <- as.numeric(difftime(end_time_fit_2_wn_fl_rw, start_time_fit_2_wn_fl_rw, units = "secs"))
  
  # to remove after
  # theo_wv_wn_fl_rw = get_implied_theo_wv(model = "wn + fl + rw", theta = fit_2_gmwmx_wn_fl_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
  # plot(wv_emp_eps_hat_filled)
  # lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_fl_rw)
  
  # --------- WN + PL + RW
  start_time_fit_2_wn_pl_rw <- Sys.time()
  fit_2_gmwmx_wn_pl_rw = optim( par = fit_1_gmwmx_wn_pl_rw$par,
                                fn = objective_function_w_missing,
                                wv_obj = wv_emp_eps_hat_filled,
                                n = length(vec_omega),
                                quantities_D = quantities_D,
                                approx_type = "3",
                                vec_autocov_omega = vec_autocov_omega,
                                pstar_hat = pstar_hat,
                                no_missing = no_missing,
                                stochastic_model = "wn + pl + rw",
                                omega = inv_var_cov_nu_hat)
  end_time_fit_2_wn_pl_rw <- Sys.time()
  time_fit_2_wn_pl_rw <- as.numeric(difftime(end_time_fit_2_wn_pl_rw, start_time_fit_2_wn_pl_rw, units = "secs"))
  
  # transform_parameters_in_their_space(model = "wn + pl + rw", theta = fit_1_gmwmx_wn_pl_rw$par)
  # theo_wv_wn_pl_rw = get_implied_theo_wv(model = "wn + pl + rw", theta = fit_2_gmwmx_wn_pl_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
  # plot(wv_emp_eps_hat_filled)
  # lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_pl_rw)
  
  
  
  # --------- WN + MATERN + RW
  
  start_time_fit_2_wn_matern_rw <- Sys.time()
  fit_2_gmwmx_wn_matern_rw = optim( par = fit_1_gmwmx_wn_matern_rw$par,
                                    fn = objective_function_w_missing,
                                    wv_obj = wv_emp_eps_hat_filled,
                                    n = length(vec_omega),
                                    quantities_D = quantities_D,
                                    approx_type = "3",
                                    vec_autocov_omega = vec_autocov_omega,
                                    pstar_hat = pstar_hat,
                                    no_missing = no_missing,
                                    stochastic_model = "wn + matern + rw",
                                    omega = inv_var_cov_nu_hat)
  end_time_fit_2_wn_matern_rw <- Sys.time()
  time_fit_2_wn_matern_rw <- as.numeric(difftime(end_time_fit_2_wn_matern_rw, start_time_fit_2_wn_matern_rw, units = "secs"))
  # theo_wv_wn_matern_rw = get_implied_theo_wv(model = "wn + matern + rw", theta = fit_2_gmwmx_wn_matern_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
  # plot(wv_emp_eps_hat_filled)
  # lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_matern_rw)
  
  
  
  # compute criterion
  crtierion_values = c(fit_2_gmwmx_wn_fl$value + 2 * length(fit_2_gmwmx_wn_fl$par),
                       fit_2_gmwmx_wn_pl$value + 2 * length(fit_2_gmwmx_wn_pl$par),
                       fit_2_gmwmx_wn_matern$value + 2 * length(fit_2_gmwmx_wn_matern$par),
                       fit_2_gmwmx_wn_fl_rw$value + 2 * length(fit_2_gmwmx_wn_fl_rw$par),
                       fit_2_gmwmx_wn_pl_rw$value + 2 * length(fit_2_gmwmx_wn_pl_rw$par),
                       fit_2_gmwmx_wn_matern_rw$value + 2 * length(fit_2_gmwmx_wn_matern_rw$par)
  )
  
  selected_model = which.min(crtierion_values)
  
  # construct matrix of variance covariance of residuals based on selected model
  # compute the variance covariance matrix of the wavelet variance based on a low bias model
  start_time_construct_var_cov_residuals_selected_model <- Sys.time()
  if(selected_model == 1){
    # wn + fl
    theta_t = transform_parameters_in_their_space(model = "wn + fl", theta = fit_2_gmwmx_wn_fl$par)
    var_cov_mat_flicker = var_cov_powerlaw_cpp(sigma2 = theta_t[2], kappa = -1, n = n)
    var_cov_mat_wn = diag(nrow = n) * theta_t[1]
    var_cov_mat_epsilon = var_cov_mat_flicker + var_cov_mat_wn
    
    # compute variance of empirical wavelet variance
  }else if(selected_model == 2){
    theta_t = transform_parameters_in_their_space(model = "wn + pl", theta = fit_2_gmwmx_wn_pl$par)
    vec_autocov_pl <- powerlaw_autocovariance(kappa = theta_t[2], sigma2 = theta_t[3], n = n)
    vec_autocov_wn = vector(mode = "numeric", length = n)
    vec_autocov_wn[1] = theta_t[1]
    vec_autocov_epsilon = vec_autocov_pl + vec_autocov_wn
    var_cov_mat_epsilon = toeplitz(as.vector(vec_autocov_epsilon))
  }else if(selected_model == 3){
    # wn + matern
    theta_t = transform_parameters_in_their_space(model = "wn + matern", theta = fit_2_gmwmx_wn_matern$par)
    vec_autocov_matern = matern_autocovariance(theta = c(theta_t[2], theta_t[3], theta_t[4]), n = n)
    vec_autocov_wn = vector(mode = "numeric", length = n)
    vec_autocov_wn[1] = theta_t[1]
    vec_autocov_epsilon = vec_autocov_matern + vec_autocov_wn
    var_cov_mat_epsilon = toeplitz(as.vector(vec_autocov_epsilon))
  }else if(selected_model == 4){
    # wn + fl + rw
    theta_t = transform_parameters_in_their_space(model = "wn + fl + rw", theta = fit_2_gmwmx_wn_fl_rw$par)
    var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = theta_t[3])
    var_cov_mat_wn = theta_t[1] * diag(n)
    var_cov_mat_flicker = var_cov_powerlaw_cpp(sigma2 = theta_t[2], kappa = -1, n = n)
    var_cov_mat_epsilon = var_cov_mat_rw+var_cov_mat_wn+var_cov_mat_flicker
    # compute variance of empirical wavelet variance
  }else if(selected_model == 5){
    # wn + pl + rw
    theta_t = transform_parameters_in_their_space(model = "wn + pl + rw", theta = fit_2_gmwmx_wn_pl_rw$par)
    vec_autocov_pl <- powerlaw_autocovariance(kappa = theta_t[2], sigma2 = theta_t[3], n = n)
    vec_autocov_wn = vector(mode = "numeric", length = n)
    vec_autocov_wn[1] = theta_t[1]
    vec_autocov_wn_pl = vec_autocov_pl + vec_autocov_wn
    var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = theta_t[4])
    var_cov_mat_epsilon = var_cov_mat_rw + toeplitz(as.vector(vec_autocov_wn_pl))
  }else if(selected_model == 6){
    theta_t = transform_parameters_in_their_space(model = "wn + matern + rw", theta = fit_2_gmwmx_wn_matern_rw$par)
    vec_autocov_matern = matern_autocovariance(theta = c(theta_t[2], theta_t[3], theta_t[4]), n = n)
    vec_autocov_wn = vector(mode = "numeric", length = n)
    vec_autocov_wn[1] = theta_t[1]
    vec_autocov_wn_matern = vec_autocov_matern + vec_autocov_wn
    var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = theta_t[5])
    var_cov_mat_epsilon = var_cov_mat_rw +  toeplitz(as.vector(vec_autocov_wn_matern))
  }
  end_time_construct_var_cov_residuals_selected_model <- Sys.time()
  time_construct_var_cov_residuals_selected_model <- as.numeric(difftime(end_time_construct_var_cov_residuals_selected_model, start_time_construct_var_cov_residuals_selected_model, units = "secs"))
  
  # Compute variance covariance of beta hat
  start_time_var_cov_beta_hat <- Sys.time()
  if (no_missing) {
    var_cov_beta_hat <- inv_XtX %*% t(X) %*% var_cov_mat_epsilon %*% X %*% inv_XtX
  } else {
    var_cov_omega = toeplitz(as.vector(vec_autocov_omega))
    var_cov_beta_hat <- pstar_hat^(-2) * inv_XtX %*% t(X) %*% ((var_cov_omega + pstar_hat^2) * var_cov_mat_epsilon) %*% X %*% inv_XtX
  }
  end_time_var_cov_beta_hat <- Sys.time()
  time_var_cov_beta_hat <- as.numeric(difftime(end_time_var_cov_beta_hat, start_time_var_cov_beta_hat, units = "secs"))
  
  # extract std beta hat velocity
  std_beta_hat_trend <- sqrt(diag(var_cov_beta_hat)[2])
  
  end_time_gmwmx <- Sys.time()
  
  # get time gmwmx 1
  time_gmwmx <- as.numeric(difftime(end_time_gmwmx, start_time_gmwmx, units = "secs"))
  
  # save everything in df
  df_to_save[component_id, "id_slurm"] = id_slurm
  df_to_save[component_id, "low_bias_model"] = c("wn_fl", "wn_pl", "wn_matern", "wn_fl_rw", "wn_pl_rw", "wn_matern_rw")[id_low_bias_model]
  df_to_save[component_id, "value_at_low_bias_model"]  = value_at_low_bias_model
  df_to_save[component_id, "station_name"] = station_name
  df_to_save[component_id, "time_gmwmx"] = time_gmwmx
  df_to_save[component_id, "time_quantities_D"] = time_quantities_D
  df_to_save[component_id, "time_beta_hat"] = time_beta_hat
  df_to_save[component_id, "time_compute_empirical_wv"] = time_compute_empirical_wv
  df_to_save[component_id, "time_missingness_model"] = time_missingness_model
  df_to_save[component_id, "time_fit_1_wn_fl"] = time_fit_1_wn_fl
  df_to_save[component_id, "time_fit_1_wn_pl"] = time_fit_1_wn_pl
  df_to_save[component_id, "time_fit_1_wn_matern"] = time_fit_1_wn_matern
  df_to_save[component_id, "time_fit_1_wn_fl_rw"] = time_fit_1_wn_fl_rw
  df_to_save[component_id, "time_fit_1_wn_pl_rw"] = time_fit_1_wn_pl_rw
  df_to_save[component_id, "time_fit_1_wn_matern_rw"] = time_fit_1_wn_matern_rw
  df_to_save[component_id, "time_compute_var_cov_low_bias_model"] = time_compute_var_cov_low_bias_model
  df_to_save[component_id, "time_construct_var_cov_wv_given_low_bias_model"] = time_construct_var_cov_wv_given_low_bias_model
  df_to_save[component_id, "time_fit_2_wn_fl"] = time_fit_2_wn_fl
  df_to_save[component_id, "time_fit_2_wn_pl"] = time_fit_2_wn_pl
  df_to_save[component_id, "time_fit_2_wn_matern"] = time_fit_2_wn_matern
  df_to_save[component_id, "time_fit_2_wn_fl_rw"] = time_fit_2_wn_fl_rw
  df_to_save[component_id, "time_fit_2_wn_pl_rw"] = time_fit_2_wn_pl_rw
  df_to_save[component_id, "time_fit_2_wn_matern_rw"] = time_fit_2_wn_matern_rw
  df_to_save[component_id, "time_construct_var_cov_residuals_selected_model"] = time_construct_var_cov_residuals_selected_model
  df_to_save[component_id, "time_var_cov_beta_hat"] = time_var_cov_beta_hat
  df_to_save[component_id, "approx_type_var_cov_wv_given_low_bias_model"] = approx_type_var_cov_wv_given_low_bias_model
  df_to_save[component_id, "component"] = component
  df_to_save[component_id, "n_without_missing_value"] = n
  df_to_save[component_id, "n_with_missing_value"] = length(y)
  df_to_save[component_id, "selected_model"] = c("wn_fl", "wn_pl", "wn_matern", "wn_fl_rw", "wn_pl_rw", "wn_matern_rw")[selected_model]
  df_to_save[component_id, "beta_hat_trend"] = beta_hat[2]
  df_to_save[component_id, "std_beta_hat_trend"] = std_beta_hat_trend
  # save estimated parameters depending on the model
  if(selected_model == 1){
    df_to_save[component_id, c("mdl_wn_fl_sigma_2_wn","mdl_wn_fl_sigma_2_fl") ]= transform_parameters_in_their_space(model = "wn + fl", theta = fit_2_gmwmx_wn_fl$par)
  }else if(selected_model == 2){
    df_to_save[component_id, c("mdl_wn_pl_sigma_2_wn","mdl_wn_pl_kappa_pl","mdl_wn_pl_sigma_2_pl")] = transform_parameters_in_their_space(model = "wn + pl", theta = fit_2_gmwmx_wn_pl$par)
  }else if(selected_model == 3){
    df_to_save[component_id, c( "mdl_wn_matern_sigma_2_wn","mdl_wn_matern_sigma_2_matern","mdl_wn_matern_lambda_matern", "mdl_wn_matern_alpha_matern")] = transform_parameters_in_their_space(model = "wn + matern", theta = fit_2_gmwmx_wn_matern$par)
  }else if(selected_model == 4){
    df_to_save[component_id, c(  "mdl_wn_fl_rw_sigma_2_wn","mdl_wn_fl_rw_sigma_2_fl","mdl_wn_fl_rw_sigma_2_rw")] = transform_parameters_in_their_space(model = "wn + fl + rw", theta = fit_2_gmwmx_wn_fl_rw$par)
    
  }else if(selected_model == 5){
    df_to_save[component_id, c("mdl_wn_pl_rw_sigma_2_wn","mdl_wn_pl_rw_kappa_pl","mdl_wn_pl_rw_sigma_2_pl","mdl_wn_pl_rw_sigma_2_rw")] = transform_parameters_in_their_space(model = "wn + pl + rw", theta = fit_2_gmwmx_wn_pl_rw$par)
    
  }else if(selected_model == 6){
    df_to_save[component_id, c(  "mdl_wn_matern_rw_sigma_2_wn","mdl_wn_matern_rw_sigma_2_matern","mdl_wn_matern_rw_lambda_matern", "mdl_wn_matern_rw_alpha_matern", "mdl_wn_matern_rw_sigma_2_rw")] = transform_parameters_in_their_space(model = "wn + matern + rw", theta = fit_2_gmwmx_wn_matern_rw$par)
  }
  
  
  cat( paste0("Completed component ", component, "\n"))
}

name_file = paste0("new_case_study_feb_26/data_temp/",id_slurm,"-", station_name, ".rda")
name_file
save(df_to_save, file=name_file)


rm(list=ls()) 
