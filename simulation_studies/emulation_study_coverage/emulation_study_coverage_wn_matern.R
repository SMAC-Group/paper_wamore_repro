# we select a time serie where our criterion selected a WN + MATERN and the AIC selected WN + MATERN + RW
# we estimate the model wn + matern on the time serie (all parameters, beta, gamma , vartheta)
# we generate from the model and estimate using the gmwmx procedure for all 6 possible models,
# for each model we record the estimated trend and estimated standard deviation
# we compute if true beta is in the CI for all 6 stochastic models
# than we do the same for Hector


rm(list=ls())


# pkg
library(gmwmx2)
library(dplyr)
library(Rcpp)
library(RcppArmadillo)
library(unix)
library(simts)
library(wv)



# increase R max RAM
unix::rlimit_as(3e+10) # its in bytess

# source cpp files
# sourceCpp("src/autocovariance_to_wv.cpp")
# sourceCpp("src/flicker_2.cpp")
# sourceCpp("src/powerlaw_autocovariance.cpp")
# sourceCpp("src/get_cov_wv_recursive_cpp.cpp")
# sourceCpp("src/get_cov_wv_non_stationary.cpp")
# sourceCpp("src/fcts_for_missing.cpp") # estimate parameters of missing process
# sourceCpp("src/i_minus_h_precompute.cpp") # take in account epsilon hat over epsilon
# sourceCpp("src/matrix_sigma_rw.cpp") # random walk covariance matrix


# on cluster
sourceCpp("emulation_study_wn_matern_coverage/src/autocovariance_to_wv.cpp")
sourceCpp("emulation_study_wn_matern_coverage/src/flicker_2.cpp")
sourceCpp("emulation_study_wn_matern_coverage/src/powerlaw_autocovariance.cpp")
sourceCpp("emulation_study_wn_matern_coverage/src/get_cov_wv_recursive_cpp.cpp")
sourceCpp("emulation_study_wn_matern_coverage/src/get_cov_wv_non_stationary.cpp")
sourceCpp("emulation_study_wn_matern_coverage/src/fcts_for_missing.cpp") # estimate parameters of missing process
sourceCpp("emulation_study_wn_matern_coverage/src/i_minus_h_precompute.cpp") # take in account epsilon hat over epsilon
sourceCpp("emulation_study_wn_matern_coverage/src/matrix_sigma_rw.cpp") # random walk covariance matrix






# ----------------------------------------------- Define functions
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



#-------------------------------------------------------------------- initial values functions 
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
  sigma2_rw_init = gamma_init_wn_matern[1]/10000
  return(c(gamma_init_wn_matern, sigma2_rw_init))
}


#----------------------------------------------------------  transformation functions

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

# define function to generate omega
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

# -------------------------------------------------- START HERE TO DEFINE MODEL

start_date = 52342
# end_date = 55000

end_date = 59030

jumps = c(53825, 54809)

# jumps=NULL
beta = c(0.122107749365659, -4.14055640388733e-05, 0.000717095794570403,
         0.000543728038203357, 0.00014077154867364, -0.000225498978829867,
         -0.0241211669109861, -0.000796577392735782)

# beta = c(0.122107749365659, -4.14055640388733e-05, 0.000717095794570403, 
#          0.000543728038203357, 0.00014077154867364, -0.000225498978829867)

vartheta = c(0.0425603217158177, 0.352777777777778)
gamma = c(1.88841360384944e-06, 2.88628892979156e-06, 0.0803603149644843, 
          1.25690607460492)




# define sample size
n <- length(seq(start_date, end_date))
n

max_J <- floor(log2(n)) - 1
tau_vec <- 2^(1:max_J)

# create X matrix
X <- create_X_matrix(all_mjd_index = seq(start_date, end_date), jumps = jumps, n_seasonal = 2, vec_earthquakes_index_mjd = NULL, vec_earthquakes_relaxation_time = NULL)
dim(X)

# get id
id_slurm <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))

# for dev
id_slurm <- 1003

# generate omega
vec_omega <- generate_omega(n, p1 = vartheta[1], p2 = vartheta[2], seed = 123 + id_slurm)
mean(vec_omega)

# generate residuals
model_wn_matern <- WN(sigma2 = gamma[1]) + MAT(sigma2 = gamma[2], lambda = gamma[3], alpha = gamma[4])
set.seed(123 + id_slurm)
eps <- simts::gen_gts(model = model_wn_matern, n = n)
# plot(wvar(eps))

# generate signal (full observed)
yy <- X %*% beta + eps

# plot
# plot(as.numeric(rownames(X)), yy)

# introduce missing observations
y <- vec_omega * yy

# identify observed data points
id_observed <- which(vec_omega==1)
length(id_observed)

X_sub <- X[id_observed, ]
dim(X_sub)

# define y sub
y_sub = yy[id_observed]
length(y_sub)

# -------------------------- GMWMX

# Record start time
start_time_gmwmx <- Sys.time()

# obtain beta hat
beta_hat <- .lm.fit(y = y_sub, x = X_sub)$coefficients

# # obtain observed residuals
eps_hat_sub <- y_sub - X_sub %*% beta_hat

# create n
n = length(yy)

# create vector that contains either estimated residual or 0 if data point is not observed
eps_hat_filled <- vector(mode = "numeric", length = n)

# fill in observed residuals when we observe data
eps_hat_filled[id_observed] <- eps_hat_sub

# compute empirical wv variance on the "filled" vector of residuals
wv_emp_eps_hat_filled <- wv::wvar(eps_hat_filled)

# plot
# plot(wv_emp_eps_hat_filled)

# estimate parameters missingness
p_hat <- estimate_p1_p2_mle_cpp(vec_omega)

# define pstar hat (expecation of missingness process)
pstar_hat <- p_hat[2] / (p_hat[1] + p_hat[2])
pstar_hat

# get vec autocovariance theo omega
vec_autocov_omega <- create_vec_theo_autocov_omega_cpp(p1 = p_hat[1], p2 = p_hat[2], n)

# compute (X^TX)^{-1} directly
XtX <- t(X) %*% X
# inv_XtX <- Matrix::solve(XtX)
# 

# compute (X^TX)^{-1} with QR decomposition for numerical stability
qr_decomp <- qr(X)  
R <- qr.R(qr_decomp)  
R_inv <- Matrix::solve(R)  
inv_XtX <- R_inv %*% t(R_inv)

# compute hat matrix
H <- X %*% inv_XtX %*% t(X)
D <- diag(n) - H

# pre-compute quantities on D=(I-H), with H = X(X^TX)^{-1}X^T to later use in optimization function
quantities_D <- pre_compute_quantities_on_D_only_required_smarter_cpp(D, approx_type = "3")

# define missingness case
no_missing <- FALSE

# fit all stochastic models and find a low bias model

# here we will fit models WN + PL, WN + FL, WN + MATERN, WN +PL + RW, WN + FL + RW, WN + MATERN + RW
# we aim to find a low bias model to construct the omega matrix

# --------------- fit WN + FL
init_gamma_gmwmx_wn_fl = find_initial_values_wn_fl(wv_emp = wv_emp_eps_hat_filled)
init_gamma_gmwmx_wn_fl_in_real = transform_from_parameter_space_to_real(theta_t = init_gamma_gmwmx_wn_fl, model = "wn + fl")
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

# to remove after
# theo_wv_wn_fl = get_implied_theo_wv(model = "wn + fl", theta = fit_1_gmwmx_wn_fl$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
# plot(wv_emp_eps_hat_filled)
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_fl)


# --------- WN + PL
init_gamma_gmwmx_wn_pl = find_initial_values_wn_pl(signal = eps_hat_filled, wv_emp =  wv_emp_eps_hat_filled)
init_gamma_gmwmx_wn_pl_in_real = transform_from_parameter_space_to_real(theta_t = init_gamma_gmwmx_wn_pl, model = "wn + pl")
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
# theo_wv_wn_pl = get_implied_theo_wv(model = "wn + pl", theta = fit_1_gmwmx_wn_pl$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
# plot(wv_emp_eps_hat_filled)
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_pl)

# -------------------- wn + matern
init_gamma_gmwmx_wn_matern = find_initial_values_wn_matern(signal = eps_hat_filled, wv_emp =  wv_emp_eps_hat_filled)
init_gamma_gmwmx_wn_matern_in_real = transform_from_parameter_space_to_real(theta_t = init_gamma_gmwmx_wn_matern, model = "wn + matern")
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
# theo_wv_wn_matern = get_implied_theo_wv(model = "wn + matern", theta = fit_1_gmwmx_wn_matern$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
# plot(wv_emp_eps_hat_filled)
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_matern)


# ---------------- fit wn + fl + rw

init_gamma_gmwmx_wn_fl_rw = find_initial_values_wn_fl_rw(wv_emp = wv_emp_eps_hat_filled)
init_gamma_gmwmx_wn_fl_rw_in_real = transform_from_parameter_space_to_real(theta_t = init_gamma_gmwmx_wn_fl_rw, model = "wn + fl + rw")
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

# to remove after
# theo_wv_wn_fl_rw = get_implied_theo_wv(model = "wn + fl + rw", theta = fit_1_gmwmx_wn_fl_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
# plot(wv_emp_eps_hat_filled)
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_fl_rw)

# --------- WN + PL + RW
init_gamma_gmwmx_wn_pl_rw = find_initial_values_wn_pl_rw(signal = eps_hat_filled, wv_emp =  wv_emp_eps_hat_filled)
init_gamma_gmwmx_wn_pl_rw_in_real = transform_from_parameter_space_to_real(theta_t = init_gamma_gmwmx_wn_pl_rw, model = "wn + pl + rw")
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


# transform_parameters_in_their_space(model = "wn + pl + rw", theta = fit_1_gmwmx_wn_pl_rw$par)
# theo_wv_wn_pl_rw = get_implied_theo_wv(model = "wn + pl + rw", theta = fit_1_gmwmx_wn_pl_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
# plot(wv_emp_eps_hat_filled)
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_pl_rw)



# --------- WN + MATERN + RW


init_gamma_gmwmx_wn_matern_rw = find_initial_values_wn_matern_rw(signal = eps_hat_filled, wv_emp =  wv_emp_eps_hat_filled)
init_gamma_gmwmx_wn_matern_rw_in_real = transform_from_parameter_space_to_real(theta_t = init_gamma_gmwmx_wn_matern_rw, model = "wn + matern + rw")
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
# theo_wv_wn_matern_rw = get_implied_theo_wv(model = "wn + matern + rw", theta = fit_1_gmwmx_wn_matern_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
# plot(wv_emp_eps_hat_filled)
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_matern_rw)


# check which model have the lowest value to establish a low bias model to construct variance of the wavelet variance
all_objective_function_values = c(fit_1_gmwmx_wn_fl$value,
                                  fit_1_gmwmx_wn_pl$value, 
                                  fit_1_gmwmx_wn_matern$value,
                                  fit_1_gmwmx_wn_fl_rw$value, 
                                  fit_1_gmwmx_wn_pl_rw$value, 
                                  fit_1_gmwmx_wn_matern_rw$value)

id_low_bias_model = which.min(all_objective_function_values)
# id_low_bias_model

n = length(vec_omega)

# compute the variance covariance matrix of the wavelet variance based on a low bias model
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

# construct matrix of variance covariance of wavelet variance
if(id_low_bias_model %in% c(2,3)){
  
  # minimum n required for computing var of wv
  max_J = log2(tail(wv_emp_eps_hat_filled$scales, 1))
  min_n_to_get_var_wv <- length(vec_omega) + sum_of_powers_of_2(1, max_J - 1) + 2
  
  # here we take account of the fact that we compute the wavelet variance on the estimated residuals and not on the residuals
  vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
    mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
    mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
    sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
    vec_autocov = vec_autocov_epsilon,
    approx_type = "3"
  )
  
  if (!no_missing) {
    autocov_eps_hat_times_omega <- vec_mean_autocov_eps_hat * (vec_autocov_omega + pstar_hat^2)
  } else {
    autocov_eps_hat_times_omega <- vec_mean_autocov_eps_hat
  }
  
  autocov_eps_hat_times_omega_w_zeroes <- vector(mode = "numeric", length = min_n_to_get_var_wv)
  autocov_eps_hat_times_omega_w_zeroes[1:(length(vec_omega))] <- autocov_eps_hat_times_omega
  
  # get variance of wv based on this process
  Sigma_wv <- get_theo_cov_matrix_wvar_cpp(n = length(vec_omega), autocov_vec_X = autocov_eps_hat_times_omega_w_zeroes)
  inv_var_cov_nu_hat <- Matrix::solve(Sigma_wv)
}else{
  
  if(!no_missing){
    # get var cov missingness process
    var_cov_omega <- toeplitz(as.vector(vec_autocov_omega))
    
    # define variance covariance of residuals with missing
    var_cov_eps_hat_w_missing <- var_cov_mat_epsilon * (var_cov_omega + pstar_hat^2)
    
    # compute variance of wavelet variance computed on epsilon (negleting the fact that we compute the wv on the "estimated" residuals)
    Sigma_wv <- compute_cov_wv_cpp_approx_faster(Sigma_X = var_cov_eps_hat_w_missing)
    inv_var_cov_nu_hat <- Matrix::solve(Sigma_wv)
  }else{
    # compute variance of wavelet variance computed on epsilon (negleting the fact that we compute the wv on the "estimated" residuals)
    Sigma_wv <- compute_cov_wv_cpp_approx_faster(Sigma_X = var_cov_mat_epsilon)
    inv_var_cov_nu_hat <- Matrix::solve(Sigma_wv)
  }
  
}


# diag(inv_var_cov_nu_hat)

# garbage collector
gc()



# Now we re estimate all 6 models with this optimal weighting matrix and obtain the standard deviation of the trend for all 6 models





# Now we re estimate all 6 models with this optimal weighting matrix and compute the criterion
# --------------- fit WN + FL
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

# to remove after
# theo_wv_wn_fl = get_implied_theo_wv(model = "wn + fl", theta = fit_2_gmwmx_wn_fl$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
# plot(wv_emp_eps_hat_filled)
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_fl)
# 

# --------- WN + PL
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
# theo_wv_wn_pl = get_implied_theo_wv(model = "wn + pl", theta = fit_2_gmwmx_wn_pl$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
# plot(wv_emp_eps_hat_filled)
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_pl)
# 
# -------------------- wn + matern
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
# theo_wv_wn_matern = get_implied_theo_wv(model = "wn + matern", theta = fit_2_gmwmx_wn_matern$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
# plot(wv_emp_eps_hat_filled)
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_matern)
# 

# ---------------- fit wn + fl + rw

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

# to remove after
# theo_wv_wn_fl_rw = get_implied_theo_wv(model = "wn + fl + rw", theta = fit_2_gmwmx_wn_fl_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
# plot(wv_emp_eps_hat_filled)
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_fl_rw)

# --------- WN + PL + RW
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

# theo_wv_wn_pl_rw = get_implied_theo_wv(model = "wn + pl + rw", theta = fit_2_gmwmx_wn_pl_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
# plot(wv_emp_eps_hat_filled)
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_pl_rw)



# --------- WN + MATERN + RW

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
# theo_wv_wn_matern_rw = get_implied_theo_wv(model = "wn + matern + rw", theta = fit_2_gmwmx_wn_matern_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
# plot(wv_emp_eps_hat_filled)
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_matern_rw, col="orange")
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_matern, col="red")



# compute criterion
crtierion_values = c(fit_2_gmwmx_wn_fl$value + 2 * length(fit_2_gmwmx_wn_fl$par),
                     fit_2_gmwmx_wn_pl$value + 2 * length(fit_2_gmwmx_wn_pl$par),
                     fit_2_gmwmx_wn_matern$value + 2 * length(fit_2_gmwmx_wn_matern$par),
                     fit_2_gmwmx_wn_fl_rw$value + 2 * length(fit_2_gmwmx_wn_fl_rw$par),
                     fit_2_gmwmx_wn_pl_rw$value + 2 * length(fit_2_gmwmx_wn_pl_rw$par),
                     fit_2_gmwmx_wn_matern_rw$value + 2 * length(fit_2_gmwmx_wn_matern_rw$par)
)

selected_model = which.min(crtierion_values)
# floor(log2(n))-1

# construct matrix of variance covariance of residuals for all models (6 models)
# wn + fl
theta_t = transform_parameters_in_their_space(model = "wn + fl", theta = fit_2_gmwmx_wn_fl$par)
var_cov_mat_flicker = var_cov_powerlaw_cpp(sigma2 = theta_t[2], kappa = -1, n = n)
var_cov_mat_wn = diag(nrow = n) * theta_t[1]
var_cov_mat_epsilon_wn_fl = var_cov_mat_flicker + var_cov_mat_wn
  
  
# var cov epsilon wn powerlaw
theta_t = transform_parameters_in_their_space(model = "wn + pl", theta = fit_2_gmwmx_wn_pl$par)
vec_autocov_pl <- powerlaw_autocovariance(kappa = theta_t[2], sigma2 = theta_t[3], n = n)
vec_autocov_wn = vector(mode = "numeric", length = n)
vec_autocov_wn[1] = theta_t[1]
vec_autocov_epsilon = vec_autocov_pl + vec_autocov_wn
var_cov_mat_epsilon_wn_pl = toeplitz(as.vector(vec_autocov_epsilon))
  
# var cov epsilon wn matern
# wn + matern
theta_t = transform_parameters_in_their_space(model = "wn + matern", theta = fit_2_gmwmx_wn_matern$par)
vec_autocov_matern = matern_autocovariance(theta = c(theta_t[2], theta_t[3], theta_t[4]), n = n)
vec_autocov_wn = vector(mode = "numeric", length = n)
vec_autocov_wn[1] = theta_t[1]
vec_autocov_epsilon = vec_autocov_matern + vec_autocov_wn
var_cov_mat_epsilon_wn_matern = toeplitz(as.vector(vec_autocov_epsilon))
  
# wn + fl + rw
theta_t = transform_parameters_in_their_space(model = "wn + fl + rw", theta = fit_2_gmwmx_wn_fl_rw$par)
var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = theta_t[3])
var_cov_mat_wn = theta_t[1] * diag(n)
var_cov_mat_flicker = var_cov_powerlaw_cpp(sigma2 = theta_t[2], kappa = -1, n = n)
var_cov_mat_epsilon_wn_fl_rw = var_cov_mat_rw+var_cov_mat_wn+var_cov_mat_flicker

# wn pl rw
# wn + pl + rw
theta_t = transform_parameters_in_their_space(model = "wn + pl + rw", theta = fit_2_gmwmx_wn_pl_rw$par)
vec_autocov_pl <- powerlaw_autocovariance(kappa = theta_t[2], sigma2 = theta_t[3], n = n)
vec_autocov_wn = vector(mode = "numeric", length = n)
vec_autocov_wn[1] = theta_t[1]
vec_autocov_wn_pl = vec_autocov_pl + vec_autocov_wn
var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = theta_t[4])
var_cov_mat_epsilon_wn_pl_rw = var_cov_mat_rw + toeplitz(as.vector(vec_autocov_wn_pl))
  
# wn matern rw
theta_t = transform_parameters_in_their_space(model = "wn + matern + rw", theta = fit_2_gmwmx_wn_matern_rw$par)
vec_autocov_matern = matern_autocovariance(theta = c(theta_t[2], theta_t[3], theta_t[4]), n = n)
vec_autocov_wn = vector(mode = "numeric", length = n)
vec_autocov_wn[1] = theta_t[1]
vec_autocov_wn_matern = vec_autocov_matern + vec_autocov_wn
var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = theta_t[5])
var_cov_mat_epsilon_wn_matern_rw = var_cov_mat_rw +  toeplitz(as.vector(vec_autocov_wn_matern))




# ------------------------------------------------------- 



# theta_t = transform_parameters_in_their_space(model = "wn + matern", theta = fit_2_gmwmx_wn_matern$par)
vec_autocov_matern = matern_autocovariance(theta = c(gamma[2], gamma[3], gamma[4]), n = n)
vec_autocov_wn = vector(mode = "numeric", length = n)
vec_autocov_wn[1] = gamma[1]
vec_autocov_epsilon = vec_autocov_matern + vec_autocov_wn
var_cov_mat_epsilon_wn_matern = toeplitz(as.vector(vec_autocov_epsilon))







var_cov_mat_rw = get_sigma_mat_rw(n = n, gamma2 = 5.5e-11)
var_cov_mat_epsilon_wn_matern_rw = var_cov_mat_epsilon_wn_matern+var_cov_mat_rw


# pstar_hat^(-2) * inv_XtX %*% t(X) %*% ((var_cov_omega + pstar_hat^2) * var_cov_mat_epsilon_wn_fl) %*% X %*% inv_XtX


vec_autocov_omega <- create_vec_theo_autocov_omega_cpp(p1 = vartheta[1], p2 = vartheta[2], n)
var_cov_omega = toeplitz(as.vector(vec_autocov_omega))
pastar= vartheta[2]/(vartheta[1]+vartheta[2])




mat1 = pastar^(-2) * inv_XtX %*% t(X) %*% ((var_cov_omega + pastar^2) *var_cov_mat_epsilon_wn_matern ) %*% X %*% inv_XtX
mat2 = pastar^(-2) * inv_XtX %*% t(X) %*% ((var_cov_omega + pastar^2) *var_cov_mat_epsilon_wn_matern_rw ) %*% X %*% inv_XtX

diag(mat1)[2]
diag(mat2)[2]
# get_sigma_mat_rw(n = 5, gamma2 = 1)







# --------------------------- simu

library(simts)
mymod = WN(gamma[1]) + MAT(sigma2 = gamma[2], lambda = gamma[3], alpha = gamma[4] ) + RW(gamma2 = 5.5e-11)
eps = gen_gts(n = n, model = mymod)
plot(wvar(eps))
y = X %*% beta + eps


objective_function_w_missing <- function(theta, wv_obj, n, omega = NULL, stochastic_model) {
  
  # transform parameters depending on the stochastic model considered
  theta_t = transform_parameters_in_their_space(model = stochastic_model, theta = theta )
  
  # compute vector of average of the the entries of the diagonal and super diagonals of the variance covariance matrix of epsilon, the reisudals
  vec_mean_autocov = get_vector_of_average_autocovariance(model = stochastic_model, theta_t = theta_t, n = n)
  
  theo_wv <- autocovariance_to_wv(vec_mean_autocov, tau = wv_obj$scales)

  # get empirical wavelet variance
  nu_hat <- wv_obj$variance
  if (is.null(omega)) {
    omega <- diag(1 / (wv_obj$ci_low - wv_obj$ci_high)^2)
  }
  
  difference <- nu_hat - theo_wv
  objective <- t(difference) %*% omega %*% difference
  return(objective)
}

beta_hat = solve(t(X) %*% X) %*% t(X)%*%y
eps_hat = y-X%*%beta_hat
wv_eps_hat = wvar(eps_hat)
res = optim(fn=objective_function_w_missing, 
      par = transform_from_parameter_space_to_real(theta_t = c(gamma, 5.5e-11), model="wn + matern + rw"),
      wv_obj= wv_eps_hat, n=n,  stochastic_model = "wn + matern + rw", control = c(maxit=1000))

res



# check implied th wv
get_implied_theo_wv = function(model, theta, n, wv_obj ){
  
  # model = "wn + fl"
  # theta = fit_1_gmwmx_wn_fl$par
  # quantities_D = quantities_D
  # no_missing = no_missing
  
  
  # transform parameters depending on the stochastic model considered
  theta_t = transform_parameters_in_their_space(model = model, theta = theta )
  
  # compute vector of average of the the entries of the diagonal and super diagonals of the variance covariance matrix of epsilon, the reisudals
  vec_mean_autocov = get_vector_of_average_autocovariance(model = model, theta_t = theta_t, n = n)

  theo_wv <- autocovariance_to_wv(vec_mean_autocov, tau = wv_obj$scales)
  return(theo_wv)
}

theta_hat_in_space = transform_parameters_in_their_space(model = "wn + matern + rw", theta = res$par)
wv_implied  = get_implied_theo_wv(model="wn + matern + rw", theta = theta_hat_in_space,n = n, wv_obj = wv_eps_hat)
A = get_sigma_mat_rw(n = 5,gamma2 = 1 )
A1 = A[1:4, 1:4]
A2 = A[2:5, 2:5]

A2
A3 = A[2:5, 1:4]
A4 = A[1:4, 2:5]

A1 +A2 -A3 - A4


#------------------------------------




# Compute variance covariance of beta hat for each stochastic model
# variance covariance of missingness process
var_cov_omega = toeplitz(as.vector(vec_autocov_omega))


# wn flicker
var_cov_beta_hat_wn_fl <- pstar_hat^(-2) * inv_XtX %*% t(X) %*% ((var_cov_omega + pstar_hat^2) * var_cov_mat_epsilon_wn_fl) %*% X %*% inv_XtX

# wn powerlaw
var_cov_beta_hat_wn_pl <- pstar_hat^(-2) * inv_XtX %*% t(X) %*% ((var_cov_omega + pstar_hat^2) * var_cov_mat_epsilon_wn_pl) %*% X %*% inv_XtX

# wn matern
var_cov_beta_hat_wn_matern <- pstar_hat^(-2) * inv_XtX %*% t(X) %*% ((var_cov_omega + pstar_hat^2) * var_cov_mat_epsilon_wn_matern) %*% X %*% inv_XtX

# wn flicker rw
var_cov_beta_hat_wn_fl_rw <- pstar_hat^(-2) * inv_XtX %*% t(X) %*% ((var_cov_omega + pstar_hat^2) * var_cov_mat_epsilon_wn_fl_rw) %*% X %*% inv_XtX

# wn powerlaw rw
var_cov_beta_hat_wn_pl_rw <- pstar_hat^(-2) * inv_XtX %*% t(X) %*% ((var_cov_omega + pstar_hat^2) * var_cov_mat_epsilon_wn_pl_rw) %*% X %*% inv_XtX

# wn matern rw
var_cov_beta_hat_wn_matern_rw <- pstar_hat^(-2) * inv_XtX %*% t(X) %*% ((var_cov_omega + pstar_hat^2) * var_cov_mat_epsilon_wn_matern_rw) %*% X %*% inv_XtX


gc()

# extract std beta hat velocity for each stochastic model and compute if is inside
std_beta_hat_trend_wn_fl <- sqrt(diag(var_cov_beta_hat_wn_fl)[2])
std_beta_hat_trend_wn_pl <- sqrt(diag(var_cov_beta_hat_wn_pl)[2])
std_beta_hat_trend_wn_matern <- sqrt(diag(var_cov_beta_hat_wn_matern)[2])
std_beta_hat_trend_wn_fl_rw <- sqrt(diag(var_cov_beta_hat_wn_fl_rw)[2])
std_beta_hat_trend_wn_pl_rw <- sqrt(diag(var_cov_beta_hat_wn_pl_rw)[2])
std_beta_hat_trend_wn_matern_rw <- sqrt(diag(var_cov_beta_hat_wn_matern_rw)[2])

# # compute if beta is inside at a 95% level
# alpha=.05
# z_val = qnorm(1-alpha/2)
# 
# inside_ci_95_beta_trend_wn_matern = dplyr::between(x = beta[2], 
#                left = beta_hat[2] - z_val * std_beta_hat_trend_wn_matern,
#                right = beta_hat[2] + z_val * std_beta_hat_trend_wn_matern) 
# 
# inside_ci_95_beta_trend_wn_pl = dplyr::between(x = beta[2], 
#                                                    left = beta_hat[2] - z_val * std_beta_hat_trend_wn_pl,
#                                                    right = beta_hat[2] + z_val * std_beta_hat_trend_wn_pl) 
# 
# inside_ci_95_beta_trend_wn_fl = dplyr::between(x = beta[2], 
#                                                left = beta_hat[2] - z_val * std_beta_hat_trend_wn_fl,
#                                                right = beta_hat[2] + z_val * std_beta_hat_trend_wn_fl) 
# 
# inside_ci_95_beta_trend_wn_matern_rw = dplyr::between(x = beta[2], 
#                                                    left = beta_hat[2] - z_val * std_beta_hat_trend_wn_matern_rw,
#                                                    right = beta_hat[2] + z_val * std_beta_hat_trend_wn_matern_rw) 
# 
# inside_ci_95_beta_trend_wn_pl_rw = dplyr::between(x = beta[2], 
#                                                left = beta_hat[2] - z_val * std_beta_hat_trend_wn_pl_rw,
#                                                right = beta_hat[2] + z_val * std_beta_hat_trend_wn_pl_rw) 
# 
# inside_ci_95_beta_trend_wn_fl_rw = dplyr::between(x = beta[2], 
#                                                left = beta_hat[2] - z_val * std_beta_hat_trend_wn_fl_rw,
#                                                right = beta_hat[2] + z_val * std_beta_hat_trend_wn_fl_rw) 

end_time_gmwmx <- Sys.time()

# get time gmwmx 1
time_gmwmx <- as.numeric(difftime(end_time_gmwmx, start_time_gmwmx, units = "secs"))




# -----------------------save std at selected model


if(selected_model == 1){
  std_beta_hat_trend_at_selected_model_gmwmx_criterion = std_beta_hat_trend_wn_fl
}else if(selected_model == 2){
  std_beta_hat_trend_at_selected_model_gmwmx_criterion = std_beta_hat_trend_wn_pl
}else if(selected_model == 3){
  std_beta_hat_trend_at_selected_model_gmwmx_criterion = std_beta_hat_trend_wn_matern
}else if(selected_model == 4){
  std_beta_hat_trend_at_selected_model_gmwmx_criterion = std_beta_hat_trend_wn_fl_rw
}else if(selected_model == 5){
  std_beta_hat_trend_at_selected_model_gmwmx_criterion = std_beta_hat_trend_wn_pl_rw
}else if(selected_model == 6){
  std_beta_hat_trend_at_selected_model_gmwmx_criterion = std_beta_hat_trend_wn_matern_rw
}






# ------------------------------------------------------ Hector

# create temporary folders which change for each simu
working_folder <- paste0("~/tmp/RtmpTsQ1Cj/bSDjS97oEuxnNRIB", "_" , id_slurm)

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
file_name_data <- paste0("simu_coverage_wn_matern_", id_slurm, ".mom")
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

# # copy control file in temporary directory
system(paste0("cp  emulation_study_wn_matern_coverage/ctl_file_data_wn_fl.ctl ", working_folder))

# on local machine copy control file in temporary directory
# system(paste0("cp  R/case_study_extended/ctl_file_data_wn_fl.ctl ", working_folder))
# 
cmd <- sprintf(
  "cd %s ; %s '%s'",
  working_folder,
  "~/hector/bin/estimatetrend",
  "ctl_file_data_wn_fl.ctl"
)
# 
# 
# on local machine
# cmd = sprintf("cd %s ; %s '%s'", working_folder, "estimatetrend", "ctl_file_data_wn_fl.ctl")
# 
# # time
start_time_hector_wn_fl <- Sys.time()
out_wn_fl <- system(cmd, intern = TRUE)
# time
end_time_hector_wn_fl <- Sys.time()

cat(paste0("Completed MLE wn + fl", "\n"))

json_wn_fl <- rjson::fromJSON(file = paste(working_folder, "estimatetrend.json",
                                           sep =
                                             "/"
))

time_hector_wn_fl <-difftime(end_time_hector_wn_fl, start_time_hector_wn_fl, units = "secs")

# # extract AIC and BIC
AIC_mle_wn_fl = json_wn_fl$AIC


# -------------------------- WN + PL with MLE
# # copy control file in temporary directory
system(paste0("cp  emulation_study_wn_matern_coverage/ctl_file_data_wn_pl.ctl ", working_folder))

# on local machine copy control file in temporary directory
# system(paste0("cp  R/case_study_extended/ctl_file_data_wn_pl.ctl ", working_folder))
# 
cmd <- sprintf(
  "cd %s ; %s '%s'",
  working_folder,
  "~/hector/bin/estimatetrend",
  "ctl_file_data_wn_pl.ctl"
)
# 
# 
# on local machine
# cmd = sprintf("cd %s ; %s '%s'", working_folder, "estimatetrend", "ctl_file_data_wn_pl.ctl")
# 
# # time
start_time_hector_wn_pl <- Sys.time()
out_wn_pl <- system(cmd, intern = TRUE)
# time
end_time_hector_wn_pl <- Sys.time()
cat(paste0("Completed MLE wn + pl", "\n"))


json_wn_pl <- rjson::fromJSON(file = paste(working_folder, "estimatetrend.json",
                                           sep =
                                             "/"
))

time_hector_wn_pl <-difftime(end_time_hector_wn_pl, start_time_hector_wn_pl, units = "secs")

# # extract AIC and BIC
AIC_mle_wn_pl = json_wn_pl$AIC




# -------------------------- WN + MATERN with MLE
# # copy control file in temporary directory
system(paste0("cp  emulation_study_wn_matern_coverage/ctl_file_data_wn_matern.ctl ", working_folder))

# on local machine copy control file in temporary directory
# system(paste0("cp  R/case_study_extended/ctl_file_data_wn_matern.ctl ", working_folder))
# 
cmd <- sprintf(
  "cd %s ; %s '%s'",
  working_folder,
  "~/hector/bin/estimatetrend",
  "ctl_file_data_wn_matern.ctl"
)
# 
# 
# on local machine
# cmd = sprintf("cd %s ; %s '%s'", working_folder, "estimatetrend", "ctl_file_data_wn_matern.ctl")
# 
# # time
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


# ------------- MLE WN + FL + RW


# # copy control file in temporary directory
system(paste0("cp  emulation_study_wn_matern_coverage/ctl_file_data_wn_fl_rw.ctl ", working_folder))

# on local machine copy control file in temporary directory
# system(paste0("cp  R/case_study_extended/ctl_file_data_wn_fl_rw.ctl ", working_folder))
# 
cmd <- sprintf(
  "cd %s ; %s '%s'",
  working_folder,
  "~/hector/bin/estimatetrend",
  "ctl_file_data_wn_fl_rw.ctl"
)
# 
# 
# on local machine
# cmd = sprintf("cd %s ; %s '%s'", working_folder, "estimatetrend", "ctl_file_data_wn_fl_rw.ctl")
# 
# # time
start_time_hector_wn_fl_rw <- Sys.time()
out_wn_fl_rw <- system(cmd, intern = TRUE)
# time
end_time_hector_wn_fl_rw <- Sys.time()
cat(paste0("Completed MLE wn + fl + rw", "\n"))

json_wn_fl_rw <- rjson::fromJSON(file = paste(working_folder, "estimatetrend.json",
                                              sep =
                                                "/"
))
# 
time_hector_wn_fl_rw <-difftime(end_time_hector_wn_fl_rw, start_time_hector_wn_fl_rw, units = "secs")

# # extract AIC and BIC
AIC_mle_wn_fl_rw = json_wn_fl_rw$AIC

# ------------------------ MLE WN + PL + RW


# # copy control file in temporary directory
system(paste0("cp  emulation_study_wn_matern_coverage/ctl_file_data_wn_pl_rw.ctl ", working_folder))

# on local machine copy control file in temporary directory
# system(paste0("cp  R/case_study_extended/ctl_file_data_wn_pl_rw.ctl ", working_folder))
# 
cmd <- sprintf(
  "cd %s ; %s '%s'",
  working_folder,
  "~/hector/bin/estimatetrend",
  "ctl_file_data_wn_pl_rw.ctl"
)
# 
# 
# on local machine
# cmd = sprintf("cd %s ; %s '%s'", working_folder, "estimatetrend", "ctl_file_data_wn_pl_rw.ctl")
# 
# # time
start_time_hector_wn_pl_rw <- Sys.time()
out_wn_pl_rw <- system(cmd, intern = TRUE)
# time
end_time_hector_wn_pl_rw <- Sys.time()
cat(paste0("Completed MLE wn + pl + rw", "\n"))

json_wn_pl_rw <- rjson::fromJSON(file = paste(working_folder, "estimatetrend.json",
                                              sep =
                                                "/"
))
# 
time_hector_wn_pl_rw <-difftime(end_time_hector_wn_pl_rw, start_time_hector_wn_pl_rw, units = "secs")

# # extract AIC and BIC
AIC_mle_wn_pl_rw = json_wn_pl_rw$AIC

# ------------------------ MLE WN + MATERN + RW

# # copy control file in temporary directory
system(paste0("cp  emulation_study_wn_matern_coverage/ctl_file_data_wn_matern_rw.ctl ", working_folder))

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

json_wn_matern_rw <- rjson::fromJSON(file = paste(working_folder, "estimatetrend.json",
                                                  sep =
                                                    "/"
))
# 
time_hector_wn_matern_rw <-difftime(end_time_hector_wn_matern_rw, start_time_hector_wn_matern_rw, units = "secs")
cat(paste0("Completed MLE wn + matern + rw", "\n"))




# # extract AIC and BIC
AIC_mle_wn_matern_rw = json_wn_matern_rw$AIC


# --------------------- Find model with lowest AIC and store estimated trend, std, selected model, and estimated parameters of the model

vec_aic_values = c(AIC_mle_wn_fl, AIC_mle_wn_pl, AIC_mle_wn_matern, 
                   AIC_mle_wn_fl_rw, AIC_mle_wn_pl_rw, AIC_mle_wn_matern_rw)

selected_model_aic = which.min(vec_aic_values)





if(selected_model_aic == 1){
  beta_hat_trend_at_selected_model_aic = json_wn_fl[["trend"]] / 365.25
  std_beta_hat_trend_at_selected_model_aic = json_wn_fl[["trend_sigma"]] / 365.25
  
}else if(selected_model_aic == 2){
  beta_hat_trend_at_selected_model_aic = json_wn_pl[["trend"]] / 365.25
  std_beta_hat_trend_at_selected_model_aic = json_wn_pl[["trend_sigma"]] / 365.25
  
}else if(selected_model_aic == 3){
  beta_hat_trend_at_selected_model_aic = json_wn_matern[["trend"]] / 365.25
  std_beta_hat_trend_at_selected_model_aic = json_wn_matern[["trend_sigma"]] / 365.25
  
}else if(selected_model_aic == 4){

  beta_hat_trend_at_selected_model_aic = json_wn_fl_rw[["trend"]] / 365.25
  std_beta_hat_trend_at_selected_model_aic = json_wn_fl_rw[["trend_sigma"]] / 365.25  
  
}else if(selected_model_aic == 5){

  beta_hat_trend_at_selected_model_aic = json_wn_pl_rw[["trend"]] / 365.25
  std_beta_hat_trend_at_selected_model_aic = json_wn_pl_rw[["trend_sigma"]] / 365.25  
  
  
}else if(selected_model_aic == 6){
  
  
  beta_hat_trend_at_selected_model_aic = json_wn_matern_rw[["trend"]] / 365.25
  std_beta_hat_trend_at_selected_model_aic = json_wn_matern_rw[["trend_sigma"]] / 365.25  
  
}


# save
# low bias model
# selected model for both methods
# estimated parameters for all models for both methods
# std deviation for all models for all parameters 
# time

df_to_save = data.frame(matrix(NA, nrow = 1, ncol=141))
colnames(df_to_save) = c("id_slurm",
                         "n_without_missing_value", 
                         "n_with_missing_value", 
                         
                         paste0("beta_", 1:8),
                         "p_1", "p_2",
                         
                         "sigma_2_wn","sigma_2_matern","lambda_matern", "alpha_matern",
                         
                         paste0("beta_hat_gmwmx_", 1:8),
                         "gmwmx_std_beta_hat_trend_wn_fl",
                         "gmwmx_std_beta_hat_trend_wn_pl",
                         "gmwmx_std_beta_hat_trend_wn_matern",
                         
                         "gmwmx_std_beta_hat_trend_wn_fl_rw",
                         "gmwmx_std_beta_hat_trend_wn_pl_rw",
                         "gmwmx_std_beta_hat_trend_wn_matern_rw",
                         
                         "std_beta_hat_trend_at_selected_model_gmwmx_criterion",
                         
                         "low_bias_model", "value_at_low_bias_model",
                         
                         "selected_model_gmwmx_criterion",
                         
                         
                         "mdl_wn_fl_sigma_2_wn","mdl_wn_fl_sigma_2_fl",
                         
                         "mdl_wn_pl_sigma_2_wn","mdl_wn_pl_kappa_pl","mdl_wn_pl_sigma_2_pl",
                         
                         "mdl_wn_matern_sigma_2_wn","mdl_wn_matern_sigma_2_matern","mdl_wn_matern_lambda_matern", "mdl_wn_matern_alpha_matern",
                         
                         "mdl_wn_fl_rw_sigma_2_wn","mdl_wn_fl_rw_sigma_2_fl","mdl_wn_fl_rw_sigma_2_rw",
                         
                         "mdl_wn_pl_rw_sigma_2_wn","mdl_wn_pl_rw_kappa_pl","mdl_wn_pl_rw_sigma_2_pl","mdl_wn_pl_rw_sigma_2_rw",
                         
                         "mdl_wn_matern_rw_sigma_2_wn","mdl_wn_matern_rw_sigma_2_matern","mdl_wn_matern_rw_lambda_matern", "mdl_wn_matern_rw_alpha_matern", "mdl_wn_matern_rw_sigma_2_rw", 
                         
                         "time_gmwmx",
                         
                         # for mle
                         
                         "selected_model_aic",
                         
                         paste0("beta_hat_mle_wn_fl_", 1:8),
                         paste0("beta_hat_mle_wn_pl_", 1:8),
                         paste0("beta_hat_mle_wn_matern_", 1:8),
                         paste0("beta_hat_mle_wn_fl_rw_", 1:8),
                         paste0("beta_hat_mle_wn_pl_rw_", 1:8),
                         paste0("beta_hat_mle_wn_matern_rw_", 1:8),
                         
                         "mle_std_beta_hat_trend_wn_fl",
                         "mle_std_beta_hat_trend_wn_pl",
                         "mle_std_beta_hat_trend_wn_matern",
                         
                         "mle_std_beta_hat_trend_wn_fl_rw",
                         "mle_std_beta_hat_trend_wn_pl_rw",
                         "mle_std_beta_hat_trend_wn_matern_rw",
                         
                         
                         "beta_hat_trend_at_selected_model_aic",
                         "std_beta_hat_trend_at_selected_model_aic",
                         
                         
                         "mdl_wn_fl_sigma_2_wn_mle","mdl_wn_fl_sigma_2_fl_mle",
                         
                         "mdl_wn_pl_sigma_2_wn_mle","mdl_wn_pl_kappa_pl_mle","mdl_wn_pl_sigma_2_pl_mle",
                         
                         "mdl_wn_matern_sigma_2_wn_mle","mdl_wn_matern_sigma_2_matern_mle","mdl_wn_matern_lambda_matern_mle", "mdl_wn_matern_alpha_matern_mle",
                         
                         "mdl_wn_fl_rw_sigma_2_wn_mle","mdl_wn_fl_rw_sigma_2_fl_mle","mdl_wn_fl_rw_sigma_2_rw_mle",
                         
                         "mdl_wn_pl_rw_sigma_2_wn_mle","mdl_wn_pl_rw_kappa_pl_mle","mdl_wn_pl_rw_sigma_2_pl_mle","mdl_wn_pl_rw_sigma_2_rw_mle",
                         
                         "mdl_wn_matern_rw_sigma_2_wn_mle","mdl_wn_matern_rw_sigma_2_matern_mle","mdl_wn_matern_rw_lambda_matern_mle", "mdl_wn_matern_rw_alpha_matern_mle", "mdl_wn_matern_rw_sigma_2_rw_mle",
                         
                         "time_mle_wn_fl",
                         "time_mle_wn_pl",
                         "time_mle_wn_matern",
                         "time_mle_wn_fl_rw",
                         "time_mle_wn_pl_rw",
                         "time_mle_wn_matern_rw"
                         
                         
)

# fill the dataset with all relevant information

# gmwmx
df_to_save[1, "id_slurm"] = id_slurm
df_to_save[1, "n_without_missing_value"] = length(seq(start_date, end_date))
df_to_save[1, "n_with_missing_value"] = length(y_sub)
df_to_save[1, "beta_1"]= beta[1]
df_to_save[1, "beta_2"]= beta[2]
df_to_save[1, "beta_3"]= beta[3]
df_to_save[1, "beta_4"]= beta[4]
df_to_save[1, "beta_5"]= beta[5]
df_to_save[1, "beta_6"]= beta[6]
df_to_save[1, "beta_7"]= beta[7]
df_to_save[1, "beta_8"]= beta[8]
df_to_save[1, "p_1"]= vartheta[1]
df_to_save[1, "p_2"]= vartheta[2]
df_to_save[1, "sigma_2_wn"]=  gamma[1]
df_to_save[1, "sigma_2_matern"]=  gamma[2]
df_to_save[1, "lambda_matern"]=  gamma[3]
df_to_save[1, "alpha_matern"]=  gamma[4]
df_to_save[1, "beta_hat_gmwmx_1"]= beta_hat[1]
df_to_save[1, "beta_hat_gmwmx_2"]= beta_hat[2]
df_to_save[1, "beta_hat_gmwmx_3"]= beta_hat[3]
df_to_save[1, "beta_hat_gmwmx_4"]= beta_hat[4]
df_to_save[1, "beta_hat_gmwmx_5"]= beta_hat[5]
df_to_save[1, "beta_hat_gmwmx_6"]= beta_hat[6]
df_to_save[1, "beta_hat_gmwmx_7"]= beta_hat[7]
df_to_save[1, "beta_hat_gmwmx_8"]= beta_hat[8]
df_to_save[1,"gmwmx_std_beta_hat_trend_wn_fl"] = std_beta_hat_trend_wn_fl
df_to_save[1,"gmwmx_std_beta_hat_trend_wn_pl"] = std_beta_hat_trend_wn_pl
df_to_save[1,"gmwmx_std_beta_hat_trend_wn_matern"] = std_beta_hat_trend_wn_matern
df_to_save[1,"gmwmx_std_beta_hat_trend_wn_fl_rw"] = std_beta_hat_trend_wn_fl_rw
df_to_save[1,"gmwmx_std_beta_hat_trend_wn_pl_rw"] = std_beta_hat_trend_wn_pl_rw
df_to_save[1,"gmwmx_std_beta_hat_trend_wn_matern_rw"] = std_beta_hat_trend_wn_matern_rw
df_to_save[1,"std_beta_hat_trend_at_selected_model_gmwmx_criterion"] = std_beta_hat_trend_at_selected_model_gmwmx_criterion
df_to_save[1,"low_bias_model"]  =  c("wn_fl", "wn_pl", "wn_matern", "wn_fl_rw", "wn_pl_rw", "wn_matern_rw")[id_low_bias_model]
df_to_save[1,"value_at_low_bias_model"]  = value_at_low_bias_model
df_to_save[1,"selected_model_gmwmx_criterion"]  = c("wn_fl", "wn_pl", "wn_matern", "wn_fl_rw", "wn_pl_rw", "wn_matern_rw")[selected_model]
df_to_save[1,c("mdl_wn_fl_sigma_2_wn","mdl_wn_fl_sigma_2_fl")] =  transform_parameters_in_their_space(model = "wn + fl", theta = fit_2_gmwmx_wn_fl$par)
df_to_save[1,c("mdl_wn_pl_sigma_2_wn","mdl_wn_pl_kappa_pl","mdl_wn_pl_sigma_2_pl")] =transform_parameters_in_their_space(model = "wn + pl", theta = fit_2_gmwmx_wn_pl$par)
df_to_save[1,c("mdl_wn_matern_sigma_2_wn","mdl_wn_matern_sigma_2_matern","mdl_wn_matern_lambda_matern", "mdl_wn_matern_alpha_matern")] =  transform_parameters_in_their_space(model = "wn + matern", theta = fit_2_gmwmx_wn_matern$par)
df_to_save[1,c("mdl_wn_fl_rw_sigma_2_wn","mdl_wn_fl_rw_sigma_2_fl","mdl_wn_fl_rw_sigma_2_rw")] =  transform_parameters_in_their_space(model = "wn + fl + rw", theta = fit_2_gmwmx_wn_fl_rw$par)
df_to_save[1,c("mdl_wn_pl_rw_sigma_2_wn","mdl_wn_pl_rw_kappa_pl","mdl_wn_pl_rw_sigma_2_pl","mdl_wn_pl_rw_sigma_2_rw")]  = transform_parameters_in_their_space(model = "wn + pl + rw", theta = fit_2_gmwmx_wn_pl_rw$par)
df_to_save[1,c("mdl_wn_matern_rw_sigma_2_wn","mdl_wn_matern_rw_sigma_2_matern","mdl_wn_matern_rw_lambda_matern", "mdl_wn_matern_rw_alpha_matern", "mdl_wn_matern_rw_sigma_2_rw")] = transform_parameters_in_their_space(model = "wn + matern + rw", theta = fit_2_gmwmx_wn_matern_rw$par)
df_to_save[1, "time_gmwmx"] = time_gmwmx



# now we store values for the MLE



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

# define function to extract beta from fit mle
extract_beta_from_fit_mle = function(out, json){
  # out = out_wn_fl
  # json= json_wn_fl
  bias_hat_raw = find_one_output(
    out,
    "bias\\s+:\\s+([+-]?\\d+\\.\\d+) \\+/- ([+-]?\\d+\\.\\d+)"
  )
  beta_hat_1 = as.numeric(bias_hat_raw[1, 2:3])[1]
  beta_hat_2 = json[["trend"]] / 365.25
  beta_hat_3 = json[["Sa_sin"]]
  beta_hat_4 = json[["Sa_cos"]]
  beta_hat_5 = json[["Ssa_sin"]]
  beta_hat_6 = json[["Ssa_cos"]]
  beta_hat_7 = json$jumps_sizes[1]
  beta_hat_8 = json$jumps_sizes[2]
  
  return(c(beta_hat_1,
           beta_hat_2,
           beta_hat_3,
           beta_hat_4,
           beta_hat_5,
           beta_hat_6,
           beta_hat_7,
           beta_hat_8))
}




df_to_save[1, "selected_model_aic"] = c("wn_fl", "wn_pl", "wn_matern", "wn_fl_rw", "wn_pl_rw", "wn_matern_rw")[selected_model_aic]
df_to_save[1, paste0("beta_hat_mle_wn_fl_", 1:8)] = extract_beta_from_fit_mle(out = out_wn_fl, json = json_wn_fl)
df_to_save[1, paste0("beta_hat_mle_wn_pl_", 1:8)] = extract_beta_from_fit_mle(out = out_wn_pl, json = json_wn_pl)
df_to_save[1, paste0("beta_hat_mle_wn_matern_", 1:8)] = extract_beta_from_fit_mle(out = out_wn_matern, json = json_wn_matern)
df_to_save[1, paste0("beta_hat_mle_wn_fl_rw_", 1:8)] = extract_beta_from_fit_mle(out = out_wn_fl_rw, json = json_wn_fl_rw)
df_to_save[1, paste0("beta_hat_mle_wn_pl_rw_", 1:8)] = extract_beta_from_fit_mle(out = out_wn_pl_rw, json = json_wn_pl_rw)
df_to_save[1, paste0("beta_hat_mle_wn_matern_rw_", 1:8)] = extract_beta_from_fit_mle(out = out_wn_matern_rw, json = json_wn_matern_rw)

df_to_save[1, "mle_std_beta_hat_trend_wn_fl"] =       json_wn_fl[["trend_sigma"]] / 365.25
df_to_save[1, "mle_std_beta_hat_trend_wn_pl"] =       json_wn_pl[["trend_sigma"]] / 365.25
df_to_save[1, "mle_std_beta_hat_trend_wn_matern"] =   json_wn_matern[["trend_sigma"]] / 365.25

df_to_save[1, "mle_std_beta_hat_trend_wn_fl_rw"] =       json_wn_fl_rw[["trend_sigma"]] / 365.25
df_to_save[1, "mle_std_beta_hat_trend_wn_pl_rw"] =       json_wn_pl_rw[["trend_sigma"]] / 365.25
df_to_save[1, "mle_std_beta_hat_trend_wn_matern_rw"] =    json_wn_matern_rw[["trend_sigma"]] / 365.25

df_to_save[1, "beta_hat_trend_at_selected_model_aic"] = beta_hat_trend_at_selected_model_aic
df_to_save[1, "std_beta_hat_trend_at_selected_model_aic"] = std_beta_hat_trend_at_selected_model_aic




df_to_save[1,"mdl_wn_fl_sigma_2_wn_mle"]  =  json_wn_fl$driving_noise^2 * json_wn_fl$NoiseModel$White$fraction
df_to_save[1,"mdl_wn_fl_sigma_2_fl_mle"]  = json_wn_fl$driving_noise^2 * json_wn_fl$NoiseModel$FlickerGGM$fraction

df_to_save[1, "mdl_wn_pl_sigma_2_wn_mle"] = json_wn_pl$driving_noise^2 * json_wn_pl$NoiseModel$White$fraction
df_to_save[1, "mdl_wn_pl_kappa_pl_mle"] =   json_wn_pl$NoiseModel$Powerlaw$d / (-1/2)
df_to_save[1, "mdl_wn_pl_sigma_2_pl_mle"] =  json_wn_pl$driving_noise^2 * json_wn_pl$NoiseModel$Powerlaw$fraction

df_to_save[1, "mdl_wn_matern_sigma_2_wn_mle"] = json_wn_matern$driving_noise^2 * json_wn_matern$NoiseModel$White$fraction
df_to_save[1, "mdl_wn_matern_sigma_2_matern_mle"] = json_wn_matern$driving_noise^2 * json_wn_matern$NoiseModel$Matern$fraction
df_to_save[1, "mdl_wn_matern_lambda_matern_mle"] = json_wn_matern$NoiseModel$Matern$lambda
df_to_save[1, "mdl_wn_matern_alpha_matern_mle"] = 2 * json_wn_matern$NoiseModel$Matern$d

df_to_save[1, "mdl_wn_fl_rw_sigma_2_wn_mle"] =     json_wn_fl_rw$driving_noise^2 * json_wn_fl_rw$NoiseModel$White$fraction
df_to_save[1, "mdl_wn_fl_rw_sigma_2_fl_mle"] = json_wn_fl_rw$driving_noise^2 * json_wn_fl_rw$NoiseModel$FlickerGGM$fraction
df_to_save[1, "mdl_wn_fl_rw_sigma_2_rw_mle"] = json_wn_fl_rw$driving_noise^2 * json_wn_fl_rw$NoiseModel$RandomWalkGGM$fraction


df_to_save[1, "mdl_wn_pl_rw_sigma_2_wn_mle"] = json_wn_pl_rw$driving_noise^2 * json_wn_pl_rw$NoiseModel$White$fraction
df_to_save[1, "mdl_wn_pl_rw_kappa_pl_mle"] = json_wn_pl_rw$NoiseModel$Powerlaw$d / (-1/2)
df_to_save[1, "mdl_wn_pl_rw_sigma_2_pl_mle"] = json_wn_pl_rw$driving_noise^2 * json_wn_pl_rw$NoiseModel$Powerlaw$fraction
df_to_save[1, "mdl_wn_pl_rw_sigma_2_rw_mle"] = json_wn_pl_rw$driving_noise^2 * json_wn_pl_rw$NoiseModel$RandomWalkGGM$fraction

df_to_save[1, "mdl_wn_matern_rw_sigma_2_wn_mle"] = json_wn_matern_rw$driving_noise^2 * json_wn_matern_rw$NoiseModel$White$fraction
df_to_save[1, "mdl_wn_matern_rw_sigma_2_matern_mle"] = json_wn_matern_rw$driving_noise^2 * json_wn_matern_rw$NoiseModel$Matern$fraction
df_to_save[1, "mdl_wn_matern_rw_lambda_matern_mle"] = json_wn_matern_rw$NoiseModel$Matern$lambda
df_to_save[1, "mdl_wn_matern_rw_alpha_matern_mle"] =  2 * json_wn_matern_rw$NoiseModel$Matern$d
df_to_save[1, "mdl_wn_matern_rw_sigma_2_rw_mle"] = json_wn_matern_rw$driving_noise^2 * json_wn_matern_rw$NoiseModel$RandomWalkGGM$fraction


df_to_save[1,"time_mle_wn_fl" ] = time_hector_wn_fl
df_to_save[1, "time_mle_wn_pl"] = time_hector_wn_pl
df_to_save[1, "time_mle_wn_matern"] = time_hector_wn_matern
df_to_save[1, "time_mle_wn_fl_rw"] = time_hector_wn_fl_rw
df_to_save[1, "time_mle_wn_pl_rw"] = time_hector_wn_pl_rw
df_to_save[1, "time_mle_wn_matern_rw"] = time_hector_wn_matern_rw


# on aimerait voir que ca explose pour le MLE


name_file = paste0("emulation_study_wn_matern_coverage/data_temp/", "df_to_save_",id_slurm, ".rda")
print(name_file)
save(df_to_save, file=name_file)



# remove generate .mom file
system(paste0("rm ", file_name_data))

# clean everything to not have problem with .RData
rm(list=ls()) 





