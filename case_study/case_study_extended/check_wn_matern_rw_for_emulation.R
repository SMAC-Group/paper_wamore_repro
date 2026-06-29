rm(list=ls())
load("R/case_study_extended/results/mat_result_simulation_2025-01-06_17-45-59.rda")


# check values of the rw when you have wn matern rw
boxplot(df_all_results$mdl_wn_matern_rw_sigma_2_rw, na.omit=T, outline = F)
range(na.omit(df_all_results$mdl_wn_matern_rw_sigma_2_rw))

# pkg
library(magrittr)
library(dplyr)

# create if same stochastic model
df_all_results$same_stochastic_model_gmwmx_aic = ifelse(df_all_results$selected_model_aic == df_all_results$selected_model, 1 , 0)
mean(df_all_results$same_stochastic_model_gmwmx_aic)

df_test = df_all_results %>% filter(n_without_missing_value < 6500) %>% filter(n_without_missing_value>6000)
mean(df_test$time_mle) /60 / 60

# filter same stochastic model selected
df_all_results_sub = df_all_results %>% filter(same_stochastic_model_gmwmx_aic ==1) %>%
  filter(selected_model == "wn_matern") %>% dplyr::select(
    -c(
      mdl_wn_fl_sigma_2_wn          ,      mdl_wn_fl_sigma_2_fl   ,            
       mdl_wn_pl_sigma_2_wn        ,        mdl_wn_pl_kappa_pl       ,          
       mdl_wn_pl_sigma_2_pl             ,          mdl_wn_fl_rw_sigma_2_wn    ,        
       mdl_wn_fl_rw_sigma_2_fl  ,           mdl_wn_fl_rw_sigma_2_rw    ,        
       mdl_wn_pl_rw_sigma_2_wn   ,          mdl_wn_pl_rw_kappa_pl    ,          
       mdl_wn_pl_rw_sigma_2_pl    ,         mdl_wn_pl_rw_sigma_2_rw    ,        
       mdl_wn_matern_rw_sigma_2_wn ,        mdl_wn_matern_rw_sigma_2_matern    ,
       mdl_wn_matern_rw_lambda_matern  ,    mdl_wn_matern_rw_alpha_matern     , 
       mdl_wn_matern_rw_sigma_2_rw,
      
      mdl_wn_fl_sigma_2_wn_mle   ,         mdl_wn_fl_sigma_2_fl_mle  ,         
       mdl_wn_pl_sigma_2_wn_mle    ,        mdl_wn_pl_kappa_pl_mle  ,           
       mdl_wn_pl_sigma_2_pl_mle    ,           mdl_wn_fl_rw_sigma_2_wn_mle,        
       mdl_wn_fl_rw_sigma_2_fl_mle  ,       mdl_wn_fl_rw_sigma_2_rw_mle   ,     
       mdl_wn_pl_rw_sigma_2_wn_mle    ,     mdl_wn_pl_rw_kappa_pl_mle    ,      
       mdl_wn_pl_rw_sigma_2_pl_mle  ,       mdl_wn_pl_rw_sigma_2_rw_mle  ,      
       mdl_wn_matern_rw_sigma_2_wn_mle  ,   mdl_wn_matern_rw_sigma_2_matern_mle,
       mdl_wn_matern_rw_lambda_matern_mle , mdl_wn_matern_rw_alpha_matern_mle  ,
       mdl_wn_matern_rw_sigma_2_rw_mle 
      

      
      
    )
  )

colnames(df_all_results_sub)

boxplot(df_all_results_sub$mdl_wn_matern_sigma_2_wn, df_all_results_sub$mdl_wn_matern_sigma_2_wn_mle, outline = F)
boxplot(df_all_results_sub$mdl_wn_matern_sigma_2_matern, df_all_results_sub$mdl_wn_matern_sigma_2_matern, outline = F)
boxplot(df_all_results_sub$mdl_wn_matern_alpha_matern, df_all_results_sub$mdl_wn_matern_alpha_matern_mle, outline = F)
boxplot(df_all_results_sub$mdl_wn_matern_lambda_matern, df_all_results_sub$mdl_wn_matern_lambda_matern_mle, outline = F)


# identify one station where we do have selected wn + matern and AIC select wn + matern + rw
df_all_results_sub = df_all_results %>% 
  filter(selected_model == "wn_matern_rw") %>%
  filter(selected_model_aic=="wn_matern_rw") 

# create proportion missing
df_all_results_sub$prop_missing = (df_all_results_sub$n_without_missing_value - df_all_results_sub$n_with_missing_value) / df_all_results_sub$n_without_missing_value
df_all_results_sub = df_all_results_sub %>%arrange(prop_missing)
head(df_all_results_sub)

# check boxplot prop missing
boxplot(df_all_results_sub$prop_missing)


# find a time serie that looks nice, less than 10 years, with less than 10 percent missing
boxplot(df_all_results_sub$n_with_missing_value)
df_selected_ts = df_all_results_sub 

# 
# let s try the first one, OHDR N

library(gmwmx2)
library(dplyr)
library(Rcpp)
library(RcppArmadillo)
library(unix)

# check to try to estimate this time series
sourceCpp("src/autocovariance_to_wv.cpp")
sourceCpp("src/flicker_2.cpp")
sourceCpp("src/powerlaw_autocovariance.cpp")
sourceCpp("src/get_cov_wv_recursive_cpp.cpp")
sourceCpp("src/get_cov_wv_non_stationary.cpp")
sourceCpp("src/fcts_for_missing.cpp") # estimate parameters of missing process
sourceCpp("src/i_minus_h_precompute.cpp") # take in account epsilon hat over epsilon
sourceCpp("src/matrix_sigma_rw.cpp") # random walk covariance matrix


# define function to make color transparent
make_transparent <- function(colors, alpha = 0.5) {
  # Ensure alpha is between 0 and 1
  if(alpha < 0 || alpha > 1) {
    stop("Alpha value must be between 0 and 1")
  }
  
  # Convert colors to RGB and add alpha
  transparent_colors <- sapply(colors, function(col) {
    rgb_val <- col2rgb(col) / 255
    rgb(rgb_val[1], rgb_val[2], rgb_val[3], alpha = alpha)
  })
  
  return(transparent_colors)
}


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
  sigma2_rw_init = gamma_init_wn_matern[1]/10000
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

station_name = "SOWR"
station_name = "FRTG"
station_name = "TN36"
station_name = "ENUM"

station_data = download_station_ngl(station_name = station_name)


# optional plot

plot(station_data$df_position$modified_julian_day, station_data$df_position$northings_fractional_portion)
plot(station_data$df_position$modified_julian_day, station_data$df_position$eastings_fractional_portion)
plot(station_data$df_position$modified_julian_day, station_data$df_position$vertical_fractional_portion)

# ------------------------------------ Start fitting GMWMX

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

# create design matrix
X <- create_X_matrix(
  all_mjd_index = all_mjd_index,
  jumps = jumps,
  n_seasonal = 2,
  vec_earthquakes_index_mjd = vec_earthquakes_index_mjd,
  vec_earthquakes_relaxation_time = NULL
)

# dim(X)

# obtain X_sub
id_X_sub <- which(rownames(X) %in% station_data$df_position$modified_julian_day)
X_sub <- X[id_X_sub, ]



  
component_id=3
  
component = c("N", "E", "V")[component_id]
component
  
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
beta_hat <- .lm.fit(y = y, x = X_sub)$coefficients
  
# check for inverse
  
  
# obtain residuals
  # # obtain observed residuals
eps_hat_sub <- y - X_sub %*% beta_hat
  
# create vector that contains either estimated residual or 0 if data point is not observed
eps_hat_filled <- vector(mode = "numeric", length = length(all_mjd_index))
n = length(eps_hat_filled)
n

# fill in observed residuals when we observe data
eps_hat_filled[id_X_sub] <- eps_hat_sub
  
# compute empirical wv variance on the "filled" vector of residuals
wv_emp_eps_hat_filled <- wv::wvar(eps_hat_filled)
  
# plot
plot(wv_emp_eps_hat_filled)
  
# define vector of observed index
vec_omega <- as.numeric(all_mjd_index %in% station_data$df_position$modified_julian_day)

# estimate parameters missingness
p_hat <- estimate_p1_p2_mle_cpp(vec_omega)
  
# define pstar hat (expecation of missingness process)
pstar_hat <- p_hat[2] / (p_hat[1] + p_hat[2])
pstar_hat
  
  # get vec autocovariance theo omega
vec_autocov_omega <- create_vec_theo_autocov_omega_cpp(p1 = p_hat[1], p2 = p_hat[2], length(all_mjd_index))
  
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
D <- diag(length(all_mjd_index)) - H
  
# pre-compute quantities on D=(I-H), with H = X(X^TX)^{-1}X^T to later use in optimization function
quantities_D <- pre_compute_quantities_on_D_only_required_smarter_cpp(D, approx_type = "3")
  
# define missingness case
if (all(vec_omega == 1)) {
  no_missing <- TRUE
} else {
  no_missing <- FALSE
}
  
# here we will fit models WN + PL, WN + FL, WN + MATERN, WN +PL + RW, WN + FL + RW, WN + MATERN + RW
# we aim to find a low bias model to construct the omega matrix
  
# # -------------------- wn + matern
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
theo_wv_wn_matern = get_implied_theo_wv(model = "wn + matern", theta = fit_1_gmwmx_wn_matern$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
plot(wv_emp_eps_hat_filled)
lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_matern)

# get estimated stochastic parameter for that model
dput(transform_parameters_in_their_space(model = "wn + matern", theta = fit_1_gmwmx_wn_matern$par ))
  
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
                                    stochastic_model = "wn + matern + rw", 
                                    control = list(maxit = 1000))
theo_wv_wn_matern_rw = get_implied_theo_wv(model = "wn + matern + rw", theta = fit_1_gmwmx_wn_matern_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
plot(wv_emp_eps_hat_filled)
lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_matern_rw)

 


# wn powerlaw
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
theo_wv_wn_pl = get_implied_theo_wv(model = "wn + pl", theta = fit_1_gmwmx_wn_pl$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
plot(wv_emp_eps_hat_filled)
lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_pl)


# wn powerlaw rw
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
theo_wv_wn_pl_rw = get_implied_theo_wv(model = "wn + pl + rw", theta = fit_1_gmwmx_wn_pl_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
plot(wv_emp_eps_hat_filled)
lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_pl_rw)


# wn flicker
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
theo_wv_wn_fl = get_implied_theo_wv(model = "wn + fl", theta = fit_1_gmwmx_wn_fl$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
plot(wv_emp_eps_hat_filled)
lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_fl)

# wn flicker rw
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
theo_wv_wn_fl_rw = get_implied_theo_wv(model = "wn + fl + rw", theta = fit_1_gmwmx_wn_fl_rw$par,quantities_D = quantities_D, no_missing = no_missing, n = length(vec_omega), wv_obj = wv_emp_eps_hat_filled)
plot(wv_emp_eps_hat_filled)
lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_fl_rw)


# get vector of autocovaraince at true model
theta_t = transform_parameters_in_their_space(model = "wn + matern", theta = fit_1_gmwmx_wn_matern$par)
vec_autocov_matern = matern_autocovariance(theta = c(theta_t[2], theta_t[3], theta_t[4]), n = n)
vec_autocov_wn = vector(mode = "numeric", length = n)
vec_autocov_wn[1] = theta_t[1]
vec_autocov_epsilon = vec_autocov_matern + vec_autocov_wn
  
# construct matrix of variance covariance of wavelet variance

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

max_J = log2(tail(wv_emp_eps_hat_filled$scales, 1))
min_n_to_get_var_wv <- length(vec_omega) + sum_of_powers_of_2(1, max_J - 1) + 2 
autocov_eps_hat_times_omega_w_zeroes <- vector(mode = "numeric", length = min_n_to_get_var_wv)
autocov_eps_hat_times_omega_w_zeroes[1:(length(vec_omega))] <- autocov_eps_hat_times_omega

# get variance of wv based on this process
Sigma_wv <- get_theo_cov_matrix_wvar_cpp(n = length(vec_omega), autocov_vec_X = autocov_eps_hat_times_omega_w_zeroes)
inv_var_cov_nu_hat <- Matrix::solve(Sigma_wv)
 
# garbage collector
gc()
  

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
transform_parameters_in_their_space(model="wn + matern", theta = fit_2_gmwmx_wn_matern$par)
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

# transform_parameters_in_their_space(model = "wn + pl + rw", theta = fit_1_gmwmx_wn_pl_rw$par)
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
# lines(x=wv_emp_eps_hat_filled$scales, y = theo_wv_wn_matern_rw)

  
  
  # construct matrix of variance covariance of residuals based on selected model
  # compute the variance covariance matrix of the wavelet variance based on a low bias model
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
  
  # Compute variance covariance of beta hat
  if (no_missing) {
    var_cov_beta_hat <- inv_XtX %*% t(X) %*% var_cov_mat_epsilon %*% X %*% inv_XtX
  } else {
    var_cov_omega = toeplitz(as.vector(vec_autocov_omega))
    var_cov_beta_hat <- pstar_hat^(-2) * inv_XtX %*% t(X) %*% ((var_cov_omega + pstar_hat^2) * var_cov_mat_epsilon) %*% X %*% inv_XtX
  }
  
  # extract std beta hat velocity
  std_beta_hat_trend <- sqrt(diag(var_cov_beta_hat)[2])
  
  end_time_gmwmx <- Sys.time()
  
  # get time gmwmx 1
  time_gmwmx <- as.numeric(difftime(end_time_gmwmx, start_time_gmwmx, units = "secs"))
  
  
  
  
  











