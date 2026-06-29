# -----------------
# Simu WN stationary powerlaw with different missingness
# -----------------

# clean ws
rm(list = ls())

# pkg
library(Rcpp)
library(RcppArmadillo)
library(simts)
library(wv)
library(gmwmx)
library(unix)
library(stringi)

# increase memory
rlimit_as(3.5e10) # 25G

# import cpp functions on cluster
Rcpp::sourceCpp("new_simu_gmwmx_wn_pl_w_missing/src/i_minus_h_precompute.cpp")
Rcpp::sourceCpp("new_simu_gmwmx_wn_pl_w_missing/src/fcts_for_missing.cpp")
Rcpp::sourceCpp("new_simu_gmwmx_wn_pl_w_missing/src/autocovariance_to_wv.cpp")
Rcpp::sourceCpp("new_simu_gmwmx_wn_pl_w_missing/src/get_cov_wv_recursive_cpp.cpp")
Rcpp::sourceCpp("new_simu_gmwmx_wn_pl_w_missing/src/powerlaw_autocovariance.cpp")

# for dev local
# Rcpp::sourceCpp("src/i_minus_h_precompute.cpp")
# Rcpp::sourceCpp("src/fcts_for_missing.cpp")
# Rcpp::sourceCpp("src/autocovariance_to_wv.cpp")
# Rcpp::sourceCpp("src/get_cov_wv_recursive_cpp.cpp")
# Rcpp::sourceCpp("src/powerlaw_autocovariance.cpp")
# 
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
missing_mechanism <- as.numeric(Sys.getenv("missing_mechanism"))


# for dev
# missing_mechanism <- .95

# pstar=.55
# p1 = .09
# (pstar*p1) / (1-pstar)


# we need a grid of missing parameters
# from 0% missing to 50% missing by jumps of 0.05


# now in new simu missing mechanism will represent the expectation of Z, the missingness process 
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







# previously considered


# if (missing_mechanism == 0) {
#   p1 <- 0
#   p2 <- .45
#   pstar <- p2 / (p1 + p2)
# } else if (missing_mechanism == 1) {
#   p1 <- .05
#   p2 <- .45
#   pstar <- p2 / (p1 + p2)
# } else if (missing_mechanism == 2) {
#   p1 <- .05
#   p2 <- .2
#   pstar <- p2 / (p1 + p2)
# } else if (missing_mechanism == 3) {
#   p1 <- .05
#   p2 <- .1166667
#   pstar <- p2 / (p1 + p2)
# } else if (missing_mechanism == 4) {
#   p1 <- .1
#   p2 <- .15
#   pstar <- p2 / (p1 + p2)
# } else if (missing_mechanism == 5) {
#   p1 <- .1
#   p2 <- .1
#   pstar <- p2 / (p1 + p2)
# }
# pstar

# define sample size
n <- as.numeric(Sys.getenv("n"))

# n <- 10 * 365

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

# stochastic parameter
kappa_pl = -0.75 # correspond to 1/2 * alpha used by bos 2008
sigma_2_pl = 2.25e-06
sigma_2_wn = 2e-07

# # plot wv matern
# plot_wv_wn_stationary_powerlaw <- function(sigma_2_wn, sigma_2_pl, kappa_pl, n) {
#   # n = 365 * 10
#   # theta = c(5, 25, .1 ,1.1)
#   # theta is sigma2 wn  sigma2 powerlaw, kappa pl
#   max_j <- floor(log2(n)) - 1
#   scales <- 2^(1:max_j)
#   autocov_wn <- vector(mode = "numeric", length = n)
#   autocov_wn[1] <- sigma_2_wn
#   autocov_powerlaw <- powerlaw_autocovariance(kappa = kappa_pl, sigma2 = sigma_2_pl, n)
#   wv_powerlaw <- autocovariance_to_wv(autocov_powerlaw, scales)
#   wv_wn <- autocovariance_to_wv(autocov_wn, scales)
#   wv_theo <- wv_wn + wv_powerlaw
#   # find limid
#   ylim= c(min(c(wv_powerlaw, wv_wn)), max(c(wv_powerlaw, wv_wn)))
#   plot(scales, wv_theo, log = "xy", type = "l", xaxt = "n",ylim=ylim, col = "darkorange")
#   axis(1, at = scales, labels = scales)
#   lines(scales, wv_powerlaw, col = "red")
#   lines(scales, wv_wn, col = "blue")
#   return(wv_theo)
# }
# 
# 
# # compute theoretical WV
# # check theo wv for test
# wv_theo = plot_wv_wn_stationary_powerlaw(sigma_2_wn = sigma_2_wn, sigma_2_pl = sigma_2_pl , kappa_pl = kappa_pl  ,n=n)
# 
# # little simu to verify
# B=1000
# J=floor(log2(n))-1
# mat_wv_eps = matrix(nrow = B, ncol=J)
# for(b in seq(B)){
#   model_wn_pl <- WN(sigma2 = sigma_2_wn) + PLP(sigma2 = sigma_2_pl, d = -kappa_pl/2)
#   set.seed(b + 1234)
#   eps <- simts::gen_gts(model = model_wn_pl, n = n)
#   mat_wv_eps[b, ] = wvar(eps)$variance
# }
# 
# for(i in seq_along(wv_theo)){
#   boxplot(mat_wv_eps[,i])
#   abline(h=wv_theo[i])
#   mtext(paste0("WV", " ", "scale", " ", i))
# }


# define gamma
gamma  =  c(sigma_2_wn, sigma_2_pl, kappa_pl)

# define logit transform
transfo_logit <- function(x) {
  (1 / (1 + exp(-x)))
}

# define inverse transfo logit
inv_transfo_logit <- function(x) {
  (log(x / (1 - x)))
}


# kappa needs to be between -1 and 1
transfo_logit_from_minus_1_to_1 <- function(x) {
  2*((1 / (1 + exp(-x))))-1
}


inv_transfo_logit_from_minus_1_to_1 <- function(y) {
  # -log((1-y)/(y+1))
  2 * atanh(y)
}

# inv_transfo_logit_from_minus_1_to_1(transfo_logit_from_minus_1_to_1(30))

# define gamma init
gamma_init =  c(log(sigma_2_wn), log(sigma_2_pl), inv_transfo_logit_from_minus_1_to_1(kappa_pl))

# create X matrix
X <- gmwmx::create_A_matrix(t_nogap = 1:n, n_seasonal = 2, jumps = NULL)

# get id
id_slurm <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))



# for dev
# id_slurm <- 1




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

# generate omega
set.seed(seed)
vec_omega <- generate_omega(n, p1 = p1, p2 = p2, seed = seed)
# mean(vec_omega)

# generate residuals
model_wn_pl <- WN(sigma2 = sigma_2_wn) + PLP(sigma2 = sigma_2_pl, d = -kappa_pl/2)
set.seed(seed)
eps <- simts::gen_gts(model = model_wn_pl, n = n)


# test = wvar(eps)
# plot_wv_wn_stationary_powerlaw(theta = gamma, n = n)
# lines(x = test$scales, y = test$variance)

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


# # define function for optimization
objective_function_wn_powerlaw_w_missing <- function(theta, wv_obj, n, quantities_D, approx_type, vec_autocov_omega, pstar_hat, no_missing = T, omega = NULL) {
  # theta is a vector of 3 sigma2 wn, sigma2 pl, kappa
  theta_t <- vector(mode = "numeric", length = 3)
  theta_t[1] <- exp(theta[1]) # sigma2 wn
  theta_t[2] <- exp(theta[2]) # sigma2 pl
  theta_t[3] <- transfo_logit_from_minus_1_to_1(theta[3])
  # autocov wn
  autocov_wn <- vector(mode = "numeric", length = n)
  autocov_wn[1] <- theta_t[1]
  autocov_powerlaw <- powerlaw_autocovariance(kappa = theta_t[3], sigma2 =   theta_t[2], n)
  autocov_wn_powerlaw = autocov_wn+autocov_powerlaw

  # approx with linear interpolation on errors
  vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
    mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
    mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
    sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
    vec_autocov = autocov_wn_powerlaw, approx_type = approx_type
  )
  if (!no_missing) {
    vec_mean_per_diag_w_missing <- vec_mean_autocov_eps_hat * (vec_autocov_omega + pstar_hat^2)
    theo_wv <- autocovariance_to_wv(vec_mean_per_diag_w_missing, tau = wv_obj$scales)
  } else {
    theo_wv <- autocovariance_to_wv(vec_mean_autocov_eps_hat, tau = wv_obj$scales)
  }
  nu_hat <- wv_obj$variance
  if (is.null(omega)) {
    omega <- diag(1 / (wv_obj$ci_low - wv_obj$ci_high)^2)
  }
  difference <- nu_hat - theo_wv
  objective <- t(difference) %*% omega %*% difference
  return(objective)
}

# start time gmwmx
start_time_gmwmx <- Sys.time()

# estimate beta hat only on the observed data
beta_hat <- .lm.fit(y = y_sub, x = X_sub)$coefficients

# obtain residuals
eps_hat_sub <- y_sub - X_sub %*% beta_hat

# fill in residuals vector (filled is with zero at the NA position)
eps_hat_filled <- vector(mode = "numeric", length = n)
eps_hat_filled[id_observed] <- eps_hat_sub

# obtain empirical wv variance on the "filled" vector
wv_emp_eps_hat_filled <- wv::wvar(eps_hat_filled)

# estimate parameters of the Markov process using the MLE
p_hat <- estimate_p1_p2_mle_cpp(vec_omega)
pstar_hat <- p_hat[2] / (p_hat[1] + p_hat[2])

# define missingness case
if (missing_mechanism == 1) {
  no_missing <- T
} else {
  no_missing <- F
}

if(!no_missing){
  # # get vec autocovariance theo omega
  vec_autocov_omega <- create_vec_theo_autocov_omega_cpp(p1 = p_hat[1], p2 = p_hat[2], n)
}


# compute D
H <- X %*% solve(t(X) %*% X) %*% t(X)
D <- diag(n) - H

# precompute quantitiy on D
quantities_D <- pre_compute_quantities_on_D_only_required_smarter_cpp(D, approx_type = "3")

# fit gmwm on this empirical wv
res_gmwmx_1 <- optim(
  par = gamma_init,
  fn = objective_function_wn_powerlaw_w_missing,
  wv_obj = wv_emp_eps_hat_filled,
  n = n,
  quantities_D = quantities_D,
  approx_type = "3",
  vec_autocov_omega = vec_autocov_omega,
  pstar_hat = pstar_hat,
  no_missing = no_missing
)

gamma_hat_first_gmwmx <- c(
  exp(res_gmwmx_1$par[1]),
  exp(res_gmwmx_1$par[2]),
  transfo_logit_from_minus_1_to_1(res_gmwmx_1$par[3])
)

# minimum n required for computing var of wv
# min_n_to_get_var_wv <- n + sum_of_powers_of_2(1, max_J - 1) + 2

# get autocov of stochastic process (true residuals)
# autocov_wn <- vector(mode = "numeric", length = n)
# autocov_wn[1] <- gamma_hat_first_gmwmx[1]
# autocov_powerlaw <- powerlaw_autocovariance(kappa = gamma_hat_first_gmwmx[3], sigma2 = gamma_hat_first_gmwmx[2], n)
# autocov_wn_powerlaw <- autocov_wn + autocov_powerlaw

# # get mean autocov of (I-H)Sigma
# vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
#   mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
#   mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
#   sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
#   vec_autocov = autocov_wn_powerlaw,
#   approx_type = "3"
# )

# get autocov of process times markov process
# if (!no_missing) {
#   autocov_wn_powerlaw_times_omega <- autocov_wn_powerlaw * (vec_autocov_omega + pstar_hat^2)
# } else {
#   autocov_wn_powerlaw_times_omega <- autocov_wn_powerlaw
# }

# fill in zero after this entry 8to compute autocovariance of wavelet coefficients of alls scales
# autocov of wave coef will be wrong for some entries but the one used will be correct
# tested and all good
# autocov_wn_powerlaw_times_omega_w_zeroes <- vector(mode = "numeric", length = min_n_to_get_var_wv)
# autocov_wn_powerlaw_times_omega_w_zeroes[1:n] <- autocov_wn_powerlaw_times_omega

# get variance of wv based on this process
# Sigma_wv <- get_theo_cov_matrix_wvar_cpp(n = n, autocov_vec_X = autocov_wn_powerlaw_times_omega_w_zeroes)
# omega_optimal <- Matrix::solve(Sigma_wv)

# re-estimate gamma with optimal omega
# fit gmwm on this empirical wv
# res_gmwmx_2 <- optim(
#   par = res_gmwmx_1$par,
#   fn = objective_function_wn_powerlaw_w_missing,
#   wv_obj = wv_emp_eps_hat_filled,
#   n = n,
#   quantities_D = quantities_D,
#   approx_type = "3",
#   vec_autocov_omega = vec_autocov_omega,
#   omega = omega_optimal,
#   pstar_hat = pstar_hat,
#   no_missing = no_missing
# )

# obtain first estimate of gamma hat
# gamma_hat_gmwmx_2 <- c(
#   exp(res_gmwmx_2$par[1]),
#   exp(res_gmwmx_2$par[2]),
#   transfo_logit_from_minus_1_to_1(res_gmwmx_2$par[3])
# )

# construct Sigma matrix
autocov_wn <- vector(mode = "numeric", length = n)
autocov_wn[1] <- gamma_hat_first_gmwmx[1]
autocov_powerlaw <- powerlaw_autocovariance(kappa = gamma_hat_first_gmwmx[3], sigma2 = gamma_hat_first_gmwmx[2], n)
autocov_wn_powerlaw <- autocov_wn + autocov_powerlaw
Sigma_mat <- toeplitz(as.vector(autocov_wn_powerlaw))

# compute variance covariance of beta hat (formula of Haotian)
if (no_missing) {
  Sigma_omega <- matrix(0, ncol = n, nrow = n)
  pstar_hat <- 1
} else {
  Sigma_omega <- toeplitz(as.vector(vec_autocov_omega))
}

XtX_inv <- Matrix::solve(t(X) %*% X)
Sigma_beta_hat <- pstar_hat^(-2) * XtX_inv %*% t(X) %*% ((Sigma_omega + pstar_hat^2) * Sigma_mat) %*% X %*% XtX_inv
std_beta_hat_gmwmx <- sqrt(diag(Sigma_beta_hat))

end_time_gmwmx <- Sys.time()

# get time gmwmx 1
time_gmwmx <- difftime(end_time_gmwmx, start_time_gmwmx, units = "secs")



# ---------------------------------------------
# HECTOR
# ---------------------------------------------


# # create temporary folders which change for each simu
working_folder <- paste0("~/tmp/new_simu_wn_pl","_", missing_mechanism, "_",n,"_", id_slurm)
# 
print(working_folder)
# 
# # #  create working folder
dir.create(working_folder,
           showWarnings = F,
           recursive = T
)


file_name_data <- paste0("new_simu_wn_pl","_" ,missing_mechanism, "_",n , "_", id_slurm, ".mom")
print(file_name_data)

# write .mom file
headers <- c(sprintf("# sampling period %.6f", 1))
headers


con <- file(file_name_data, "w")

# add sampling period on header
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


 # copy mom file to temporary directory
system(paste0("cp ", file_name_data, " ", working_folder, "/simu_i_data.mom"))

 # copy control file in temporary directory
system(paste0("cp  new_simu_gmwmx_wn_pl_w_missing/ctl_file_simu_i.ctl ", working_folder))

# # on local machine copy control file in temporary directory
# system(paste0("cp  R/simu_wn_pl_w_missing/ctl_file_simu_i.ctl ", working_folder))

cmd <- sprintf(
  "cd %s ; %s '%s'",
  working_folder,
  "~/hector/bin/estimatetrend",
  "ctl_file_simu_i.ctl"
)

 # on local machine
# cmd = sprintf("cd %s ; %s '%s'", working_folder, "estimatetrend", "ctl_file_simu_i.ctl")

# # time
start_time_hector <- Sys.time()
out <- system(cmd, intern = TRUE)

# # time
end_time_hector <- Sys.time()
# 
json <- rjson::fromJSON(file = paste(working_folder, "estimatetrend.json",
                                     sep =
                                       "/"
))

# # get time hector
time_hector <- difftime(end_time_hector, start_time_hector, units = "secs")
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
  out,
  "bias\\s+:\\s+([+-]?\\d+\\.\\d+) \\+/- ([+-]?\\d+\\.\\d+)"
)
# 
# extract all estimated param from hector
bias_mle <- as.numeric(bias_raw[1, 2:3])
beta_hat_hector <- c(
  bias_mle[1],
  json[["trend"]] / 365.25,
  json[["Sa_sin"]],
  json[["Sa_cos"]],
  json[["Ssa_sin"]],
  json[["Ssa_cos"]]
)
# 
# 
std_beta_hat_hector <- c(
  bias_mle[2],
  json[["trend_sigma"]] / 365.25, # hector gives the trend in unit/year
  json[["Sa_sin_sigma"]],
  json[["Sa_cos_sigma"]],
  json[["Ssa_sin_sigma"]], # if not enabled they are just null
  json[["Ssa_cos_sigma"]]
)
# 
gamma_hat_hector <- c(
  json$driving_noise^2 * json$NoiseModel$White$fraction,
  json$driving_noise^2 * json$NoiseModel$Powerlaw$fraction,
  json$NoiseModel$Powerlaw$d / (-.5)
)



# create df to save
# create matrix to save all parameters
vec_names = c( "n",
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
               "sigma_2_pl",
               "kappa_pl",
               "bias_gmwmx",
               "trend_gmwmx",
               "sin_annual_gmwmx",
               "cos_annual_gmwmx",
               "sin_semi_annual_gmwmx",
               "cos_semi_annual_gmwmx",
               
               "sigma_2_wn_gmwmx",
               "sigma_2_pl_gmwmx",
               "kappa_pl_gmwmx",
               "seed",
               "bias_mle",
               "trend_mle",
               "sin_annual_mle",
               "cos_annual_mle",
               "sin_semi_annual_mle",
               "cos_semi_annual_mle",


               "sigma_2_wn_mle",
               "sigma_2_pl_mle",
               "kappa_pl_mle",
               
               "std_bias_gmwmx",
               "std_trend_gmwmx",
               "std_sin_annual_gmwmx",
               "std_cos_annual_gmwmx",
               "std_sin_semi_annual_gmwmx",
               "std_cos_semi_annual_gmwmx",
          
               "std_bias_mle",
               "std_trend_mle",
               "std_sin_annual_mle",
               "std_cos_annual_mle",
               "std_sin_semi_annual_mle",
               "std_cos_semi_annual_mle",
               
               
               
               "time_gmwmx",
               "time_hector"
               
               
               
    
          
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
mat_result[1, "sigma_2_pl"] = sigma_2_pl
mat_result[1, "kappa_pl"] = kappa_pl
mat_result[1, "bias_gmwmx"] = beta_hat[1]
mat_result[1, "trend_gmwmx"] = beta_hat[2]
mat_result[1, "sin_annual_gmwmx"] = beta_hat[3]
mat_result[1, "cos_annual_gmwmx"] = beta_hat[4]
mat_result[1, "sin_semi_annual_gmwmx"] = beta_hat[5]
mat_result[1, "cos_semi_annual_gmwmx"] = beta_hat[6]

mat_result[1, "sigma_2_wn_gmwmx"] = gamma_hat_first_gmwmx[1]
mat_result[1, "sigma_2_pl_gmwmx"] = gamma_hat_first_gmwmx[2]
mat_result[1, "kappa_pl_gmwmx"] = gamma_hat_first_gmwmx[3]


mat_result[1, "bias_mle"] = beta_hat_hector[1]
mat_result[1, "trend_mle"] = beta_hat_hector[2]
mat_result[1, "sin_annual_mle"] = beta_hat_hector[3]
mat_result[1, "cos_annual_mle"] = beta_hat_hector[4]
mat_result[1, "sin_semi_annual_mle"] = beta_hat_hector[5]
mat_result[1, "cos_semi_annual_mle"] = beta_hat_hector[6]
# 
# 
mat_result[1, "sigma_2_wn_mle"] = gamma_hat_hector[1]
mat_result[1, "sigma_2_pl_mle"] = gamma_hat_hector[2]
mat_result[1, "kappa_pl_mle"] = gamma_hat_hector[3]

mat_result[1, "std_bias_gmwmx"] = std_beta_hat_gmwmx[1]
mat_result[1, "std_trend_gmwmx"] = std_beta_hat_gmwmx[2]
mat_result[1, "std_sin_annual_gmwmx"] = std_beta_hat_gmwmx[3]
mat_result[1, "std_cos_annual_gmwmx"] = std_beta_hat_gmwmx[4]
mat_result[1, "std_sin_semi_annual_gmwmx"] = std_beta_hat_gmwmx[5]
mat_result[1, "std_cos_semi_annual_gmwmx"] = std_beta_hat_gmwmx[6]


mat_result[1, "std_bias_mle"] = std_beta_hat_hector[1]
mat_result[1, "std_trend_mle"] = std_beta_hat_hector[2]
mat_result[1, "std_sin_annual_mle"] = std_beta_hat_hector[3]
mat_result[1, "std_cos_annual_mle"] = std_beta_hat_hector[4]
mat_result[1, "std_sin_semi_annual_mle"] = std_beta_hat_hector[5]
mat_result[1, "std_cos_semi_annual_mle"] = std_beta_hat_hector[6]



mat_result[1, "time_gmwmx"] = time_gmwmx
mat_result[1, "time_hector"] = time_hector



# create file to save
filename_to_save <- paste0("new_simu_gmwmx_wn_pl_w_missing/data_temp/vec_simu_i", "_", missing_mechanism, "_", n, "_", id_slurm, ".rda")
print(filename_to_save)
save(mat_result, file = filename_to_save)


# # remove generate .mom file
system(paste0("rm ", file_name_data))

# clean environement
rm(list = ls())

