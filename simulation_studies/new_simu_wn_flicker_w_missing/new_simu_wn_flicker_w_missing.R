# clean env
rm(list=ls())


# pkg
library(Rcpp)
library(RcppArmadillo)
library(wv)
library(simts)
library(unix)

# increase R max RAM
unix::rlimit_as(2.5e+10) # its in bytess

# CPP
# # local
# sourceCpp("src/autocovariance_to_wv.cpp")
# sourceCpp("src/i_minus_h_precompute.cpp")
# sourceCpp("src/fast_toeplitz.cpp")
# sourceCpp("src/fcts_for_missing.cpp")
# sourceCpp("src/flicker_2.cpp")

# on cluster
sourceCpp("new_simu_gmwmx_wn_fl_w_missing/src/autocovariance_to_wv.cpp")
sourceCpp("new_simu_gmwmx_wn_fl_w_missing/src/i_minus_h_precompute.cpp")
sourceCpp("new_simu_gmwmx_wn_fl_w_missing/src/fast_toeplitz.cpp")
sourceCpp("new_simu_gmwmx_wn_fl_w_missing/src/fcts_for_missing.cpp")
sourceCpp("new_simu_gmwmx_wn_fl_w_missing/src/flicker_2.cpp")





# # other simu to verify correct covariance entries
# m=10000
# sigma2 = 5
# y1y1 <- numeric(m)
# y1y2 <- numeric(m)
# y1y3 = numeric(m)
# n=10
# for (i in 1:m) {
#   y <- gen_flicker(N = n, sigma = sqrt(sigma2))
#   y1y2[i] <- y[1] * y[2]   # product of first two values
#   y1y1[i] <- y[1] * y[1]
#   y1y3[i] = y[1] * y[3]
# }
# # get theo cov
# theo_varcov = var_cov_powerlaw_cpp(n = 3, sigma2 = sigma2, kappa = -1)
# 
# 
# # Boxplot
# boxplot(y1y1, main="Distribution of Cov(Y1,Y1)",
#         ylab="Cov(Y1,Y1)", col="lightgreen", outline=F)
# # Add theoretical covariance
# abline(h = sigma2, col="red", lty=2, lwd=2)
# points(mean(y1y1), col="blue", pch=19)
# 
# 
# # y1y2
# boxplot(y1y2, main="Distribution of Cov(Y1,Y2)",
#         ylab="Cov(Y1,Y2)", col="skyblue", outline=F)
# 
# 
# # Add theoretical covariance
# abline(h = theo_varcov[1,2], col="red", lty=2, lwd=2)
# points(mean(y1y2), col="blue", pch=19)
# 
# 
# # y1y3
# boxplot(y1y3, main="Distribution of Cov(Y1,Y3)",
#         ylab="Cov(Y1,Y3)", col="orange", outline=F)
# # Add theoretical covariance
# abline(h = theo_varcov[1,3], col="red", lty=2, lwd=2)
# points(mean(y1y3), col="blue", pch=19)

# very simple simu just to verify something
# B=1000
# n = 1000
# max_J = floor(log2(n)) - 1
# matrix_wv = matrix(NA, nrow = B, ncol = max_J)
# sigma=2
# for(b in seq(B)){
#   # b=1
#   # generate flicker
#   flicker = gen_flicker(N = n, sigma = sigma)
#   # save
#   matrix_wv[b, ] = wv::wvar(flicker)$variance
# }
# # get teho cov
# 
# theo_wv = autocovariance_to_wv(vec_mean_autocov_per_diag_2_cpp(-1, n)*sigma^2, tau = 2^(1:max_J))
# #boxplot
# for(j in seq(max_J)){
#   # j=1
#   boxplot(matrix_wv[, j], outline=F, main=paste0("scale ", j))
#   points(x=1, y=theo_wv[j], col="red", pch=19)
# }







# define objective function
objective_function_wn_flicker_w_missing <- function(theta, wv_obj, n, quantities_D, approx_type, vec_autocov_omega, pstar_hat, no_missing=T, omega = NULL) {
  theta_t <- vector(mode = "numeric", length = 2)
  theta_t[1] <- exp(theta[1]) # sigma2 wn
  theta_t[2] <- exp(theta[2]) # sigma2 fl
  
  vec_mean_autocov <- vec_mean_autocov_per_diag_2_cpp(-1, n) *  theta_t[2] 
  vec_mean_autocov[1] <- vec_mean_autocov[1] +   theta_t[1] 
  
  # approx with linear interpolation on errors
  vec_mean_autocov_eps_hat <- compute_all_mean_diag_fast_w_linear_interp_only_required_cpp(
    mat_D_q_term_1 = quantities_D$mat_D_q_term_1,
    mat_D_q_term_2 = quantities_D$mat_D_q_term_2,
    sum_on_sub_diag_of_D = quantities_D$sum_on_sub_diag_of_D,
    vec_autocov = vec_mean_autocov, approx_type = approx_type
  )
  if(!no_missing){
    vec_mean_per_diag_w_missing = vec_mean_autocov_eps_hat * ( vec_autocov_omega + pstar_hat^2)
    theo_wv <- autocovariance_to_wv(vec_mean_per_diag_w_missing, tau = wv_obj$scales)
    
  }else{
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

# function to generate omega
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

# fix parameters
missing_mechanism <- as.numeric(Sys.getenv("missing_mechanism"))
# for dev
# missing_mechanism = .7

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

# fix stochastic parameters
sigma_2_wn <- 8e-07
sigma_2_fl <- 1e-06

# define gamma
gamma= c(sigma_2_wn, sigma_2_fl)

# define gamma init
gamma_init =  log(gamma)

# get slurm id
slurm_id <- as.numeric(Sys.getenv("SLURM_ARRAY_TASK_ID"))

# for dev
# slurm_id = 3

# get the seed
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
seed = first_seed + (slurm_id -1)
seed


# create X matrix
X <- gmwmx::create_A_matrix(t_nogap = 1:n, n_seasonal = 2, jumps = NULL)
dim(X)

# generate wn and flicker
# set seed
set.seed(seed)
eps <- rnorm(
  n = n,
  mean = 0,
  sd = sqrt(sigma_2_wn)
) + gen_flicker(N = n, sigma = sqrt(sigma_2_fl))

# plot wv of eps
# plot(wv::wvar(eps))

# create time serie
yy = X%*%beta + eps

# plot
# plot(yy, type='l')

# create missing obs
Z = generate_omega(n = n, p1 = p1, p2 = p2, seed = seed)

# create observed tim serie
y = yy * Z


# ---------------------------------------------------------- procedure where we do not compute optimal omega
# start time
time1 = Sys.time()
XtX_inv <- Matrix::solve(t(X) %*% X)
H <- X %*% XtX_inv %*% t(X)
D <- diag(n) - H

# identify observed data points
id_observed <- which(y != 0)

# obtain X_sub, the design matrix of the observed data
X_sub <- X[id_observed, ]

# obtain y_sub, the vector of y only observed
y_sub <- y[id_observed]

# get beta hat
beta_hat_gmwmx <- .lm.fit(y = y_sub, x = X_sub)$coefficients

# compute epsilon hat
eps_hat_sub <- y_sub - X_sub %*% beta_hat_gmwmx

# fill in residuals vector (filled is with zero at the NA position)
eps_hat_filled <- vector(mode = "numeric", length = n)
eps_hat_filled[id_observed] <- eps_hat_sub

# obtain empirical wv variance on the "filled" vector
wv_emp_eps_hat_filled <- wv::wvar(eps_hat_filled)

# estimate parameters of the Markov process using the MLE
p_hat <- estimate_p1_p2_mle_cpp(Z)
pstar_hat <- p_hat[2] / (p_hat[1] + p_hat[2])

# # get vec autocovariance theo omega
vec_autocov_omega <- create_vec_theo_autocov_omega_cpp(p1 = p_hat[1], p2 = p_hat[2], n)

# precompute quantitiy on D
quantities_D <- pre_compute_quantities_on_D_only_required_smarter_cpp(D, approx_type = "3")

# define missingness case
if (missing_mechanism == 1) {
  no_missing <- T
} else {
  no_missing <- F
}


# estimate parameters for the stochastic process
res_gmwmx_1 = optim(
  par = gamma_init,
  fn = objective_function_wn_flicker_w_missing,
  wv_obj = wv_emp_eps_hat_filled,
  n = n,
  quantities_D = quantities_D,
  approx_type = "3",
  vec_autocov_omega = vec_autocov_omega,
  pstar_hat = pstar_hat,
  no_missing = no_missing
)

# convert parameters
gamma_hat_gmwmx = exp(res_gmwmx_1$par)

# construct variance of process at estimated parameters
# construct Sigma matrix
Sigma_mat = gamma_hat_gmwmx[1] * diag(n) + var_cov_powerlaw_cpp(n = n, sigma2 = gamma_hat_gmwmx[2], kappa = -1)

# compute variance covariance of beta hat (formula of Haotian)
if (no_missing) {
  Sigma_omega <- matrix(0, ncol = n, nrow = n)
  pstar_hat <- 1
} else {
  Sigma_omega <- toeplitz(as.vector(vec_autocov_omega))
}

# create variance covariance matrix of beta hat
Sigma_beta_hat <- pstar_hat^(-2) * XtX_inv %*% t(X) %*% ((Sigma_omega + pstar_hat^2) * Sigma_mat) %*% X %*% XtX_inv
std_beta_hat_gmwmx <- sqrt(diag(Sigma_beta_hat))
time2 = Sys.time()

time_gmwmx = difftime(time2, time1, units = "secs")




# # --------------------------------------------- HECTOR
# 
# # create temporary folders which change for each simu
working_folder <- paste0("~/tmp/new_simu_wn_fl","_", missing_mechanism, "_",n,"_", slurm_id)
# 
print(working_folder)
# 
# #  create working folder
dir.create(working_folder,
           showWarnings = F,
           recursive = T
)
# 
# 
# define filename for mom file of data generated
file_name_data <- paste0("new_simu_wn_fl","_" ,missing_mechanism, "_",n , "_", slurm_id, ".mom")
print(file_name_data)
# 
# 
# #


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
# 
# 
# 
# # # 
# # # # # copy mom file to temporary directory
system(paste0("cp ", file_name_data, " ", working_folder, "/data_file.mom"))
# # # 
# # # # # copy control file in temporary directory
system(paste0("cp  new_simu_gmwmx_wn_fl_w_missing/ctl_file_data_wn_fl.ctl ", working_folder))
# # # 
# # # on local machine copy control file in temporary directory
# system(paste0("cp  R/new_simu_wn_flicker_w_missing/ctl_file_data_wn_fl.ctl ", working_folder))
# 
# on cluster
cmd <- sprintf(
  "cd %s ; %s '%s'",
  working_folder,
  "~/hector/bin/estimatetrend",
  "ctl_file_data_wn_fl.ctl"
)
# 
# # on local machine
# cmd = sprintf("cd %s ; %s '%s'", working_folder, "estimatetrend", "ctl_file_data_wn_fl.ctl")
# 
# # # # # time
start_time_hector_wn_fl <- Sys.time()
out_wn_fl <- system(cmd, intern = TRUE)
# time
end_time_hector_wn_fl <- Sys.time()
cat(paste0("Completed MLE wn + fl", "\n"))
# 
# # # 
json_wn_flicker <- rjson::fromJSON(file = paste(working_folder, "estimatetrend.json",
                                                  sep =
                                                    "/"
))
# # # 
# # # 
time_hector_wn_flicker <-difftime(end_time_hector_wn_fl, start_time_hector_wn_fl, units = "secs")
# # # 
# # 
# # 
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
# 
bias_raw <- find_one_output(
  out_wn_fl,
  "bias\\s+:\\s+([+-]?\\d+\\.\\d+) \\+/- ([+-]?\\d+\\.\\d+)"
)
# # 
# # extract all estimated param from hector
bias_mle <- as.numeric(bias_raw[1, 2:3])
beta_hat_hector <- c(
  bias_mle[1],
  json_wn_flicker[["trend"]] / 365.25,
  json_wn_flicker[["Sa_sin"]],
  json_wn_flicker[["Sa_cos"]],
  json_wn_flicker[["Ssa_sin"]],
  json_wn_flicker[["Ssa_cos"]]
)
# 
# # 
# # 
std_beta_hat_hector <- c(
  bias_mle[2],
  json_wn_flicker[["trend_sigma"]] / 365.25, # hector gives the trend in unit/year
  json_wn_flicker[["Sa_sin_sigma"]],
  json_wn_flicker[["Sa_cos_sigma"]],
  json_wn_flicker[["Ssa_sin_sigma"]], # if not enabled they are just null
  json_wn_flicker[["Ssa_cos_sigma"]]
)
# # 
gamma_hat_hector <- c(
  json_wn_flicker$driving_noise^2 * json_wn_flicker$NoiseModel$White$fraction,
  json_wn_flicker$driving_noise^2 * json_wn_flicker$NoiseModel$FlickerGGM$fraction
)
# 
# 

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
               "sigma_2_flicker",
               
        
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
               "sigma_2_flicker_gmwmx",
           
               
               "bias_mle",
               "trend_mle",
               "sin_annual_mle",
               "cos_annual_mle",
               "sin_semi_annual_mle",
               "cos_semi_annual_mle",
               # 
               "std_bias_mle",
               "std_trend_mle",
               "std_sin_annual_mle",
               "std_cos_annual_mle",
               "std_sin_semi_annual_mle",
               "std_cos_semi_annual_mle",

               "sigma_2_wn_mle",
               "sigma_2_flicker_mle",
               
               "time_gmwmx",
               "time_mle"
)

mat_result = matrix(0, nrow = 1, ncol = length(vec_names))
colnames(mat_result) =vec_names

# fill up mat results
mat_result[1, "n"] = n
mat_result[1, "seed"] = seed
mat_result[1, "id_slurm"] = slurm_id
mat_result[1, "missing_mechanism"] = missing_mechanism
mat_result[1, "pstar"] = pstar
mat_result[1, "bias"] = beta[1]
mat_result[1, "trend"] = beta[2]
mat_result[1, "sin_annual"] = beta[3]
mat_result[1, "cos_annual"] = beta[4]
mat_result[1, "sin_semi_annual"] = beta[5]
mat_result[1, "cos_semi_annual"] = beta[6]
mat_result[1, "sigma_2_wn"] = sigma_2_wn
mat_result[1, "sigma_2_flicker"] = sigma_2_fl


mat_result[1, "bias_gmwmx"] = beta_hat_gmwmx[1]
mat_result[1, "trend_gmwmx"] = beta_hat_gmwmx[2]
mat_result[1, "sin_annual_gmwmx"] = beta_hat_gmwmx[3]
mat_result[1, "cos_annual_gmwmx"] = beta_hat_gmwmx[4]
mat_result[1, "sin_semi_annual_gmwmx"] = beta_hat_gmwmx[5]
mat_result[1, "cos_semi_annual_gmwmx"] = beta_hat_gmwmx[6]

mat_result[1, "std_bias_gmwmx"] = std_beta_hat_gmwmx[1]
mat_result[1, "std_trend_gmwmx"] = std_beta_hat_gmwmx[2]
mat_result[1, "std_sin_annual_gmwmx"] = std_beta_hat_gmwmx[3]
mat_result[1, "std_cos_annual_gmwmx"] = std_beta_hat_gmwmx[4]
mat_result[1, "std_sin_semi_annual_gmwmx"] = std_beta_hat_gmwmx[5]
mat_result[1, "std_cos_semi_annual_gmwmx"] = std_beta_hat_gmwmx[6]


mat_result[1, "sigma_2_wn_gmwmx"] = gamma_hat_gmwmx[1]
mat_result[1, "sigma_2_flicker_gmwmx"] = gamma_hat_gmwmx[2]


mat_result[1, "bias_mle"] =beta_hat_hector[1]
mat_result[1, "trend_mle"] =beta_hat_hector[2]
mat_result[1, "sin_annual_mle"] =beta_hat_hector[3]
mat_result[1, "cos_annual_mle"] =beta_hat_hector[4]
mat_result[1, "sin_semi_annual_mle"] =beta_hat_hector[5]
mat_result[1, "cos_semi_annual_mle"] =beta_hat_hector[6]

mat_result[1, "std_bias_mle"] = std_beta_hat_hector[1]
mat_result[1, "std_trend_mle"] = std_beta_hat_hector[2]
mat_result[1, "std_sin_annual_mle"] = std_beta_hat_hector[3]
mat_result[1, "std_cos_annual_mle"] = std_beta_hat_hector[4]
mat_result[1, "std_sin_semi_annual_mle"] = std_beta_hat_hector[5]
mat_result[1, "std_cos_semi_annual_mle"] = std_beta_hat_hector[6]

mat_result[1, "sigma_2_wn_mle"] = gamma_hat_hector[1]
mat_result[1, "sigma_2_flicker_mle"] = gamma_hat_hector[2]



mat_result[1, "time_gmwmx"] = time_gmwmx
mat_result[1, "time_mle"] = time_hector_wn_flicker



# create file to save
filename_to_save <- paste0("new_simu_gmwmx_wn_fl_w_missing/data_temp/vec_simu_i", "_", missing_mechanism, "_", n, "_", slurm_id, ".rda")
print(filename_to_save)
save(mat_result, file = filename_to_save)


# # remove generate .mom file
system(paste0("rm ", file_name_data))


# clean environement
rm(list = ls())




