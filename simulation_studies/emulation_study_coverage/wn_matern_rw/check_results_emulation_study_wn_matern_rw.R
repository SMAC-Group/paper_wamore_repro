rm(list=ls())

load("R/emulation_study_coverage/wn_matern_rw/results/mat_result_emulation_wn_matern_rw_2025-02-07_02-30-20.rda")

df_all_results = df_all_results[1:1000,]

# total time mle
df_all_results$time_mle = df_all_results$time_mle_wn_fl +
  df_all_results$time_mle_wn_pl +
  df_all_results$time_mle_wn_matern +
  df_all_results$time_mle_wn_fl_rw +
  df_all_results$time_mle_wn_pl_rw +
  df_all_results$time_mle_wn_matern_rw 
df_all_results$time_gmwmx


# boxplot(df_all_results$time_gmwmx, df_all_results$time_mle)


# check proportion of time correct model identified
mean(df_all_results$selected_model_gmwmx_criterion =="wn_matern_rw")
mean(df_all_results$selected_model_aic =="wn_matern_rw")


table(df_all_results$selected_model_aic)
table(df_all_results$selected_model_gmwmx_criterion)



# 
# # check id coorect selected model
# id_correct_selected_model = which(df_all_results$selected_model_gmwmx_criterion =="wn_matern_rw")
# id_correct_selected_model_aic = which(df_all_results$selected_model_aic =="wn_matern_rw")


# check coverage
alpha=.05
z_val = qnorm(1-alpha/2)
# 
# inside_ci_95_beta_trend_wn_matern = dplyr::between(x = beta[2], 
#                left = beta_hat[2] - z_val * std_beta_hat_trend_wn_matern,
#                right = beta_hat[2] + z_val * std_beta_hat_trend_wn_matern) 
df_all_results$trend_inside_ci_gmwmx = dplyr::between(df_all_results$beta_2,
                                                      left= df_all_results$beta_hat_gmwmx_2 - z_val * df_all_results$std_beta_hat_trend_at_selected_model_gmwmx_criterion,
                                                      right = df_all_results$beta_hat_gmwmx_2 + z_val * df_all_results$std_beta_hat_trend_at_selected_model_gmwmx_criterion)
mean(df_all_results$trend_inside_ci_gmwmx)

df_all_results$trend_inside_ci_mle = dplyr::between(df_all_results$beta_2,
                                                    left= df_all_results$beta_hat_trend_at_selected_model_aic - z_val * df_all_results$std_beta_hat_trend_at_selected_model_aic,
                                                    right = df_all_results$beta_hat_trend_at_selected_model_aic + z_val * df_all_results$std_beta_hat_trend_at_selected_model_aic)
mean(df_all_results$trend_inside_ci_mle)




id_wn_matern_selected_gmwmx = which(df_all_results$selected_model_gmwmx_criterion =="wn_matern")
id_wn_matern_rw_selected_gmwmx = which(df_all_results$selected_model_gmwmx_criterion =="wn_matern_rw")
id_wn_matern_selected_aic = which(df_all_results$selected_model_aic =="wn_matern")
id_wn_matern_rw_selected_aic = which(df_all_results$selected_model_aic =="wn_matern_rw")

boxplot(df_all_results[id_wn_matern_selected_gmwmx,"std_beta_hat_trend_at_selected_model_gmwmx_criterion" ],
        df_all_results[id_wn_matern_selected_aic,"std_beta_hat_trend_at_selected_model_aic" ],
        df_all_results[id_wn_matern_rw_selected_gmwmx,"std_beta_hat_trend_at_selected_model_gmwmx_criterion" ],
        df_all_results[id_wn_matern_rw_selected_aic,"std_beta_hat_trend_at_selected_model_aic" ]
)


mean(df_all_results[id_wn_matern_rw_selected_gmwmx,"std_beta_hat_trend_at_selected_model_gmwmx_criterion" ]) /
  mean(df_all_results[id_wn_matern_selected_gmwmx,"std_beta_hat_trend_at_selected_model_gmwmx_criterion" ])


mean(df_all_results[id_wn_matern_rw_selected_gmwmx,"trend_inside_ci_gmwmx" ])
mean(df_all_results[id_wn_matern_selected_gmwmx,"trend_inside_ci_gmwmx" ])
mean(df_all_results[id_wn_matern_rw_selected_aic,"trend_inside_ci_mle" ])
mean(df_all_results[id_wn_matern_selected_aic,"trend_inside_ci_mle" ])


mean(df_all_results[id_wn_matern_rw_selected_gmwmx,"trend_inside_ci_gmwmx" ])
mean(df_all_results[id_wn_matern_rw_selected_aic,"trend_inside_ci_mle" ])














# df_all_results_sub = df_all_results[id_correct_selected_model, ]
# mean(df_all_results_sub$trend_inside_ci_gmwmx)
# 
# df_all_results_sub_2 = df_all_results[id_correct_selected_model_aic, ]
# mean(df_all_results_sub_2$trend_inside_ci_mle)
# 


# id_gmwmx_criterion_wn_matern = which(df_all_results$selected_model_gmwmx_criterion =="wn_matern")
# id_gmwmx_criterion_wn_matern_rw = which(df_all_results$selected_model_gmwmx_criterion =="wn_matern_rw")
# 
# df_sub_1 = df_all_results[id_gmwmx_criterion_wn_matern, ]
# df_sub_2 = df_all_results[id_gmwmx_criterion_wn_matern_rw, ]
# boxplot(df_sub_1$std_beta_hat_trend_at_selected_model_gmwmx_criterion, 
#         df_sub_2$std_beta_hat_trend_at_selected_model_gmwmx_criterion, 
#         df_all_results$std_beta_hat_trend_at_selected_model_aic)
# 
# 

# simulation error
nsim <- 1000
nominal_coverage = .95
limits_error_sim <- nominal_coverage + c(-1,1) * 2 * sqrt((nominal_coverage * (1 - nominal_coverage)) / nsim)
limits_error_sim

# average length of confidence intervals
df_all_results$length_ci_gmwmx = (df_all_results$beta_hat_gmwmx_2 + z_val * df_all_results$std_beta_hat_trend_at_selected_model_gmwmx_criterion) - (df_all_results$beta_hat_gmwmx_2 - z_val * df_all_results$std_beta_hat_trend_at_selected_model_gmwmx_criterion)
# boxplot(df_all_results$length_ci_gmwmx)

df_all_results$length_ci_mle = (df_all_results$beta_hat_trend_at_selected_model_aic + z_val * df_all_results$std_beta_hat_trend_at_selected_model_aic ) - (df_all_results$beta_hat_trend_at_selected_model_aic - z_val * df_all_results$std_beta_hat_trend_at_selected_model_aic)
# boxplot(df_all_results$length_ci_mle)..

mean(df_all_results$length_ci_gmwmx)
mean(df_all_results$length_ci_mle)

# running time
mean(df_all_results$time_mle) / 
mean(df_all_results$time_gmwmx )

