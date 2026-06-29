rm(list=ls())
load("~/github_repo/gmwmx_model_selection/R/test_for_emulation_study/simu_wn_matern_w_missing_w_mdl_selection/results/df_result_simu_wn_matern_w_missing_w_mdl_selection__2025-02-27_21-22-53.324567.rda")

# check coverage
mean(df_all_results$trend_inside_ci_gmwmx)
mean(df_all_results$trend_inside_ci_mle)

# check proportion of correctly selected model
mean(df_all_results$selected_model_gmwmx == 1)
mean(df_all_results$selected_model_aic == 1)

# check id where the model is correctly selected
id_correct_model_selected_gmwmx = which(df_all_results$selected_model_gmwmx == 1)
id_correct_model_selected_aic = which(df_all_results$selected_model_aic == 1)

# check id where the model is not correclty identified
id_incorrect_model_selected_gmwmx = which(df_all_results$selected_model_gmwmx == 2)
id_incorrect_model_selected_aic = which(df_all_results$selected_model_aic == 2)

# check coverage on incorrect model selected
mean(df_all_results[id_incorrect_model_selected_gmwmx, "trend_inside_ci_gmwmx"])
mean(df_all_results[id_incorrect_model_selected_aic, "trend_inside_ci_mle"])

# check coverage on these simulation
mean(df_all_results[id_correct_model_selected_gmwmx, "trend_inside_ci_gmwmx"])
mean(df_all_results[id_correct_model_selected_aic, "trend_inside_ci_mle"])

nsim <- 1000
nominal_coverage = .95
limits_error_sim <- nominal_coverage + c(-1,1) * 2 * sqrt((nominal_coverage * (1 - nominal_coverage)) / nsim)
limits_error_sim

# check std
std_mle_at_true_model = df_all_results[id_correct_model_selected_aic, "std_beta_hat_trend_mle_at_selected_model_aic"]
std_gmwmx_at_true_model = df_all_results[id_correct_model_selected_gmwmx, "std_beta_hat_trend_gmwmx_at_selected_model_gmwmx"]

boxplot(std_gmwmx_at_true_model,
        std_mle_at_true_model
)


