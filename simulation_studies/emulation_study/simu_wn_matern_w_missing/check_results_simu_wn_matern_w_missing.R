rm(list=ls())

load("R/test_for_emulation_study/simu_wn_matern_w_missing/results/df_result_simu_wn_matern_w_missing_2025-02-26_23-49-16.768604.rda")

mean(df_all_results$trend_inside_ci_gmwmx)
mean(df_all_results$trend_inside_ci_mle)

gamma = c(1.88841360384944e-06, 2.88628892979156e-06, 0.0803603149644843, 
          1.25690607460492)

# parameters
boxplot(df_all_results$sigma_2_wn_hat_gmwmx, df_all_results$sigma_2_wn_hat_mle, outline=F)
abline(h=gamma[1])

boxplot(df_all_results$sigma_2_matern_hat_gmwmx, df_all_results$sigma_2_matern_hat_mle,  outline=F)
abline(h=gamma[2])

boxplot(df_all_results$lambda_hat_gmwmx, df_all_results$lambda_hat_mle,  outline=F)
abline(h=gamma[3])

boxplot(df_all_results$alpha_hat_gmwmx, df_all_results$alpha_hat_mle,  outline=F)
abline(h=gamma[4])

boxplot(df_all_results$std_beta_hat_trend_gmwmx, df_all_results$std_beta_hat_trend_mle)
boxplot(df_all_results$time_gmwmx, df_all_results$time_mle)
