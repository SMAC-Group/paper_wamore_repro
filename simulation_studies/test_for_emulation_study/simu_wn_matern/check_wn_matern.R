rm(list=ls())


load("R/test_for_emulation_study/simu_wn_matern/results/mat_result_simu_wn_matern_2025-02-11_21-26-30.rda")

df_all_results = df_all_results[1:1000, ]
gamma = c(1.88841360384944e-06, 2.88628892979156e-06, 0.0803603149644843, 
          1.25690607460492)

boxplot(df_all_results$beta_hat_trend_gmwmx, df_all_results$beta_hat_trend_mle)
abline(h = unique(df_all_results$beta_trend))

boxplot(df_all_results$sigma_2_wn_hat_gmwmx, df_all_results$sigma_2_wn_hat_mle)
abline(h = gamma[1])

boxplot(df_all_results$sigma_2_matern_hat_gmwmx, df_all_results$sigma_2_matern_hat_mle)
abline(h=gamma[2])

boxplot(df_all_results$lambda_hat_gmwmx, df_all_results$lambda_hat_mle)
abline(h=gamma[3])

boxplot(df_all_results$alpha_hat_gmwmx, df_all_results$alpha_hat_mle)
abline(h=gamma[4])


# check coverage
mean(df_all_results$trend_inside_ci_gmwmx)
mean(df_all_results$trend_inside_ci_mle)

boxplot(df_all_results$time_gmwmx, df_all_results$time_mle)
mean(df_all_results$time_mle) / mean(df_all_results$time_gmwmx) 


# add missing values



boxplot(df_all_results$std_beta_hat_trend_gmwmx,
        df_all_results$std_beta_hat_trend_mle)
