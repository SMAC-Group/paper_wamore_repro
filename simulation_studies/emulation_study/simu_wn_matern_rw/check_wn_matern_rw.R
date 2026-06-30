rm(list=ls())


load("R/test_for_emulation_study/simu_wn_matern_rw/results/mat_result_simu_wn_matern_2025-02-11_23-22-26.rda")

df_all_results = df_all_results[1:1000, ]
gamma = c(1.88841360384944e-06, 2.88628892979156e-06, 0.0803603149644843, 
          1.25690607460492, 5.5e-9)

boxplot(df_all_results$std_beta_hat_trend_gmwmx, df_all_results$std_beta_hat_trend_mle)

boxplot(df_all_results$beta_hat_trend_gmwmx, df_all_results$beta_hat_trend_mle)
abline(h = unique(df_all_results$beta_trend))

boxplot(df_all_results$sigma_2_wn_hat_gmwmx, df_all_results$sigma_2_wn_hat_mle, outline=F)
abline(h = gamma[1])

boxplot(df_all_results$sigma_2_matern_hat_gmwmx, df_all_results$sigma_2_matern_hat_mle, outline =F)
abline(h=gamma[2])

boxplot(df_all_results$lambda_hat_gmwmx, df_all_results$lambda_hat_mle)
abline(h=gamma[3])

boxplot(df_all_results$alpha_hat_gmwmx, df_all_results$alpha_hat_mle)
abline(h=gamma[4])

boxplot(df_all_results$sigma_2_rw_hat_gmwmx, df_all_results$sigma_2_rw_hat_mle, outline = F)
abline(h=gamma[5])
# points(mean(df_all_results$sigma_2_rw_hat_gmwmx))

# check coverage
mean(df_all_results$trend_inside_ci_gmwmx)
mean(df_all_results$trend_inside_ci_mle)


nsim <- 1000
nominal_coverage = .95
limits_error_sim <- nominal_coverage + c(-1,1) * 2 * sqrt((nominal_coverage * (1 - nominal_coverage)) / nsim)
limits_error_sim



boxplot(df_all_results$time_gmwmx, df_all_results$time_mle)
mean(df_all_results$time_mle) / mean(df_all_results$time_gmwmx) 


boxplot(df_all_results$std_beta_hat_trend_gmwmx,
        df_all_results$std_beta_hat_trend_mle)
