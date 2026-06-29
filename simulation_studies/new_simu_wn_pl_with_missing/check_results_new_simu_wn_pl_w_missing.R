rm(list=ls())

load("R/new_simu_wn_pl_with_missing/results/new_simu_gmwmx_wn_pl_w_missing_n_3650.rda")
df_3650 = df_all_results
load("R/new_simu_wn_pl_with_missing/results/new_simu_gmwmx_wn_pl_w_missing_n_5475.rda")
df_5475 = df_all_results
load("R/new_simu_wn_pl_with_missing/results/new_simu_gmwmx_wn_pl_w_missing_n_7300.rda")
df_7300 = df_all_results
df_all_results = dplyr::bind_rows(df_3650, df_5475, df_7300)
library(dplyr)

df_all_results = df_all_results %>% arrange(-missing_mechanism, id_slurm)

# count results
df_count <- df_all_results %>%
  group_by(missing_mechanism, n) %>%
  summarise(count = length(unique(id_slurm)))
df_count


# compute empirical coverage
alpha=.05
z_val = qnorm(1-alpha/2)

df_all_results$lower_ci_trend_gmwmx = df_all_results$trend_gmwmx- z_val * df_all_results$std_trend_gmwmx
df_all_results$upper_ci_trend_gmwmx = df_all_results$trend_gmwmx + z_val * df_all_results$std_trend_gmwmx

df_all_results$inside_ci_trend_gmwmx = dplyr::between(x = rep(unique(df_all_results$trend), dim(df_all_results)[1]), 
                                                       left = df_all_results$lower_ci_trend_gmwmx,
                                                       right = df_all_results$upper_ci_trend_gmwmx) 



# for MLE
df_all_results$lower_ci_trend_mle = df_all_results$trend_mle- z_val * df_all_results$std_trend_mle
df_all_results$upper_ci_trend_mle = df_all_results$trend_mle + z_val * df_all_results$std_trend_mle

df_all_results$inside_ci_trend_mle = dplyr::between(x = rep(unique(df_all_results$trend), dim(df_all_results)[1]), 
                                                    left = df_all_results$lower_ci_trend_mle,
                                                    right = df_all_results$upper_ci_trend_mle) 


# obtain mean time and mean ci per combination of missing mechanism and sample size
df_simu = df_all_results %>% group_by(missing_mechanism, n) %>% filter(missing_mechanism >=.6)%>%
  summarise(
    mean_time_gmwmx = mean(time_gmwmx, na.rm = TRUE),
    mean_time_mle = mean(time_hector, na.rm = TRUE),
    mean_trend_inside_ci_gmwmx = mean(inside_ci_trend_gmwmx, na.rm = TRUE),
    mean_trend_inside_ci_mle = mean(inside_ci_trend_mle, na.rm = TRUE),
    n_simu = length(unique(id_slurm))
  )%>% arrange(n, -missing_mechanism)





df_miss_1_n_3650 = df_all_results %>% filter(missing_mechanism == 1) %>% filter(n == 3650)
mean(df_miss_1_n_3650$inside_ci_trend_gmwmx)
mean(df_miss_1_n_3650$inside_ci_trend_mle)
mean(df_miss_1_n_3650$time_gmwmx)
mean(df_miss_1_n_3650$time_hector)



df_miss_0.95_n_3650 = df_all_results %>% filter(missing_mechanism == 0.95) %>% filter(n == 3650)
mean(df_miss_0.95_n_3650$inside_ci_trend_gmwmx)
mean(df_miss_0.95_n_3650$inside_ci_trend_mle)

mean(df_miss_0.95_n_3650$time_gmwmx)
mean(df_miss_0.95_n_3650$time_hector)


df_miss_0.90_n_3650 = df_all_results %>% filter(missing_mechanism == 0.9) %>% filter(n == 3650)
mean(df_miss_0.90_n_3650$inside_ci_trend_gmwmx)
mean(df_miss_0.90_n_3650$inside_ci_trend_mle)

mean(df_miss_0.90_n_3650$time_gmwmx)
mean(df_miss_0.90_n_3650$time_hector)

df_miss_0.85_n_3650 = df_all_results %>% filter(missing_mechanism == 0.85) %>% filter(n == 3650)
mean(df_miss_0.85_n_3650$inside_ci_trend_gmwmx)
mean(df_miss_0.85_n_3650$inside_ci_trend_mle)

mean(df_miss_0.85_n_3650$time_gmwmx)
mean(df_miss_0.85_n_3650$time_hector)

df_miss_0.80_n_3650 = df_all_results %>% filter(missing_mechanism == 0.80) %>% filter(n == 3650)
mean(df_miss_0.80_n_3650$inside_ci_trend_gmwmx)
mean(df_miss_0.80_n_3650$inside_ci_trend_mle)

mean(df_miss_0.80_n_3650$time_gmwmx)
mean(df_miss_0.80_n_3650$time_hector)

df_miss_0.75_n_3650 = df_all_results %>% filter(missing_mechanism == 0.75) %>% filter(n == 3650)
mean(df_miss_0.75_n_3650$inside_ci_trend_gmwmx)
mean(df_miss_0.75_n_3650$inside_ci_trend_mle)

mean(df_miss_0.75_n_3650$time_gmwmx)
mean(df_miss_0.75_n_3650$time_hector)


df_miss_0.70_n_3650 = df_all_results %>% filter(missing_mechanism == 0.70) %>% filter(n == 3650)
mean(df_miss_0.70_n_3650$inside_ci_trend_gmwmx)
mean(df_miss_0.70_n_3650$inside_ci_trend_mle)

mean(df_miss_0.70_n_3650$time_gmwmx)
mean(df_miss_0.70_n_3650$time_hector)


df_miss_0.65_n_3650 = df_all_results %>% filter(missing_mechanism == 0.65) %>% filter(n == 3650)
mean(df_miss_0.65_n_3650$inside_ci_trend_gmwmx)
mean(df_miss_0.65_n_3650$inside_ci_trend_mle)

mean(df_miss_0.65_n_3650$time_gmwmx)
mean(df_miss_0.65_n_3650$time_hector)



df_miss_0.60_n_3650 = df_all_results %>% filter(missing_mechanism == 0.60) %>% filter(n == 3650)
mean(df_miss_0.60_n_3650$inside_ci_trend_gmwmx)
mean(df_miss_0.60_n_3650$inside_ci_trend_mle)

mean(df_miss_0.60_n_3650$time_gmwmx)
mean(df_miss_0.60_n_3650$time_hector)



df_miss_0.55_n_3650 = df_all_results %>% filter(missing_mechanism == 0.55) %>% filter(n == 3650)
mean(df_miss_0.55_n_3650$inside_ci_trend_gmwmx)
mean(df_miss_0.55_n_3650$inside_ci_trend_mle)

mean(df_miss_0.55_n_3650$time_gmwmx)
mean(df_miss_0.55_n_3650$time_hector)


df_miss_0.50_n_3650 = df_all_results %>% filter(missing_mechanism == 0.50) %>% filter(n == 3650)

mean(df_miss_0.50_n_3650$inside_ci_trend_gmwmx)
mean(df_miss_0.50_n_3650$inside_ci_trend_mle)

mean(df_miss_0.50_n_3650$time_gmwmx)
mean(df_miss_0.50_n_3650$time_hector)




