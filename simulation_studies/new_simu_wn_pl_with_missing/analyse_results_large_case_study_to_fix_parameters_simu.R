rm(list=ls())

library(dplyr)
library(tidyr)
library(ggplot2)

# ----------------------------------------------------- ONLY GMWMX  ALL STATIONS
# # # load all stations with gmwmx
load("R/case_study_extended/results/mat_result_simulation_2024-12-28_20-53-40.rda")
length(unique(df_all_results$station_name))
sum(df_all_results$time_gmwmx) / 60 / 60


# check a table of selected model
table(df_all_results$selected_model)
df_wn_pl = df_all_results%>%filter(selected_model =="wn_pl")

# check distribution of estimated stochastic parameters
boxplot(df_wn_pl$mdl_wn_pl_kappa_pl, outline = F)

# lets fix kappa to -0.75

boxplot(df_wn_pl$mdl_wn_pl_sigma_2_wn, outline=F)
median(df_wn_pl$mdl_wn_pl_sigma_2_wn)
# lets fix sigma 2 wn to 2e-07

boxplot(df_wn_pl$mdl_wn_pl_sigma_2_pl, outline=F)
median(df_wn_pl$mdl_wn_pl_sigma_2_pl)
# lets fix sigma 2 pl to 2.25e-06

# lets estimate a few station to se the parameters for the beta
df_wn_pl_sub = df_wn_pl %>% filter(value_at_low_bias_model <1)
head(df_wn_pl_sub[, c("station_name", "component")])
# fit 1
x = gmwmx2::download_station_ngl("0ALV")
fit = gmwmx2::gmwmx2(x, n_seasonal = 2, component = "N")
plot(fit)
summary(fit)
# fit 2
x = gmwmx2::download_station_ngl("0AME")
fit1 = gmwmx2::gmwmx2(x, n_seasonal = 2, component = "N")
plot(fit1)
summary(fit1)
# fit 3
x = gmwmx2::download_station_ngl("0AME")
fit2 = gmwmx2::gmwmx2(x, n_seasonal = 2, component = "E")
plot(fit2)
summary(fit2)
# fit 4
x = gmwmx2::download_station_ngl("0ANG")
fit3 = gmwmx2::gmwmx2(x, n_seasonal = 2, component = "N")
plot(fit3)
summary(fit3)
# fit 5
x = gmwmx2::download_station_ngl("0ANG")
fit4 = gmwmx2::gmwmx2(x, n_seasonal = 2, component = "E")
plot(fit4)
summary(fit4)

# so something like:
# interccept .5 
# trend  0.00004
# sin annual 0.0003
# cos annual 0.0008
# sin semi annual  0.00002
# cos semi annual 0.0005


