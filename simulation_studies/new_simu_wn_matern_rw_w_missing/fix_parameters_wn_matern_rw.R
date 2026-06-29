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
df_wn_matern_rw = df_all_results%>%filter(selected_model =="wn_matern_rw")

# check distribution of estimated stochastic parameters
boxplot(df_wn_matern_rw$mdl_wn_matern_rw_sigma_2_wn, outline = F)
median(df_wn_matern_rw$mdl_wn_matern_rw_sigma_2_wn)
# fix it to 1.6e-06

boxplot(df_wn_matern_rw$mdl_wn_matern_rw_sigma_2_matern, outline = F)
median(df_wn_matern_rw$mdl_wn_matern_rw_sigma_2_matern)
# fix it to 2e-05


boxplot(df_wn_matern_rw$mdl_wn_matern_rw_sigma_2_rw, outline = F)
median(df_wn_matern_rw$mdl_wn_matern_rw_sigma_2_rw)
# fix it to 1.8e-08

boxplot(df_wn_matern_rw$mdl_wn_matern_rw_lambda_matern, outline = F)
median(df_wn_matern_rw$mdl_wn_matern_rw_lambda_matern)
# fix it to 0.4


boxplot(df_wn_matern_rw$mdl_wn_matern_rw_alpha_matern, outline = F)
median(df_wn_matern_rw$mdl_wn_matern_rw_alpha_matern)
# fix it to 1







# lets fix kappa to -0.6

boxplot(df_wn_pl_rw$mdl_wn_pl_rw_sigma_2_wn, outline=F)
median(df_wn_pl_rw$mdl_wn_pl_rw_sigma_2_wn)
# lets fix sigma 2 wn to 2e-08


boxplot(df_wn_pl_rw$mdl_wn_pl_rw_sigma_2_pl, outline=F)
median(df_wn_pl_rw$mdl_wn_pl_rw_sigma_2_pl)
# lets fix sigma 2 pl to 4e-06


boxplot(df_wn_pl_rw$mdl_wn_pl_rw_sigma_2_rw, outline=F)
median(df_wn_pl_rw$mdl_wn_pl_rw_sigma_2_rw)
# lets fix sigma 2 rw to 1.5e.08




# so something like:
# interccept .5 
# trend  0.00004
# sin annual 0.0003
# cos annual 0.0008
# sin semi annual  0.00002
# cos semi annual 0.0005


