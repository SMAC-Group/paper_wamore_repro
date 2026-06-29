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
df_wn_flicker = df_all_results%>%filter(selected_model =="wn_fl")

# check distribution of estimated stochastic parameters
boxplot(df_wn_flicker$mdl_wn_fl_sigma_2_wn, outline = F)
median(df_wn_flicker$mdl_wn_fl_sigma_2_wn)
# fix it to 8e-07

boxplot(df_wn_flicker$mdl_wn_fl_sigma_2_fl, outline = F)
median(df_wn_flicker$mdl_wn_fl_sigma_2_fl)
# fix it to 1e-06



# so something like:
# interccept .5 
# trend  0.00004
# sin annual 0.0003
# cos annual 0.0008
# sin semi annual  0.00002
# cos semi annual 0.0005


