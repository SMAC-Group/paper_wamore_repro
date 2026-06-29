rm(list=ls())

# Input data.
load("R/new_case_study_feb_26/analyze_station/data/mat_result_simulation_2026-03-14_16-35-29.562571.rda")
load("R/new_case_study_feb_26/get_info_station/data/df_station_to_analyze.rda")

# compute total time
# total time wihth model selection:
time_to_consider_whole_procedure = c("time_quantities_D", "time_beta_hat", "time_compute_empirical_wv", 
                                     "time_missingness_model", "time_fit_1_wn_fl", "time_fit_1_wn_pl", 
                                     "time_fit_1_wn_matern", "time_fit_1_wn_fl_rw", "time_fit_1_wn_pl_rw", 
                                     "time_fit_1_wn_matern_rw", "time_compute_var_cov_low_bias_model", 
                                     "time_construct_var_cov_wv_given_low_bias_model", "time_fit_2_wn_fl", 
                                     "time_fit_2_wn_pl", "time_fit_2_wn_matern", "time_fit_2_wn_fl_rw", 
                                     "time_fit_2_wn_pl_rw", "time_fit_2_wn_matern_rw", "time_construct_var_cov_residuals_selected_model", 
                                     "time_var_cov_beta_hat")
time_to_consider_whole_procedure
df_all_results$time_procedure_with_model_selection = apply(df_all_results, 1, function(row) {
  sum(as.numeric(row[time_to_consider_whole_procedure]))
})
boxplot(df_all_results$time_procedure_with_model_selection)
quantile(df_all_results$time_procedure_with_model_selection)
total_time_all_stations_with_model_selection = sum(df_all_results$time_procedure_with_model_selection)

# get total time all stations with model selection and convert to hours
total_time_all_stations_with_model_selection_hours = total_time_all_stations_with_model_selection / (60^2)

# total time without model selection
fit_2_time_columns_by_model = c(
  wn_fl = "time_fit_2_wn_fl",
  wn_pl = "time_fit_2_wn_pl",
  wn_matern = "time_fit_2_wn_matern",
  wn_fl_rw = "time_fit_2_wn_fl_rw",
  wn_pl_rw = "time_fit_2_wn_pl_rw",
  wn_matern_rw = "time_fit_2_wn_matern_rw"
)

df_all_results$time_fit_2_selected_model = mapply(
  function(selected_model, row_id) {
    time_column = fit_2_time_columns_by_model[[selected_model]]
    df_all_results[row_id, time_column]
  },
  df_all_results$selected_model,
  seq_len(nrow(df_all_results))
)

# now the time without the model selection procedure
colnames(df_all_results)
dim(df_all_results)[1]/3
time_to_consider_only_fitting_correct_model = c("time_quantities_D",                              
                                                "time_beta_hat",
                                                "time_compute_empirical_wv",
                                                "time_missingness_model",
                                                "time_fit_2_selected_model",
                                                "time_construct_var_cov_residuals_selected_model",
                                                "time_var_cov_beta_hat"
                                                )
                                                
df_all_results$time_procedure_without_model_selection = apply(df_all_results, 1, function(row) {
  sum(as.numeric(row[time_to_consider_only_fitting_correct_model]))
})

total_time_all_stations_fit_2_selected_model = sum(df_all_results$time_procedure_without_model_selection)
total_time_all_stations_fit_2_selected_model_hours = total_time_all_stations_fit_2_selected_model / (60^2)
total_time_all_stations_fit_2_selected_model_hours






