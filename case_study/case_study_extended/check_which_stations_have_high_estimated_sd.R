rm(list=ls())

# load all stations with mle also 
load("R/case_study_extended/results/mat_result_simulation_2025-01-06_17-45-59.rda")
length(unique(df_all_results$station_name))
df_all_results$prop_missing = (df_all_results$n_without_missing_value -df_all_results$n_with_missing_value) / df_all_results$n_without_missing_value

boxplot(df_all_results$beta_hat_trend , df_all_results$beta_hat_trend_mle)
boxplot(df_all_results$std_beta_hat_trend , df_all_results$std_beta_hat_trend_mle)

id_to_check = which(df_all_results$std_beta_hat_trend > 1)
df_sub = df_all_results[id_to_check, ]
df_sub


for(i in seq(dim(df_sub)[1])){
  i=1
  # get station name
  station_name = df_sub[i, "station_name"]
  
  # get dimension
  dimension = df_sub[i, "component"]
  
  # load data
  station_data = gmwmx2::download_station_ngl(station_name = station_name)
  station_data$df_equipment_software_changes
  # plot
  plot(station_data$df_position$modified_julian_day, station_data$df_position$northings_fractional_portion)
  
  # extract y
  
  
  # create design matrix 
  # create full index
  all_mjd_index <- seq(head(station_data$df_position$modified_julian_day, 1), tail(station_data$df_position$modified_julian_day, 1), by = 1)
  
  # create all jumps by combining jumps due to equipment change and jumps due to earthquakes
  jumps <- c(
    station_data$df_equipment_software_changes$modified_julian_date,
    station_data$df_earthquakes$modified_julian_date
  )
  
  # if multiple jumps  to prevent not invertible matrix
  jumps <- sort(unique(jumps))
  
  
  
  
  
  filter_values_too_close <- function(vec, delta = 5) {
    if(length(vec)==0 || length(vec) == 1){
      return(vec)
    }else {
      result <- vec[1]
      
      # Loop through the rest of the vector
      for (i in 2:length(vec)) {
        # Check if the difference between the current value and the last kept value is greater than delta
        if (abs(vec[i] - tail(result, 1)) >= delta) {
          result <- c(result, vec[i])  # Keep the current value
        }
      }
      return(result)
      
    }
  }
  
  # remove too close jumps 
  jumps = filter_values_too_close(jumps)
  
  
  # remove jumps that are specified outside of range of data
  jumps_inside_range = dplyr::between(jumps, left = head(station_data$df_position$modified_julian_day, 1), 
                                      right= tail(station_data$df_position$modified_julian_day, 1))
  
  # select only jumps inside range
  jumps = jumps[jumps_inside_range]
  jumps
  
  vec_earthquakes_index_mjd <- c(station_data$df_earthquakes$modified_julian_date)
  
  # if multiple earthquakes to prevent not invertible matrix
  vec_earthquakes_index_mjd <- sort(unique(vec_earthquakes_index_mjd))
  
  
  vec_earthquakes_index_mjd = filter_values_too_close(vec_earthquakes_index_mjd)
  
  # filter earthquakes that would be outside
  earthquake_inside_range = dplyr::between(vec_earthquakes_index_mjd, left = head(station_data$df_position$modified_julian_day, 1), 
                                           right= tail(station_data$df_position$modified_julian_day, 1))
  
  # select only jumps inside range
  vec_earthquakes_index_mjd = vec_earthquakes_index_mjd[earthquake_inside_range]
  vec_earthquakes_index_mjd
  
  if (length(jumps) == 0) {
    jumps <- NULL
  }
  
  # create design matrix
  X <- create_X_matrix(
    all_mjd_index = all_mjd_index,
    jumps = jumps,
    n_seasonal = 2,
    vec_earthquakes_index_mjd = vec_earthquakes_index_mjd,
    vec_earthquakes_relaxation_time = NULL
  )
  
}
  
  
  
station_data = download_station_ngl(station_name = station_name)


# optional plot
# plot(station_data$df_position$modified_julian_day, station_data$df_position$eastings_fractional_portion)


# ------------------------------------ Start fitting GMWMX





# create design matrix 
# create full index
all_mjd_index <- seq(head(station_data$df_position$modified_julian_day, 1), tail(station_data$df_position$modified_julian_day, 1), by = 1)

# create all jumps by combining jumps due to equipment change and jumps due to earthquakes
jumps <- c(
  station_data$df_equipment_software_changes$modified_julian_date,
  station_data$df_earthquakes$modified_julian_date
)

# if multiple jumps  to prevent not invertible matrix
jumps <- sort(unique(jumps))





filter_values_too_close <- function(vec, delta = 5) {
  if(length(vec)==0 || length(vec) == 1){
    return(vec)
  }else {
    result <- vec[1]
    
    # Loop through the rest of the vector
    for (i in 2:length(vec)) {
      # Check if the difference between the current value and the last kept value is greater than delta
      if (abs(vec[i] - tail(result, 1)) >= delta) {
        result <- c(result, vec[i])  # Keep the current value
      }
    }
    return(result)
    
  }
}

# remove too close jumps 
jumps = filter_values_too_close(jumps)


# remove jumps that are specified outside of range of data
jumps_inside_range = dplyr::between(jumps, left = head(station_data$df_position$modified_julian_day, 1), 
                                    right= tail(station_data$df_position$modified_julian_day, 1))

# select only jumps inside range
jumps = jumps[jumps_inside_range]
jumps

vec_earthquakes_index_mjd <- c(station_data$df_earthquakes$modified_julian_date)

# if multiple earthquakes to prevent not invertible matrix
vec_earthquakes_index_mjd <- sort(unique(vec_earthquakes_index_mjd))


vec_earthquakes_index_mjd = filter_values_too_close(vec_earthquakes_index_mjd)

# filter earthquakes that would be outside
earthquake_inside_range = dplyr::between(vec_earthquakes_index_mjd, left = head(station_data$df_position$modified_julian_day, 1), 
                                    right= tail(station_data$df_position$modified_julian_day, 1))

# select only jumps inside range
vec_earthquakes_index_mjd = vec_earthquakes_index_mjd[earthquake_inside_range]
vec_earthquakes_index_mjd

if (length(jumps) == 0) {
  jumps <- NULL
}

# create design matrix
X <- create_X_matrix(
  all_mjd_index = all_mjd_index,
  jumps = jumps,
  n_seasonal = 2,
  vec_earthquakes_index_mjd = vec_earthquakes_index_mjd,
  vec_earthquakes_relaxation_time = NULL
)




# dim(X)

# obtain X_sub
id_X_sub <- which(rownames(X) %in% station_data$df_position$modified_julian_day)
X_sub <- X[id_X_sub, ]


for(component_id in seq(3)){
  
  # component_id=1
  
  component = c("N", "E", "V")[component_id]
  
  
  # -------------------------- GMWMX
  
  # Record start time
  start_time_gmwmx <- Sys.time()
  
  # Extract Y given specified component
  if (component == "N") {
    y <- station_data$df_position$northings_fractional_portion
  } else if (component == "E") {
    y <-  station_data$df_position$eastings_fractional_portion
  } else if (component == "V") {
    y <-  station_data$df_position$vertical_fractional_portion
  }
  
  
  
  # obtain beta hat
  beta_hat <- .lm.fit(y = y, x = X_sub)$coefficients
  
  # check for inverse

  
  # obtain residuals
  # # obtain observed residuals
  eps_hat_sub <- y - X_sub %*% beta_hat
  
  # create vector that contains either estimated residual or 0 if data point is not observed
  eps_hat_filled <- vector(mode = "numeric", length = length(all_mjd_index))
  
  # fill in observed residuals when we observe data
  eps_hat_filled[id_X_sub] <- eps_hat_sub
  
  # compute empirical wv variance on the "filled" vector of residuals
  wv_emp_eps_hat_filled <- wv::wvar(eps_hat_filled)
  
  # plot
  # plot(wv_emp_eps_hat_filled)
  
  # define vector of observed index
  vec_omega <- as.numeric(all_mjd_index %in% station_data$df_position$modified_julian_day)
  