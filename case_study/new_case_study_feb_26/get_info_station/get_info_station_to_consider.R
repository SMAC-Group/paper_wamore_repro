# clean ws
rm(list=ls())

# pkg
library(rvest)
library(dplyr)
library(sf)
library(dplyr)
library(httr2)
library(furrr)
library(data.table)


# load all station from NGL
# URL of the file
# this is from thislik in the page https://geodesy.unr.edu/  # from Download list of GPS station latitude, longitude, and heights in IGS20
url <- "https://geodesy.unr.edu/gps_timeseries/IGS20/llh/llh.out"

# Read the table directly from the URL
df_station_details <- read.table(
  url,
  header = FALSE,
  stringsAsFactors = FALSE,
  fill = TRUE
)
colnames(df_station_details) <- c("station_name", "latitude", "longitude", "height")

# ------------
# check if its the same as the link All Stations Processed at https://geodesy.unr.edu/
url <- "https://geodesy.unr.edu/NGLStationPages/GlobalStationList"

# read the webpage
page <- read_html(url)

# extract tables
tables <- page %>% html_table(fill = TRUE)

# the first table contains the station list
stations_processed <- unlist(tables[[1]], use.names = FALSE)

# inspect
head(df_station_details)
all(df_station_details[,1] %in% stations_processed) 
all(stations_processed %in% df_station_details[,1])
mean(df_station_details[,1] %in% stations_processed)
mean(stations_processed %in% df_station_details[,1])

# create df
df_station_processed = data.frame(station_name = stations_processed)

# okay so we gonna merge station processed with station details to have the lat and long of all stations processd
df_station_processed_details = dplyr::left_join(df_station_processed, df_station_details, by="station_name")

# check if NA
sum(is.na(df_station_processed_details))

# clean NA
df_station_processed_details =  na.omit(df_station_processed_details)

# check range of latitue and longitude
apply(df_station_processed_details[,c("latitude","longitude")], 2, range)

# rescale longitude to be between -180 and 180
df_station_processed_details$longitude <- ifelse(df_station_processed_details$longitude < -180,
                                                 df_station_processed_details$longitude + 360,
                                                 df_station_processed_details$longitude)


# plot in map to select only station in a geographic zone, then we will launch a large load and analyze job on the cluster and then we will relaunch the analysis, actually  for the pre analysis no problem running in local mltisession 
par(mar=c(2.5,3.5,1,1))

# sett plot limits
xlims = c(-180, 180)
ylims = c(-90,90)

# plot
plot(NA, xlim = xlims, ylim = ylims, las = 1,
     ylab = "",xlab="",
     xaxt="n", yaxt="n"
)

# Define longitude labels (X° E/W)
lon_labels <- sapply(seq(-180, 180, by=30), function(x) {
  if (x < 0) paste0(abs(x), "° W")
  else if (x > 0) paste0(x, "° E")
  else "0°"
})

# Define latitude labels (X° N/S)
lat_labels <- sapply(seq(-90, 90, by=20), function(y) {
  if (y < 0) paste0(abs(y), "° S")
  else if (y > 0) paste0(y, "° N")
  else "0°"
})

# Plot the axes
axis(side = 1, at = seq(-180, 180, by=30), labels = lon_labels)
axis(side = 2, at = seq(-90, 90, by=20), labels = lat_labels, las=1)

tmp=tempdir()
world <- geodata::world(path = tmp)
countries_sf <-sf::st_as_sf(world)
plot(countries_sf$geometry, add = TRUE, border = "black", lwd = 2)

my_col = c("#e96bff")
make_transparent <- function(col, alpha = 1) {
  # alpha can be in [0, 1] or [0, 255]
  alpha <- ifelse(alpha <= 1, alpha * 255, alpha)
  alpha <- pmin(pmax(alpha, 0), 255)
  
  grDevices::adjustcolor(col, alpha.f = alpha / 255)
}
my_col_trans = make_transparent(my_col,alpha = .4)


# add points for all stations
points(x=df_station_processed_details$longitude,
       y=df_station_processed_details$latitude, col=my_col_trans, pch=16)


# setgeo boundaries
abline(v = -180)
abline(v = -45)
abline(h = 10)
abline(h = 75)

# check all stations processed for which we have details that are in this zone
df_station_processed_details_sub = df_station_processed_details %>% 
  dplyr::filter(longitude > -180) %>%
  dplyr::filter(longitude < -45) %>%
  dplyr::filter(latitude >10) %>%
  dplyr::filter(latitude < 75)

dim(df_station_processed_details_sub)
# check how much time it take for 10 stations:
# set parallel plan for Linux
plan(multisession)  # efficient parallel execution on Linux/Mac

# function to process one station
process_station <- function(station_name_i) {
  # wrap in tryCatch to handle errors
  tryCatch({
    
    file_name <- tempfile()
    address = paste0("https://geodesy.unr.edu/gps_timeseries/IGS20/tenv3/IGS20/", station_name_i, ".tenv3")
    # download file with timeout
    req <- request(address) %>% req_timeout(60)
    resp <- req_perform(req)
    
    # If HTTP error, stop
    if (resp_status(resp) >= 400) stop("HTTP error")
    
    writeBin(resp_body_raw(resp), file_name)
    
    # read data
    df_position <- data.table::fread(file_name, header = TRUE)
    
    # first and last date
    first_date <- as.Date(head(df_position$YYMMMDD, 1), format="%y%b%d")
    last_date  <- as.Date(tail(df_position$YYMMMDD, 1), format="%y%b%d")
    
    # full sequence of dates
    seq_dates <- seq(first_date, last_date, by = "day")
    dates_in_df <- as.Date(df_position$YYMMMDD, format="%y%b%d")
    
    nbr_not_observed_data_points <- sum(!(seq_dates %in% dates_in_df))
    nbr_observed_data_points     <- sum(seq_dates %in% dates_in_df)
    total_length_if_all_observed <- length(seq_dates)
    proportion_missing           <- nbr_not_observed_data_points / total_length_if_all_observed
    
    # return results
    data.frame(
      station_name = station_name_i,
      first_date = first_date,
      last_date = last_date,
      total_length_if_all_observed = total_length_if_all_observed,
      nbr_observed_data_points = nbr_observed_data_points,
      nbr_not_observed_data_points = nbr_not_observed_data_points,
      proportion_missing = proportion_missing
    )
    
  }, error = function(e) {
    # handle errors: return NA for all fields except station name
    message("Error for station ", station_name_i, ": ", e$message)
    data.frame(
      station_name = station_name_i,
      first_date = as.Date(NA),
      last_date = as.Date(NA),
      total_length_if_all_observed = NA,
      nbr_observed_data_points = NA,
      nbr_not_observed_data_points = NA,
      proportion_missing = NA
    )
  })
}

# run in parallel (that is long (10 min or so)) commented out now and saved 
# df_info_list <- future_map(df_station_processed_details_sub$station_name, process_station, .progress = TRUE)

# combine results
df_info_ts<- data.table::rbindlist(df_info_list)
df_station_processed_details_and_info_ts_sub = dplyr::left_join(df_station_processed_details_sub, df_info_ts, by="station_name")
save(df_station_processed_details_and_info_ts_sub, file = "R/new_case_study_fev_26/get_info_station/data/df_station_processed_details_and_info_ts_sub.rda")

# now check how many stations we have with long time series and with missing values not too high
#first explore the distribution of the duration of the time series
summary(df_station_processed_details_and_info_ts_sub$total_length_if_all_observed / 365.25)
hist(df_station_processed_details_and_info_ts_sub$total_length_if_all_observed/ 365.25)

# of real observed data points
summary(df_station_processed_details_and_info_ts_sub$nbr_observed_data_points / 365.25)
hist(df_station_processed_details_and_info_ts_sub$nbr_observed_data_points/ 365.25)

# boxplot of prop missing
boxplot(df_station_processed_details_and_info_ts_sub$proportion_missing)
mean(df_station_processed_details_and_info_ts_sub$proportion_missing==0)


df_station_to_analyze  =df_station_processed_details_and_info_ts_sub  %>% dplyr::filter(proportion_missing < .4) %>%
  dplyr::filter(total_length_if_all_observed > 365.25*10) 

dim(df_station_to_analyze)
boxplot(df_station_to_analyze$proportion_missing)
boxplot(df_station_to_analyze$total_length_if_all_observed/365.25)
save(df_station_to_analyze, file = "R/new_case_study_fev_26/get_info_station/data/df_station_to_analyze.rda")


# plot these station
# plot in map to select only station in a geographic zone, then we will launch a large load and analyze job on the cluster and then we will relaunch the analysis, actually  for the pre analysis no problem running in local mltisession 
par(mar=c(2.5,3.5,1,1))

# sett plot limits
xlims = c(-180, -45)
ylims = c(-10,90)

# plot
plot(NA, xlim = xlims, ylim = ylims, las = 1,
     ylab = "",xlab="",
     xaxt="n", yaxt="n"
)

# Define longitude labels (X° E/W)
lon_labels <- sapply(seq(-180, 180, by=30), function(x) {
  if (x < 0) paste0(abs(x), "° W")
  else if (x > 0) paste0(x, "° E")
  else "0°"
})

# Define latitude labels (X° N/S)
lat_labels <- sapply(seq(-90, 90, by=20), function(y) {
  if (y < 0) paste0(abs(y), "° S")
  else if (y > 0) paste0(y, "° N")
  else "0°"
})

# Plot the axes
axis(side = 1, at = seq(-180, 180, by=30), labels = lon_labels)
axis(side = 2, at = seq(-90, 90, by=20), labels = lat_labels, las=1)

tmp=tempdir()
world <- geodata::world(path = tmp)
countries_sf <-sf::st_as_sf(world)
plot(countries_sf$geometry, add = TRUE, border = "black", lwd = 2)

my_col = c("#e96bff")
make_transparent <- function(col, alpha = 1) {
  # alpha can be in [0, 1] or [0, 255]
  alpha <- ifelse(alpha <= 1, alpha * 255, alpha)
  alpha <- pmin(pmax(alpha, 0), 255)
  
  grDevices::adjustcolor(col, alpha.f = alpha / 255)
}
my_col_trans = make_transparent(my_col,alpha = .4)


# add points for all stations
points(x=df_station_to_analyze$longitude,
       y=df_station_to_analyze$latitude, col=my_col_trans, pch=16)



















