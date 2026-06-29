# the position time series given in  .tenv3 format
# README http://geodesy.unr.edu/gps_timeseries/README_tenv3.txt
# http://geodesy.unr.edu/gps_timeseries/README_txyz2.txt
# https://www.unavco.org/data/web-services/documentation/gps-position-documentation.html
library(stringr)

# in gage network, station format is .pos

# we want to compare and understand these 2 formats
# load from Nevada Geodetic Laboratory for station 1LSU
system("wget -O R/case_study_extended/data/1LSU.tenv3 http://geodesy.unr.edu/gps_timeseries/tenv3/IGS14/1LSU.tenv3")

# load xyz file
system("wget -O R/case_study_extended/data/1LSU.txyz2 http://geodesy.unr.edu/gps_timeseries/txyz/IGS14/1LSU.txyz2")

# save in a dataframe
df_tenv3 = read.table("R/case_study_extended/data/1LSU.tenv3", header = T)
df_txyz2 =  read.table("R/case_study_extended/data/1LSU.txyz2", header = F)

# see description here: http://geodesy.unr.edu/gps_timeseries/README_txyz2.txt


# load table from .pos format of UNAVCO
extract_reference_position_and_ts = function(file_name){
  # file_name needs to be a .pos file
  # determine how many header lines
  con = file(file_name, "r")
  skip = 1
  while ( TRUE ) {
    line = readLines(con, n = 1)
    if ( startsWith(line, "NEU Reference position") ) {
      numbers <- str_extract_all(line, "-?\\d+\\.?\\d*")[[1]]
      numbers
      ref_north = as.double(numbers[1])
      ref_east = as.double(numbers[2])
      ref_up = as.double(numbers[3])
    }
    if ( startsWith(line, "XYZ Reference position") ) {
      numbers <- str_extract_all(line, "-?\\d+\\.?\\d*")[[1]]
      numbers
      ref_X = as.double( numbers[1])
      ref_Y = as.double(numbers[2])
      ref_Z  = as.double(numbers[3])
    }
    if ( startsWith(line, "End Field Description") ) {
      break
    }
    skip = skip + 1
  }
  close(con)
  df_pos = read.table(file_name, skip = skip, header = T)
  ret = list("ref_neu" = c(ref_north, ref_east, ref_up),
             "ref_xyz" = c(ref_X, ref_Y, ref_Z),
             "df" = df_pos)
  
  
}


station_file_name = "R/case_study_extended/data/1LSU.pbo.igs14.pos"
lst_1LSU = extract_reference_position_and_ts(station_file_name)
lst_1LSU$ref_neu %>% print(digits = 22)
lst_1LSU$ref_xyz

# checkhow to compute dE
df_pos = lst_1LSU$df
ref_X = lst_1LSU$ref_xyz[1]
ref_N = lst_1LSU$ref_neu[1]


# plot the Difference in North component from NEU reference position, meters
plot(df_pos$JJJJJ.JJJJ, df_pos$dN, type="l")

# plot northings (m), fractional portion
plot(df_tenv3$X__MJD, df_tenv3[,11] ,type="l")

# plot Difference in East component from NEU reference position, meters
plot(df_pos$JJJJJ.JJJJ, df_pos$dE, type="l")

# plot eastings (m), fractional portion
plot(df_tenv3$X__MJD, df_tenv3[,9] ,type="l")


# plot Difference in vertical component from NEU reference position, meters
plot(df_pos$JJJJJ.JJJJ, df_pos$dU, type="l")

# plot vertical (m), fractional portion
plot(df_tenv3$X__MJD, df_tenv3[,13] ,type="l")


fit1 = lm(dU~JJJJJ.JJJJ, data = df_pos)
colnames(df_tenv3)[13]
fit2 = lm(X____up.m.~X__MJD, data = df_tenv3)
fit2


# In conclusion, the NGL provide northing, easting and  vertical difference from the reference meridian, the equator or the height assumed by the antenna
# data at UNAVCO are given such that dE, dU and DN are difference between the and the NEU reference position of the station
# since we are interested in estimating the trend, this returns the same

options(scipen=999)
coef(fit1)
coef(fit2)


# that seems to be it


# maybe it would be interesting to compare MIDAS velocity solutions with the solutions provieded by UNAVCO



# load midas solution
# detail on how the fit is performed here:
# http://geodesy.unr.edu/explanationofplots.php
system("wget -O R/case_study_extended/data/estimated_velocities_midas.txt http://geodesy.unr.edu/velocities/midas.IGS14.txt")

# load velocities provided by UNAVCO
file_name <- "R/case_study_extended/data/pbo.final_igs14.vel"
df_velocities_pbo <- read.table(file_name, skip = 35, header = T, sep = "", fill = TRUE)
df_velocities_pbo$first_epoch <- as.character(df_velocities_pbo$first_epoch)
df_velocities_pbo$last_epoch <- as.character(df_velocities_pbo$last_epoch)
df_velocities_pbo <- df_velocities_pbo %>% dplyr::select(StationName, first_epoch, last_epoch, dN.dt, dE.dt, dU.dt, SNd, SEd, SUd)

df_velocities_pbo$first_epoch_converted <- sapply(df_velocities_pbo$first_epoch, function(x) {
  # Convert to numeric and then format to YYYYMMDDHHMMSS
  numeric_date <- as.numeric(x)
  
  # Extract the components
  year <- floor(numeric_date / 1e10) # Get the year (YYYY)
  month <- floor((numeric_date %% 1e10) / 1e8) # Get the month (MM)
  day <- floor((numeric_date %% 1e8) / 1e6) # Get the day (DD)
  hour <- floor((numeric_date %% 1e6) / 1e4) # Get the hour (HH)
  minute <- floor((numeric_date %% 1e4) / 100) # Get the minute (MM)
  second <- numeric_date %% 100 # Get the second (SS)
  
  # Format to YYYYMMDDHHMMSS
  sprintf("%04d%02d%02d%02d%02d%02d", year, month, day, hour, minute, second)
})

df_velocities_pbo$last_epoch_converted <- sapply(df_velocities_pbo$last_epoch, function(x) {
  # Convert to numeric and then format to YYYYMMDDHHMMSS
  numeric_date <- as.numeric(x)
  
  # Extract the components
  year <- floor(numeric_date / 1e10) # Get the year (YYYY)
  month <- floor((numeric_date %% 1e10) / 1e8) # Get the month (MM)
  day <- floor((numeric_date %% 1e8) / 1e6) # Get the day (DD)
  hour <- floor((numeric_date %% 1e6) / 1e4) # Get the hour (HH)
  minute <- floor((numeric_date %% 1e4) / 100) # Get the minute (MM)
  second <- numeric_date %% 100 # Get the second (SS)
  
  # Format to YYYYMMDDHHMMSS
  sprintf("%04d%02d%02d%02d%02d%02d", year, month, day, hour, minute, second)
})


# check how many unique station for which we have velocities
length(unique(df_velocities_pbo$StationName)) # 2586


# define function
convert_to_mjd <- function(date_str) {
  # Parse the input date string (YYYYMMDDHHMMSS)
  dt <- as.POSIXct(date_str, format = "%Y%m%d%H%M%S", tz = "UTC")
  
  # Calculate Julian Date
  jd <- as.numeric(dt) / 86400 + 2440587.5
  
  # Calculate Modified Julian Date
  mjd <- jd - 2400000.5
  
  return(mjd)
}

# convert_to_mjd(df_velocities_pbo$first_epoch_converted[1])
df_velocities_pbo$first_epoch_in_mjd <- convert_to_mjd(df_velocities_pbo$first_epoch_converted)
df_velocities_pbo$last_epoch_in_mjd <- convert_to_mjd(df_velocities_pbo$last_epoch_converted)

# consider the longer
df_velocities_pbo$length_time_frame <- df_velocities_pbo$last_epoch_in_mjd - df_velocities_pbo$first_epoch_in_mjd

# filter df pbo station to get the ones we estimated
df_velocities_pbo_1_row_per_station <- df_velocities_pbo %>%
  group_by(StationName) %>% # Replace 'station' with the actual column name representing stations
  filter(length_time_frame == max(length_time_frame)) %>%
  ungroup() %>%
  rename(station_name = StationName)


# subset estimated velocities from MIDA estimated
# http://geodesy.unr.edu/velocities/midas.readme.txt
df_velocities_midas = read.table("R/case_study_extended/data/estimated_velocities_midas.txt")
df_velocities_midas_sub = df_velocities_midas[, c(1,5,9,10,11,12,13,14,25,26,27)]
colnames(df_velocities_midas_sub) = c("station_name", "time_serie_duration", 
                                      "east_velocity", "north_velocity", "up_velocity",
                                      "east_velocity_uncertainty",  "north_velocity_uncertainty", "up_velocity_uncertainty",
                                      "latitude", "longitude",  "height")
length(unique(df_velocities_midas_sub$station_name))
dim(df_velocities_midas_sub)
# merge gmwmx estimate and PBO
df_velocities_midas_and_pbo <- dplyr::left_join(
                                                df_velocities_pbo_1_row_per_station,
                                                df_velocities_midas_sub,
                                                by="station_name"
                                                )

# compare
plot(df_velocities_midas_and_pbo$dN.dt, df_velocities_midas_and_pbo$north_velocity)
plot(df_velocities_midas_and_pbo$dE.dt, df_velocities_midas_and_pbo$east_velocity)
plot(df_velocities_midas_and_pbo$dU.dt, df_velocities_midas_and_pbo$up_velocity)

# uncertainty
plot(df_velocities_midas_and_pbo$SNd, df_velocities_midas_and_pbo$north_velocity_uncertainty)
plot(df_velocities_midas_and_pbo$SEd, df_velocities_midas_and_pbo$east_velocity_uncertainty)
plot(df_velocities_midas_and_pbo$SUd, df_velocities_midas_and_pbo$up_velocity_uncertainty)


#extract dN and try to obtain it manually 
df_pos$dN_manual = (df_pos$NLat- ref_N) 

ref_N
df_pos$NLat[1]%>%print(digits = 22) 
df_pos$NLat[1]-ref_N
df_pos$dN[1]
plot(x= df_pos$JJJJJ.JJJJ, y=df_pos$dN, type="l")
plot(x= df_pos$JJJJJ.JJJJ, y=df_pos$NLat ,type="l")
plot(x= df_pos$JJJJJ.JJJJ, y=df_pos$dN_manual, col="red", type="l")
plot(x= df_pos$JJJJJ.JJJJ, y=df_pos$dN, type="l")
# 3 no idea about the scaling...
lines(x= df_pos$JJJJJ.JJJJ, y=df_pos$dN_manual*100000, col="red")

# compare latitude between the two files
plot(x= df_pos$JJJJJ.JJJJ, y=df_pos$NLat, type="l")
lines(df_tenv3$X__MJD, y = df_tenv3[,21], col="red")

# compare the two time series on which is estimated the trend for both coordinate system
plot(x=df_pos$JJJJJ.JJJJ, y = df_pos$dN, type="l")
plot(x=df_tenv3$X__MJD, y = df_tenv3[,11], type="l")


fit1 = lm(dN~JJJJJ.JJJJ, data = df_pos)
fit1
colnames(df_tenv3)[11]
fit2 = lm(X_north.m.~X__MJD, data = df_tenv3)
fit2

# the problem is what is the reference then ?
# if we load the file here http://geodesy.unr.edu/NGLStationPages/llh.out
# system("wget -O R/case_study_extended/data/list_stations_lat_long.txt http://geodesy.unr.edu/NGLStationPages/llh.out")
# df_stations_lat_long = read.table("R/case_study_extended/data/list_stations_lat_long.txt")
# colnames(df_stations_lat_long) =c("station_name", "latitude", "longitude", "height")
# 
# # find the station we are considering between the two data repository
# id_station = which(df_stations_lat_long$station_name =="1LSU")
# ref_lat_ngl = df_stations_lat_long[id_station, "latitude"] %>% print(digits = 22)
# ref_N %>% print(digits = 22)

# check the two different reference
# ref_lat_ngl - ref_N
# 
# # plot dN obtained from NGL
# plot(df_tenv3$X__MJD, (df_tenv3[,21] - ref_lat_ngl), type="l")
# plot(df_pos$JJJJJ.JJJJ, df_pos$dN, type="l")


# head(df_tenv3[,21]) %>% print(digits = 22)

# try to undertand wat is plotted on page # http://geodesy.unr.edu/NGLStationPages/stations/1LSU.sta
# read http://geodesy.unr.edu/explanationofplots.php
plot(df_tenv3$X__MJD, y =  df_tenv3[,9], type="l")
plot(df_tenv3$X__MJD, y = df_tenv3[,11], type="l")

# try to compute DN on .tenv3

length(df_pos$JJJJJ.JJJJ)
length(df_tenv3$X__MJD)

# get the station list of all station and 
s

# 
# http://geodesy.unr.edu/NGLStationPages/DataHoldings.txt