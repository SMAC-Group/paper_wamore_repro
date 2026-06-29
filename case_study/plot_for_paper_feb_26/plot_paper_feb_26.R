rm(list=ls())

library(tikzDevice)
#-------------------------------------- plot of many stations and major cities using etopo


make_transparent <- function(colors, alpha = 0.5) {
  # Ensure alpha is between 0 and 1
  if(alpha < 0 || alpha > 1) {
    stop("Alpha value must be between 0 and 1")
  }
  
  # Convert colors to RGB and add alpha
  transparent_colors <- sapply(colors, function(col) {
    rgb_val <- col2rgb(col) / 255
    rgb(rgb_val[1], rgb_val[2], rgb_val[3], alpha = alpha)
  })
  
  return(transparent_colors)
}



# get all stations
df_all_stations = gmwmx2::download_all_stations_ngl()
range(df_all_stations$longitude)
df_all_stations$longitude <- ifelse(
  df_all_stations$longitude < -180,
  df_all_stations$longitude + 360,
  df_all_stations$longitude
)
range(df_all_stations$longitude)
range(df_all_stations$latitude)







tikz(file  = "R/plot_for_paper_feb_26/north_american_coast.tex", width = 7.5, height = 6, standAlone = T)



# plot all long stations
val_left_side = 5.1
par(mar=c(2.5,val_left_side,1,1))

# sett plot limits
xlims = c(-91.5, -71)
ylims = c(31.5,39)

# plot
plot(NA, xlim = xlims, ylim = ylims, las = 1,
     ylab = "",xlab="",
     xaxt="n", yaxt="n"
)

# Define longitude labels (X° E/W)
delta_long = 5
lon_labels <- sapply(seq(-180, 180, by=delta_long), function(x) {
  if (x < 0) paste0(abs(x), "°W")
  else if (x > 0) paste0(x, "°E")
  else "0°"
})

delta_lat =2
# Define latitude labels (X° N/S)
lat_labels <- sapply(seq(-90, 90, by=delta_lat), function(y) {
  if (y < 0) paste0(abs(y), "°S")
  else if (y > 0) paste0(y, "°N")
  else "0°"
})

# Plot the axes
cex_lab=1.5
axis(side = 1, at = seq(-180, 180, by=delta_long), labels = lon_labels, cex.axis= cex_lab)
axis(side = 2, at = seq(-90, 90, by=delta_lat), labels = lat_labels, las=1, cex.axis= cex_lab)


# load relief
library(raster)

relief <- raster("R/case_study_extended/relief/new_etopo/exportImage.tiff")

# generate color palette
# Read the color scheme from the .pg file
pal <- read.table("R/case_study/color/ETOPO1.pg")
pal <- as.matrix(pal[nrow(pal):1, ])

f <- function(row) {
  rgb(red = row[1] / 256, green = row[2] / 256, blue = row[3] / 256, alpha = .35)
}
cols <- apply(pal[, 2:4], 1, f)
breaks <- unique(c(-11500, pal[, 1]))
raster::plot(relief, col = cols, breaks = breaks, las = 1, add = T, legend = F)



tmp=tempdir()
world <- geodata::world(path = tmp)
library(sf)
countries_sf <- st_as_sf(world)
plot(countries_sf$geometry, add = TRUE, border = "black", lwd = 1)


# filter points only stations in map
df_all_stations_sub = df_all_stations %>% dplyr::filter(latitude < ylims[2]+1, latitude > ylims[1]-1,
                                                        longitude < xlims[2]+1, longitude > xlims[1]-1)

light_purple <-  "#A97FD2"
points(df_all_stations_sub$longitude, df_all_stations_sub$latitude, pch=16, col=make_transparent(light_purple, alpha = 0.8))



# add grid
for(i in seq(-180, 180, by=delta_long)){
  abline(v = i, col="grey60", lty=2)
}

for(i in seq(-90, 90, by=delta_lat)){
  abline(h = i, col="grey60", lty=2)
}


# add some cities
library(tibble)
df_city = tibble(address=c( "Memphis", "Charlotte", "Nashville", "Atlanta"))

library(tidygeocoder)
df_geo <- df_city %>%
  geocode_combine(
    queries = list(
      list(method = 'osm')
    ),
    global_params = list(address = 'address'),
    cascade = FALSE
  )


df_city_2 = cbind(df_city, df_geo)
points(x=df_city_2$lon, y= df_city_2$lat, pch=15, col="black", cex=1.5)

cex_size_city = 1.4
for(i in seq(dim(df_city_2)[1])){
  # i=1
  text(x=df_city_2$lon[i], y = df_city_2$lat[i],
       labels = df_city_2$address[i],
       adj=c(.5,-1.8),col="black",
       cex = cex_size_city )
}
add_us_inset_aligned <- function(xlims, ylims,
                                 width_frac = 0.35,  # make wider (was 0.25)
                                 height_frac = NULL, # auto-compute from aspect ratio
                                 bg = "white") {
  
  op <- par(no.readonly = TRUE)
  on.exit(par(op), add = TRUE)
  
  plt <- par("plt")
  
  # US extent (CONUS)
  us_x <- c(-130, -61)
  us_y <- c(24, 50)
  
  # Compute inset width
  inset_width <- (plt[2] - plt[1]) * width_frac
  
  # Preserve aspect ratio if height not specified
  if (is.null(height_frac)) {
    us_ratio <- diff(us_y) / diff(us_x)
    inset_height <- inset_width * us_ratio
  } else {
    inset_height <- (plt[4] - plt[3]) * height_frac
  }
  
  fig_coords <- c(
    plt[2] - inset_width,
    plt[2],
    plt[3],
    plt[3] + inset_height
  )
  
  par(fig = fig_coords, new = TRUE, mar = c(0,0,0,0), xaxs="i", yaxs="i")
  
  plot(NA, xlim = us_x, ylim = us_y, axes = FALSE, xlab = "", ylab = "")
  rect(us_x[1], us_y[1], us_x[2], us_y[2], col = bg, border = NA)
  
  plot(countries_sf$geometry, add = TRUE,
       col = "grey92", border = "grey35", lwd = 0.6)
  
  rect(xlims[1], ylims[1], xlims[2], ylims[2],
       col = adjustcolor("grey40", alpha.f = 0.35),
       border = "grey20", lwd = 1.2)
  
  box(lwd = 1)
}

# Call it
add_us_inset_aligned(xlims, ylims, width_frac = 0.3, height_frac=.2)
box()


dev.off()
# 
# 
# 
# #  compile in pdf
# system("lualatex -output-directory='R/plot_for_paper_feb_26/' R/plot_for_paper_feb_26/north_american_coast.tex")
# 




station_data <- gmwmx2::download_station_ngl("1LSU")

# -------------------------- time series plot

tikz(file  = "R/plot_for_paper_feb_26/ts.tex", width = 9, height = 4, standAlone = T)


  
  x <- station_data
  
  # --- Convert MJD -> Date
  x$df_position$date <- as.Date(x$df_position$modified_julian_day, origin = "1858-11-17")
  
  all_dates = seq(min(x$df_position$date), max(x$df_position$date), by = "day")
  df = data.frame(date = all_dates)
  df = dplyr::left_join(df, x$df_position, by = "date")
  
  # --- Find missing days (as Date)
  # all_dates <- seq(min(x$df_position$date), max(x$df_position$date), by = "day")
  # missing_dates <- all_dates[!all_dates %in% x$df_position$date]
  
  # layout
  mat_layout <- matrix(c(1, 2, 3), ncol = 1, nrow = 3)
  layout(mat_layout, heights = c(1, 1, 1.45))
  
  par(mar = c(1, 7.3, 1.5, 1))
  side_label_y <- 5
  side_label_x <- 2.8
  
  # ---- NORTH
  cex_axis_val = 1.4
  plot(df$date,df$northings_fractional_portion, xlab = "", ylab = "", las = 1, cex.axis=cex_axis_val , xaxt="n", type="l")
 
  grid(col = "grey90", lty = 2)
  
  lines(df$date,df$northings_fractional_portion      )
  # abline(v = missing_dates, col = "white")   # <- vectorized, no loop
  # 
  cex_label_title = 1.3
  mtext(side = 2, text = "Northing (m)", line = side_label_y, cex = cex_label_title)
  box()
  
  
  
  # Common date ticks for all panels
  date_ticks <- seq(min(df$date, na.rm = TRUE),
                    max(df$date, na.rm = TRUE),
                    by = "5 years")   # choose spacing
  
  
  axis(1,at=date_ticks, labels = FALSE)  # x-axis ticks only
  
  # ---- EAST
  plot(df$date,df$eastings_fractional_portion, xlab = "", ylab = "", las = 1, cex.axis=cex_axis_val , xaxt="n", type="l")
  
  grid(col = "grey90", lty = 2)
  lines(df$date,df$eastings_fractional_portion  )
  
  # abline(v = missing_dates, col = "white")
  mtext(side = 2, text = "Easting (m)", line = side_label_y, cex = cex_label_title)
  box()
  axis(1,at=date_ticks, labels = FALSE)  # x-axis ticks only
  
  # par(mar = c(2.4, 4.8, 1.5, 2.1))
  par(mar = c(6, 7.3, 1.5, 1))
  # ---- UP
  id_max = which(df$vertical_fractional_portion >-.5)
  df = df[-id_max,]
  plot(df$date, df$vertical_fractional_portion,
       type = "l", xlab = "", ylab = "", las = 1, cex.axis=cex_axis_val, xaxt="n")
  grid(col = "grey90", lty = 2)
  lines(df$date, df$vertical_fractional_portion)
    
    
    
  axis(1, at = date_ticks, labels = format(date_ticks, "%Y"), cex.axis = 1.9)
  

  # abline(v = missing_dates, col = "grey60")
  mtext(side = 2, text = "Vertical (m)", line = side_label_y, cex = cex_label_title)
  mtext(side = 1, text = "Date", line = 4,  cex = cex_label_title)
  box()
  
  dev.off()



  #  compile in pdf
  system("pdflatex -output-directory='R/plot_for_paper_feb_26/' R/plot_for_paper_feb_26/ts.tex")



  