# clean ws
rm(list = ls())


# ---------------------- package

library(raster)
library(maps)
library(dplyr)
library(shape)
library(tidyr)
library(dplyr)
library(rgl)
library(tidyr)


# -------------------------------------- Definition of functions

make_transparent <- function(colors, alpha = 0.5) {
  # Ensure alpha is between 0 and 1
  if (alpha < 0 || alpha > 1) {
    stop("Alpha value must be between 0 and 1")
  }
  
  # Convert colors to RGB and add alpha
  transparent_colors <- sapply(colors, function(col) {
    rgb_val <- col2rgb(col) / 255
    rgb(rgb_val[1], rgb_val[2], rgb_val[3], alpha = alpha)
  })
  
  return(transparent_colors)
}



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



ellipsem <- function(mu, amat, c2, npoints = 100, showcentre = T, ...) {
  if (all(dim(amat) == c(2, 2))) {
    eamat <- eigen(amat)
    hlen <- sqrt(c2 / eamat$val)
    theta <- angle(eamat$vec[1, 1], eamat$vec[2, 1])
    ellipse(hlen[1], hlen[2], theta, mu[1], mu[2],
            npoints = npoints,
            ...
    )
    if (showcentre) {
      points(mu[1], mu[2], pch = 3)
    }
  }
  invisible()
}

ellipse <- function(hlaxa = 1, hlaxb = 1, theta = 0, xc = 0, yc = 0, newplot = F, npoints = 100, fill = F, fillColor = "black", ...) {
  a <- seq(0, 2 * pi, length = npoints + 1)
  x <- hlaxa * cos(a)
  y <- hlaxb * sin(a)
  alpha <- angle(x, y)
  rad <- sqrt(x^2 + y^2)
  xp <- rad * cos(alpha + theta) + xc
  yp <- rad * sin(alpha + theta) + yc
  if (newplot) {
    plot(xp, yp, type = "l", ...)
  } else {
    lines(xp, yp, ...)
    if (fill == T) {
      polygon(xp, yp, border = F, col = fillColor)
    }
  }
  
  invisible()
}


angle <- function(x, y) {
  angle2 <- function(xy) {
    x <- xy[1]
    y <- xy[2]
    if (x > 0) {
      atan(y / x)
    } else {
      if (x < 0 & y != 0) {
        atan(y / x) + sign(y) * pi
      } else {
        if (x < 0 & y == 0) {
          pi
        } else {
          if (y != 0) {
            (sign(y) * pi) / 2
          } else {
            NA
          }
        }
      }
    }
  }
  apply(cbind(x, y), 1, angle2)
}







# ----------------------------------- plot with all results gmwmx

# load all estimated velocities
load("R/case_study_extended/results/mat_result_simulation_2024-12-28_20-53-40.rda")

colnames(df_all_results)
library(ggplot2)
ggplot(df_all_results, aes(x = component, y = beta_hat_trend)) +
  geom_boxplot(fill = "lightblue", color = "darkblue") +
  theme_minimal()

ggplot(df_all_results, aes(x = component, y = std_beta_hat_trend)) +
  geom_boxplot(fill = "lightblue", color = "darkblue") +
  theme_minimal()

# filter too extreme values in standard deviation or estimated velocities
id_to_remove_1 = which(df_all_results$beta_hat_trend >  0.001)
id_to_remove_2 = which(df_all_results$beta_hat_trend < -0.001)
id_to_remove_3 = which(df_all_results$std_beta_hat_trend > .03)

id_to_remove = unique(c(id_to_remove_1, id_to_remove_2, id_to_remove_3))
length(id_to_remove)
df_all_results_sub = df_all_results[-id_to_remove, ]

ggplot(df_all_results_sub, aes(x = component, y = beta_hat_trend)) +
  geom_boxplot(fill = "lightblue", color = "darkblue") +
  theme_minimal()

ggplot(df_all_results_sub, aes(x = component, y = std_beta_hat_trend)) +
  geom_boxplot(fill = "lightblue", color = "darkblue") +
  theme_minimal()


df_all_results2 = df_all_results_sub %>% dplyr::select(station_name,component, beta_hat_trend, std_beta_hat_trend )
df_all_result2_wide = pivot_wider(df_all_results2, names_from = component, values_from = c(beta_hat_trend, std_beta_hat_trend)) %>%
  na.omit()

dim(df_all_result2_wide)
colnames(df_all_result2_wide)
df_all_result2_wide_scaled = df_all_result2_wide %>% mutate(
  beta_hat_trend_N_scaled =   beta_hat_trend_N* 365.25 ,
  beta_hat_trend_E_scaled = beta_hat_trend_E*365.25,
  beta_hat_trend_V_scaled = beta_hat_trend_V*365.25,
  std_beta_hat_trend_N_scaled = std_beta_hat_trend_N * 365.25,
  std_beta_hat_trend_E_scaled = std_beta_hat_trend_E * 365.25,
  std_beta_hat_trend_V_scaled =  std_beta_hat_trend_V*365.25) %>% 
  dplyr::select(station_name,
                beta_hat_trend_N_scaled,
                beta_hat_trend_E_scaled,
                beta_hat_trend_V_scaled,
                std_beta_hat_trend_N_scaled,
                std_beta_hat_trend_E_scaled,
                std_beta_hat_trend_V_scaled)


boxplot(df_all_result2_wide_scaled$beta_hat_trend_N_scaled,
        df_all_result2_wide_scaled$beta_hat_trend_E_scaled,
        df_all_result2_wide_scaled$beta_hat_trend_V_scaled)

boxplot(df_all_result2_wide_scaled$std_beta_hat_trend_N_scaled,
        df_all_result2_wide_scaled$std_beta_hat_trend_E_scaled,
        df_all_result2_wide_scaled$std_beta_hat_trend_V_scaled)

# merge with midas to check units and get localisation
df_estimated_velocities = gmwmx2::download_estimated_velocities_ngl()


df_estimated_velocities$longitude <- ifelse(df_estimated_velocities$longitude < -180,
                                            df_estimated_velocities$longitude + 360,
                                            df_estimated_velocities$longitude)

# boxplot of these quantities
boxplot(df_estimated_velocities$north_velocity_m_yr,
        df_estimated_velocities$east_velocity_m_yr,
        df_estimated_velocities$up_velocity_m_yr)

boxplot(df_estimated_velocities$north_velocity_unc_m_yr,
        df_estimated_velocities$east_velocity_unc_m_yr,
        df_estimated_velocities$up_velocity_unc_m_yr)

df_1 = dplyr::left_join(df_all_result2_wide_scaled, df_estimated_velocities, by="station_name")


dim(df_1)


# compute measure of uncertatinty with NE component
colnames(df_1)
df_1$uncertainty_NE <- sqrt((df_1$std_beta_hat_trend_N_scaled)^2 + (df_1$std_beta_hat_trend_E_scaled)^2)

# define breaks
breaks_col <- unique(quantile(df_1$uncertainty_NE))
range(df_1$uncertainty_NE)

# Create a color palette
library(RColorBrewer)
my_yellow_to_red <- colorRampPalette(c("#FFA500", "#FF8C00", "#FF6347","red", "#8B0000"))

n_colors <- length(breaks_col) - 1
palette_breaks <- my_yellow_to_red(n_colors)
# Function to get color for a given value
get_color <- function(value, breaks, palette) {
  if (value < breaks[1]) {
    return(palette[1])
  }
  if (value >= breaks[length(breaks)]) {
    return(palette[length(palette)])
  }
  idx <- findInterval(value, breaks)
  return(palette[idx])
}
# create column color on df
df_1$color_std_NE <- make_transparent(sapply(df_1$uncertainty_NE, get_color, breaks = breaks_col, palette = palette_breaks),
                                                             alpha = .5
)

unique(df_1$color_std_NE )



# -------------------------------- plot north east velocities

# tikz(file  = "R/case_study_extended/plot/plot_world_map_network_gmwmx.tex", width = 10, height = 6, standAlone = T)
# 

par(xpd = F) 
# plot all long stations
par(mar=c(2.5,3.5,1,9))

# sett plot limits
xlims = c(-168, 168)
ylims = c(-84,84)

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


# load relief
library(raster)
# relief <- raster("R/case_study//relief3/exportImage.tiff")
relief <- raster("R/case_study//relief/ETOPO1_Bed_g_geotiff.tif")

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

# add grid
for(i in seq(-180, 180, by=30)){
  abline(v = i, col="grey80", lty=2)
}

for(i in seq(-90, 90, by=20)){
  abline(h = i, col="grey80", lty=2)
}


tmp=tempdir()
world <- geodata::world(path = tmp)
library(sf)
countries_sf <- st_as_sf(world)
plot(countries_sf$geometry, add = TRUE, border = "black", lwd = 1)

# my_col = c("#e96bff")
# my_col_trans = make_transparent(my_col,alpha = .4)


# add points for all stations
# points(x=df_1$longitude,
#        y=df_1$latitude, col=my_col_trans, pch=16)

# add arrows

scale_arrow=100
library(shape)
Arrows(
  x0 = df_1$longitude, 
  y0 = df_1$latitude,
  x1 = df_1$longitude + df_1$beta_hat_trend_E_scaled * scale_arrow,
  y1 = df_1$latitude + df_1$beta_hat_trend_N_scaled * scale_arrow,
  col =df_1$color_std_NE,
  arr.type = "triangle",
  arr.length = .10,
  arr.width = .1
)

# this is in 
df_1$beta_hat_trend_N_scaled # this is in meter per year
hundred_mm_per_year = .1
# ten_mm_per_year = .1
# ten_mm_per_year = 1
hundred_mm_per_year_scaled = hundred_mm_per_year*scale_arrow
x_start = xlims[1]+6
y = ylims[1]+25
segments(x0 = x_start, y0 = y, x1 = x_start+hundred_mm_per_year_scaled, y1 = y)
delta_y= 2
segments(x0 = x_start, x1 = x_start, y0 = y+delta_y, y1 = y-delta_y)
segments(x0 =  x_start+hundred_mm_per_year_scaled, x1 =  x_start+hundred_mm_per_year_scaled, y0 = y+delta_y, y1 = y-delta_y)
txt_size = .8
text(x = x_start+hundred_mm_per_year_scaled/2, 
     y = y+2,
     pos = 3,cex=txt_size,
     labels = "100 mm/year")

# Now, create the color scale legend on the right side
# Use the current plotting parameters
par(xpd = TRUE)  # Allow plotting outside the plot region
library(plotrix)



format_scientific_latex <- Vectorize(function(x) {
  if (x == 0) return("$0$")
  exponent <- floor(log10(abs(x)))
  mantissa <- x / 10^exponent
  sprintf("$%.2f \\times 10^{%d}$", mantissa, exponent)
})


# Convert breaks to scientific notation
breaks_col_sci <-format_scientific_latex(breaks_col)

# Draw a vertical color bar
color_bar_height <- seq(ylims[1], ylims[2], length.out = length(palette_breaks) + 1)
rect(xleft = xlims[2] + 40, ybottom = head(color_bar_height, -1),
     xright = xlims[2] + 45, ytop = tail(color_bar_height, -1),
     col = palette_breaks, border = T)

# Add the legend labels on the right of the color bar
axis(side = 4, at = color_bar_height, labels = breaks_col_sci, las = 1, 
     line = 3.3, tick = FALSE, cex.axis =.9)

# text(text = "Uncertainty NE",x= xlims[2] + 6, y = tail(color_bar_height, -1))
# mtext(side = 3, text = "test", )
mtext("Uncertainty NE m/year", side = 4, line = .5, cex = 0.9)

dev.off()



# system("lualatex -output-directory='R/case_study_extended/plot/' plot_world_map_network_gmwmx.tex")


# 
# #------------------------------------------------ Plot comparing GMWMX and MLE

library(tikzDevice)
tikz(file  = "R/case_study_extended/plot/plot_us_map_gmwmx_vs_mle.tex", width = 8, height = 6, standAlone = T)



load("R/case_study_extended/results/mat_result_simulation_2024-12-30_14-12-38.rda")

colnames(df_all_results)

# get station and latitude and longitude
df_estimated_velocities = gmwmx2::download_estimated_velocities_ngl()
df_estimated_velocities$longitude <- ifelse(df_estimated_velocities$longitude < -180,
                                            df_estimated_velocities$longitude + 360,
                                            df_estimated_velocities$longitude)

df_station_and_pos = df_estimated_velocities %>% dplyr::select(station_name, longitude, latitude)

# merge results from esimtaiton to location
df_velocities_gmwmx_and_mle = dplyr::left_join(df_all_results, df_station_and_pos, by="station_name")

colnames(df_velocities_gmwmx_and_mle)
df_velocities_gmwmx_and_mle = df_velocities_gmwmx_and_mle %>% mutate(
  trend_gmwmx_scaled = beta_hat_trend * 365.25,
  std_trend_gmwmx_scaled = std_beta_hat_trend  * 365.25,
  trend_mle_scaled = beta_hat_trend_mle * 365.25,
  std_trend_mle_scaled=std_beta_hat_trend_mle  * 365.25,
)

# filter
id_to_remove = which(df_velocities_gmwmx_and_mle$std_beta_hat_trend %in% boxplot(df_velocities_gmwmx_and_mle$std_beta_hat_trend, plot=F)$out)
df_velocities_gmwmx_and_mle2 = df_velocities_gmwmx_and_mle[-id_to_remove, ]

# make wide
df_estimated_velocities_gmwmx_and_mle_wide  = df_velocities_gmwmx_and_mle2  %>%
  dplyr::select(station_name, component, trend_gmwmx_scaled, std_trend_gmwmx_scaled,trend_mle_scaled, std_trend_mle_scaled ,latitude, longitude) %>%
  # group_by(station_name)%>%
  pivot_wider(
    names_from = component,
    values_from = c(trend_gmwmx_scaled, std_trend_gmwmx_scaled,trend_mle_scaled , std_trend_mle_scaled),
    names_sep = "_"
  ) %>% na.omit()

dim(df_estimated_velocities_gmwmx_and_mle_wide)

df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle = df_estimated_velocities_gmwmx_and_mle_wide


#   filter(longitude > -85) %>%
#   filter(longitude < -72) %>%
#   filter(latitude >30) %>%
#   filter(latitude < 42)

dim(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle)

# m <- matrix(1:2, nrow = 2, ncol = 1, byrow = TRUE)
# layout(mat = m, heights = c(0.1,1))

# par(cex = 0.8)
my_col = c("darkorange", "#563956")
par(xpd = T)  # Allow plotting outside the plot region

# par(mar=c(0,0,0,0.5))
# plot.new()

# plot all long stations
par(mar=c(2.5,3.5,4,2))

# sett plot limits
xlims = c(-125, -65)
ylims = c(19,50)

# plot
plot(NA, xlim = xlims, ylim = ylims, las = 1,
     ylab = "",xlab="",
     xaxt="n", yaxt="n"
)

legend(x=-109,y=55, horiz = T, cex = 1.3,
       legend = c("GMWMX", "MLE"), col = my_col, lw = 2, bty = "n")

# Define longitude labels (X° E/W)
lon_labels <- sapply(seq(-180, 180, by=10), function(x) {
  if (x < 0) paste0(abs(x), "° W")
  else if (x > 0) paste0(x, "° E")
  else "0°"
})

# Define latitude labels (X° N/S)
lat_labels <- sapply(seq(-90, 90, by=10), function(y) {
  if (y < 0) paste0(abs(y), "° S")
  else if (y > 0) paste0(y, "° N")
  else "0°"
})


par(xpd = F) 
# Plot the axes
axis(side = 1, at = seq(-180, 180, by=10), labels = lon_labels)
axis(side = 2, at = seq(-90, 90, by=10), labels = lat_labels, las=1)

# load relief
library(raster)
# relief <- raster("R/case_study//relief3/exportImage.tiff")
# relief <- raster("R/case_study//relief/ETOPO1_Bed_g_geotiff.tif")
relief <- raster("R/case_study//relief3/exportImage.tiff")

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

# add grid
for(i in seq(-180, 180, by=10)){
  abline(v = i, col="grey80", lty=2)
}

for(i in seq(-90, 90, by=10)){
  abline(h = i, col="grey80", lty=2)
}

tmp=tempdir()
world <- geodata::world(path = tmp)
library(sf)
countries_sf <- st_as_sf(world)
plot(countries_sf$geometry, add = TRUE, border = "black", lwd = 1)

# library(tibble)
# df_city = tibble(address=c("Philadelphia", "Charlotte", "Atlanta", " Cincinnati"))
# 
# library(tidygeocoder)
# df_geo <- df_city %>%
#   geocode_combine(
#     queries = list(
#       list(method = 'osm')
#     ),
#     global_params = list(address = 'address'),
#     cascade = FALSE
#   )
# #>
# 
# 
# df_city_2 = cbind(df_city, df_geo)
# df_city_2$City = df_city_2$address
# 
# 
# points(x=df_city_2$lon, y= df_city_2$lat, pch=15, col="darkblue")
# 
# 
# cex_size_city = 1
# for(i in seq(dim(df_city_2)[1])){
#   
#   
#   text(x=df_city_2$lon[i], y = df_city_2$lat[i],
#        labels = df_city_2$City[i],
#        adj=c(.5,-1.5),col="darkblue",
#        cex = cex_size_city )
# }

# # add grid
# for (i in seq(-86, -72, by = 2)) {
#   abline(v = i, col = "grey80", lty=5)
# }
# for (i in seq(30, 42, by = 2)) {
#   abline(h = i, col = "grey80", lty=5)
# }

# Add points of stations
points(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle$longitude,
       df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle$latitude, col = "black", pch = 16, cex = .7)

# txt_size=.9
# text(
#   x = df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle$longitude,
#   y = df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle$latitude,
#   labels = df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle$station_name,
#   pos = 1, cex = txt_size
# )


shift <- 0

scale_arrow=100
scale_ellipses <- 1500
my_col_trans = make_transparent(my_col,alpha = .8)
for (i in seq(nrow(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle))) {
  
  # i=1
  # for gmwmx
  ellipse(
    hlaxa = as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i,'std_trend_gmwmx_scaled_E']) * scale_ellipses,
    hlaxb =as.numeric( df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i,'std_trend_gmwmx_scaled_N']) * scale_ellipses,
    theta = 0,
    xc = as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i,'longitude'])+as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i,'trend_gmwmx_scaled_E'])*scale_arrow,
    yc = as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i,'latitude'])+as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i,'trend_gmwmx_scaled_N'])*scale_arrow,
    fill = T,
    fillColor = my_col_trans[1],
    lw = 1,
    col = my_col_trans[1]
  )

  # # for MLE
  ellipse(
    hlaxa = as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i,'std_trend_mle_scaled_E']) * scale_ellipses,
    hlaxb =as.numeric( df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i,'std_trend_mle_scaled_N']) * scale_ellipses,
    theta = 0,
    xc = as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i,'longitude'])+as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i,'trend_mle_scaled_E'])*scale_arrow,
    yc = as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i,'latitude'])+as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i,'trend_mle_scaled_N'])*scale_arrow,
    fill = T,
    fillColor = my_col_trans[2],
    lw = 1,
    col = my_col_trans[2]
  )

  # # for our estimate
  x0 <- as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i, "longitude"])
  y0 <- as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i, "latitude"])
  x1 <- as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i, "longitude"] + df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i, "trend_gmwmx_scaled_E"] * scale_arrow)
  y1 <- as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i, "latitude"] + df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i, "trend_gmwmx_scaled_N"] * scale_arrow)
  # # segments(x0 = x0, y0 = y0, x1 = x1, y1 = y1, col ="black")
  Arrows(
    x0 = x0, y0 = y0, x1 = x1, y1 = y1,
    col = my_col_trans[1],
    arr.type = "triangle",
    arr.length = .10,
    arr.width = .1
  )
  # #
  # for MLE
  x0 = as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i, 'longitude'])
  y0 = as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i, 'latitude'])
  x1 = as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i, 'longitude'] + as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i, "trend_mle_scaled_E"])*scale_arrow)
  y1 = as.numeric( df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i, 'latitude'] + as.numeric(df_estimated_velocities_gmwmx_and_mle_wide_subset_plot_mle[i, "trend_mle_scaled_N"])*scale_arrow)
  # segments(x0 = x0, y0 = y0, x1 = x1, y1 = y1, col ="black")
  Arrows(x0 = x0, y0 = y0, x1 = x1, y1 = y1, col =my_col_trans[2],
         arr.type = "triangle",
         arr.length = .10,
         arr.width = .1)
}


box()

ten_mm_per_year = .01
ten_mm_per_year_scaled = ten_mm_per_year*scale_arrow
x_start = xlims[1]+5
y = ylims[1]+0.5
segments(x0 = x_start, y0 = y, x1 = x_start+ten_mm_per_year_scaled, y1 = y)
delta_y= .25
segments(x0 = x_start, x1 = x_start, y0 = y+delta_y, y1 = y-delta_y)
segments(x0 =  x_start+ten_mm_per_year_scaled, x1 =  x_start+ten_mm_per_year_scaled, y0 = y+delta_y, y1 = y-delta_y)
txt_size = .8
text(x = x_start+ten_mm_per_year_scaled/2,
     y = y+.4,
     pos = 3,cex=txt_size,
     labels = "10 mm/year")

dev.off()



