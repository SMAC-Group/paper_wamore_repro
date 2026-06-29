rm(list = ls())

# pkg
library(dplyr)
library(raster)
library(maps)
library(sf)

# Helper to make one or several colors transparent.
make_color_transparent <- function(colors, alpha = 0.5) {
  rgb_values <- grDevices::col2rgb(colors) / 255
  grDevices::rgb(
    red = rgb_values[1, ],
    green = rgb_values[2, ],
    blue = rgb_values[3, ],
    alpha = alpha
  )
}

# Folder where the figures are saved as PDF files.
plot_output_dir <- "R/new_case_study_feb_26/analyze_station/plot"
dir.create(plot_output_dir, recursive = TRUE, showWarnings = FALSE)

# Load the station-by-component results runn on clusteeer
# load("R/new_case_study_feb_26/analyze_station/data/mat_result_simulation_2026-03-14_15-11-01.250958.rda")
load("R/new_case_study_feb_26/analyze_station/data/mat_result_simulation_2026-03-14_16-35-29.562571.rda")
dim(df_all_results)[1]/3

# Load the station metadata used for the case study selection.
# This object contains the latitude and longitude needed for the map.
load("R/new_case_study_feb_26/get_info_station/data/df_station_to_analyze.rda")

# Print a quick summary to check that the result object looks correct.
str(df_all_results)
table(df_all_results$component, useNA = "ifany")


# Keep only rows with valid trend estimates for the boxplots.
df_plot <- subset(
  df_all_results,
  !is.na(component) & !is.na(beta_hat_trend) & !is.na(std_beta_hat_trend)
)

# Convert the estimated trend from m/day to mm/year.
# This is the usual unit used for GNSS daily position velocity estimates.
conversion_m_per_day_to_mm_per_year <- 1000 * 365.25

df_plot$beta_hat_trend_mm_per_year <- (
  df_plot$beta_hat_trend * conversion_m_per_day_to_mm_per_year
)

df_plot$std_beta_hat_trend_mm_per_year <- (
  df_plot$std_beta_hat_trend * conversion_m_per_day_to_mm_per_year
)

# Draw one boxplot for the estimated velocity and one for its standard
# deviation, both expressed in mm/year.


# pdf("R/new_case_study_feb_26/analyze_station/plot/boxplots_estimated_velocity_and_sd_mm_per_year.pdf", width = 10, height = 8)
par(mfrow = c(2,2))

boxplot(
  beta_hat_trend_mm_per_year ~ component,
  data = df_plot,
  col = c("#4C78A8", "#F58518", "#54A24B"),
  xlab = "Component",
  ylab = "Estimated velocity (mm/year)",
  outline = FALSE
)
mtext("Estimated Velocity by Component")
boxplot(
  beta_hat_trend_mm_per_year ~ component,
  data = df_plot,
  col = c("#4C78A8", "#F58518", "#54A24B"),
  xlab = "Component",
  ylab = "Estimated velocity (mm/year)",
  outline = T
)
mtext("Estimated Velocity by Component")

boxplot(
  std_beta_hat_trend_mm_per_year ~ component,
  data = df_plot,
  col = c("#4C78A8", "#F58518", "#54A24B"),
  xlab = "Component",
  ylab = "Estimated velocity SD (mm/year)",
  outline = FALSE
)
mtext("Estimated Velocity SD by Component")

boxplot(
  std_beta_hat_trend_mm_per_year ~ component,
  data = df_plot,
  col = c("#4C78A8", "#F58518", "#54A24B"),
  xlab = "Component",
  ylab = "Estimated velocity SD (mm/year)",
  outline = T
)
mtext("Estimated Velocity SD by Component")
# dev.off()


par(mfrow = c(1, 1))

# Keep the three components in the long table.
# The map with arrows still uses only East and North later on.
df_horizontal_long <- subset(
  df_all_results,
  component %in% c("N", "E", "V") & !is.na(beta_hat_trend)
)

# Convert the horizontal estimated velocities to mm/year before building the map.
df_horizontal_long$beta_hat_trend_mm_per_year <- (
  df_horizontal_long$beta_hat_trend * conversion_m_per_day_to_mm_per_year
)

df_horizontal_long$std_beta_hat_trend_mm_per_year <- (
  df_horizontal_long$std_beta_hat_trend * conversion_m_per_day_to_mm_per_year
)

# Reshape the horizontal results so each station has one row with N and E trends.
# This makes it easy to build map arrows from the two components.
df_horizontal <- reshape(
  as.data.frame(df_horizontal_long[, c(
    "station_name",
    "component",
    "beta_hat_trend_mm_per_year",
    "std_beta_hat_trend_mm_per_year"
  )]),
  idvar = "station_name",
  timevar = "component",
  direction = "wide"
)

# Merge the trend estimates with the station coordinates.
df_map <- merge(
  df_horizontal,
  df_station_to_analyze[, c("station_name", "latitude", "longitude")],
  by = "station_name",
  all.x = TRUE
)

# Remove stations that are missing a coordinate or one of the three components.
df_map <- subset(
  df_map,
  !is.na(latitude) &
    !is.na(longitude) &
    !is.na(beta_hat_trend_mm_per_year.N) &
    !is.na(beta_hat_trend_mm_per_year.E) &
    !is.na(beta_hat_trend_mm_per_year.V) &
    !is.na(std_beta_hat_trend_mm_per_year.N) &
    !is.na(std_beta_hat_trend_mm_per_year.E) &
    !is.na(std_beta_hat_trend_mm_per_year.V)
)

x_pad <- 5
y_pad <- 5
xlim_map <- range(df_map$longitude) + c(-x_pad, x_pad)
xlim_map = c(-174, -41)
ylim_map <- range(df_map$latitude) + c(-y_pad, y_pad)


# Read the same ETOPO palette used in the extended case study.
# The palette file is reversed to match the relief values, just as in the
# existing plotting scripts.
pal <- read.table("R/case_study/color/ETOPO1.pg")
pal <- as.matrix(pal[nrow(pal):1, ])

# Convert the palette to semi-transparent RGB colors so the map lines and
# velocity arrows remain easy to read on top of the relief.
etope_row_to_color <- function(row) {
  rgb(
    red = row[2] / 256,
    green = row[3] / 256,
    blue = row[4] / 256,
    alpha = 0.35
  )
}

relief_cols <- apply(pal, 1, etope_row_to_color)
relief_breaks <- unique(c(-11500, pal[, 1]))

# # Build a small collection of candidate relief rasters.
# # For now we compare only the two global rasters that cover the full region.
relief_candidates <- c(
  extended_global_30s = "R/case_study_extended/relief/ETOPO_2022_v1_30s_N90W180_bed.tif",
  case_study_etopo1 = "R/case_study/relief/ETOPO1_Bed_g_geotiff.tif"
)
# 
# # Plot one relief candidate on the study window.
# # If a raster does not overlap the study area, the panel explains that clearly.
# plot_relief_candidate <- function(file_path, panel_title) {
#   relief_candidate <- raster(file_path)
#   map_extent <- extent(xlim_map[1], xlim_map[2], ylim_map[1], ylim_map[2])
#   relief_extent <- raster::extent(relief_candidate)
# 
#   x_overlap <- min(relief_extent@xmax, map_extent@xmax) > max(relief_extent@xmin, map_extent@xmin)
#   y_overlap <- min(relief_extent@ymax, map_extent@ymax) > max(relief_extent@ymin, map_extent@ymin)
# 
#   plot(
#     NA,
#     xlim = xlim_map,
#     ylim = ylim_map,
#     xlab = "Longitude",
#     ylab = "Latitude",
#     main = panel_title,
#     las = 1
#   )
# 
#   if (x_overlap && y_overlap) {
#     relief_sub <- crop(relief_candidate, map_extent)
#     raster::plot(
#       relief_sub,
#       col = relief_cols,
#       breaks = relief_breaks,
#       add = TRUE,
#       legend = FALSE,
#       axes = FALSE
#     )
#   } else {
#     text(
#       x = mean(xlim_map),
#       y = mean(ylim_map),
#       labels = "No overlap with study area",
#       cex = 1
#     )
#   }
# 
#   map("world", add = TRUE, col = "grey20", lwd = 0.7)
#   map("state", add = TRUE, col = "grey35", lwd = 0.4)
#   points(df_map$longitude, df_map$latitude, pch = 16, cex = 0.25, col = "black")
# }
# 
# # Compare the two global relief choices on the exact same station window.
# old_par <- par(no.readonly = TRUE)
# par(mfrow = c(1, 2), mar = c(3, 3, 3, 1))
# 
# for (candidate_name in names(relief_candidates)) {
#   plot_relief_candidate(
#     file_path = relief_candidates[[candidate_name]],
#     panel_title = candidate_name
#   )
# }
# 
# par(old_par)



# for the final version we will use extended_global_30s but for now lets use R/case_study/relief/ETOPO1_Bed_g_geotiff.tif
# Use one relief for the final velocity map below.
# You can switch this path after inspecting the comparison panels above.
# relief <- raster(relief_candidates[["extended_global_30s"]]) # forfinal plot
# object.size(relief)
# relief <- raster(relief_candidates[["case_study_etopo1"]]) # for dev
relief = raster("R/case_study/relief/ETOPO1_Bed_g_geotiff.tif")
object.size(relief)

# Compute the L2 norm of the estimated horizontal velocity from the North and
# East components, expressed in mm/year. This gives one magnitude per station
# and helps identify clearly abnormal velocity estimates before drawing arrows
# on the map.
df_map$l2_norm_estimated_velocity_NE <- sqrt(
  df_map$beta_hat_trend_mm_per_year.N^2 + df_map$beta_hat_trend_mm_per_year.E^2
)

# Flag very large L2 norms with a simple IQR-based rule.
# These stations are only removed from the plot, not from the underlying
# results object.
l2_norm_quartiles <- stats::quantile(
  df_map$l2_norm_estimated_velocity_NE,
  probs = c(0.25, 0.75),
  na.rm = TRUE
)
l2_norm_iqr <- l2_norm_quartiles[2] - l2_norm_quartiles[1]
l2_norm_outlier_threshold <- l2_norm_quartiles[2] + 5 * l2_norm_iqr

df_map$is_extreme_l2_norm_estimated_velocity_NE <- df_map$l2_norm_estimated_velocity_NE > l2_norm_outlier_threshold
df_map_outliers <- subset(df_map, is_extreme_l2_norm_estimated_velocity_NE)
df_map_plot <- subset(df_map, !is_extreme_l2_norm_estimated_velocity_NE)

cat(
  "Number of stations removed from the velocity map because of a large L2 norm of estimated N/E velocity:",
  nrow(df_map_outliers),
  "\n"
)

cat(
  "Proportion of stations removed from the velocity map because of a large L2 norm of estimated N/E velocity:",
  nrow(df_map_outliers) / nrow(df_map),
  "\n"
)



#-----------------------

# figure 2 ! 


# pdf("R/new_case_study_feb_26/analyze_station/plot/plot_map_estimated_velocities_mm_per_year.pdf", width = 9, height = 8)

# dev.off()
# Start from an empty map window so the extent is controlled by the station
# cloud, then add the cropped relief with the project color scale.
par(mfrow=c(1,1))
plot(
  NA,
  xlim = xlim_map,
  ylim = ylim_map,
  xlab = "Longitude",
  ylab = "Latitude",
  las = 1
)
mtext("Estimated North-East Velocities")
par(xpd=F)

raster::plot(
  relief,
  col = relief_cols,
  breaks = relief_breaks,
  add = TRUE,
  legend = FALSE,
  axes = FALSE
)

# Add a light longitude/latitude grid.
for (x_grid in seq(-180, 180, by = 20)) {
  abline(v = x_grid, col = "grey90", lty = 2)
}

for (y_grid in seq(-90, 90, by = 10)) {
  abline(h = y_grid, col = "grey90", lty = 2)
}

# Add country boundaries for context.
map(
  "world",
  xlim = xlim_map,
  ylim = ylim_map,
  add = TRUE,
  col = "grey15",
  lwd = 0.8
)

# Add US state boundaries because many stations are in North America.
# map("state", add = TRUE, col = "grey25", lwd = 0.5)

# Add a point at each station location.
station_color <- make_color_transparent("black", alpha = 0.5)
points(
  x = df_map_plot$longitude,
  y = df_map_plot$latitude,
  pch = 16,
  cex = 0.4,
  col = station_color
)


# Use the filtered stations to define the arrow scale.
# The 95th percentile in mm/year gives a stable reference length for the map.
l2_norm_ref <- as.numeric(stats::quantile(
  df_map_plot$l2_norm_estimated_velocity_NE,
  probs = 0.95,
  na.rm = TRUE
))

if (!is.finite(l2_norm_ref) || l2_norm_ref <= 0) {
  l2_norm_ref <- 1
}

arrow_length_ref_deg <- 8
arrow_scale <- arrow_length_ref_deg / l2_norm_ref


# Add arrows for the estimated horizontal velocity.
# East trend changes longitude and North trend changes latitude.
# The components used here are expressed in mm/year.
length_of_arrow_corner = 0.05
arrow_color <- make_color_transparent("black", alpha = 0.5)
arrows(
  x0 = df_map_plot$longitude,
  y0 = df_map_plot$latitude,
  x1 = df_map_plot$longitude + arrow_scale * df_map_plot$beta_hat_trend_mm_per_year.E,
  y1 = df_map_plot$latitude + arrow_scale * df_map_plot$beta_hat_trend_mm_per_year.N,
  length = length_of_arrow_corner,
  lwd = 1,
  col = arrow_color
)

# define legend position
legend_x0 <- xlim_map[1] + 0.01 * diff(xlim_map)
legend_y0 <- ylim_map[1] + 0.05 * diff(ylim_map)

arrows(
  x0 = legend_x0,
  y0 = legend_y0,
  x1 = legend_x0 + arrow_scale * 20,
  y1 = legend_y0,
  length = length_of_arrow_corner,
  lwd = 1,
  col = "black"
)

text(
  x = legend_x0+ 4.9,
  y = legend_y0 - 0.01 * diff(ylim_map),
  labels = "20 mm/year",
  pos = 4,
  cex = 0.9
)



# dev.off()





#-------------------------------------------------------------------




# Build a first simple "heatmap with points" for the North estimated velocity.
# Each station is represented by a colored point using beta_hat_trend in mm/year.
north_velocity_quantiles <- stats::quantile(
  df_map$beta_hat_trend_mm_per_year.N,
  probs = c(0.05, 0.95),
  na.rm = TRUE
)

north_velocity_abs_limit <- max(abs(north_velocity_quantiles))

if (!is.finite(north_velocity_abs_limit) || north_velocity_abs_limit <= 0) {
  north_velocity_abs_limit <- max(abs(df_map$beta_hat_trend_mm_per_year.N), na.rm = TRUE)
}

north_velocity_for_color <- pmax(
  pmin(df_map$beta_hat_trend_mm_per_year.N, north_velocity_abs_limit),
  -north_velocity_abs_limit
)

north_velocity_breaks <- seq(
  from = -north_velocity_abs_limit,
  to = north_velocity_abs_limit,
  length.out = 101
)

north_velocity_palette <- grDevices::colorRampPalette(
  c("#2166AC", "#F7F7F7", "#B2182B")
)(100)

north_velocity_color_index <- findInterval(
  north_velocity_for_color,
  vec = north_velocity_breaks,
  all.inside = TRUE
)

df_map$color_beta_hat_trend_mm_per_year.N <- north_velocity_palette[north_velocity_color_index]






# pdf("R/new_case_study_feb_26/analyze_station/plot/plot_estimated_north_south_velocity_mm_year.pdf", width = 10.5, height = 8)

# First version of the spatial representation for the North component.
# The background is the relief map and the station color represents the
# estimated velocity in mm/year.
par(mfrow = c(1, 1), mar = c(4, 15, 3, 1), xpd = NA)
plot(
  NA,
  xlim = xlim_map,
  ylim = ylim_map,
  xlab = "Longitude",
  ylab = "Latitude",
  las = 1
)
mtext("Estimated North Velocity (mm/year)", line=1)

par(xpd = FALSE)
raster::plot(
  relief,
  col = relief_cols,
  breaks = relief_breaks,
  add = TRUE,
  legend = FALSE,
  axes = FALSE
)

# Add a light longitude/latitude grid.
for (x_grid in seq(-180, 180, by = 20)) {
  abline(v = x_grid, col = "grey90", lty = 2)
}

for (y_grid in seq(-90, 90, by = 10)) {
  abline(h = y_grid, col = "grey90", lty = 2)
}


tmp=tempdir()
world <- geodata::world(path = tmp)
countries_sf <- st_as_sf(world)

plot(
  countries_sf$geometry,
  add = TRUE,
  border = "black",
  lwd = 1,
  reset = FALSE
)

points(
  x = df_map$longitude,
  y = df_map$latitude,
  pch = 16,
  cex = 0.9,
  col = make_color_transparent(df_map$color_beta_hat_trend_mm_per_year.N, alpha = 0.75)
)

# Draw the color legend outside the map, in the left margin.
legend_x_left <- xlim_map[1] - 0.4 * diff(xlim_map)
legend_x_right <- xlim_map[1] - 0.35 * diff(xlim_map)
legend_y_bottom <- ylim_map[1] + 0.3 * diff(ylim_map)
legend_y_top <- ylim_map[1] + 0.8 * diff(ylim_map)


par(xpd = TRUE)

# rect(
#   xleft = legend_x_left - 0.02 * diff(xlim_map),
#   ybottom = legend_y_bottom - 0.04 * diff(ylim_map),
#   xright = legend_x_right + 0.09 * diff(xlim_map),
#   ytop = legend_y_top + 0.04 * diff(ylim_map),
#   col = grDevices::rgb(1, 1, 1, 0.9),
#   border = "grey40",
#   lwd = 0.8
# )

legend_y <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(north_velocity_palette) + 1
)

for (i in seq_along(north_velocity_palette)) {
  rect(
    xleft = legend_x_left,
    ybottom = legend_y[i],
    xright = legend_x_right,
    ytop = legend_y[i + 1],
    col = north_velocity_palette[i],
    border = NA
  )
}

rect(
  xleft = legend_x_left,
  ybottom = legend_y_bottom,
  xright = legend_x_right,
  ytop = legend_y_top,
  border = "grey25",
  lwd = 0.8
)

legend_value_ticks <- pretty(range(north_velocity_breaks), n = 6)
legend_tick_positions <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(legend_value_ticks)
)

segments(
  x0 = legend_x_right,
  y0 = legend_tick_positions,
  x1 = legend_x_right + 0.008 * diff(xlim_map),
  y1 = legend_tick_positions,
  lwd = 0.8
)

text(
  x = legend_x_right + 0.014 * diff(xlim_map),
  y = legend_tick_positions,
  labels = legend_value_ticks,
  pos = 4,
  cex = 0.8
)

text(
  x = legend_x_left - 0.04 * diff(xlim_map),
  y = 0.5 * (legend_y_bottom + legend_y_top),
  labels = "Estimated North velocity (mm/year)",
  srt = 90,
  cex = 0.9
)


# dev.off()


#-------------------------------------------

boxplot(df_map$std_beta_hat_trend_mm_per_year.N)
boxplot(df_map$std_beta_hat_trend_mm_per_year.N, outline = FALSE)

# Third figure: same style as figure 2, but for the estimated standard
# deviation of the North component in mm/year.
north_sd_quantiles <- stats::quantile(
  df_map$std_beta_hat_trend_mm_per_year.N,
  probs = c(0.05, 0.95),
  na.rm = TRUE
)

north_sd_min <- north_sd_quantiles[1]
north_sd_max <- north_sd_quantiles[2]

if (!is.finite(north_sd_min) || !is.finite(north_sd_max) || north_sd_min >= north_sd_max) {
  north_sd_min <- min(df_map$std_beta_hat_trend_mm_per_year.N, na.rm = TRUE)
  north_sd_max <- max(df_map$std_beta_hat_trend_mm_per_year.N, na.rm = TRUE)
}

north_sd_for_color <- pmax(
  pmin(df_map$std_beta_hat_trend_mm_per_year.N, north_sd_max),
  north_sd_min
)

north_sd_breaks <- seq(
  from = north_sd_min,
  to = north_sd_max,
  length.out = 101
)

north_sd_palette <- grDevices::colorRampPalette(
  c("#F7FBFF", "#6BAED6", "#08306B")
)(100)

north_sd_color_index <- findInterval(
  north_sd_for_color,
  vec = north_sd_breaks,
  all.inside = TRUE
)

df_map$color_std_beta_hat_trend_mm_per_year.N <- north_sd_palette[north_sd_color_index]








# pdf("R/new_case_study_feb_26/analyze_station/plot/plot_standard_error_estimated_north_south_velocity_mm_year.pdf", width = 10.5, height = 8)

par(mfrow = c(1, 1), mar = c(4, 15, 3, 1), xpd = NA)
plot(
  NA,
  xlim = xlim_map,
  ylim = ylim_map,
  xlab = "Longitude",
  ylab = "Latitude",
  las = 1
)
mtext("Estimated North Velocity SD (mm/year)", line=1)
par(xpd = FALSE)

raster::plot(
  relief,
  col = relief_cols,
  breaks = relief_breaks,
  add = TRUE,
  legend = FALSE,
  axes = FALSE
)

for (x_grid in seq(-180, 180, by = 20)) {
  abline(v = x_grid, col = "grey90", lty = 2)
}

for (y_grid in seq(-90, 90, by = 10)) {
  abline(h = y_grid, col = "grey90", lty = 2)
}

tmp = tempdir()
world <- geodata::world(path = tmp)
countries_sf <- st_as_sf(world)

plot(
  countries_sf$geometry,
  add = TRUE,
  border = "black",
  lwd = 1,
  reset = FALSE
)

points(
  x = df_map$longitude,
  y = df_map$latitude,
  pch = 16,
  cex = 0.9,
  col = make_color_transparent(df_map$color_std_beta_hat_trend_mm_per_year.N, alpha = 0.45)
)

legend_x_left <- xlim_map[1] - 0.4 * diff(xlim_map)
legend_x_right <- xlim_map[1] - 0.35 * diff(xlim_map)
legend_y_bottom <- ylim_map[1] + 0.3 * diff(ylim_map)
legend_y_top <- ylim_map[1] + 0.8 * diff(ylim_map)

par(xpd = TRUE)

legend_y <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(north_sd_palette) + 1
)

for (i in seq_along(north_sd_palette)) {
  rect(
    xleft = legend_x_left,
    ybottom = legend_y[i],
    xright = legend_x_right,
    ytop = legend_y[i + 1],
    col = north_sd_palette[i],
    border = NA
  )
}

rect(
  xleft = legend_x_left,
  ybottom = legend_y_bottom,
  xright = legend_x_right,
  ytop = legend_y_top,
  border = "grey25",
  lwd = 0.8
)

legend_value_ticks <- pretty(range(north_sd_breaks), n = 6)
legend_tick_positions <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(legend_value_ticks)
)

segments(
  x0 = legend_x_right,
  y0 = legend_tick_positions,
  x1 = legend_x_right + 0.008 * diff(xlim_map),
  y1 = legend_tick_positions,
  lwd = 0.8
)

text(
  x = legend_x_right + 0.014 * diff(xlim_map),
  y = legend_tick_positions,
  labels = legend_value_ticks,
  pos = 4,
  cex = 0.8
)

text(
  x = legend_x_left - 0.04 * diff(xlim_map),
  y = 0.5 * (legend_y_bottom + legend_y_top),
  labels = "Estimated North velocity SD (mm/year)",
  srt = 90,
  cex = 0.9
)



# dev.off()
#-------------------------------------------


# Fourth figure: same style as figure 2, but for the estimated East velocity
# in mm/year.
east_velocity_quantiles <- stats::quantile(
  df_map$beta_hat_trend_mm_per_year.E,
  probs = c(0.05, 0.95),
  na.rm = TRUE
)

east_velocity_abs_limit <- max(abs(east_velocity_quantiles))

if (!is.finite(east_velocity_abs_limit) || east_velocity_abs_limit <= 0) {
  east_velocity_abs_limit <- max(abs(df_map$beta_hat_trend_mm_per_year.E), na.rm = TRUE)
}

east_velocity_for_color <- pmax(
  pmin(df_map$beta_hat_trend_mm_per_year.E, east_velocity_abs_limit),
  -east_velocity_abs_limit
)

east_velocity_breaks <- seq(
  from = -east_velocity_abs_limit,
  to = east_velocity_abs_limit,
  length.out = 101
)

east_velocity_palette <- grDevices::colorRampPalette(
  c("#2166AC", "#F7F7F7", "#B2182B")
)(100)

east_velocity_color_index <- findInterval(
  east_velocity_for_color,
  vec = east_velocity_breaks,
  all.inside = TRUE
)

df_map$color_beta_hat_trend_mm_per_year.E <- east_velocity_palette[east_velocity_color_index]

# pdf("R/new_case_study_feb_26/analyze_station/plot/plot_estimated_east_west_velocity_mm_year.pdf", width = 10.5, height = 8)

par(mfrow = c(1, 1), mar = c(4, 15, 3, 1), xpd = NA)
plot(
  NA,
  xlim = xlim_map,
  ylim = ylim_map,
  xlab = "Longitude",
  ylab = "Latitude",
  las = 1
)
mtext("Estimated East Velocity (mm/year)")
par(xpd = FALSE)

raster::plot(
  relief,
  col = relief_cols,
  breaks = relief_breaks,
  add = TRUE,
  legend = FALSE,
  axes = FALSE
)

for (x_grid in seq(-180, 180, by = 20)) {
  abline(v = x_grid, col = "grey90", lty = 2)
}

for (y_grid in seq(-90, 90, by = 10)) {
  abline(h = y_grid, col = "grey90", lty = 2)
}

tmp = tempdir()
world <- geodata::world(path = tmp)
countries_sf <- st_as_sf(world)

plot(
  countries_sf$geometry,
  add = TRUE,
  border = "black",
  lwd = 1,
  reset = FALSE
)

points(
  x = df_map$longitude,
  y = df_map$latitude,
  pch = 16,
  cex = 0.9,
  col = make_color_transparent(df_map$color_beta_hat_trend_mm_per_year.E, alpha = 0.75)
)

legend_x_left <- xlim_map[1] - 0.4 * diff(xlim_map)
legend_x_right <- xlim_map[1] - 0.35 * diff(xlim_map)
legend_y_bottom <- ylim_map[1] + 0.3 * diff(ylim_map)
legend_y_top <- ylim_map[1] + 0.8 * diff(ylim_map)

par(xpd = TRUE)

legend_y <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(east_velocity_palette) + 1
)

for (i in seq_along(east_velocity_palette)) {
  rect(
    xleft = legend_x_left,
    ybottom = legend_y[i],
    xright = legend_x_right,
    ytop = legend_y[i + 1],
    col = east_velocity_palette[i],
    border = NA
  )
}

rect(
  xleft = legend_x_left,
  ybottom = legend_y_bottom,
  xright = legend_x_right,
  ytop = legend_y_top,
  border = "grey25",
  lwd = 0.8
)

legend_value_ticks <- pretty(range(east_velocity_breaks), n = 6)
legend_tick_positions <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(legend_value_ticks)
)

segments(
  x0 = legend_x_right,
  y0 = legend_tick_positions,
  x1 = legend_x_right + 0.008 * diff(xlim_map),
  y1 = legend_tick_positions,
  lwd = 0.8
)

text(
  x = legend_x_right + 0.014 * diff(xlim_map),
  y = legend_tick_positions,
  labels = legend_value_ticks,
  pos = 4,
  cex = 0.8
)

text(
  x = legend_x_left - 0.028 * diff(xlim_map),
  y = 0.5 * (legend_y_bottom + legend_y_top),
  labels = "Estimated East velocity (mm/year)",
  srt = 90,
  cex = 0.9
)

# dev.off()



#-------------------------------------------


# Fifth figure: same style as figure 3, but for the estimated standard
# deviation of the East component in mm/year.
east_sd_quantiles <- stats::quantile(
  df_map$std_beta_hat_trend_mm_per_year.E,
  probs = c(0.05, 0.95),
  na.rm = TRUE
)

east_sd_min <- east_sd_quantiles[1]
east_sd_max <- east_sd_quantiles[2]

if (!is.finite(east_sd_min) || !is.finite(east_sd_max) || east_sd_min >= east_sd_max) {
  east_sd_min <- min(df_map$std_beta_hat_trend_mm_per_year.E, na.rm = TRUE)
  east_sd_max <- max(df_map$std_beta_hat_trend_mm_per_year.E, na.rm = TRUE)
}

east_sd_for_color <- pmax(
  pmin(df_map$std_beta_hat_trend_mm_per_year.E, east_sd_max),
  east_sd_min
)

east_sd_breaks <- seq(
  from = east_sd_min,
  to = east_sd_max,
  length.out = 101
)

east_sd_palette <- grDevices::colorRampPalette(
  c("#F7FBFF", "#6BAED6", "#08306B")
)(100)

east_sd_color_index <- findInterval(
  east_sd_for_color,
  vec = east_sd_breaks,
  all.inside = TRUE
)

df_map$color_std_beta_hat_trend_mm_per_year.E <- east_sd_palette[east_sd_color_index]

# pdf("R/new_case_study_feb_26/analyze_station/plot/plot_standard_error_estimated_east_west_velocity_mm_year.pdf", width = 10.5, height = 8)

par(mfrow = c(1, 1), mar = c(4, 15, 3, 1), xpd = NA)
plot(
  NA,
  xlim = xlim_map,
  ylim = ylim_map,
  xlab = "Longitude",
  ylab = "Latitude",
  las = 1
)
mtext("Estimated East Velocity SD (mm/year)")
par(xpd = FALSE)

raster::plot(
  relief,
  col = relief_cols,
  breaks = relief_breaks,
  add = TRUE,
  legend = FALSE,
  axes = FALSE
)

for (x_grid in seq(-180, 180, by = 20)) {
  abline(v = x_grid, col = "grey90", lty = 2)
}

for (y_grid in seq(-90, 90, by = 10)) {
  abline(h = y_grid, col = "grey90", lty = 2)
}

tmp = tempdir()
world <- geodata::world(path = tmp)
countries_sf <- st_as_sf(world)

plot(
  countries_sf$geometry,
  add = TRUE,
  border = "black",
  lwd = 1,
  reset = FALSE
)

points(
  x = df_map$longitude,
  y = df_map$latitude,
  pch = 16,
  cex = 0.9,
  col = make_color_transparent(df_map$color_std_beta_hat_trend_mm_per_year.E, alpha = 0.45)
)

legend_x_left <- xlim_map[1] - 0.4 * diff(xlim_map)
legend_x_right <- xlim_map[1] - 0.35 * diff(xlim_map)
legend_y_bottom <- ylim_map[1] + 0.3 * diff(ylim_map)
legend_y_top <- ylim_map[1] + 0.8 * diff(ylim_map)

par(xpd = TRUE)

legend_y <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(east_sd_palette) + 1
)

for (i in seq_along(east_sd_palette)) {
  rect(
    xleft = legend_x_left,
    ybottom = legend_y[i],
    xright = legend_x_right,
    ytop = legend_y[i + 1],
    col = east_sd_palette[i],
    border = NA
  )
}

rect(
  xleft = legend_x_left,
  ybottom = legend_y_bottom,
  xright = legend_x_right,
  ytop = legend_y_top,
  border = "grey25",
  lwd = 0.8
)

legend_value_ticks <- pretty(range(east_sd_breaks), n = 6)
legend_tick_positions <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(legend_value_ticks)
)

segments(
  x0 = legend_x_right,
  y0 = legend_tick_positions,
  x1 = legend_x_right + 0.008 * diff(xlim_map),
  y1 = legend_tick_positions,
  lwd = 0.8
)

text(
  x = legend_x_right + 0.014 * diff(xlim_map),
  y = legend_tick_positions,
  labels = legend_value_ticks,
  pos = 4,
  cex = 0.8
)

text(
  x = legend_x_left - 0.028 * diff(xlim_map),
  y = 0.5 * (legend_y_bottom + legend_y_top),
  labels = "Estimated East velocity SD (mm/year)",
  srt = 90,
  cex = 0.9
)

# dev.off()



#-------------------------------------------


# Sixth figure: same style as figure 4, but for the estimated vertical velocity
# in mm/year.
vertical_velocity_quantiles <- stats::quantile(
  df_map$beta_hat_trend_mm_per_year.V,
  probs = c(0.05, 0.95),
  na.rm = TRUE
)

vertical_velocity_abs_limit <- max(abs(vertical_velocity_quantiles))

if (!is.finite(vertical_velocity_abs_limit) || vertical_velocity_abs_limit <= 0) {
  vertical_velocity_abs_limit <- max(abs(df_map$beta_hat_trend_mm_per_year.V), na.rm = TRUE)
}

vertical_velocity_for_color <- pmax(
  pmin(df_map$beta_hat_trend_mm_per_year.V, vertical_velocity_abs_limit),
  -vertical_velocity_abs_limit
)

vertical_velocity_breaks <- seq(
  from = -vertical_velocity_abs_limit,
  to = vertical_velocity_abs_limit,
  length.out = 101
)

vertical_velocity_palette <- grDevices::colorRampPalette(
  c("#2166AC", "#F7F7F7", "#B2182B")
)(100)

vertical_velocity_color_index <- findInterval(
  vertical_velocity_for_color,
  vec = vertical_velocity_breaks,
  all.inside = TRUE
)

df_map$color_beta_hat_trend_mm_per_year.V <- vertical_velocity_palette[vertical_velocity_color_index]

# pdf("R/new_case_study_feb_26/analyze_station/plot/plot_estimated_vertical_velocity_mm_year.pdf", width = 10.5, height = 8)

par(mfrow = c(1, 1), mar = c(4, 15, 3, 1), xpd = NA)
plot(
  NA,
  xlim = xlim_map,
  ylim = ylim_map,
  xlab = "Longitude",
  ylab = "Latitude",
  las = 1
)
mtext("Estimated Vertical Velocity (mm/year)")
par(xpd = FALSE)

raster::plot(
  relief,
  col = relief_cols,
  breaks = relief_breaks,
  add = TRUE,
  legend = FALSE,
  axes = FALSE
)

for (x_grid in seq(-180, 180, by = 20)) {
  abline(v = x_grid, col = "grey90", lty = 2)
}

for (y_grid in seq(-90, 90, by = 10)) {
  abline(h = y_grid, col = "grey90", lty = 2)
}

tmp = tempdir()
world <- geodata::world(path = tmp)
countries_sf <- st_as_sf(world)

plot(
  countries_sf$geometry,
  add = TRUE,
  border = "black",
  lwd = 1,
  reset = FALSE
)

points(
  x = df_map$longitude,
  y = df_map$latitude,
  pch = 16,
  cex = 0.9,
  col = make_color_transparent(df_map$color_beta_hat_trend_mm_per_year.V, alpha = 0.75)
)

legend_x_left <- xlim_map[1] - 0.4 * diff(xlim_map)
legend_x_right <- xlim_map[1] - 0.35 * diff(xlim_map)
legend_y_bottom <- ylim_map[1] + 0.3 * diff(ylim_map)
legend_y_top <- ylim_map[1] + 0.8 * diff(ylim_map)

par(xpd = TRUE)

legend_y <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(vertical_velocity_palette) + 1
)

for (i in seq_along(vertical_velocity_palette)) {
  rect(
    xleft = legend_x_left,
    ybottom = legend_y[i],
    xright = legend_x_right,
    ytop = legend_y[i + 1],
    col = vertical_velocity_palette[i],
    border = NA
  )
}

rect(
  xleft = legend_x_left,
  ybottom = legend_y_bottom,
  xright = legend_x_right,
  ytop = legend_y_top,
  border = "grey25",
  lwd = 0.8
)

legend_value_ticks <- pretty(range(vertical_velocity_breaks), n = 6)
legend_tick_positions <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(legend_value_ticks)
)

segments(
  x0 = legend_x_right,
  y0 = legend_tick_positions,
  x1 = legend_x_right + 0.008 * diff(xlim_map),
  y1 = legend_tick_positions,
  lwd = 0.8
)

text(
  x = legend_x_right + 0.014 * diff(xlim_map),
  y = legend_tick_positions,
  labels = legend_value_ticks,
  pos = 4,
  cex = 0.8
)

text(
  x = legend_x_left - 0.028 * diff(xlim_map),
  y = 0.5 * (legend_y_bottom + legend_y_top),
  labels = "Estimated Vertical velocity (mm/year)",
  srt = 90,
  cex = 0.9
)

# dev.off()


#-------------------------------------------


# Seventh figure: same style as figure 5, but for the estimated standard
# deviation of the vertical component in mm/year.
vertical_sd_quantiles <- stats::quantile(
  df_map$std_beta_hat_trend_mm_per_year.V,
  probs = c(0.05, 0.95),
  na.rm = TRUE
)

vertical_sd_min <- vertical_sd_quantiles[1]
vertical_sd_max <- vertical_sd_quantiles[2]

if (!is.finite(vertical_sd_min) || !is.finite(vertical_sd_max) || vertical_sd_min >= vertical_sd_max) {
  vertical_sd_min <- min(df_map$std_beta_hat_trend_mm_per_year.V, na.rm = TRUE)
  vertical_sd_max <- max(df_map$std_beta_hat_trend_mm_per_year.V, na.rm = TRUE)
}

vertical_sd_for_color <- pmax(
  pmin(df_map$std_beta_hat_trend_mm_per_year.V, vertical_sd_max),
  vertical_sd_min
)

vertical_sd_breaks <- seq(
  from = vertical_sd_min,
  to = vertical_sd_max,
  length.out = 101
)

vertical_sd_palette <- grDevices::colorRampPalette(
  c("#F7FBFF", "#6BAED6", "#08306B")
)(100)

vertical_sd_color_index <- findInterval(
  vertical_sd_for_color,
  vec = vertical_sd_breaks,
  all.inside = TRUE
)

df_map$color_std_beta_hat_trend_mm_per_year.V <- vertical_sd_palette[vertical_sd_color_index]

# pdf("R/new_case_study_feb_26/analyze_station/plot/plot_standard_error_estimated_vertical_velocity_mm_year.pdf", width = 10.5, height = 8)

par(mfrow = c(1, 1), mar = c(4, 15, 3, 1), xpd = NA)
plot(
  NA,
  xlim = xlim_map,
  ylim = ylim_map,
  xlab = "Longitude",
  ylab = "Latitude",
  las = 1
)
mtext("Estimated Vertical Velocity SD (mm/year)")
par(xpd = FALSE)

raster::plot(
  relief,
  col = relief_cols,
  breaks = relief_breaks,
  add = TRUE,
  legend = FALSE,
  axes = FALSE
)

for (x_grid in seq(-180, 180, by = 20)) {
  abline(v = x_grid, col = "grey90", lty = 2)
}

for (y_grid in seq(-90, 90, by = 10)) {
  abline(h = y_grid, col = "grey90", lty = 2)
}

tmp = tempdir()
world <- geodata::world(path = tmp)
countries_sf <- st_as_sf(world)

plot(
  countries_sf$geometry,
  add = TRUE,
  border = "black",
  lwd = 1,
  reset = FALSE
)

points(
  x = df_map$longitude,
  y = df_map$latitude,
  pch = 16,
  cex = 0.9,
  col = make_color_transparent(df_map$color_std_beta_hat_trend_mm_per_year.V, alpha = 0.45)
)

legend_x_left <- xlim_map[1] - 0.4 * diff(xlim_map)
legend_x_right <- xlim_map[1] - 0.35 * diff(xlim_map)
legend_y_bottom <- ylim_map[1] + 0.3 * diff(ylim_map)
legend_y_top <- ylim_map[1] + 0.8 * diff(ylim_map)

par(xpd = TRUE)

legend_y <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(vertical_sd_palette) + 1
)

for (i in seq_along(vertical_sd_palette)) {
  rect(
    xleft = legend_x_left,
    ybottom = legend_y[i],
    xright = legend_x_right,
    ytop = legend_y[i + 1],
    col = vertical_sd_palette[i],
    border = NA
  )
}

rect(
  xleft = legend_x_left,
  ybottom = legend_y_bottom,
  xright = legend_x_right,
  ytop = legend_y_top,
  border = "grey25",
  lwd = 0.8
)

legend_value_ticks <- pretty(range(vertical_sd_breaks), n = 6)
legend_tick_positions <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(legend_value_ticks)
)

segments(
  x0 = legend_x_right,
  y0 = legend_tick_positions,
  x1 = legend_x_right + 0.008 * diff(xlim_map),
  y1 = legend_tick_positions,
  lwd = 0.8
)

text(
  x = legend_x_right + 0.014 * diff(xlim_map),
  y = legend_tick_positions,
  labels = legend_value_ticks,
  pos = 4,
  cex = 0.8
)

text(
  x = legend_x_left - 0.028 * diff(xlim_map),
  y = 0.5 * (legend_y_bottom + legend_y_top),
  labels = "Estimated Vertical velocity SD (mm/year)",
  srt = 90,
  cex = 0.9
)

# dev.off()











#-------------------------------------------


# Eighth figure: same arrow map style as figure 2, but the arrow color now
# represents the L2 norm of the estimated standard deviations for the North
# and East velocity components, in mm/year.
df_map_plot$l2_norm_sd_NE <- sqrt(
  df_map_plot$std_beta_hat_trend_mm_per_year.N^2 +
    df_map_plot$std_beta_hat_trend_mm_per_year.E^2
)

sd_ne_quantiles <- stats::quantile(
  df_map$l2_norm_sd_NE,
  probs = c(0.05, 0.95),
  na.rm = TRUE
)

sd_ne_min <- sd_ne_quantiles[1]
sd_ne_max <- sd_ne_quantiles[2]

if (!is.finite(sd_ne_min) || !is.finite(sd_ne_max) || sd_ne_min >= sd_ne_max) {
  sd_ne_min <- min(df_map_plot$l2_norm_sd_NE, na.rm = TRUE)
  sd_ne_max <- max(df_map_plot$l2_norm_sd_NE, na.rm = TRUE)
}

sd_ne_for_color <- pmax(
  pmin(df_map_plot$l2_norm_sd_NE, sd_ne_max),
  sd_ne_min
)

sd_ne_breaks <- seq(
  from = sd_ne_min,
  to = sd_ne_max,
  length.out = 101
)

sd_ne_palette <- grDevices::colorRampPalette(
  c("#FFF5EB", "#FDBE85", "#E6550D", "#7F0000")
)(100)

sd_ne_color_index <- findInterval(
  sd_ne_for_color,
  vec = sd_ne_breaks,
  all.inside = TRUE
)

df_map_plot$color_l2_norm_sd_NE <- sd_ne_palette[sd_ne_color_index]

# pdf("R/new_case_study_feb_26/analyze_station/plot/plot_map_estimated_velocities_colored_by_sd_l2_mm_year.pdf", width = 10.5, height = 8)

par(mfrow = c(1, 1), mar = c(4, 15, 3, 1), xpd = NA)
plot(
  NA,
  xlim = xlim_map,
  ylim = ylim_map,
  xlab = "Longitude",
  ylab = "Latitude",
  las = 1
)
mtext("Estimated North-East Velocities Colored by SD L2 Norm")

par(xpd = FALSE)
raster::plot(
  relief,
  col = relief_cols,
  breaks = relief_breaks,
  add = TRUE,
  legend = FALSE,
  axes = FALSE
)

for (x_grid in seq(-180, 180, by = 20)) {
  abline(v = x_grid, col = "grey90", lty = 2)
}

for (y_grid in seq(-90, 90, by = 10)) {
  abline(h = y_grid, col = "grey90", lty = 2)
}

map(
  "world",
  xlim = xlim_map,
  ylim = ylim_map,
  add = TRUE,
  col = "grey15",
  lwd = 0.8
)

points(
  x = df_map_plot$longitude,
  y = df_map_plot$latitude,
  pch = 16,
  cex = 0.35,
  col = make_color_transparent("black", alpha = 0.35)
)

arrows(
  x0 = df_map_plot$longitude,
  y0 = df_map_plot$latitude,
  x1 = df_map_plot$longitude + arrow_scale * df_map_plot$beta_hat_trend_mm_per_year.E,
  y1 = df_map_plot$latitude + arrow_scale * df_map_plot$beta_hat_trend_mm_per_year.N,
  length = length_of_arrow_corner,
  lwd = 1,
  col = make_color_transparent(df_map_plot$color_l2_norm_sd_NE, alpha = 0.8)
)

legend_x0 <- xlim_map[1] + 0.01 * diff(xlim_map)
legend_y0 <- ylim_map[1] + 0.05 * diff(ylim_map)

arrows(
  x0 = legend_x0,
  y0 = legend_y0,
  x1 = legend_x0 + arrow_scale * 20,
  y1 = legend_y0,
  length = length_of_arrow_corner,
  lwd = 1,
  col = "black"
)

text(
  x = legend_x0 + 4.9,
  y = legend_y0 - 0.01 * diff(ylim_map),
  labels = "20 mm/year",
  pos = 4,
  cex = 0.9
)

legend_x_left <- xlim_map[1] - 0.4 * diff(xlim_map)
legend_x_right <- xlim_map[1] - 0.35 * diff(xlim_map)
legend_y_bottom <- ylim_map[1] + 0.3 * diff(ylim_map)
legend_y_top <- ylim_map[1] + 0.8 * diff(ylim_map)

par(xpd = TRUE)

legend_y <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(sd_ne_palette) + 1
)

for (i in seq_along(sd_ne_palette)) {
  rect(
    xleft = legend_x_left,
    ybottom = legend_y[i],
    xright = legend_x_right,
    ytop = legend_y[i + 1],
    col = sd_ne_palette[i],
    border = NA
  )
}

rect(
  xleft = legend_x_left,
  ybottom = legend_y_bottom,
  xright = legend_x_right,
  ytop = legend_y_top,
  border = "grey25",
  lwd = 0.8
)

legend_value_ticks <- pretty(range(sd_ne_breaks), n = 6)
legend_tick_positions <- seq(
  from = legend_y_bottom,
  to = legend_y_top,
  length.out = length(legend_value_ticks)
)

segments(
  x0 = legend_x_right,
  y0 = legend_tick_positions,
  x1 = legend_x_right + 0.008 * diff(xlim_map),
  y1 = legend_tick_positions,
  lwd = 0.8
)

text(
  x = legend_x_right + 0.014 * diff(xlim_map),
  y = legend_tick_positions,
  labels = legend_value_ticks,
  pos = 4,
  cex = 0.8
)

text(
  x = legend_x_left - 0.028 * diff(xlim_map),
  y = 0.5 * (legend_y_bottom + legend_y_top),
  labels = "L2 norm of velocity SD (N/E, mm/year)",
  srt = 90,
  cex = 0.9
)

# dev.off()
