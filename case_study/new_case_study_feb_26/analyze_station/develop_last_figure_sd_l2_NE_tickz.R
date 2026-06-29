rm(list = ls())


options(error = NULL)


#---------------------------------------------------
library(raster)
library(maps)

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

# Convert one ETOPO palette row to a semi-transparent color.
etopo_row_to_color <- function(row) {
  grDevices::rgb(
    red = row[2] / 256,
    green = row[3] / 256,
    blue = row[4] / 256,
    alpha = 0.22
  )
}

format_longitude_west <- function(values) {
  paste0(abs(values), "\u00B0W")
}

format_latitude_north <- function(values) {
  paste0(values, "\u00B0N")
}

draw_bottom_centered_arrow_legend <- function(
  circle_center_x,
  circle_center_y,
  circle_radius,
  arrow_length,
  label,
  vertical_offset_frac = 0.78,
  lwd_segment=1,
  text_offset_frac = 0.09,
  cex = 0.9,
  scaling_cap_half_height = 0.018
) {
  legend_y <- circle_center_y - vertical_offset_frac * circle_radius
  text_y <- legend_y - text_offset_frac * circle_radius
  arrow_x0 <- circle_center_x - 0.5 * arrow_length
  arrow_x1 <- circle_center_x + 0.5 * arrow_length

  cap_half_height <- scaling_cap_half_height * circle_radius

  segments(
    x0 = arrow_x0,
    y0 = legend_y,
    x1 = arrow_x1,
    y1 = legend_y,
    lwd = lwd_segment,
    col = "black"
  )

  segments(
    x0 = arrow_x0,
    y0 = legend_y - cap_half_height,
    x1 = arrow_x0,
    y1 = legend_y + cap_half_height,
    lwd =lwd_segment,
    col = "black"
  )

  segments(
    x0 = arrow_x1,
    y0 = legend_y - cap_half_height,
    x1 = arrow_x1,
    y1 = legend_y + cap_half_height,
    lwd = lwd_segment,
    col = "black"
  )

  text(
    x = circle_center_x,
    y = text_y,
    labels = label,
    cex = cex
  )
}

draw_visually_round_circle <- function(
  center_x,
  center_y,
  radius_x,
  border = "grey20",
  lwd = 1.1,
  n = 400
) {
  theta <- seq(0, 2 * pi, length.out = n)
  pin <- par("pin")
  usr <- par("usr")
  x_units_per_inch <- diff(usr[1:2]) / pin[1]
  y_units_per_inch <- diff(usr[3:4]) / pin[2]
  radius_y <- radius_x * y_units_per_inch / x_units_per_inch

  lines(
    x = center_x + radius_x * cos(theta),
    y = center_y + radius_y * sin(theta),
    col = border,
    lwd = lwd
  )
}

compile_tikz_figure <- function(tex_file, engine = c("pdflatex", "lualatex")) {
  engine <- match.arg(engine)
  output_dir <- normalizePath(dirname(tex_file), mustWork = FALSE)
  tex_basename <- basename(tex_file)
  tex_cache_root <- file.path(tempdir(), "texlive-cache")
  texmfvar_dir <- file.path(tex_cache_root, "texmf-var")
  texmfconfig_dir <- file.path(tex_cache_root, "texmf-config")
  luatex_cache_dir <- file.path(tex_cache_root, "luatex-cache")
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(output_dir)

  dir.create(texmfvar_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(texmfconfig_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(luatex_cache_dir, recursive = TRUE, showWarnings = FALSE)

  status <- system2(
    command = engine,
    args = c(
      "-interaction=nonstopmode",
      "-halt-on-error",
      sprintf("-output-directory=%s", output_dir),
      tex_basename
    ),
    env = c(
      sprintf("TEXMFVAR=%s", texmfvar_dir),
      sprintf("TEXMFCONFIG=%s", texmfconfig_dir),
      sprintf("LUAOTFLOAD_CACHE=%s", luatex_cache_dir)
    ),
    stdout = TRUE,
    stderr = TRUE
  )

  exit_status <- attr(status, "status")
  if (is.null(exit_status)) {
    exit_status <- 0L
  }

  if (exit_status != 0L) {
    stop(
      sprintf(
        "Compilation of %s failed with %s.\n%s",
        tex_file,
        engine,
        paste(status, collapse = "\n")
      )
    )
  }

  invisible(status)
}

# Input data.
load("R/new_case_study_feb_26/analyze_station/data/mat_result_simulation_2026-03-14_16-35-29.562571.rda")
load("R/new_case_study_feb_26/get_info_station/data/df_station_to_analyze.rda")

conversion_m_per_day_to_mm_per_year <- 1000 * 365.25

# Keep the three components and convert trend estimates to mm/year.
df_horizontal_long <- subset(
  df_all_results,
  component %in% c("N", "E", "V") &
    !is.na(beta_hat_trend) &
    !is.na(std_beta_hat_trend)
)

df_horizontal_long$beta_hat_trend_mm_per_year <- (
  df_horizontal_long$beta_hat_trend * conversion_m_per_day_to_mm_per_year
)

df_horizontal_long$std_beta_hat_trend_mm_per_year <- (
  df_horizontal_long$std_beta_hat_trend * conversion_m_per_day_to_mm_per_year
)






# Put one station per row with N/E/V trend and SD columns.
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

df_map <- merge(
  df_horizontal,
  df_station_to_analyze[, c("station_name", "latitude", "longitude")],
  by = "station_name",
  all.x = TRUE
)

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







# #----------------------------------------compute statistics
# # number of stations
nrow(df_map)

# et info station got by previous first run analysis
load("R/new_case_study_feb_26/get_info_station/data/df_station_to_analyze.rda")
# merge df station to analyse to df map
df_station_and_info = dplyr::left_join(
  df_map,
  df_station_to_analyze,
  by = "station_name"
)



nrow(df_station_and_info) 




range(df_station_and_info$proportion_missing)
range(df_station_and_info$nbr_observed_data_points)

df_station_and_info$total_number_of_points_three_axis = df_station_and_info$total_length_if_all_observed * 3
sum(df_station_and_info$total_number_of_points_three_axis)









#------------------------------------------------------



































x_pad <- 5
y_pad <- 5
xlim_map <- range(df_map$longitude) + c(-x_pad, x_pad)
xlim_map <- c(-172, -40.5)
ylim <- range(df_map$latitude) + c(-y_pad, y_pad)
ylim_map =c(9, 79)
xlim_zoom_right <- c(-83, -73)
ylim_zoom_right <- c(35.5, 40.5)
circle_center_x_zoom_right <- mean(xlim_zoom_right)
circle_center_y_zoom_right <- mean(ylim_zoom_right)
square_side_zoom_right <- max(
  diff(xlim_zoom_right),
  diff(ylim_zoom_right)
)
xlim_zoom_right <- circle_center_x_zoom_right + c(-0.5, 0.5) * square_side_zoom_right
ylim_zoom_right <- circle_center_y_zoom_right + c(-0.5, 0.5) * square_side_zoom_right
circle_radius_zoom_right <- 0.5 * square_side_zoom_right
circle_radius_filter_zoom_right <- 0.94 * circle_radius_zoom_right

xlim_zoom_left <- c(-122.25, -114.25)
ylim_zoom_left <- c(30, 38)
circle_center_x_zoom_left <- mean(xlim_zoom_left)
circle_center_y_zoom_left <- mean(ylim_zoom_left)
square_side_zoom_left <- max(
  diff(xlim_zoom_left),
  diff(ylim_zoom_left)
)
xlim_zoom_left <- circle_center_x_zoom_left + c(-0.5, 0.5) * square_side_zoom_left
ylim_zoom_left <- circle_center_y_zoom_left + c(-0.5, 0.5) * square_side_zoom_left
circle_radius_zoom_left <- 0.5 * square_side_zoom_left
circle_radius_filter_zoom_left <- 0.94 * circle_radius_zoom_left

# Relief background.
pal <- read.table("R/case_study/color/ETOPO1.pg")
pal <- as.matrix(pal[nrow(pal):1, ])
relief_cols <- apply(pal, 1, etopo_row_to_color)
relief_breaks <- unique(c(-11500, pal[, 1]))
relief <- raster("R/new_case_study_feb_26/analyze_station/data/relief_manual_tiles/merged_relief_from_manual_noaa_tiles.tif")

# Remove stations with extreme horizontal velocity magnitude before drawing arrows. merged_relief_from_manual_noaa_tiles.tif
df_map$l2_norm_estimated_velocity_NE <- sqrt(
  df_map$beta_hat_trend_mm_per_year.N^2 +
    df_map$beta_hat_trend_mm_per_year.E^2
)

l2_norm_quartiles <- stats::quantile(
  df_map$l2_norm_estimated_velocity_NE,
  probs = c(0.25, 0.75),
  na.rm = TRUE
)
l2_norm_iqr <- l2_norm_quartiles[2] - l2_norm_quartiles[1]
l2_norm_outlier_threshold <- l2_norm_quartiles[2] + 5 * l2_norm_iqr

df_map$is_extreme_l2_norm_estimated_velocity_NE <- (
  df_map$l2_norm_estimated_velocity_NE > l2_norm_outlier_threshold
)
df_map_plot <- subset(df_map, !is_extreme_l2_norm_estimated_velocity_NE)

# Arrow scaling.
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
length_of_arrow_corner <- 0.05

# Last figure: arrows colored by the L2 norm of the N/E velocity SD.
df_map_plot$l2_norm_sd_NE <- sqrt(
  df_map_plot$std_beta_hat_trend_mm_per_year.N^2 +
    df_map_plot$std_beta_hat_trend_mm_per_year.E^2
)

sd_ne_quantiles <- stats::quantile(
  df_map_plot$l2_norm_sd_NE,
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
  c("#D8B1C3", "#C97AA3", "#A84E8A", "#6F2F8A", "#2D1E5F")
)(100)

sd_ne_color_index <- findInterval(
  sd_ne_for_color,
  vec = sd_ne_breaks,
  all.inside = TRUE
)

df_map_plot$color_l2_norm_sd_NE <- sd_ne_palette[sd_ne_color_index]

# Set to TRUE to draw higher-SD arrows first, FALSE to draw them last.
draw_high_sd_first <- FALSE

draw_order <- order(
  df_map_plot$l2_norm_sd_NE,
  decreasing = draw_high_sd_first
)
df_map_plot <- df_map_plot[draw_order, ]





# try with tikz
library(tikzDevice)

# 
tikz(file  = "R/new_case_study_feb_26/analyze_station/plot/develop_last_figure_sd_l2_NE_new.tex",
     width = 12, height = 9, standAlone = T)


# pdf("R/new_case_study_feb_26/analyze_station/plot/develop_last_figure_sd_l2_NE.pdf", width = 11.5, height = 9)
par(mfrow = c(1, 1), mar = c(6, 19, 1, 1), xpd = NA)
plot(
  NA,
  xlim = xlim_map,
  ylim = ylim_map,
  xlab = "",
  ylab = "",
  las = 1,
  axes = FALSE
)
cex_axis_label = 2.3
cex_axis_ticks = 1.9
mtext(side=1, line=3.5, "Longitude", cex = cex_axis_label)
mtext(side=2, line=6.2, "Latitude", cex =cex_axis_label)
axis(1, at = axTicks(1), labels = format_longitude_west(axTicks(1)), cex.axis = cex_axis_ticks)
axis(2, at = axTicks(2), labels = format_latitude_north(axTicks(2)), cex.axis = cex_axis_ticks, las = 1)
box()
ticks_x_map <- axTicks(1)
ticks_y_map <- axTicks(2)
# mtext("Estimated North-East Velocities (mm/year)", side = 3, line = 1, cex = 1.1)

par(xpd = FALSE)
raster::plot(
  relief,
  col = relief_cols,
  breaks = relief_breaks,
  add = TRUE,
  legend = FALSE,
  axes = FALSE
)

for (x_grid in ticks_x_map) {
  abline(v = x_grid, col = "grey80", lty = 2)
}

for (y_grid in ticks_y_map) {
  abline(h = y_grid, col = "grey80", lty = 2)
}

map(
  "world",
  xlim = xlim_map,
  ylim = ylim_map,
  add = TRUE,
  col = "grey15",
  lwd = 0.8
)

alpha_val_arrow = .55
arrows(
  x0 = df_map_plot$longitude,
  y0 = df_map_plot$latitude,
  x1 = df_map_plot$longitude + arrow_scale * df_map_plot$beta_hat_trend_mm_per_year.E,
  y1 = df_map_plot$latitude + arrow_scale * df_map_plot$beta_hat_trend_mm_per_year.N,
  length = length_of_arrow_corner,
  lwd = 1.2,
  col = make_color_transparent(df_map_plot$color_l2_norm_sd_NE, alpha =alpha_val_arrow)
)

# add_north_america_inset_aligned(xlim_map, ylim_map)
draw_visually_round_circle(
  center_x = circle_center_x_zoom_right,
  center_y = circle_center_y_zoom_right,
  radius_x = circle_radius_zoom_right,
  border = "grey20",
  lwd = 1.1
)

draw_visually_round_circle(
  center_x = circle_center_x_zoom_left,
  center_y = circle_center_y_zoom_left,
  radius_x = circle_radius_zoom_left,
  border = "grey20",
  lwd = 1.1
)



legend_x0 <- xlim_map[1] + 0.015 * diff(xlim_map)
legend_y0 <- ylim_map[1] #- 0.01 * diff(ylim_map)

legend_cap_half_height <- 0.0065 * diff(ylim_map)
lwd_segment_legend_fig1 = 3
segments(
  x0 = legend_x0,
  y0 = legend_y0,
  x1 = legend_x0 + arrow_scale * 20,
  y1 = legend_y0,
  lwd = lwd_segment_legend_fig1,
  col = "black"
)

segments(
  x0 = legend_x0,
  y0 = legend_y0 - legend_cap_half_height,
  x1 = legend_x0,
  y1 = legend_y0 + legend_cap_half_height,
  lwd = lwd_segment_legend_fig1,  col = "black"
)

segments(
  x0 = legend_x0 + arrow_scale * 20,
  y0 = legend_y0 - legend_cap_half_height,
  x1 = legend_x0 + arrow_scale * 20,
  y1 = legend_y0 + legend_cap_half_height,
  lwd = lwd_segment_legend_fig1,  col = "black"
)
cex_legend = 1.8
text(
  x = legend_x0 + 5.35,
  y = legend_y0,
  labels = "20 mm/year",
  adj = c(0, 0.5),
  cex = cex_legend
)

legend_x_left <- xlim_map[1] - 0.34 * diff(xlim_map)
legend_x_right <- xlim_map[1] - 0.31 * diff(xlim_map)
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
  cex = cex_legend
)

text(
  x = legend_x_left - 0.034 * diff(xlim_map),
  y = 0.5 * (legend_y_bottom + legend_y_top),
  labels = "Uncertainty N/E (mm/year)",
  srt = 90,
  cex = cex_axis_label
)

box()
dev.off()

compile_tikz_figure(
  tex_file = "R/new_case_study_feb_26/analyze_station/plot/develop_last_figure_sd_l2_NE_new.tex",
  engine = "lualatex"
)




#----------------------------------------

# Independent right-side zoom. This does not modify the main figure above.
relief_zoom_right <- raster(
  "R/new_case_study_feb_26/analyze_station/data/relief/relief_for_zoom_right4.tiff"
)

df_map_plot_zoom_right <- subset(
  df_map_plot,
  longitude >= xlim_zoom_right[1] &
    longitude <= xlim_zoom_right[2] &
    latitude >= ylim_zoom_right[1] &
    latitude <= ylim_zoom_right[2]
)

df_map_plot_zoom_right$arrow_x1 <- (
  df_map_plot_zoom_right$longitude +
    arrow_scale * df_map_plot_zoom_right$beta_hat_trend_mm_per_year.E
)

df_map_plot_zoom_right$arrow_y1 <- (
  df_map_plot_zoom_right$latitude +
    arrow_scale * df_map_plot_zoom_right$beta_hat_trend_mm_per_year.N
)

df_map_plot_zoom_right$distance_start_to_circle_center <- sqrt(
  (df_map_plot_zoom_right$longitude - circle_center_x_zoom_right)^2 +
    (df_map_plot_zoom_right$latitude - circle_center_y_zoom_right)^2
)


df_map_plot_zoom_right$distance_end_to_circle_center <- sqrt(
  (df_map_plot_zoom_right$arrow_x1 - circle_center_x_zoom_right)^2 +
    (df_map_plot_zoom_right$arrow_y1 - circle_center_y_zoom_right)^2
)

df_map_plot_zoom_right <- subset(
  df_map_plot_zoom_right,
  distance_start_to_circle_center <= circle_radius_filter_zoom_right &
    distance_end_to_circle_center <= circle_radius_filter_zoom_right
)

library(tibble)
library(tidygeocoder)

df_city_zoom_right <- tibble::tibble(
  address = c(
 
    "Baltimore, Maryland, USA",
    "Raleigh, North Carolina, USA",
    "Richmond, Virginia, USA"
  )
)

df_city_geo = df_city_zoom_right %>%
  tidygeocoder::geocode_combine(
    queries = list(
      list(method = "osm")
    ),
    global_params = list(address = "address"),
    cascade = FALSE
  )



tikz(file  = "R/new_case_study_feb_26/analyze_station/plot/develop_last_figure_sd_l2_NE_zoom_right_new.tex",
     width = 7, height = 7, standAlone = T)

# pdf("R/new_case_study_feb_26/analyze_station/plot/develop_last_figure_sd_l2_NE_zoom_right.pdf", width = 7, height = 7)
# dev.off()
par(mfrow = c(1, 1), mar = c(5, 5, 3, 1), xpd = NA, pty = "s")
plot(
  NA,
  xlim = xlim_zoom_right,
  ylim = ylim_zoom_right,
  xlab = "",
  ylab = "",
  las = 1,
  asp = 1,
  axes = FALSE
)


mtext(side=1, line=3.5, "Longitude", cex = 1)
mtext(side=2, line=4.5, "Latitude", cex =1)


axis(1, at = axTicks(1), labels = format_longitude_west(axTicks(1)))
axis(2, at = axTicks(2), labels = format_latitude_north(axTicks(2)), las = 1)
box()
ticks_x_zoom_right <- axTicks(1)
ticks_y_zoom_right <- axTicks(2)

par(xpd = FALSE)
raster::plot(
  relief_zoom_right,
  col = relief_cols,
  breaks = relief_breaks,
  add = TRUE,
  legend = FALSE,
  axes = FALSE
)

for (x_grid in ticks_x_zoom_right) {
  abline(v = x_grid, col = "grey85", lty = 2)
}

for (y_grid in ticks_y_zoom_right) {
  abline(h = y_grid, col = "grey85", lty = 2)
}

map(
  "world",
  xlim = xlim_zoom_right,
  ylim = ylim_zoom_right,
  add = TRUE,
  col = "grey15",
  lwd = 0.8
)

map(
  "state",
  xlim = xlim_zoom_right,
  ylim = ylim_zoom_right,
  add = TRUE,
  col = "grey30",
  lwd = 0.6
)

points(
  x = df_map_plot_zoom_right$longitude,
  y = df_map_plot_zoom_right$latitude,
  pch = 16,
  col = "black",
  cex = 0.45
)

arrows(
  x0 = df_map_plot_zoom_right$longitude,
  y0 = df_map_plot_zoom_right$latitude,
  x1 = df_map_plot_zoom_right$arrow_x1,
  y1 = df_map_plot_zoom_right$arrow_y1,
  length = length_of_arrow_corner,
  lwd = 1.2,
  col = make_color_transparent(
    df_map_plot_zoom_right$color_l2_norm_sd_NE,
    alpha = alpha_val_arrow
  )
)

points(
  x = df_city_geo$long,
  y = df_city_geo$lat,
  pch = 15,
  col = "black",
  cex = 1.1
)

cex_size_city=1.8
for (i in seq_len(nrow(df_city_zoom_right))) {
  text(
    x = df_city_geo$long[i],
    y = df_city_geo$lat[i],
    labels = gsub(",.*$", "", df_city_geo$address[i]),
    adj = c(0.5, -1),
    col = "black",
    cex = cex_size_city
  )
}

theta_zoom_right <- seq(0, 2 * pi, length.out = 800)
x_circle_zoom_right <- circle_center_x_zoom_right +
  circle_radius_zoom_right * cos(theta_zoom_right)
y_circle_zoom_right <- circle_center_y_zoom_right +
  circle_radius_zoom_right * sin(theta_zoom_right)



polygon(
  x = x_circle_zoom_right,
  y = y_circle_zoom_right,
  col = NA,
  border = "grey20",
  lwd = 1.2
)

mtext(
  text = "Zoom on the eastern region",
  cex = 1,
  line=1,
  col = "black"
)


draw_bottom_centered_arrow_legend(
  circle_center_x = circle_center_x_zoom_right,
  circle_center_y = circle_center_y_zoom_right,
  circle_radius = circle_radius_zoom_right,
  arrow_length = arrow_scale * 10,
  label = "10 mm/year",
  text_offset_frac = .14,
  vertical_offset_frac = .7,
  cex = cex_axis_label,
  scaling_cap_half_height = .027,
  lwd_segment = 3
)


dev.off()

compile_tikz_figure(
  tex_file = "R/new_case_study_feb_26/analyze_station/plot/develop_last_figure_sd_l2_NE_zoom_right_new.tex",
  engine = "pdflatex"
)






#---------------------------------------------------






# Independent left-side zoom.
relief_zoom_left <- raster(
  "R/new_case_study_feb_26/analyze_station/data/relief/relief_for_zoom_left2.tiff"
)
arrow_scale_zoom_left <- 0.45 * arrow_scale

df_map_plot_zoom_left <- subset(
  df_map_plot,
  longitude >= xlim_zoom_left[1] &
    longitude <= xlim_zoom_left[2] &
    latitude >= ylim_zoom_left[1] &
    latitude <= ylim_zoom_left[2]
)

df_map_plot_zoom_left$arrow_x1 <- (
  df_map_plot_zoom_left$longitude +
    arrow_scale_zoom_left * df_map_plot_zoom_left$beta_hat_trend_mm_per_year.E
)

df_map_plot_zoom_left$arrow_y1 <- (
  df_map_plot_zoom_left$latitude +
    arrow_scale_zoom_left * df_map_plot_zoom_left$beta_hat_trend_mm_per_year.N
)

df_map_plot_zoom_left$distance_start_to_circle_center <- sqrt(
  (df_map_plot_zoom_left$longitude - circle_center_x_zoom_left)^2 +
    (df_map_plot_zoom_left$latitude - circle_center_y_zoom_left)^2
)

df_map_plot_zoom_left$distance_end_to_circle_center <- sqrt(
  (df_map_plot_zoom_left$arrow_x1 - circle_center_x_zoom_left)^2 +
    (df_map_plot_zoom_left$arrow_y1 - circle_center_y_zoom_left)^2
)

df_map_plot_zoom_left <- subset(
  df_map_plot_zoom_left,
  distance_start_to_circle_center <= circle_radius_filter_zoom_left &
    distance_end_to_circle_center <= circle_radius_filter_zoom_left
)

df_city_zoom_left <- tibble::tibble(
  address = c(
    "Los Angeles, California, USA",
    "San Diego, California, USA",
    "Santa Barbara, California, USA"

    # "Palm Springs, California, USA"
  )
)

df_city_geo_left = df_city_zoom_left %>%
  tidygeocoder::geocode_combine(
    queries = list(
      list(method = "osm")
    ),
    global_params = list(address = "address"),
    cascade = FALSE
  )




tikz(file  = "R/new_case_study_feb_26/analyze_station/plot/develop_last_figure_sd_l2_NE_zoom_left_new.tex",
     width = 7, height = 7, standAlone = T)

# pdf("R/new_case_study_feb_26/analyze_station/plot/develop_last_figure_sd_l2_NE_zoom_left.pdf", width = 7, height = 7)

par(mfrow = c(1, 1), mar = c(5, 5, 3, 1), xpd = NA, pty = "s")
plot(
  NA,
  xlim = xlim_zoom_left,
  ylim = ylim_zoom_left,
  xlab = "",
  ylab = "",
  las = 1,
  asp = 1,
  axes = FALSE
)


mtext(side=1, line=3.5, "Longitude", cex = 1)
mtext(side=2, line=4.5, "Latitude", cex =1)


axis(1, at = axTicks(1), labels = format_longitude_west(axTicks(1)))
axis(2, at = axTicks(2), labels = format_latitude_north(axTicks(2)), las = 1)
box()
ticks_x_zoom_left <- axTicks(1)
ticks_y_zoom_left <- axTicks(2)

par(xpd = FALSE)
raster::plot(
  relief_zoom_left,
  col = relief_cols,
  breaks = relief_breaks,
  add = TRUE,
  legend = FALSE,
  axes = FALSE
)

for (x_grid in ticks_x_zoom_left) {
  abline(v = x_grid, col = "grey85", lty = 2)
}

for (y_grid in ticks_y_zoom_left) {
  abline(h = y_grid, col = "grey85", lty = 2)
}

map(
  "world",
  xlim = xlim_zoom_left,
  ylim = ylim_zoom_left,
  add = TRUE,
  col = "grey15",
  lwd = 0.8
)

map(
  "state",
  xlim = xlim_zoom_left,
  ylim = ylim_zoom_left,
  add = TRUE,
  col = "grey30",
  lwd = 0.6
)

points(
  x = df_map_plot_zoom_left$longitude,
  y = df_map_plot_zoom_left$latitude,
  pch = 16,
  col = "black",
  cex = 0.45
)

arrows(
  x0 = df_map_plot_zoom_left$longitude,
  y0 = df_map_plot_zoom_left$latitude,
  x1 = df_map_plot_zoom_left$arrow_x1,
  y1 = df_map_plot_zoom_left$arrow_y1,
  length = length_of_arrow_corner,
  lwd = 1.2,
  col = make_color_transparent(
    df_map_plot_zoom_left$color_l2_norm_sd_NE,
    alpha = alpha_val_arrow
  )
)


points(
  x = df_city_geo_left$long,
  y = df_city_geo_left$lat,
  pch = 15,
  col = "black",
  cex = 1.1
)

for (i in seq_len(nrow(df_city_zoom_left))) {
  text(
    x = df_city_geo_left$long[i],
    y = df_city_geo_left$lat[i],
    labels = gsub(",.*$", "", df_city_geo_left$address[i]),
    adj = c(0.5, -1),
    col = "black",
    cex = cex_size_city
  )
}

theta_zoom_left <- seq(0, 2 * pi, length.out = 800)
x_circle_zoom_left <- circle_center_x_zoom_left +
  circle_radius_zoom_left * cos(theta_zoom_left)
y_circle_zoom_left <- circle_center_y_zoom_left +
  circle_radius_zoom_left * sin(theta_zoom_left)

polygon(
  x = x_circle_zoom_left,
  y = y_circle_zoom_left,
  col = NA,
  border = "grey20",
  lwd = 1.2
)

mtext(
  text = "Zoom on southern California",
  cex = 1,
  line = 1,
  col = "black"
)

draw_bottom_centered_arrow_legend(
  circle_center_x = circle_center_x_zoom_left,
  circle_center_y = circle_center_y_zoom_left,
  circle_radius = circle_radius_zoom_left,
  arrow_length = arrow_scale_zoom_left * 10,
  label = "10 mm/year",

  text_offset_frac = .14,
  vertical_offset_frac = .7,
  cex = cex_axis_label,
  scaling_cap_half_height = .027,
  lwd_segment = 3
)

dev.off()
compile_tikz_figure(
  tex_file = "R/new_case_study_feb_26/analyze_station/plot/develop_last_figure_sd_l2_NE_zoom_left_new.tex",
  engine = "pdflatex"
)
